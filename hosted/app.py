"""The production web entry point for Helios.

Every route the service answers is listed in ROUTES at the bottom of this file. There is no catch-all, no
developer page, no command line and no filesystem path anywhere in the interface. Scoring, ordering, intake
and freezing are the engine's; this file only decides who may call them and on which lab's data.
"""
import asyncio
import contextlib
import html
import json
import secrets
import threading
import time
import uuid
from pathlib import Path
from urllib.parse import quote

import psycopg
from starlette.applications import Starlette
from starlette.concurrency import run_in_threadpool
from starlette.responses import RedirectResponse, Response
from starlette.routing import Route

from . import VERSION, cases, config, contributions, db as dbm, demo, devidp, intake, oidc, outcomes, security
from .engine import ENGINE_KEY, ROOT, SRC, CaseError, sample_map, studio_bundle, studio_research
from .logsafe import log

WEB = Path(__file__).resolve().parent / "web"
STUDIO = SRC / "studio"
PAGES = ("methods", "limitations", "privacy", "deletion", "formats", "contact", "terms", "local")
UUID_LEN = 36


class Halt(Exception):
    """Stop handling and answer with this status and message."""

    def __init__(self, status, message, **extra):
        self.status, self.payload = status, dict(error=message, **extra)


def _json(obj, status=200, headers=None):
    body = json.dumps(obj, default=str, separators=(",", ":")).encode("utf-8")
    return Response(body, status, media_type="application/json", headers=headers)


def _timing(started, marks, clock):
    """Where the time went, as durations only: reading the request, waiting for a worker thread, waiting for a
    database connection, SQL, everything else in the handler (engine and checks), writing the answer."""
    now = time.perf_counter()
    recv, start, done = marks.get("recv", started), marks.get("start"), marks.get("done")
    parts = {"recv": recv - started, "total": now - started}
    if start is not None:
        parts["queue"] = start - recv
        parts["pool"], parts["db"] = clock[1], clock[0]
        if done is not None:
            parts["work"] = max(0.0, done - start - clock[0] - clock[1])
            parts["write"] = now - done
    return ", ".join(f"{k};dur={v * 1000:.2f}" for k, v in parts.items())


def _script_json(obj):
    # Safe to place inside a <script> element.
    return (json.dumps(obj, default=str).replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")
            .replace("\u2028", "\\u2028").replace("\u2029", "\\u2029"))


def _uuid(value):
    try:
        return str(uuid.UUID(value)) if len(value) == UUID_LEN else None
    except (ValueError, AttributeError, TypeError):
        return None


class Ctx:
    """What a handler may use for one request."""

    def __init__(self, app, request, body, request_id):
        self.app, self.request, self.body, self.request_id = app, request, body, request_id
        self.settings, self.db = app.settings, app.db
        self.params = request.path_params
        self.user = None
        self.lab = None
        self.role = None

    def data(self):
        if not isinstance(self.body, dict):
            raise Halt(400, "Send a JSON object.")
        return self.body


class Helios:
    def __init__(self, settings=None):
        self.settings = settings or config.load()
        s = self.settings
        self.db = dbm.Database(s.database_url, s.pool_size, "helios-web")
        self.sandboxes = demo.Sandboxes(s)
        self.limit = security.RateLimit(s.rate_per_minute)
        self.imports = threading.BoundedSemaphore(s.import_concurrency)
        self.library_ready = False
        self.idp = None
        self.provider = None
        if s.oidc_issuer:
            redirect = s.base_url + "/auth/callback"
            if s.oidc_dev_fixture:
                key_file = Path(cases.scratch_root(s)).parent / "helios-dev-idp.pem"
                self.idp = devidp.DevIdP(s, s.oidc_issuer, key_file)
                channel = devidp.InProcessChannel(self.idp) if s.oidc_issuer == s.base_url + "/dev-idp" \
                    else oidc.HttpChannel(False)
            else:
                channel = oidc.HttpChannel(s.production)
            self.provider = oidc.Provider(s.oidc_issuer, s.oidc_client_id, s.oidc_client_secret, redirect, channel)
        self._studio = None
        self._map_page = None
        self._workspace = None
        self._workspace_ready = None
        self._workspace_lock = threading.Lock()
        threading.Thread(target=self._warm, daemon=True).start()

    def _warm(self):
        try:
            self.library_ready = bool(studio_research.warm())
        except Exception as exc:
            log("library.unavailable", error=type(exc).__name__)

    # ------------------------------------------------------------ request wrapper
    def route(self, path, handler, methods=("GET",), auth="public", cost=1.0, page=False):
        """auth: public | demo | session | lab. Every state-changing route is checked for forgery."""
        app, write = self, any(m != "GET" for m in methods)

        async def endpoint(request):
            started, rid = time.perf_counter(), secrets.token_hex(8)
            status, ctx = 500, None
            clock, marks = [0.0, 0.0], {}
            dbm.CLOCK.set(clock)
            try:
                body = None
                if write:
                    declared = request.headers.get("content-length")
                    if declared is None or not declared.isdigit():
                        raise Halt(411, "Send a Content-Length.")
                    if int(declared) > app.settings.max_body_bytes:
                        raise Halt(413, "This request is larger than the workspace accepts.")
                    raw = await asyncio.wait_for(request.body(), app.settings.request_timeout_seconds)
                    if len(raw) > app.settings.max_body_bytes:
                        raise Halt(413, "This request is larger than the workspace accepts.")
                    if raw:
                        if not request.headers.get("content-type", "").startswith("application/json"):
                            if path != "/dev-idp/token":
                                raise Halt(415, "Send JSON.")
                            body = raw
                        else:
                            try:
                                body = json.loads(raw.decode("utf-8"))
                            except (ValueError, RecursionError):
                                raise Halt(400, "The request is not valid JSON.") from None
                ctx = Ctx(app, request, body, rid)
                marks["recv"] = time.perf_counter()
                ctx.marks = marks
                result = await run_in_threadpool(app._guarded, ctx, handler, auth, write, cost, path)
                marks["done"] = time.perf_counter()
                response = result if isinstance(result, Response) else _json(result)
                status = response.status_code
            except Halt as halt:
                status = halt.status
                response = _json(halt.payload, status)
            except asyncio.TimeoutError:
                status, response = 408, _json({"error": "The request took too long to arrive."}, 408)
            except Exception as exc:  # never let a traceback, which may quote case data, reach a log
                log("request.error", request_id=rid, route=path, error=type(exc).__name__)
                status, response = 500, _json({"error": "Something went wrong. Nothing was saved.",
                                               "request_id": rid}, 500)
            secure = app.settings.secure_cookies
            for key, value in security.base_headers(secure).items():
                response.headers.setdefault(key, value)
            response.headers["X-Request-Id"] = rid
            response.headers["Server-Timing"] = _timing(started, marks, clock)
            log("request", request_id=rid, method=request.method, route=path, status=status,
                ms=round((time.perf_counter() - started) * 1000, 2),
                user=ctx and ctx.user and ctx.user["user_id"], lab=ctx and ctx.lab)
            return response
        return Route(path, endpoint, methods=list(methods))

    def _guarded(self, ctx, handler, auth, write, cost, path):
        ctx.marks["start"] = time.perf_counter()
        s, request = self.settings, ctx.request
        cookies = request.cookies
        raw = cookies.get(security.cookie_name(security.SESSION_COOKIE, s.secure_cookies))
        if auth in ("session", "lab") or (auth == "public" and raw):
            with self.db.tx() as conn:
                ctx.user = security.read_session(conn, raw)
        if auth in ("session", "lab") and ctx.user is None:
            raise Halt(401, "Sign in to continue.")
        who = (ctx.user and str(ctx.user["user_id"])) or cookies.get(security.cookie_name(
            security.DEMO_COOKIE, s.secure_cookies), "")[:43] or (request.client.host if request.client else "?")
        if not self.limit.allow(who, cost):
            raise Halt(429, "Too many requests. Wait a moment and try again.")
        if write and path not in ("/dev-idp/token",):
            if security.forged(request, s.base_url):
                raise Halt(403, "This request did not come from Helios.")
            if auth in ("session", "lab"):
                if not security.same(request.headers.get("x-helios-csrf"), ctx.user["csrf"]):
                    raise Halt(403, "This request did not come from Helios.")
            elif request.headers.get("x-qhl-workspace") != "1":
                raise Halt(403, "This request did not come from Helios.")
        if auth == "lab":
            ctx.lab = _uuid(ctx.params.get("lab", ""))
            if ctx.lab is None:
                raise Halt(404, "Not found")
        try:
            return handler(ctx)
        except Halt:
            raise
        except cases.NotFound:
            raise Halt(404, "Not found") from None
        except intake.IntakeRefused as refused:
            raise Halt(422, str(refused), issues=refused.issues, truncated=refused.truncated) from None
        except (cases.Conflict, cases.Refused, CaseError) as error:
            raise Halt(409, str(error)) from None
        except oidc.SignInError:
            raise Halt(400, "Sign-in could not be completed. Start again.") from None
        except ValueError as error:
            raise Halt(400, f"Could not read the request: {error}") from None
        except psycopg.errors.RaiseException as error:
            raise Halt(409, (error.diag.message_primary or "The request was refused.")[:200]) from None
        except (psycopg.errors.LockNotAvailable, psycopg.errors.QueryCanceled, psycopg.errors.SerializationFailure,
                psycopg.errors.DeadlockDetected):
            raise Halt(503, "The workspace is busy. Try again in a moment.") from None

    def member(self, ctx, conn, write=False, roles=None):
        """The acting user's role in this lab, enforced before any handler touches data."""
        row = conn.execute("select core.current_role_name() as role").fetchone()
        if row["role"] is None:
            raise Halt(404, "Not found")
        if (write and row["role"] == "viewer") or (roles and row["role"] not in roles):
            raise Halt(403, "Your role in this workspace does not allow that.")
        ctx.role = row["role"]
        return row["role"]

    # ------------------------------------------------------------ pages
    def studio_page(self, host, extra_css="", status=200):
        if self._studio is None or not self.settings.production:
            self._studio = (STUDIO / "index.html").read_text(encoding="utf-8"), \
                (STUDIO / "style.css").read_text(encoding="utf-8") + (WEB / "hosted.css").read_text(encoding="utf-8"), \
                (STUDIO / "studio.js").read_text(encoding="utf-8"), (WEB / "hosted.js").read_text(encoding="utf-8")
        page, css, script, overlay = self._studio
        nonce = secrets.token_urlsafe(16)
        page = page.replace("<style>__STUDIO_CSS__</style>", f'<style nonce="{nonce}">{css}{extra_css}</style>')
        page = page.replace('<script nonce="__NONCE__">__STUDIO_JS__</script>',
                            f'<script nonce="{nonce}">window.HELIOS_HOST={_script_json(host)};</script>\n'
                            f'<script nonce="{nonce}">{overlay}</script>\n<script nonce="{nonce}">{script}</script>\n'
                            f'<script nonce="{nonce}">window.HELIOS_HOST.ready&&window.HELIOS_HOST.ready()</script>')
        return Response(page, status, media_type="text/html; charset=utf-8",
                        headers=security.page_headers(nonce, self.settings.secure_cookies))

    def workspace_files(self):
        """The browser workspace as plain files, built once from this checkout. None when the Python runtime
        it runs on is not present, in which case the workspace is not offered at all."""
        with self._workspace_lock:
            if self._workspace is None:
                runtime = Path(self.settings.workspace_runtime or ROOT / "vendor" / "pyodide" / "runtime")
                if all((runtime / name).is_file() for name in studio_bundle.RUNTIME):
                    self._workspace = studio_bundle.files(ROOT, runtime, VERSION)
                else:
                    log("workspace.unavailable", reason="runtime files missing")
                    self._workspace = {}
            return self._workspace or None

    def workspace_ready(self):
        """Entity tags and compressed copies of those files, worked out once rather than per request."""
        built = self.workspace_files()                # built under the lock; not held while preparing
        with self._workspace_lock:
            if self._workspace_ready is None:
                self._workspace_ready = studio_bundle.prepare(built) if built else {}
            return self._workspace_ready or None

    def map_page(self, host):
        """The Sample Map page of the tour: the stored page with its own script and style, nothing remote."""
        if self._map_page is None or not self.settings.production:
            self._map_page = tuple((STUDIO / name).read_text(encoding="utf-8")
                                   for name in ("sample-map.html", "sample-map.css", "sample-map.js"))
        page, css, script = self._map_page
        nonce = secrets.token_urlsafe(16)
        page = page.replace("<style>__SAMPLE_MAP_CSS__</style>", f'<style nonce="{nonce}">{css}</style>')
        page = page.replace('<script nonce="__NONCE__">__SAMPLE_MAP_JS__</script>',
                            f'<script nonce="{nonce}">window.HELIOS_HOST={_script_json(host)};</script>\n'
                            f'<script nonce="{nonce}">{script}</script>')
        return Response(page, media_type="text/html; charset=utf-8",
                        headers=security.page_headers(nonce, self.settings.secure_cookies))

    def links(self):
        return {"methods": "/about/methods", "limitations": "/about/limitations", "privacy": "/about/privacy",
                "deletion": "/about/deletion", "formats": "/about/formats", "contact": "/about/contact",
                "terms": "/about/terms", "local": "/about/local", "sample": "/sample/candidates.csv",
                "template": "/sample/template.csv", "outcomes_template": "/sample/outcomes-template.csv"}

    def info_page(self, name):
        s = self.settings
        body = (WEB / "pages" / f"{name}.html").read_text(encoding="utf-8")
        contact = (f'<a href="mailto:{s.contact_email}">{s.contact_email}</a>' if s.contact_email else
                   "<em>No contact address is configured for this instance.</em>")
        if s.local_download_url:
            check = (f' Its SHA-256 checksum is <code class="sum">{s.local_download_sha256}</code>.'
                     if s.local_download_sha256 else "")
            download = (f'<p><a class="download" href="{html.escape(s.local_download_url, quote=True)}" '
                        f'rel="noopener noreferrer">Download Helios-Studio.zip</a></p>'
                        f'<p class="note">Published by {html.escape(s.operator_name or "the operator of this instance")}. '
                        f'The file is served from another address, outside this site.{check}</p>')
        else:
            download = ('<p class="note">The operator of this instance has not published a download of the '
                        f'application yet, so there is no link here. To ask for it: {contact}</p>')
        fill = {"{{contact}}": contact, "{{operator}}": s.operator_name or "the operator of this instance",
                "{{local_download}}": download,
                "{{max_targets}}": str(s.max_targets), "{{max_upload_kb}}": str(s.max_upload_bytes // 1024),
                "{{demo_ttl}}": str(s.demo_ttl_minutes), "{{session_hours}}": str(s.session_hours),
                "{{terms_version}}": config.TERMS_VERSION, "{{version}}": VERSION, "{{engine}}": ENGINE_KEY,
                "{{lab_grace_days}}": str(s.lab_grace_days), "{{audit_days}}": str(s.audit_days),
                "{{backup_days}}": str(s.backup_days), "{{session_grace_days}}": str(s.session_grace_days),
                "{{rate}}": str(s.rate_per_minute),
                "{{real_data}}": "open to authorised labs" if s.gate_real_data == "on" else "closed",
                "{{workspaces}}": "" if s.oidc_issuer else (
                    " Lab workspaces are <strong>not open on this instance</strong>: it has no sign-in and runs "
                    "the public demonstration only, so the parts of this page about signed-in workspaces "
                    "describe the software, not something this instance offers."),
                "{{contributions}}": {"off": "closed", "synthetic": "open for synthetic rehearsal only",
                                      "on": "open to authorised labs"}[s.gate_contributions]}
        for key, value in fill.items():
            body = body.replace(key, value)
        nonce = secrets.token_urlsafe(16)
        shell = (WEB / "pages" / "_shell.html").read_text(encoding="utf-8")
        nav = " · ".join(f'<a href="/about/{p}">{p.capitalize()}</a>' for p in PAGES)
        page = (shell.replace("{{nonce}}", nonce).replace("{{body}}", body).replace("{{nav}}", nav)
                .replace("{{css}}", (WEB / "pages" / "_shell.css").read_text(encoding="utf-8")))
        return Response(page, media_type="text/html; charset=utf-8",
                        headers=security.page_headers(nonce, s.secure_cookies))


# ---------------------------------------------------------------- handlers: service
def healthz(ctx):
    return {"ok": True, "version": VERSION}


def readyz(ctx):
    try:
        with ctx.db.tx() as conn:
            version = dbm.schema_version(conn)
    except Exception:
        raise Halt(503, "database unavailable") from None
    if version != dbm.LATEST:
        raise Halt(503, "schema is not at the expected version", schema=version, expected=dbm.LATEST)
    return {"ok": True, "schema": version, "engine": ENGINE_KEY, "library": ctx.app.library_ready,
            "workspace": ctx.app.workspace_files() is not None}


def font(ctx):
    return Response((STUDIO / "dm-sans.woff2").read_bytes(), media_type="font/woff2",
                    headers={"Cache-Control": "public, max-age=604800, immutable"})


def about(ctx):
    if ctx.params["page"] not in PAGES:
        raise Halt(404, "Not found")
    return ctx.app.info_page(ctx.params["page"])


def sample(ctx):
    name = ctx.params["name"]
    if name == "candidates.csv":
        text = (WEB / "sample-candidates.csv").read_text(encoding="utf-8")
    elif name == "template.csv":
        text = (WEB / "template.csv").read_text(encoding="utf-8")
    elif name == "outcomes-template.csv":
        text = outcomes.template_csv()
    else:
        raise Halt(404, "Not found")
    return Response(text, media_type="text/csv; charset=utf-8",
                    headers={"Content-Disposition": f'attachment; filename="helios-{name}"'})


# ---------------------------------------------------------------- handlers: public demonstration
def _demo_host(app):
    s = app.settings
    return {"mode": "demo", "apiRoot": "/api/demo/vaccine-cases", "headers": {}, "advanced": "#record",
            "links": app.links(), "deployment": s.public(),
            "text": {"saved": "kept for this visit only",
                     "unreachable": "Could not reach Helios. Check your connection and try again.",
                     "kept": "This is a public demonstration with synthetic data. Nothing is saved to an account, "
                             "and the demonstration is cleared after a period without use.",
                     "searched": "The search runs on the Helios server over its own library. Nothing is sent to "
                                 "any other service."}}


def _static(ctx, path):
    req = ctx.request
    status, headers, body = studio_bundle.response(
        ctx.app.workspace_files() or {}, path, req.url.query or "",
        req.headers.get("accept-encoding", ""), req.headers.get("if-none-match", ""),
        ctx.app.workspace_ready())
    if status == 304:
        return Response(status_code=304, headers=headers)
    if status != 200:
        raise Halt(404, "Not found")
    if path.endswith("/sample-map.html"):
        headers["X-Frame-Options"] = "SAMEORIGIN"      # framed by the workspace page, and by nothing else
    return Response(body, headers=headers)


def home(ctx):
    """The research workspace. The page and its engine are plain files; a researcher's records are read in
    their browser, so this handler has nothing to receive and there is no route for them to arrive on."""
    if ctx.user is not None:
        return RedirectResponse("/app", 303)
    if ctx.app.workspace_files() is None:
        if ctx.settings.gate_public_demo == "on":
            return RedirectResponse("/demo", 303)
        return RedirectResponse("/auth/login" if ctx.app.provider else "/about/contact", 303)
    return _static(ctx, "/")


def workspace_asset(ctx):
    return _static(ctx, "/workspace/" + ctx.params["name"])


def demo_home(ctx):
    """The sample tour: fictional data only, one temporary sandbox per visitor."""
    if ctx.settings.gate_public_demo != "on":
        return RedirectResponse("/", 303)
    return ctx.app.studio_page(_demo_host(ctx.app))


def demo_map_page(ctx):
    if ctx.settings.gate_public_demo != "on":
        raise Halt(404, "Not found")
    return ctx.app.map_page({"mapApi": "/api/demo/sample-map", "tour": True, "studio": "/demo", "headers": {},
                             "unreachable": "Could not reach Helios. Check your connection and try again.",
                             "footer": "Sample tour · Fictional data only · Kept for this visit only"})


def demo_map(ctx):
    """The tour's Sample Map: the built-in fictional example and its built-in revision, per visitor."""
    write = ctx.request.method != "GET"
    sid = _sandbox(ctx, create=write)
    parts = [ctx.params[k] for k in ("a", "b") if k in ctx.params]
    if sid is None:
        if parts:
            raise Halt(404, "Not found")
        return {"maps": [], "linkable_cases": []}
    try:
        answer = ctx.app.sandboxes.sample_map(sid, ctx.request.method, parts, ctx.data() if write else None)
    except sample_map.MapError as error:
        raise Halt(409, str(error)) from None
    if answer is None:
        raise Halt(404, "Not found")
    return _with_cookie(ctx, answer)


def _sandbox(ctx, create=False):
    if ctx.settings.gate_public_demo != "on":
        raise Halt(404, "Not found")
    name = security.cookie_name(security.DEMO_COOKIE, ctx.settings.secure_cookies)
    sid = ctx.app.sandboxes.resolve(ctx.request.cookies.get(name))
    if sid is None and create:
        sid, value = ctx.app.sandboxes.issue()
        ctx.new_cookie = (name, value)
    return sid


def _with_cookie(ctx, payload):
    response = _json(payload)
    if getattr(ctx, "new_cookie", None):
        name, value = ctx.new_cookie
        response.set_cookie(name, value, max_age=ctx.settings.demo_ttl_minutes * 60, path="/", httponly=True,
                            secure=ctx.settings.secure_cookies, samesite="strict")
    return response


def demo_list(ctx):
    return {"cases": ctx.app.sandboxes.list(_sandbox(ctx))}


def demo_open(ctx):
    sid = _sandbox(ctx, create=True)
    return _with_cookie(ctx, ctx.app.sandboxes.open_sample(sid))


def demo_import(ctx):
    sid = _sandbox(ctx, create=True)
    with _import_slot(ctx.app):
        return _with_cookie(ctx, ctx.app.sandboxes.import_case(sid, ctx.data()))


def demo_load(ctx):
    return ctx.app.sandboxes.load(_sandbox(ctx), ctx.params["case_id"])


def demo_draft(ctx):
    return ctx.app.sandboxes.save_draft(_sandbox(ctx), ctx.params["case_id"], ctx.data())


def demo_ask(ctx):
    return ctx.app.sandboxes.ask(_sandbox(ctx), ctx.params["case_id"], ctx.data())


def demo_reset(ctx):
    sid = _sandbox(ctx)
    if sid:
        ctx.app.sandboxes.discard(sid)
    response = _json({"reset": True})
    response.delete_cookie(security.cookie_name(security.DEMO_COOKIE, ctx.settings.secure_cookies), path="/")
    return response


class _import_slot:
    """Imports are the heaviest request. A few run at once; the rest are asked to retry rather than queue."""

    def __init__(self, app):
        self.sem = app.imports

    def __enter__(self):
        if not self.sem.acquire(timeout=2):
            raise Halt(429, "The workspace is importing other files. Try again in a moment.")

    def __exit__(self, *exc):
        self.sem.release()


# ---------------------------------------------------------------- handlers: sign-in
def login(ctx):
    app, s = ctx.app, ctx.settings
    if app.provider is None:
        raise Halt(404, "Sign-in is not configured for this instance.")
    state, nonce = security.token(), security.token()
    verifier, challenge = oidc.pkce()
    target = ctx.request.query_params.get("next", "/app")
    if not target.startswith("/app") or "//" in target or "\\" in target or len(target) > 200:
        target = "/app"
    with ctx.db.tx() as conn:
        conn.execute("insert into core.login_states (state_sha256, nonce, code_verifier, return_to, expires_at) "
                     "values (%s, %s, %s, %s, now() + interval '10 minutes')",
                     (security.sha(state), nonce, verifier, target))
    return RedirectResponse(app.provider.authorization_url(state, nonce, challenge), 303)


def callback(ctx):
    app, s, q = ctx.app, ctx.settings, ctx.request.query_params
    if app.provider is None or not q.get("state") or not q.get("code"):
        raise Halt(400, "Sign-in could not be completed. Start again.")
    with ctx.db.tx() as conn:
        saved = conn.execute("delete from core.login_states where state_sha256 = %s and expires_at > now() "
                             "returning nonce, code_verifier, return_to", (security.sha(q["state"]),)).fetchone()
    if saved is None:
        raise Halt(400, "This sign-in link has expired. Start again.")
    claims = app.provider.redeem(q["code"], saved["code_verifier"], saved["nonce"])
    with ctx.db.tx() as conn:
        user = conn.execute(
            "insert into core.users (issuer, subject, email, email_verified, display_name, last_login_at) "
            "values (%s, %s, %s, %s, %s, now()) on conflict (issuer, subject) do update set email = excluded.email, "
            "email_verified = excluded.email_verified, display_name = excluded.display_name, last_login_at = now() "
            "returning id, disabled_at",
            (claims["issuer"], claims["subject"], claims["email"], claims["email_verified"], claims["name"])).fetchone()
        if user["disabled_at"] is not None:
            raise Halt(403, "This account is disabled.")
        raw, _ = security.create_session(conn, user["id"], s.session_hours)
        conn.execute("insert into core.audit (actor, action, object_type) values (%s, 'session.start', 'session')",
                     (user["id"],))
    response = RedirectResponse(saved["return_to"], 303)
    response.set_cookie(security.cookie_name(security.SESSION_COOKIE, s.secure_cookies), raw,
                        max_age=s.session_hours * 3600, path="/", httponly=True, secure=s.secure_cookies,
                        samesite="lax")
    return response


def logout(ctx):
    name = security.cookie_name(security.SESSION_COOKIE, ctx.settings.secure_cookies)
    with ctx.db.tx() as conn:
        security.revoke_session(conn, ctx.request.cookies.get(name))
    response = _json({"signed_out": True})
    response.delete_cookie(name, path="/")
    return response


def idp_metadata(ctx):
    return _fixture(ctx).metadata()


def idp_jwks(ctx):
    return _fixture(ctx).jwks()


def idp_token(ctx):
    from urllib.parse import parse_qsl
    form = dict(parse_qsl((ctx.body or b"").decode("utf-8", "replace")))
    return _fixture(ctx).token(form)


def idp_authorize(ctx):
    idp, q = _fixture(ctx), ctx.request.query_params
    if q.get("client_id") != ctx.settings.oidc_client_id or q.get("redirect_uri") != ctx.settings.base_url + "/auth/callback":
        raise Halt(400, "Unknown client.")
    if q.get("user"):
        code = idp.issue_code(q["user"], q.get("nonce", ""), q.get("code_challenge", ""), q["redirect_uri"])
        return RedirectResponse(f"{q['redirect_uri']}?code={quote(code)}&state={quote(q.get('state', ''))}", 303)
    nonce = secrets.token_urlsafe(16)
    keep = "".join(f'<input type="hidden" name="{k}" value="{html.escape(q.get(k, ""), quote=True)}">'
                   for k in ("client_id", "redirect_uri", "state", "nonce", "code_challenge"))
    people = "".join(f'<button name="user" value="{k}">{v["name"]} &lt;{v["email"]}&gt;</button>'
                     for k, v in devidp.USERS.items())
    page = (f'<!doctype html><meta charset="utf-8"><title>Development sign-in fixture</title>'
            f'<style nonce="{nonce}">body{{font:16px system-ui;max-width:520px;margin:12vh auto;padding:0 20px}}'
            f'button{{display:block;width:100%;margin:8px 0;padding:12px;font:inherit;text-align:left}}'
            f'p{{color:#555}}</style><h1>Development sign-in fixture</h1>'
            f'<p>This is not an identity provider. It exists only on development and test instances and is '
            f'refused in production. Choose an invented researcher.</p>'
            f'<form method="get" action="/dev-idp/authorize">{keep}{people}</form>')
    headers = security.page_headers(nonce, ctx.settings.secure_cookies)
    return Response(page, media_type="text/html; charset=utf-8", headers=headers)


def _fixture(ctx):
    if ctx.app.idp is None or ctx.settings.production:
        raise Halt(404, "Not found")
    return ctx.app.idp


# ---------------------------------------------------------------- handlers: account and labs
def _labs(conn, user_id):
    return [dict(r, id=str(r["id"])) for r in conn.execute(
        "select l.id, l.name, l.data_class, m.role from core.memberships m join core.labs l on l.id = m.lab_id "
        "where m.user_id = %s and m.revoked_at is null and (m.expires_at is null or m.expires_at > now()) "
        "and l.deleted_at is null order by l.created_at", (user_id,))]


def workspace(ctx):
    """The signed-in Studio page for one lab."""
    if ctx.user is None:
        return RedirectResponse("/auth/login" if ctx.app.provider else "/", 303)
    app, s = ctx.app, ctx.settings
    with ctx.db.tenant(ctx.user["user_id"]) as conn:
        labs = _labs(conn, ctx.user["user_id"])
    wanted = _uuid(ctx.request.query_params.get("lab", ""))
    lab = next((l for l in labs if l["id"] == wanted), labs[0] if labs else None)
    if wanted and lab and lab["id"] != wanted:
        return RedirectResponse("/app", 303)
    host = {"mode": "hosted", "apiRoot": f"/api/labs/{lab['id']}/vaccine-cases" if lab else "/api/none",
            "headers": {"X-Helios-CSRF": ctx.user["csrf"]}, "advanced": "#record", "links": app.links(),
            "deployment": s.public(), "lab": lab, "labs": labs,
            "user": {"email": ctx.user["email"], "name": ctx.user["display_name"],
                     "verified": ctx.user["email_verified"]},
            "purposes": list(config.PURPOSES),
            "text": {"saved": "saved to " + (lab["name"] if lab else "the workspace"),
                     "unreachable": "Could not reach Helios. Check your connection and try again.",
                     "kept": "Files and drafts are stored in your lab's private hosted workspace, visible only "
                             "to its members.",
                     "searched": "The search runs on the Helios server over its own library. Nothing is sent to "
                                 "any other service."}}
    return app.studio_page(host)


def me(ctx):
    with ctx.db.tenant(ctx.user["user_id"]) as conn:
        labs = _labs(conn, ctx.user["user_id"])
    return {"user": {"email": ctx.user["email"], "name": ctx.user["display_name"],
                     "verified": ctx.user["email_verified"]}, "labs": labs, "deployment": ctx.settings.public()}


def lab_create(ctx):
    name = ctx.data().get("name")
    if not isinstance(name, str) or not 2 <= len(name.strip()) <= 80 or not name.isprintable() or intake.scan_value(name):
        raise Halt(400, "Give the workspace a name of 2 to 80 characters, without identifying details.")
    with ctx.db.tenant(ctx.user["user_id"]) as conn:
        lab = conn.execute("select core.create_lab(%s) as id", (name.strip(),)).fetchone()["id"]
    return {"id": str(lab), "name": name.strip(), "role": "owner", "data_class": "synthetic_only"}


def lab_view(ctx):
    with ctx.db.tenant(ctx.user["user_id"], ctx.lab) as conn:
        role = ctx.app.member(ctx, conn)
        lab = conn.execute("select id, name, data_class, max_cases, max_bytes from core.labs where id = %s",
                           (ctx.lab,)).fetchone()
        members = conn.execute(
            "select u.id, u.email, u.display_name, m.role, m.expires_at, m.revoked_at from core.memberships m "
            "join core.users u on u.id = m.user_id where m.lab_id = %s order by m.created_at", (ctx.lab,)).fetchall()
        used = conn.execute("select count(*) as cases, coalesce(sum(bytes), 0) as bytes from ws.cases "
                            "where lab_id = %s", (ctx.lab,)).fetchone()
    return {"lab": lab, "role": role, "members": members if role in ("owner", "reviewer") else [],
            "usage": used}


def lab_invite(ctx):
    role = ctx.data().get("role")
    hours = ctx.data().get("hours", 72)
    if role not in ("reviewer", "member", "viewer") or type(hours) is not int or not 1 <= hours <= 24 * 14:
        raise Halt(400, "Choose a role and how long the invitation stays valid.")
    raw = security.token()
    with ctx.db.tenant(ctx.user["user_id"], ctx.lab) as conn:
        ctx.app.member(ctx, conn, roles=("owner",))
        conn.execute("insert into core.invites (token_sha256, lab_id, role, created_by, expires_at) values "
                     "(%s, %s, %s, %s, now() + make_interval(hours => %s))",
                     (security.sha(raw), ctx.lab, role, ctx.user["user_id"], hours))
        conn.execute("insert into core.audit (lab_id, actor, action, object_type, detail, request_id) values "
                     "(%s, %s, 'invite.create', 'invite', %s, %s)",
                     (ctx.lab, ctx.user["user_id"], json.dumps({"role": role, "hours": hours}), ctx.request_id))
    return {"invite": raw, "role": role, "hours": hours}


def invite_accept(ctx):
    raw = ctx.data().get("invite")
    if not isinstance(raw, str) or not 20 <= len(raw) <= 100:
        raise Halt(400, "This invitation is no longer valid.")
    with ctx.db.tenant(ctx.user["user_id"]) as conn:
        lab = conn.execute("select core.accept_invite(%s) as id", (security.sha(raw),)).fetchone()["id"]
    return {"lab": str(lab)}


def member_change(ctx):
    """Revoke a membership, or set when it expires. Owners only."""
    target = _uuid(ctx.params["user"])
    data = ctx.data()
    if target is None:
        raise Halt(404, "Not found")
    with ctx.db.tenant(ctx.user["user_id"], ctx.lab) as conn:
        ctx.app.member(ctx, conn, roles=("owner",))
        if data.get("action") == "revoke":
            if target == str(ctx.user["user_id"]):
                raise Halt(409, "An owner cannot revoke their own membership. Close the workspace instead.")
            done = conn.execute("update core.memberships set revoked_at = now() where lab_id = %s and user_id = %s "
                                "and revoked_at is null returning user_id", (ctx.lab, target)).fetchone()
        elif data.get("action") == "expire" and type(data.get("hours")) is int and 0 <= data["hours"] <= 24 * 366:
            done = conn.execute("update core.memberships set expires_at = now() + make_interval(hours => %s) "
                                "where lab_id = %s and user_id = %s and role <> 'owner' returning user_id",
                                (data["hours"], ctx.lab, target)).fetchone()
        else:
            raise Halt(400, "Unknown membership change.")
        if done is None:
            raise Halt(404, "Not found")
        conn.execute("insert into core.audit (lab_id, actor, action, object_type, object_ref, request_id) values "
                     "(%s, %s, %s, 'membership', %s, %s)",
                     (ctx.lab, ctx.user["user_id"], "membership." + data["action"], target, ctx.request_id))
    return {"ok": True}


def lab_close(ctx):
    with ctx.db.tenant(ctx.user["user_id"], ctx.lab) as conn:
        ctx.app.member(ctx, conn, roles=("owner",))
        conn.execute("select core.close_lab()")
    return {"closed": True}


def lab_audit(ctx):
    with ctx.db.tenant(ctx.user["user_id"], ctx.lab) as conn:
        ctx.app.member(ctx, conn, roles=("owner", "reviewer"))
        rows = conn.execute("select at, actor, action, object_type, object_ref, detail from core.audit "
                            "where lab_id = %s order by id desc limit 200", (ctx.lab,)).fetchall()
    return {"events": rows}


# ---------------------------------------------------------------- handlers: a lab's cases
@contextlib.contextmanager
def _tenant(ctx, write=False, roles=None):
    """One transaction as this user in this lab, with the role checked before the handler runs."""
    with ctx.db.tenant(ctx.user["user_id"], ctx.lab) as conn:
        ctx.app.member(ctx, conn, write, roles)
        yield conn


def case_list(ctx):
    with _tenant(ctx) as conn:
        return {"cases": cases.list_cases(conn, ctx.lab)}


def case_sample(ctx):
    with _tenant(ctx, write=True) as conn:
        case_id = cases.open_sample(conn, ctx.settings, ctx.lab, ctx.user["user_id"], ctx.request_id)
    return {"meta": {"case_id": case_id}}


def case_import(ctx):
    with _import_slot(ctx.app), _tenant(ctx, write=True) as conn:
        body = cases.import_case(conn, ctx.settings, ctx.lab, ctx.user["user_id"], ctx.data(), ctx.request_id,
                                 role=ctx.role)
        return Response(body, media_type="application/json")


def case_load(ctx):
    with _tenant(ctx) as conn:
        def extend(hosted):
            hosted["contribution"] = contributions.case_state(conn, ctx.settings, ctx.lab, hosted)
        stored = cases.load_stored(conn, ctx.lab, ctx.params["case_id"], ctx.role, extend)
        if stored is not None:                   # already described for this version: answer straight from it
            return Response(stored, media_type="application/json")
        data = cases.load(conn, ctx.settings, ctx.lab, ctx.params["case_id"], ctx.role)
        extend(data["hosted"])
        return data


def case_draft(ctx):
    with _tenant(ctx, write=True) as conn:
        return cases.save_draft(conn, ctx.settings, ctx.lab, ctx.user["user_id"], ctx.params["case_id"],
                                ctx.data(), ctx.request_id)


def case_ask(ctx):
    with _tenant(ctx) as conn:
        return cases.ask(conn, ctx.settings, ctx.lab, ctx.params["case_id"], ctx.data())


def case_freeze(ctx):
    with _tenant(ctx, write=True) as conn:
        served = contributions.serving_status(conn)
        return cases.freeze(conn, ctx.settings, ctx.lab, ctx.user["user_id"], ctx.params["case_id"], ctx.data(),
                            served, ctx.request_id)


def case_outcomes(ctx):
    with _tenant(ctx, write=True) as conn:
        return cases.attach_outcomes(conn, ctx.settings, ctx.lab, ctx.user["user_id"], ctx.params["case_id"],
                                     ctx.data(), ctx.request_id)


def case_record(ctx):
    with _tenant(ctx) as conn:
        record = cases.export_record(conn, ctx.settings, ctx.lab, ctx.user["user_id"], ctx.params["case_id"],
                                     ctx.request_id)
    return Response(json.dumps(record, indent=1, default=str), media_type="application/json",
                    headers={"Content-Disposition": 'attachment; filename="helios-case-record.json"'})


def case_delete(ctx):
    with _tenant(ctx, write=True, roles=("owner", "reviewer")) as conn:
        return cases.delete(conn, ctx.lab, ctx.params["case_id"])


# ---------------------------------------------------------------- handlers: contributions
def contribution_preview(ctx):
    with _tenant(ctx, write=True) as conn:
        return contributions.preview(conn, ctx.settings, ctx.lab, ctx.params["case_id"])


def contribution_prepare(ctx):
    with _tenant(ctx, write=True) as conn:
        return contributions.prepare(conn, ctx.settings, ctx.lab, ctx.user["user_id"], ctx.params["case_id"],
                                     ctx.data(), ctx.request_id)


def contribution_list(ctx):
    with _tenant(ctx) as conn:
        return contributions.list_for_lab(conn, ctx.settings, ctx.lab)


def contribution_review(ctx):
    with _tenant(ctx, write=True, roles=("owner", "reviewer")) as conn:
        return contributions.review(conn, ctx.settings, ctx.lab, ctx.user["user_id"], ctx.params["request"],
                                    ctx.data(), ctx.request_id)


def contribution_withdraw(ctx):
    with _tenant(ctx, write=True, roles=("owner", "reviewer")) as conn:
        return contributions.withdraw(conn, ctx.settings, ctx.lab, ctx.user["user_id"], ctx.params["receipt"],
                                      ctx.data(), ctx.request_id)


def authorization_record(ctx):
    with _tenant(ctx, write=True, roles=("owner",)) as conn:
        return contributions.record_authorization(conn, ctx.lab, ctx.user["user_id"], ctx.data(), ctx.request_id)


def public_status(ctx):
    """What anyone may know: which model orders targets, and suppressed counts of contributed data."""
    with ctx.db.tx() as conn:
        rows = {r["key"]: r["value"] for r in conn.execute("select key, value from core.public_stats")}
    return {"ranking": rows.get("ranking", contributions.BINDING_ONLY),
            "contributions": rows.get("contributions", {"status": "insufficient data"}),
            "deployment": ctx.settings.public()}


def create_app(settings=None):
    helios = Helios(settings)
    r = helios.route
    lab, case = "/api/labs/{lab}", "/api/labs/{lab}/vaccine-cases/{case_id}"
    routes = [
        r("/healthz", healthz), r("/readyz", readyz),
        r("/", home), r("/workspace/{name}", workspace_asset), r("/app", workspace),
        r("/demo", demo_home), r("/demo/sample-map", demo_map_page),
        r("/api/demo/sample-map", demo_map, auth="demo"),
        r("/api/demo/sample-map/{a}", demo_map, auth="demo"),
        r("/api/demo/sample-map/{a}", demo_map, ("POST",), "demo"),
        r("/api/demo/sample-map/{a}/{b}", demo_map, ("POST",), "demo"),
        r("/studio/dm-sans.woff2", font), r("/about/{page}", about), r("/sample/{name}", sample),
        r("/api/public/status", public_status),
        r("/auth/login", login), r("/auth/callback", callback),
        r("/auth/logout", logout, ("POST",), "session"),
        r("/api/demo/vaccine-cases", demo_list, auth="demo"),
        r("/api/demo/vaccine-cases/open-demo", demo_open, ("POST",), "demo", 2),
        r("/api/demo/vaccine-cases/studio-import", demo_import, ("POST",), "demo", 6),
        r("/api/demo/vaccine-cases/{case_id}/studio", demo_load, auth="demo"),
        r("/api/demo/vaccine-cases/{case_id}/studio-drafts", demo_draft, ("POST",), "demo"),
        r("/api/demo/vaccine-cases/{case_id}/studio-ask", demo_ask, ("POST",), "demo"),
        r("/api/demo/reset", demo_reset, ("POST",), "demo"),
        r("/api/me", me, auth="session"),
        r("/api/labs", lab_create, ("POST",), "session", 4),
        r("/api/invites/accept", invite_accept, ("POST",), "session", 4),
        r(lab, lab_view, auth="lab"),
        r(lab + "/invites", lab_invite, ("POST",), "lab", 4),
        r(lab + "/members/{user}", member_change, ("POST",), "lab"),
        r(lab + "/close", lab_close, ("POST",), "lab", 4),
        r(lab + "/audit", lab_audit, auth="lab"),
        r(lab + "/vaccine-cases", case_list, auth="lab"),
        r(lab + "/vaccine-cases/open-demo", case_sample, ("POST",), "lab", 2),
        r(lab + "/vaccine-cases/studio-import", case_import, ("POST",), "lab", 6),
        r(case + "/studio", case_load, auth="lab"),
        r(case + "/studio-drafts", case_draft, ("POST",), "lab"),
        r(case + "/studio-ask", case_ask, ("POST",), "lab"),
        r(case + "/freeze", case_freeze, ("POST",), "lab", 2),
        r(case + "/outcomes", case_outcomes, ("POST",), "lab", 4),
        r(case + "/record", case_record, auth="lab"),
        r(case + "/delete", case_delete, ("POST",), "lab", 2),
        r(case + "/contribution/preview", contribution_preview, ("POST",), "lab", 2),
        r(case + "/contribution", contribution_prepare, ("POST",), "lab", 4),
        r(lab + "/contributions", contribution_list, auth="lab"),
        r(lab + "/contributions/{request}/review", contribution_review, ("POST",), "lab", 4),
        r(lab + "/receipts/{receipt}/withdraw", contribution_withdraw, ("POST",), "lab", 4),
        r(lab + "/authorizations", authorization_record, ("POST",), "lab", 4),
    ]
    if helios.idp is not None:
        routes += [r("/dev-idp/.well-known/openid-configuration", idp_metadata), r("/dev-idp/jwks", idp_jwks),
                   r("/dev-idp/authorize", idp_authorize), r("/dev-idp/token", idp_token, ("POST",))]

    async def not_found(request, exc):
        log("request", method=request.method, route="(unmatched)", status=404)
        return _json({"error": "Not found"}, 404, security.base_headers(helios.settings.secure_cookies))

    async def method_not_allowed(request, exc):
        log("request", method=request.method, route="(unmatched)", status=405)
        return _json({"error": "Not found"}, 404, security.base_headers(helios.settings.secure_cookies))

    app = Starlette(routes=routes, exception_handlers={404: not_found, 405: method_not_allowed})
    app.state.helios = helios
    return app


ROUTES = "see create_app: the list above is the whole interface"
