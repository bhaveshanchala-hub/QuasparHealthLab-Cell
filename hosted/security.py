"""Sessions, request-forgery checks, response headers and rate limits."""
import hashlib
import hmac
import secrets
import threading
import time
from urllib.parse import urlsplit

SESSION_COOKIE = "helios_session"
DEMO_COOKIE = "helios_demo"


def cookie_name(base, secure):
    # The __Host- prefix makes browsers refuse the cookie unless it is Secure, host-only and Path=/.
    return ("__Host-" + base) if secure else base


def token():
    return secrets.token_urlsafe(32)


def sha(value):
    return hashlib.sha256(value.encode("utf-8")).digest()


def sign(secret, value):
    return hmac.new(secret.encode("utf-8"), value.encode("utf-8"), hashlib.sha256).hexdigest()


def same(a, b):
    return hmac.compare_digest(str(a or ""), str(b or ""))


def create_session(conn, user_id, hours):
    raw, csrf = token(), token()
    conn.execute("insert into core.sessions (token_sha256, user_id, csrf, expires_at) "
                 "values (%s, %s, %s, now() + make_interval(hours => %s))", (sha(raw), user_id, csrf, hours))
    return raw, csrf


def read_session(conn, raw):
    """The signed-in user for this cookie, or None. Expired, revoked and disabled all read as signed out."""
    if not raw or len(raw) > 200:
        return None
    return conn.execute(
        "select s.user_id, s.csrf, u.email, u.email_verified, u.display_name, u.is_operator "
        "from core.sessions s join core.users u on u.id = s.user_id "
        "where s.token_sha256 = %s and s.revoked_at is null and s.expires_at > now() and u.disabled_at is null",
        (sha(raw),)).fetchone()


def revoke_session(conn, raw):
    if raw:
        conn.execute("update core.sessions set revoked_at = now() where token_sha256 = %s", (sha(raw),))


def origin_of(url):
    parts = urlsplit(url)
    return f"{parts.scheme}://{parts.netloc}"


def forged(request, base_url):
    """True when a state-changing request did not come from our own page."""
    origin = request.headers.get("origin")
    if origin is not None:
        return origin != origin_of(base_url)
    site = request.headers.get("sec-fetch-site")
    return site is not None and site not in ("same-origin", "none")


def page_headers(nonce, secure):
    policy = ("default-src 'none'; script-src 'nonce-" + nonce + "'; style-src 'nonce-" + nonce + "'; "
              "style-src-attr 'unsafe-inline'; img-src 'self' data:; connect-src 'self'; font-src 'self'; "
              "base-uri 'none'; form-action 'self'; frame-ancestors 'none'")
    return dict(base_headers(secure), **{"Content-Security-Policy": policy})


def base_headers(secure):
    headers = {"Cache-Control": "no-store", "X-Content-Type-Options": "nosniff", "Referrer-Policy": "no-referrer",
               "Cross-Origin-Opener-Policy": "same-origin", "Cross-Origin-Resource-Policy": "same-origin",
               "X-Frame-Options": "DENY",
               "Permissions-Policy": "geolocation=(), camera=(), microphone=(), payment=(), usb=()",
               "Content-Security-Policy": "default-src 'none'; frame-ancestors 'none'; base-uri 'none'"}
    if secure:
        headers["Strict-Transport-Security"] = "max-age=31536000; includeSubDomains"
    return headers


class RateLimit:
    """A token bucket per caller, held in memory and never written anywhere."""

    def __init__(self, per_minute, burst=None):
        self.rate = per_minute / 60.0
        self.burst = burst or max(20, per_minute // 2)
        self.buckets = {}
        self.lock = threading.Lock()

    def allow(self, key, cost=1.0):
        now = time.monotonic()
        with self.lock:
            level, seen = self.buckets.get(key, (self.burst, now))
            level = min(self.burst, level + (now - seen) * self.rate)
            if len(self.buckets) > 50000:
                self.buckets.clear()
            if level < cost:
                self.buckets[key] = (level, now)
                return False
            self.buckets[key] = (level - cost, now)
            return True
