"""Settings for the hosted service, read once from the environment and validated before anything starts.

Production fails closed: a development sign-in fixture, a plain-HTTP origin, a missing secret, or a data gate
switched on without its documented reviews stops the process with a list of what is wrong.
"""
import os
from dataclasses import dataclass, field

ENVIRONMENTS = ("development", "test", "production")
PURPOSES = ("quality_review", "model_evaluation", "model_training")
TERMS_VERSION = "helios-contribution-terms/2026-12-draft-1"


class ConfigError(RuntimeError):
    pass


def _flag(env, name, default="off", choices=("off", "on")):
    value = env.get(name, default).strip().lower()
    if value not in choices:
        raise ConfigError(f"{name} must be one of {', '.join(choices)}")
    return value


def _number(env, name, default, low, high):
    try:
        value = int(env.get(name, default))
    except ValueError:
        raise ConfigError(f"{name} must be a whole number") from None
    if not low <= value <= high:
        raise ConfigError(f"{name} must be between {low} and {high}")
    return value


@dataclass(frozen=True)
class Settings:
    env: str = "development"
    base_url: str = "http://127.0.0.1:8080"
    database_url: str = ""
    worker_database_url: str = ""
    operator_database_url: str = ""
    owner_database_url: str = ""
    secret_key: str = ""
    linkage_key: str = ""
    oidc_issuer: str = ""
    oidc_client_id: str = ""
    oidc_client_secret: str = ""
    oidc_dev_fixture: bool = False
    # Four independent gates.
    gate_public_demo: str = "on"
    gate_real_data: str = "off"
    gate_contributions: str = "off"        # off | synthetic | on
    gate_model_promotion: str = "off"
    reviews: dict = field(default_factory=dict)
    contact_email: str = ""
    operator_name: str = ""
    local_download_url: str = ""           # where this operator publishes Helios-Studio.zip; empty = not published
    local_download_sha256: str = ""
    max_upload_bytes: int = 5 * 1024 * 1024
    max_targets: int = 1000
    max_body_bytes: int = 6 * 1024 * 1024
    session_hours: int = 12
    demo_dir: str = ""
    workspace_runtime: str = ""
    demo_ttl_minutes: int = 60
    demo_max_sandboxes: int = 400
    scratch_dir: str = ""
    model_dir: str = ""
    min_new_outcomes: int = 0
    request_timeout_seconds: int = 20
    rate_per_minute: int = 240
    import_concurrency: int = 2
    pool_size: int = 8
    db_tls: str = "require"                # require | internal
    # Retention. The public deletion and privacy pages print these same numbers.
    session_grace_days: int = 7            # how long an expired or signed-out session row is kept
    lab_grace_days: int = 30               # how long a closed workspace is kept before its cases are removed
    audit_days: int = 400                  # how long audit events are kept
    backup_days: int = 35                  # how long an encrypted backup is kept

    @property
    def production(self):
        return self.env == "production"

    @property
    def secure_cookies(self):
        return self.base_url.startswith("https://")

    def public(self):
        """What a page may know about this deployment. No secrets, no addresses of internal services."""
        return {"env": self.env, "gates": {"public_demo": self.gate_public_demo, "real_data": self.gate_real_data,
                                           "contributions": self.gate_contributions,
                                           "model_promotion": self.gate_model_promotion},
                "contact_email": self.contact_email, "operator_name": self.operator_name,
                "limits": {"max_upload_bytes": self.max_upload_bytes, "max_targets": self.max_targets},
                "terms_version": TERMS_VERSION, "sign_in": bool(self.oidc_issuer)}


REVIEW_KEYS = ("institutional", "privacy", "security", "rights")
DEV_SECRET = "development-only-secret-key-never-use-in-production"
# Every secret in hosted/deploy/dev.env.example carries one of these. They are published in this repository,
# so anyone can read them: production refuses a secret or a database address that contains one.
PUBLISHED_EXAMPLE_MARKS = ("dev-only-", "devonly-", "dev-client-secret", "development-only-")
SECRET_SETTINGS = (("HELIOS_SECRET_KEY", "secret_key"), ("HELIOS_LINKAGE_KEY", "linkage_key"),
                   ("HELIOS_OIDC_CLIENT_SECRET", "oidc_client_secret"), ("HELIOS_DATABASE_URL", "database_url"),
                   ("HELIOS_WORKER_DATABASE_URL", "worker_database_url"),
                   ("HELIOS_OPERATOR_DATABASE_URL", "operator_database_url"),
                   ("HELIOS_OWNER_DATABASE_URL", "owner_database_url"))


def problems(s):
    """Everything that makes this configuration unsafe to run. Empty means it may start."""
    out = []
    if s.env not in ENVIRONMENTS:
        out.append(f"HELIOS_ENV must be one of {', '.join(ENVIRONMENTS)}")
    if not s.database_url:
        out.append("HELIOS_DATABASE_URL is required")
    if len(s.secret_key) < 32:
        out.append("HELIOS_SECRET_KEY must be at least 32 characters")
    if s.gate_real_data == "on":
        missing = [k for k in REVIEW_KEYS if not s.reviews.get(k)]
        if missing:
            out.append("HELIOS_GATE_REAL_DATA=on needs a documented review reference for: " + ", ".join(missing))
    if s.gate_contributions == "on":
        if s.gate_real_data != "on":
            out.append("HELIOS_GATE_CONTRIBUTIONS=on requires HELIOS_GATE_REAL_DATA=on; use 'synthetic' for rehearsals")
        if not s.reviews.get("contribution_program"):
            out.append("HELIOS_GATE_CONTRIBUTIONS=on needs HELIOS_REVIEW_CONTRIBUTION_PROGRAM")
        if len(s.linkage_key) < 32:
            out.append("HELIOS_GATE_CONTRIBUTIONS=on needs HELIOS_LINKAGE_KEY (at least 32 characters, kept apart "
                       "from HELIOS_SECRET_KEY so sessions can be rotated without breaking withdrawal)")
    if s.gate_model_promotion == "on" and not s.reviews.get("model_promotion"):
        out.append("HELIOS_GATE_MODEL_PROMOTION=on needs HELIOS_REVIEW_MODEL_PROMOTION")
    if s.local_download_url and not s.local_download_url.startswith("https://") and (
            s.production or not s.local_download_url.startswith("http://127.0.0.1")):
        out.append("HELIOS_LOCAL_DOWNLOAD_URL must be an https:// address")
    if any(c in s.local_download_url for c in "\"'<> \\"):
        out.append("HELIOS_LOCAL_DOWNLOAD_URL contains a character that is not allowed in a link")
    if s.local_download_sha256 and not (len(s.local_download_sha256) == 64
                                        and all(c in "0123456789abcdef" for c in s.local_download_sha256)):
        out.append("HELIOS_LOCAL_DOWNLOAD_SHA256 must be 64 lowercase hexadecimal characters")
    if s.local_download_sha256 and not s.local_download_url:
        out.append("HELIOS_LOCAL_DOWNLOAD_SHA256 is set without HELIOS_LOCAL_DOWNLOAD_URL")
    if s.production:
        if s.oidc_dev_fixture:
            out.append("the development sign-in fixture is refused in production")
        if not s.base_url.startswith("https://"):
            out.append("HELIOS_BASE_URL must be an https:// origin in production")
        if s.secret_key == DEV_SECRET:
            out.append("HELIOS_SECRET_KEY is the development default")
        for name, attribute in SECRET_SETTINGS:
            if any(mark in getattr(s, attribute) for mark in PUBLISHED_EXAMPLE_MARKS):
                out.append(f"{name} is a published development example; generate a new value for production")
        if s.oidc_issuer or s.oidc_client_id or s.oidc_client_secret:
            if not s.oidc_issuer.startswith("https://"):
                out.append("HELIOS_OIDC_ISSUER must be an https:// issuer in production")
            if not (s.oidc_client_id and s.oidc_client_secret):
                out.append("HELIOS_OIDC_CLIENT_ID and HELIOS_OIDC_CLIENT_SECRET are required with HELIOS_OIDC_ISSUER")
        else:
            # No sign-in at all: a demonstration-only instance. It has no lab workspaces, so nothing that
            # needs one may be on, and it must at least offer the demonstration.
            if s.gate_real_data == "on":
                out.append("HELIOS_GATE_REAL_DATA=on needs sign-in (HELIOS_OIDC_ISSUER, client id and secret)")
            if s.gate_contributions != "off":
                out.append(f"HELIOS_GATE_CONTRIBUTIONS={s.gate_contributions} needs sign-in "
                           "(HELIOS_OIDC_ISSUER, client id and secret)")
            if s.gate_public_demo != "on":
                out.append("this instance has neither sign-in nor the public demonstration, so it would offer nothing")
        if not s.contact_email or not s.operator_name:
            out.append("HELIOS_CONTACT_EMAIL and HELIOS_OPERATOR_NAME are required in production")
        if s.db_tls != "internal" and "sslmode=" not in s.database_url:
            out.append("HELIOS_DATABASE_URL needs sslmode=verify-full (or set HELIOS_DB_TLS=internal for a "
                       "database reachable only on the private container network)")
    return out


def load(env=None):
    env = os.environ if env is None else env
    try:
        s = Settings(
            env=env.get("HELIOS_ENV", "development").strip().lower(),
            base_url=env.get("HELIOS_BASE_URL", "http://127.0.0.1:8080").rstrip("/"),
            database_url=env.get("HELIOS_DATABASE_URL", ""),
            worker_database_url=env.get("HELIOS_WORKER_DATABASE_URL", ""),
            operator_database_url=env.get("HELIOS_OPERATOR_DATABASE_URL", ""),
            owner_database_url=env.get("HELIOS_OWNER_DATABASE_URL", ""),
            secret_key=env.get("HELIOS_SECRET_KEY", ""),
            linkage_key=env.get("HELIOS_LINKAGE_KEY", ""),
            oidc_issuer=env.get("HELIOS_OIDC_ISSUER", "").rstrip("/"),
            oidc_client_id=env.get("HELIOS_OIDC_CLIENT_ID", ""),
            oidc_client_secret=env.get("HELIOS_OIDC_CLIENT_SECRET", ""),
            oidc_dev_fixture=_flag(env, "HELIOS_OIDC_DEV_FIXTURE") == "on",
            gate_public_demo=_flag(env, "HELIOS_GATE_PUBLIC_DEMO", "on"),
            gate_real_data=_flag(env, "HELIOS_GATE_REAL_DATA"),
            gate_contributions=_flag(env, "HELIOS_GATE_CONTRIBUTIONS", "off", ("off", "synthetic", "on")),
            gate_model_promotion=_flag(env, "HELIOS_GATE_MODEL_PROMOTION"),
            reviews={k: env.get("HELIOS_REVIEW_" + k.upper(), "").strip()
                     for k in REVIEW_KEYS + ("contribution_program", "model_promotion")},
            contact_email=env.get("HELIOS_CONTACT_EMAIL", "").strip(),
            operator_name=env.get("HELIOS_OPERATOR_NAME", "").strip(),
            local_download_url=env.get("HELIOS_LOCAL_DOWNLOAD_URL", "").strip(),
            local_download_sha256=env.get("HELIOS_LOCAL_DOWNLOAD_SHA256", "").strip().lower(),
            max_upload_bytes=_number(env, "HELIOS_MAX_UPLOAD_BYTES", 5 * 1024 * 1024, 1024, 20 * 1024 * 1024),
            max_targets=_number(env, "HELIOS_MAX_TARGETS", 1000, 1, 1000),
            max_body_bytes=_number(env, "HELIOS_MAX_BODY_BYTES", 6 * 1024 * 1024, 1024, 24 * 1024 * 1024),
            session_hours=_number(env, "HELIOS_SESSION_HOURS", 12, 1, 24 * 14),
            demo_dir=env.get("HELIOS_DEMO_DIR", ""),
            workspace_runtime=env.get("HELIOS_WORKSPACE_RUNTIME", ""),
            demo_ttl_minutes=_number(env, "HELIOS_DEMO_TTL_MINUTES", 60, 1, 24 * 60),
            demo_max_sandboxes=_number(env, "HELIOS_DEMO_MAX_SANDBOXES", 400, 1, 20000),
            scratch_dir=env.get("HELIOS_SCRATCH_DIR", ""),
            model_dir=env.get("HELIOS_MODEL_DIR", ""),
            min_new_outcomes=_number(env, "HELIOS_MIN_NEW_OUTCOMES", 0, 0, 10 ** 6),
            request_timeout_seconds=_number(env, "HELIOS_REQUEST_TIMEOUT_SECONDS", 20, 1, 120),
            rate_per_minute=_number(env, "HELIOS_RATE_PER_MINUTE", 240, 10, 100000),
            import_concurrency=_number(env, "HELIOS_IMPORT_CONCURRENCY", 2, 1, 32),
            pool_size=_number(env, "HELIOS_POOL_SIZE", 8, 1, 64),
            db_tls=_flag(env, "HELIOS_DB_TLS", "require", ("require", "internal")),
            session_grace_days=_number(env, "HELIOS_SESSION_GRACE_DAYS", 7, 0, 90),
            lab_grace_days=_number(env, "HELIOS_LAB_GRACE_DAYS", 30, 0, 365),
            audit_days=_number(env, "HELIOS_AUDIT_DAYS", 400, 30, 3660),
            backup_days=_number(env, "HELIOS_BACKUP_DAYS", 35, 1, 400),
        )
    except ConfigError:
        raise
    found = problems(s)
    if found:
        raise ConfigError("Helios will not start:\n  - " + "\n  - ".join(found))
    return s
