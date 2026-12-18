"""A development sign-in fixture. It is NOT an identity provider and it refuses to exist in production.

It issues real signed ID tokens for a fixed set of invented researchers so the whole sign-in path (state,
PKCE, code exchange, signature, issuer, audience, nonce) is exercised without an external service.
"""
import base64
import hashlib
import json
import os
import time
from pathlib import Path

import jwt
from cryptography.hazmat.primitives import serialization
from cryptography.hazmat.primitives.asymmetric import rsa

from . import security
from .oidc import SignInError

USERS = {
    "ada": {"email": "ada@lab-one.example", "name": "Ada (fixture)", "email_verified": True},
    "ben": {"email": "ben@lab-one.example", "name": "Ben (fixture)", "email_verified": True},
    "chen": {"email": "chen@lab-two.example", "name": "Chen (fixture)", "email_verified": True},
    "dana": {"email": "dana@lab-two.example", "name": "Dana (fixture)", "email_verified": True},
    "fay": {"email": "fay@lab-three.example", "name": "Fay (fixture)", "email_verified": True},
    "gus": {"email": "gus@lab-three.example", "name": "Gus (fixture)", "email_verified": True},
    "eve": {"email": "eve@unverified.example", "name": "Eve (unverified fixture)", "email_verified": False},
}


class DevIdP:
    def __init__(self, settings, issuer, key_file):
        if settings.production or not settings.oidc_dev_fixture:
            raise RuntimeError("The development sign-in fixture is refused in production.")
        self.issuer, self.secret, self.client_id = issuer, settings.secret_key, settings.oidc_client_id
        self.key = self._load_key(Path(key_file))
        self.kid = hashlib.sha256(self.public_pem()).hexdigest()[:16]

    @staticmethod
    def _load_key(path):
        # Several worker processes share one key: the first to start writes it, the others read it.
        if not path.exists():
            pem = rsa.generate_private_key(65537, 2048).private_bytes(
                serialization.Encoding.PEM, serialization.PrivateFormat.PKCS8, serialization.NoEncryption())
            path.parent.mkdir(parents=True, exist_ok=True)
            try:
                fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
                with os.fdopen(fd, "wb") as handle:
                    handle.write(pem)
            except FileExistsError:
                time.sleep(0.2)
        return serialization.load_pem_private_key(path.read_bytes(), None)

    def public_pem(self):
        return self.key.public_key().public_bytes(serialization.Encoding.PEM,
                                                  serialization.PublicFormat.SubjectPublicKeyInfo)

    def metadata(self):
        return {"issuer": self.issuer, "authorization_endpoint": self.issuer + "/authorize",
                "token_endpoint": self.issuer + "/token", "jwks_uri": self.issuer + "/jwks",
                "response_types_supported": ["code"], "subject_types_supported": ["public"],
                "id_token_signing_alg_values_supported": ["RS256"],
                "code_challenge_methods_supported": ["S256"]}

    def jwks(self):
        numbers = self.key.public_key().public_numbers()

        def b64(n):
            raw = n.to_bytes((n.bit_length() + 7) // 8, "big")
            return base64.urlsafe_b64encode(raw).rstrip(b"=").decode()
        return {"keys": [{"kty": "RSA", "use": "sig", "alg": "RS256", "kid": self.kid,
                          "n": b64(numbers.n), "e": b64(numbers.e)}]}

    def issue_code(self, user, nonce, challenge, redirect_uri):
        if user not in USERS:
            raise SignInError("unknown fixture user")
        body = json.dumps({"u": user, "n": nonce, "c": challenge, "r": redirect_uri,
                           "x": int(time.time()) + 120}, separators=(",", ":"))
        packed = base64.urlsafe_b64encode(body.encode()).decode()
        return packed + "." + security.sign(self.secret, "devidp-code:" + packed)

    def token(self, form):
        code = str(form.get("code", ""))
        packed, _, mac = code.rpartition(".")
        if not packed or not security.same(mac, security.sign(self.secret, "devidp-code:" + packed)):
            raise SignInError("bad code")
        data = json.loads(base64.urlsafe_b64decode(packed.encode()))
        verifier = str(form.get("code_verifier", ""))
        challenge = base64.urlsafe_b64encode(hashlib.sha256(verifier.encode()).digest()).rstrip(b"=").decode()
        if (data["x"] < time.time() or not security.same(challenge, data["c"])
                or form.get("redirect_uri") != data["r"] or form.get("client_id") != self.client_id):
            raise SignInError("bad code")
        user = USERS[data["u"]]
        now = int(time.time())
        claims = {"iss": self.issuer, "sub": "fixture-" + data["u"], "aud": self.client_id, "iat": now,
                  "exp": now + 300, "nonce": data["n"], "email": user["email"],
                  "email_verified": user["email_verified"], "name": user["name"]}
        return {"access_token": "fixture", "token_type": "Bearer", "expires_in": 300,
                "id_token": jwt.encode(claims, self.key, algorithm="RS256", headers={"kid": self.kid})}


class InProcessChannel:
    """Lets the app redeem codes from its own fixture without an HTTP call to itself."""

    def __init__(self, idp):
        self.idp = idp

    def get_json(self, url):
        return self.idp.metadata()

    def post_form(self, url, data):
        return self.idp.token(data)

    def signing_key(self, jwks_uri, id_token):
        return self.idp.key.public_key()
