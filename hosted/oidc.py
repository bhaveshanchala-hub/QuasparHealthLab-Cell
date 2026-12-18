"""OpenID Connect sign-in: authorization code with PKCE, with the ID token verified on the server.

The browser never supplies an identity. The server exchanges the one-time code itself, checks the token's
signature against the provider's published keys, and checks issuer, audience, expiry and the nonce it issued.
"""
import base64
import hashlib
import secrets
from urllib.parse import urlencode

import httpx
import jwt

ALGORITHMS = ("RS256", "PS256", "ES256", "EdDSA")


class SignInError(Exception):
    pass


def pkce():
    verifier = secrets.token_urlsafe(48)
    challenge = base64.urlsafe_b64encode(hashlib.sha256(verifier.encode()).digest()).rstrip(b"=").decode()
    return verifier, challenge


class HttpChannel:
    """Talks to a real provider over HTTPS (plain HTTP is possible only outside production)."""

    def __init__(self, require_https):
        self.require_https = require_https
        self.client = httpx.Client(timeout=10, follow_redirects=False)
        self._jwks = {}

    def _check(self, url):
        if self.require_https and not url.startswith("https://"):
            raise SignInError("provider endpoint is not https")
        return url

    def get_json(self, url):
        r = self.client.get(self._check(url))
        r.raise_for_status()
        return r.json()

    def post_form(self, url, data):
        r = self.client.post(self._check(url), data=data)
        if r.status_code != 200:
            raise SignInError("code exchange refused")
        return r.json()

    def signing_key(self, jwks_uri, id_token):
        client = self._jwks.get(jwks_uri)
        if client is None:
            client = self._jwks[jwks_uri] = jwt.PyJWKClient(self._check(jwks_uri), cache_keys=True, lifespan=3600)
        return client.get_signing_key_from_jwt(id_token).key


class Provider:
    def __init__(self, issuer, client_id, client_secret, redirect_uri, channel):
        self.issuer, self.client_id, self.client_secret = issuer, client_id, client_secret
        self.redirect_uri, self.channel = redirect_uri, channel
        self._meta = None

    def metadata(self):
        if self._meta is None:
            meta = self.channel.get_json(self.issuer + "/.well-known/openid-configuration")
            if meta.get("issuer", "").rstrip("/") != self.issuer:
                raise SignInError("issuer mismatch in provider metadata")
            for key in ("authorization_endpoint", "token_endpoint", "jwks_uri"):
                if not isinstance(meta.get(key), str):
                    raise SignInError("incomplete provider metadata")
            self._meta = meta
        return self._meta

    def authorization_url(self, state, nonce, challenge, browser_base=None):
        endpoint = self.metadata()["authorization_endpoint"]
        if browser_base:
            endpoint = browser_base + endpoint[len(self.issuer):]
        query = {"response_type": "code", "client_id": self.client_id, "redirect_uri": self.redirect_uri,
                 "scope": "openid email profile", "state": state, "nonce": nonce,
                 "code_challenge": challenge, "code_challenge_method": "S256"}
        return endpoint + "?" + urlencode(query)

    def redeem(self, code, verifier, nonce):
        """Exchange the code and return verified claims. Any doubt is a refusal."""
        meta = self.metadata()
        try:
            body = self.channel.post_form(meta["token_endpoint"], {
                "grant_type": "authorization_code", "code": code, "redirect_uri": self.redirect_uri,
                "client_id": self.client_id, "client_secret": self.client_secret, "code_verifier": verifier})
            raw = body.get("id_token")
            if not isinstance(raw, str):
                raise SignInError("no id_token")
            key = self.channel.signing_key(meta["jwks_uri"], raw)
            claims = jwt.decode(raw, key, algorithms=list(ALGORITHMS), audience=self.client_id,
                                issuer=meta["issuer"], options={"require": ["exp", "iat", "sub", "aud", "iss"]},
                                leeway=30)
        except SignInError:
            raise
        except Exception as exc:  # signature, expiry, audience, network: all the same answer
            raise SignInError("sign-in could not be verified") from exc
        if not secrets.compare_digest(str(claims.get("nonce", "")), nonce):
            raise SignInError("nonce mismatch")
        email = claims.get("email")
        if not isinstance(email, str) or "@" not in email or len(email) > 254:
            raise SignInError("the provider did not supply an email address")
        return {"issuer": meta["issuer"], "subject": str(claims["sub"])[:255], "email": email.lower(),
                "email_verified": claims.get("email_verified") is True,
                "name": str(claims.get("name") or "")[:120]}
