#!/usr/bin/env python3
"""helios_encoder: an optional, local sentence encoder for free-text questions (NumPy only; no network at run time).

    python src/helios_encoder.py status              # is the encoder installed? where?
    python src/helios_encoder.py fetch               # one-time download of the public model files (about 90 MB)
    python src/helios_encoder.py encode "any text"   # prints the first numbers of the vector
    python src/helios_encoder.py selftest            # compares fresh vectors with the vectors saved in the repository

What this is
------------
The evidence search can compare the meaning of a question with the meaning of each library entry. That needs a
sentence encoder. Helios uses the public model sentence-transformers/all-MiniLM-L6-v2 (Apache-2.0) exactly as
released: no fine-tuning. This module runs it with NumPy alone, so the only extra thing to install is the model
itself: three files in a local directory. Nothing is sent anywhere, and after `fetch` no network is used.

It is optional. Without the model files every Helios feature still works; the methods that need the encoder say
that it is not installed, and the search falls back to a method that does not need it.

Where the files live: $HELIOS_ENCODER_DIR if set, otherwise <repository>/.data-cache/encoder (git-ignored).
`fetch` downloads a pinned revision and refuses files whose SHA-256 differs from the values recorded below.
"""

from __future__ import annotations

import hashlib
import json
import os
import struct
import sys
import unicodedata
import urllib.request
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
MODEL = "sentence-transformers/all-MiniLM-L6-v2"
REVISION = "1110a243fdf4706b3f48f1d95db1a4f5529b4d41"
LICENSE = "Apache-2.0"
FILES = {   # the three files the encoder reads, with the SHA-256 each must have
    "config.json": "953f9c0d463486b10a6871cc2fd59f223b2c70184f49815e7efbcab5d8908b41",
    "vocab.txt": "07eced375cec144d27c900241f3e339478dec958f92fddbc551f295c992038a3",
    "model.safetensors": "53aa51172d142c89d9012cce15ae4d6cc0ca6895895114379cacb4fab128d9db",
}
MAX_TOKENS = 256
DIM = 384
DESCRIPTION = (f"{MODEL} ({LICENSE}), revision {REVISION[:12]}, mean pooling, L2-normalized, "
               "used as released: no fine-tuning; run locally with NumPy")


def encoder_dir():
    env = os.environ.get("HELIOS_ENCODER_DIR")
    if env:
        return Path(env)
    return ROOT / ".data-cache" / "encoder"


def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def status(directory=None, verify=False):
    """-> {"installed": bool, "directory": str, "reason": str}. `verify` also checks the file hashes."""
    d = Path(directory) if directory else encoder_dir()
    missing = [f for f in FILES if not (d / f).is_file()]
    if missing:
        return {"installed": False, "directory": str(d),
                "reason": "The optional sentence encoder is not installed (missing " + ", ".join(missing) +
                          "). Install it once with: python src/helios_encoder.py fetch"}
    if verify:
        wrong = [f for f, want in FILES.items() if _sha256(d / f) != want]
        if wrong:
            return {"installed": False, "directory": str(d),
                    "reason": "Encoder files do not match the pinned release: " + ", ".join(wrong)}
    return {"installed": True, "directory": str(d), "reason": ""}


def fetch(directory=None):
    """Download the pinned model files and verify them. The only step that uses the network."""
    d = Path(directory) if directory else encoder_dir()
    d.mkdir(parents=True, exist_ok=True)
    for name, want in FILES.items():
        dest = d / name
        if dest.is_file() and _sha256(dest) == want:
            print(f"  {name}: already present")
            continue
        url = f"https://huggingface.co/{MODEL}/resolve/{REVISION}/{name}"
        tmp = dest.with_suffix(dest.suffix + ".part")
        req = urllib.request.Request(url, headers={"User-Agent": "helios-encoder-fetch"})
        with urllib.request.urlopen(req, timeout=120) as r, open(tmp, "wb") as f:
            while True:
                chunk = r.read(1 << 20)
                if not chunk:
                    break
                f.write(chunk)
        got = _sha256(tmp)
        if got != want:
            tmp.unlink()
            raise RuntimeError(f"{name}: downloaded file has SHA-256 {got}, expected {want}; nothing was installed")
        tmp.replace(dest)
        print(f"  {name}: downloaded and verified")
    (d / "manifest.json").write_text(json.dumps({"model": MODEL, "revision": REVISION, "license": LICENSE,
                                                 "sha256": FILES}, indent=1) + "\n")
    return status(d, verify=True)


# ------------------------------------------------------------------------------------------------- tokenizer
# BERT's uncased tokenizer: clean, lower-case, strip accents, split punctuation, then greedy word pieces.

def _is_punct(ch):
    cp = ord(ch)
    if 33 <= cp <= 47 or 58 <= cp <= 64 or 91 <= cp <= 96 or 123 <= cp <= 126:
        return True
    return unicodedata.category(ch).startswith("P")


def _is_cjk(cp):
    return (0x4E00 <= cp <= 0x9FFF or 0x3400 <= cp <= 0x4DBF or 0x20000 <= cp <= 0x2A6DF or 0x2A700 <= cp <= 0x2B73F
            or 0x2B740 <= cp <= 0x2B81F or 0x2B820 <= cp <= 0x2CEAF or 0xF900 <= cp <= 0xFAFF or 0x2F800 <= cp <= 0x2FA1F)


def basic_tokens(text):
    out = []
    for ch in text:
        cp = ord(ch)
        if cp == 0 or cp == 0xFFFD or (unicodedata.category(ch).startswith("C") and ch not in "\t\n\r"):
            continue
        if ch in " \t\n\r" or unicodedata.category(ch) == "Zs":
            out.append(" ")
        elif _is_cjk(cp):
            out.append(f" {ch} ")
        else:
            out.append(ch)
    words = []
    for w in "".join(out).split():
        w = unicodedata.normalize("NFD", w.lower())
        w = "".join(c for c in w if unicodedata.category(c) != "Mn")
        cur = ""
        for ch in w:
            if _is_punct(ch):
                if cur:
                    words.append(cur)
                words.append(ch)
                cur = ""
            else:
                cur += ch
        if cur:
            words.append(cur)
    return words


class Tokenizer:
    def __init__(self, vocab_path):
        self.vocab = {t.rstrip("\n"): i for i, t in enumerate(open(vocab_path, encoding="utf-8"))}
        self.unk, self.cls, self.sep, self.pad = (self.vocab[t] for t in ("[UNK]", "[CLS]", "[SEP]", "[PAD]"))

    def pieces(self, word):
        if len(word) > 100:
            return [self.unk]
        out, start = [], 0
        while start < len(word):
            end, cur = len(word), None
            while start < end:
                sub = ("##" if start else "") + word[start:end]
                if sub in self.vocab:
                    cur = self.vocab[sub]
                    break
                end -= 1
            if cur is None:
                return [self.unk]
            out.append(cur)
            start = end
        return out

    def ids(self, text, max_tokens=MAX_TOKENS):
        ids = []
        for w in basic_tokens(text or ""):
            ids.extend(self.pieces(w))
            if len(ids) >= max_tokens - 2:
                break
        return [self.cls] + ids[:max_tokens - 2] + [self.sep]


# ----------------------------------------------------------------------------------------------------- model

def _load_safetensors(path):
    with open(path, "rb") as f:
        n = struct.unpack("<Q", f.read(8))[0]
        header = json.loads(f.read(n))
        data = f.read()
    out = {}
    for name, meta in header.items():
        if name == "__metadata__":
            continue
        if meta["dtype"] != "F32":
            continue
        a, b = meta["data_offsets"]
        out[name] = np.frombuffer(data, dtype="<f4", count=(b - a) // 4, offset=a).reshape(meta["shape"])
    return out


def _erf(x):
    # Abramowitz & Stegun 7.1.26 (absolute error below 1.5e-7), vectorized.
    s = np.sign(x)
    a = np.abs(x)
    t = 1.0 / (1.0 + 0.3275911 * a)
    y = 1.0 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * np.exp(-a * a)
    return s * y


def _gelu(x):
    return x * 0.5 * (1.0 + _erf(x / np.sqrt(2.0)))


def _layer_norm(x, w, b, eps):
    m = x.mean(-1, keepdims=True)
    v = ((x - m) ** 2).mean(-1, keepdims=True)
    return (x - m) / np.sqrt(v + eps) * w + b


class Encoder:
    """Sentence encoder. `encode(texts)` -> float32 array (n, 384), each row L2-normalized."""

    def __init__(self, directory=None):
        d = Path(directory) if directory else encoder_dir()
        st = status(d)
        if not st["installed"]:
            raise FileNotFoundError(st["reason"])
        self.directory = d
        self.cfg = json.loads((d / "config.json").read_text())
        self.tok = Tokenizer(d / "vocab.txt")
        self.w = _load_safetensors(d / "model.safetensors")
        self.heads = self.cfg["num_attention_heads"]
        self.layers = self.cfg["num_hidden_layers"]
        self.eps = self.cfg.get("layer_norm_eps", 1e-12)

    def _forward(self, ids, mask):
        w = self.w
        n, t = ids.shape
        x = (w["embeddings.word_embeddings.weight"][ids] + w["embeddings.position_embeddings.weight"][:t][None]
             + w["embeddings.token_type_embeddings.weight"][0][None, None])
        x = _layer_norm(x, w["embeddings.LayerNorm.weight"], w["embeddings.LayerNorm.bias"], self.eps)
        bias = (1.0 - mask)[:, None, None, :] * -1e9
        h = self.heads
        dh = x.shape[-1] // h
        for i in range(self.layers):
            p = f"encoder.layer.{i}."

            def lin(name, v):
                return v @ w[p + name + ".weight"].T + w[p + name + ".bias"]

            q = lin("attention.self.query", x).reshape(n, t, h, dh).transpose(0, 2, 1, 3)
            k = lin("attention.self.key", x).reshape(n, t, h, dh).transpose(0, 2, 3, 1)
            v = lin("attention.self.value", x).reshape(n, t, h, dh).transpose(0, 2, 1, 3)
            a = (q @ k) / np.sqrt(dh) + bias
            a = a - a.max(-1, keepdims=True)
            a = np.exp(a)
            a = a / a.sum(-1, keepdims=True)
            ctx = (a @ v).transpose(0, 2, 1, 3).reshape(n, t, h * dh)
            x = _layer_norm(lin("attention.output.dense", ctx) + x, w[p + "attention.output.LayerNorm.weight"],
                            w[p + "attention.output.LayerNorm.bias"], self.eps)
            y = lin("output.dense", _gelu(lin("intermediate.dense", x)))
            x = _layer_norm(y + x, w[p + "output.LayerNorm.weight"], w[p + "output.LayerNorm.bias"], self.eps)
        m = mask[:, :, None]
        pooled = (x * m).sum(1) / m.sum(1)
        return pooled / np.linalg.norm(pooled, axis=1, keepdims=True)

    def encode(self, texts, batch=16):
        if isinstance(texts, str):
            texts = [texts]
        toks = [self.tok.ids(t) for t in texts]
        order = sorted(range(len(toks)), key=lambda i: len(toks[i]))
        out = np.zeros((len(toks), DIM), dtype=np.float32)
        for s in range(0, len(order), batch):
            idx = order[s:s + batch]
            width = max(len(toks[i]) for i in idx)
            ids = np.full((len(idx), width), self.tok.pad, dtype=np.int64)
            mask = np.zeros((len(idx), width), dtype=np.float32)
            for r, i in enumerate(idx):
                ids[r, :len(toks[i])] = toks[i]
                mask[r, :len(toks[i])] = 1.0
            out[idx] = self._forward(ids, mask).astype(np.float32)
        return out


_CACHED = {}


def get(directory=None):
    """The shared encoder, or None when it is not installed."""
    d = str(Path(directory) if directory else encoder_dir())
    if d not in _CACHED:
        _CACHED[d] = Encoder(d) if status(d)["installed"] else None
    return _CACHED[d]


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    cmd = argv[0] if argv else ""
    if cmd == "status":
        st = status(verify=True)
        print(json.dumps({**st, "model": MODEL, "revision": REVISION, "license": LICENSE}, indent=1))
        return 0
    if cmd == "fetch":
        st = fetch(argv[1] if len(argv) > 1 else None)
        print(json.dumps(st, indent=1))
        return 0 if st["installed"] else 1
    if cmd == "encode" and len(argv) > 1:
        enc = get()
        if enc is None:
            print(status()["reason"])
            return 1
        v = enc.encode([" ".join(argv[1:])])[0]
        print(json.dumps({"dim": int(v.shape[0]), "norm": round(float(np.linalg.norm(v)), 6),
                          "first": [round(float(x), 4) for x in v[:8]]}))
        return 0
    if cmd == "selftest":
        enc = get()
        if enc is None:
            print(status()["reason"])
            return 1
        saved = json.loads((ROOT / "experiments" / "evidence-library-1" / "embeddings.json").read_text())
        qs = {q["id"]: q["question"] for q in json.loads(
            (ROOT / "experiments" / "evidence-library-1" / "questions.json").read_text())["questions"]}
        ids = sorted(saved["questions"])[:40]
        fresh = enc.encode([qs[i] for i in ids])
        old = np.array([saved["questions"][i] for i in ids], dtype=np.float32)
        cos = (fresh * old).sum(1) / np.linalg.norm(old, axis=1)
        print(json.dumps({"compared": len(ids), "min_cosine_with_saved_vectors": round(float(cos.min()), 6)}))
        return 0 if cos.min() > 0.9999 else 1
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
