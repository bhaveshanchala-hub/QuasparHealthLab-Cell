"""Models and statistics of cycle-response-1. No data paths here: everything takes arrays.

A treatment is a (drug, dose) pair; a cell is a cell line. Outcomes sit in a treatment x cell matrix with
missing entries. The kernel model is ridge regression whose kernel is a weighted sum of Kronecker terms
K_T (x) K_C, solved by conjugate gradients on the observed entries only.
"""
from __future__ import annotations

import numpy as np


# --------------------------------------------------------------------------- kernels

def tanimoto(a, b):
    """Tanimoto similarity between two sets of binary fingerprints (rows)."""
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    inter = a @ b.T
    union = a.sum(1)[:, None] + b.sum(1)[None, :] - inter
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(union > 0, inter / union, 0.0)


def dose_kernel(a, b, length=1.0):
    """Gaussian on log10 dose."""
    d = np.log10(np.asarray(a, dtype=np.float64))[:, None] - np.log10(np.asarray(b, dtype=np.float64))[None, :]
    return np.exp(-0.5 * (d / length) ** 2)


def cosine_kernel(a, b):
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    na = np.linalg.norm(a, axis=1, keepdims=True)
    nb = np.linalg.norm(b, axis=1, keepdims=True)
    na[na == 0] = 1.0
    nb[nb == 0] = 1.0
    return (a / na) @ (b / nb).T


# --------------------------------------------------------------------------- Kronecker kernel ridge

class KronRidge:
    """r[t, c] ~ sum_m w_m * KT_m[t, .] A KC_m[., c], fitted on the observed entries of r.

    terms: list of (weight, KT_train (T x T), KC_train (C x C)). ``mask`` marks observed entries."""

    def __init__(self, lam, tol=1e-6, max_iter=3000):
        self.lam, self.tol, self.max_iter = float(lam), tol, max_iter
        self.iterations = 0

    def _apply(self, terms, a):
        out = np.zeros_like(a)
        for w, kt, kc in terms:
            out += w * (kt @ a @ kc)
        return out

    def fit(self, terms, r, mask, start=None):
        mask = np.asarray(mask, dtype=bool)
        b = np.where(mask, r, 0.0)
        x = np.zeros_like(b) if start is None else np.where(mask, start, 0.0)

        def op(v):
            return np.where(mask, self._apply(terms, v) + self.lam * v, 0.0)
        res = b - op(x)
        p = res.copy()
        rs = float((res * res).sum())
        b_norm = float(np.sqrt((b * b).sum())) or 1.0
        it = 0
        while it < self.max_iter and np.sqrt(rs) > self.tol * b_norm:
            ap = op(p)
            alpha = rs / float((p * ap).sum())
            x += alpha * p
            res -= alpha * ap
            new = float((res * res).sum())
            p = res + (new / rs) * p
            rs = new
            it += 1
        self.iterations = it
        self.alpha = x
        return self

    def predict(self, cross_terms):
        """cross_terms: list of (weight, KT (T_new x T_train), KC (C_train x C_new)) -> T_new x C_new."""
        out = None
        for w, kt, kc in cross_terms:
            part = w * (kt @ self.alpha @ kc)
            out = part if out is None else out + part
        return out


# --------------------------------------------------------------------------- one-pathway model (exact)

class TreatmentRidge:
    """Kernel ridge over treatments, with an optional single cell covariate a (one pathway's activity):

        r[t, c] ~ g0(t) + a[c] * (gamma + g1(t)),   g0, g1 in the RKHS of KT, ridge on gamma.

    This is the kernel KT (x) 1 + 1 (x) a a' + KT (x) a a' solved exactly on the observed entries, in
    O(T^3) from per-treatment sums; with a=None it is structure and dose alone."""

    def __init__(self, lam):
        self.lam = float(lam)

    def fit(self, kt, r, mask, a=None):
        m = np.asarray(mask, dtype=np.float64)
        r = np.where(mask, r, 0.0)
        t = kt.shape[0]
        n = m.sum(1)
        eye = np.eye(t)
        if a is None:
            self.u = np.linalg.solve(n[:, None] * kt + self.lam * eye, r.sum(1))
            self.gamma, self.v = 0.0, None
            return self
        s, q = m @ a, m @ (a * a)
        rho0, rho1 = r.sum(1), r @ a
        top = np.hstack([n[:, None] * kt + self.lam * eye, s[:, None], s[:, None] * kt])
        mid = np.hstack([s @ kt, [q.sum() + self.lam], q @ kt])[None, :]
        bot = np.hstack([s[:, None] * kt, q[:, None], q[:, None] * kt + self.lam * eye])
        sol = np.linalg.solve(np.vstack([top, mid, bot]), np.concatenate([rho0, [rho1.sum()], rho1]))
        self.u, self.gamma, self.v = sol[:t], float(sol[t]), sol[t + 1:]
        return self

    def predict(self, kt_cross, a_new=None, cells=None):
        """kt_cross: T_new x T_train. Returns T_new x C_new (C_new = len(a_new), or ``cells`` without a)."""
        g0 = kt_cross @ self.u
        if self.v is None:
            return np.repeat(g0[:, None], cells if a_new is None else len(a_new), axis=1)
        return g0[:, None] + (self.gamma + kt_cross @ self.v)[:, None] * np.asarray(a_new)[None, :]


# --------------------------------------------------------------------------- compact models (torch)

def _rot(a, b, x):
    """Per-sample single-qubit unitary RZ(b) RY(a) RY(x) as a (N, 2, 2) complex tensor."""
    import torch
    half = (x + a) / 2
    c, s = torch.cos(half), torch.sin(half)
    ph = torch.polar(torch.ones_like(half), b / 2 * torch.ones_like(half))
    u = torch.stack([torch.stack([c * ph.conj(), -s * ph.conj()], -1),
                     torch.stack([s * ph, c * ph], -1)], -2)
    return u


class QuantumCompact:
    """A simulated data re-uploading circuit: exact statevector, no shots, no noise.

    q qubits, L layers. Each layer applies RY(input_i) RY(a) RZ(b) on qubit i, then a ring of CZ gates.
    The output is a weighted sum of <Z_i> plus a bias: L*q*2 + q + 1 parameters."""

    def __init__(self, qubits=6, layers=3, seed=0):
        import torch
        g = torch.Generator().manual_seed(seed)
        self.q, self.layers = qubits, layers
        self.theta = (0.3 * torch.randn(layers, qubits, 2, generator=g, dtype=torch.float64)).requires_grad_()
        self.v = (0.3 * torch.randn(qubits, generator=g, dtype=torch.float64)).requires_grad_()
        self.bias = torch.zeros(1, dtype=torch.float64, requires_grad=True)
        idx = torch.arange(2 ** qubits)
        bits = torch.stack([(idx >> (qubits - 1 - i)) & 1 for i in range(qubits)], 1)          # (2^q, q)
        sign = torch.ones(2 ** qubits, dtype=torch.float64)
        for i in range(qubits):
            sign = sign * (1 - 2 * (bits[:, i] & bits[:, (i + 1) % qubits]).double())
        self.cz = sign.to(torch.complex128)
        self.z = (1 - 2 * bits).double()                                                        # (2^q, q)

    def parameters(self):
        return [self.theta, self.v, self.bias]

    def n_parameters(self):
        return sum(p.numel() for p in self.parameters())

    def forward(self, x):
        import torch
        n, q = x.shape[0], self.q
        angle = 2 * torch.atan(x)
        dim = 2 ** q
        state = torch.zeros((n, dim), dtype=torch.complex128)
        state[:, 0] = 1.0
        for layer in range(self.layers):
            for i in range(q):
                u = _rot(self.theta[layer, i, 0], self.theta[layer, i, 1], angle[:, i])
                block = state.reshape(n, 2 ** i, 2, dim >> (i + 1))
                state = (u[:, None, :, :] @ block).reshape(n, dim)
            state = state * self.cz
        prob = state.real ** 2 + state.imag ** 2
        return (prob @ self.z) @ self.v + self.bias


class ClassicalCompact:
    """A one-hidden-layer tanh network matched in size to QuantumCompact (6-5-1: 41 parameters)."""

    def __init__(self, inputs=6, hidden=5, seed=0):
        import torch
        g = torch.Generator().manual_seed(seed)
        self.w1 = (torch.randn(inputs, hidden, generator=g, dtype=torch.float64) / np.sqrt(inputs)).requires_grad_()
        self.b1 = torch.zeros(hidden, dtype=torch.float64, requires_grad=True)
        self.w2 = (torch.randn(hidden, generator=g, dtype=torch.float64) / np.sqrt(hidden)).requires_grad_()
        self.b2 = torch.zeros(1, dtype=torch.float64, requires_grad=True)

    def parameters(self):
        return [self.w1, self.b1, self.w2, self.b2]

    def n_parameters(self):
        return sum(p.numel() for p in self.parameters())

    def forward(self, x):
        import torch
        return torch.tanh(x @ self.w1 + self.b1) @ self.w2 + self.b2


def fit_compact(kind, x, y, x_new, lr, seed, epochs=300, sample=2048):
    """Train one compact model on standardised inputs; returns predictions for x_new in y's units.

    The two kinds get the same rows, target scaling, loss (Huber), optimiser (Adam), epochs and seeds."""
    import torch
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    if len(x) > sample:
        pick = rng.choice(len(x), sample, replace=False)
        x, y = x[pick], y[pick]
    mu, sd = x.mean(0), x.std(0)
    sd[sd == 0] = 1.0
    y_mu, y_sd = float(y.mean()), float(y.std()) or 1.0
    xt = torch.tensor((x - mu) / sd, dtype=torch.float64)
    yt = torch.tensor((y - y_mu) / y_sd, dtype=torch.float64)
    model = QuantumCompact(x.shape[1], 3, seed) if kind == "quantum" else ClassicalCompact(x.shape[1], 5, seed)
    opt = torch.optim.Adam(model.parameters(), lr=lr)
    loss_fn = torch.nn.SmoothL1Loss()
    for _ in range(epochs):
        opt.zero_grad()
        loss = loss_fn(model.forward(xt), yt)
        loss.backward()
        opt.step()
    with torch.no_grad():
        out = []
        xn = torch.tensor((x_new - mu) / sd, dtype=torch.float64)
        for i in range(0, len(xn), 8192):
            out.append(model.forward(xn[i:i + 8192]).numpy())
        pred = np.concatenate(out) if out else np.zeros(0)
    return pred * y_sd + y_mu, model.n_parameters(), float(loss.detach())


# --------------------------------------------------------------------------- scoring

def macro_mae(abs_err, treatment):
    """Mean over treatments of the mean absolute error of their rows."""
    t, idx = np.unique(treatment, return_inverse=True)
    s = np.bincount(idx, weights=abs_err, minlength=len(t))
    n = np.bincount(idx, minlength=len(t))
    return float((s / n).mean())


class TwoWayBootstrap:
    """Cluster bootstrap over scaffold groups and donor groups together.

    Rows carry a treatment (nested in a scaffold group) and a donor group. A draw resamples scaffold groups
    and donor groups independently; a row's weight is the product of its two counts."""

    def __init__(self, treatment, scaffold, donor, draws=2000, seed=0):
        self.t_names, self.t = np.unique(treatment, return_inverse=True)
        self.d_names, self.d = np.unique(donor, return_inverse=True)
        s_names, s = np.unique(scaffold, return_inverse=True)
        self.t_scaffold = np.zeros(len(self.t_names), dtype=np.int64)
        self.t_scaffold[self.t] = s
        rng = np.random.default_rng(seed)
        ns, nd = len(s_names), len(self.d_names)
        self.ws = np.stack([np.bincount(rng.integers(0, ns, ns), minlength=ns) for _ in range(draws)]).astype(float)
        self.wd = np.stack([np.bincount(rng.integers(0, nd, nd), minlength=nd) for _ in range(draws)]).astype(float)
        self.shape = (len(self.t_names), nd)

    def _tables(self, value):
        s = np.zeros(self.shape)
        n = np.zeros(self.shape)
        np.add.at(s, (self.t, self.d), value)
        np.add.at(n, (self.t, self.d), 1.0)
        return s, n

    def macro(self, value):
        """Point estimate and bootstrap draws of the treatment-macro mean of a per-row value."""
        s, n = self._tables(value)
        point = float((s.sum(1) / n.sum(1)).mean())
        num = s @ self.wd.T                                   # (T, draws)
        den = n @ self.wd.T
        with np.errstate(invalid="ignore", divide="ignore"):
            per = np.where(den > 0, num / den, 0.0)
        wt = self.ws[:, self.t_scaffold].T * (den > 0)        # (T, draws)
        tot = wt.sum(0)
        draws = np.where(tot > 0, (per * wt).sum(0) / np.where(tot > 0, tot, 1.0), np.nan)
        return point, draws[np.isfinite(draws)]

    def summary(self, value):
        point, draws = self.macro(value)
        lo, hi = np.percentile(draws, [2.5, 97.5])
        return {"estimate": point, "ci95": [float(lo), float(hi)], "draws": int(len(draws))}


def conformal_quantile(abs_residual, level):
    """The split-conformal half-width: the ceil((n+1) level)/n empirical quantile of absolute residuals."""
    r = np.sort(np.asarray(abs_residual, dtype=np.float64))
    n = len(r)
    if n == 0:
        return float("nan")
    k = min(n, int(np.ceil((n + 1) * level)))
    return float(r[k - 1])
