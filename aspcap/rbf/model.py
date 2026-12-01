"""Spectral model: PCA-compressed cubic RBF of the log flux, plus element responses and pair terms."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import lu_factor, lu_solve


def _tail(z, quadratic=True):
    """Polynomial tail (1, z_i, z_i z_j) and its gradient for one point z (already centred and scaled)."""
    n = len(z)
    values, grads = [1.0, *z], [np.zeros(n), *np.eye(n)]
    if quadratic:
        for i in range(n):
            for j in range(i, n):
                values.append(z[i] * z[j])
                g = np.zeros(n)
                g[i] += z[j]
                g[j] += z[i]
                grads.append(g)
    return np.array(values), np.array(grads)


class RBFInterpolator:
    """Cubic RBF with a quadratic tail and per-axis scales, for many outputs at once.

    Weights are double precision on purpose: with tens of thousands of nodes the sum has large
    cancelling terms, and single-precision weights visibly degrade the interpolation.
    """

    def __init__(self, nodes, weights, scales, center, span):
        self.nodes = np.asarray(nodes, float)          # already multiplied by the scales
        self.weights = np.asarray(weights, np.float64)
        self.scales = np.asarray(scales, float)
        self.center, self.span = np.asarray(center, float), np.asarray(span, float)

    @classmethod
    def fit(cls, nodes, values, scales=None):
        nodes = np.asarray(nodes, float)
        scales = np.ones(nodes.shape[1]) if scales is None else np.asarray(scales, float)
        x = nodes * scales
        center, span = x.mean(0), np.ptp(x, 0)
        span = np.where(span > 0, span, 1.0)
        n = len(x)
        tail = np.array([_tail((p - center) / span)[0] for p in x])
        m = tail.shape[1]
        d2 = np.maximum((x ** 2).sum(1)[:, None] + (x ** 2).sum(1)[None] - 2 * x @ x.T, 0)
        system = np.zeros((n + m, n + m))
        system[:n, :n] = d2 * np.sqrt(d2)
        system[:n, n:], system[n:, :n] = tail, tail.T
        rhs = np.vstack([np.asarray(values, float).reshape(n, -1), np.zeros((m, np.asarray(values).reshape(n, -1).shape[1]))])
        return cls(x, lu_solve(lu_factor(system, check_finite=False), rhs, check_finite=False), scales, center, span)

    def basis(self, z, derivative=False):
        """Basis vector at normalized labels z, and optionally its derivative with respect to z."""
        p = np.asarray(z, float) * self.scales
        diff = p - self.nodes
        r = np.sqrt((diff ** 2).sum(1))
        values, grads = _tail((p - self.center) / self.span)
        phi = np.concatenate([r ** 3, values])
        if not derivative:
            return phi
        dphi = np.vstack([3 * r[:, None] * diff, grads / self.span]) * self.scales
        return phi, dphi

    def __call__(self, z, derivative=False):
        if not derivative:
            return self.basis(z) @ self.weights
        phi, dphi = self.basis(z, True)
        return phi @ self.weights, dphi.T @ self.weights

    def arrays(self, prefix):
        return {f"{prefix}_{k}": getattr(self, k) for k in ("nodes", "weights", "scales", "center", "span")}

    @classmethod
    def from_arrays(cls, data, prefix):
        return cls(*(data[f"{prefix}_{k}"] for k in ("nodes", "weights", "scales", "center", "span")))


class SpectralModel:
    """Normalized high-resolution flux as a function of labels and element offsets.

    ln F = core(labels) + sum_i [R_i dX_i + Q_i dX_i**2 / 2] + sum_pairs P_ij dX_i dX_j

    ``labels`` are (C, N, alpha, M, logg, Teff) style grid labels, ``offsets`` are dex relative to the abundance
    that the labels imply. The label space can be divided into regions, each a list of overlapping Teff
    bins that are blended smoothly. The C/O = 1 kink is a region boundary and is never interpolated across.
    """

    def __init__(self, wavelength, labels, lower, upper, elements, regions, core_mean, core_basis,
                 resp_basis, pairs=(), attrs=None):
        self.wavelength = np.asarray(wavelength, float)
        self.labels, self.elements = tuple(labels), tuple(elements)
        self.lower, self.upper = np.asarray(lower, float), np.asarray(upper, float)
        self.regions = regions          # list of dicts: name, d_range, bins [(lo, hi, core)], resp, pair
        self.core_mean, self.core_basis, self.resp_basis = core_mean, core_basis, resp_basis
        self.pairs = tuple(tuple(p) for p in pairs)
        self.pair_index = [(self.elements.index(a), self.elements.index(b)) for a, b in self.pairs]
        self.attrs = dict(attrs or {})

    # ---- label handling -------------------------------------------------------------------------
    def normalize(self, labels):
        return (np.asarray(labels, float) - self.lower) / (self.upper - self.lower)

    def region_of(self, labels):
        d = labels[self.labels.index("C")] - labels[self.labels.index("alpha")]
        for region in self.regions:
            lo, hi = region["d_range"]
            if lo < d <= hi or (d <= lo == -np.inf):
                return region
        return min(self.regions, key=lambda r: min(abs(d - r["d_range"][0]), abs(d - r["d_range"][1])))

    @staticmethod
    def _bin_weights(teff, bins, width=75.0):
        """Smooth partition of unity over the Teff bins, and its derivative with respect to Teff."""
        if len(bins) == 1:
            return np.ones(1), np.zeros(1)
        w, dw = np.ones(len(bins)), np.zeros(len(bins))
        for k in range(len(bins) - 1):      # edge between bin k and k + 1: cosine ramp of half-width `width`
            edge = bins[k][1]
            u = np.clip((teff - edge) / width, -1, 1)
            up, dup = 0.5 * (1 + np.sin(np.pi * u / 2)), 0.5 * np.cos(np.pi * u / 2) * np.pi / 2 / width * (abs(u) < 1)
            lower_w, lower_dw = w[:k + 1].copy(), dw[:k + 1].copy()
            w[:k + 1], dw[:k + 1] = lower_w * (1 - up), lower_dw * (1 - up) - lower_w * dup
            w[k + 1], dw[k + 1] = up, dup
        return w, dw

    # ---- evaluation -----------------------------------------------------------------------------
    def evaluate(self, labels, offsets=None, derivative=False, region=None):
        """Normalized flux; with derivative=True also d(flux)/d(labels) and d(flux)/d(offsets) (label units, dex)."""
        labels = np.asarray(labels, float)
        region = self.region_of(labels) if region is None else region
        z, span = self.normalize(labels), self.upper - self.lower
        it = self.labels.index("Teff")
        w, dw = self._bin_weights(labels[it], region["bins"])
        coef, dcoef = 0.0, 0.0
        for k, (_, _, core) in enumerate(region["bins"]):
            if w[k] <= 0 and dw[k] == 0:
                continue
            c, dc = core(z, True)
            coef = coef + w[k] * c
            extra = np.zeros_like(dc)
            extra[it] = dw[k] * span[it] * c
            dcoef = dcoef + w[k] * dc + extra
        logf = self.core_mean + coef @ self.core_basis
        offsets = np.zeros(len(self.elements)) if offsets is None else np.asarray(offsets, float)
        ne, nk = len(self.elements), len(self.resp_basis)
        resp, dresp = region["resp"](z, True)
        resp, dresp = resp.reshape(2 * ne, nk), dresp.reshape(6, 2 * ne, nk)
        amp = np.concatenate([offsets, 0.5 * offsets ** 2])
        rc = amp @ resp
        drc = np.einsum("i,kij->kj", amp, dresp)
        grad_o = resp[:ne] + offsets[:, None] * resp[ne:]
        pair = region.get("pair")
        if pair is not None and self.pairs:
            p, dp = pair(z, True)
            np_, p, dp = len(self.pairs), p.reshape(len(self.pairs), nk), dp.reshape(6, len(self.pairs), nk)
            prod = np.array([offsets[a] * offsets[b] for a, b in self.pair_index])
            rc = rc + prod @ p
            drc = drc + np.einsum("i,kij->kj", prod, dp)
            grad_o = grad_o.copy()
            for q, (a, b) in enumerate(self.pair_index):
                grad_o[a] += offsets[b] * p[q]
                grad_o[b] += offsets[a] * p[q]
        flux = np.exp(logf + rc @ self.resp_basis)
        if not derivative:
            return flux
        dlabels = (dcoef @ self.core_basis + drc @ self.resp_basis) / span[:, None]
        return flux, dlabels * flux, (grad_o @ self.resp_basis) * flux

    # ---- storage --------------------------------------------------------------------------------
    def save(self, path):
        path = Path(path)
        path.mkdir(parents=True, exist_ok=True)
        np.savez(path / "bases.npz", wavelength=self.wavelength, core_mean=self.core_mean,
                 core_basis=self.core_basis, resp_basis=self.resp_basis)
        meta = dict(labels=self.labels, elements=self.elements, lower=self.lower.tolist(), upper=self.upper.tolist(),
                    pairs=self.pairs, attrs=self.attrs, regions=[])
        for i, r in enumerate(self.regions):
            arrays = r["resp"].arrays("resp")
            if r.get("pair") is not None:
                arrays.update(r["pair"].arrays("pair"))
            for k, (_, _, core) in enumerate(r["bins"]):
                arrays.update(core.arrays(f"core{k}"))
            np.savez(path / f"region{i}.npz", **arrays)
            meta["regions"].append(dict(name=r["name"], d_range=[float(x) for x in r["d_range"]], pair=r.get("pair") is not None,
                                        bins=[[float(b[0]), float(b[1])] for b in r["bins"]]))
        (path / "model.json").write_text(json.dumps(meta, indent=1))

    @classmethod
    def load(cls, path):
        path = Path(path)
        meta = json.loads((path / "model.json").read_text())
        base = np.load(path / "bases.npz")
        regions = []
        for i, r in enumerate(meta["regions"]):
            data = np.load(path / f"region{i}.npz")
            bins = [(lo, hi, RBFInterpolator.from_arrays(data, f"core{k}")) for k, (lo, hi) in enumerate(r["bins"])]
            regions.append(dict(name=r["name"], d_range=r["d_range"], bins=bins,
                                resp=RBFInterpolator.from_arrays(data, "resp"),
                                pair=RBFInterpolator.from_arrays(data, "pair") if r["pair"] else None))
        return cls(base["wavelength"], meta["labels"], meta["lower"], meta["upper"], meta["elements"], regions,
                   base["core_mean"], base["core_basis"], base["resp_basis"], meta["pairs"], meta["attrs"])
