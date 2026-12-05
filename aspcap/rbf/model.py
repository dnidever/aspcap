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


class PCABlock:
    """RBF of PCA coefficients for a stack of spectra: values[i] = coefficients[i] @ basis[i] (+ mean[i])."""

    def __init__(self, rbf, basis, mean=None):
        self.rbf, self.basis = rbf, np.asarray(basis)
        self.mean = None if mean is None else np.asarray(mean)

    @classmethod
    def from_weights(cls, nodes, weights, scales, center, span, spectra_basis, mean=None):
        """Project full-spectrum RBF weights (n + tail, n_stack * npix) on the bases (n_stack, k, npix).

        The projection is linear, so this is exact up to the PCA truncation. A mean is removed from the constant term.
        """
        basis = np.asarray(spectra_basis)
        ns, k, npix = basis.shape
        out = np.empty((len(weights), ns * k))
        for i in range(ns):
            out[:, i * k:(i + 1) * k] = np.asarray(weights[:, i * npix:(i + 1) * npix], np.float64) @ basis[i].T
            if mean is not None:
                out[len(nodes), i * k:(i + 1) * k] -= np.asarray(mean[i]) @ basis[i].T
        return cls(RBFInterpolator(nodes, out, scales, center, span), basis, mean)

    def coefficients(self, z):
        ns, k = self.basis.shape[:2]
        c, dc = self.rbf(z, True)
        return c.reshape(ns, k), dc.reshape(-1, ns, k)

    def combine(self, amplitude, c, dc):
        """sum_i amplitude[i] * values[i], its label gradient, without forming the individual spectra."""
        basis = self.basis.reshape(-1, self.basis.shape[-1])
        stack = np.vstack([(amplitude[:, None] * c).ravel()[None], (amplitude[:, None] * dc).reshape(len(dc), -1)])
        out = stack.astype(basis.dtype) @ basis            # coefficients are summed in double precision before this
        flat, grad = out[0].astype(float), out[1:].astype(float)
        if self.mean is not None:
            flat = flat + amplitude @ self.mean
        return flat, grad

    def values(self, c):
        v = np.matmul(c[:, None].astype(self.basis.dtype), self.basis)[:, 0].astype(float)
        return v if self.mean is None else v + self.mean

    def arrays(self, prefix):
        out = self.rbf.arrays(prefix)
        out[f"{prefix}_basis"] = self.basis
        if self.mean is not None:
            out[f"{prefix}_mean"] = self.mean
        return out

    @classmethod
    def from_arrays(cls, data, prefix):
        return cls(RBFInterpolator.from_arrays(data, prefix), data[f"{prefix}_basis"],
                   data[f"{prefix}_mean"] if f"{prefix}_mean" in data else None)


class SpectralModel:
    """Normalized high-resolution flux as a function of labels and element offsets.

    ln F = core(labels) + sum_i [R_i dX_i + Q_i dX_i**2 / 2 (+ T_i (dX^3 - h^2 dX)/6 + U_i (dX^4 - h^2 dX^2)/24)] + sum_pairs P_ij dX_i dX_j

    ``labels`` are (C, N, alpha, M, logg, Teff) style grid labels, ``offsets`` are dex relative to the abundance
    that the labels imply. The label space can be divided into regions, each a list of overlapping Teff
    bins that are blended smoothly. The C/O = 1 kink is a region boundary and is never interpolated across.
    """

    def __init__(self, wavelength, labels, lower, upper, elements, regions, pairs=(), attrs=None):
        self.wavelength = np.asarray(wavelength, float)
        self.labels, self.elements = tuple(labels), tuple(elements)
        self.lower, self.upper = np.asarray(lower, float), np.asarray(upper, float)
        self.regions = regions          # list of dicts: name, d_range, bins [(lo, hi, core)], resp, pair (PCABlocks)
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

    def _core_coordinates(self, labels, z, coord):
        """Core-bin coordinates where the [C/M] axis is replaced by u = log10(|C/O - 1| + eps), rescaled to [0, 1].

        ``coord``: kind "co_minus_1" (C/O > 1 side) or "one_minus_co" (C/O < 1 side), eps, umin, urange, co_solar.
        C/O = co_solar * 10**([C/M] - [alpha/M]). Returns the coordinates and d(coordinates)/d(z).
        """
        ic, ia = self.labels.index("C"), self.labels.index("alpha")
        span = self.upper - self.lower
        co = coord.get("co_solar", 0.54) * 10 ** (labels[ic] - labels[ia])
        if coord["kind"] == "co_minus_1":
            x, dx = co - 1, co * np.log(10)
        elif coord["kind"] == "one_minus_co":
            x, dx = 1 - co, -co * np.log(10)
        else:
            raise ValueError(f"unknown core coordinate {coord['kind']}")
        if x < 0:
            x, dx = 0.0, 0.0
        f = x + coord["eps"]
        u = np.log10(f)
        dudd = dx / (f * np.log(10))                  # d u / d([C/M] - [alpha/M])
        zc = np.array(z, float)
        zc[ic] = (u - coord["umin"]) / coord["urange"]
        jac = np.eye(len(z))
        jac[ic, :] = 0.0
        jac[ic, ic] = dudd / coord["urange"] * span[ic]
        jac[ic, ia] = -dudd / coord["urange"] * span[ia]
        return zc, jac

    # ---- evaluation -----------------------------------------------------------------------------
    @staticmethod
    def _response_groups(region):
        """(index of the first element, quadratic block, cubic/quartic block or None) for each group of elements."""
        out = [(0, region["resp"], region.get("resp_hi"))]
        for g in region.get("resp_more", ()):
            out.append((int(g["start"]), g["resp"], g.get("resp_hi")))
        return out

    def add_elements(self, elements, blocks):
        """Append elements whose responses were computed separately. ``blocks`` has one dict per region, in order, with
        "resp" (stacks R then Q of the new elements) and optionally "resp_hi" (T then U)."""
        start = len(self.elements)
        if len(blocks) != len(self.regions):
            raise ValueError("add_elements needs one block per region")
        for region, b in zip(self.regions, blocks):
            assert b["resp"].basis.shape[0] == 2 * len(elements)
            region.setdefault("resp_more", []).append(dict(start=start, resp=b["resp"], resp_hi=b.get("resp_hi")))
        self.elements = tuple(self.elements) + tuple(elements)

    def evaluate(self, labels, offsets=None, derivative=False, region=None):
        """Normalized flux; with derivative=True also d(flux)/d(labels) and d(flux)/d(offsets) (label units, dex)."""
        labels = np.asarray(labels, float)
        region = self.region_of(labels) if region is None else region
        z, span = self.normalize(labels), self.upper - self.lower
        it = self.labels.index("Teff")
        w, dw = self._bin_weights(labels[it], region["bins"])
        logf, dlog = 0.0, 0.0
        for k, (_, _, core) in enumerate(region["bins"]):
            if w[k] <= 0 and dw[k] == 0:
                continue
            coord = (region.get("core_coords") or [None] * len(region["bins"]))[k]
            if coord is None:
                v, g = core.combine(np.ones(1), *core.coefficients(z))
            else:                     # bin interpolated in a C/O coordinate: chain rule back to the normalized labels
                zc, jac = self._core_coordinates(labels, z, coord)
                v, g = core.combine(np.ones(1), *core.coefficients(zc))
                g = jac.T @ g
            logf, dlog = logf + w[k] * v, dlog + w[k] * g
            if dw[k] != 0:
                dlog[it] += dw[k] * span[it] * v
        offsets = np.zeros(len(self.elements)) if offsets is None else np.asarray(offsets, float)
        ne = len(self.elements)
        h = float(self.attrs.get("response_step", 0.25))
        groups = []                   # (first element, response block, cubic/quartic block): elements added later get their own blocks
        for start, resp, hi in self._response_groups(region):
            n = resp.basis.shape[0] // 2
            x = offsets[start:start + n]
            rc, drc = resp.coefficients(z)
            add, dadd = resp.combine(np.concatenate([x, 0.5 * x ** 2]), rc, drc)
            logf, dlog = logf + add, dlog + dadd
            hc = None
            if hi is not None:        # cubic and quartic terms, built to vanish at +-h where the quadratic was measured
                hc, dhc = hi.coefficients(z)
                add, dadd = hi.combine(np.concatenate([(x ** 3 - h * h * x) / 6, (x ** 4 - h * h * x ** 2) / 24]), hc, dhc)
                logf, dlog = logf + add, dlog + dadd
            groups.append((start, n, resp, rc, hi, hc))
        pair = region.get("pair") if self.pairs else None
        if pair is not None:
            pc, dpc = pair.coefficients(z)
            add, dadd = pair.combine(np.array([offsets[a] * offsets[b] for a, b in self.pair_index]), pc, dpc)
            logf, dlog = logf + add, dlog + dadd
        flux = np.exp(logf)
        if not derivative:
            return flux
        grad_o = np.zeros((ne, len(self.wavelength)))
        for start, n, resp, rc, hi, hc in groups:
            x = offsets[start:start + n]
            values = resp.values(rc)
            g = values[:n] + x[:, None] * values[n:]
            if hi is not None:
                v = hi.values(hc)
                g = g + ((3 * x ** 2 - h * h) / 6)[:, None] * v[:n] + ((4 * x ** 3 - 2 * h * h * x) / 24)[:, None] * v[n:]
            grad_o[start:start + n] = g
        if pair is not None:
            p = pair.values(pc)
            for q, (a, b) in enumerate(self.pair_index):
                grad_o[a] += offsets[b] * p[q]
                grad_o[b] += offsets[a] * p[q]
        return flux, dlog / span[:, None] * flux, grad_o * flux

    # ---- storage --------------------------------------------------------------------------------
    def save(self, path):
        path = Path(path)
        path.mkdir(parents=True, exist_ok=True)
        np.savez(path / "wavelength.npz", wavelength=self.wavelength)
        meta = dict(labels=self.labels, elements=self.elements, lower=self.lower.tolist(), upper=self.upper.tolist(),
                    pairs=self.pairs, attrs=self.attrs, regions=[])
        for i, r in enumerate(self.regions):
            arrays = r["resp"].arrays("resp")
            if r.get("pair") is not None:
                arrays.update(r["pair"].arrays("pair"))
            if r.get("resp_hi") is not None:
                arrays.update(r["resp_hi"].arrays("resphi"))
            for j, g in enumerate(r.get("resp_more", ())):
                arrays.update(g["resp"].arrays(f"respm{j}"))
                if g.get("resp_hi") is not None:
                    arrays.update(g["resp_hi"].arrays(f"resphim{j}"))
            for k, (_, _, core) in enumerate(r["bins"]):
                arrays.update(core.arrays(f"core{k}"))
            np.savez(path / f"region{i}.npz", **arrays)
            meta["regions"].append(dict(name=r["name"], d_range=[float(x) for x in r["d_range"]], pair=r.get("pair") is not None,
                                        resp_hi=r.get("resp_hi") is not None,
                                        resp_more=[dict(start=int(g["start"]), hi=g.get("resp_hi") is not None)
                                                   for g in r.get("resp_more", ())],
                                        bins=[[float(b[0]), float(b[1])] for b in r["bins"]]))
            if r.get("core_coords") and any(c is not None for c in r["core_coords"]):
                meta["regions"][-1]["core_coords"] = r["core_coords"]
        (path / "model.json").write_text(json.dumps(meta, indent=1))

    @classmethod
    def load(cls, path):
        path = Path(path)
        meta = json.loads((path / "model.json").read_text())
        base = np.load(path / "wavelength.npz")
        regions = []
        for i, r in enumerate(meta["regions"]):
            data = np.load(path / f"region{i}.npz")
            bins = [(lo, hi, PCABlock.from_arrays(data, f"core{k}")) for k, (lo, hi) in enumerate(r["bins"])]
            regions.append(dict(name=r["name"], d_range=r["d_range"], bins=bins, resp=PCABlock.from_arrays(data, "resp"),
                                pair=PCABlock.from_arrays(data, "pair") if r["pair"] else None,
                                resp_hi=PCABlock.from_arrays(data, "resphi") if r.get("resp_hi") else None,
                                resp_more=[dict(start=g["start"], resp=PCABlock.from_arrays(data, f"respm{j}"),
                                                resp_hi=PCABlock.from_arrays(data, f"resphim{j}") if g["hi"] else None)
                                           for j, g in enumerate(r.get("resp_more", []))]))
            if r.get("core_coords"):
                regions[-1]["core_coords"] = r["core_coords"]
        return cls(base["wavelength"], meta["labels"], meta["lower"], meta["upper"], meta["elements"], regions,
                   meta["pairs"], meta["attrs"])
