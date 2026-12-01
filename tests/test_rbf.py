import tempfile
import unittest

import numpy as np

from aspcap.rbf import (GaussianLSF, RBFInterpolator, SpectralModel, chebyshev_basis, fit_spectrum, observation_matrix,
                        pseudo_continuum)
from aspcap.rbf.fit import absolute_abundances

LABELS = ("C", "N", "alpha", "M", "logg", "Teff")
LOWER = np.array([-1.5, -0.5, -0.75, -2.5, -0.5, 3000.0])
UPPER = np.array([1.0, 2.0, 1.0, 1.0, 3.0, 5500.0])
ELEMENTS = ("Mg", "Fe", "Ce")
WAVE = 10 ** np.arange(4.1805, 4.1845, 3e-6)
CENTERS = np.linspace(15170, 15280, 12)


def lines(z, offsets):
    """Toy log flux: lines whose depth depends smoothly on the normalized labels and on the element offsets."""
    out = np.zeros(len(WAVE))
    for k, c in enumerate(CENTERS):
        depth = 0.25 + 0.15 * np.sin(1.3 * z[k % 6] + 0.7 * k) + 0.1 * z[5] * z[(k + 2) % 6]
        x = offsets[k % 3]
        out -= depth * (1 + 0.8 * x + 0.3 * x ** 2) * np.exp(-0.5 * ((WAVE - c) / 0.35) ** 2)
    return out


def toy_model(n=700, n_resp=250, seed=1):
    rng = np.random.default_rng(seed)
    z = np.vstack([rng.random((n, 6))])
    core = np.array([lines(p, np.zeros(3)) for p in z])
    zr = rng.random((n_resp, 6))
    h = 0.25
    resp = []
    for p in zr:
        f0 = lines(p, np.zeros(3))
        row = []
        for e in range(3):
            o = np.zeros(3)
            o[e] = h
            fp, fm = lines(p, o), lines(p, -o)
            row.append(((fp - fm) / (2 * h), (fp + fm - 2 * f0) / h ** 2))
        resp.append(np.concatenate([np.array([r[0] for r in row]), np.array([r[1] for r in row])]))
    resp = np.array(resp)
    mean = core.mean(0)
    basis = np.linalg.svd(core - mean, full_matrices=False)[2][:60]
    rb = np.linalg.svd(resp.reshape(-1, len(WAVE)), full_matrices=False)[2][:40]
    s = np.ones(6)
    bins = [(3000.0, 4250.0), (4250.0, 5500.0)]
    parts = []
    for lo, hi in bins:
        t = LOWER[5] + z[:, 5] * (UPPER[5] - LOWER[5])
        m = (t > lo - 300) & (t < hi + 300)
        parts.append((lo, hi, RBFInterpolator.fit(z[m], (core[m] - mean) @ basis.T, s)))
    region = dict(name="all", d_range=(-np.inf, np.inf), bins=parts,
                  resp=RBFInterpolator.fit(zr, (resp @ rb.T).reshape(n_resp, -1), s), pair=None)
    return SpectralModel(WAVE, LABELS, LOWER, UPPER, ELEMENTS, [region], mean, basis, rb)


class RBFTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model = toy_model()

    def test_reproduces_nodes_and_polynomials(self):
        rng = np.random.default_rng(0)
        x = rng.random((80, 6))
        y = 1 + x @ np.arange(1, 7) + x[:, 0] * x[:, 3]
        f = RBFInterpolator.fit(x, y, np.array([1, 2, 0.5, 1, 1, 3.0]))
        np.testing.assert_allclose([float(f(p)[0]) for p in x[:10]], y[:10], atol=1e-8)
        q = rng.random((5, 6))          # a quadratic is reproduced exactly, also away from nodes
        np.testing.assert_allclose([float(f(p)[0]) for p in q], 1 + q @ np.arange(1, 7) + q[:, 0] * q[:, 3], atol=1e-8)

    def test_interpolator_gradient(self):
        rng = np.random.default_rng(3)
        x = rng.random((60, 6))
        f = RBFInterpolator.fit(x, np.sin(x @ np.arange(1, 7))[:, None], np.array([1, 2, 0.5, 1, 1, 3.0]))
        p = rng.random(6)
        v, g = f(p, True)
        for k in range(6):
            d = np.zeros(6)
            d[k] = 1e-5
            self.assertAlmostEqual(float((f(p + d) - f(p - d))[0] / 2e-5), g[k, 0], places=5)

    def test_flux_derivatives(self):
        labels = LOWER + np.array([.4, .3, .6, .5, .45, .499]) * (UPPER - LOWER)     # inside the Teff blend
        offs = np.array([0.1, -0.15, 0.2])
        f, dl, do = self.model.evaluate(labels, offs, derivative=True)
        for k in range(6):
            h = 1e-4 * (UPPER[k] - LOWER[k])
            e = np.zeros(6)
            e[k] = h
            num = (self.model.evaluate(labels + e, offs) - self.model.evaluate(labels - e, offs)) / (2 * h)
            np.testing.assert_allclose(dl[k], num, atol=2e-3 * np.abs(num).max() + 1e-9)
        for k in range(3):
            e = np.zeros(3)
            e[k] = 1e-4
            num = (self.model.evaluate(labels, offs + e) - self.model.evaluate(labels, offs - e)) / 2e-4
            np.testing.assert_allclose(do[k], num, atol=1e-5)

    def test_teff_bins_are_continuous(self):
        z = np.array([.4, .3, .6, .5, .45, 0])
        t = np.arange(4150, 4351, 2.0)
        spec = np.array([self.model.evaluate(LOWER + np.r_[z[:5], (x - 3000) / 2500] * (UPPER - LOWER)) for x in t])
        self.assertLess(np.abs(np.diff(spec, axis=0)).max(), 0.02)

    def test_save_and_load(self):
        with tempfile.TemporaryDirectory() as root:
            self.model.save(root)
            again = SpectralModel.load(root)
            p = LOWER + 0.4 * (UPPER - LOWER)
            np.testing.assert_allclose(again.evaluate(p, [.1, 0, -.1]), self.model.evaluate(p, [.1, 0, -.1]), atol=1e-12)

    def test_lsf_and_resampling_match_direct_convolution(self):
        """Gaussian LSF: convolving the R=40,000 spectrum to 22,500 equals the analytic 22,500 profile."""
        obs = np.arange(15175, 15290, 0.21)
        s40, s22 = 15200 / 40000 / 2.35482, 15200 / 22500 / 2.35482
        hi = 1 - 0.5 * np.exp(-0.5 * ((WAVE - 15200) / np.hypot(0.3, s40)) ** 2)
        m = observation_matrix(WAVE, obs, GaussianLSF(resolution=22500))
        got = m @ hi
        depth = 0.5 * np.hypot(0.3, s40) / np.hypot(0.3, s22)
        want = 1 - depth * np.exp(-0.5 * ((obs - 15200) / np.hypot(0.3, s22)) ** 2)
        np.testing.assert_allclose(got, want, atol=2e-4)

    def test_lsf_sharper_than_model_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "narrower"):
            observation_matrix(WAVE, np.array([15200.0]), GaussianLSF(resolution=60000))

    def test_velocity_shifts_lines(self):
        obs = np.arange(15175, 15290, 0.2)
        line = 1 - 0.5 * np.exp(-0.5 * ((WAVE - 15230) / 0.3) ** 2)
        m = observation_matrix(WAVE, obs, GaussianLSF(resolution=30000), vrad=30.0)
        self.assertAlmostEqual(obs[np.argmin(m @ line)], 15230 * (1 + 30 / 299792.458), delta=0.25)

    def test_pseudo_continuum_recovers_smooth_shape(self):
        x = np.linspace(15150, 15800, 3000)
        true = 1000 * (1 + 0.1 * (x - 15475) / 325 - 0.05 * ((x - 15475) / 325) ** 2)
        flux = true * (1 - 0.4 * (np.sin(x) > 0.995)) 
        c = pseudo_continuum(x, flux, np.ones(3000), [(15150, 15800)], order=3)
        self.assertLess(np.abs(c / true - 1).max(), 0.01)

    def test_chebyshev_basis_segments(self):
        b = chebyshev_basis(np.array([1.0, 2.0, 3.0]), [(1, 2.5), (2.5, 4)], order=1)
        self.assertEqual(b.shape, (3, 4))
        self.assertTrue((b[2, :2] == 0).all())

    def simulate(self, seed=0, vrad=0.0):
        rng = np.random.default_rng(seed)
        labels = LOWER + np.array([.45, .4, .55, .5, .4, .42]) * (UPPER - LOWER)
        offs = np.array([0.15, -0.1, 0.2])
        obs = np.arange(15180, 15275, 0.21)
        m = observation_matrix(WAVE, obs, GaussianLSF(resolution=22500), vrad=vrad)
        shape = 1 + 0.2 * (obs - 15228) / 50 - 0.1 * ((obs - 15228) / 50) ** 2
        flux = (m @ self.model.evaluate(labels, offs)) * shape * 5e3
        err = np.full(len(obs), 5e3 / 300)
        return obs, flux + rng.normal(size=len(obs)) * err, err, labels, offs

    def test_fit_recovers_labels_abundances_and_continuum(self):
        obs, flux, err, labels, offs = self.simulate()
        start = labels + np.array([.1, -.1, .1, .1, .2, 60.0])
        r = fit_spectrum(self.model, obs, flux, err, GaussianLSF(resolution=22500), start, segments=[(15180, 15275)], order=2,
                         max_iterations=40)
        self.assertTrue(r.converged)
        self.assertLess(abs(r.reduced_chi2 - 1), 0.3)
        z = (r.labels - labels) / r.label_errors
        self.assertLess(np.abs(z).max(), 4.5)
        self.assertLess(np.abs((r.offsets - offs) / r.offset_errors).max(), 4.5)
        abund = absolute_abundances(self.model, r)
        self.assertEqual(set(abund), set(ELEMENTS))

    def test_fixed_offsets_and_mask(self):
        obs, flux, err, labels, offs = self.simulate()
        mask = np.ones(len(obs), bool)
        mask[:20] = False
        r = fit_spectrum(self.model, obs, flux, err, GaussianLSF(resolution=22500), labels, offsets0=offs, fit_offsets=False,
                         segments=[(15180, 15275)], order=2, mask=mask)
        np.testing.assert_array_equal(r.offsets, offs)
        self.assertEqual(r.offset_errors.tolist(), [0, 0, 0])
        self.assertFalse(r.used[:20].any())


if __name__ == "__main__":
    unittest.main()
