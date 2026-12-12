import tempfile
import unittest

import numpy as np

from aspcap import Spec1D
from aspcap.airvac import airtovac, vactoair
from aspcap.lsf import derive_kernels, gaussian_sigma
from aspcap.rbf import (GaussHermiteLSF, GaussianLSF, RBFInterpolator, SampledLSF, fit_spec1d, kernel_matrix, SpectralModel, chebyshev_basis, fit_spectrum, observation_matrix,
                        pseudo_continuum)
from aspcap.rbf.fit import absolute_abundances
from aspcap.rbf.model import PCABlock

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
    basis = np.linalg.svd(core - mean, full_matrices=False)[2][:60][None]
    rb = np.array([np.linalg.svd(resp[:, i], full_matrices=False)[2][:40] for i in range(6)])
    s = np.ones(6)
    parts = []
    for lo, hi in [(3000.0, 4250.0), (4250.0, 5500.0)]:
        t = LOWER[5] + z[:, 5] * (UPPER[5] - LOWER[5])
        m = (t > lo - 300) & (t < hi + 300)
        f = RBFInterpolator.fit(z[m], core[m], s)         # full-spectrum weights, projected like the real build
        parts.append((lo, hi, PCABlock.from_weights(f.nodes, f.weights, s, f.center, f.span, basis, mean[None])))
    f = RBFInterpolator.fit(zr, resp.reshape(n_resp, -1), s)
    pair_values = np.array([0.05 * np.outer([1, p[0], p[1]], np.exp(-0.5 * ((WAVE - 15220) / 5) ** 2)) for p in zr])
    g = RBFInterpolator.fit(zr, pair_values.reshape(n_resp, -1), s)
    pb = np.linalg.svd(np.exp(-0.5 * ((WAVE - 15220) / 5) ** 2)[None], full_matrices=False)[2][None].repeat(3, 0)
    region = dict(name="all", d_range=(-np.inf, np.inf), bins=parts,
                  resp=PCABlock.from_weights(f.nodes, f.weights, s, f.center, f.span, rb),
                  pair=PCABlock.from_weights(g.nodes, g.weights, s, g.center, g.span, pb))
    return SpectralModel(WAVE, LABELS, LOWER, UPPER, ELEMENTS, [region], (("Mg", "Fe"), ("Mg", "Ce"), ("Fe", "Ce")))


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

    def test_compressed_model_reproduces_the_input_spectra(self):
        """Away from the edges the model must match the function it was built from (core, responses, no pairs)."""
        rng = np.random.default_rng(9)
        region = dict(self.model.regions[0], pair=None)
        err = []
        for _ in range(30):
            z = 0.3 + 0.4 * rng.random(6)
            o = rng.uniform(-0.3, 0.3, 3)
            got = self.model.evaluate(LOWER + z * (UPPER - LOWER), o, region=region)
            err.append(np.abs(got - np.exp(lines(z, o))).max())
        self.assertLess(np.median(err), 0.01)

    def test_pair_terms_are_bilinear(self):
        p = LOWER + 0.45 * (UPPER - LOWER)
        no = dict(self.model.regions[0], pair=None)
        o = np.array([0.3, 0.2, 0.0])
        ratio = np.log(self.model.evaluate(p, o) / self.model.evaluate(p, o, region=no))
        np.testing.assert_allclose(ratio, 0.06 * 0.05 * np.exp(-0.5 * ((WAVE - 15220) / 5) ** 2), atol=1e-8)

    def test_higher_order_responses(self):
        """Cubic and quartic terms: zero at +-h, so the quadratic model is unchanged there, and derivatives stay exact."""
        rng = np.random.default_rng(4)
        zr = rng.random((120, 6))
        vals = np.array([np.r_[np.exp(-0.5 * ((WAVE - 15230) / 0.4) ** 2) * (1 + p[0]), -0.5 * np.exp(-0.5 * ((WAVE - 15250) / 0.4) ** 2)][None].repeat(3, 0)
                         .reshape(6, -1)[:, :len(WAVE)] for p in zr])
        f = RBFInterpolator.fit(zr, vals.reshape(120, -1), np.ones(6))
        basis = np.array([np.linalg.svd(vals[:, i], full_matrices=False)[2][:4] for i in range(6)])
        reg = dict(self.model.regions[0], resp_hi=PCABlock.from_weights(f.nodes, f.weights, np.ones(6), f.center, f.span, basis))
        m = SpectralModel(WAVE, LABELS, LOWER, UPPER, ELEMENTS, [reg], self.model.pairs, dict(response_step=0.25))
        p = LOWER + 0.45 * (UPPER - LOWER)
        for o in ([0.25, -0.25, 0.25], [0, 0, 0]):
            np.testing.assert_allclose(m.evaluate(p, o), self.model.evaluate(p, o), rtol=1e-10)
        self.assertGreater(np.abs(m.evaluate(p, [0.5, 0, 0]) / self.model.evaluate(p, [0.5, 0, 0]) - 1).max(), 1e-3)
        o = np.array([0.4, -0.3, 0.1])
        _, _, do = m.evaluate(p, o, derivative=True)
        for k in range(3):
            e = np.zeros(3)
            e[k] = 1e-5
            np.testing.assert_allclose(do[k], (m.evaluate(p, o + e) - m.evaluate(p, o - e)) / 2e-5, atol=1e-6)
        with tempfile.TemporaryDirectory() as root:
            m.save(root)
            np.testing.assert_allclose(SpectralModel.load(root).evaluate(p, o), m.evaluate(p, o), rtol=1e-6)

    def test_added_elements_match_one_block(self):
        """Elements added later in their own response block give the same model as one block holding all of them."""
        reg = self.model.regions[0]
        r, k = reg["resp"], reg["resp"].basis.shape[1]

        def sub(stacks):
            cols = np.concatenate([np.arange(i * k, (i + 1) * k) for i in stacks])
            f = r.rbf
            return PCABlock(RBFInterpolator(f.nodes, f.weights[:, cols], f.scales, f.center, f.span), r.basis[stacks])
        first = dict(reg, resp=sub([0, 1, 3, 4]), pair=None)
        m = SpectralModel(WAVE, LABELS, LOWER, UPPER, ELEMENTS[:2], [first])
        ref = SpectralModel(WAVE, LABELS, LOWER, UPPER, ELEMENTS, [dict(reg, pair=None)])
        m.add_elements(ELEMENTS[2:], [dict(resp=sub([2, 5]))])
        self.assertEqual(m.elements, ELEMENTS)
        p, o = LOWER + 0.4 * (UPPER - LOWER), np.array([0.2, -0.3, 0.35])
        for a, b in zip(m.evaluate(p, o, derivative=True), ref.evaluate(p, o, derivative=True)):
            np.testing.assert_allclose(a, b, rtol=1e-9, atol=1e-12)
        with tempfile.TemporaryDirectory() as root:
            m.save(root)
            np.testing.assert_allclose(SpectralModel.load(root).evaluate(p, o), ref.evaluate(p, o), rtol=1e-9)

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

    def test_non_gaussian_lsf_removes_the_model_resolution(self):
        """Core + wing LSF: the answer must equal the same LSF applied to an unbroadened line."""
        s40, obs = 15230 / 40000 / 2.35482, np.arange(15215, 15245, 0.21)
        parts = [(0.8, 0.29), (0.2, 0.6)]

        def response(x, line):
            return sum(a / s * np.exp(-0.5 * ((x - line) / s) ** 2) for a, s in parts)

        lsf = SampledLSF(response, lambda w: np.full(np.shape(w), 0.37))
        model = 1 - 0.5 * np.exp(-0.5 * ((WAVE - 15230) / np.hypot(0.25, s40)) ** 2)
        want = 1 - sum(a * 0.5 * np.hypot(0.25, s40) / np.hypot(0.25, s) * np.exp(
            -0.5 * ((obs - 15230) / np.hypot(0.25, s)) ** 2) for a, s in parts)
        np.testing.assert_allclose(observation_matrix(WAVE, obs, lsf) @ model, want, atol=1e-3)

    def test_spec1d_orders(self):
        obs, flux, err, labels, offs = self.simulate()
        n = len(obs) // 2
        flux = flux.copy()
        flux[10] = np.nan
        sp = Spec1D([flux[:n], flux[n:]], [err[:n], err[n:]], [obs[:n], obs[n:]])
        r = fit_spec1d(self.model, sp, GaussianLSF(resolution=22500), labels, order=2, max_iterations=40)
        self.assertTrue(np.isfinite(r.chi2))
        self.assertLess(abs(r.reduced_chi2 - 1), 0.35)
        self.assertLess(np.abs((r.offsets - offs) / r.offset_errors).max(), 4.5)
        self.assertFalse(r.used[10])

    def test_matching_kernels_agree_with_the_direct_matrix(self):
        """aspcap.lsf kernels (apStar sampling) and the one-step matrix are independent routes to the same answer."""
        wave = WAVE[::2][:2 * (len(WAVE) // 4)]
        sigma_pix = 1 / 22500 / 2.354820045 / np.log(wave[1] / wave[0])

        def target(centers, offsets):
            offsets = np.broadcast_to(offsets, (len(np.atleast_1d(centers)), np.shape(offsets)[-1]))
            return np.exp(-0.5 * (offsets / sigma_pix) ** 2) / sigma_pix / np.sqrt(2 * np.pi)

        kernels = derive_kernels(target, len(wave), [[0, len(wave) - 1]], gaussian_sigma(40000, np.log10(wave[1] / wave[0])))
        a = kernel_matrix(kernels, wave, WAVE)
        b = observation_matrix(WAVE, wave, GaussianLSF(resolution=22500))
        s40 = 15210 / 40000 / 2.354820045
        line = 1 - 0.5 * np.exp(-0.5 * ((WAVE - 15210.03) / np.hypot(0.1, s40)) ** 2)
        ok = np.diff(a.indptr) > 0
        self.assertGreater(ok.mean(), 0.8)
        self.assertLess(np.abs((a @ line - b @ line)[ok]).max(), 0.005)
        with self.assertRaisesRegex(ValueError, "coincide"):
            kernel_matrix(kernels, wave * (1 + 2e-6), WAVE)

    def test_air_wavelengths_are_converted(self):
        obs, flux, err, labels, _ = self.simulate()
        model = SpectralModel(WAVE, LABELS, LOWER, UPPER, ELEMENTS, self.model.regions, self.model.pairs, dict(frame="vacuum"))
        fit = lambda wave, vac: fit_spec1d(model, Spec1D(flux, err, wave, wavevac=vac), GaussianLSF(resolution=22500), labels,
                                           order=2, max_iterations=40)
        air = Spec1D(flux, err, vactoair(obs), wavevac=False)
        a, b = fit(obs, True), fit(air.wave, False)
        np.testing.assert_allclose(a.offsets, b.offsets, atol=1e-4)
        np.testing.assert_array_equal(air.wave, vactoair(obs))
        with self.assertRaisesRegex(ValueError, "wavevac"):
            fit(obs, None)

    def test_airvac(self):
        self.assertAlmostEqual(float(airtovac(6056.125)), 6057.8019, places=3)      # krypton line of the IDL documentation
        w = np.array([1500.0, 15740.716, 16718.957])
        np.testing.assert_allclose(vactoair(airtovac(w)), w, atol=1e-9)
        self.assertAlmostEqual(float(airtovac(15740.716)), 15745.017, places=2)

    def test_gauss_hermite_gaussian_limit(self):
        """With only the core term the APOGEE LSF is a pixel-integrated Gaussian."""
        wave = np.linspace(15290, 15160, 1000)                          # decreasing, like apVisit
        pars = np.r_[1.0, 0.0, 0, 0, 2.0, 1, 2, 0, 0, 0.0, 5.0]         # binsize Xoffset Horder Porder sigma | wings off
        lsf = GaussHermiteLSF(pars, wave)
        step = abs(wave[1] - wave[0])
        self.assertAlmostEqual(float(lsf.sigma(np.array([15230.0]))[0]), 2 * step, places=6)
        x = np.array([15230.0, 15230.0 + 2 * step])
        r = lsf.response(x, np.full(2, 15230.0))
        self.assertAlmostEqual(r[1] / r[0], np.exp(-0.5 / (1 + 1 / 48)), places=2)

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

    def test_running_mean_continuum(self):
        obs, flux, err, labels, offs = self.simulate()
        shape = 1 + 0.2 * (obs - 15228) / 50 - 0.1 * ((obs - 15228) / 50) ** 2
        flux = flux / shape * (1 + 0.01 * (obs - 15228) / 50)     # the running mean is exact only for a nearly flat continuum
        start = labels + np.array([.1, -.1, .1, .1, .2, 60.0])
        r = fit_spectrum(self.model, obs, flux, err, GaussianLSF(resolution=22500), start, segments=[(15180, 15275)],
                         continuum="running", width=30.0, max_iterations=40)
        self.assertTrue(r.converged)
        self.assertLess(abs(r.reduced_chi2 - 1), 0.3)
        self.assertLess(np.abs((r.labels - labels) / r.label_errors).max(), 4.5)
        self.assertLess(np.abs((r.offsets - offs) / r.offset_errors).max(), 4.5)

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


class ReleaseTest(unittest.TestCase):
    def test_catalog_is_pinned(self):
        from aspcap.rbf import released_models
        for e in released_models():
            f = e["file"]
            self.assertEqual(f["provider"], "google-drive")
            self.assertEqual(len(f["sha256"]), 64)
            self.assertIn(f["drive_file_id"], f["url"])

    def test_download_verify_unpack_and_load(self):
        import hashlib, io, os, tarfile
        from pathlib import Path
        from unittest import mock
        from aspcap.rbf import release
        model = toy_model(n=200, n_resp=60)
        with tempfile.TemporaryDirectory() as root:
            root = Path(root)
            model.save(root / "src" / "toy-v1")
            np.savetxt(root / "src" / "toy-v1" / "start_library.csv", LOWER[None] + 0.5 * (UPPER - LOWER)[None], delimiter=",")
            tar = root / "toy-v1.tar"
            with tarfile.open(tar, "w") as t:
                t.add(root / "src" / "toy-v1", arcname="toy-v1")
            data = tar.read_bytes()
            entry = dict(id="toy-v1", directory="toy-v1", file=dict(name="toy-v1.tar", url="u", provider="google-drive", drive_file_id="x",
                                                                    size=len(data), sha256=hashlib.sha256(data).hexdigest()))
            with mock.patch.object(release, "released_models", return_value=[entry]), \
                 mock.patch("aspcap._google_drive.open_file", side_effect=lambda *a, **k: io.BytesIO(data)), \
                 mock.patch.dict(os.environ, {}, clear=False):
                os.environ.pop("ASPCAP_RBF_MODEL", None)
                got = release.fetch_model("toy-v1", root / "cache", progress=False)
                p = LOWER + 0.4 * (UPPER - LOWER)
                np.testing.assert_allclose(got.evaluate(p), model.evaluate(p), rtol=1e-6)
                self.assertEqual(got.start_labels.shape, (6,))
                self.assertEqual(release.model_path("toy-v1", root / "cache"), (root / "cache" / "toy-v1").resolve())   # cached: no download
                bad = dict(entry, file=dict(entry["file"], sha256="0" * 64))
                with mock.patch.object(release, "released_models", return_value=[bad]):
                    with self.assertRaises(ValueError):
                        release.model_path("toy-v1", root / "cache2", progress=False)


class StartLibraryTest(unittest.TestCase):
    def test_from_spectra_and_cached_start_library(self):
        from scipy import sparse
        from aspcap.rbf import StartLibrary, start_library
        model = toy_model()
        rng = np.random.default_rng(3)
        labels = LOWER + rng.random((6, len(LABELS))) * (UPPER - LOWER)
        matrix = sparse.random(40, len(WAVE), density=0.05, random_state=4, format="csr")
        direct = StartLibrary(model, matrix, labels)
        spectra = np.array([model.evaluate(p) for p in labels])
        np.testing.assert_allclose(StartLibrary.from_spectra(model, matrix, labels, spectra).spectra, direct.spectra)
        with self.assertRaises(ValueError):
            start_library(model, matrix)            # no start_labels on the model
        model.start_labels = labels
        first = start_library(model, matrix)
        np.testing.assert_allclose(first.spectra, direct.spectra)
        self.assertIs(model._start_spectra, model.__dict__["_start_spectra"])   # kept for the next star
        np.testing.assert_allclose(start_library(model, matrix).spectra, direct.spectra)

    def test_apstar_matrix_needs_vacuum_model(self):
        from aspcap.rbf import apstar_matrix
        model = toy_model()
        model.attrs["frame"] = "air"
        with self.assertRaises(ValueError):
            apstar_matrix(model, "unused.fits")
