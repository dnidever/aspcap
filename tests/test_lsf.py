"""Residual convolution must match shifted lines without hiding sharpening."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import numpy as np
from aspcap.lsf import (
    solve_kernel,
    derive_kernels,
    MatchingKernels,
    gaussian_sigma,
)


def gaussian(center, offset, sigma=1.4, shift=0):
    return np.exp(-0.5 * ((np.asarray(offset) - shift) / sigma) ** 2) / (
        np.sqrt(2 * np.pi) * sigma
    )


class MatchingTests(unittest.TestCase):
    def test_gaussian_broadening_recovers_expected_width(self):
        w, d = solve_kernel(gaussian, 100.0, 0.8, max_error=0.003)
        self.assertTrue(d["accepted"], d)
        x = np.arange(-12, 13)
        self.assertAlmostEqual(w.sum(), 1, places=12)
        self.assertAlmostEqual(np.sum(w * x * x), 1.4**2 - 0.8**2, delta=0.02)

    def test_asymmetric_kernel_has_ferre_input_offset_sign(self):
        target = lambda c, o: gaussian(c, o, 1.4, 0.35)
        w, d = solve_kernel(target, 100.0, 0.8, max_error=0.005)
        self.assertTrue(d["accepted"], d)
        self.assertAlmostEqual(np.sum(w * np.arange(-12, 13)), -0.35, delta=0.01)

    def test_narrower_target_is_not_accepted_as_smoothing(self):
        w, d = solve_kernel(lambda c, o: gaussian(c, o, 0.7), 100.0, 1.2)
        self.assertFalse(d["accepted"])
        self.assertTrue(d["frequency_gain"] > 1.02 or d["max_error"] > 0.01)

    def test_subpixel_validation_detects_undersampled_preconvolution(self):
        w, d = solve_kernel(gaussian, 100.0, 0.3)
        self.assertFalse(d["accepted"])
        self.assertGreater(d["max_error"], 0.01)

    def test_positive_mode(self):
        w, d = solve_kernel(gaussian, 100.0, 0.8, nonnegative=True, max_error=0.005)
        self.assertTrue(d["accepted"], d)
        self.assertGreaterEqual(w.min(), 0)

    def test_chip_masks_archive_and_fortran_order(self):
        k = derive_kernels(
            gaussian, 300, [[150, 299], [0, 120]], 0.8, stride=30, validation_stride=10
        )
        self.assertTrue(k.valid.any())
        self.assertFalse(k.valid[121:150].any())
        self.assertFalse(k.valid[:25].any())
        matched = k.apply(np.ones(300))
        np.testing.assert_allclose(matched[k.valid], 1, atol=1e-12)
        self.assertTrue(np.isnan(matched[~k.valid]).all())
        with TemporaryDirectory() as directory:
            p = Path(directory)
            k.save(p / "kernels.npz")
            restored = MatchingKernels.read(p / "kernels.npz")
            np.testing.assert_array_equal(k.weights, restored.weights)
            with self.assertRaises(ValueError):
                k.write_ferre(p / "lsf.dat")
            options = k.write_ferre(p / "lsf.dat", allow_invalid=True)
            self.assertEqual(options["LSF"], 12)
            actual = np.loadtxt(p / "lsf.dat").reshape(k.weights.shape, order="F")
            np.testing.assert_allclose(actual, k.weights, atol=1e-12)

    def test_variable_lsf_matches_an_off_pixel_line_spectrum(self):
        def target(centers, offsets):
            width = 1.3 + 0.2 * np.sin(np.asarray(centers) / 150)
            return gaussian(centers, offsets, width[:, None], 0.17)

        k = derive_kernels(target, 300, [[0, 299]], 0.8, stride=24, validation_stride=8)
        pixel = np.arange(300)
        sources = np.array([65.137, 104.391, 108.837, 161.713, 230.219])
        amplitudes = np.array([0.5, 0.8, 0.3, 0.6, 0.7])
        pre = 1 - sum(
            a * gaussian(c, pixel - c, 0.8) for c, a in zip(sources, amplitudes)
        )
        truth = 1 - np.sum(
            amplitudes[:, None] * target(sources, pixel[None, :] - sources[:, None]),
            axis=0,
        )
        actual = k.apply(pre)
        self.assertGreater(k.valid.sum(), 200)
        self.assertLess(np.max(abs(actual[k.valid] - truth[k.valid])), 0.001)

    def test_apstar_file_reader_needs_no_drp_or_doppler(self):
        import builtins
        from unittest.mock import patch
        from astropy.io import fits
        from astropy.table import Table
        from aspcap._lsf_parameters import pack_parameters
        from aspcap._apstar_lsf import evaluate_apogee_gh
        from aspcap.lsf import from_apstar
        from scipy.special import ndtr

        gh = np.zeros((6, 1))
        gh[0, 0] = 1.4
        packed = pack_parameters(
            dict(
                binsize=1.0,
                Xoffset=0.0,
                Horder=5,
                Porder=np.zeros(6, int),
                GHcoefs=gh,
                Wproftype=1,
                nWpar=2,
                WPorder=np.zeros(2, int),
                Wcoefs=np.array([[0.0], [3.0]]),
            )
        )
        x = np.arange(-12, 13.0)
        np.testing.assert_allclose(
            evaluate_apogee_gh(x, [100.0], packed),
            ndtr((x + 0.5) / 1.4) - ndtr((x - 0.5) / 1.4),
            atol=1e-15,
        )
        table = Table(
            dict(
                ROW=[0],
                STATUS=["OK"],
                NPARS=[len(packed)],
                PARAMETERS=[packed],
                DOMAINS=[np.array([[10, 160], [180, 320], [340, 490]])],
                MAXERR=[0.001],
            )
        )
        original_import = builtins.__import__

        def guarded(name, *args, **kwargs):
            if name.split(".")[0] in ("apogee_drp", "doppler"):
                raise AssertionError("Unexpected dependency " + name)
            return original_import(name, *args, **kwargs)

        with TemporaryDirectory() as directory:
            file = Path(directory) / "apStar-test.fits"
            image = fits.ImageHDU(np.ones((1, 512)))
            image.header.update(CRVAL1=4.179, CDELT1=6e-6, CRPIX1=1)
            fits.HDUList(
                [fits.PrimaryHDU(), image, fits.BinTableHDU(table, name="LSF TABLE")]
            ).writeto(file)
            with patch("builtins.__import__", side_effect=guarded):
                k, wave = from_apstar(file, resolving_power=40000)
            self.assertGreater(k.valid.sum(), 200)
            np.testing.assert_allclose(wave, 10 ** (4.179 + np.arange(512) * 6e-6))
            self.assertEqual(k.metadata["target_status"], "OK")

    def test_resolving_power_uses_actual_log_sampling(self):
        self.assertAlmostEqual(gaussian_sigma(40000, 6e-6), 0.7684495234, places=8)
        with self.assertRaises(ValueError):
            gaussian_sigma(0, 6e-6)
