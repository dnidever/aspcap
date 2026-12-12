import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

from aspcap.rbf import CheckResult, check_mock, check_real
from aspcap.rbf.checks import APSTAR_NAME, REFERENCE_NAME, check_data, load_check_model
from test_rbf import LOWER, UPPER, toy_model


def checkable_toy_model():
    model = toy_model()
    model.attrs.update(frame="vacuum", resolution=40000, name="toy")
    model.start_labels = LOWER + np.random.default_rng(0).random((40, len(LOWER))) * (UPPER - LOWER)
    return model


class ChecksTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model = checkable_toy_model()

    def test_shipped_data(self):
        ref = json.loads(check_data(REFERENCE_NAME).read_text())
        self.assertEqual(ref["model"], "hge-rbf-v0.3")
        self.assertIn("Fe", ref["result"])
        self.assertTrue(check_data(APSTAR_NAME).is_file())

    def test_mock_check_runs_end_to_end(self):
        with tempfile.TemporaryDirectory() as d:
            result = check_mock(self.model, snr=0, outdir=d, verbose=False)
            self.assertIsInstance(result, CheckResult)
            self.assertTrue(result.passed, result.failures())
            self.assertEqual(len(result.files), 4)
            per_star = len(self.model.labels) + len(self.model.elements)
            self.assertEqual(len(result.rows), 4 * per_star)
            from astropy.io import fits
            header = fits.getheader(result.files[0])
            self.assertTrue(header["MOCK"])
            self.assertEqual(header["TRUE Teff"], 4750.0)

    def test_real_check_compares_with_reference(self):
        result = check_real(self.model, verbose=False)     # a toy model cannot reproduce the v0.3 reference
        self.assertFalse(result.passed)
        fe = [r for r in result.rows if r["quantity"] == "Fe"][0]
        self.assertAlmostEqual(fe["dr17"], -0.0104)
        self.assertEqual(result.rows[-1]["quantity"], "chi2")
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "ref.json"
            check_real(self.model, verbose=False, save_reference=path)
            saved = json.loads(path.read_text())
            self.assertEqual(saved["model"], "toy")
            self.assertAlmostEqual(saved["result"]["Fe"][0], fe["value"])

    def test_model_is_required(self):
        with mock.patch.dict(os.environ, {"ASPCAP_RBF_MODEL": ""}), \
                mock.patch("aspcap.rbf.release.released_models", return_value=[]):
            with self.assertRaises(ValueError):
                load_check_model(None)
        with self.assertRaises(ValueError):
            load_check_model("/nonexistent/model")

    def test_command_line_reports_missing_model(self):
        env = dict(os.environ, ASPCAP_RBF_MODEL="", PYTHONPATH=str(Path(__file__).resolve().parents[1]))
        run = subprocess.run([sys.executable, "-m", "aspcap.cli", "check", "real", "--model", "/nonexistent/model"],
                             capture_output=True, text=True, env=env)
        self.assertEqual(run.returncode, 1)
        self.assertIn("not a model directory", run.stderr)


if __name__ == "__main__":
    unittest.main()
