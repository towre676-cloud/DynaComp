"""Hermetic unit tests for the PEEC reference validator; no network or MAT data needed."""
import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
from scipy.sparse import csc_matrix

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from audit_slicot_peec_reference import response, sha256


class SlicotReferenceAuditTests(unittest.TestCase):
    def test_dense_and_sparse_descriptor_response(self):
        mats = {
            "A": np.array([[-2.0]]),
            "E": np.array([[3.0]]),
            "B": np.array([[4.0]]),
            "C": np.array([[5.0]]),
            "D": np.array([[0.25]]),
        }
        expected = 20.0 / (2.0 + 3.0j * 7.0) + 0.25
        self.assertAlmostEqual(abs(response(mats, 7.0) - expected), 0.0, places=13)
        for name in ("A", "E", "B", "C"):
            mats[name] = csc_matrix(mats[name])
        self.assertAlmostEqual(abs(response(mats, 7.0) - expected), 0.0, places=13)

    def test_implicit_identity_mass_matrix(self):
        mats = {"A": np.array([[-1.]]), "B": np.array([[1.]]), "C": np.array([[1.]])}
        self.assertAlmostEqual(abs(response(mats, 1.5) - 1/(1+1.5j)), 0.0, places=13)

    def test_source_digest_is_stable(self):
        with tempfile.TemporaryDirectory() as td:
            path = Path(td) / "fixture"
            path.write_bytes(b"abc")
            self.assertEqual(sha256(path),
                             "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad")


if __name__ == "__main__":
    unittest.main()
