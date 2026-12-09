"""Read-only validation of pinned SLICOT PEEC and random.mat reference arrays.

Usage: python tools/audit_slicot_peec_reference.py /path/to/benchmark --all
Requires NumPy/SciPy. No source files are modified.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.io import loadmat
from scipy.sparse import csc_matrix, eye
from scipy.sparse.linalg import spsolve

EXPECTED = {
    "peec.mat": "89daffedf5e21abe15d9731fbd7741cd5504cebc84d806237d460bfb1ab7db6b",
    "random.mat": "1c607f8933eb5f269f7c67a4922fc75f8fa8672f0400089bba11d8f7ba3e5d9c",
}
INDICES = (0, 53, 107, 160, 213)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def response(data, omega):
    A = csc_matrix(data["A"], dtype=float)
    n = A.shape[0]
    E = csc_matrix(data["E"], dtype=float) if "E" in data else eye(n, format="csc")
    B = csc_matrix(data["B"]).toarray().reshape(n)
    C = csc_matrix(data["C"]).toarray().reshape(n)
    D = complex(np.asarray(data["D"]).item()) if "D" in data else 0j
    return complex(C @ spsolve(1j * omega * E - A, B) + D)


def audit(directory, check_all=False):
    directory = Path(directory)
    peec = loadmat(directory / "peec.mat")
    sibling = loadmat(directory / "random.mat")
    pw = np.asarray(peec["w"]).reshape(-1)
    pm = np.asarray(peec["mag"]).reshape(-1)
    rw = np.asarray(sibling["w"]).reshape(-1)
    rm = np.asarray(sibling["mag"]).reshape(-1)
    if len(pw) != 214:
        raise ValueError("Pinned peec.mat must have exactly 214 reference rows")
    rows = []
    for i in range(len(pw)) if check_all else INDICES:
        w = float(pw[i])
        actual = response(peec, w)
        control = response(sibling, w)
        saved = complex(pm[i])
        denom = max(abs(saved), 1e-300)
        rows.append({
            "index": i,
            "omega_rad_s": w,
            "peec_relative_error": float(abs(actual - saved) / denom),
            "random_relative_error": float(abs(control - saved) / denom),
            "peec_real": actual.real, "peec_imag": actual.imag,
            "saved_real": saved.real, "saved_imag": saved.imag,
        })
    digests = {k: sha256(directory / k) for k in EXPECTED}
    result = {
        "pinned_sha256": all(digests[k] == EXPECTED[k] for k in EXPECTED),
        "digests": digests,
        "duplicate_frequency_and_response_arrays":
            bool(np.array_equal(pw, rw) and np.array_equal(pm, rm)),
        "checked": len(rows),
        "peec_relative_error_above_1e_8": sum(
            r["peec_relative_error"] > 1e-8 for r in rows),
        "random_relative_error_below_1e_8": sum(
            r["random_relative_error"] <= 1e-8 for r in rows),
        "max_random_relative_error": max(
            r["random_relative_error"] for r in rows),
        "rows": rows,
    }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--all", action="store_true", dest="check_all")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = audit(args.directory, args.check_all)
    report = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(report)
    else:
        print(report)
    if not result["pinned_sha256"]:
        raise SystemExit("Different source revision: do not reuse this certificate")
    if not result["duplicate_frequency_and_response_arrays"]:
        raise SystemExit("Historical duplicate-array issue not reproduced")
    if (result["peec_relative_error_above_1e_8"] != result["checked"] or
        result["random_relative_error_below_1e_8"] != result["checked"]):
        raise SystemExit("Unexpected response mismatch pattern")
