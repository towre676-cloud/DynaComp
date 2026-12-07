"""Check the mass rank and the structure at infinity of the stored SLICOT PEEC pencil.

Requires Python 3, NumPy and SciPy. Run: python verify_peec.py peec.mat
Use peec.mat from SLICOT/Benchmark-ModelReduction at
98c1747030c0b1bf48d9353b2dcc9c4583867ca1. The digest is checked before loading.
"""

import argparse
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.io import loadmat
from scipy.sparse import issparse


EXPECTED_SHA256 = "89daffedf5e21abe15d9731fbd7741cd5504cebc84d806237d460bfb1ab7db6b"


def dense(block):
    return block.toarray() if issparse(block) else np.asarray(block)


def dyadic_mod(value, prime):
    numerator, denominator = float(value).as_integer_ratio()
    return numerator * pow(denominator, -1, prime) % prime


def modular_block(block, prime):
    return np.array([[dyadic_mod(x, prime) for x in row] for row in block],
                    dtype=np.int64)


def modular_echelon(block, prime, pivot_columns=None):
    work = block.copy()
    pivots = []
    limit = work.shape[1] if pivot_columns is None else pivot_columns
    for col in range(limit):
        rank = len(pivots)
        candidates = np.flatnonzero(work[rank:, col])
        if len(candidates) == 0:
            continue
        pivot = rank + int(candidates[0])
        work[[rank, pivot]] = work[[pivot, rank]]
        pivot_row = work[rank] * pow(int(work[rank, col]), -1, prime) % prime
        work = (work - work[:, col:col + 1] * pivot_row) % prime
        work[rank] = pivot_row
        pivots.append(col)
    return work, pivots


def modular_kernel(block, prime):
    echelon, pivots = modular_echelon(block, prime)
    free = [i for i in range(block.shape[1]) if i not in pivots]
    basis = np.zeros((block.shape[1], len(free)), dtype=np.int64)
    basis[free] = np.eye(len(free), dtype=np.int64)
    basis[pivots] = -echelon[:len(pivots), free] % prime
    if np.any(block @ basis % prime):
        raise ArithmeticError("Kernel identity failed.")
    return basis


def rational_sparse_rank(block):
    pivots = {}
    for input_row in block:
        row = {int(j): Fraction(float(input_row[j])) for j in np.flatnonzero(input_row)}
        while row:
            col = min(row)
            factor = row[col]
            if col not in pivots:
                pivots[col] = {j: value / factor for j, value in row.items()}
                break
            for j, value in pivots[col].items():
                entry = row.get(j, 0) - factor * value
                if entry:
                    row[j] = entry
                else:
                    row.pop(j, None)
    return len(pivots)


def check_ports(inputs, outputs, dynamics, alg, dyn):
    # Indices in the original 480-dimensional coordinate order, starting at 0.
    b, c = dense(inputs).ravel(), dense(outputs).ravel()
    if set(np.flatnonzero(b)) != {479} or set(np.flatnonzero(c)) != {478}:
        raise SystemExit("Unexpected nonzero input and output coordinates.")
    if b[479] != 1 or c[478] != 1 or not {0, 166, 167, 478, 479} <= set(alg):
        raise SystemExit("Input or output identity failed.")
    # s = -e0 and l = e166 + e167 in the algebraic block. Check
    # Ba=Aaa*s, Ca=l^T*Aaa and the effective B,C at all 480 coordinates.
    for i in alg:
        if Fraction(float(b[i])) != -Fraction(float(dynamics[i, 0])):
            raise ArithmeticError("Algebraic input identity failed.")
        if Fraction(float(c[i])) != (Fraction(float(dynamics[166, i]))
                                     + Fraction(float(dynamics[167, i]))):
            raise ArithmeticError("Algebraic output identity failed.")
    for i in dyn:
        effective_b = Fraction(float(b[i])) + Fraction(float(dynamics[i, 0]))
        effective_c = (Fraction(float(c[i])) - Fraction(float(dynamics[166, i]))
                       - Fraction(float(dynamics[167, i])))
        if effective_b != -int(i == 383) or effective_c != int(i == 406):
            raise ArithmeticError("Reduced input or output does not match.")
    # With za' = za + s*u, the algebraic constraint has zero input. The
    # observed output uses y=(Cd-l^T*Aad)xd-(l^T*Ba)u; l^T*Ba is zero.
    print("After shifting algebraic variables, the input enters only at -e383.")
    print("The observed output is x406 with zero direct feedthrough (indices start at 0).")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mat", type=Path, help="Path to the source peec.mat")
    args = parser.parse_args()
    if sha256(args.mat.read_bytes()).hexdigest() != EXPECTED_SHA256:
        raise SystemExit("Input hash differs from the pinned SLICOT model.")
    data = loadmat(args.mat)
    mass, dynamics = dense(data["E"]), dense(data["A"])
    zero_rows = ~np.any(mass != 0, axis=1)
    zero_cols = ~np.any(mass != 0, axis=0)
    if mass.shape != (480, 480) or not np.array_equal(zero_rows, zero_cols):
        raise SystemExit("Unexpected block structure.")
    alg = np.flatnonzero(zero_rows)
    dyn = np.flatnonzero(~zero_rows)
    # Dot products below are bounded by 480*(prime-1)^2, within signed int64.
    prime = 65537
    m = modular_block(mass, prime)
    a = modular_block(dynamics, prime)
    mdd = m[np.ix_(dyn, dyn)]
    aaa = a[np.ix_(alg, alg)]
    ada = a[np.ix_(dyn, alg)]
    aad = a[np.ix_(alg, dyn)]
    aa = rational_sparse_rank(dynamics[np.ix_(alg, alg)])
    right = modular_kernel(aaa, prime)
    left = modular_kernel(aaa.T, prime)
    rhs = ada @ right % prime
    reduced, pivots = modular_echelon(np.column_stack((mdd, rhs)), prime, len(dyn))
    md = len(pivots)
    if (len(alg), len(dyn), md, aa) != (238, 242, 242, 178):
        raise SystemExit("Unexpected matrix ranks.")
    if right.shape != (238, 60) or left.shape != (238, 60):
        raise SystemExit("A rank drop modulo the prime prevents this check.")
    solution = reduced[:, len(dyn):]
    if np.any((mdd @ solution - rhs) % prime):
        raise ArithmeticError("Mass solve residual differs from zero.")
    coupling = (left.T @ aad % prime) @ solution % prime
    _, pivots = modular_echelon(coupling, prime)
    if len(pivots) != 60:
        raise SystemExit("Projected coupling did not have full rank.")
    _, pivots = modular_echelon((m - a) % prime, prime)
    if len(pivots) != 480:
        raise SystemExit("The independent regularity witness failed.")
    print(f"E has {len(alg)} zero rows and the same {len(alg)} zero columns.")
    print(f"The {len(dyn)} x {len(dyn)} dynamic mass block has rank {md} mod 65537.")
    print(f"This proves that E has rational rank {md}.")
    print(f"The {len(alg)} x {len(alg)} algebraic block of A has exact rational rank {aa}.")
    print("rank(E - A) = 480 mod 65537, so the pencil is regular.")
    print("The 60 x 60 projected coupling has rank 60 mod 65537.")
    # In E-t*A, eliminate its invertible upper-left block at t=0. The
    # remaining block is -t*(Aaa+t*Aad*(Edd-t*Add)^(-1)*Ada).
    # Aaa contributes 178 unit pivots inside the parentheses. Eliminate them;
    # the coefficient of t on its 60 null directions is the coupling above.
    # It is invertible, giving 60 further factors t inside the parentheses.
    # The exact rank of Aaa agrees with its modular rank, so the rational
    # nullspace bases chosen in surviving pivot charts reduce to the bases
    # checked above. All nonzero modular minors therefore lift to Q.
    print("Infinite elementary divisors: 178 of size one and 60 of size two.")
    print("Pencil index at infinity = 2; finite dimension = 480 - 178 - 2*60 = 182.")
    check_ports(data["B"], data["C"], dynamics, alg, dyn)


if __name__ == "__main__":
    main()
