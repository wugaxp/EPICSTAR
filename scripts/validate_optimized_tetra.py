#!/usr/bin/env python3
"""Compare linear and optimized tetrahedron `epic.g2` outputs.

The two runs must use the same q block, band windows and energy grid; only
the optional 8th input line differs (`tetrahedron` vs
`tetrahedron-optimized`).  The script checks grid headers, finite values and
reports the interface change produced by the QE 20-point optimized stencil.
It is a lightweight regression check, not a replacement for a k-mesh
convergence test against Gaussian broadening.
"""
from __future__ import annotations
import argparse
import math
from pathlib import Path


def read_g2(path: Path):
    lines = path.read_text().splitlines()
    header = lines[:4]
    rows = []
    for line in lines[4:]:
        parts = line.split()
        if len(parts) < 4:
            continue
        try:
            ijk = tuple(int(x) for x in parts[:3])
            vals = [float(x) for x in parts[3:]]
        except ValueError:
            continue
        rows.append((ijk, vals))
    return header, rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("linear", type=Path)
    ap.add_argument("optimized", type=Path)
    ap.add_argument("--max-edge-zero-fraction", type=float, default=1.0,
                    help="allowed fraction of linear-nonzero bins missing in optimized")
    args = ap.parse_args()
    h1, a = read_g2(args.linear)
    h2, b = read_g2(args.optimized)
    if [x.split() for x in h1] != [x.split() for x in h2]:
        print("FAIL: grid headers differ")
        return 2
    if len(a) != len(b):
        print("FAIL: row count differs", len(a), len(b))
        return 2
    nvals = nedge = nlin_nz = nopt_nz = 0
    max_abs = 0.0
    max_rel = 0.0
    for (la, va), (lb, vb) in zip(a, b):
        if la != lb or len(va) != len(vb):
            print("FAIL: row ordering/shape differs at", la, lb)
            return 2
        for x, y in zip(va, vb):
            if not (math.isfinite(x) and math.isfinite(y)):
                print("FAIL: non-finite value at", la)
                return 2
            nvals += 1
            d = abs(y - x)
            max_abs = max(max_abs, d)
            if abs(x) > 1e-14:
                max_rel = max(max_rel, d / abs(x))
            nlin_nz += int(abs(x) > 1e-14)
            nopt_nz += int(abs(y) > 1e-14)
            if abs(x) <= 1e-14 and abs(y) > 1e-14:
                nedge += 1
    print(f"values={nvals} linear_nonzero={nlin_nz} optimized_nonzero={nopt_nz}")
    print(f"max_abs_diff={max_abs:.6g} max_rel_diff={max_rel:.6g}")
    print(f"optimized_only_edge_values={nedge}")
    if max_abs == 0.0:
        print("FAIL: optimized output is identical to linear output (unexpected)")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
