#!/usr/bin/env python3
"""Validate EPIC STAR q-direction-resolved Frohlich tables.

The script is intentionally dependency-free.  It checks that
``<froh>.qdir`` has normalized solid-angle weights and that the weighted
directional averages reproduce the legacy spherical record in ``<froh>``.
This catches broken mode ordering, missing angular weights and unit mistakes
without running a full DFPT calculation.
"""
import math
import sys
from pathlib import Path


def read_froh(path: Path):
    lines = [ln for ln in path.read_text().splitlines() if ln.strip()]
    if len(lines) < 4:
        raise ValueError("truncated .froh file")
    # Two header lines, one line per mode, then eps_r and its value.
    mode_lines = []
    eps = None
    for ln in lines[2:]:
        tok = ln.split()
        if tok and tok[0].lower() == "eps_r":
            continue
        if len(tok) == 1 and eps is None:
            eps = float(tok[0])
            continue
        if len(tok) >= 3:
            mode_lines.append((float(tok[1]), float(tok[2])))
    return mode_lines, eps


def read_qdir(path: Path):
    with path.open() as fh:
        header = fh.readline()
        if "qdir" not in header.lower():
            raise ValueError("not a frohlich qdir table")
        nq, nm = map(int, fh.readline().split())
        weights = []
        qhats = []
        freqs = [[0.0] * nm for _ in range(nq)]
        c2 = [[0.0] * nm for _ in range(nq)]
        for d in range(nq):
            tok = list(map(float, fh.readline().split()))
            if len(tok) < 4:
                raise ValueError("bad qdir direction row")
            qhats.append(tok[:3])
            weights.append(tok[3])
            for m in range(nm):
                fr, cc = map(float, fh.readline().split())
                freqs[d][m] = fr
                c2[d][m] = cc
    return nm, weights, qhats, freqs, c2


def main():
    if len(sys.argv) != 3:
        print("usage: validate_frohlich_qdir.py <file.froh> <file.froh.qdir>")
        return 2
    scalar, eps = read_froh(Path(sys.argv[1]))
    nm, weights, qhats, freqs, c2 = read_qdir(Path(sys.argv[2]))
    if nm != len(scalar):
        raise ValueError(f"mode count mismatch: .froh={len(scalar)} qdir={nm}")
    wsum = sum(weights)
    if abs(wsum - 1.0) > 2e-4:
        raise ValueError(f"qdir weights sum to {wsum:.8f}, not 1")
    worst_f = 0.0
    worst_c = 0.0
    for m, (f_ref, c_ref) in enumerate(scalar):
        f_avg = sum(weights[d] * freqs[d][m] for d in range(len(weights)))
        c_avg = sum(weights[d] * c2[d][m] for d in range(len(weights)))
        ff = max(abs(f_ref), 1.0e-4)
        cc = max(abs(c_ref), 1.0e-12)
        df = abs(f_avg - f_ref) / ff if abs(f_ref) > 1.0e-4 else abs(f_avg - f_ref)
        dc = abs(c_avg - c_ref) / cc if abs(c_ref) > 1.0e-12 else abs(c_avg - c_ref)
        worst_f = max(worst_f, df)
        worst_c = max(worst_c, dc)
        print(f"mode {m + 1:3d}: freq {f_ref:12.5f} vs {f_avg:12.5f} cm^-1 "
              f"({df:.2e}), c2 {c_ref:.8e} vs {c_avg:.8e} ({dc:.2e})")
    print(f"eps_r={eps}  nqdir={len(weights)}  sum_weights={wsum:.8f}")
    if worst_f > 2e-3 or worst_c > 2e-3:
        raise ValueError("qdir average does not reproduce spherical .froh record")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
