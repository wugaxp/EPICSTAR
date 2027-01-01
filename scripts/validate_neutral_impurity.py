#!/usr/bin/env python3
"""Check tau.epic.x Erginsoy neutral-impurity rates against an independent SI formula.

Usage:
    python3 validate_neutral_impurity.py --dir DIR [--prefix PREFIX]
        --n-neutral N [--eps-r EPS]

Reads PREFIX.invtau_neutral.dat and PREFIX.m_eff.dat and compares the
energy-resolved neutral rate with

    1/tau = 20 * eps_r * eps0 * n_neutral * hbar^3 / (e^2 m_star^2).

The test is a unit-convention check, not a material-specific validation.
"""
from __future__ import annotations

import argparse
import math
from pathlib import Path


EPS0 = 8.8541878128e-12
HBAR = 1.054571817e-34
E_CHARGE = 1.602176634e-19
M_ELECTRON = 9.1093837015e-31


def read_neutral(path: Path) -> list[tuple[float, float, float]]:
    rows = []
    for line in path.read_text().splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        parts = line.split()
        if len(parts) >= 3:
            rows.append((float(parts[0]), float(parts[1]), float(parts[2])))
    return rows


def read_meff(path: Path) -> list[tuple[float, float]]:
    rows = []
    for line in path.read_text().splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        parts = line.split()
        if len(parts) >= 2:
            rows.append((float(parts[0]), float(parts[1])))
    return rows


def expected_rate(m_eff: float, n_neutral: float, eps_r: float) -> float:
    return (20.0 * eps_r * EPS0 * n_neutral * HBAR**3 /
            (E_CHARGE**2 * (m_eff * M_ELECTRON)**2))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--prefix", default="Si")
    ap.add_argument("--n-neutral", type=float, required=True)
    ap.add_argument("--eps-r", type=float, required=True)
    ap.add_argument("--rtol", type=float, default=1e-3)
    args = ap.parse_args()
    d = Path(args.dir)
    neutral = read_neutral(d / f"{args.prefix}.invtau_neutral.dat")
    meff = read_meff(d / f"{args.prefix}.m_eff.dat")
    if not neutral:
        raise SystemExit("no neutral-rate rows")
    by_e = {e: m for e, m in meff}
    worst = 0.0
    checked = 0
    for mu, energy, rate in neutral:
        m = by_e.get(energy)
        if m is None:
            # match the nearest tabulated energy within 1e-5 eV
            matches = [(abs(e - energy), v) for e, v in meff
                       if abs(e - energy) < 1e-5]
            if not matches:
                continue
            m = min(matches)[1]
        if abs(m) <= 0.0:
            continue
        want = expected_rate(abs(m), abs(args.n_neutral), args.eps_r)
        rel = abs(rate - want) / max(want, 1e-300)
        worst = max(worst, rel)
        checked += 1
    if checked == 0:
        raise SystemExit("no overlapping neutral/effective-mass rows")
    print(f"checked {checked} rows; max relative error {worst:.3e}")
    if worst > args.rtol:
        raise SystemExit(f"rate mismatch: {worst:.3e} > {args.rtol:.3e}")


if __name__ == "__main__":
    main()
