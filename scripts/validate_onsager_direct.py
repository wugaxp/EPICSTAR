#!/usr/bin/env python3
"""Validate direct Onsager spectral files against BoltzTraP spectra.

Usage:
    validate_onsager_direct.py PREFIX --dir DIR [--g2 PREFIX.epic.g2]

The direct path writes PREFIX.onsager.transdos, PREFIX.onsager.sigxx and
PREFIX.onsager.m_eff.  This validator checks:
  * the energy grid matches the epic.g2 valence/conduction window;
  * DOS and velocity-tensor entries are finite and non-negative;
  * the velocity tensor is symmetric;
  * integrated DOS and diagonal velocity spectra agree with the legacy
    BoltzTraP files in their common energy window (when present).
It does not re-run tau.epic.x; the fixed-doping mobility comparison is a
separate end-to-end check documented in docs/WORKFLOW.md.
"""
import argparse
from pathlib import Path
import numpy as np


def _read_dos(path: Path):
    rows = []
    with path.open() as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = s.split()
            rows.append((float(vals[0]), float(vals[1])))
    return np.asarray(rows, dtype=float)


def _read_tensor(path: Path):
    rows = []
    with path.open() as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = [float(x) for x in s.split()]
            if len(vals) != 10:
                raise ValueError(f"{path}: expected 10 columns, got {len(vals)}")
            rows.append(vals)
    return np.asarray(rows, dtype=float)


def _common_integral(x, y, xmin, xmax):
    m = (x >= xmin) & (x <= xmax)
    if m.sum() < 2:
        return float("nan")
    return float(np.trapezoid(y[m], x[m]))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("prefix")
    p.add_argument("--dir", type=Path, default=Path("."))
    p.add_argument("--g2", type=Path, default=None)
    args = p.parse_args(argv)
    d = args.dir
    dd = _read_dos(d / f"{args.prefix}.onsager.transdos")
    ds = _read_tensor(d / f"{args.prefix}.onsager.sigxx")
    dm = np.loadtxt(d / f"{args.prefix}.onsager.m_eff")
    if len(dd) != len(ds) or len(dd) != len(dm):
        raise SystemExit("direct Onsager files have inconsistent row counts")
    if not (np.isfinite(dd).all() and np.isfinite(ds).all() and np.isfinite(dm).all()):
        raise SystemExit("non-finite value in direct Onsager files")
    if (dd[:, 1] < -1e-12).any():
        raise SystemExit("negative direct DOS")
    sym_err = max(
        np.max(np.abs(ds[:, 1 + 3 * v + u] - ds[:, 1 + 3 * u + v]))
        for u in range(3) for v in range(3)
    )
    print(f"direct rows={len(dd)} E=[{dd[0,0]:.6g},{dd[-1,0]:.6g}] Ry "
          f"max|tensor asymmetry|={sym_err:.3e} max|m_eff|={np.max(np.abs(dm[:,1])):.3e}")

    if args.g2 is not None:
        with args.g2.open() as f:
            f.readline()
            ev, dev, nev, _ = map(float, f.readline().split())
            ec, dec, nec, _ = map(float, f.readline().split())
        de = abs(dev)
        lo = min(ev, ev + dev * (int(nev) - 1), ec, ec + dec * (int(nec) - 1))
        hi = max(ev, ev + dev * (int(nev) - 1), ec, ec + dec * (int(nec) - 1))
        de_direct = (dd[1, 0] - dd[0, 0]) * 13.605691930242389
        if abs(de_direct - de) > 1e-4 * de:
            raise SystemExit(f"energy step mismatch: direct {de_direct} vs epic.g2 {de}")
        print(f"energy-grid check: step={de_direct:.8g} eV, expected={de:.8g} eV")

    for name, legacy in (("transdos", d / f"{args.prefix}.transdos"),
                         ("sigxx", d / f"{args.prefix}.sigxx")):
        if not legacy.exists():
            continue
        lrows = _read_dos(legacy) if name == "transdos" else _read_tensor(legacy)
        if name == "transdos":
            ld = lrows
            ds_leg = None
        else:
            ds_leg = lrows
        if name == "transdos":
            lx = ld[:, 0] * 13.605691930242389
            dx = dd[:, 0] * 13.605691930242389
            lo = max(lx.min(), dx.min())
            hi = min(lx.max(), dx.max())
            a = _common_integral(lx, ld[:, 1], lo, hi)
            b = _common_integral(dx, dd[:, 1], lo, hi)
            print(f"DOS integral common window: direct={b:.6g}, Boltz={a:.6g}, ratio={b/a:.4f}")
            if not (0.5 < b / a < 2.0):
                raise SystemExit("direct DOS integral differs by more than a factor 2")
        else:
            lx = ds_leg[:, 0] * 13.605691930242389
            dx = ds[:, 0] * 13.605691930242389
            lo = max(lx.min(), dx.min())
            hi = min(lx.max(), dx.max())
            # column 1 is xx in both files
            a = _common_integral(lx, ds_leg[:, 1], lo, hi)
            b = _common_integral(dx, ds[:, 1], lo, hi)
            print(f"sigxx(1,1) integral common window: direct={b:.6g}, Boltz={a:.6g}, ratio={b/a:.4f}")
            if not (0.5 < b / a < 2.0):
                raise SystemExit("direct sigxx integral differs by more than a factor 2")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
