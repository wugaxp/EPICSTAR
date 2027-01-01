#!/usr/bin/env python3
"""Cross-check tau.epic.x external alloy-table rates against an independent
Python evaluation of the same table and transport files.

Usage:
  python3 validate_alloy_table.py --dir /path/to/tau/run \
      --prefix vca085 --table x085.alloy.table --volume 44.4679730494

The script reads ``PREFIX.epic.g2`` for ev/ec, ``PREFIX.transdos`` for the
total DOS, and ``PREFIX.invtau_alloy.dat`` written by ``tau.epic.x``.  It
recomputes both the conduction multivalley formula and the valence dV_h rate
from the table in SI/eV units and reports the maximum relative difference.
"""
from __future__ import annotations

import argparse
import math
from pathlib import Path

RY_EV = 13.605693122994
E_CHARGE = 1.602176634e-19
HBAR_J = 1.054571817e-34
M0 = 9.1093837015e-31


def read_table(path: Path):
    lines = [l.strip() for l in path.read_text().splitlines() if l.strip()]
    if lines[0] != "EPICSTAR_ALLOY_TABLE_V2":
        raise ValueError(f"{path}: bad header")
    p = lines[1].split()
    x, strain, nval, dV = float(p[0]), float(p[1]), int(p[2]), float(p[3])
    weight = float(p[4]) if len(p) > 4 else x * (1.0 - x)
    valleys = {}
    order = []
    for line in lines[2:2 + nval]:
        q = line.split()
        name = q[0]
        order.append(name)
        valleys[name] = [float(v) for v in q[1:]]
    S = {(n, m): 0.0 for n in order for m in order}
    for line in lines[2 + nval:]:
        q = line.split()
        if len(q) != 3:
            raise ValueError(f"{path}: malformed channel row {line}")
        S[(q[0], q[1])] = float(q[2])
    return x, strain, dV, weight, order, valleys, S


def dos_per_volume_dev(E, ml, mt, al, at):
    """Return spin-summed states/(eV m^3) per valley."""
    if E <= 0.0:
        return 0.0
    md = (ml * mt * mt) ** (1.0 / 3.0) * M0
    pref = math.sqrt(2.0) * md * math.sqrt(md) / (math.pi ** 2 * HBAR_J ** 3)
    xl, xt = 1.0 + al * E, 1.0 + at * E
    if abs(al) < 1e-14 and abs(at) < 1e-14:
        R = 1.0
    else:
        R = math.sqrt(xl) * xt + E / 3.0 * (
            al * xt / math.sqrt(xl) + 2.0 * at * math.sqrt(xl))
    return pref * math.sqrt(E * E_CHARGE) * R * E_CHARGE


def parse_epic_g2(path: Path):
    with path.open() as fh:
        fh.readline()
        ev = float(fh.readline().split()[0])
        ec = float(fh.readline().split()[0])
    return ev, ec


def parse_transdos(path: Path, gs: float):
    out = {}
    rows = []
    with path.open() as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            q = s.split()
            if len(q) < 2:
                continue
            E_ry, dos_ry = float(q[0]), float(q[1])
            E_ev = E_ry * RY_EV
            do_ev = dos_ry / RY_EV * gs
            rows.append((E_ev, do_ev))
    # energy grid in tau is the same order as transdos
    return rows


def parse_invtau(path: Path):
    rows = []
    with path.open() as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            q = s.split()
            if len(q) >= 6:
                rows.append([float(x) for x in q[:6]])
    return rows


def expected_rows(table, order, valleys, S, x, dV, weight, rows, ev, ec, dos_rows, gs, volume_a3):
    # tau.epic converts volume from Ang^3 to m^3.
    vol = volume_a3 * 1e-30
    pref_el = math.pi * weight * (vol / 2.0) / (HBAR_J / E_CHARGE)
    pref_h = math.pi * weight * (4.0 * vol) / (HBAR_J / E_CHARGE)
    sige = set(order) >= {"D2", "D4", "L", "G"}
    # map dos by rounded energy (transdos and invtau share the grid)
    dos_map = {round(e, 9): d for e, d in dos_rows}
    out = []
    for row in rows:
        E = row[1]
        if E >= ec:
            eabs = E - ec
            w = []
            d = []
            for name in order:
                deg, edge, ml, mt, al, at = valleys[name]
                ekin = eabs - edge
                g = dos_per_volume_dev(ekin, ml, mt, al, at)
                d.append(g)
                w.append(deg * g)
            wsum = sum(w)
            rt = [0.0, 0.0, 0.0]
            total = 0.0
            if wsum > 0:
                for ia, n in enumerate(order):
                    for ib, m in enumerate(order):
                        if w[ia] == 0.0 or d[ib] == 0.0:
                            continue
                        if sige:
                            if m in ("D2", "D4"):
                                j = 0
                            elif m == "L":
                                j = 1
                            elif m in ("G", "Gamma"):
                                j = 2
                            else:
                                j = None
                        else:
                            j = ib if ib < 3 else None
                        contrib = w[ia] * pref_el * S[(n, m)] * d[ib]
                        total += contrib
                        if j is not None:
                            rt[j] += contrib
                rt = [v / wsum for v in rt]
                total /= wsum
            out.append((E, rt[0], rt[1], rt[2], total))
        elif E <= ev:
            # nearest transdos row
            key = min(dos_map, key=lambda z: abs(z - E))
            dos_ev = dos_map[key]
            rho = max(dos_ev / 2.0 / vol, 0.0)
            r = pref_h * rho * dV * dV
            out.append((E, r, 0.0, 0.0, r))
        else:
            out.append((E, 0.0, 0.0, 0.0, 0.0))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dir", type=Path, required=True)
    ap.add_argument("--prefix", default="vca085")
    ap.add_argument("--table", type=Path, required=True)
    ap.add_argument("--volume", type=float, required=True)
    ap.add_argument("--gs", type=float, default=2.0)
    ap.add_argument("--tol", type=float, default=5e-3)
    args = ap.parse_args()
    x, strain, dV, weight, order, valleys, S = read_table(args.table)
    ev, ec = parse_epic_g2(args.dir / f"{args.prefix}.epic.g2")
    dos_rows = parse_transdos(args.dir / f"{args.prefix}.transdos", args.gs)
    got = parse_invtau(args.dir / f"{args.prefix}.invtau_alloy.dat")
    exp = expected_rows(order, order, valleys, S, x, dV, weight, got, ev, ec,
                         dos_rows, args.gs, args.volume)
    checked = 0
    worst = 0.0
    worst_e = None
    for g, e in zip(got, exp):
        for j in range(4):
            a, b = g[2 + j], e[1 + j]
            if abs(a) < 1e-20 and abs(b) < 1e-20:
                continue
            rel = abs(a - b) / max(abs(a), abs(b), 1e-30)
            if rel > worst:
                worst, worst_e = rel, (g[1], j)
            checked += 1
    print(f"checked {checked} rate entries ({len(got)} energy rows); "
          f"max relative difference = {worst:.3e} at E/j={worst_e}")
    if worst > args.tol:
        raise SystemExit(f"FAIL: max relative difference {worst:.3e} > {args.tol}")
    print("OK")


if __name__ == "__main__":
    main()
