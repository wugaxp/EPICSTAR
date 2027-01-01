#!/usr/bin/env python3
"""Validate EPIC STAR Q2D polar Frohlich tables.

The table produced by ``frohlich.x`` with ``lfroh_2d=.true.`` is a
mode-level, long-wavelength Q2D dipolar table.  This checker verifies the
on-disk format, slab geometry, finite/positive strengths and the optional
zero-3D-component invariant of the companion legacy ``.froh`` record.
It is intentionally dependency-free.
"""
from __future__ import annotations

import argparse
import math
import tempfile
from pathlib import Path


def parse_q2d(path: Path):
    lines = [ln.rstrip("\n") for ln in path.read_text().splitlines()]
    if not lines or "EPIC STAR frohlich q2d" not in lines[0]:
        raise ValueError("not an EPIC STAR .froh.q2d table")
    data = [ln for ln in lines[1:] if ln.strip()]
    if len(data) < 5:
        raise ValueError("truncated .froh.q2d table")
    head = data[0].split()
    nmodes = int(head[0])
    area = float(head[1])
    c = float(head[2])
    alpha = []
    for i in range(3):
        row = [float(x) for x in data[1 + i].split()]
        if len(row) != 3:
            raise ValueError(f"alpha2D row {i} is not 3 columns")
        alpha.append(row)
    modes = []
    for ln in data[4:]:
        tok = ln.split()
        if len(tok) < 4:
            raise ValueError("q2d mode line needs freq c2_in c2_out s2")
        modes.append(tuple(float(x) for x in tok[:4]))
    if len(modes) != nmodes:
        raise ValueError(f"header nmodes={nmodes} but {len(modes)} mode rows")
    return nmodes, area, c, alpha, modes


def parse_froh(path: Path):
    modes = []
    eps = None
    lines = [ln.strip() for ln in path.read_text().splitlines() if ln.strip()]
    for ln in lines[2:]:
        tok = ln.split()
        if not tok:
            continue
        if tok[0].lower() == "eps_r":
            continue
        if len(tok) == 1 and eps is None:
            eps = float(tok[0])
            continue
        if len(tok) >= 4:
            modes.append((float(tok[1]), float(tok[2])))
    return modes, eps


def validate(path: Path, froh: Path | None = None):
    nmodes, area, c, alpha, modes = parse_q2d(path)
    if not (math.isfinite(area) and area > 0.0):
        raise ValueError(f"invalid area {area}")
    if not (math.isfinite(c) and c > 0.0):
        raise ValueError(f"invalid height {c}")
    for i in range(3):
        for j in range(3):
            if not math.isfinite(alpha[i][j]):
                raise ValueError("non-finite alpha2D")
            if abs(alpha[i][j] - alpha[j][i]) > 1e-6 * max(1.0, abs(alpha[i][j])):
                raise ValueError("alpha2D is not symmetric")
    for i, (freq, c2in, c2out, s2) in enumerate(modes, 1):
        if not all(math.isfinite(x) for x in (freq, c2in, c2out, s2)):
            raise ValueError(f"non-finite mode {i}")
        if c2in < 0.0 or c2out < 0.0 or s2 < 0.0:
            raise ValueError(f"negative Q2D strength at mode {i}")
    extra = ""
    if froh is not None:
        fmodes, eps = parse_froh(froh)
        if len(fmodes) != nmodes:
            raise ValueError(f".froh has {len(fmodes)} modes, q2d has {nmodes}")
        if eps is None or eps <= 0.0:
            raise ValueError("invalid .froh eps_r")
        if any(abs(c2) > 1e-14 for _, c2 in fmodes):
            raise ValueError("q2d .froh companion must have zero 3D c2")
        extra = f" froh_eps={eps:.6g}"
    print(f"Q2D table OK: nmodes={nmodes} area={area:.6f} Ang^2 c={c:.6f} Ang{extra}")
    print("alpha2D trace = %.6f Ang" % (alpha[0][0] + alpha[1][1] + alpha[2][2]))
    return 0


def self_test():
    text = """# EPIC STAR frohlich q2d v1
       2    12.00000000        20.00000000
        4.00000000        0.00000000        0.00000000
        0.00000000        4.00000000        0.00000000
        0.00000000        0.00000000        4.00000000
      300.00000000        0.12000000        0.03000000        0.00000000
      400.00000000        0.08000000        0.02000000        0.25000000
"""
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "x.froh.q2d"
        p.write_text(text)
        assert validate(p) == 0
        f = Path(d) / "x.froh"
        f.write_text("# mode freq c2 rate\n# cm^-1\n1 300 0 0\n2 400 0 0\neps_r\n9.0\n")
        assert validate(p, f) == 0
        p.write_text(text.replace("0.12000000", "-0.12000000"))
        try:
            validate(p)
        except ValueError:
            pass
        else:
            raise AssertionError("negative c2 was not rejected")
    print("self-test PASS")
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("q2d", nargs="?", type=Path)
    ap.add_argument("--froh", type=Path)
    ap.add_argument("--self-test", action="store_true")
    ns = ap.parse_args()
    if ns.self_test:
        return self_test()
    if ns.q2d is None:
        ap.error("provide q2d table or --self-test")
    try:
        return validate(ns.q2d, ns.froh)
    except Exception as exc:
        print(f"ERROR: {exc}")
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
