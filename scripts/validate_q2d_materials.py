#!/usr/bin/env python3
"""Probe wavefunction-resolved M/S and Q2D polar parameters on real saves.

This is a small data-dependent validator for ``q2d_dipolar.py``.  It does
not require hard-coded example paths; supply QE save directories from local
MoS2 and graphane(-like) calculations.  It is intentionally separate from
the always-run self-test in ``run_validation_suite.py``.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from q2d_dipolar import probe_save, q2d_template_from_dyn


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mos2-save", type=Path)
    ap.add_argument("--mos2-dyn", type=Path)
    ap.add_argument("--mos2-band", type=int, default=13)
    ap.add_argument("--mos2-k-index", type=int, default=4)
    ap.add_argument("--graphane-save", type=Path)
    ap.add_argument("--graphane-band", type=int, default=0)
    ap.add_argument("--output", type=Path)
    ns = ap.parse_args(argv)
    out = {}
    if ns.mos2_save:
        out["mos2_overlap"] = probe_save(ns.mos2_save, ns.mos2_band,
                                         ns.mos2_band, ns.mos2_k_index)
    if ns.mos2_save and ns.mos2_dyn:
        alpha, area, c, rows = q2d_template_from_dyn(ns.mos2_save, ns.mos2_dyn)
        out["mos2_q2d"] = {
            "area_ang2": area,
            "height_ang": c,
            "alpha_trace_ang": float(alpha[0, 0] + alpha[1, 1]),
            "nmodes": len(rows),
            "optical_mode_freq_cm1": [r[0] for r in rows if r[0] > 20.0],
        }
    if ns.graphane_save:
        out["graphane_overlap"] = probe_save(ns.graphane_save,
                                             ns.graphane_band,
                                             ns.graphane_band, 0)
    txt = json.dumps(out, indent=2)
    print(txt)
    if ns.output:
        ns.output.write_text(txt + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
