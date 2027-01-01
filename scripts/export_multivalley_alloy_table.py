#!/usr/bin/env python3
"""Export a single-node multivalley/strain alloy table for tau.epic.x.

The table is consumed by the optional ``x_Ge table FILE [strain]`` input form
of ``tau.epic.x``.  This script is the SiGe producer: it queries the validated
Stage-E multivalley model in the companion k.p project for valley edges,
masses, non-parabolicity, and all Delta/Delta-L/L-L/L-Gamma alloy channels.
EPIC STAR itself does not import Python or JSON at run time.

Example:
  python3 export_multivalley_alloy_table.py \
      --kpoint-dir /home/wug/Downloads/dm_qe/k.p \
      --x 0.85 --strain 0.0 --edge-source target \
      --out /tmp/vca085.alloy.table
"""
from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

SPECIES = ("D2", "D4", "L", "G")


def export(kpoint_dir: Path, x: float, strain: float, edge_source: str,
           alloy_weight: float | None = None):
    sys.path.insert(0, str(kpoint_dir))
    import multivalley_transport as MV  # noqa: E402
    import k_p_full_range as FR  # noqa: E402

    sim = MV.HighXMultiValleyTransport(x, strain=strain)
    # Edges in the table are relative to the lowest conduction edge so the
    # same table can be used with a transdos whose CBM is the row-2 ec value.
    if edge_source == "raw":
        raw = FR.full_conduction_band_edges(x)["raw"]
        sr = MV.strain_response(x, strain)
        edge_abs = {
            "D2": raw["D"] + sr["E_D2"],
            "D4": raw["D"] + sr["E_D4"],
            "L": raw["L"] + sr["E_L"],
            "G": raw["Gamma"] + sr["E_G"],
        }
    elif edge_source == "target":
        edge_abs = {
            "D2": sim.E_min_eV + float(sim.valleys["D2"]["E"]),
            "D4": sim.E_min_eV + float(sim.valleys["D4"]["E"]),
            "L": sim.E_min_eV + float(sim.valleys["L"]["E"]),
            "G": sim.E_min_eV + float(sim.valleys["G"]["E"]),
        }
    else:
        raise ValueError(f"unknown edge source: {edge_source}")
    emin = min(edge_abs.values())
    edge_rel = {s: edge_abs[s] - emin for s in SPECIES}

    channels = {s: {} for s in SPECIES}
    for initial, entries in sim._alloy_channels().items():
        for target, s_j2 in entries:
            # MV stores S in J^2 (S_eV2 * E_CHARGE^2); write eV^2.
            channels[initial][target] = float(s_j2) / (MV.E_CHARGE ** 2)

    dV_h = float(FR.full_hole_alloy_dV(x)) * float(MV.hole_alloy_strain_ratio(x, strain))
    if alloy_weight is None:
        alloy_weight = x * (1.0 - x)
    lines = [
        "EPICSTAR_ALLOY_TABLE_V2",
        f"{x:.10f} {strain:.10f} {len(SPECIES)} {dV_h:.12e} {alloy_weight:.12e}",
    ]
    for name in SPECIES:
        sp = sim.valleys[name]
        lines.append(
            f"{name} {float(sp['deg']):.8f} {edge_rel[name]:.12e} "
            f"{float(sp['ml']):.12e} {float(sp['mt']):.12e} "
            f"{float(sp['alpha_l']):.12e} {float(sp['alpha_t']):.12e}"
        )
    for initial in SPECIES:
        for target in SPECIES:
            lines.append(f"{initial} {target} {channels[initial].get(target, 0.0):.12e}")
    return "\n".join(lines) + "\n", emin, dV_h


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--kpoint-dir", type=Path, required=True)
    ap.add_argument("--x", type=float, required=True)
    ap.add_argument("--strain", type=float, default=0.0,
                    help="in-plane (001) strain e_in (dimensionless, e.g. 0.02)")
    ap.add_argument("--edge-source", choices=("target", "raw"), default="target",
                    help="valley edges: k.p scissor target or raw r2SCAN")
    ap.add_argument("--alloy-weight", type=float, default=None,
                    help="effective composition factor (default x*(1-x); supply "
                         "an effective multi-component weight for non-binary alloys)")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    text, emin, dV_h = export(args.kpoint_dir.resolve(), args.x, args.strain,
                              args.edge_source, args.alloy_weight)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(text)
    print(f"wrote {args.out} (CBM-relative edges; x={args.x}, e={args.strain}, "
          f"raw E_min={emin:.6f} eV, dV_h={dV_h:.6f} eV)")


if __name__ == "__main__":
    main()
