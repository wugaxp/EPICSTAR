#!/usr/bin/env python3
"""Create a static SCF input using the final coordinates from a QE relax run."""
import argparse
import os
import re


def parse_final_positions(relax_out):
    with open(relax_out) as f:
        lines = f.readlines()
    starts = [i for i, line in enumerate(lines) if "Begin final coordinates" in line]
    if not starts:
        raise SystemExit("no 'Begin final coordinates' block in " + relax_out)
    i = starts[-1] + 1
    positions = []
    while i < len(lines):
        line = lines[i].strip()
        if line.lower().startswith("atomic_positions"):
            i += 1
            while i < len(lines):
                row = lines[i].strip()
                if not row or row.lower().startswith("end final coordinates"):
                    break
                parts = row.split()
                if len(parts) >= 4:
                    positions.append((parts[0], [float(x) for x in parts[1:4]]))
                i += 1
            break
        i += 1
    if not positions:
        raise SystemExit("could not parse final ATOMIC_POSITIONS from " + relax_out)
    return positions


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--template", required=True, help="pw.in used for the relax run")
    p.add_argument("--relax-out", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--prefix", required=True)
    p.add_argument("--k-grid", nargs=3, type=int, default=[2, 2, 2])
    p.add_argument("--outdir", default="./tmp")
    p.add_argument("--calculation", default="scf")
    args = p.parse_args()

    text = open(args.template).read()
    text = re.sub(r"calculation\s*=\s*'[^']*'", "calculation='" + args.calculation + "'", text, count=1)
    text = re.sub(r"prefix\s*=\s*'[^']*'", "prefix='" + args.prefix + "'", text, count=1)
    text = re.sub(r"outdir\s*=\s*'[^']*'", "outdir='" + args.outdir + "'", text, count=1)
    if "&IONS" in text:
        text = re.sub(r"&IONS.*?/\s*\n", "", text, flags=re.S)
    if "&CELL" in text:
        text = re.sub(r"&CELL.*?/\s*\n", "", text, flags=re.S)
    pos = parse_final_positions(args.relax_out)
    block = ["ATOMIC_POSITIONS crystal"]
    block += [f"  {lab} {x:.10f} {y:.10f} {z:.10f}" for lab, (x, y, z) in pos]
    text = re.sub(r"ATOMIC_POSITIONS[^\n]*\n(?:[ \t]+[^\n]*\n)+",
                  "\n".join(block) + "\n", text, count=1)
    text = re.sub(r"(K_POINTS automatic\s*\n)[^\n]*",
                  r"\g<1>  %d %d %d 0 0 0\n" % tuple(args.k_grid), text, count=1)
    with open(args.out, "w") as f:
        f.write(text)
    print("wrote", args.out, "with", len(pos), "relaxed positions")


if __name__ == "__main__":
    main()
