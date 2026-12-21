#!/usr/bin/env python3
"""Fit dV(x_Ge) = A*x^2 + B*x + C from extract_dv.py JSON files."""
import argparse
import json
import math


def solve3(a, b):
    # Gaussian elimination with partial pivoting for a small 3x3 system.
    m = [row[:] + [b[i]] for i, row in enumerate(a)]
    for col in range(3):
        piv = max(range(col, 3), key=lambda r: abs(m[r][col]))
        if abs(m[piv][col]) < 1e-14:
            raise SystemExit("singular fit matrix")
        m[col], m[piv] = m[piv], m[col]
        d = m[col][col]
        for j in range(col, 4):
            m[col][j] /= d
        for r in range(3):
            if r == col:
                continue
            f = m[r][col]
            for j in range(col, 4):
                m[r][j] -= f * m[col][j]
    return [m[i][3] for i in range(3)]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--point", nargs=2, action="append", metavar=("X", "JSON"),
                   required=True, help="composition and extract_dv JSON path")
    p.add_argument("--key", default="dV_gamma_ev")
    p.add_argument("--out", default="")
    args = p.parse_args()
    pts = []
    for xs, path in args.point:
        x = float(xs)
        d = json.load(open(path))
        y = d[args.key]
        pts.append((x, y))
    # Least-squares normal equations for [x^2, x, 1].
    ata = [[0.0] * 3 for _ in range(3)]
    atb = [0.0] * 3
    for x, y in pts:
        row = [x * x, x, 1.0]
        for i in range(3):
            atb[i] += row[i] * y
            for j in range(3):
                ata[i][j] += row[i] * row[j]
    coef = solve3(ata, atb)
    residuals = []
    for x, y in pts:
        pred = coef[0] * x * x + coef[1] * x + coef[2]
        residuals.append({"x": x, "dV_ev": y, "fit_ev": pred, "residual_ev": y - pred})
    out = {
        "form": "A*x^2 + B*x + C",
        "coeffs_ev": {"A": coef[0], "B": coef[1], "C": coef[2]},
        "points": [{"x": x, "dV_ev": y} for x, y in pts],
        "residuals": residuals,
        "rms_residual_ev": math.sqrt(sum(r["residual_ev"] ** 2 for r in residuals) / len(residuals)),
        "input_key": args.key,
    }
    text = json.dumps(out, indent=2)
    if args.out:
        with open(args.out, "w") as f:
            f.write(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
