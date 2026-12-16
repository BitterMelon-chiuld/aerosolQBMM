#!/usr/bin/env python3
"""Compare 1-D variable-diffusivity M0 field at t=0.05 s with Eq. (27)."""

import math
import pathlib
import re
import sys

L = 2.0e-4
CASE = pathlib.Path(__file__).resolve().parent


def read_nonuniform(path):
    txt = path.read_text(encoding="utf-8")
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n\s*(\d+)\s*\n\s*\(", txt)
    if not m:
        raise RuntimeError(f"Could not parse nonuniform list in {path}")
    end = txt.index("\n)", m.end())
    return [float(v) for v in txt[m.end():end].split()]


def exact_cell_average(xc, dx):
    def primitive(x):
        u = 1.0 + x / L
        return L * (u * math.log(u) - u)

    x1 = max(0.0, xc - 0.5 * dx)
    x2 = min(L, xc + 0.5 * dx)
    avg_log = (primitive(x2) - primitive(x1)) / (x2 - x1)
    return 2.0e6 - 1.0e6 * avg_log / math.log(2.0)


def main():
    tdir = CASE / "0.05"
    if not tdir.is_dir():
        sys.exit("Output directory 0.05 not found; run ./Allrun first.")
    m0 = read_nonuniform(tdir / "moment.0.populationBalance")
    nx = 32
    ny = len(m0) // nx
    dx = L / nx
    errs = []
    for idx, val in enumerate(m0):
        ix = idx % nx
        x = (ix + 0.5) * dx
        exact = exact_cell_average(x, dx)
        errs.append(abs(val - exact))
    mean_err = sum(errs) / len(errs)
    max_err = max(errs)
    norm_pct = 100.0 * mean_err / 1.0e6
    print(f"1-D variable-D verification (nx={nx}, ny={ny}):")
    print(f"  Mean absolute error : {mean_err:.2f} m^-3 ({norm_pct:.4f}%)")
    print(f"  Max  absolute error : {max_err:.2f} m^-3")
    if mean_err > 150.0:
        sys.exit(f"FAIL: mean error {mean_err:.2f} exceeds tolerance 150.0 m^-3")
    print("PASS")


if __name__ == "__main__":
    main()
