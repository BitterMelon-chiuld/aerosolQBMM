#!/usr/bin/env python3
"""Compare the qbmm aspiration efficiency with Belyaev & Levin and with the
AeroSolved aspiration case (which uses the fullStokes / Manninen drift models).

Reads sweep.csv written by sweep.py and referenceData/aerosolved_*.csv.
"""

import csv
import os

import numpy as np

CASE = os.path.dirname(os.path.abspath(__file__))
R = 3.0
G = 2.0 + 0.62 / R


def BL(St):
    return 1.0 + (1.0 - 1.0 / (1.0 + G * np.asarray(St))) * (R - 1.0)


def read_sweep():
    rows = []
    with open(os.path.join(CASE, "sweep.csv")) as f:
        for r in csv.DictReader(f):
            rows.append(r)
    return rows


def read_ref(name):
    p = os.path.join(CASE, "referenceData", name)
    if not os.path.exists(p):
        return None
    a = np.loadtxt(p, delimiter=",", skiprows=1)
    return a[:, 0], a[:, 1]


def main():
    rows = read_sweep()
    models = sorted(set(r["model"] for r in rows))
    print("R = %.0f  (BL: A -> 1 as St->0, A -> %.0f as St->inf)" % (R, R))
    print()
    for m in models:
        rs = sorted([r for r in rows if r["model"] == m], key=lambda r: float(r["St"]))
        print("=== dragCorrection %s ===" % m)
        print("%9s %9s %9s %9s %8s %6s" % ("d[um]", "St", "A_qbmm", "A_BL", "maxRe", "f"))
        for r in rs:
            St = float(r["St"])
            print("%9.3f %9.4f %9.4f %9.4f %8.3f %6.3f"
                  % (float(r["d"]) * 1e6, St, float(r["A"]), BL(St),
                     float(r["maxRe"]), float(r["f"])))
        print()

    # paired none vs SchillerNaumann
    none = {float(r["St"]): float(r["A"]) for r in rows if r["model"] == "none"}
    sn = {float(r["St"]): float(r["A"]) for r in rows if r["model"] == "SchillerNaumann"}
    if none and sn:
        print("=== effect of the Schiller-Naumann correction ===")
        print("%9s %9s %9s %9s" % ("St", "A_none", "A_SN", "delta[%]"))
        for St in sorted(none):
            if St in sn:
                print("%9.4f %9.4f %9.4f %9.2f"
                      % (St, none[St], sn[St], 100.0 * (sn[St] - none[St]) / none[St]))
        print()

    ref = read_ref("aerosolved_fullStokes.csv")
    if ref is not None:
        print("=== AeroSolved aspiration (reference) vs qbmm ===")
        print("%9s %9s %9s %9s" % ("St", "AeroSolved", "qbmm none", "qbmm S-N"))
        for St, A in zip(*ref):
            key = min(none, key=lambda s: abs(s - St)) if none else None
            print("%9.4f %9.4f %9.4f %9.4f"
                  % (St, A, none.get(key, float("nan")), sn.get(key, float("nan"))))

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        Stv = np.power(10, np.linspace(np.log10(0.004), np.log10(2.0), 200))
        fig = plt.figure()
        plt.plot(Stv, BL(Stv), "-k", label="Belyaev & Levin (R=3)")
        for name, lab in (("aerosolved_fullStokes.csv", "AeroSolved fullStokes"),
                          ("aerosolved_Manninen.csv", "AeroSolved Manninen")):
            rr = read_ref(name)
            if rr:
                plt.plot(rr[0], rr[1], "--", label=lab, markersize=4)
        for m, st in (("none", "o-"), ("SchillerNaumann", "s-")):
            rs = sorted([r for r in rows if r["model"] == m], key=lambda r: float(r["St"]))
            if rs:
                plt.plot([float(r["St"]) for r in rs], [float(r["A"]) for r in rs], st,
                         label="qbmm " + m)
        plt.xscale("log")
        plt.xlabel(r"$\mathrm{St}$")
        plt.ylabel(r"$A$")
        plt.legend(fontsize=6)
        plt.tight_layout()
        plt.savefig(os.path.join(CASE, "compare.pdf"))
        print("\nwrote compare.pdf")
    except ImportError:
        print("matplotlib unavailable, skipped plot")


if __name__ == "__main__":
    main()
