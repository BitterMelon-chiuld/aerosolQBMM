#!/usr/bin/env python3
"""Residual comparison of the two continuous densities for eqmom5.

For each time it reconstructs the EQMOM 5-moment density (2 primary nodes) with
the shipped reconstructPointDistribution utility and lines it up against

  * the log-normal with the same m0, m1, m2 as the run's moments, and
  * Park et al. (1999)'s analytical log-normal.

Metrics
-------
L1   : integral of |y_A - y_B| over log10 d, both curves normalised to unit
       area. 0 means identical shape, 1 means disjoint support, 2 is the
       maximum. This is the honest single number for "how different are these
       two distributions".
max  : max |y_A - y_B| in units of the log-normal's peak.
m3, m4 relative deviation of the density's own third and fourth moment from
       those of a log-normal carrying the same m1/m2. The log-normal matches
       m0..m2 by construction, so whatever L1 remains is carried by m3 and up.

Usage
-----
    source /path/to/OpenFOAM-v2412/etc/bashrc
    cd cases/uniformCoalescence_qbmm
    python3 density_compare.py
"""

import math
import os
import sys

import numpy as np

import sweep
from plot import park_model, read_park_params

HERE = os.path.dirname(os.path.abspath(__file__))
TAU = sweep.TAU
TIMES = [0.0, 0.1*TAU, 0.5*TAU, 1.0*TAU, 2.0*TAU, 5.0*TAU, 10.0*TAU]

# common log-spaced grid for the comparisons, in nm
GRID = np.power(10.0, np.linspace(0.0, 3.0, 3001))
DGRID = GRID*1e-9


def per_decade(x, y):
    """f(x)/m0 (per unit abscissa) -> per-decade fraction."""
    return y*x*math.log(10.0)


def lognormal_per_decade(sigmaG, dg_m, d_m):
    return (math.log(10.0)/(math.log(sigmaG)*math.sqrt(2.0*math.pi))
            *np.exp(-np.log(d_m/dg_m)**2/(2.0*math.log(sigmaG)**2)))


def moments_of(d_m, y_per_decade, k):
    """m_k/m_0 = integral d^k f(d) dd, from the per-decade curve."""
    f = y_per_decade/(d_m*math.log(10.0))       # per unit d
    return np.trapz(f*d_m**k, d_m)/np.trapz(f, d_m)


def main():
    runDir = os.path.join(HERE, "runs", "eqmom5")
    if not os.path.isdir(runDir):
        sys.exit("no runs/eqmom5; run sweep.py first")

    print("Reconstructing the EQMOM 5-moment density at %d times ..."
          % len(TIMES))
    rows = sweep.reconstruct_density(runDir, TIMES)

    params = read_park_params()
    pt, pf, pdg, psg = park_model(params["Kn0"], params["K0"], params["Kfm"],
                                  params["M0"], params["lam"],
                                  params["sigma0"])

    # moments of the run, from the written fields
    print("\n  t/tau   L1(EQMOM,LOGN)  L1(EQMOM,Park)  L1(LOGN,Park)"
          "   max|E-Q|/peak   m3 dev   m4 dev")
    summary = []
    for t in sorted(set(r[0] for r in rows)):
        data = np.array([r for r in rows if abs(r[0] - t) < 1e-12])
        x, y = data[:, 1], data[:, 3]

        # EQMOM density on the common grid
        ye = np.interp(GRID, x, y, left=0.0, right=0.0)

        # moments of the EQMOM density -> the log-normal to compare with
        m1 = moments_of(DGRID, ye, 1)
        m2 = moments_of(DGRID, ye, 2)
        m0 = np.trapz(ye/(DGRID*math.log(10.0)), DGRID)
        s2 = math.log(m0*m2/(m1*m1))
        sg = math.exp(math.sqrt(s2))
        dg = m1/m0*math.exp(-0.5*s2)
        yl = lognormal_per_decade(sg, dg, DGRID)

        # Park at the same time
        ipdg = np.interp(t, pt, pdg)
        ipsg = np.interp(t, pt, psg)
        yp = lognormal_per_decade(ipsg, ipdg, DGRID)

        dl = np.log10(GRID)
        l1_e_q = np.trapz(np.abs(ye - yl), dl)
        l1_e_p = np.trapz(np.abs(ye - yp), dl)
        l1_q_p = np.trapz(np.abs(yl - yp), dl)
        maxeq = np.max(np.abs(ye - yl))/yl.max()

        # higher moments: EQDOM density vs the same-m1/m2 log-normal
        d3 = moments_of(DGRID, ye, 3)/moments_of(DGRID, yl, 3) - 1.0
        d4 = moments_of(DGRID, ye, 4)/moments_of(DGRID, yl, 4) - 1.0

        print("%7.2f      %.4f          %.4f          %.4f        %+.3f"
              "       %+.4f   %+.4f"
              % (t, l1_e_q, l1_e_p, l1_q_p, maxeq, d3, d4))
        summary.append((t, l1_e_q, l1_e_p, l1_q_p, maxeq, d3, d4))

    t, a, b, c, d, e, f = summary[-1]
    print("\nAt t/tau = %.1f:" % t)
    print("  EQMOM vs its own log-normal : L1 = %.4f, max = %.1f%% of peak"
          % (a, 100.0*d))
    print("  EQMOM vs Park               : L1 = %.4f" % b)
    print("  its log-normal vs Park      : L1 = %.4f" % c)
    print("  => the two continuous curves are %.0f%% as far apart as each is"
          " from Park" % (100.0*a/max(b, c)))
    print("  m3 / m4 of the EQMOM density vs the same-m1/m2 log-normal:"
          " %+.2f%% / %+.2f%%" % (100.0*e, 100.0*f))


if __name__ == "__main__":
    main()
