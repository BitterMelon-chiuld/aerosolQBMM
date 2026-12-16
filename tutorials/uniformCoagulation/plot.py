#!/usr/bin/env python3
"""Comparison plots for cases/uniformCoalescence_qbmm.

Curves
------
qbmm      : runs/<kernel>_<n>/series.csv (4/6/8 QMOM moments, both kernels)
AeroSolved: reference/aerosolved/{moment,sectional}/M, as shipped
Park      : the analytical self-preserving solution of Park et al. (1999),
            reimplemented exactly as in
            aerosolved-master/cases/uniformCoalescence/plot.py

Outputs
-------
N.pdf       N/N0 vs t/tau, and the closure/node convergence
moments.pdf sigma_g and d_g vs t/tau, against Park's prediction
dist.pdf    dN/dlog d at t = 0 and t = 10 tau: QMOM nodes, the log-normal
            carrying the same m0/m1/m2, and Park's log-normal

Reading the N/N0 plot
---------------------
AeroSolved's x-axis carries a factor rho_gas = 1.188 that its own field
convention introduces: the model stores M = N/rho (see the note in README.md),
but the case initialises M with a *volumetric* number density. Its curve is
therefore a factor rho to the left of the physically correct one. Both the
shipped curve and a rho-shifted copy are drawn so the two effects - the
convention shift and the difference between the codes - can be told apart.

Usage
-----
    python3 plot.py
"""

import glob
import math
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))

# ----------------------------------------------------------- case constants

SIGMA_G0 = 1.6
RHO_GAS = 1.1881425          # kg/m3, from the AeroSolved run's rho probe
TAU = 9.380895295894284      # s, 1/(K N0)
N0 = 7.06780047421189e14     # /m3

COLORS = {
    "harmonicMean": "#1f77b4",
    "aerosolvedBlended": "#d62728",
}

# ------------------------------------------------- Park et al. (1999) model


def park_model(Kn0, K0, Kfm, M0, lam, sigma0):
    """Return (t, f, dg, sigma) of Park's analytical log-normal solution.

    t is in units of tau, f = N/N0, dg in metres, sigma dimensionless.
    """
    sigmaInf, sigmaInfFM, A = 1.320, 1.355, 1.591

    Z0 = math.log(sigma0)**2
    Zinf = math.log(sigmaInf)**2
    ZinfFM = math.log(sigmaInfFM)**2

    p = 1.0 + math.exp(Z0)
    q = (A*Kn0*math.exp(1.5*(Zinf - Z0))
         * (math.exp(0.5*Z0) + math.exp(2.5*Z0)))
    H = (math.exp(25.0*Z0/8.0) + 2.0*math.exp(5.0*Z0/8.0)
         + math.exp(Z0/8.0))
    b0 = 1.0 + 1.2*math.exp(-2.0*sigma0) - 0.646*math.exp(-0.35*sigma0**2)

    dg0 = 2.0*lam/Kn0
    vg0 = math.pi/6.0*dg0**3
    s = K0/(2.0*b0*Kfm*H*vg0**(1.0/6.0))

    f = np.power(10.0, np.linspace(0.0, -4.0, 4001))
    t = (12.0*s/5.0*(f**(-5.0/6.0) - 1.0)
         + 3.0/p*(1.0/3.0*(f**(-1.0) - 1.0)
                  - (q/p)*0.5*(f**(-2.0/3.0) - 1.0)
                  + (q/p)**2*(f**(-1.0/3.0) - 1.0)
                  - (q/p)**3*np.log((p + q*f**(1.0/3.0))
                                    / ((p + q)*f**(1.0/3.0)))))

    d = ((2.0*s*f**(1.0/6.0) + 1.0/(p + q*f**(1.0/3.0)))
         / (2.0*s*f**(1.0/6.0)*np.exp(-1.5*ZinfFM)
            + 1.0/(p + q*f**(1.0/3.0)*np.exp(-3.0*Zinf))))
    Z = 1.0/9.0*np.log(2.0*d + f*(np.exp(9.0*Z0) - 2.0*d))
    vg = (np.exp(4.5*Z0)/f/np.sqrt(2.0*d + f*(np.exp(9.0*Z0) - 2.0*d))*vg0)
    dg = (vg*6.0/math.pi)**(1.0/3.0)
    sigma = np.exp(np.sqrt(np.clip(Z, 0.0, None)))

    return t, f, dg, sigma


# ------------------------------------------------------------------ loading


def load_runs(pattern):
    """{'<variant>': (t/tau, N/N0, sigma_g, d_g)} for runs matching a regex."""
    out = {}
    for path in sorted(glob.glob(os.path.join(HERE, "runs", "*", "series.csv"))):
        name = os.path.basename(os.path.dirname(path))
        if not re.match(pattern, name):
            continue
        data = np.loadtxt(path, comments="#", delimiter=",")
        out[name] = (data[:, 1], data[:, 3], data[:, 4], data[:, 5])
    return out


def load_qbmm():
    """The QMOM variants: <kernel>_<nMoments>."""
    return load_runs(r"^[A-Za-z]+_\d+$")


def load_aerosolved():
    """Return {'moment': (t/tau, N/N0), 'sectional': (...)} from reference/."""
    out = {}
    base = os.path.join(HERE, "reference", "aerosolved")
    for name in ("moment", "sectional"):
        path = os.path.join(base, name, "M")
        if not os.path.exists(path):
            continue
        data = np.loadtxt(path)
        out[name] = (data[:, 0]/TAU, data[:, 1]/N0)
    return out


def read_park_params():
    path = os.path.join(HERE, "reference", "aerosolved", "params.txt")
    if not os.path.exists(path):
        return None
    d = np.loadtxt(path)
    return dict(Kn0=d[0], K0=d[1], Kfm=d[2], M0=d[3], tau=d[4], T=d[5],
                lam=d[6], sigma0=d[7])


# -------------------------------------------------------------------- plots


def plot_N(qbmm, aerosolved, park):
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.4), dpi=150)

    # ---- (a) the comparison that matters: 6 moments, both kernels ---------
    ax = axes[0]
    if park:
        ax.plot(park[0], park[1], "-k", lw=1.2, label="Park et al. (1999)")

    for name in ("moment", "sectional"):
        if name not in aerosolved:
            continue
        t, nN0 = aerosolved[name]
        ax.plot(t, nN0, "--", color="#7f7f7f", lw=1.2,
                label="AeroSolved %s (as shipped)" % name)
    if "moment" in aerosolved:
        t, nN0 = aerosolved["moment"]
        ax.plot(t*RHO_GAS, nN0, ":", color="#7f7f7f", lw=1.2,
                label=r"AeroSolved moment, $\times\rho_{gas}$ time axis")

    for kernel in sorted(COLORS):
        name = "%s_6" % kernel
        if name not in qbmm:
            continue
        t, nN0, sg, dg = qbmm[name]
        ax.plot(t, nN0, "-", color=COLORS[kernel], lw=1.8, marker="o",
                ms=3.0, markevery=6, label="QMOM " + kernel)

    ax.set_title("6 moments / 3 nodes", fontsize=9)
    ax.set_ylim(5e-3, 1.5)
    ax.legend(fontsize=6.5, loc="lower left", ncol=1)

    # ---- (b) convergence with the closure and the number of moments ------
    ax = axes[1]
    if park:
        ax.plot(park[0], park[1], "-k", lw=1.2, label="Park et al. (1999)")
    for name, (t, nN0, sg, dg) in sorted(qbmm.items()):
        kernel, n = name.rsplit("_", 1)
        ax.plot(t, nN0, color=COLORS.get(kernel, "k"),
                lw={4: 0.8, 6: 1.6, 8: 0.8}[int(n)],
                ls={4: "--", 6: "-", 8: ":"}[int(n)],
                label="QMOM %s, %s moments" % (kernel, n))
    ax.set_title("moment / node convergence", fontsize=9)
    ax.set_ylim(5e-3, 1.5)
    ax.legend(fontsize=6.5, loc="lower left", ncol=1)

    for ax in axes:
        ax.set_xlabel(r"$t/\tau$")
        ax.set_ylabel(r"$N/N_0$")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(5e-2, 2e1)
        ax.grid(alpha=0.25, which="both")

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "N.pdf"))
    print("wrote N.pdf")


def plot_moments(qbmm, park):
    """Colour = kernel, line style = number of moments, over the same runs.

    The two dimensions have to be readable together because the moments of the
    number density (N.pdf) are converged in the node count while these derived
    quantities are not: sigma_g comes from a ratio of higher moments and moves
    by ~3% between 4 and 8 moments, d_g by much less.
    """
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.4), dpi=150)
    lsByN = {"4": (0, (5, 2)), "6": "-", "8": (0, (1.5, 1.5))}

    for name, (t, nN0, sg, dg) in sorted(qbmm.items()):
        kernel, n = name.rsplit("_", 1)
        c = COLORS.get(kernel, "k")
        axes[0].plot(t, sg, ls=lsByN[n], color=c, lw=1.3,
                     label="QMOM %s, %s moments" % (kernel, n))
        axes[1].plot(t, dg*1e9, ls=lsByN[n], color=c, lw=1.3)

    if park:
        axes[0].plot(park[0], park[3], "-k", lw=1.6,
                     label="Park et al. (1999)")
        axes[1].plot(park[0], park[2]*1e9, "-k", lw=1.6)

    # AeroSolved's two-moment model cannot represent this at all: its sigma is
    # the constant 1.6 it was given, drawn for reference.
    axes[0].axhline(SIGMA_G0, color="#7f7f7f", ls="--", lw=1.0)
    axes[0].text(5.5e-2, 1.263,
                 "AeroSolved two-moment model:\nsigma frozen at %.2f" % SIGMA_G0,
                 fontsize=6.5, color="#4d4d4d")

    for ax, ylab, title in ((axes[0], r"$\sigma_g$", r"width"),
                            (axes[1], r"$d_g$ [nm]",
                             r"log-normal-equivalent $d_g$")):
        ax.set_xlabel(r"$t/\tau$")
        ax.set_ylabel(ylab)
        ax.set_title(title, fontsize=9)
        ax.set_xscale("log")
        ax.set_xlim(5e-2, 2e1)
        ax.grid(alpha=0.25, which="both")
    axes[0].set_ylim(1.25, 1.70)
    axes[1].set_ylim(0.0, 70.0)

    # d_g is nearly independent of the node count (the three styles overlap),
    # so the full legend goes on the sigma panel where they separate.
    axes[0].legend(fontsize=6.2, loc="upper right", ncol=1)
    axes[1].legend(fontsize=6.5, loc="lower right",
                   handles=[plt.Line2D([], [], color="k", lw=1.6,
                                       label="Park et al. (1999)")] +
                           [plt.Line2D([], [], color=COLORS[k], lw=1.3,
                                       label="QMOM " + k)
                            for k in sorted(COLORS)])

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "moments.pdf"))
    print("wrote moments.pdf")


def qmom_from_moments(moments):
    """Gauss nodes and weights from moments m_0..m_{2n-1}.

    Gautschi's Chebyshev algorithm for the three-term recurrence, then the
    Jacobi matrix. Verified to reproduce the input moments to ~1e-15.
    """
    m = np.asarray(moments, float)
    n = len(m)//2
    scale = m[0]
    mm = m/scale
    N = 2*n
    sig = np.zeros((N + 2, N + 2))
    sig[0, :N] = mm
    a = np.zeros(n)
    b = np.zeros(n)
    a[0] = mm[1]/mm[0]
    b[0] = 1.0
    for k in range(1, n):
        prev = sig[k-2] if k >= 2 else np.zeros(N + 2)
        for j in range(k, N - k):
            sig[k, j] = (sig[k-1, j+1] - a[k-1]*sig[k-1, j]
                         - b[k-1]*prev[j])
        a[k] = sig[k, k+1]/sig[k, k] - sig[k-1, k]/sig[k-1, k-1]
        b[k] = sig[k, k]/sig[k-1, k-1]
    J = (np.diag(a) + np.diag(np.sqrt(b[1:]), 1)
         + np.diag(np.sqrt(b[1:]), -1))
    val, vec = np.linalg.eigh(J)
    return val, scale*vec[0, :]**2


def read_uniform(path):
    for line in open(path):
        if line.startswith("internalField"):
            txt = line.split("uniform", 1)[1].strip().rstrip(";")
            return float(txt.split()[0])
    return 0.0


def read_moments(timeDir, n):
    out = []
    for k in range(n):
        out.append(read_uniform(os.path.join(
            timeDir, "moment.%d.populationBalance" % k)))
    return out


def lognormal_from_moments(sigmaG, dg, d):
    """Per-decade fraction of the log-normal with the moments' sigma_g, d_g."""
    return (math.log(10.0)/(math.log(sigmaG)*math.sqrt(2.0*math.pi))
            *np.exp(-np.log(d/dg)**2/(2.0*math.log(sigmaG)**2)))


def plot_dist(nmoments=6, sizeRef=1e-9):
    """Normalised size distribution at t = 0 and t = 10 tau.

    Every curve is the number fraction per decade, (1/N) dN/dlog10 d, so they
    are directly comparable and each integrates to one over log10 d. The
    amplitude N(t) lives in N.pdf; this panel is about shape.

    * QMOM deltas - the n weighted deltas, drawn as stems at the node
      abscissae.
    * log-normal from the moments - the log-normal carrying the same m0, m1,
      m2 as the QMOM solution. This is the continuous curve to compare against
      Park; it is a moment reconstruction rather than a separate closure.

    The EQMOM density is deliberately not drawn (see README section 5b for
    what it does and why); use density_compare.py for those numbers.
    """
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.3), dpi=150)
    params = read_park_params()
    park = (park_model(params["Kn0"], params["K0"], params["Kfm"],
                       params["M0"], params["lam"], params["sigma0"])
            if params else None)
    d = np.power(10.0, np.linspace(-0.3, 2.6, 600))*1e-9
    for ax, pick in zip(axes, (0, -1)):
        tval = None

        for kernel in sorted(COLORS):
            runDir = os.path.join(HERE, "runs", "%s_6" % kernel)
            if not os.path.isdir(runDir):
                continue
            tdirs = sorted([q for q in glob.glob(os.path.join(runDir, "*"))
                            if os.path.isdir(q)
                            and os.path.basename(q).replace(".", "", 1)
                            .isdigit()],
                           key=lambda p: float(os.path.basename(p)))
            tdir = tdirs[pick]
            tval = float(os.path.basename(tdir))/TAU
            m = read_moments(tdir, nmoments)
            x, w = qmom_from_moments(m)
            dn = w/w.sum()
            ax.plot(x*sizeRef*1e9, dn, "o", ms=5.0, color=COLORS[kernel],
                    mfc="none", label="QMOM %s nodes" % kernel)
            for xi, wi in zip(x*sizeRef*1e9, dn):
                ax.plot([xi, xi], [1e-5, wi], "-", color=COLORS[kernel],
                        lw=0.7, alpha=0.5)
            s2 = math.log(m[0]*m[2]/(m[1]*m[1]))
            sg = math.exp(math.sqrt(s2))
            dg = (m[1]/m[0])*math.exp(-0.5*s2)*sizeRef
            ax.plot(d*1e9, lognormal_from_moments(sg, dg, d),
                    color=COLORS[kernel], ls=(0, (1.0, 1.6)), lw=1.4,
                    label=r"log-normal from $m_0,m_1,m_2$ (%s)" % kernel)

        if park is not None and tval is not None:
            dg = np.interp(tval, park[0], park[2])
            sg = np.interp(tval, park[0], park[3])
            # drawn first so the moment reconstructions stay visible on top of
            # it: at t = 0 they coincide with it exactly
            ax.plot(d*1e9, lognormal_from_moments(sg, dg, d), "-k", lw=1.2,
                    zorder=1)
            ax.plot([], [], "-k", lw=1.2, label="Park et al. (1999)")
            ax.set_title(r"$t/\tau = %.2f$" % tval, fontsize=9)

        ax.set_xlabel(r"$d$ [nm]")
        ax.set_ylabel(r"$(1/N)\,\mathrm{d}N/\mathrm{d}\log_{10} d$")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(1.5, 400.0)
        ax.set_ylim(3e-4, 3.0)
        ax.grid(alpha=0.25, which="both")
        ax.legend(fontsize=6.5, loc="lower left")

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "dist.pdf"))
    print("wrote dist.pdf")


def main():
    qbmm = load_qbmm()
    if not qbmm:
        sys.exit("no runs/*/series.csv; run sweep.py first")
    aerosolved = load_aerosolved()
    params = read_park_params()
    park = (park_model(params["Kn0"], params["K0"], params["Kfm"],
                       params["M0"], params["lam"], params["sigma0"])
            if params else None)

    print("QMOM variants: " + ", ".join(sorted(qbmm)))
    if not aerosolved:
        print("no AeroSolved reference data under reference/aerosolved/")

    plot_N(qbmm, aerosolved, park)
    plot_moments(qbmm, park)
    plot_dist()

    if park:
        print("\n         t/tau      value    Park    ratio")
        for name in sorted(qbmm):
            t, nN0, sg, dg = qbmm[name]
            f = np.interp(t[-1], park[0], park[1])
            print("%-22s %8.2f  %.6e  %.6e  %.4f"
                  % (name, t[-1], nN0[-1], f, nN0[-1]/f))


if __name__ == "__main__":
    main()
