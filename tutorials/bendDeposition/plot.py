#!/usr/bin/python
# -*- coding: utf-8 -*-
"""
Deposition efficiency eta vs Stokes number St for cases/bendpipe_qbmm.

Structure follows aerosolved-master/cases/bentPipe/plot.py:
  * reads the same literature data from referenceData/
  * uses the same definitions of eta and St
  * overlays the qbmm (icoAerosolTransportFoam) result

Simulation data
---------------
Primary source is ``eta_st.csv`` (header line, columns: St, eta), produced by
``sweep.py`` which runs one case per inlet diameter.

If ``eta_st.csv`` is absent, the script falls back to the current run's
``postProcessing`` flux output for a single point.
"""

import os
import re
import glob

import numpy as np
import matplotlib.pyplot as plt

# ----------------------------------------------------------------------------
# Physical constants (identical to bentPipe/plot.py)
# ----------------------------------------------------------------------------

rhol = 1000.0   # liquid density [kg/m3]  (water)
mu = 1E-5       # gas dynamic viscosity [Pa.s]
U = 1.0         # inlet velocity [m/s]
R = 5E-3        # bend radius [m]

SECTIONS_X = [
    4.0321e-13, 9.8628e-13, 1.7340e-12, 2.6147e-12, 3.6102e-12, 4.7085e-12,
    5.9006e-12, 7.1796e-12, 8.5399e-12, 9.9770e-12, 1.1487e-11, 1.3066e-11,
    1.4712e-11, 1.6422e-11, 1.8193e-11, 2.0024e-11
]

def stokes(d):
    """Stokes number of a particle of diameter d [m]."""
    return rhol*d**2*U/(18.0*mu*R)


def latest_flux(pattern):
    """Last value of a surfaceFieldValue .dat file (newest time dir)."""
    files = glob.glob(pattern)
    if not files:
        raise IOError("no flux file matching " + pattern)
    tmax = max(float(f.split(os.sep)[-2]) for f in files)
    fname = [f for f in files if float(f.split(os.sep)[-2]) == tmax][0]
    data = np.loadtxt(fname, ndmin=2)
    return data[-1, 1]


def inlet_diameter():
    """Inlet node diameter read from system/momentGenerationDict."""
    txt = open('system/momentGenerationDict').read()
    vals = re.findall(r'abscissae0\s+uniform\s+([0-9.eE+-]+)', txt)
    if not vals:
        raise IOError("no abscissae0 found in system/momentGenerationDict")
    return float(vals[-1])


def read_sim():
    """Return (St, eta) arrays for the simulation curve."""
    if os.path.isfile('eta_st.csv'):
        sim = np.loadtxt('eta_st.csv', delimiter=',', skiprows=1, ndmin=2)
        return sim[:, 0], sim[:, 1]

    phiIn = latest_flux('postProcessing/inletParticleFlux/*/surfaceFieldValue.dat')
    phiOut = latest_flux('postProcessing/outletParticleFlux/*/surfaceFieldValue.dat')
    eta = 1.0 - abs(phiOut)/abs(phiIn)

    d = inlet_diameter()
    print("Single-run fallback: d = %.4g m, Phi_in = %.6g, Phi_out = %.6g"
          % (d, phiIn, phiOut))

    return np.array([stokes(d)]), np.array([eta])


# ----------------------------------------------------------------------------
# Load simulation and reference data
# ----------------------------------------------------------------------------

St, eta = read_sim()

dataPui = np.loadtxt('referenceData/Pui.txt')
dataChengAndWang = np.loadtxt('referenceData/ChengAndWang.txt')
dataPilou = np.loadtxt('referenceData/Pilou.txt')

StPui, etaPui = dataPui[:, 0], dataPui[:, 1]/100.0
StChengAndWang, etaChengAndWang = dataChengAndWang[:, 0], dataChengAndWang[:, 1]
StPilou, etaPilou = dataPilou[:, 0], dataPilou[:, 1]

# AeroSolved reference on the identical geometry (fullStokes + sectional),
# extracted from aerosolved-master/cases/bentPipe.
haveAero = os.path.isfile('referenceData/AeroSolved_bentPipe.txt')
if haveAero:
    dataAero = np.loadtxt('referenceData/AeroSolved_bentPipe.txt')
    StAero, etaAero = dataAero[:, 0], dataAero[:, 1]


# ----------------------------------------------------------------------------
# Figure
# ----------------------------------------------------------------------------

fig, ax = plt.subplots(figsize=(5.2, 4.0))

ax.plot(St, eta, '-ok', markersize=4, label='bendpipe_qbmm')

if haveAero:
    ax.plot(StAero, etaAero, '--', color='tab:orange', linewidth=1.6,
            label='AeroSolved (same geometry)')

ax.plot(StPui, etaPui, 'o', color='tab:red', label='Pui et al.')
ax.plot(StChengAndWang, etaChengAndWang, 'o', color='tab:green',
        label='Cheng & Wang')
ax.plot(StPilou, etaPilou, 'o', color='tab:blue', label='Pilou et al.')

ax.set_xlabel(r'$St$')
ax.set_ylabel(r'$\eta$')
ax.set_xlim(left=0.0)
ax.set_ylim(0.0, 1.05)
ax.grid(True, which='both', alpha=0.3)
ax.legend(frameon=False)

fig.tight_layout()

for ext in ('png', 'pdf'):
    fig.savefig('plot.' + ext, dpi=200)

print("Wrote plot.png / plot.pdf")

# Console table of the simulated points
print("\n   St        d [m]        eta")
for s, e in zip(St, eta):
    print("%9.4f  %11.4e  %8.4f" % (s, np.sqrt(s*18.0*mu*R/(rhol*U)), e))
