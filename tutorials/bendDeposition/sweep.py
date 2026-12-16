#!/usr/bin/python
# -*- coding: utf-8 -*-
"""
Inlet-diameter sweep for cases/bendpipe_qbmm.

The qbmm case carries a two-moment (single node) aerosol, so one solver run
gives one deposition efficiency at one particle size. To build the eta-St
curve that can be compared with the literature (as in
aerosolved-master/cases/bentPipe/plot.py) this script runs one case per
inlet diameter and collects (St, eta) into ``eta_st.csv``.

The default diameters are the 16 bentPipe sectional masses converted to
diameters (about 9-34 um), which is the size range that maps onto the
Stokes numbers of Pui / Cheng & Wang / Pilou.

Usage
-----
    source /path/to/OpenFOAM-v2412/etc/bashrc
    cd cases/bendpipe_qbmm
    python3 sweep.py                 # full sweep to the controlDict endTime
    python3 sweep.py 0.05            # optional: override endTime [s]

Requires numpy and a sourced OpenFOAM environment.
"""

import os
import re
import sys
import glob
import shutil
import subprocess

import numpy as np

rhol = 1000.0   # kg/m3
mu = 1E-5       # Pa.s
U = 1.0         # m/s
R = 5E-3        # m

SECTIONS_X = [
    4.0321e-13, 9.8628e-13, 1.7340e-12, 2.6147e-12, 3.6102e-12, 4.7085e-12,
    5.9006e-12, 7.1796e-12, 8.5399e-12, 9.9770e-12, 1.1487e-11, 1.3066e-11,
    1.4712e-11, 1.6422e-11, 1.8193e-11, 2.0024e-11
]


def stokes(d):
    return rhol*d**2*U/(18.0*mu*R)


def run(cmd, log=None):
    print("  $ " + cmd)
    if log:
        with open(log, "w") as f:
            subprocess.check_call(cmd, shell=True, stdout=f, stderr=subprocess.STDOUT)
    else:
        subprocess.check_call(cmd, shell=True)


def run_solver(log):
    """Run the incompressible aerosol transport solver for one diameter."""
    print("  $ icoAerosolTransportFoam")
    cmd = 'icoAerosolTransportFoam'
    with open(log, "w") as f:
        rc = subprocess.call(cmd, shell=True, stdout=f, stderr=subprocess.STDOUT)

    if rc != 0:
        raise RuntimeError(
            "solver failed (rc=%d); see %s" % (rc, log))


def set_diameter(d):
    path = 'system/momentGenerationDict'
    txt = open(path).read()
    txt = re.sub(r'(abscissae0\s+uniform\s+)[0-9.eE+-]+',
                 lambda m: m.group(1) + "%.8e" % d, txt)
    open(path, 'w').write(txt)


def set_endTime(t):
    path = 'system/controlDict'
    txt = open(path).read()
    txt = re.sub(r'(endTime\s+)[0-9.eE+-]+',
                 lambda m: m.group(1) + "%g" % t, txt)
    # A short smoke-test endTime may be smaller than the production write
    # interval.  Ensure that the function objects write at the final time.
    txt = re.sub(r'(writeInterval\s+)[0-9.eE+-]+',
                 lambda m: m.group(1) + "%g" % t, txt)
    open(path, 'w').write(txt)


def clean_run_dirs():
    for p in glob.glob('postProcessing'):
        shutil.rmtree(p)
    for p in glob.glob('0/moment.*'):
        os.remove(p)
    for name in os.listdir('.'):
        if re.match(r'^[0-9]+(\.[0-9]+)?$', name) and float(name) > 0:
            shutil.rmtree(name)


def last_flux(pattern):
    files = glob.glob(pattern)
    if not files:
        raise IOError("no flux file matching " + pattern)
    tmax = max(float(f.split(os.sep)[-2]) for f in files)
    fname = [f for f in files if float(f.split(os.sep)[-2]) == tmax][0]
    return np.loadtxt(fname, ndmin=2)[-1, 1]


def extract_eta():
    phiIn = last_flux('postProcessing/inletParticleFlux/*/surfaceFieldValue.dat')
    phiOut = last_flux('postProcessing/outletParticleFlux/*/surfaceFieldValue.dat')
    return 1.0 - abs(phiOut)/abs(phiIn), phiIn, phiOut


def main():
    if not os.environ.get('WM_PROJECT_DIR'):
        sys.exit("Source the OpenFOAM environment first "
                 "(. .../OpenFOAM-v2412/etc/bashrc)")

    if len(sys.argv) > 1:
        set_endTime(float(sys.argv[1]))
        print("endTime set to %g" % float(sys.argv[1]))

    # Mesh and bend: build once
    if not os.path.isdir('constant/polyMesh'):
        run('blockMesh')
        run('bendPipe -latestTime')

    diameters = [(6.0*x/(np.pi*rhol))**(1.0/3.0) for x in SECTIONS_X]

    rows = []
    for i, d in enumerate(diameters):
        print("\n=== [%d/%d] d = %.4e m, St = %.4f ==="
              % (i + 1, len(diameters), d, stokes(d)))
        set_diameter(d)
        clean_run_dirs()
        run('generateMoments', log='log.generateMoments.%d' % i)
        run_solver('log.solver.%d' % i)
        eta, pin, pout = extract_eta()
        rows.append((stokes(d), eta, d))
        print("  -> eta = %.4f (Phi_in = %.6g, Phi_out = %.6g)" % (eta, pin, pout))

    with open('eta_st.csv', 'w') as f:
        f.write("# St,eta,d\n")
        for s, e, d in rows:
            f.write("%.8e,%.8e,%.8e\n" % (s, e, d))

    print("\nWrote eta_st.csv with %d points; now run:  python3 plot.py" % len(rows))


if __name__ == '__main__':
    main()
