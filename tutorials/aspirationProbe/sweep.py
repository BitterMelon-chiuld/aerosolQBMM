#!/usr/bin/env python3
"""Aspiration efficiency of a thin-walled probe, qbmm version.

Reuses the AeroSolved cases/aspiration wedge mesh (axisymmetric probe, inner
diameter D = 2 mm, mouth at x = 5 mm) and the same flow boundary conditions
(freestream 1 m/s, probe suction U0/R with R = 3, slip outer boundary).

The aerosol is a single monodisperse Gauss node advected by
Foam::univariateAdvection::aerosolTransport, i.e. Un = U + Vslip with
Vslip = tau (g - U.grad(U)) and the optional implicit Schiller-Naumann
correction f = 1 + 0.15 Re^0.687 (dragCorrection in quadratureProperties).

Aspiration efficiency is measured as the flux-weighted number concentration
just inside the probe mouth divided by the inlet concentration:

    A = sum(M0 * Un_x * V) / sum(Un_x * V) / M0_inlet

(the particle-velocity weighting makes this the sampled-to-ambient
concentration ratio, the same quantity the AeroSolved sectionalFlux reports).
"""

import os
import re
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor

import numpy as np

CASE = os.path.dirname(os.path.abspath(__file__))
JOBS = os.path.join(CASE, "jobs")
SOLVER = "icoAerosolTransportFoam"
NPROC = 10

RHOL = 1000.0
SIZEREF = 1e-6
M0 = 1e6
RHOG = 1.1614
MU = 1.81e-5
U0, DPROBE = 1.0, 2e-3

X_MOUTH = 0.005          # probe mouth plane [m]
R_PROBE = 0.995e-3       # probe inner radius [m]

# The 10 section diameters of the AeroSolved aspiration case
# (logarithmic, 2e-15 .. 2e-11 kg, rho_l = 1000)
_y = np.power(10.0, np.linspace(np.log10(2e-15), np.log10(2e-11), 11))
_x = np.exp((np.log(_y[:-1]) + np.log(_y[1:])) / 2.0)
DIAMETERS = np.power(_x / RHOL * 6.0 / np.pi, 1.0 / 3.0)
STOKES = DIAMETERS ** 2 * RHOL / (18.0 * MU) * U0 / DPROBE

NUM = r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?"


def read_field(path, ndim=3):
    seg = open(path).read().split("internalField", 1)[1].split(";", 1)[0]
    if re.match(r"\s*uniform\b", seg):
        v = [float(x) for x in re.findall(NUM, seg)]
        return np.tile(v[:ndim], (1, 1))
    groups = re.findall(r"\(([^()]*)\)", seg)
    if groups and len(groups[0].split()) == ndim:
        return np.array([[float(v) for v in s.split()] for s in groups])
    nums = [float(x) for x in re.findall(NUM, seg)][1:]
    return np.array(nums).reshape(-1, ndim)


def cells():
    npz = os.path.join(CASE, "cells.npz")
    if not os.path.exists(npz):
        subprocess.call(["blockMesh"], cwd=CASE,
                        stdout=open(os.path.join(CASE, "log.blockMesh"), "w"))
        for fn in ("writeCellCentres", "writeCellVolumes"):
            subprocess.call(["postProcess", "-func", fn, "-time", "0"], cwd=CASE,
                            stdout=open(os.path.join(CASE, "log." + fn), "w"))
        np.savez(npz,
                 C=read_field(os.path.join(CASE, "0", "C")),
                 V=read_field(os.path.join(CASE, "0", "V"), ndim=1).ravel())
    d = np.load(npz)
    return d["C"], d["V"]


def write_moment(job, name, dims, value):
    open(os.path.join(job, "0", name), "w").write(
        "FoamFile\n{\n    version 2.0;\n    format ascii;\n"
        "    class volScalarField;\n    object %s;\n}\n\n"
        "dimensions      %s;\n\n"
        "internalField   uniform %.12g;\n\n"
        "boundaryField\n{\n"
        "    inlet        { type fixedValue; value uniform %.12g; }\n"
        "    outletProbe  { type zeroGradient; }\n"
        "    outletFlow   { type zeroGradient; }\n"
        "    top          { type zeroGradient; }\n"
        "    wallProbe    { type zeroGradient; }\n"
        "    wedgeFront   { type wedge; }\n"
        "    wedgeBack    { type wedge; }\n"
        "    axis         { type symmetryPlane; }\n}\n"
        % (name, dims, value, value))


def set_drag_model(model):
    p = os.path.join(CASE, "constant", "quadratureProperties.populationBalance")
    txt = open(p).read()
    open(p, "w").write(re.sub(r"dragCorrection\s+\w+;", "dragCorrection  %s;" % model, txt))


def aspiration(job, C, V, t, d):
    M = read_field(os.path.join(job, t, "moment.0.populationBalance"), ndim=1).ravel()
    Un = read_field(os.path.join(job, t, "Un.0.populationBalance"))
    U = read_field(os.path.join(job, t, "U"))
    mouth = ((C[:, 0] > X_MOUTH) & (C[:, 0] < X_MOUTH + 1e-3)
             & (C[:, 2] < R_PROBE) & (Un[:, 0] > 0))
    sl = (C[:, 0] > 4e-4) & (C[:, 0] < 1.4e-3) & (C[:, 2] < R_PROBE)
    A = (np.sum(M[mouth] * Un[mouth, 0] * V[mouth])
         / np.sum(Un[mouth, 0] * V[mouth]) / M0)
    Aamb = (np.sum(M[sl] * Un[sl, 0] * V[sl])
            / np.sum(Un[sl, 0] * V[sl]) / M0)
    Re = RHOG * d * np.abs(Un[:, 0] - U[:, 0]).max() / MU
    return A, Aamb, Re


def run_one(args):
    model, idx, d = args
    C, V = cells()
    job = os.path.join(JOBS, "%s_%02d" % (model, idx))
    shutil.rmtree(job, ignore_errors=True)
    os.makedirs(job)
    for sub in ("constant", "system"):
        shutil.copytree(os.path.join(CASE, sub), os.path.join(job, sub))
    # The release archive ships the initial fields in 0/.  Upstream working
    # cases usually keep an untouched 0.orig/; use it when present.
    initial_fields = os.path.join(CASE, "0.orig")
    if not os.path.isdir(initial_fields):
        initial_fields = os.path.join(CASE, "0")
    shutil.copytree(initial_fields, os.path.join(job, "0"))
    write_moment(job, "moment.0.populationBalance", "[0 -3 0 0 0 0 0]", M0)
    write_moment(job, "moment.1.populationBalance", "[0 -2 0 0 0 0 0]", M0 * d / SIZEREF)
    rc = subprocess.call([SOLVER], cwd=job,
                         stdout=open(os.path.join(job, "log.solver"), "w"),
                         stderr=subprocess.STDOUT)
    out = {"model": model, "idx": idx, "d": d, "rc": rc}
    if rc != 0:
        return out
    times = sorted([x for x in os.listdir(job) if re.fullmatch(r"0\.\d+", x)],
                   key=float)
    out["times"] = times
    for t in times:
        A, Aamb, Re = aspiration(job, C, V, t, d)
        out["A_" + t] = A
        out["Aamb_" + t] = Aamb
        out["Re_" + t] = Re
    return out


def main():
    C, V = cells()
    print("cells:", len(C))
    allrows = []
    drag_file = os.path.join(CASE, "constant", "quadratureProperties.populationBalance")
    original_drag_file = open(drag_file).read()
    try:
        for m in ("none", "SchillerNaumann"):
            set_drag_model(m)
            with ThreadPoolExecutor(max_workers=NPROC) as ex:
                res = list(ex.map(run_one, [(m, i, d) for i, d in enumerate(DIAMETERS)]))
            for r in sorted(res, key=lambda x: x["idx"]):
                if r["rc"] != 0:
                    print("FAILED", r["model"], r["idx"])
                    continue
                t = r["times"][-1]
                A = r["A_" + t]
                At = r["A_" + r["times"][0]] if len(r["times"]) > 1 else A
                Re = r["Re_" + t]
                f = 1.0 + 0.15 * Re ** 0.687
                print("%-15s i=%2d d=%7.3f um St=%7.4f  A(t=%s)=%7.4f  A(t=%s)=%7.4f "
                      " maxRe=%6.2f f=%5.3f" % (r["model"], r["idx"], r["d"] * 1e6,
                                                STOKES[r["idx"]], r["times"][0], At,
                                                t, A, Re, f))
                allrows.append((r["model"], r["idx"], r["d"], STOKES[r["idx"]], A, Re, f))
    finally:
        open(drag_file, "w").write(original_drag_file)
    with open(os.path.join(CASE, "sweep.csv"), "w") as fh:
        fh.write("model,index,d,St,A,maxRe,f\n")
        for r in allrows:
            fh.write("%s,%d,%.10g,%.10g,%.10f,%.6g,%.6g\n" % r)
    print("wrote sweep.csv")


if __name__ == "__main__":
    main()
