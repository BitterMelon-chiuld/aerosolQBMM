# Verification and validation coverage

This file summarizes what the five shipped tutorials verify, what they do **not**
establish, and how they relate to the accompanying manuscript.

## 1. Aspiration probe (`tutorials/aspirationProbe`)

Sweeps ten monodisperse sizes ($St = 0.0051$--$1.28$, $Re_p \le 5.4$) with and without
the Schiller--Naumann drag correction and compares the flux-weighted aspiration
efficiency with the Belyaev--Levin correlation and AeroSolved sectional references.

Limitations: monodisperse feasibility check of slip-velocity transport; $Re_p \le 5.4$
only weakly exercises the Schiller--Naumann correction.

## 2. Zero-dimensional Brownian coagulation (`tutorials/uniformCoagulation`)

Verified properties:
- exact constant-kernel decay with worst-case relative error $8.1 \times 10^{-9}$;
- exact particle-volume conservation ($|\Delta M_3|/M_3(0) < 2 \times 10^{-12}$);
- node-count convergence across 4, 6 and 8 QMOM moments ($< 1\%$ change in $N/N_0$ at $10\tau$);
- comparison with Park et al. (1999) and AeroSolved 36--288 section references (reaches
  $\sim 1\%$ error relative to a Richardson-extrapolated sectional reference at roughly
  $10^{-3}$ of the 288-section wall-clock cost).

## 3. Stokes--Einstein diffusion (`tutorials/diffusionDeposition`)

Verifies the conservative node-wise product-gradient diffusive flux on a 1-D slab with
linearly varying temperature $T \in [300, 600]\text{ K}$ ($D(x) \propto T(x)$) and fixed
`StokesEinsteinDiameter = 3e-11` m against the exact analytical steady-state profile
(mean error $127.0\text{ m}^{-3}$ on 32 cells, second-order spatial convergence across
32/64/128 cells, bit-for-bit agreement across a two-rank axial processor interface).
The manuscript additionally verifies isothermal monodisperse tube deposition against the
Gormley--Kennedy correlation.

Limitations: fixed Stokes--Einstein diameter; does not separately verify polydisperse
$D(d_i)$, transverse processor interfaces or multidimensional non-isothermal boundary layers.

## 4. Ninety-degree bend (`tutorials/bendDeposition`)

Compares inertial deposition efficiency with Pui et al. (1987), Pilou et al. (2011) and
an AeroSolved sectional reference for both algebraic and drift-velocity slip closures.

Limitations: low- and intermediate-Stokes-number points ($St \le 0.70$) remain
mesh-sensitive and are reported as indicative rather than converged validation.

## 5. Laminar flow tube (`tutorials/laminarFlowTube`)

Couples compressible flow, energy, vapor transport, wall condensation, condensational
growth and homogeneous nucleation (`classBeckerDoring` / `sccBeckerDoring`) for DBP vapor
and compares flux-weighted outlet statistics with digitized measurements of Nguyen et al.
(1987). Three matched-model SCC meshes ($512\times16$, $1024\times32$, $2048\times64$)
completed normally with exit status zero and show a $2.1\%$ change in outlet number
concentration between the medium and fine meshes.

Limitations: bounded mesh-sensitivity check rather than a full time-step convergence
proof; latent heat is neglected under the dilute-vapor bound; outlet curves are single
log-normal moment reconstructions; near-wall SCC rates still exceed H\"ameri--Kulmala
measurements by one to three orders of magnitude.
