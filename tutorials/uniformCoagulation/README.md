# Brownian coagulation of a uniform aerosol

Port of `aerosolved-master/cases/uniformCoalescence` to OpenQBMM's
`pbeAerosolFoam` through aerosolQBMM, for a moment-method (QMOM) cross-check of Brownian
coagulation against the analytical self-preserving solution of

> S. H. Park, K. W. Lee, E. Otto, H. Fissan, *The log-normal size distribution
> theory of Brownian aerosol coagulation for the entire particle size range:
> Part I — analytical solution using the harmonic mean coagulation kernel*,
> J. Aerosol Sci. **30**(1), 3–16 (1999).

A spatially uniform water aerosol with an initial number concentration
N₀ = 7.0678e14 /m³, count median diameter 10 nm and geometric standard
deviation σ_g = 1.6 at 293.15 K and 1 bar coagulates by Brownian motion alone
for 10 τ, with τ = 1/(K N₀) = 9.3809 s and K = 2k_BT/(3μ) = 1.5082e-16 m³/s.
N₀, τ and the reference curves are taken unchanged from AeroSolved.

---

## 1. Final configuration

| item | value | AeroSolved |
|---|---|---|
| solver | `pbeAerosolFoam` (single cell built on the fly, 1 m³, one `empty` patch) | `aerosolEulerFoam`, one 100 µm cell |
| moments / nodes | **4, 6, 8 moments / 2, 3, 4 nodes QMOM**; **5, 7, 9 moments / 2, 3, 4 primary nodes EQMOM** | 2 moments (log-normal) and 72 sections |
| `sizeRef` | **1e-9 m** | n/a |
| kernel | `harmonicMean` (Park 1999) and `aerosolvedBlended` (see §3) | `blended`: `gasSlip` (A = 1.591) + `freeMolecule` (b = 0.70711) |
| λ | 6.504830298799559e-8 m | same value, computed in `Allrun` |
| T, p, μ, ρ_p | 293.15 K, 1e5 Pa, 1.789e-5 Pa s, 1000 kg/m³ | identical |
| nucleation / growth / diffusion / deposition / wall | all `off` | all `none` |
| `odeCoeffs` | `solveOde on` (realizable RK3, Nguyen et al. 2016) | analytical fractional step |
| Δt, endTime | τ/100, 10 τ | identical |
| output | every 10th step (100 writes) | `probes` every step |

Moment δ: the stored moments are sizeRef-normalised, m_k = Σ_i w_i (ξ_i)ᵏ with
ξ = d/sizeRef, as in `cases/LFDC_qbmm`. `sizeRef = 1e-9` puts the 10–500 nm
abscissae in the range 10–500, which keeps the Gauss inversion well enough
conditioned to invert in double precision. The initial moments are written
directly as m_k = N₀(ξ_g)ᵏexp(k²ln²σ_g/2) by `sweep.py`; the `generateMoments`
utility has no log-normal distribution type.

## 2. The M = N/ρ convention, and a factor ρ_air in AeroSolved's x-axis

AeroSolved's models store a **mass-specific** number concentration,
M = N/ρ_m (doc/Chap2_Model.md), and the transport equation says so explicitly:
`fvm::ddt(rho, M) == ... - fvm::Sp(f_*sqr(rho)*M_, M_)` in `twoMomentLogNormal.C`
and `fvm::ddt(rho, Mi)` in `fixedSectional.C`, both giving dM/dt = −ρβM².
But the case initialises M with a **volumetric** number density: the `M0` macro
in `Allrun`, the `twoMomentLogNormal` wall condition and the sectional
`initFromPatch walls` all use 6Z·exp(−4.5 ln²σ)/(πρ_l d³), which is N in /m³.
With ρ_air = 1.188 kg/m³ at these conditions the simulated aerosol therefore
carries 1.188× the intended number density and its N/N₀ curve runs a factor
1.188 to the left in t/τ.

qbmm has no such ambiguity — `moment.0` is a number density — so this case uses
the values AeroSolved *intended*, and the AeroSolved reference curves are drawn
both as shipped and with the ρ-shifted axis. Evidence that the shift is a
factor 1.188 in time and nothing else:

* An independent quadrature of the initial decay rate, (1/N₀)dN/dt = −½⟨β⟩,
  gives d(N/N₀)/d(t/τ) = −7.79 for the Park kernel and −7.41 for AeroSolved's
  blended kernel.
* qbmm's first written point (t/τ = 0.1) gives 0.5629 and 0.5724, matching
  1/(1+7.79·0.1) = 0.5620 and 1/(1+7.41·0.1) = 0.5744.
* AeroSolved's own first probe steps give −8.30, i.e. 7.41 × 1.188 within
  finite-difference error.

## 3. The two kernels

`harmonicMean` (already in qbmm) is the kernel Park's analytical solution is
derived for: the harmonic mean of
β_fm = √(3k_BT/ρ_p)(d₁+d₂)²√(1/d₁³+1/d₂³) and
β_c = (2k_BT/3μ)(d₁+d₂)(A₁/d₁+A₂/d₂) with the Cunningham factor
A(Kn) = 1+Kn(1.257+0.4e^{−1.1/Kn}).

`aerosolvedBlended` (added here under `aerosolModels/` and the core population-balance
submodels) is
AeroSolved's `blended` model: the harmonic mean of
β_s = K(d₁+d₂)(1/d₁+1/d₂+2Aλ/d₁²+2Aλ/d₂²) with a *constant* A = 1.591 and
β_f = b·K̃(d₁+d₂)²(1/d₁^{3/2}+1/d₂^{3/2}) with b = 0.70711 and
K̃ = (3√3/2)√(μ²/(ρ_pk_BT))·K.

Three things worth knowing about the pair:

* AeroSolved's b = 0.70711 = 1/√2 is exactly the factor that takes the
  Friedlander free-molecular form √(3k_BT/ρ_p)(d₁+d₂)²√(1/d₁³+1/d₂³) to
  AeroSolved's (1/d₁^{3/2}+1/d₂^{3/2}) form, so **the two free-molecular
  branches are numerically identical at d₁ = d₂** and differ only by a factor
  between 0.71 and 1.0 for unequal sizes.
* AeroSolved's constant A = 1.591 stays within ~2% of the Cunningham form at
  Kn = 13 (where 1.257 + 0.4 e^{-1.1/13} ≈ 1.625), and the free-molecular
  branch dominates the harmonic mean there, so the two kernels agree closely.
* AeroSolved evaluates its blending weight φ = β_f/(β_s+β_f) once per cell at
  the count median diameter and then holds it fixed, because its polynomial
  kernel representation needs a size-independent weight. `aerosolvedBlended`
  uses the point-wise φ instead; that is the only intentional difference.

## 4. Verification

Run `python3 sweep.py --validate`. The constant-kernel case has the exact
solution M₀(t)/M₀(0) = 1/(1+t/(2τ_c)) for any initial distribution, so it
exercises the moment inversion, the aggregation source and the ODE integrator
together:

```
  -> worst relative error over the whole run: 8.06e-09
```

Two further checks come out of every sweep run (`series.csv`, column
`volume_error`):

* **Volume conservation.** Coagulation conserves particle volume exactly;
  m₃·sizeRef³·(π/6)ρ_p stays at 1e-6 to |Δ| < 2e-12 over the whole run.
* **Node convergence.** 4 → 6 → 8 moments changes N/N₀ at 10 τ by less than 1%
  (see the right panel of `N.pdf`). The derived σ_g is less robust: it is a
  ratio of higher moments read off a coarse delta representation, and 4 moments
  even broadens initially (1.617 at t/τ = 0.1) where 6 and 8 moments narrow
  (1.579, 1.565). Quote N/N₀ to ~1% and σ_g to ~3%.

## 5. Results at t/τ = 10

| curve | N/N₀ | σ_g | d_g [nm] | ratio to Park |
|---|---|---|---|---|
| Park et al. (1999) | 1.2335e-2 | 1.313 | 53.95 | 1.000 |
| qbmm `harmonicMean`, 6 QMOM moments | 1.3321e-2 | 1.361 | 51.23 | 1.080 |
| qbmm `aerosolvedBlended`, 6 QMOM moments | 1.3448e-2 | 1.368 | 50.86 | 1.090 |
| qbmm `harmonicMean`, 5 / 7 / 9 EQMOM moments | 1.326 / 1.330 / 1.329e-2 | 1.351 / 1.359 / 1.362 | 51.6 / 51.3 / 51.2 | 1.08 / 1.08 / 1.08 |
| AeroSolved moment, as shipped | 9.6335e-3 | 1.6 (frozen) | 47.0 | 0.781 |
| AeroSolved sectional, as shipped | 9.6978e-3 | – | – | 0.786 |
| AeroSolved moment, ρ-corrected axis | 1.1352e-2 | 1.6 (frozen) | – | 0.920 |

The headline result is the σ_g panel of `moments.pdf`: QMOM predicts the
self-preserving narrowing from 1.6 to 1.36, close to Park's σ_∞ = 1.320, while
AeroSolved's two-moment model cannot represent it at all — it carries σ = 1.6
for the whole run and its d_g is consequently 13% below Park's.

EQMOM agrees with QMOM on all three moments to 0.3% and converges with the
moment count (5 → 7 → 9: σ_g 1.3505 → 1.3590 → 1.3617), so the moment closure
is not sensitive to which of the two is used.

## 5b. EQMOM: the extended quadrature, and where its density collapses

EQMOM now runs here. In this framework it previously could not: the extended
branch of `aerosolTransportUnivariateAdvection` is dead code (its node
containers are default-constructed, so `extended()` is always false) and
repairing that crashed the 2-D LFDC case. This case sidesteps the problem
entirely because it uses `noAdvection`, and it is 0-D, so there is nothing in
the advection to get wrong.

Wiring, all handled by `sweep.py`:

* `fieldMomentInversion extendedFieldMomentInversion` plus an
  `extendedMomentInversion` sub-dictionary whose selector key is *also* named
  `extendedMomentInversion`; the kernel type names are `lognormal`, `beta` and
  `gamma`.
* The moment count must be odd: `nPrimaryNodes = (nMoments-1)/2`. 5, 7 and 9
  moments give 2, 3 and 4 primary nodes.
* `nSecondaryNodes` is read from the top level of `quadratureProperties` by the
  library and from the `extendedMomentInversion` sub-dictionary by
  `reconstructPointDistribution`, so `sweep.py` writes it in both places.

**The secondary nodes really are used**, unlike in the LFDC advection case
where changing `nSecondaryNodes` left the answer bit-for-bit identical. Here
`m6(t/τ=1)` moves by ±40% between `nSecondaryNodes` 2, 3, 5 and 8 — but 5 is
wrong by a factor 2 in `m₀` (0.2213 instead of ~0.111), so the σ-solve is not
robust in the number of secondary nodes. All variants here use 3.

The continuous density comes from the shipped `reconstructPointDistribution`
utility (`sweep.py` generates the one-cell `polyMesh` it needs inside the run
directory, since the solver builds its mesh in memory). It reproduces the
moment fields exactly — integrating the returned density gives
m₁/m₀ = 5.252746e+01, σ_g = 1.36510, d_g = 50.0441 nm, digit for digit the same
as the field values. At t = 0 it also reproduces the initial log-normal
exactly, which validates the reconstruction end to end.

**Whether the density is smooth depends on the number of primary nodes, and
only two primary nodes work.** Counting local maxima of the per-decade density
at t/τ = 10 gives:

| variant | primary nodes | peaks | peak positions |
|---|---|---|---|
| `eqmom5` | 2 | **1 (smooth)** | 56.5 nm, height 3.19 |
| `eqmom7` | 3 | 3 | 28.1 / 52.2 / 80.0 nm |
| `eqmom9` | 4 | 4 | 23.0 / 40.8 / 64.5 / 91.3 nm |

For comparison the QMOM 6-moment rule's node diameters are 28.3 / 53.0 /
82.7 nm, so the 7- and 9-moment EQMOM peaks sit exactly on the primary-node
positions: those rules have degenerated to weighted deltas. That is the
signature of `extendedMomentInversion::invert`'s documented fallback,
`sigma_ = 0.0` ("If sigma_ is SMALL, use QMOM"): the kernel width has been
driven below `sigmaMin` (1e-6 by default) and the extended rule is just QMOM
again. Consistent with that, the 7-moment EQMOM moments agree with QMOM's to
0.2–0.3%.

The 5-moment rule (2 primary nodes) does *not* degenerate. Its density is a
single smooth peak at every written time — height 1.95 → 3.19 per decade from
t/τ = 0 to 10, valley-to-peak within ±400 grid points of the peak rising from
0.04 to 0.37, never a spike — and against Park's log-normal it deviates by
0.0% of the peak at t/τ = 0, 9% at 0.1, and 17–21% from t/τ = 1 onwards, with
d_g 50.4 vs Park's 54.0 nm and σ_g 1.357 vs 1.313 at 10 τ. That residual is the
same ~9–15% high-on-Park offset as the QMOM moments, not a separate error.

`lognormalEQMOM::sigmaMax` returns ln σ_g for a log-normal moment set (0.468
here), so the admissible interval is wide; the collapse at 3 and 4 primary
nodes is a property of the σ-solve, not of the moments. The cause is not
diagnosed further here — the entry point would be the σ target function and
the `sigmaMax`/`sigmaMin` bracketing in `extendedMomentInversion::invert`.

Practical consequence: `dist.pdf` draws only the QMOM data — the n weighted
deltas as stems, and the continuous **log-normal carrying the same m₀, m₁, m₂
as the QMOM solution**, per kernel, against Park's log-normal. The EQMOM
density is deliberately not plotted; `density_compare.py` is where those
numbers live.

### How far apart are the two continuous curves?

`python3 density_compare.py` reconstructs the 5-moment EQMOM density at seven
times and measures the L1 distance between the curves on a common grid over
log₁₀ d (both normalised to unit area; 0 = identical, 1 = disjoint support):

| t/τ | L1(EQMOM, log-normal) | L1(EQMOM, Park) | L1(log-normal, Park) | max\|Δ\|/peak |
|---|---|---|---|---|
| 0.0 | 0.0000 | 0.0000 | 0.0000 | 0.0% |
| 0.1 | 0.0885 | 0.0924 | 0.0570 | 9.5% |
| 0.5 | 0.1620 | 0.1736 | 0.1066 | 18.5% |
| 1.0 | 0.1997 | 0.2027 | 0.1333 | 23.2% |
| 2.0 | 0.2296 | 0.2161 | 0.1583 | 26.8% |
| 5.0 | 0.2440 | 0.2130 | 0.1887 | 28.2% |
| 10.0 | 0.2410 | 0.2109 | 0.2101 | 27.8% |

Everything coincides at t = 0 (the initial condition is exactly log-normal, so
both reconstructions reproduce it and Park with it). After that the two
reconstructions separate, and by 10 τ they are **as far apart from each other
(L1 = 0.241) as either is from Park (0.211 / 0.210)**. Neither is closer to
Park than the other; they bracket it.

The separation is not a peak-height error, it is a shape asymmetry. At
t/τ = 10 the EQMOM density peaks at 56.5 nm while its own same-(m₀,m₁,m₂)
log-normal peaks at 45.9 nm — a 0.09 decade shift — and the EQMOM curve
carries 2–4× more mass per decade on the 20–40 nm flank. That shows up as
small low-order moment deviations that grow with order: m₃ −1.5%, m₄ −5.4%,
m₅ −12.1% relative to the log-normal. Both densities match m₀, m₁ and m₂
exactly by construction, so all of the L1 difference is carried by m₃ and up.

The practical reading: **the choice of reconstruction moves the curve as much
as the physics difference from Park does.** Do not read agreement at the
few-percent level off the shape of either curve; the moments (N.pdf,
moments.pdf) are the quantities with a defensible error bar.

## 6. Known differences and an open question

* `univariateMomentAdvection` is **`noAdvection`**, not the aerosol-specific
  `aerosolTransport`. There is no advection in this case (U = 0, no growth, no
  diffusion), but `aerosolTransport`'s constructor does
  `mesh().time().lookupObject<meshObjects::gravity>("g")`, and `pbeAerosolFoam`
  is the only solver here that never constructs that object — it aborts with
  "failed lookup of g" regardless of `constant/g`. `noAdvection` is equivalent
  for this problem and leaves the solver untouched.
* `pbeAerosolFoam` reads a `rhop` entry from `constant/thermophysicalProperties`
  (via `dimensionedScalar("rhop", dimDensity, thermo)`); it is not otherwise
  used, but its absence is a fatal IO error. No `constant/g` is needed — the
  solver never constructs the gravity object.
* **The two codes disagree at late times and this is not resolved.** At early
  times they agree well: on the ρ-corrected axis, AeroSolved's sectional and
  qbmm's `aerosolvedBlended` differ by 2% at t/τ = 0.1 and 5% at t/τ = 1. By
  t/τ = 10 they are 18% apart (1.135e-2 vs 1.345e-2), with Park's analytical
  solution between them at 1.2335e-2. qbmm's aggregation path is exact for a
  constant kernel, conserves volume to 1e-12, is node-converged, and matches
  the initial-rate quadrature, so the discrepancy is more likely in the
  sectional reference; its own total-number probe and its section sums
  disagree by up to 11% during the early steps (they agree to 0.09% at write
  times), and its section reconstruction puts σ_g 3% above qbmm's at all
  times. Resolving this would need an independent PBE solution — a
  well-converged sectional or discrete solver in its own right.

## 7. Reproducing the AeroSolved reference data

`reference/aerosolved/` holds the probe output of the shipped case. It was
produced without writing anything into the frozen reference tree:

```sh
cp -r aerosolved-master/cases/uniformCoalescence /tmp/uc
mkdir -p /tmp/uc/../../scripts && cp -r aerosolved-master/scripts /tmp/scripts
cd /tmp/uc && ./Allrun moment 10      # and: ./Allrun sectional 10
# then copy postProcessing/probes/0/* and params.txt here
```

`reference/aerosolved/params.txt` is the case's own parameter dump (Kn₀, K, K̃,
M₀, τ, T, λ, σ_g, size bounds, ρ_l) and is what `plot.py` feeds to the Park
model.

## 8. Usage

```sh
source /path/to/OpenFOAM-v2412/etc/bashrc
cd cases/uniformCoalescence_qbmm

python3 sweep.py --validate     # exact constant-kernel check (exit 0 on pass)
python3 sweep.py                # 9 variants: {harmonicMean, aerosolvedBlended}
                                # x {4, 6, 8} QMOM moments, plus 5/7/9 moment
                                # EQMOM, into runs/ (runs in ~1 min)
python3 sweep.py --eqmom        # only the EQMOM variants (cheap to re-do)
python3 density_compare.py      # residual comparison of the two densities
python3 plot.py                 # N.pdf, moments.pdf, dist.pdf
```

A single variant can be run in place with `./Allrun` (6 moments,
`harmonicMean`), which needs no mesh generation.
