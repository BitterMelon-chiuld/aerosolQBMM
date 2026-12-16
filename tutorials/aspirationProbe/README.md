# Aspiration efficiency of a thin-walled probe

Aspiration efficiency of a thin-walled probe, computed with aerosolQBMM's
`univariateMomentAdvection aerosolTransport` slip velocity, compared with

* the Belyaev & Levin (1974) semi-empirical model, and
* the AeroSolved `cases/aspiration` validation case (`fullStokes` / `Manninen`
  drift models).

## Geometry and flow

The wedge mesh and the flow boundary conditions are taken verbatim from the
AeroSolved aspiration case: a 2D axisymmetric thin-walled probe, inner
diameter D = 2 mm, wall 0.12 mm, mouth facing the freestream at x = 5 mm,
suction `U_probe = U0/R` with R = 3 (subisokinetic sampling), U0 = 1 m/s,
outer boundary `top` slip, freestream air at 300 K (`rho = 1.1614`,
`mu = 1.81e-5`, the same viscosity that sets St in the BL comparison).

`g = (0 0 0)`: the AeroSolved case carries `g = (0 -9.81 0)`, but its wedge
collapses the y direction, so gravity is perpendicular to the solution plane
and does not drive an in-plane drift. Zeroing it makes that explicit and
matches the gravity-free BL reference.

## Aerosol

One monodisperse Gauss node per run, advected with
`Un = U + Vslip`, `Vslip = (rhop-rho)/18 * d^2/mu * (g - U.grad(U))`, plus the
optional implicit Schiller-Naumann correction `f = 1 + 0.15 Re^0.687`
(`dragCorrection` in `constant/quadratureProperties.populationBalance`).

Aspiration efficiency is the flux-weighted number concentration just inside
the probe mouth divided by the inlet concentration,

    A = sum(M0 * Un_x * V) / sum(Un_x * V) / M0_inlet

which is the sampled-to-ambient concentration ratio (the quantity AeroSolved's
`sectionalFlux` reports).

## Running

```sh
./Allrun      # ~10 min: 10 sizes x 2 drag models, run in parallel job dirs
./Allclean
```

## What to look at

* `qbmm none` vs Belyaev & Levin: how well aerosolQBMM's algebraic convective drift
  reproduces the semi-empirical curve.
* `qbmm none` vs `qbmm SchillerNaumann`: the size of the drag-correction
  effect. It is small at low St (Re ~ 0.1, f ~ 1.03) and grows at the top of
  the range, where the algebraic drift overshoots the slip velocity and pushes
  Re up.
* aerosolQBMM vs `AeroSolved fullStokes`: AeroSolved solves a relaxation PDE for
  V, aerosolQBMM uses the instantaneous-equilibrium algebraic slip, so they differ by
  the finite-relaxation-time effect. This is the same "algebraic vs relaxed"
  distinction that makes AeroSolved's own `Manninen` model diverge from
  Belyaev & Levin at high St.

## Caveats

* The whole-domain aerosol is seeded uniformly at the inlet concentration, so
  the transient is short and the measurement converges by t = 0.015 s.
* Only 10 monodisperse sizes (one node each), matching the AeroSolved section
  diameters, so A(St) is a sweep, not a single polydisperse run.
* The measurement slab is 0-1 mm inside the mouth; the flux weighting uses the
  node velocity (`Un.0.populationBalance`).
