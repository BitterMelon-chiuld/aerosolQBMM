/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2014-2018 by Alberto Passalacqua
    Contributed 2018-07-31 to the OpenFOAM Foundation
    Copyright (C) 2018 OpenFOAM Foundation
    Copyright (C) 2019-2023 Alberto Passalacqua
-------------------------------------------------------------------------------
License
    This file is derivative work of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::aerosolTransport

Description
    First-order univariate moment advection with kinetic scheme.

SourceFiles
    aerosolTransportUnivariateAdvection.C

\*---------------------------------------------------------------------------*/

#ifndef aerosolTransportUnivariateAdvection_H
#define aerosolTransportUnivariateAdvection_H

#include "univariateMomentAdvection.H"
#include "gravityMeshObject.H"
#include "Enum.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace univariateAdvection
{

/*---------------------------------------------------------------------------*\
                    Class aerosolTransport Declaration
\*---------------------------------------------------------------------------*/

class aerosolTransport
:
    public univariateMomentAdvection
{
    // Private data

    protected:

        //- List of quadrature nodes used for moment advection
        const scalarQuadratureApproximation& quadrature_;
        autoPtr<mappedPtrList<volScalarNode>> nodes_;

        //- List of interpolated nodes (neighbour)
        autoPtr<mappedPtrList<surfaceScalarNode>> nodesNei_;

        //- List of interpolated nodes (owner)
        autoPtr<mappedPtrList<surfaceScalarNode>> nodesOwn_;


        //- Flux moment inversion method
        autoPtr<basicFieldMomentInversion> momentFieldInverter_;

        const surfaceScalarField nei_;

        const surfaceScalarField own_;

        //- Number of nodes used for advection
        label nNodes_;

        const volVectorField& Uc_;

        const meshObjects::gravity  g_;

        //- Viscosity field
        const volScalarField& mu_;

        //- Temperature field
        const volScalarField&  T_;

        const volScalarField&  rho_;

        //const volScalarField&  rho_p;



        
        //- List of quadrature nodes used for moment advection
        autoPtr<PtrList<volVectorField>> Un_;

        //- Drift velocity (Up - U) obtained from its own transport equation.
        //  Only allocated/used when driftTransport is on.
        autoPtr<PtrList<volVectorField>> Vdrift_;

        //- Solve the drift velocity from a transport equation (first-order
        //  equilibrium-Eulerian closure, the same form as AeroSolved's
        //  fullStokes) instead of the algebraic V = tau*(g - U.grad(U)).
        //  Default false reproduces the algebraic model exactly.
        Switch driftTransport_;

        //- Use the particle flux (carrier + drift) in the drift-velocity
        //  transport equation and in the fluid acceleration DU/Dt.
        //  The default (false) keeps the historical carrier-flux form
        //  dV/dt + div(phi,V) = -(f/tau)V + (G - DU/Dt), which omits
        //  V.grad(U) and V.grad(V).  Those terms are negligible in the core
        //  but not in the near-wall layer, where U -> 0 and the drift
        //  velocity is damped by the mesh.  Enabling this switch uses
        //  phi_p = phi + flux(V) in both the convection term and DU/Dt.
        Switch driftTransportFull_;

        //- Correct near-wall form of the drift-velocity transport equation:
        //  the material derivative Du/Dt is taken along the carrier path
        //  (div(phi,U)), while the V convection term uses the particle flux
        //  phi_p = phi + flux(V).  This keeps the inertial forcing physical
        //  at the wall without the double counting of V.grad(U) that makes
        //  driftTransportFull overshoot.  Default false reproduces the
        //  historical carrier-flux form; independent of driftTransportFull.
        Switch driftTransportParticle_;

        //- Algebraic inertial slip. true (default) keeps the historical
        //  V = tau*(g - U.grad(U)) behaviour; false advects the aerosol with
        //  the carrier velocity only (passive-scalar limit, no settling and
        //  no accumulation in stagnation regions).
        Switch inertialDrift_;

        //- Interpolation scheme for the node weights and abscissae on the
        //  faces. "upwind" (default) reproduces the historical first-order
        //  behaviour; e.g. "limitedLinear 1" reduces the numerical diffusion
        //  of the moment transport. Must be a scheme constructible from a
        //  string, e.g. "upwind", "linear", "limitedLinear 1", "vanLeer".
        string nodeInterpolation_;

        label nInternalVars_;
        Switch Cunningham_;

        //- Optional upper cap on the abscissa (diameter) used to build the
        //  slip velocity. The lower end is already capped at 1e-9 m in
        //  calculate(). Without an upper cap a degenerate moment inversion can
        //  return an arbitrarily large abscissa, and since the slip velocity
        //  scales with d^2 the node velocity - and with it the aerosol Courant
        //  number that limits deltaT - then explodes. Defaults to GREAT, i.e.
        //  no cap, so this is opt-in and cannot change any existing case.
        scalar maxSlipAbscissa_;

        //- Drag correction model applied to the Stokes slip velocity.
        //  'none' (default) is the plain Stokes law and reproduces the previous
        //  behaviour exactly. 'SchillerNaumann' multiplies the Stokes velocity
        //  by 1/f(dragRe) with the Schiller & Naumann (1935) correlation
        //  f = 1 + 0.15 Re^0.687, the same finite-Reynolds drag correction that
        //  the AeroSolved 'fullStokes' drift model applies. Re depends on the
        //  slip velocity itself, so the correction is implicit and solved by a
        //  fixed-point iteration in calculate().
        enum class dragModel
        {
            none,
            SchillerNaumann
        };

        //- Names of the dragModel enumeration
        static const Enum<dragModel> dragModelNames;

        dragModel dragModel_;

        //- Maximum number of fixed-point iterations for the implicit drag
        //  correction (only used when dragModel_ == SchillerNaumann)
        label dragMaxIter_;

        //- Relative convergence tolerance for the fixed-point iteration
        scalar dragTol_;

        //- Use the carrier face velocity as the inlet particle velocity.
        //  true (default) makes the inlet number flux equal to M0*Q.
        //  false reproduces the original zeroGradient inlet (owner-cell
        //  value) for comparison with pre-fix results.
        Switch inletUnFromCarrier_;

        //- Use the normal component of the slip velocity as the wall particle
        //  velocity instead of the cell-centre particle velocity. At a no-slip
        //  wall the carrier velocity is zero, so the physical particle velocity
        //  at the wall is the slip velocity. The default (false) reproduces the
        //  historical first-order cell-centre extrapolation.
        Switch wallSlipFlux_;

        //- Extrapolate the slip velocity Vslip from the wall-adjacent cell
        //  centre to the wall face and use its wall-normal component as the
        //  wall particle velocity.  The carrier velocity vanishes at the
        //  no-slip wall, so the wall particle velocity is the slip velocity
        //  evaluated there.  This removes the cell-centre 1/dr dependence of
        //  the wall deposition flux.  The default (false) keeps the
        //  historical behaviour.  Takes priority over wallSlipFlux.
        Switch wallSlipExtrapolate_;

        //- Fix the drift-velocity wall boundary condition to the local
        //  equilibrium slip velocity max(Vslip.n,0)*n while solving the
        //  V transport equation.  The default (false) keeps the historical
        //  zeroGradient wall BC, which damps the near-wall drift velocity.
        Switch wallDriftEquilibrium_;

        //- Allow particles to leave through wall patches.  The default
        //  (true) reproduces the historical absorbing-wall boundary
        //  condition.  When false, the wall-normal particle velocity is set
        //  to zero, i.e. the wall is impermeable (zero mass flux).  This is
        //  the physically consistent setting when wall deposition is
        //  disabled, and it removes the mesh-dependent wall concentration
        //  layer produced by the cell-centre extrapolation.
        Switch wallAbsorption_;

        //- Optional grid-independent wall deposition velocity [m/s].
        //  When > 0, the wall particle velocity is set to this value along
        //  the outward wall normal, replacing the cell-centre value.  This
        //  gives F_wall = v_dep * M_cell and removes the 1/dr growth of the
        //  wall-adjacent concentration.  A negative value keeps the
        //  historical cell-centre behaviour.
        scalar wallDepositionVelocity_;

        //- Use the full material derivative DU/Dt instead of U.grad(U) in
        //  the algebraic slip velocity.  The two are identical in the
        //  interior of an incompressible steady flow, but at a no-slip wall
        //  U.grad(U) vanishes while DU/Dt is driven by the pressure gradient.
        //  Enabling this removes the grid-dependent collapse of the wall slip.
        Switch materialDerivativeSlip_;

        //- Vapor mean free path 
        autoPtr<volScalarField> lambda_;

        Switch SaffmanLift_;

        Switch thermophoresis_;

        //- Thermophoretic coefficient K in v_th = -K nu grad(T)/T
        //  (0.55 for the free-molecular/transition regime).
        scalar thermophoresisCoeff_;

        Switch StokesEinstein_;

        //- Optional fixed particle diameter used in the Stokes-Einstein
        //  diffusivity D = kT/(3 pi mu d).  When > 0 it overrides the local
        //  node abscissa (which degenerates to 1e-9 m where the number
        //  density vanishes and would otherwise inflate D).  Default -1
        //  keeps the historical behaviour (use the node abscissa).
        scalar stokesEinsteinDiameter_;

        autoPtr<PtrList<volScalarField>> Dn_;


protected:

        //- Protected member functions
        void calculate();

        //- Protected member functions
        void interpolateNodes();


public:

    //- Runtime type information
    TypeName("aerosolTransport");


    // Constructors

        //- Construct from univariateMomentSet
        aerosolTransport
        (
            const dictionary& dict,
            const scalarQuadratureApproximation& quadrature,
            const surfaceScalarField& phi,
            const word& support
        );


    //- Destructor
    virtual ~aerosolTransport();


    // Public member functions

        //- Return the maximum Courant number ensuring moment realizability
        virtual scalar realizableCo() const;

        //- Update moment advection
        virtual void update();

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace univariateAdvection
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
