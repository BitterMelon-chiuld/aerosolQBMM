/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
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
    Foam::populationBalanceSubModels::aggregationKernels::aerosolvedBlended

Description
    Brownian aggregation kernel following AeroSolved's 'blended' coalescence
    model, i.e. the harmonic mean of a slip-corrected continuum branch and a
    free-molecular branch.

    Continuum branch (AeroSolved gasSlipCoalescence, slip coefficient A):

    \f[
        K_{a,s} = K (\xi_i + \xi_j)
                  \left(
                      \frac{1}{\xi_i} + \frac{1}{\xi_j}
                    + \frac{2 A \lambda}{\xi_i^2}
                    + \frac{2 A \lambda}{\xi_j^2}
                  \right), \qquad K = \frac{2 \kappa T}{3 \mu}
    \f]

    Free-molecular branch (AeroSolved freeMoleculeCoalescence, prefactor b):

    \f[
        K_{a,f} = b \tilde{K} (\xi_i + \xi_j)^2
                  \left( \frac{1}{\xi_i^{3/2}} + \frac{1}{\xi_j^{3/2}} \right),
        \qquad
        \tilde{K} = \frac{3\sqrt{3}}{2}
                    \sqrt{\frac{\mu^2}{\rho_p \kappa T}} K
    \f]

    Blended kernel:

    \f[
        K_a = \frac{K_{a,s} K_{a,f}}{K_{a,s} + K_{a,f}}
    \f]

    Note on the blending.  AeroSolved forms the same combination by weighting
    the two branches, \f$ \phi^2 K_{a,s} + (1-\phi)^2 K_{a,f} \f$ with
    \f$ \phi = K_{a,f}/(K_{a,s}+K_{a,f}) \f$, which is algebraically identical
    to the harmonic mean above for any \f$ \phi \f$ evaluated at the same
    point.  AeroSolved, however, evaluates \f$ \phi \f$ once per cell at the
    count median diameter and then applies it as a constant weight over the
    whole size range (its polynomial kernel representation requires this).
    This kernel uses the point-wise \f$ \phi \f$ instead, so it reproduces
    AeroSolved's effective value wherever \f$ \xi_i = \xi_j \f$ and differs
    from it only through the size dependence of the weight for \f$ \xi_i \neq
    \xi_j \f$.  That is the only intentional difference.

    With b = 0.70711 the free-molecular branch equals the Park et al. (1999)
    form \f$ \sqrt{3\kappa T/\rho_p} (\xi_i+\xi_j)^2
    \sqrt{1/\xi_i^3 + 1/\xi_j^3} \f$ (used by the harmonicMean kernel) at
    \f$ \xi_i = \xi_j \f$; for disparate sizes it is between 0.71 and 1 times
    that form.

    Reference
    \verbatim
        "The log-normal size distribution theory of Brownian aerosol
         coagulation for the entire particle size range: Part I - analytical
         solution using the harmonic mean coagulation kernel"
        S.H. Park, K.W. Lee, E. Otto, H. Fissan
        Journal of Aerosol Science 30(1), 3-16, 1999

        AeroSolved, libraries/aerosolModels/submodels/coalescenceModels/
        {blendedCoalescence,gasSlipCoalescence,freeMoleculeCoalescence}
    \endverbatim

SourceFiles
    aerosolvedBlended.C

\*---------------------------------------------------------------------------*/

#ifndef aerosolvedBlended_H
#define aerosolvedBlended_H

#include "aggregationKernel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace aggregationKernels
{

/*---------------------------------------------------------------------------*\
               Class aerosolvedBlended Declaration
\*---------------------------------------------------------------------------*/

class aerosolvedBlended
:
    public aggregationKernel
{
    //- Private data

        //- Continuous phase name
        const word continuousPhase_;

        //- Gas mean free path
        const scalar lambda_;

        //- Continuum (gas-slip) slip coefficient, AeroSolved's A
        const scalar A_;

        //- Free-molecular prefactor, AeroSolved's b
        const scalar b_;

        //- Temperature field
        const volScalarField& T_;

        //- Gas molecular viscosity field
        const volScalarField& mu_;

        //- Particle density field
        const volScalarField& rhop_;


public:

        //- Runtime type information
        TypeName("aerosolvedBlended");


    // Constructors

        //- Construct from components
        aerosolvedBlended
        (
            const dictionary& dict,
            const fvMesh& mesh
        );

        //- Disallow default bitwise copy construct
        aerosolvedBlended(const aerosolvedBlended&) = delete;


    //- Destructor
    virtual ~aerosolvedBlended();


    // Member Functions

        //- Aggregation kernel
        virtual scalar Ka
        (
            const scalar& d1,
            const scalar& d2,
            const vector& Ur,
            const label celli,
            const label environment = 0
        ) const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace aggregationKernels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
