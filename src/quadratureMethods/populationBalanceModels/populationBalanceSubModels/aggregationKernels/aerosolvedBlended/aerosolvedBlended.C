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

\*---------------------------------------------------------------------------*/

#include "aerosolvedBlended.H"
#include "addToRunTimeSelectionTable.H"
#include "fundamentalConstants.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace aggregationKernels
{
    defineTypeNameAndDebug(aerosolvedBlended, 0);

    addToRunTimeSelectionTable
    (
        aggregationKernel,
        aerosolvedBlended,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::aerosolvedBlended
::aerosolvedBlended
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    aggregationKernel(dict, mesh),
    continuousPhase_(dict.lookupOrDefault("continuousPhase", word::null)),
    lambda_(readScalar(dict.lookup("lambda"))),
    A_(dict.lookupOrDefault<scalar>("A", 1.591)),
    b_(dict.lookupOrDefault<scalar>("b", 0.70711)),
    T_
    (
        dict.found("T")
      ? mesh.lookupObject<volScalarField>(dict.get<word>("T"))
      : mesh.lookupObject<volScalarField>
        (
            IOobject::groupName("T", continuousPhase_)
        )
    ),
    mu_
    (
        dict.found("mu")
      ? mesh.lookupObject<volScalarField>(dict.get<word>("mu"))
      : mesh.lookupObject<volScalarField>
        (
            IOobject::groupName("thermo:mu", continuousPhase_)
        )
    ),
    rhop_
    (
        dict.found("rhop")
      ? mesh.lookupObject<volScalarField>(dict.get<word>("rhop"))
      : mesh.lookupObject<volScalarField>("rho.populationBalance")
    )
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::aerosolvedBlended
::~aerosolvedBlended()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::aggregationKernels::aerosolvedBlended::Ka
(
    const scalar& d1,
    const scalar& d2,
    const vector& Ur,
    const label celli,
    const label environment
) const
{
    const scalar d1m = max(d1, SMALL);
    const scalar d2m = max(d2, SMALL);
    const scalar k = Foam::constant::physicoChemical::k.value();

    const scalar K = 2.0*k*T_[celli]/(3.0*max(mu_[celli], SMALL));
    const scalar Kt =
        (3.0*sqrt(3.0)/2.0)
       *sqrt(sqr(mu_[celli])/(max(rhop_[celli], SMALL)*k*T_[celli]))
       *K;

    // Slip-corrected continuum branch
    const scalar betaSlip =
        K*(d1m + d2m)
       *(
            1.0/d1m + 1.0/d2m
          + 2.0*A_*lambda_/sqr(d1m)
          + 2.0*A_*lambda_/sqr(d2m)
        );

    // Free-molecular branch
    const scalar betaFm =
        b_*Kt*sqr(d1m + d2m)
       *(
            1.0/pow(d1m, 1.5)
          + 1.0/pow(d2m, 1.5)
        );

    // Harmonic mean, i.e. phi^2*betaSlip + (1-phi)^2*betaFm with
    // phi = betaFm/(betaSlip + betaFm)
    return betaSlip*betaFm/max(betaSlip + betaFm, SMALL);
}

// ************************************************************************* //
