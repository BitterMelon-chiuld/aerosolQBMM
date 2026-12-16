/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2015-2018 by Alberto Passalacqua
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

\*---------------------------------------------------------------------------*/

#include "harmonicMean.H"
#include "addToRunTimeSelectionTable.H"
#include "fundamentalConstants.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace aggregationKernels
{
    defineTypeNameAndDebug(harmonicMean, 0);

    addToRunTimeSelectionTable
    (
        aggregationKernel,
        harmonicMean,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::harmonicMean::harmonicMean
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    aggregationKernel(dict, mesh),
    continuousPhase_(dict.lookupOrDefault("continuousPhase", word::null)),
    lambda_(readScalar(dict.lookup("lambda"))),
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


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::harmonicMean
::~harmonicMean()
{}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::aggregationKernels::harmonicMean::Ka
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

    // Knudsen numbers and Cunningham slip corrections
    const scalar Kn1 = 2.0*lambda_/d1m;
    const scalar Kn2 = 2.0*lambda_/d2m;
    const scalar A1 = 1.0 + Kn1*(1.257 + 0.4*exp(-1.1/Kn1));
    const scalar A2 = 1.0 + Kn2*(1.257 + 0.4*exp(-1.1/Kn2));

    // Free-molecular kernel
    const scalar betaFm =
        sqrt(3.0*k*T_[celli]/max(rhop_[celli], SMALL))
       *sqr(d1m + d2m)
       *sqrt(1.0/pow3(d1m) + 1.0/pow3(d2m));

    // Slip-corrected continuum kernel
    const scalar betaCont =
        (2.0*k*T_[celli]/(3.0*mu_[celli]))
       *(A1/d1m + A2/d2m)
       *(d1m + d2m);

    // Harmonic mean over the entire size range
    return betaFm*betaCont/max(betaFm + betaCont, SMALL);
}

// ************************************************************************* //
