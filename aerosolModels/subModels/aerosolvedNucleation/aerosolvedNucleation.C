/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2016-2018 by Alberto Passalacqua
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

#include "aerosolvedNucleation.H"
#include "addToRunTimeSelectionTable.H"
#include "fundamentalConstants.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace nucleationModels
{
    defineTypeNameAndDebug(aerosolvedNucleation, 0);

    addToRunTimeSelectionTable
    (
        nucleationModel,
        aerosolvedNucleation,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::nucleationModels::aerosolvedNucleation::
aerosolvedNucleation
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    nucleationModel(dict, mesh),
    name_(dict.lookup("name")),
    rhop_(mesh.lookupObject<volScalarField>("rho." + name_)),
    molWeight_(readScalar(dict.lookup("molWeight"))),
    mm_
    (
        0.001*molWeight_/constant::physicoChemical::NA.value()
    ),
    sigma_
    (
        IOobject
        (
            "sigma",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar
        (
            "sigma",
            dimensionSet(1,0,-2,0,0,0,0),
            0.0
        )
    ),
    T_(mesh.lookupObject<volScalarField>("T")),
    p_(mesh.lookupObject<volScalarField>("p")),
    pv_(mesh.lookupObject<volScalarField>("pv." + name_)),
    pSat_(mesh.lookupObject<volScalarField>("pSat." + name_)),
    ds_
    (
        IOobject
        (
            "dStar",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimLength,Zero)
    ),
    nNuc_
    (
        IOobject
        (
            "nNuc",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimensionSet(0,-3,-1,0,0,0,0),Zero)
    ),
    Nc_
    (
        new volScalarField
        (
            IOobject
            (
                "Nc",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedScalar(dimless,Zero)
        )
    ),
    Zeldovich_
    (
        new volScalarField
        (
            IOobject
            (
                "Zeldovich",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedScalar(dimless,Zero)
        )
    ),
    Kc_
    (
        new volScalarField
        (
            IOobject
            (
                "Kc",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedScalar(dimless/dimTime,Zero)
        )
    )
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::nucleationModels::aerosolvedNucleation::
~aerosolvedNucleation()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::nucleationModels::aerosolvedNucleation::
preUpdate()
{
    const scalar& pi = constant::mathematical::pi;
    const scalar& kB = constant::physicoChemical::k.value();
    const scalar c36pi = cbrt(36.0*pi);

    forAll(sigma_, cellI)
    {
        sigma_[cellI] =
            max
            (
                1.0e-12,
                5.88737e-2 - 8.6300e-5*T_[cellI]
            );
    }

    sigma_.correctBoundaryConditions();

    Info<< "sigma min = " << gMin(sigma_)
        << " sigma max = " << gMax(sigma_) << endl;

    forAll(ds_, cellI)
    {
        const scalar sigma = sigma_[cellI];
        const scalar kBT = kB*T_[cellI];
        const scalar v = mm_/rhop_[cellI];

        // xi = (Dia_mean/D_a)*ln(1 - sum(pSurf)/p) evaluated with the
        // diffusivity ratio of unity; see the class description.
        const scalar xi = log(max(1.0 - pSat_[cellI]/p_[cellI], 0.1));

        // Effective vapour pressure seen by the critical cluster; the K
        // prefactor below uses the unmodified pv_, as coupledNucleation does.
        const scalar pvEff = exp(xi)*pv_[cellI];
        const scalar S = pvEff/max(pSat_[cellI], VSMALL);

        scalar J = 0.0;

        if (pv_[cellI] > pSat_[cellI])
        {
            const scalar alpha = log(S)/v;
            const scalar rc = 2.0*sigma/(alpha*kBT);
            const scalar vc = pi/6.0*pow(2.0*rc, 3);
            const scalar Nc = vc/v;

            (*Nc_)[cellI] = Nc;

            if (Nc > 1.0)
            {
                const scalar Gc = 4.0/3.0*pi*sqr(rc)*sigma;
                const scalar s = c36pi*pow(v, 2.0/3.0);
                const scalar mc = Nc*mm_;

                // Equilibrium critical cluster concentration
                const scalar zc =
                    exp(-Gc/kBT)
                   *(pSat_[cellI]/kBT)
                   *exp(s*sigma/kBT);

                // Zeldovich factor
                const scalar Zec =
                    sqrt
                    (
                        sigma*sqr(v)
                       /(4.0*kBT*sqr(pi)*pow4(rc))
                    );

                // Growth rate of the critical cluster
                const scalar K =
                    pv_[cellI]/kBT
                   *pow(3.0/(4.0*pi), 1.0/6.0)
                   *sqrt(6.0*kBT)
                   *sqrt(1.0/mm_ + 1.0/mc)
                   *sqr(pow(v, 1.0/3.0) + pow(vc, 1.0/3.0));

                J = K*Zec*zc;

                (*Zeldovich_)[cellI] = Zec;
                (*Kc_)[cellI] = K;

                ds_[cellI] = 2.0*rc;
            }
            else
            {
                ds_[cellI] = 0.0;
                (*Zeldovich_)[cellI] = 0.0;
                (*Kc_)[cellI] = 0.0;
            }
        }
        else
        {
            ds_[cellI] = 0.0;
            (*Nc_)[cellI] = 0.0;
            (*Zeldovich_)[cellI] = 0.0;
            (*Kc_)[cellI] = 0.0;
        }

        nNuc_[cellI] = J;
    }

    Info<< "dStar max = " << gMax(ds_) << endl;
    Info<< "nNuc max = " << gMax(nNuc_) << endl;
}


Foam::scalar
Foam::populationBalanceSubModels::nucleationModels::aerosolvedNucleation::
nucleationSource
(
    const label& momentOrder,
    const label celli,
    const label environment
) const
{
    // nNuc_ is in SI, 1/(m^3 s), and the moments are SI too (m0 in 1/m^3,
    // abscissae in metres), so no conversion factor belongs here.
    return nNuc_[celli]*pow(ds_[celli], momentOrder);
}

// ************************************************************************* //
