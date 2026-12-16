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

#include "classBeckerDoringNucleation.H"
#include "addToRunTimeSelectionTable.H"
#include "fundamentalConstants.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace nucleationModels
{
    defineTypeNameAndDebug(classBeckerDoring, 0);

    addToRunTimeSelectionTable
    (
        nucleationModel,
        classBeckerDoring,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::nucleationModels::classBeckerDoring::classBeckerDoring
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    nucleationModel(dict, mesh),
    name_(dict.lookup("name")),
    rhop_(mesh.lookupObject<volScalarField>("rho." + name_)),
    molWeight_(readScalar(dict.lookup("molWeight"))),
   //sigma_(readScalar(dict.lookup("sigma"))),
    mm_
    (
        0.001*molWeight_/constant::physicoChemical::NA.value()
    ),
    //mv_(mm_/rhop_.value()),
    T_(mesh.lookupObject<volScalarField>("T")),
    pv_(mesh.lookupObject<volScalarField>("pv." + name_)),
    pSat_(mesh.lookupObject<volScalarField>("pSat." + name_)),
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
    nStar_
(
    new volScalarField
    (
        IOobject
        (
            "nStar",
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

betaStar_
(
    new volScalarField
    (
        IOobject
        (
            "betaStar",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimless/dimTime,Zero)
    )
),

monomerConc_
(
    new volScalarField
    (
        IOobject
        (
            "monomerConc",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar(dimless/dimVolume,Zero)
    )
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
        dimensionedScalar(dimless,Zero)
    )
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::nucleationModels::classBeckerDoring::~classBeckerDoring()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::nucleationModels::classBeckerDoring::
preUpdate()
{
    volScalarField satRatio(pv_/pSat_);

    const scalar& pi = constant::mathematical::pi;
    const scalar& kB = constant::physicoChemical::k.value();

    // Update sigma field from temperature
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

    Info<< "sigma min = "
        << gMin(sigma_)
        << " sigma max = "
        << gMax(sigma_)
        << endl;

    forAll(ds_, cellI)
{
    scalar sigma = sigma_[cellI];

    scalar mv = mm_/rhop_[cellI];
    
    scalar satRatio = pv_[cellI]/max(pSat_[cellI], VSMALL);
        if (satRatio > 1.0)
        {

            scalar lnsr = log(satRatio);

    

        // 临界直径
        ds_[cellI] =
            4.0*sigma*mv
           /(kB*T_[cellI]*lnsr);

        // 临界半径
        scalar rStar = ds_[cellI]/2.0;

        // 临界核分子数
        scalar nStar =
            32.0*pi
           *pow3(sigma)
           *sqr(mv)
           /
            (
                3.0
               *pow3(kB*T_[cellI]*lnsr)
            );

        (*nStar_)[cellI]=nStar;

        // 临界自由能
        scalar deltaG =
            16.0*pi
           *pow3(sigma)
           *sqr(mv)
           /
            (
                3.0
               *sqr(kB*T_[cellI]*lnsr)
            );

        // Zeldovich 因子
        scalar Z =
            sqrt
            (
                deltaG
               /
               (
                    3.0*pi
                   *kB
                   *T_[cellI]
                   *sqr(nStar)
               )
            );

        (*Zeldovich_)[cellI]=Z;

        // 单体浓度
        scalar N =
            pv_[cellI]
           /(kB*T_[cellI]);

        (*monomerConc_)[cellI]=N;

        // 分子附着频率
        scalar beta =
            4.0*pi
           *sqr(rStar)
           *pv_[cellI]
           /
            sqrt
            (
                2.0*pi
               *mm_
               *kB
               *T_[cellI]
            );

        (*betaStar_)[cellI]=beta;

        // 成核率
        nNuc_[cellI]=
            Z
           *beta
           *N
           *exp
            (
                -deltaG
               /(kB*T_[cellI])
            );
    }
    else
    {
        ds_[cellI]=0.0;
        nNuc_[cellI]=0.0;

        (*nStar_)[cellI]=0.0;
        (*Zeldovich_)[cellI]=0.0;
        (*betaStar_)[cellI]=0.0;
        (*monomerConc_)[cellI]=0.0;
    }
}
}

Foam::scalar
Foam::populationBalanceSubModels::nucleationModels::classBeckerDoring::nucleationSource
(
    const label& momentOrder,
    const label celli,
    const label environment
) const
{
    // nNuc_ is in SI, 1/(m^3 s), and the moments are SI too (m0 in 1/m^3,
    // abscissae in metres), so no conversion factor belongs here. The 1e-6 that
    // used to be here assumed m0 in /cm^3 and made this source 1e6 times too
    // small; it also existed only in this model, so the nucleation rate was
    // inconsistent between models.
    return   nNuc_[celli]*pow(ds_[celli], momentOrder);
}

// ************************************************************************* //
