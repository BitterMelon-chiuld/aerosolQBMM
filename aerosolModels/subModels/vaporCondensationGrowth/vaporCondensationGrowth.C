/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2021-2023 Alberto Passalacqua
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

#include "vaporCondensationGrowth.H"
#include "addToRunTimeSelectionTable.H"

#include "fundamentalConstants.H"


// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace growthModels
{
    defineTypeNameAndDebug(vaporCondensationGrowth, 0);

    addToRunTimeSelectionTable
    (
        growthModel,
        vaporCondensationGrowth,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::growthModels::vaporCondensationGrowth
::vaporCondensationGrowth
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    growthModel(dict, mesh),
    name_(dict.lookup("name")),
    rhop_(mesh.lookupObject<volScalarField>("rho." + name_)),
    molWeight_(readScalar(dict.lookup("molWeight"))),
    // Default: original hard-coded Dv = 5.3192e-11*T^1.75, which is the
    // value used by the computations reported in the article.
    // AeroSolved's DBP-in-air correlation (NSRDS2 with
    // c = (8.8157124e-10, 1.5, 0, 0)) can be selected by setting
    // DvCoeff 8.8157124e-10 and DvExponent 1.5 in the case dictionary.
    DvCoeff_(dict.lookupOrDefault<scalar>("DvCoeff", 5.3192e-11)),
    DvExponent_(dict.lookupOrDefault<scalar>("DvExponent", 1.75)),
    KnudsenTransition_
    (
        dict.lookupOrDefault<Switch>("KnudsenTransition", Switch(true))
    ),
    KelvinEffect_(dict.lookupOrDefault<Switch>("KelvinEffect", Switch(false))),
    KelvinDiameter_(dict.lookupOrDefault<word>("KelvinDiameter", word("node"))),
    dMeanPtr_(nullptr),
    mm_
    (
        0.001*molWeight_/constant::physicoChemical::NA.value()
    ),
    //mv_(mm_/rhop_.value()),
    T_(mesh.lookupObject<volScalarField>("T")),
    p_(mesh.lookupObject<volScalarField>("p")),
    pv_(mesh.lookupObject<volScalarField>("pv." + name_)),
    pSat_(mesh.lookupObject<volScalarField>("pSat." + name_)),
    lambda_(mesh.lookupObject<volScalarField>("lambda." + name_))
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::growthModels::vaporCondensationGrowth
::~vaporCondensationGrowth()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


void Foam::populationBalanceSubModels::growthModels::vaporCondensationGrowth::
preUpdate()
{
    // Resolve the cell-mean diameter lazily: d.<name> is owned by the
    // population balance, which may not have been built when this model was.
    if (KelvinEffect_ && KelvinDiameter_ == "mean" && !dMeanPtr_)
    {
        dMeanPtr_ = &mesh_.lookupObject<volScalarField>("d." + name_);
    }

scalar pdiffMin = GREAT;
    scalar pdiffMax = -GREAT;

    forAll(T_, celli)
    {
        scalar pdiff = pv_[celli] - pSat_[celli];

        pdiffMin = min(pdiffMin, pdiff);
        pdiffMax = max(pdiffMax, pdiff);
    }

    Info<< nl
        << "----------------------------------------" << nl
        << "pdiff min = " << pdiffMin << " Pa" << nl
        << "pdiff max = " << pdiffMax << " Pa" << nl
        << "----------------------------------------" << endl;
}


Foam::scalar
Foam::populationBalanceSubModels::growthModels::vaporCondensationGrowth::Kg
(
    const scalar& d,
    const bool lengthBased,
    const label celli,
    const label environment
) const
{

    scalar pdiff = pv_[celli] - pSat_[celli];

    if( d > 0 )
    {
        const scalar pi = constant::mathematical::pi;
        const scalar kB = constant::physicoChemical::k.value();

        scalar Kn = 2*lambda_[celli]/d;
        scalar mv_= mm_/rhop_[celli];
        scalar Dv = DvCoeff_*pow(T_[celli], DvExponent_);

        // Kelvin effect. Same sigma(T) correlation as aerosolvedNucleation, so
        // the source and the growth stay consistent with each other. At the
        // critical diameter Ke == S, which is the whole point: a nucleus born
        // at d* is in equilibrium with the vapour, not 100% supersaturated.
        //
        // WARNING: this evaluates Ke at *each quadrature node*, so the node
        // holding the fresh nuclei sees Ke ~ S. Do not confuse it with
        // AeroSolved's 'KelvinEffect true': that one feeds a single diameter
        // per cell, dcm = M1/M0 (fixedSectional.C:287,351), which in the LFDC
        // growth region is 0.4-1.1 um, giving Ke = 1.02-1.03, i.e. inert.
        // Per node the same switch holds the fresh nuclei at zero driving
        // force and there is then no sink at all: on the LFDC case S runs away
        // to 1872, J to 1e21, and the run dies.
        if (KelvinEffect_)
        {
            const scalar sigma
            (
                max(1.0e-12, 5.88737e-2 - 8.6300e-5*T_[celli])
            );

            // One diameter per cell ('mean') reproduces AeroSolved's structure,
            // including its 1e-9 m floor on the diameter.
            scalar dK(d);

            if (KelvinDiameter_ == "mean")
            {
                if (!dMeanPtr_)
                {
                    FatalErrorInFunction
                        << "KelvinDiameter 'mean' needs the field d." << name_
                        << exit(FatalError);
                }

                dK = max((*dMeanPtr_)[celli], scalar(1.0e-9));
            }

            // capped so that a degenerate abscissa cannot overflow exp()
            const scalar arg
            (
                min(4.0*sigma*mv_/(kB*T_[celli]*dK), scalar(700.0))
            );

            pdiff = pv_[celli] - exp(arg)*pSat_[celli];
        }

        scalar factCom = 2.0*mv_*pdiff;

        const scalar KgCont = 2.0*Dv*factCom/(kB*T_[celli]*d);
        const scalar KgFm = factCom/sqrt(2.0*pi*mm_*kB*T_[celli]);

        // AeroSolved applies the continuum expression at every Knudsen number.
        // At the critical size (~2 nm) that is ~100x the free-molecular rate,
        // which matters for how quickly fresh nuclei consume the vapour and
        // therefore for how many of them survive.
        if(!KnudsenTransition_)
        {
            return KgCont;
        }

        if(Kn < 0.1)
        {
            return KgCont;
        }else if( Kn > 10)
        {
            return KgFm;
        }else
        {
            return 1.0/(1.0/KgCont + 1.0/KgFm);
        }
    }
    else
        return 0.0;

}

// ************************************************************************* //
