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

Class
    Foam::populationBalanceSubModels::growthModels::vaporCondensationGrowth

Description
    Condensation model of Lage (2011). 

    Reference
    \verbatim
        "On the representation of QMOM as aweighted-residual method — 
        The dual-quadrature method of generalized moments"
        P L C Lage
        Computers & Chemical Engineering
        Volume 35, Issue 11, Pages 2186-2203, 2011
    \endverbatim

SourceFiles
    vaporCondensationGrowth.C

\*---------------------------------------------------------------------------*/

#ifndef vaporCondensationGrowth_H
#define vaporCondensationGrowth_H

#include "growthModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace growthModels
{

/*---------------------------------------------------------------------------*\
                    Class vaporCondensationGrowth Declaration
\*---------------------------------------------------------------------------*/

class vaporCondensationGrowth
:
    public growthModel
{

        const word name_;
    
        const volScalarField&  rhop_;

        const scalar molWeight_;

        //- Vapour diffusivity correlation Dv = DvCoeff_*T^DvExponent_ [m^2/s]
        const scalar DvCoeff_;
        const scalar DvExponent_;

        //- Apply the Knudsen-number segmentation (continuum / harmonic mean of
        //  continuum and free-molecular). Off means the continuum expression is
        //  used at every Kn, which is what AeroSolved's coupledCondensation
        //  does - it sets its Fuchs-Sutugin factor to unity.
        const Switch KnudsenTransition_;

        //- Include the Kelvin (curvature) effect, i.e. drive the growth with
        //  pdiff = pv - Ke*pSat instead of pv - pSat, where
        //  Ke = exp(4*sigma*v/(k_B*T*d)).
        //
        //  This is what makes the growth model consistent with a nucleation
        //  source that injects at the critical diameter d* = 4*sigma*v/(k_B*T*
        //  lnS): at d = d* the factor is exactly S, so a fresh nucleus starts
        //  from zero driving force rather than the full supersaturation.
        //
        //  AeroSolved's LFDC case runs with 'KelvinEffect true'. Off by
        //  default so the archived runs stay bit-reproducible.
        const Switch KelvinEffect_;

        //- Diameter at which the Kelvin factor is evaluated.
        //  'node' - each quadrature node's own diameter (default)
        //  'mean' - the cell-mean diameter d.<name>, floored at 1e-9 m, i.e.
        //           one diameter per cell. That is the structure of AeroSolved's
        //           sectional condensation operator, which passes
        //           dcm = M1/M0 into the rate (fixedSectional.C:287,351) and
        //           whose diameter.min is 1e-9 m.
        const word KelvinDiameter_;

        //- Cached pointer to d.<name>, resolved once in preUpdate()
        const volScalarField* dMeanPtr_;

        scalar mm_;
        
        //scalar mv_;

        //-  Temperature field
        const volScalarField& T_;

        //-  Pressure field
        const volScalarField& p_;
        
        //-  Pressure field
        const volScalarField& pv_;

        //- Saturation Pressure field
        const volScalarField& pSat_;

        // mean free path 
        const volScalarField& lambda_;


public:

        //- Runtime type information
        TypeName("vaporCondensationGrowth");


    // Constructors

        //- Construct from components
        vaporCondensationGrowth
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~vaporCondensationGrowth();


    // Member Functions
        
        virtual void preUpdate();

        //- Growth model
        virtual scalar Kg
        (
            const scalar& d,
            const bool lengthBased,
            const label celli,
            const label environment = 0
        ) const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace growthModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
