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

Class
    Foam::populationBalanceSubModels::nucleationModels::classBeckerDoring

Description
    BeckerDoring nucleation model for soot formation.

SourceFiles
    classBeckerDoring.C

\*---------------------------------------------------------------------------*/

#ifndef classBeckerDoringNucleation_H
#define classBeckerDoringNucleation_H

#include "nucleationModel.H"
#include "uniformDimensionedFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace nucleationModels
{

/*---------------------------------------------------------------------------*\
                        Class BeckerDoring Declaration
\*---------------------------------------------------------------------------*/

class classBeckerDoring
:
    public nucleationModel
{
private:

    // Private data
        const word name_;

        //- aerosol density
        const volScalarField&  rhop_;

        const scalar molWeight_;

        //- surface tension
        volScalarField sigma_;

        scalar mm_;
        
        //scalar mv_;
        
        //-  Temperature field
        const volScalarField& T_;

        //-  Vapor Partial Pressure field
        const volScalarField& pv_;

        //- Saturation Pressure field
        const volScalarField& pSat_;

        volScalarField ds_;
        
        volScalarField nNuc_;
        
        autoPtr<volScalarField> nStar_;
autoPtr<volScalarField> Zeldovich_;
autoPtr<volScalarField> betaStar_;
autoPtr<volScalarField> monomerConc_;

        
public:

        //- Runtime type information
        TypeName("classBeckerDoring");


    // Constructors

        //- Construct from components
        classBeckerDoring
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~classBeckerDoring();


    // Member Functions

        virtual void preUpdate();

        //- Growth model
        virtual scalar nucleationSource
        (
            const label& momentOrder,
            const label celli,
            const label environment = 0
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace nucleationModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
