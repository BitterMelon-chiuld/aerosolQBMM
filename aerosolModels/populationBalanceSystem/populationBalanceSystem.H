/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2022-2023 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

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
    Foam::populationBalanceSystem

Description
    Class to hold the lists of region meshes and populationBalanceModels

    Also provides loop and iteration functionality which automatically set the
    region Info prefix for each of the populationBalanceModels returned by the '[]' operator or
    iterator.

Usage
    Given the \c populationBalanceSystem named populationBalanceModels:

    populationBalanceSystem.C

\*---------------------------------------------------------------------------*/

#ifndef populationBalanceSystem_H
#define populationBalanceSystem_H

#include "populationBalanceModel.H"
#include "PtrList.H"
#include "IOdictionary.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class populationBalanceSystem Declaration
\*---------------------------------------------------------------------------*/

class populationBalanceSystem
:
    public IOdictionary
{
    // Private Member Data
        
        const fvMesh& mesh_;

        //- names
        const wordList names_;

        //- Region populationBalanceModels
        PtrList<populationBalanceModel> populations_;


public:

    // Constructors

        //- Construct from components
        populationBalanceSystem
        (
            const surfaceScalarField& phi
        );

        //- Disallow default bitwise copy construction
        populationBalanceSystem(const populationBalanceSystem&) = delete;


    //- Destructor
    ~populationBalanceSystem();


    // Member Functions

        //- Return the number of region populationBalanceModels
        label size() const
        {
            return names_.size();
        };

        const wordList& names()
        {
            return names_;
        }
        
        //- Return the phases
        const populationBalanceModel& populations
        (
            const label& i
        ) const
        {
            return populations_[i];
        };

        //- Return the phases
        populationBalanceModel& populations
        (
            const label& i
        )
        {
            return populations_[i];
        };


    // Member Operators

        //- Return the maximum Courant number ensuring moment realizability
        scalar realizableCo() const;

        //- Solve population balance equation
        void  solve();

                //- Solve population balance equation
        const Switch speciesCoupled() const;

        const volScalarField::Internal& SYact() const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
