/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2022-2025 OpenFOAM Foundation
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

\*---------------------------------------------------------------------------*/

#include "populationBalanceSystem.H"
#include "Time.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSystem::populationBalanceSystem
(
    const surfaceScalarField& phi
)
:
    IOdictionary
    (
        IOobject
        (
            "populationBalanceProperties",
            phi.time().constant(),
            phi.db(),
            IOobject::MUST_READ_IF_MODIFIED,
            IOobject::NO_WRITE
        )
    ),
    mesh_(phi.mesh()),
    names_(this->lookup("populations")),
    populations_(names_.size())
{

    Info << "populations names : " << names_ << endl ;

    forAll(names_, i)
    {
        populations_.set
        (
            i,
            populationBalanceModel::New
            (
                names_[i],
                this->subDict(names_[i]),
                phi
            )
        );

    }
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::populationBalanceSystem::~populationBalanceSystem()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //



// * * * * * * * * * * * * * * * Member Operators  * * * * * * * * * * * * * //
void Foam::populationBalanceSystem::solve()
{
    forAll(populations_,i)
        populations_[i].solve();
    return ;
}

Foam::scalar Foam::populationBalanceSystem::realizableCo() const
{
    scalar CoNum(GREAT);
    forAll(populations_,i)
        CoNum = min(CoNum, populations_[i].realizableCo());
    return CoNum; 

}

const Switch 
Foam::populationBalanceSystem::speciesCoupled() const 
{
    Switch coupled(false);
    forAll(populations_,i)
       coupled = coupled || populations_[i].speciesCoupled();

    return coupled;
}


const Foam:: volScalarField::Internal& 
Foam::populationBalanceSystem::SYact() const 
{
    // this needs to changed for multiple species coupled populations
    forAll(populations_,i)
        if(populations_[i].speciesCoupled())
            return populations_[i].SYact(); 
    
}



// ************************************************************************* //
