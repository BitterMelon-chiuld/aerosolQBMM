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

Class
    Foam::populationBalanceSubModels::aggregationKernels::freeMolecular

Description
    Free-molecular regime Brownian aggregation kernel.

    \f[
        K_a = \sqrt{\frac{3 \kappa T}{\rho_p}}
              \, (\xi_i + \xi_j)^2
              \, \sqrt{\frac{1}{\xi_i^3} + \frac{1}{\xi_j^3}}
    \f]

    where

    \vartable
        T           |  Absolute Temperature [K]
        \kappa      |  Boltzmann's constant [J/K]
        \rho_p      |  Particle density [kg/m^3]
        \xi_i       |  Abscissa (diameter) of particle i [m]
        \xi_j       |  Abscissa (diameter) of particle j [m]
    \endvartable

    Reference
    \verbatim
        "Open-source modelling of aerosol dynamics and computational fluid
         dynamics: Nodal method for nucleation, coagulation, and surface
         growth"
        M. Woo, R.T. Nishida, M.A. Schriefl, M.E.J. Stettler, A.M. Boies
        Computer Physics Communications 261 (2021) 107765
        Eq. (10)
    \endverbatim

SourceFiles
    freeMolecular.C

\*---------------------------------------------------------------------------*/

#ifndef freeMolecular_H
#define freeMolecular_H

#include "aggregationKernel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace aggregationKernels
{

/*---------------------------------------------------------------------------*\
                    Class freeMolecular Declaration
\*---------------------------------------------------------------------------*/

class freeMolecular
:
    public aggregationKernel
{
    //- Private data

        //- Continuous phase name
        const word continuousPhase_;

        //- Temperature field
        const volScalarField& T_;

        //- Particle density field
        const volScalarField& rhop_;


public:

        //- Runtime type information
        TypeName("freeMolecular");


    // Constructors

        //- Construct from components
        freeMolecular
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~freeMolecular();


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
