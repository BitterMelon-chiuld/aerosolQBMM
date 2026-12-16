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
    Foam::populationBalanceSubModels::aggregationKernels::harmonicMean

Description
    Full-range Brownian aggregation kernel spanning the free-molecular,
    transition, and continuum regimes, obtained as the harmonic mean of the
    free-molecular and slip-corrected continuum kernels:

    \f[
        K_a = \frac{K_{a,fm} K_{a,c}}{K_{a,fm} + K_{a,c}}
    \f]

    Free-molecular kernel:

    \f[
        K_{a,fm} = \sqrt{\frac{3 \kappa T}{\rho_p}}
                   \, (\xi_i + \xi_j)^2
                   \, \sqrt{\frac{1}{\xi_i^3} + \frac{1}{\xi_j^3}}
    \f]

    Continuum kernel with Cunningham slip correction:

    \f[
        K_{a,c} = \frac{2 \kappa T}{3 \mu} (\xi_i + \xi_j)
                  \left( \frac{A(Kn_i)}{\xi_i} + \frac{A(Kn_j)}{\xi_j} \right)
    \f]

    \f[
        A(Kn) = 1 + Kn [1.257 + 0.4 e^{-1.1/Kn}], \qquad Kn = \frac{2 \lambda}{\xi}
    \f]

    where

    \vartable
        T           |  Absolute temperature [K]
        \kappa      |  Boltzmann's constant [J/K]
        \rho_p      |  Particle density [kg/m^3]
        \mu         |  Gas molecular viscosity [Pa s]
        \lambda     |  Gas mean free path [m]
        \xi_i       |  Abscissa (diameter) of particle i [m]
        Kn_i        |  Knudsen number of particle i
        A(Kn)       |  Cunningham slip correction factor
    \endvartable

    Reference
    \verbatim
        "The log-normal size distribution theory of Brownian aerosol
         coagulation for the entire particle size range: Part I - analytical
         solution using the harmonic mean coagulation kernel"
        S.H. Park, K.W. Lee, E. Otto, H. Fissan
        Journal of Aerosol Science 30(1), 3-16, 1999
    \endverbatim

SourceFiles
    harmonicMean.C

\*---------------------------------------------------------------------------*/

#ifndef harmonicMean_H
#define harmonicMean_H

#include "aggregationKernel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace aggregationKernels
{

/*---------------------------------------------------------------------------*\
                    Class harmonicMean Declaration
\*---------------------------------------------------------------------------*/

class harmonicMean
:
    public aggregationKernel
{
    //- Private data

        //- Continuous phase name
        const word continuousPhase_;

        //- Gas mean free path
        const scalar lambda_;

        //- Temperature field
        const volScalarField& T_;

        //- Gas molecular viscosity field
        const volScalarField& mu_;

        //- Particle density field
        const volScalarField& rhop_;


public:

        //- Runtime type information
        TypeName("harmonicMean");


    // Constructors

        //- Construct from components
        harmonicMean
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~harmonicMean();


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
