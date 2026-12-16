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
    Foam::basicMultivariateScalarFieldMomentInversion

Description
    Invert moment a volUnivariateMomentFieldSet using basic quadrature
    inversion.

SourceFiles
    basicMultivariateScalarFieldMomentInversion.C

\*---------------------------------------------------------------------------*/

#ifndef basicMultivariateScalarFieldMomentInversion_H
#define basicMultivariateScalarFieldMomentInversion_H

#include "fieldMomentInversion.H"
#include "multivariateMomentSet.H"
#include "multivariateMomentInversion.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                Class basicMultivariateScalarFieldMomentInversion Declaration
\*---------------------------------------------------------------------------*/

class basicMultivariateScalarFieldMomentInversion
:
    public fieldMomentInversion
{
    // Private data

        //- Minimum value of the abscissa for fixed-point quadrature
        //scalar minKnownAbscissa_;

        //- Maximum value of the abscissa for fixed-point quadrature
        //scalar maxKnownAbscissa_;

        //- Number of fixed quadrature points
        //label nAdditionalQuadraturePoints_;


    // Private Member Functions

        //- Moment inverter
        autoPtr<multivariateMomentInversion> momentInverter_;


public:

    //- Runtime type information
    TypeName("basicMultivariateScalarFieldMomentInversion");


    // Constructors

        //- Construct from dictionary
        basicMultivariateScalarFieldMomentInversion
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const labelListList& momentOrders,
            const labelListList& nodeIndexes,
            const labelList& velocityIndexes,
            const label nSecondaryNodes
        );

        //- Disallow default bitwise copy construct
        basicMultivariateScalarFieldMomentInversion(const basicMultivariateScalarFieldMomentInversion&) = delete;


    //- Destructor
        ~basicMultivariateScalarFieldMomentInversion();


    // Public member Functions

        // Scalar moment inversions

            //- Invert moments in the entire computational domain
            virtual void invert
            (
                const volScalarMomentFieldSet& moments,
                mappedPtrList<volScalarNode>& nodes
            );

            //- Invert moments on boundaries
            virtual void invertBoundaryMoments
            (
                const volScalarMomentFieldSet& moments,
                mappedPtrList<volScalarNode>& nodes
            );

            //- Invert moments in a single cell
            virtual bool invertLocalMoments
            (
                const volScalarMomentFieldSet& moments,
                mappedPtrList<volScalarNode>& nodes,
                const label celli,
                const bool fatalErrorOnFailedRealizabilityTest = true
            );


        // Velocity moment inversions

            //- Invert moments in the entire computational domain
            virtual void invert
            (
                const volVelocityMomentFieldSet& moments,
                mappedPtrList<volVelocityNode>& nodes
            );

            //- Invert moments on boundaries
            virtual void invertBoundaryMoments
            (
                const volVelocityMomentFieldSet& moments,
                mappedPtrList<volVelocityNode>& nodes
            );

            //- Invert moments in a single cell
            virtual bool invertLocalMoments
            (
                const volVelocityMomentFieldSet& moments,
                mappedPtrList<volVelocityNode>& nodes,
                const label celli,
                const bool fatalErrorOnFailedRealizabilityTest = true
            );

        //- Return the smallest accepted value for m0
        scalar smallM0() const;

        //- Return the smallest accepted value for zeta_k
        scalar smallZeta() const;

    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const basicMultivariateScalarFieldMomentInversion&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
