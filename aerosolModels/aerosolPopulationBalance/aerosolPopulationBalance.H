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
    Foam::populationBalanceModels::aerosolPopulationBalance

Description
    Solve a univariate population balance equation with the extended quadrature
    method of moments.

SourceFiles
    aerosolPopulationBalance.C

    Units are SI throughout: the weights (m0) are in 1/m^3, matching the
    declared dimensions of the moment fields (m_k has dimensions length^(k-3)),
    and the abscissae are in metres when sizeRef is 1. No /cm^3 <-> /m^3
    conversion is applied anywhere in the source terms or in the vapour
    coupling, so the nucleation, growth and mass-transfer models must all return
    SI rates. (An earlier version of this class claimed /cm^3 and carried a 1e6
    factor in calcSpeciesTransfer; that made the vapour/particle mass coupling
    1e6 times too large. It has been removed.)

    The default size is 1nm.

\*---------------------------------------------------------------------------*/

#ifndef aerosolPopulationBalance_H
#define aerosolPopulationBalance_H

#include "univariatePDFTransportModel.H"
#include "populationBalanceModel.H"

#include "nucleationModel.H"
#include "growthModel.H"
#include "aggregationKernel.H"
#include "breakupKernel.H"
#include "diffusionModel.H"
#include "saturationModel.H"
#include "realizableOdeSolver.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace PDFTransportModels
{
namespace populationBalanceModels
{

/*---------------------------------------------------------------------------*\
                Class aerosolPopulationBalance Declaration
\*---------------------------------------------------------------------------*/

class aerosolPopulationBalance
:
    public univariatePDFTransportModel,
    public populationBalanceModel,
    private realizableOdeSolver<volScalarMoment, volScalarNode>
{
    typedef realizableOdeSolver<volScalarMoment, volScalarNode> odeType;

    // Private dat

        Switch fixedSize_; 

        //- default values for abscissae, 1e-9, the dmin
        const scalar sizeDef_;  

        // minimum aerosol paricle number density, 10 /cm^3
        const scalar minM0_;

        //- Geometric standard deviation of the moment set that
        //  checkCorrectMoments() imposes wherever the moments fall below the
        //  floor. 1.0 reproduces the original strictly monodisperse reset
        //  m_k = minM0*sizeDefault^k, which is exactly degenerate for an n-node
        //  Gauss inversion. A value > 1 seeds a log-normal measure instead,
        //  m_k = minM0*sizeDefault^k*exp(k^2 ln(sigma)^2/2), which is
        //  non-degenerate and is also the natural seed for an extended (EQMOM)
        //  quadrature, whose kernel needs a finite width.
        const scalar seedSigmaG_;
        
        word rhopModel_;
volScalarField rhop_;

        //const uniformDimensionedScalarField  rhop_;
        
        void updateRhop();

        //- Switch indicating the status of the nucleation model
        Switch nucleation_;

        //- Switch indicating the status of the growth model
        Switch growth_;

        //- Switch indicating the status of the aggregation model
        Switch aggregation_;

        //- Switch indicating the status of the breakup model
//        Switch breakup_;

        //- Switch for vapor saturation
        Switch saturation_;

        //- Couple the vapour mass fraction to the local moment ODE
        //  (sub-cycled, mass-consistent). Default false.
        Switch vaporCoupledOde_;

        //- Number of sub-steps used by the vapour-coupled ODE
        label vaporSubSteps_;

        //- Nucleation model
        autoPtr
        <
            populationBalanceSubModels::nucleationModel
        > nucleationModel_;

        //- Growth model function
        autoPtr
        <
            populationBalanceSubModels::growthModel
        > growthModel_;
        autoPtr<volScalarField::Internal> SYgrowth_;
autoPtr<volScalarField::Internal> SYnuc_;
autoPtr<volScalarField::Internal> SYratio_;
        //- Diffusion model
        autoPtr
        <
            populationBalanceSubModels::diffusionModel
        > diffusionModel_;

        
        //- Aggregation kernel model
        autoPtr
        <
            populationBalanceSubModels::aggregationKernel
        > aggregationKernel_;
/*
        //- Breakup kernel model
        autoPtr
        <
            Foam::populationBalanceSubModels::breakupKernel
        > breakupKernel_;
*/
        //- saturationModel
        autoPtr
        <
            saturationModel
        > saturationModel_;

        //- The Sauter-mean diameter of the phase
        volScalarField d_;

        //- Vapor partition pressure
        autoPtr<volScalarField> pv_;

        //- Vapor saturation pressure
        autoPtr<volScalarField> pSat_;

        const scalar shapeFactor_;

    // Private member functions

        //- Sub Models preUpdate
        virtual void subModelsPreUpdate();

        //- Calculate implicit source terms
        virtual tmp<fvScalarMatrix> implicitMomentSource
        (
            const volScalarMoment& moment
        );

        //- Calculate explicit source terms with realizable ODE solver
        virtual void explicitMomentSource();

        //- Vapour-coupled, mass-consistent sub-cycled moment source
        virtual void vaporCoupledMomentSource();

        //- Are moments updated due to sources
        virtual bool solveMomentSources() const;

        //- Is the realizable ode solver used to solve sources
        virtual bool solveMomentOde() const;

        //- Update explicit collison source terms
        virtual void updateCellMomentSource(const label celli);

        //- Calculate source term for moment equation in the specified cell
        virtual scalar cellMomentSource
        (
            const labelList& momentOrder,
            const label celli,
            const scalarQuadratureApproximation& nodes,
            const label environment
        );

        virtual void checkCorrectMoments(); 

        void updateMeanDiameter();

        void calcSpeciesTransfer();

public:

    //- Runtime type information
    TypeName("aerosol");

    // Constructors

        //- Construct from components
        aerosolPopulationBalance
        (
            const word& name,
            const dictionary& dict,
            const surfaceScalarField& phi
        );


    //- Destructor
    virtual ~aerosolPopulationBalance();

    // Member Functions

        //- Return the maximum Courant number ensuring moment realizability
        virtual scalar realizableCo() const;

        //- Return the courant number based on abscissae
        virtual scalar CoNum() const;

        //- Solve population balance equation
        void solve();

        //- Read
        virtual bool readIfModified();

        const volScalarField::Internal& SYact() const
        {
            return SYact_;
        } 
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace populationBalanceModels
} // End namespace univariatePDFTransportModel
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
