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

\*---------------------------------------------------------------------------*/

#include "aerosolPopulationBalance.H"
#include "rhoReactionThermo.H"
#include "addToRunTimeSelectionTable.H"
#include  "zeroGradientFvPatchField.H"
#include "uniformDimensionedFields.H"
#include "fvOptions.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace PDFTransportModels
{
namespace populationBalanceModels
{
    defineTypeNameAndDebug(aerosolPopulationBalance, 0);
    addToRunTimeSelectionTable
    (
        populationBalanceModel,
        aerosolPopulationBalance,
        dictionary
    );
}
}
}

namespace
{
    Foam::dimensionedScalar aerosolRhop0
    (
        const Foam::word& name,
        const Foam::dictionary& dict
    )
    {
        if (dict.found("rho." + name))
        {
            return Foam::dimensionedScalar
            (
                "rho." + name,
                Foam::dimDensity,
                dict
            );
        }

        if (dict.found("rhop"))
        {
            return Foam::dimensionedScalar
            (
                "rho." + name,
                Foam::dimDensity,
                Foam::readScalar(dict.lookup("rhop"))
            );
        }

        const Foam::word rhopModel
        (
            dict.lookupOrDefault<Foam::word>
            (
                "rhopModel",
                Foam::word("constant")
            )
        );

        if (rhopModel == "DBP")
        {
            return Foam::dimensionedScalar
            (
                "rho." + name,
                Foam::dimDensity,
                1063.0
            );
        }

        return Foam::dimensionedScalar("rho." + name, Foam::dimDensity, dict);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::PDFTransportModels::populationBalanceModels::aerosolPopulationBalance
::aerosolPopulationBalance
(
    const word& name,
    const dictionary& dict,
    const surfaceScalarField& phi
)
:
    univariatePDFTransportModel(name, dict, phi.mesh(), phi, "RPlus"),
    populationBalanceModel(name, dict, phi),
    odeType(phi.mesh(), dict),
    fixedSize_(dict.lookupOrDefault("fixedSize", false)),
    sizeDef_(readScalar(dict.lookup("sizeDefault"))),
    minM0_(readScalar(dict.lookup("minM0"))),
    // Defaults to 1.0, i.e. the original monodisperse reset.
    seedSigmaG_(dict.lookupOrDefault<scalar>("seedSigmaG", 1.0)),
    rhopModel_(dict.lookupOrDefault<word>("rhopModel", word("constant"))),
    rhop_
    (
        IOobject
        (
            "rho." + name,
            phi.mesh().time().timeName(),
            phi.mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        phi.mesh(),
        aerosolRhop0(name, dict),
        fvPatchFieldBase::zeroGradientType()
    ),
    nucleation_(dict.lookupOrDefault("nucleation", false)),
    growth_(dict.lookupOrDefault("growth", false)),
    aggregation_(dict.lookupOrDefault("aggregation", false)),
//    breakup_(dict.lookupOrDefault("breakup", false)),
    saturation_(dict.lookup("saturation")),
    vaporCoupledOde_(dict.lookupOrDefault("vaporCoupledOde", false)),
    vaporSubSteps_(dict.lookupOrDefault<label>("vaporSubSteps", 100)),
    nucleationModel_(),
    growthModel_(),
    diffusionModel_
    (
        Foam::populationBalanceSubModels::diffusionModel::New
        (
            dict.subDict("diffusionModel")
        )
    ),
    aggregationKernel_(),
//    breakupKernel_(),
    saturationModel_(),
    d_
    (
        IOobject
        (
            "d."+ name,
            phi.mesh().time().timeName(),
            phi.mesh(),                    
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        phi.mesh(),
        dimLength,
        fvPatchFieldBase::zeroGradientType()
    ),
    pv_(),
    pSat_(),
    shapeFactor_(constant::mathematical::pi/6.0)
{
    if
    (
        fixedSize_
     && (nucleation_ || growth_ || aggregation_ || vaporCoupledOde_)
    )
    {
        FatalErrorInFunction
            << "fixedSize currently supports transport only. "
            << "Disable nucleation, growth, aggregation and vaporCoupledOde, "
            << "or use a moment-resolved quadrature."
            << exit(FatalError);
    }

    updateRhop();

    if (saturation_ )
    {

        saturationModel_.reset
        (
            saturationModel::New
            (
                dict.subDict("saturationModel"),
                phi_.mesh()
            )            
        );

        pSat_.reset
        (   
            new volScalarField
            (
                IOobject
                (
                    "pSat." + name ,
                    phi.mesh().time().timeName(),
                    phi.mesh()
//                    ,IOobject::NO_READ,
//                    IOobject::AUTO_WRITE
                ),
                phi.mesh(),
                dimensionedScalar("pSat", dimPressure, scalar(0))
            )
        ); 

        pv_.reset
        (   
            new volScalarField
            (
                IOobject
                (
                    "pv." + name ,
                    phi.mesh().time().timeName(),
                    phi.mesh()
 //                   ,IOobject::NO_READ,
 //                   IOobject::AUTO_WRITE
                ),
                phi.mesh(),
                dimensionedScalar("pv", dimPressure, scalar(0))
            )
        ); 
    }

    if (nucleation_)
    {
        nucleationModel_ =
            Foam::populationBalanceSubModels::nucleationModel::New
            (
                dict.subDict("nucleationModel"),
                phi_.mesh()
            );
    }

    if (growth_)
    {
        growthModel_ =
            Foam::populationBalanceSubModels::growthModel::New
            (
                dict.subDict("growthModel"),
                phi_.mesh()
            );
    }


    if (aggregation_)
    {
        aggregationKernel_ =
            Foam::populationBalanceSubModels::aggregationKernel::New
            (
                dict.subDict("aggregationKernel"),
                phi_.mesh()
            );
    }
/*
    if (breakup_)
    {
        breakupKernel_ =
            Foam::populationBalanceSubModels::breakupKernel::New
            (
                dict.subDict("breakupKernel"),
                phi_.mesh()
            );
    }
*/

    updateMeanDiameter();

    if (this->speciesCoupled())
    {
        if(! growthModel_)
              FatalErrorInFunction 
                << "SpeciesCoupled calculation :  " << this->speciesCoupled() 
                << "Foam::aerosolPopulationBalance, no growth model allocated " 
                << abort(FatalError);


        SYact_.reset
        (
            new volScalarField::Internal
            (
                IOobject
                (
                    "SYact",
                    phi.mesh().time().timeName(),
                    phi.mesh(),
                    IOobject::NO_READ,
          //          IOobject::AUTO_WRITE,
                    IOobject::NO_WRITE,
                    IOobject::REGISTER
                ),
                phi.mesh(),
                dimensionedScalar(dimDensity/dimTime, Zero)        
            )
        );
        
        SYgrowth_.reset
(
    new volScalarField
    (
        IOobject
        (
            "SYgrowth",
            phi.mesh().time().timeName(),
            phi.mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        phi.mesh(),
        dimensionedScalar(dimMass/dimVolume/dimTime, Zero)
    )
);

SYnuc_.reset
(
    new volScalarField
    (
        IOobject
        (
            "SYnuc",
            phi.mesh().time().timeName(),
            phi.mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        phi.mesh(),
        dimensionedScalar(dimMass/dimVolume/dimTime, Zero)
    )
);

SYratio_.reset
(
    new volScalarField
    (
        IOobject
        (
            "SYratio",
            phi.mesh().time().timeName(),
            phi.mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        phi.mesh(),
        dimensionedScalar(dimless, Zero)
    )
);



    }

    if(fixedSize_)
    {
        const    volScalarMomentFieldSet& moments = quadrature_.moments();
        PtrList<volScalarNode>& nodes = quadrature_.nodes();

        dimensionedScalar abscDef(dimLength, sizeDef_/quadrature_.sizeRef());
        PtrList<volScalarField>& absc = nodes[0].primaryAbscissae();
        absc[0] == abscDef; 

        volScalarField& weig = nodes[0].primaryWeight();
        weig = moments[0];

        d_.writeOpt() = IOobject::NO_WRITE;
    }

}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::PDFTransportModels::populationBalanceModels::aerosolPopulationBalance
::~aerosolPopulationBalance()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //


void
Foam::PDFTransportModels::populationBalanceModels::aerosolPopulationBalance
::updateRhop()
{
    if (rhopModel_ == "constant")
    {
        return;
    }

    if (rhopModel_ == "DBP")
    {
        const volScalarField& T(phi_.mesh().lookupObject<volScalarField>("T"));

        forAll(rhop_, cellI)
        {
            // DBP correlation returns g/cm3; convert to kg/m3 for SI.
            rhop_[cellI] =
                max
                (
                    1.0e-12,
                    1000.0
                   *(
                        1.063
                      - 0.000826*(T[cellI] - 273.16)
                    )
                );
        }

        rhop_.correctBoundaryConditions();

        Info<< "rho." << this->name()
            << " DBP min = " << gMin(rhop_)
            << " max = " << gMax(rhop_)
            << " kg/m3" << endl;

        return;
    }

    FatalErrorInFunction
        << "Unknown rhopModel " << rhopModel_ << nl
        << "Valid rhopModel entries are: constant, DBP"
        << abort(FatalError);
}



void
Foam::PDFTransportModels::populationBalanceModels::aerosolPopulationBalance
::subModelsPreUpdate()
{
    if(! steadyFlow()) 
    {
    
        if ( saturation_)
        {
            const auto* thermo
            (
                phi_.mesh().cfindObject<rhoReactionThermo>("thermophysicalProperties")
            );

            const volScalarField& p(phi_.mesh().lookupObject<volScalarField>("p"));
            const volScalarField& T(phi_.mesh().lookupObject<volScalarField>("T"));

            const basicSpecieMixture& composition = thermo->composition();
            const word aerosolSpecie(thermo->get<word>("aerosolVapor"));
            label aerosolVaporID =  composition.species().find(aerosolSpecie);
            const volScalarField& Ya = composition.Y()[aerosolVaporID];
            const dimensionedScalar Wa(dimMass/dimMoles,composition.W(aerosolVaporID));

            volScalarField xv = thermo->W()*Ya/Wa;

            pv_() = p*xv;
            pSat_() = saturationModel_->pSat(T);

            //The realative humidity and vapor pressure information
            Info << "The maximum vapor mole fraction xv = " << max(xv).value() << endl;
            Info << "The minimum vapor mole fraction xv = " << min(xv).value() << endl;

            Info << "The maximum vapor pressure pv = " << max(pv_()).value() << endl;
            Info << "The minimum vapor pressure pv = " << min(pv_()).value() << endl;

            Info << "The maximum saturation pressure pSat = " << max(pSat_()).value() << endl;
            Info << "The minimum saturation pressure pSat = " << min(pSat_()).value() << endl;

            //Info the relative humidity RH
            //volScalarField RH = pv_()/pSat_();
            //Info << "The maximum Relative humidity RH = " << max(RH).value() << endl;
            //Info << "The minimum Relative humidity RH = " << min(RH).value() << endl;
            volScalarField RHWrite
            (
                IOobject
                (
                    "RH",
                    phi_.mesh().time().timeName(),
                    phi_.mesh(),
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                phi_.mesh(),
                dimensionedScalar("RH", dimless, Zero)
            );
            forAll(RHWrite, celli)
            {
                RHWrite[celli] =
                    pv_()[celli]/max(pSat_()[celli], VSMALL);
            }
            RHWrite.correctBoundaryConditions();
            Info << "The maximum Relative humidity RH = "
                 << gMax(RHWrite) << endl;
            Info << "The minimum Relative humidity RH = "
                 << gMin(RHWrite) << endl;
            
            if (phi_.mesh().time().outputTime())
            {
                RHWrite.write();
            }
        
        }

        if (nucleation_)
        {
            nucleationModel_->preUpdate();
        }

        if (growth_)
        {
            growthModel_->preUpdate();
        }

        if (aggregation_)
        {
            aggregationKernel_->preUpdate();
        }
    }
}


Foam::tmp<Foam::fvScalarMatrix>
Foam::PDFTransportModels::populationBalanceModels::aerosolPopulationBalance
::implicitMomentSource
(
    const volScalarMoment& moment
)
{
    return diffusionModel_->momentDiff(moment);
}


void
Foam::PDFTransportModels::populationBalanceModels::aerosolPopulationBalance
::updateCellMomentSource(const label)
{}


Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::aerosolPopulationBalance
::cellMomentSource
(
    const labelList& momentOrder,
    const label celli,
    const scalarQuadratureApproximation& quadrature,
    const label environment
)
{

    scalar source(0);

    if (nucleation_)
    {
        source += 
            nucleationModel_->nucleationSource
            (
                momentOrder[0], 
                celli
            );
    }
    
    if (growth_)
    {
        source +=
            growthModel_->phaseSpaceConvection
            (
                momentOrder,
                celli,
                quadrature
            );
    }

    
    if (aggregation_)
    {
        source +=
            aggregationKernel_->aggregationSource
            (
                momentOrder,
                celli,
                quadrature,
                environment
            );
    }

/*
    if (breakup_)
    {
        source +=
            breakupKernel_->breakupSource
            (
                momentOrder,
                celli,
                quadrature
            );
    }
*/

//    if(celli == 0) 
//        Info << "source celli0 momentOrder: " << momentOrder[0] << tab <<  source << endl ;

    return source;
    
}



Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::aerosolPopulationBalance
::realizableCo() const
{
    return univariatePDFTransportModel::realizableCo();
}


Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::aerosolPopulationBalance
::CoNum() const
{
    return 0.0;
}


bool
Foam::PDFTransportModels::populationBalanceModels::aerosolPopulationBalance
::solveMomentSources() const
{
    if (nucleation_ || growth_ || aggregation_)
    {
        return odeType::solveSources_;
    }

    return false;
}


bool
Foam::PDFTransportModels::populationBalanceModels::aerosolPopulationBalance
::solveMomentOde() const
{
    return odeType::solveOde_;
}


void
Foam::PDFTransportModels::populationBalanceModels::aerosolPopulationBalance
::checkCorrectMoments()
{

    volScalarMomentFieldSet& moments = quadrature_.moments();
    scalar abscDef = sizeDef_/quadrature_.sizeRef();

    // Width of the seeded measure. seedSigmaG = 1 (the default) gives s2 = 0 and
    // reproduces the original strictly monodisperse reset; anything larger
    // seeds the moments of a log-normal distribution with mode abscDef, i.e.
    // m_k = minM0*abscDef^k*exp(k^2*s2/2). That is non-degenerate for the Gauss
    // inversion, and gives an extended (EQMOM) quadrature the finite kernel
    // width it needs.
    const scalar s2 = sqr(log(max(seedSigmaG_, 1.0)));

    // Check for SMALL moments at cell centers
    forAll(moments[0], celli)
    {
        //- Make sure moments are below 0 before checking if they
        //  are SMALL enough to be neglected
        if ( moments[0][celli] < minM0_ || moments[1][celli]/moments[0][celli] < abscDef)
        {
            forAll(moments, mi)
            {
                moments[mi][celli] =
                    minM0_*pow(abscDef, mi)*exp(0.5*sqr(scalar(mi))*s2);
            }
        }
    }

    forAll(moments, mi)
        moments[mi].correctBoundaryConditions();

}


void 
Foam::PDFTransportModels::populationBalanceModels::aerosolPopulationBalance
::updateMeanDiameter()
{

    if(fixedSize_) 
        return; 

    const volScalarMomentFieldSet& moments = quadrature_.moments();
    if (quadrature_.moments().size() >= 4)
        forAll(d_, celli)
            d_[celli] = moments[3][celli]/(moments[2][celli] + SMALL);
    else
        forAll(d_, celli)
            d_[celli] = moments[1][celli]/(moments[0][celli] + SMALL);

    d_ *= quadrature_.sizeRef();        
//    d_.max(sizeDef_);

    d_.correctBoundaryConditions();

    Info<< "Aerosol " << this->name()
            << " NumDensity :  Min  " << min(moments[0]).value()
            << "  Max  " << max(moments[0]).value()
            << endl;

    Info<< "Aerosol " <<  this->name()
            << " Diameter : Min  " << min(d_).value()
            << "  Max  " << max(d_).value()
            << endl;

}

void
Foam::PDFTransportModels::populationBalanceModels::aerosolPopulationBalance
::vaporCoupledMomentSource()
{
    rhoReactionThermo* thermoPtr =
        const_cast<rhoReactionThermo*>
        (
            phi_.mesh().findObject<rhoReactionThermo>
            (
                "thermophysicalProperties"
            )
        );

    if (!thermoPtr)
    {
        explicitMomentSource();
        return;
    }

    rhoReactionThermo& thermo = *thermoPtr;
    basicSpecieMixture& composition = thermo.composition();

    const word aerosolSpecie(thermo.get<word>("aerosolVapor"));
    const label vaporID = composition.species().find(aerosolSpecie);

    if (vaporID < 0)
    {
        explicitMomentSource();
        return;
    }

    volScalarField& Ya = composition.Y()[vaporID];
    const dimensionedScalar Wa(dimMass/dimMoles, composition.W(vaporID));

    const volScalarField& p =
        phi_.mesh().lookupObject<volScalarField>("p");
    const volScalarField& rho =
        phi_.mesh().lookupObject<volScalarField>("rho");

    volScalarMomentFieldSet& moments = quadrature_.moments();
    const label nMoments = moments.size();

    const label nSub = max(vaporSubSteps_, label(1));
    const scalar dt = phi_.mesh().time().deltaTValue()/nSub;
    const scalar massFac = shapeFactor_*pow3(quadrature_.sizeRef());

    List<scalarField> mOld(nMoments);
    forAll(moments, mi)
    {
        mOld[mi].setSize(moments[mi].size());
    }

    for (label sub = 0; sub < nSub; ++sub)
    {
        forAll(moments, mi)
        {
            mOld[mi] = moments[mi].field();
        }

        odeType::solve(quadrature_, 0, dt);

        forAll(Ya, celli)
        {
            const scalar dM3 = moments[3][celli] - mOld[3][celli];
            scalar dm = massFac*rhop_[celli]*dM3;
            const scalar avail = rho[celli]*Ya[celli];

            if (dm > avail && dm > 0)
            {
                const scalar f = avail/dm;

                forAll(moments, mi)
                {
                    moments[mi][celli] =
                        mOld[mi][celli]
                      + f*(moments[mi][celli] - mOld[mi][celli]);
                }

                dm = avail;
            }

            Ya[celli] = max(Ya[celli] - dm/rho[celli], scalar(0));
        }

        const volScalarField xv(thermo.W()*Ya/Wa);
        pv_() = p*xv;
    }
}


void
Foam::PDFTransportModels::populationBalanceModels::aerosolPopulationBalance
::calcSpeciesTransfer()
{


    if(speciesCoupled())
    {
        if (vaporCoupledOde_)
        {
            // The vapour has already been consumed by the local coupled ODE.
            forAll(SYact_(), celli)
            {
                SYact_()[celli] = 0;
                SYgrowth_()[celli] = 0;
                SYnuc_()[celli] = 0;
            }

            return;
        }

        const PtrList<volScalarNode>& nodes = quadrature_.nodes();
        labelList momentOrder(nodes[0].scalarIndexes().size(), 0);
        momentOrder[nodes[0].sizeIndex()] = 3;

        // The stored moments are m_k = sum_i w_i (a_i/sizeRef)^k, so the physical
        // m3 is sizeRef^3 times the stored one. The particle mass source is
        // therefore (pi/6)*rhop*sizeRef^3*d(m3_stored)/dt. With the historical
        // sizeRef = 1 this reduces to the original expression; with sizeRef
        // non-unit the factor is what keeps the vapour/particle coupling
        // dimensionally consistent.
        const scalar sizeRef3(pow3(quadrature_.sizeRef()));

        forAll(d_,celli)
{
    scalar srcFactor =
        shapeFactor_
       *rhop_[celli]
       *sizeRef3;

    scalar growthSource =
        growthModel_->phaseSpaceConvection
        (
            momentOrder,
            celli,
            quadrature_
        );

    scalar nucSource = 0.0;

    if(nucleation_)
    {
        nucSource =
            nucleationModel_->nucleationSource
            (
                3,
                celli
            );
    }

    SYgrowth_()[celli]
        = srcFactor*growthSource;

    SYnuc_()[celli]
        = srcFactor*nucSource;

    SYact_()[celli]
        = SYgrowth_()[celli]
        + SYnuc_()[celli];

    SYratio_()[celli]
=
mag(SYnuc_()[celli])
/
(
    mag(SYgrowth_()[celli])
  + SMALL
);
}

    }

}


void
Foam::PDFTransportModels::populationBalanceModels::aerosolPopulationBalance
::explicitMomentSource()
{
    odeType::solve(quadrature_, 0);
}


void
Foam::PDFTransportModels::populationBalanceModels::aerosolPopulationBalance
::solve()
{

    fv::options& fvOptions(fv::options::New(phi_.mesh()));

    updateRhop();

    // moment advection and diffusion  
    this->momentAdvection_().update();

    // List of moment transport equations
    PtrList<fvScalarMatrix> momentEqns(quadrature_.nMoments());

    // Solve moment transport equations
    forAll(quadrature_.moments(), mEqni)
    {
        
        if(fixedSize_ && mEqni > 0) continue;

        volScalarMoment& m = quadrature_.moments()[mEqni];

        fvScalarMatrix mEqn
        (
            fvm::ddt(m)
            + momentAdvection_().divMoments()[mEqni]
            ==
            implicitMomentSource(m)
            + fvOptions(m)
        );

        if(! (diffusionModel_->type() == "none"))
            mEqn.relax();

        mEqn.solve();

        m.correctBoundaryConditions();
    }

    if(! fixedSize_)
    {

        this->checkCorrectMoments();

        quadrature_.updateQuadrature();
        
        this->subModelsPreUpdate();        

        if (solveMomentSources())
        {
            if (vaporCoupledOde_)
            {
                this->vaporCoupledMomentSource();
            }
            else
            {
                this->explicitMomentSource();
            }
        }

        updateMeanDiameter();

        calcSpeciesTransfer();

    }
    else
    {

        PtrList<volScalarNode>& nodes = quadrature_.nodes();
        nodes[0].primaryWeight() = quadrature_.moments()[0];
    
    }


}


bool 
Foam::PDFTransportModels::populationBalanceModels::aerosolPopulationBalance
::readIfModified()
{
    odeType::read
    (
        populationBalanceProperties_
    );
    
    return true;
}


// ************************************************************************* //
