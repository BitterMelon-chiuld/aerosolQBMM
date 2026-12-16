/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2014-2018 by Alberto Passalacqua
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

#include "aerosolTransportUnivariateAdvection.H"
#include "addToRunTimeSelectionTable.H"
#include "wallFvPatch.H"
#include "volFields.H"
//#include "IOdictionary.H"
#include "turbulentTransportModel.H"
#include "turbulentFluidThermoModel.H"
#include "rhoThermo.H"
#include "fixedValueFvPatchFields.H" 
#include "gaussConvectionScheme.H"
#include "upwind.H"
#include "surfaceInterpolate.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace univariateAdvection
{
    defineTypeNameAndDebug(aerosolTransport, 0);

    addToRunTimeSelectionTable
    (
        univariateMomentAdvection,
        aerosolTransport,
        dictionary
    );

    const Enum<aerosolTransport::dragModel> aerosolTransport::dragModelNames
    ({
        { aerosolTransport::dragModel::none,            "none"            },
        { aerosolTransport::dragModel::SchillerNaumann, "SchillerNaumann" }
    });

}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::univariateAdvection::aerosolTransport::aerosolTransport
(
    const dictionary& dict,
    const scalarQuadratureApproximation& quadrature,
    const surfaceScalarField& phi,
    const word& support
)
:
    univariateMomentAdvection(dict, quadrature, phi, support),
    quadrature_(quadrature),
    nodes_(),
    nodesNei_(),
    nodesOwn_(),
    momentFieldInverter_(),
    nei_
    (
        IOobject
        (
            "nei"+quadrature.name(),
            moments_[0].mesh().time().timeName(),
            moments_[0].mesh()
        ),
        moments_[0].mesh(),
        dimensionedScalar("nei", dimless, -1.0)
    ),
    own_
    (
        IOobject
        (
            "own"+quadrature.name(),
            moments_[0].mesh().time().timeName(),
            moments_[0].mesh()
        ),
        moments_[0].mesh(),
        dimensionedScalar("own", dimless, 1.0)
    ),
    Uc_(phi.mesh().lookupObject<volVectorField>("U")),
    g_(phi.mesh().time().lookupObject<meshObjects::gravity>("g")),
    mu_(phi.mesh().lookupObject<volScalarField>("thermo:mu")),
    T_(phi.mesh().lookupObject<volScalarField>("T")),
    rho_( phi.mesh().lookupObject<volScalarField>("rho") ),
    nInternalVars_(dict.lookupOrDefault("nInternalVars", 1)),
    Cunningham_(dict.lookupOrDefault("Cunningham",true)),
    maxSlipAbscissa_(dict.lookupOrDefault("maxSlipAbscissa", scalar(GREAT))),
    dragModel_(dragModelNames.getOrDefault("dragCorrection", dict, dragModel::none)),
    dragMaxIter_(dict.lookupOrDefault<label>("dragMaxIter", 50)),
    dragTol_(dict.lookupOrDefault<scalar>("dragTol", 1e-8)),
    inletUnFromCarrier_(dict.lookupOrDefault<Switch>("inletUnFromCarrier", true)),
    wallSlipFlux_(dict.lookupOrDefault<Switch>("wallSlipFlux", false)),
    wallSlipExtrapolate_(dict.lookupOrDefault<Switch>("wallSlipExtrapolate", false)),
    wallDriftEquilibrium_(dict.lookupOrDefault<Switch>("wallDriftEquilibrium", false)),
    wallAbsorption_(dict.lookupOrDefault<Switch>("wallAbsorption", true)),
    wallDepositionVelocity_(dict.lookupOrDefault<scalar>("wallDepositionVelocity", -1.0)),
    materialDerivativeSlip_(dict.lookupOrDefault<Switch>("materialDerivativeSlip", false)),
    driftTransport_(dict.lookupOrDefault<Switch>("driftTransport", false)),
    driftTransportFull_(dict.lookupOrDefault<Switch>("driftTransportFull", false)),
    driftTransportParticle_(dict.lookupOrDefault<Switch>("driftTransportParticle", false)),
    inertialDrift_(dict.lookupOrDefault<Switch>("inertialDrift", true)),
    nodeInterpolation_(dict.lookupOrDefault<string>("nodeInterpolation", "upwind")),
    lambda_(),
    SaffmanLift_(dict.lookup("SaffmanLift")),
    thermophoresis_(dict.lookup("thermophoresis")),
    thermophoresisCoeff_(dict.lookupOrDefault<scalar>("thermophoresisCoeff", 0.55)),
    StokesEinstein_(dict.lookup("StokesEinstein")),
    stokesEinsteinDiameter_(dict.lookupOrDefault<scalar>("StokesEinsteinDiameter", -1.0))
{

    if(nInternalVars_ == 1)
    {
        if (nMoments_ % 2 == 0)
        {
            nNodes_ = nMoments_/2;
        }
        else
        {
            nNodes_ = (nMoments_ - 1)/2 + 1;
        }
    }
    else if (nInternalVars_ == 2)
    {
        nNodes_ = quadrature.nodeIndexes().size();
    }


    const Map<label> map = quadrature.nodes().map();

    nodes_ = autoPtr<mappedPtrList<volScalarNode>>
    (
        new mappedPtrList<volScalarNode>(nNodes_, map)
    );

    nodesNei_ = autoPtr<mappedPtrList<surfaceScalarNode>>
    (
        new mappedPtrList<surfaceScalarNode>(nNodes_, map)
    );

    nodesOwn_ = autoPtr<mappedPtrList<surfaceScalarNode>>
    (
        new mappedPtrList<surfaceScalarNode>(nNodes_, map)
    );

    Un_ = autoPtr<PtrList<volVectorField>>
    (
        new PtrList<volVectorField>(nNodes_)
    );

    Vdrift_ = autoPtr<PtrList<volVectorField>>
    (
        new PtrList<volVectorField>(nNodes_)
    );

    Dn_ = autoPtr<PtrList<volScalarField>>
    (
        new PtrList<volScalarField>(nNodes_)
    );


    mappedPtrList<volScalarNode>& nodes = nodes_();
    mappedPtrList<surfaceScalarNode>& nodesNei = nodesNei_();
    mappedPtrList<surfaceScalarNode>& nodesOwn = nodesOwn_();


    PtrList<dimensionSet> abscissaDimensions(nInternalVars_);

    if(nInternalVars_ == 1)
    {
        abscissaDimensions.set
        (
            0,
            new dimensionSet(moments_(1).dimensions()/moments_(0).dimensions()) //dp dimension
        );
    }

    if(nInternalVars_ == 2)
    {
        abscissaDimensions.set
        (
            0,
            new dimensionSet(moments_(1).dimensions()/moments_(0).dimensions())
        ); //dp dimension

        abscissaDimensions.set
        (
            1,
            new dimensionSet(0, 0, 0, 0, 0, 0, 0) // charge number 
        );
    }

    // Populating nodes and interpolated nodes
    forAll(nodes, nodei)
    {
        nodes.set
        (
            nodei,
            new volScalarNode
            (
                "nodeAdvection"+Foam::name(nodei)+quadrature.name(),
                name_,
                moments_(0).mesh(),
                moments_(0).dimensions(),
                abscissaDimensions,
                quadrature.sizeRef()
            )
        );

        nodesNei.set
        (
            nodei,
            new surfaceScalarNode
            (
                "node" + Foam::name(nodei) +quadrature.name()+ "Nei",
                name_,
                moments_(0).mesh(),
                moments_(0).dimensions(),
                abscissaDimensions,
                quadrature.sizeRef()
            )
        );

        nodesOwn.set
        (
            nodei,
            new surfaceScalarNode
            (
                "node" + Foam::name(nodei)+quadrature.name() + "Own",
                name_,
                moments_(0).mesh(),
                moments_(0).dimensions(),
                abscissaDimensions,
                quadrature.sizeRef()
            )
        );

        Un_().set
        (
            nodei,
            new volVectorField
            (
                IOobject
                (
                    "Un."  + Foam::name(nodei) + "."+ quadrature.name(),
                    moments_(0).mesh().time().timeName(),
                    moments_(0).mesh(),
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                moments_(0).mesh(),
                dimensionedVector(dimVelocity, vector::zero),
                fvPatchFieldBase::zeroGradientType()
            )
        );

        const fvMesh& vMesh = moments_(0).mesh();

        wordList vBcTypes(vMesh.boundary().size(), "zeroGradient");

        forAll(vMesh.boundary(), patchi)
        {
            if (vMesh.boundary()[patchi].name() == "inlet")
            {
                vBcTypes[patchi] = "fixedValue";
            }
            else if (wallDriftEquilibrium_
                     && isA<wallFvPatch>(vMesh.boundary()[patchi]))
            {
                vBcTypes[patchi] = "fixedValue";
            }
        }

        Vdrift_().set
        (
            nodei,
            new volVectorField
            (
                IOobject
                (
                    "V."  + Foam::name(nodei) + "."+ quadrature.name(),
                    vMesh.time().timeName(),
                    vMesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                vMesh,
                dimensionedVector(dimVelocity, vector::zero),
                vBcTypes
            )
        );

    }

    momentFieldInverter_.reset
    (
        new basicFieldMomentInversion
        (
            quadrature.subDict("momentAdvection"),
            moments_[0].mesh(),
            quadrature.momentOrders(),
            quadrature.nodeIndexes(),
            nodes_()[0].velocityIndexes(),
            0
        )
    );

    //debug
    const labelListList& nodeIndexes = quadrature.nodeIndexes();

    Info << "=== nodeIndexes debug ===" << endl;

    forAll(nodeIndexes, i)
    {
        Info << "node " << i << " → (";
        forAll(nodeIndexes[i], d)
        {
            Info << nodeIndexes[i][d] << " ";
        }
        Info << ")" << endl;
    }

    Info << "=========================" << endl;
    //debug


    if(Cunningham_)
    {
        lambda_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    "lambda."+quadrature.name(),
                    phi.mesh().time().timeName(),
                    phi.mesh()
 //                   ,IOobject::NO_READ,
 //                   IOobject::AUTO_WRITE
                ),
                phi.mesh(),
                dimensionedScalar(dimLength, Zero)
            )
        );
    }


    if (StokesEinstein_)
    {
        forAll(Dn_(), nodei)
        {
            Dn_().set
            (
                nodei,
                new volScalarField
                (
                    IOobject
                    (
                        "Dn." + Foam::name(nodei) + "."+ quadrature.name(),
                        moments_(0).mesh().time().timeName(),
                        moments_(0).mesh(),
                        IOobject::NO_READ,
                       // IOobject::NO_WRITE
                        IOobject::AUTO_WRITE
                    ),
                    moments_(0).mesh(),
                    dimensionedScalar(dimViscosity, 0.0),
                    fvPatchFieldBase::zeroGradientType()
                )
            );
        }   
    }
    


}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::univariateAdvection::aerosolTransport::~aerosolTransport()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::univariateAdvection::aerosolTransport::calculate()
{

    const PtrList<volScalarNode>& nodes = nodes_();

    const fvPatchList& patches = moments_[0].mesh().boundary();
    const scalar& pi = constant::mathematical::pi;
    const volScalarField& rhop_ 
        (moments_[0].mesh().lookupObject<volScalarField>("rho." + name_));
    const label& sizeIndex = nodes[0].sizeIndex();

    tmp<volScalarField> kappaPtr;
    
    if (Cunningham_ || thermophoresis_)
    {
        const auto* thermoPtr(moments_(0).mesh().cfindObject<rhoThermo>("thermophysicalProperties"));
        
        if(thermophoresis_) kappaPtr = thermoPtr->kappa();

        if(Cunningham_)
        {
            volScalarField  mg(0.001/constant::physicoChemical::NA*thermoPtr->W());
            const volScalarField& p(phi_.mesh().lookupObject<volScalarField>("p"));
            lambda_() = sqrt(8.0*constant::physicoChemical::k/constant::mathematical::pi/mg*T_)*(4.0/5.0*mu_/p);
            lambda_().correctBoundaryConditions();
        }
    }

    forAll(nodes, nodeI)
    {

        volScalarField dp(nodes[nodeI].d(nodes[nodeI].primaryAbscissae()[sizeIndex]));

        //dp.max(VSMALL);

        dp = max(dp, dimensionedScalar("dpMin", dp.dimensions(), 1e-9)); //limit the dp in 1e-9m

        // Optional upper cap (momentAdvection entry maxSlipAbscissa, default
        // GREAT = no cap). A degenerate moment inversion can return an
        // unphysically large abscissa; since the slip velocity scales with
        // d^2, leaving it uncapped collapses the aerosol Courant number and
        // with it deltaT.
        if (maxSlipAbscissa_ < GREAT)
        {
            dp = min
            (
                dp,
                dimensionedScalar("dpMax", dp.dimensions(), maxSlipAbscissa_)
            );
        }

        //debug
        Info << "node " << nodeI 
            << " dp min/max: " << min(dp) << " " << max(dp) << endl;
        //debug
        
        // Stokes slip velocity (rhop-rho)/18 d^2/mu (g - DU/Dt).
        // The default keeps the historical U.grad(U) form; the optional
        // materialDerivativeSlip switch uses the full material derivative,
        // which remains finite at a no-slip wall.
        const volVectorField acceleration
        (
            materialDerivativeSlip_
          ? volVectorField(fvc::ddt(Uc_) + fvc::div(phi_, Uc_))
          : volVectorField(Uc_ & fvc::grad(Uc_))
        );
        const volVectorField Vstokes
        (
            (rhop_ - rho_)/18.0*sqr(dp)/mu_*(g_ - acceleration)
        );

        volVectorField Vslip(Vstokes);

        if (dragModel_ == dragModel::SchillerNaumann)
        {
            // Schiller & Naumann (1935) finite-Reynolds drag correction
            // f = 1 + 0.15 Re^0.687 with Re = rho d |Vslip| / mu. Re depends on
            // Vslip itself, so Vslip = Vstokes/f(Vslip) is solved here with a
            // fixed-point iteration. The map is a contraction for the whole
            // physically relevant range (|h'| < 1), so it converges
            // geometrically; the tolerance is on the relative change of Vslip.
            // Re = 0 gives f = 1, i.e. the plain Stokes result.
            const dimensionedScalar Vsmall("Vsmall", dimVelocity, VSMALL);

            for (label iter = 0; iter < dragMaxIter_; iter++)
            {
                const volScalarField Re(rho_*dp*mag(Vslip)/mu_);

                volVectorField Vnew(Vstokes/(1.0 + 0.15*pow(Re, 0.687)));

                volScalarField relErr
                (
                    mag(Vnew - Vslip)/max(mag(Vslip), Vsmall)
                );

                const scalar err = gMax(relErr);

                Vslip = Vnew;

                if (err < dragTol_) break;
            }
        }

        if(SaffmanLift_)
        {
            // 计算涡量，涡量也与流场的旋转有关，是升力方向确定的重要参考
            volVectorField vorticity(fvc::curl(Uc_));
            // 剪切率标量 gamma
            volScalarField gamma(sqrt(2.0)*mag(symm(fvc::grad(Uc_))));

            // 首先确定升力方向：涡量与滑移速度的叉积
            volVectorField liftDirection = vorticity ^ Vslip;
            // 对方向进行归一化
            liftDirection /= (mag(liftDirection) + dimensionedScalar("vsSmall", liftDirection.dimensions(), VSMALL));

            // 计算Saffman升力系数
            volScalarField SaffmanCoeff(1.615 * rho_ * sqrt(mu_/rho_) * sqr(dp) * 0.343); // 假设K=0.343

            volScalarField liftMagnitude(SaffmanCoeff * mag(Vslip) * sqrt(gamma));

            // 得到升力矢量
            volVectorField Fs(liftMagnitude * liftDirection);

            // 使用斯托克斯曳力公式进行转换：F_drag = 3 * pi * mu * dp * V
            volVectorField VLift( Fs / (3.0 * constant::mathematical::pi * mu_ * dp));
            
            Vslip += VLift;
        }

        if(thermophoresis_)
        {
            // v_th = -K nu grad(T)/T  (K ~ 0.55).  mu/rho gives nu, so the
            // expression is dimensionally a velocity (the previous
            // kappa/(rho*T)*grad(T) was not).
            Vslip -= thermophoresisCoeff_*mu_/(rho_*T_)*fvc::grad(T_);
        }

        if(Cunningham_)
        {
            volScalarField Kn(2.0*lambda_()/dp);
            Vslip *= (1.0 + Kn*(1.257 + 0.4*exp(-1.1/Kn)));
        }

        if (!inertialDrift_)
        {
            // Passive-scalar limit: the aerosol follows the carrier exactly.
            Vslip *= 0.0;
        }

        if (driftTransport_ && inertialDrift_)
        {
            // First-order equilibrium-Eulerian closure: solve the drift
            // velocity transport equation (the same form as AeroSolved's
            // fullStokes model)
            //   dV/dt + div(phi,V) = -(f/tau) V + (G - DU/Dt)
            // and use it instead of the algebraic V = tau*(g - DU/Dt).
            if (SaffmanLift_ || thermophoresis_)
            {
                FatalErrorInFunction
                    << "driftTransport cannot be combined with SaffmanLift "
                    << "or thermophoresis" << exit(FatalError);
            }

            volVectorField& V = Vdrift_()[nodeI];

            volScalarField tau
            (
                IOobject
                (
                    "tau." + Foam::name(nodeI),
                    moments_[0].mesh().time().timeName(),
                    moments_[0].mesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                sqr(dp)*rhop_/(18.0*mu_)
            );

            if (Cunningham_)
            {
                const volScalarField Kn(2.0*lambda_()/dp);
                tau *= (1.0 + Kn*(1.257 + 0.4*exp(-1.1/Kn)));
            }

            volScalarField f
            (
                IOobject
                (
                    "fDrag." + Foam::name(nodeI),
                    moments_[0].mesh().time().timeName(),
                    moments_[0].mesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                moments_[0].mesh(),
                dimensionedScalar("one", dimless, 1.0)
            );

            if (dragModel_ == dragModel::SchillerNaumann)
            {
                const dimensionedScalar fSmall("fSmall", dimless, SMALL);

                for (label iter = 0; iter < dragMaxIter_; iter++)
                {
                    const volScalarField Re(rho_*dp*mag(V)/mu_);
                    volScalarField fNew(1.0 + 0.15*pow(Re, 0.687));

                    const volScalarField relErr
                    (
                        mag(fNew - f)/max(fNew, fSmall)
                    );

                    const scalar err = gMax(relErr);

                    f = fNew;

                    if (err < dragTol_) break;
                }
            }

            const volVectorField G((rhop_ - rho_)/rhop_*g_);

            // The historical form uses the carrier flux phi_ in both terms.
            // driftTransportFull uses the particle flux phi_p = phi_ + flux(V)
            // in both terms.  driftTransportParticle is the correct near-wall
            // form: Du/Dt stays on the carrier path while V is convected on
            // the particle path.  V is lagged by one iteration.
            surfaceScalarField phiP(phi_);
            if (driftTransportParticle_)
            {
                phiP += fvc::flux(V);
            }

            surfaceScalarField phiConv(phi_);
            if (driftTransportFull_)
            {
                phiConv += fvc::flux(V);
            }

            const volVectorField DUdt
            (
                driftTransportFull_
              ? volVectorField(fvc::ddt(Uc_) + fvc::div(phiConv, Uc_))
              : volVectorField(fvc::ddt(Uc_) + fvc::div(phi_, Uc_))
            );
            const volScalarField dragRate(f/tau);

            const surfaceScalarField& phiAdv
            (
                driftTransportParticle_ ? phiP : phiConv
            );

            fvVectorMatrix VEqn
            (
                fvm::ddt(V)
              + fv::gaussConvectionScheme<vector>
                (
                    moments_[0].mesh(),
                    phiAdv,
                    upwind<vector>(moments_[0].mesh(), phiAdv)
                ).fvmDiv(phiAdv, V)
             ==
                G - DUdt - fvm::Sp(dragRate, V)
            );

            if (wallDriftEquilibrium_)
            {
                forAll(patches, patchi)
                {
                    if (isA<wallFvPatch>(patches[patchi]))
                    {
                        vectorField& Vp = V.boundaryFieldRef()[patchi];
                        const vectorField n(patches[patchi].nf());
                        const vectorField VslipInt
                        (
                            Vslip.boundaryField()[patchi].patchInternalField()
                        );
                        Vp = max(VslipInt & n, scalar(0))*n;
                    }
                }
            }

            VEqn.relax();
            VEqn.solve("U");
            V.correctBoundaryConditions();

            Vslip = V;
        }
        
        Un_()[nodeI] = Uc_ + Vslip;
        Un_()[nodeI].correctBoundaryConditions();

        forAll(patches, patchi)
        {
            const fvPatch& currPatch = patches[patchi];

            if (isA<wallFvPatch> ( currPatch ) )
            {
                
                const vectorField& Sfbf = currPatch.Sf();
                vectorField& Ubd(Un_()[nodeI].boundaryFieldRef()[patchi]);

                if (!wallAbsorption_)
                {
                    // Zero mass flux through the wall.  Without this branch
                    // the cell-centre extrapolation absorbs particles even
                    // when wall deposition is meant to be disabled, and the
                    // resulting wall concentration layer grows as the first
                    // cell is refined.
                    Ubd = vector::zero;
                }
                else if (wallDepositionVelocity_ > 0.0)
                {
                    // Grid-independent deposition velocity: F_wall =
                    // v_dep*M_cell, with v_dep supplied by the user.  This
                    // avoids the cell-centre velocity tending to zero as the
                    // first cell is refined.
                    forAll(Sfbf, pFacei)
                    {
                        const vector n(Sfbf[pFacei]/mag(Sfbf[pFacei]));
                        Ubd[pFacei] = wallDepositionVelocity_*n;
                    }
                }
                else if (wallSlipExtrapolate_)
                {
                    // Two-point linear extrapolation of the slip velocity to
                    // the wall face along the wall normal.  The wall value is
                    // Vwall = V1 + (V1 - V2)*dn1/(dn2 - dn1), with V1 the
                    // wall-adjacent cell and V2 its neighbour on the opposite
                    // side of the wall normal.  The carrier velocity vanishes
                    // at the no-slip wall, so the wall particle velocity is
                    // this extrapolated slip velocity.
                    const fvMesh& mesh = moments_[0].mesh();
                    const labelListList& cellCells = mesh.cellCells();
                    const volVectorField& cellC = mesh.C();
                    const labelUList& faceCells = currPatch.faceCells();
                    const vectorField& Cf = currPatch.Cf();
                    const vectorField VslipInt
                    (
                        Vslip.boundaryField()[patchi].patchInternalField()
                    );

                    forAll(Sfbf, pFacei)
                    {
                        const vector n(Sfbf[pFacei]/mag(Sfbf[pFacei]));
                        const label c1 = faceCells[pFacei];
                        const scalar dn1((Cf[pFacei] - cellC[c1]) & n);

                        label c2 = -1;
                        scalar dn2 = -GREAT;
                        for (const label cj : cellCells[c1])
                        {
                            const scalar dnj((Cf[pFacei] - cellC[cj]) & n);
                            if (dnj > dn1 + SMALL && dnj > dn2)
                            {
                                dn2 = dnj;
                                c2 = cj;
                            }
                        }

                        vector Vwall(VslipInt[pFacei]);
                        if (c2 >= 0 && dn2 > -GREAT)
                        {
                            Vwall +=
                                (VslipInt[pFacei] - Vslip[c2])
                              * dn1/(dn2 - dn1);
                        }

                        const scalar un(Vwall & n);
                        Ubd[pFacei] = (un > 0.0) ? un*n : vector::zero;
                    }
                }
                else if (wallSlipFlux_)
                {
                    // At a no-slip wall the carrier is at rest, so the particle
                    // velocity at the wall is the slip velocity.  Keeping only
                    // its normal component removes the cell-centre carrier
                    // normal component (a discretisation error) from the
                    // deposition flux.
                    const vectorField VslipInt
                    (
                        Vslip.boundaryField()[patchi].patchInternalField()
                    );

                    forAll(Sfbf, pFacei)
                    {
                        const vector n(Sfbf[pFacei]/mag(Sfbf[pFacei]));
                        const scalar un(VslipInt[pFacei] & n);

                        Ubd[pFacei] = (un > 0.0) ? un*n : vector::zero;
                    }
                }
                else
                {
                    const vectorField Uinternal
                    (
                        Un_()[nodeI].boundaryField()[patchi].patchInternalField()
                    );

                    forAll(Sfbf,pFacei)
                    {
                        if( (Sfbf[pFacei] & Uinternal[pFacei]) >  0.0 )
                        {
                            Ubd[pFacei] =  Uinternal[pFacei]; 
                        }
                        else
                        {
                            Ubd[pFacei] = vector::zero;
                        }
                    }
                }

            }
            else if (inletUnFromCarrier_ && currPatch.name() == "inlet")
            {
                // Particles enter with the carrier.  Leaving the inlet at
                // zeroGradient makes the inlet number flux depend on the
                // near-wall cell size (the face value is extrapolated from
                // the owner cell), which contaminates eta when the mesh is
                // refined.
                const fvPatchField<vector>& Up = Uc_.boundaryField()[patchi];
                vectorField& Ubd = Un_()[nodeI].boundaryFieldRef()[patchi];

                forAll(Ubd, pFacei)
                {
                    Ubd[pFacei] = Up[pFacei];
                }
            }
        }  
        

        if(StokesEinstein_)
        {
            if (stokesEinsteinDiameter_ > 0.0)
            {
                Dn_()[nodeI] =
                    constant::physicoChemical::k/3.0/pi*T_/mu_
                   /dimensionedScalar
                    (
                        "stokesEinsteinDiameter",
                        dimLength,
                        stokesEinsteinDiameter_
                    );
            }
            else
            {
                Dn_()[nodeI] = constant::physicoChemical::k/3.0/pi*T_/mu_/dp;
            }

            //debug
            Info << "node " << nodeI 
            << " D min/max: " << min(Dn_()[nodeI]) << " " << max(Dn_()[nodeI]) << endl;
        }

    }

}


void Foam::univariateAdvection::aerosolTransport::interpolateNodes()
{

    const PtrList<volScalarNode>& nodes = nodes_();
    PtrList<surfaceScalarNode>& nodesNei = nodesNei_();
    PtrList<surfaceScalarNode>& nodesOwn = nodesOwn_();

    IStringStream weightOwnLimiter(nodeInterpolation_);
    IStringStream abscissaOwnLimiter(nodeInterpolation_);

    tmp<surfaceInterpolationScheme<scalar>> weightOwnScheme
    (
        fvc::scheme<scalar>(own_, weightOwnLimiter)
    );

    tmp<surfaceInterpolationScheme<scalar>> abscissaOwnScheme
    (
        fvc::scheme<scalar>(own_, abscissaOwnLimiter)
    );

    IStringStream weightNeiLimiter(nodeInterpolation_);
    IStringStream abscissaNeiLimiter(nodeInterpolation_);

    tmp<surfaceInterpolationScheme<scalar>> weightNeiScheme
    (
        fvc::scheme<scalar>(nei_, weightNeiLimiter)
    );

    tmp<surfaceInterpolationScheme<scalar>> abscissaNeiScheme
    (
        fvc::scheme<scalar>(nei_, abscissaNeiLimiter)
    );

    forAll(nodes, rNodei)
    {
        const volScalarNode& node(nodes[rNodei]);
        surfaceScalarNode& nodeNei(nodesNei[rNodei]);
        surfaceScalarNode& nodeOwn(nodesOwn[rNodei]);

        nodeOwn.primaryWeight() =
            weightOwnScheme().interpolate(node.primaryWeight());

        nodeNei.primaryWeight() =
            weightNeiScheme().interpolate(node.primaryWeight());

        forAll(node.primaryAbscissae(), cmpt)
        {
            nodeOwn.primaryAbscissae()[cmpt] =
                abscissaOwnScheme().interpolate
                (
                    node.primaryAbscissae()[cmpt]
                );
                
            nodeNei.primaryAbscissae()[cmpt] =
                abscissaNeiScheme().interpolate
                (
                    node.primaryAbscissae()[cmpt]
                );
        }
    }
    
}

Foam::scalar
Foam::univariateAdvection::aerosolTransport::realizableCo() const
{
    const fvMesh& mesh = own_.mesh();
    surfaceVectorField Sf(mesh.Sf());

    scalar CoNum = 0.0;

    forAll(Un_(), nodei)
    {

        surfaceScalarField phiUn("phiUn", fvc::flux(Un_()[nodei]));

        scalarField sumPhi(fvc::surfaceSum(mag(phiUn))().internalField());

        CoNum = max(CoNum, 0.5*gMax(sumPhi/mesh.V().field())*mesh.time().deltaTValue());

    }

    return CoNum;

}

void Foam::univariateAdvection::aerosolTransport::update()
{
    momentFieldInverter_().invert(moments_, nodes_());
    
    calculate();

    interpolateNodes();    

    const fvMesh& mesh = moments_[0].mesh();

    IStringStream fluxScheme("upwind");

    PtrList<surfaceScalarNode>& nodesNei = nodesNei_();
    PtrList<surfaceScalarNode>& nodesOwn = nodesOwn_();

    forAll(divMoments_, divi)
    {
        divMoments_[divi] == 
            dimensionedScalar
            (
                "zero", moments_[divi].dimensions()/dimTime, 0
            );
    }

    const labelListList& momentOrders = quadrature_.momentOrders();

    // Calculate diffusion fluxes
    if (StokesEinstein_)
    {

        const fvPatchList& patches = mesh.boundary();
        tmp<surfaceScalarField> tFaceDelta = mesh.magSf()*mesh.nonOrthDeltaCoeffs(); 
        const surfaceScalarField& faceDelta = tFaceDelta.ref();
        const PtrList<volScalarNode>& nodes = nodes_();


        for (label nodei = 0; nodei < nNodes_; nodei++)
        {

            surfaceScalarField Dnf
            (
                fvc::interpolate(Dn_()[nodei])
            );

            if (nInternalVars_ == 1)
            {
                forAll(divMoments_, divi)
                {
                    // Calculate size moment flux
                    surfaceScalarField fluxUn
                    (
                        (nodesOwn[nodei].primaryWeight()
                       *pow
                        (
                            nodesOwn[nodei].primaryAbscissae()[0],
                            divi
                        )
                      - nodesNei[nodei].primaryWeight()
                       *pow
                        (
                            nodesNei[nodei].primaryAbscissae()[0],
                            divi
                        ))*Dnf*faceDelta
                    );
                    const volScalarNode& node(nodes[nodei]);

                    forAll(patches, patchi)
                    {
                        if (patches[patchi].coupled())
                        {
                            continue;
                        }
                        const fvPatchScalarField& m0p = moments_[0].boundaryField()[patchi];
                        if (isA<fixedValueFvPatchField<scalar>>(m0p)
                         && isA<wallFvPatch>(patches[patchi]))
                        {
                            const fvPatch& currPatch = patches[patchi];
                            const fvPatchScalarField& Dnp = Dn_()[nodei].boundaryField()[patchi];

                            const fvPatchScalarField& weiPatch 
                                = node.primaryWeight().boundaryField()[patchi];
                            const fvPatchScalarField& absPatch 
                                = node.primaryAbscissae()[0].boundaryField()[patchi];
                        
                            scalarField absPatchInternal(absPatch.patchInternalField());

                            fluxUn.boundaryFieldRef()[patchi] 
                                = -Dnp*weiPatch.snGrad()
                                *pow
                                (
                                    absPatchInternal,
                                    divi
                                )
                                *currPatch.magSf();
                        }
                        else
                        {
                            fluxUn.boundaryFieldRef()[patchi] = 0;
                        }
                        
                    }

                    divMoments_[divi] += fvc::surfaceIntegrate(fluxUn);
                }
            }

            if (nInternalVars_ == 2)
            {
                forAll(divMoments_, divi)
                {
                    const labelList& mOrder = momentOrders[divi];
                    
                    surfaceScalarField absProductNei = nodesNei[nodei].primaryWeight();
                    surfaceScalarField absProductOwn = nodesOwn[nodei].primaryWeight();
                    //size^i * charge^j
                    for (label dim = 0; dim < mOrder.size(); ++dim)
                    {
                        if (mOrder[dim] > 0)
                        {
                            absProductNei *= pow(nodesNei[nodei].primaryAbscissae()[dim], mOrder[dim]);
                            absProductOwn *= pow(nodesOwn[nodei].primaryAbscissae()[dim], mOrder[dim]);
                        }
                    }
                     // Calculate size moment flux
                    surfaceScalarField fluxUn
                    (
                        (absProductOwn - absProductNei)*Dnf*faceDelta
                    );

                    const volScalarNode& node(nodes[nodei]);

                    forAll(patches, patchi)
                    {
                        if (patches[patchi].coupled())
                        {
                            continue;
                        }
                        const fvPatchScalarField& m0p = moments_[0].boundaryField()[patchi];
                        if (isA<fixedValueFvPatchField<scalar>>(m0p)
                         && isA<wallFvPatch>(patches[patchi]))
                        {
                            const fvPatch& currPatch = patches[patchi];
                            const fvPatchScalarField& Dnp = Dn_()[nodei].boundaryField()[patchi];

                            const fvPatchScalarField& weiPatch 
                                = node.primaryWeight().boundaryField()[patchi];

                            scalarField absPatchInternalProd(currPatch.size(), 1.0);
                            for (label dim = 0; dim < mOrder.size(); ++dim)
                            {
                                if (mOrder[dim] > 0)
                                {
                                    const fvPatchScalarField& absPatch = node.primaryAbscissae()[dim].boundaryField()[patchi];
                                    absPatchInternalProd *= pow(absPatch.patchInternalField(), mOrder[dim]);
                                }
                            }
                            //D * grad(weight) * (size^i * charge^j)
                            fluxUn.boundaryFieldRef()[patchi] 
                                = -Dnp*weiPatch.snGrad()
                                *absPatchInternalProd
                                *currPatch.magSf();
                        }
                        else
                        {
                            fluxUn.boundaryFieldRef()[patchi] = 0;
                        }
                        
                    }

                    divMoments_[divi] += fvc::surfaceIntegrate(fluxUn);
                }

            }

        }

    }

    dimensionedScalar zeroPhi("zero", phi_.dimensions(), Zero);


    tmp<surfaceInterpolationScheme<vector>> UnOwnScheme
    (
        fvc::scheme<vector>(own_, "upwind")
    );
    tmp<surfaceInterpolationScheme<vector>> UnNeiScheme
    (
        fvc::scheme<vector>(nei_, "upwind")
    );
            
    //const labelListList& momentOrders = quadrature_.momentOrders();
   
    for (label nodei = 0; nodei < nNodes_; nodei++)
    {

        surfaceVectorField UnOwn
        (
            UnOwnScheme().interpolate(Un_()[nodei])
        );
        surfaceScalarField phiUnOwn(UnOwn & moments_[0].mesh().Sf());

        surfaceVectorField UnNei
        (
            UnNeiScheme().interpolate(Un_()[nodei])
        );
        surfaceScalarField phiUnNei(UnNei & moments_[0].mesh().Sf());
        /*
        forAll(divMoments_, divi)
        {
            // Calculate size moment flux
            surfaceScalarField fluxUn
            (
                nodesNei[nodei].primaryWeight()
               *pow
                (
                    nodesNei[nodei].primaryAbscissae()[0],
                    divi
                )
                *Foam::min(phiUnNei, zeroPhi)
              + nodesOwn[nodei].primaryWeight()
               *pow
                (
                    nodesOwn[nodei].primaryAbscissae()[0],
                    divi
                )*Foam::max(phiUnOwn, zeroPhi)
            );
              Info << "I am here 5 " << endl;
            divMoments_(divi) += fvc::surfaceIntegrate(fluxUn);
        }*/

        // Calculate flux of size-charge moments
        forAll(divMoments_, divi)
        {
            //obtain the real order (size-charge) of the moment corresponding to the current divi
            const labelList& mOrder = momentOrders[divi];

            //obtain the weights 
            surfaceScalarField absProductNei = nodesNei[nodei].primaryWeight();
            surfaceScalarField absProductOwn = nodesOwn[nodei].primaryWeight();

            //calculate the size^i * charge^j
            for (label dim = 0; dim < mOrder.size(); ++dim)
            {
                if (mOrder[dim] > 0)
                {
                    absProductNei *= pow(nodesNei[nodei].primaryAbscissae()[dim], mOrder[dim]);
                    absProductOwn *= pow(nodesOwn[nodei].primaryAbscissae()[dim], mOrder[dim]);
                }
            }

            surfaceScalarField fluxUn 
            (
                absProductNei * Foam::min(phiUnNei, zeroPhi)
                + absProductOwn * Foam::max(phiUnOwn, zeroPhi)
            );

            divMoments_[divi] += fvc::surfaceIntegrate(fluxUn);

        }
    }
    
}

// ************************************************************************* //
