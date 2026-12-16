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

#include "sizeDepSlipVelocityUnivariateAdvection.H"
#include "addToRunTimeSelectionTable.H"
#include "wallFvPatch.H"
#include "volFields.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace univariateAdvection
{
    defineTypeNameAndDebug(sizeDepSlipVelocity, 0);

    addToRunTimeSelectionTable
    (
        univariateMomentAdvection,
        sizeDepSlipVelocity,
        dictionary
    );
}
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::univariateAdvection::sizeDepSlipVelocity::sizeDepSlipVelocity
(
    const dictionary& dict,
    const scalarQuadratureApproximation& quadrature,
    const surfaceScalarField& phi,
    const word& support
)
:
    univariateMomentAdvection(dict, quadrature, phi, support),
    nodes_(),
    nodesNei_(),
    nodesOwn_(),
    momentsNei_
    (
        name_, nMoments_, nodesNei_, nDimensions_, moments_.map(), support
    ),
    momentsOwn_
    (
        name_, nMoments_, nodesOwn_, nDimensions_, moments_.map(), support
    ),
    momentFieldInverter_(),
    nei_
    (
        IOobject
        (
            "nei",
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
            "own",
            moments_[0].mesh().time().timeName(),
            moments_[0].mesh()
        ),
        moments_[0].mesh(),
        dimensionedScalar("own", dimless, 1.0)
    ),
    Uc_(phi.mesh().lookupObject<volVectorField>("U")),
    g_(phi.mesh().time().lookupObject<meshObjects::gravity>("g")),
    rhop_(phi.mesh().lookupObject<volScalarField>("rho." + quadrature.name())),
    continuousPhase_(dict.lookupOrDefault("continuousPhase", word::null)),
    mu_
    (
        dict.found("mu")
      ? phi.mesh().lookupObject<volScalarField>(dict.get<word>("mu"))
      : phi.mesh().lookupObject<volScalarField>
        (
            IOobject::groupName("thermo:mu", continuousPhase_)
        )
    )
/*    ,Up_
    (
        IOobject
        (
            "Up",
            moments_(0).mesh().time().timeName(),
            moments_(0).mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        moments_(0).mesh(),
        dimensionedVector(dimVelocity, vector::zero),
        fvPatchFieldBase::zeroGradientType()
    )
    */
{
    if (nMoments_ % 2 == 0)
    {
        nNodes_ = nMoments_/2;
    }
    else
    {
        nNodes_ = (nMoments_ - 1)/2 + 1;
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

    Un_ = autoPtr<mappedPtrList<volVectorField>>
    (
        new mappedPtrList<volVectorField>(nNodes_, map)
    );

    mappedPtrList<volScalarNode>& nodes = nodes_();
    mappedPtrList<surfaceScalarNode>& nodesNei = nodesNei_();
    mappedPtrList<surfaceScalarNode>& nodesOwn = nodesOwn_();
    mappedPtrList<volVectorField>& Un = Un_();


    PtrList<dimensionSet> abscissaDimensions(1);

    abscissaDimensions.set
    (
        0,
        new dimensionSet(moments_(1).dimensions()/moments_(0).dimensions())
    );

    // Populating nodes and interpolated nodes
    forAll(nodes, nodei)
    {
        nodes.set
        (
            nodei,
            new volScalarNode
            (
                "nodeAdvection" + Foam::name(nodei),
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
                "node" + Foam::name(nodei) + "Nei",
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
                "node" + Foam::name(nodei) + "Own",
                name_,
                moments_(0).mesh(),
                moments_(0).dimensions(),
                abscissaDimensions,
                quadrature.sizeRef()
            )
        );

        Un.set
        (
            nodei,
            new volVectorField
            (
                IOobject
                (
                    "Un" + Foam::name(nodei),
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
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::univariateAdvection::sizeDepSlipVelocity::~sizeDepSlipVelocity()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::univariateAdvection::sizeDepSlipVelocity::calculateSlipVelocity()
{

    const PtrList<volScalarNode>& nodes = nodes_();
    mappedPtrList<volVectorField>& Un = Un_();

    const fvPatchList& patches = moments_[0].mesh().boundary();

//    Up_ == dimensionedVector("zero", dimVelocity, vector::zero);

    forAll(nodes, nodeI)
    {

        volScalarField dp(nodes[nodeI].d(nodes[nodeI].primaryAbscissae()[0]));
        
        Un[nodeI] = Uc_ + rhop_/18.0*sqr(dp)/mu_*(g_ - fvc::ddt(Uc_));
//        Un[nodeI] = Uc_ + rhop_/18.0*sqr(dp)/mu_*g_;

        Un[nodeI].correctBoundaryConditions();

        forAll(patches, patchi)
        {
            const fvPatch& currPatch = patches[patchi];

            if (isA<wallFvPatch> ( currPatch ) )
            {
                
                const vectorField& Sfbf = currPatch.Sf();
                const vectorField Uinternal(Un[nodeI].boundaryField()[patchi].patchInternalField());
                vectorField& Ubd(Un[nodeI].boundaryFieldRef()[patchi]);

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


//        Up_ += nodes[nodeI].primaryWeight() *Un[nodeI];      
        
    }

//    dimensionedScalar smM0("sm", dimless, VSMALL);
//    Up_ /= moments_[0] + smM0;
//    Up_.correctBoundaryConditions();

}


void Foam::univariateAdvection::sizeDepSlipVelocity::interpolateNodes()
{

    const PtrList<volScalarNode>& nodes = nodes_();
    PtrList<surfaceScalarNode>& nodesNei = nodesNei_();
    PtrList<surfaceScalarNode>& nodesOwn = nodesOwn_();

    forAll(nodes, nodei)
    {
        const volScalarNode& node(nodes[nodei]);
        surfaceScalarNode& nodeNei(nodesNei[nodei]);
        surfaceScalarNode& nodeOwn(nodesOwn[nodei]);

        nodes_()[nodei].primaryWeight().correctBoundaryConditions();
        nodes_()[nodei].primaryAbscissae()[0].correctBoundaryConditions();

        nodeOwn.primaryWeight() =
            fvc::interpolate(node.primaryWeight(), own_, "reconstruct(weight)");

        nodeOwn.primaryAbscissae()[0] =
            fvc::interpolate
            (
                node.primaryAbscissae()[0],
                own_,
                "reconstruct(abscissa)"
            );


        nodeNei.primaryWeight() =
            fvc::interpolate(node.primaryWeight(), nei_, "reconstruct(weight)");

        nodeNei.primaryAbscissae()[0] =
            fvc::interpolate
            (
                node.primaryAbscissae()[0],
                nei_,
                "reconstruct(abscissa)"
            );
    }
}

Foam::scalar
Foam::univariateAdvection::sizeDepSlipVelocity::realizableCo() const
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

void Foam::univariateAdvection::sizeDepSlipVelocity::update()
{
    momentFieldInverter_().invert(moments_, nodes_());

    interpolateNodes();    

    calculateSlipVelocity();

    dimensionedScalar zeroPhi("zero", phi_.dimensions(), Zero);

    PtrList<surfaceScalarNode>& nodesNei = nodesNei_();
    PtrList<surfaceScalarNode>& nodesOwn = nodesOwn_();
    mappedPtrList<volVectorField>& Un = Un_();

    forAll(divMoments_, divi)
    {
        divMoments_(divi) == 
            dimensionedScalar
            (
                "zero", moments_[divi].dimensions()/dimTime, 0
            );
    }

    for (label nodei = 0; nodei < nNodes_; nodei++)
    {

        surfaceVectorField UnOwn
        (
            fvc::interpolate(Un[nodei], own_, "reconstruct(U)")
        );
        surfaceScalarField phiUnOwn(UnOwn & moments_[0].mesh().Sf());

        surfaceVectorField UnNei
        (
            fvc::interpolate(Un[nodei], nei_, "reconstruct(U)")
        );
        surfaceScalarField phiUnNei(UnNei & moments_[0].mesh().Sf());


        forAll(divMoments_, divi)
        {

            // Calculate size moment flux
            surfaceScalarField fluxUn
            (
                nodesNei[nodei].primaryWeight()
               *(
                    pow
                    (
                        nodesNei[nodei].primaryAbscissae()[0],
                        divi
                    )
                )*Foam::min(phiUnNei, zeroPhi)
              + nodesOwn[nodei].primaryWeight()
               *pow
                (
                    nodesOwn[nodei].primaryAbscissae()[0],
                    divi
                )*Foam::max(phiUnOwn, zeroPhi)
            );

            divMoments_(divi) += fvc::surfaceIntegrate(fluxUn);
        }
    }
}

// ************************************************************************* //
