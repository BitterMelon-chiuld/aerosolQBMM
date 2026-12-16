#include "createRDeltaT.H"

Info<< "Reading thermophysical properties\n" << endl;
autoPtr<rhoReactionThermo> pThermo(rhoReactionThermo::New(mesh));
rhoReactionThermo& thermo = pThermo();
thermo.validate(args.executable(), "h", "e");

basicSpecieMixture& composition = thermo.composition();

// Schmidt number of the vapor in the carrier gas. The species diffusion
// coefficient is D = muEff/(rho*Sc); the default of 1 reproduces the stock
// OpenFOAM formulation. The value may be given in thermophysicalProperties.
const dimensionedScalar Sc
(
    "Sc",
    dimless,
    thermo.lookupOrDefault<scalar>("Sc", 1.0)
);
Info<< "Species Schmidt number Sc = " << Sc.value() << nl << endl;
PtrList<volScalarField>& Y = composition.Y();

const word inertSpecie(thermo.get<word>("inertSpecie"));
if (!composition.species().found(inertSpecie))
{
    FatalIOErrorIn(args.executable().c_str(), thermo)
        << "Inert specie " << inertSpecie << " not found in available species "
        << composition.species()
        << exit(FatalIOError);
}

volScalarField rho
(
    IOobject
    (
        "rho",
        runTime.timeName(),
        mesh
    ),
    thermo.rho()
);

Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);


volScalarField& p = thermo.p();


#include "compressibleCreatePhi.H"


Info << "Creating turbulence model.\n" << nl;
autoPtr<compressible::turbulenceModel> turbulence
(
    compressible::turbulenceModel::New
    (
        rho,
        U,
        phi,
        thermo
    )
);

#include "readGravitationalAcceleration.H"
#include "readhRef.H"
#include "gh.H"

Info<< "Reading field p_rgh\n" << endl;
volScalarField p_rgh
(
    IOobject
    (
        "p_rgh",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

mesh.setFluxRequired(p_rgh.name());

// Force p_rgh to be consistent with p
p_rgh = p - rho*gh;

multivariateSurfaceInterpolationScheme<scalar>::fieldTable fields;

forAll(Y, i)
{
    fields.add(Y[i]);
}
fields.add(thermo.he());


#include "createDpdt.H"

#include "createK.H"

#include "createMRF.H"
#include "createFvOptions.H"


const word aerosolSpecie(thermo.get<word>("aerosolVapor"));
const label aerosolVaporID(composition.species().find(aerosolSpecie));

rho = thermo.rho();
surfaceScalarField phiByRho("phiByRho", phi/fvc::interpolate(rho));


Info<< "create populationBalanceSystem\n" << endl;

populationBalanceSystem populations(phiByRho);


