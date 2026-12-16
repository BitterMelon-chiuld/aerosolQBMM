
    Info<< "Reading thermophysical properties\n" << endl;

    autoPtr<rhoThermo> pThermo(rhoThermo::New(mesh));
    rhoThermo& thermo = pThermo();
    thermo.validate(args.executable(), "h", "e");

    volScalarField& p = thermo.p();

    volScalarField rho
    (
        IOobject
        (
            "rho",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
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
    
    #include "createFvOptions.H"

    #include "createPhi.H"

    Info<< "Creating turbulence model\n" << endl;

    surfaceScalarField rhof(fvc::interpolate(rho));
    surfaceScalarField phiRho(phi*rhof);

    autoPtr<compressible::turbulenceModel> turbulence
    (
        compressible::turbulenceModel::New
        (
            rho,
            U,
            phiRho,
            thermo
        )
    );

    uniformDimensionedScalarField rhop
    (
        IOobject
        (
            "rhop",
            runTime.constant(),
            mesh.thisDb(),
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        dimensionedScalar("rhop", dimDensity, thermo)
    );

    Info<< "Reading populationBalanceProperties\n" << endl;

    IOdictionary populationBalanceProperties
    (
        IOobject
        (
            "populationBalanceProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ_IF_MODIFIED,
            IOobject::NO_WRITE
        )
    );

    surfaceScalarField phiByRho("phiByRho", phi);

    autoPtr<populationBalanceModel> populationBalance
    (
        populationBalanceModel::New
        (
            "populationBalance", populationBalanceProperties, phi
        )
    );


    volScalarField pIco
    (
        IOobject
        (
            "pIco",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        p/rho,
        p.boundaryField().types()
    );


    label pRefCell = 0;
    scalar pRefValue = 0.0;
    setRefCell(pIco, pimple.dict(), pRefCell, pRefValue);
    mesh.setFluxRequired(pIco.name());
