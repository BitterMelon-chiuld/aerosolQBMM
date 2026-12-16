/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2016-2018 by Alberto Passalacqua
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
    Foam::populationBalanceSubModels::nucleationModels::aerosolvedNucleation

Description
    Single-component form of AeroSolved's coupledNucleation.

    The reference implementation is
    aerosolved-master/libraries/aerosolModels/submodels/nucleationModels/
    coupledNucleation/coupledNucleation.C, which solves the critical cluster
    composition of a multicomponent mixture with a nested Newton iteration and
    returns J = Kc*Zec*zc together with the critical mass mc and the cluster
    composition z.

    This class reproduces that expression in the single-active-species limit,
    where the composition loop is trivial:

        w_j     = 1
        Gamma_j = 1
        beta    = ln(S)                  (solve sum_j S_j exp(-Gamma_j beta) = 1)
        alpha   = beta/vm
        rc      = 2 sigma/(alpha k_B T)  (same d* = 4 sigma v/(k_B T lnS) as the
                                          other models in this library)
        vc      = pi/6 (2 rc)^3
        Nc      = vc/v
        Gc      = 4/3 pi rc^2 sigma
        s       = (36 pi)^(1/3) v^(2/3)
        zc      = exp(-Gc/k_B T) (pSat/k_B T) exp(s sigma/k_B T)
        Zec     = sqrt(sigma v^2/(4 k_B T pi^2 rc^4))
        K       = pv/(k_B T) (3/(4 pi))^(1/6) sqrt(6 k_B T)
                  sqrt(1/m + 1/mc) (v^(1/3) + vc^(1/3))^2
        J       = K Zec zc                                   [1/(m^3 s)]

    The only term that distinguishes it from the textbook Becker-Doering /
    Winkelmann / classBeckerDoring forms already in this library is the
    equilibrium cluster factor

        zc  ~  (pSat/k_B T) exp(sigma s/k_B T)

    where s is the surface area of a monomer. At 294.55 K for DBP this factor
    is exp(sigma s/k_B T) = 5.3e9, which is why those models sit 6 to 7 orders
    of magnitude below AeroSolved. sccBeckerDoring carries the same term; the
    two differ only in how the kinetic group is written
    (Z beta* here vs K Zec there), by a factor 0.4 to 0.6 over S = 100 to 4400.

    Simplifications relative to the reference implementation:

    - The multicomponent critical-composition solve is not reproduced (this
      library's population balance is univariate and single species).
    - The AeroSolved xi term, xi = (Dia_mean/D_a) ln(1 - sum(pSurf)/p), is
      applied with Dia_mean/D_a = 1, which is what the LFDC case has (Air and
      DBP share the same diffusivity correlation there). At LFDC conditions
      this shifts S by about 1e-8.
    - gamma and the Kelvin factor Ke are unity. AeroSolved also defaults to
      Ke = 1 and exposes it as an option; here it is not implemented.

    Like the other models in this library, the source is
    nNuc*dStar^momentOrder in SI units: nNuc in 1/(m^3 s), dStar in metres,
    moments in 1/m^3 with abscissae in metres. No unit conversion factor
    belongs in nucleationSource().

SourceFiles
    aerosolvedNucleation.C

\*---------------------------------------------------------------------------*/

#ifndef aerosolvedNucleation_H
#define aerosolvedNucleation_H

#include "nucleationModel.H"
#include "uniformDimensionedFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace nucleationModels
{

/*---------------------------------------------------------------------------*\
                Class aerosolvedNucleation Declaration
\*---------------------------------------------------------------------------*/

class aerosolvedNucleation
:
    public nucleationModel
{
private:

    // Private data

        const word name_;

        //- Aerosol (dispersed phase) density, rho.<name>
        const volScalarField& rhop_;

        const scalar molWeight_;

        //- Molecular mass of the condensing species
        scalar mm_;

        //- Surface tension, sigma(T)
        volScalarField sigma_;

        //- Temperature field
        const volScalarField& T_;

        //- Pressure field
        const volScalarField& p_;

        //- Vapour partial pressure field, pv.<name>
        const volScalarField& pv_;

        //- Saturation pressure field, pSat.<name>
        const volScalarField& pSat_;

        //- Critical diameter, dStar = 2 rc
        volScalarField ds_;

        //- Nucleation rate, 1/(m^3 s)
        volScalarField nNuc_;

        //- Critical number of molecules, Nc = vc/v
        autoPtr<volScalarField> Nc_;

        //- Zeldovich factor
        autoPtr<volScalarField> Zeldovich_;

        //- Kinetic prefactor K
        autoPtr<volScalarField> Kc_;


public:

        //- Runtime type information
        TypeName("aerosolvedNucleation");


    // Constructors

        //- Construct from components
        aerosolvedNucleation
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~aerosolvedNucleation();


    // Member Functions

        virtual void preUpdate();

        //- Nucleation source for the given moment order
        virtual scalar nucleationSource
        (
            const label& momentOrder,
            const label celli,
            const label environment = 0
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace nucleationModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
