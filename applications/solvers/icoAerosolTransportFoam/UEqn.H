// Solve the Momentum equation
const volScalarField nuEff("nueff", turbulence->muEff()/rho);

tmp<fvVectorMatrix> tUEqn
(
    fvm::ddt(U) + fvm::div(phi, U)
   - fvm::laplacian(nuEff, U)
   - fvc::div(nuEff * dev(T(fvc::grad(U))))// 显式部分
 ==
    fvOptions(U)
);
fvVectorMatrix& UEqn = tUEqn.ref();

UEqn.relax();

fvOptions.constrain(UEqn);

if (pimple.momentumPredictor())
{
    solve(UEqn == -fvc::grad(pIco));

    fvOptions.correct(U);
}
