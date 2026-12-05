/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011 OpenFOAM Foundation
     \\/     M anipulation  |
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

Application
    SedFoam

Description
    Solver for a system of 2 phases with one phase dispersed,
    e.g.  solid particles in a fluid.

    Reference:
    \verbatim
        Chauchat J., Cheng Z., Nagel T., Bonamy C., & Hsu T-J. (2017).
        SedFoam-2.0: a 3D two-phase flow numerical model for sediment transport
        Geosci. Model Dev. Discuss.
        http://dx.doi.org/10.5194/gmd-2017-101
    \endverbatim

Version
    3.1

Author
    Julien Chauchat, Cyrille Bonamy, Antoine Mathieu, Rémi Chassagne,
    Tim Nagel, Zhen Cheng, Tian-Jian Hsu and Eduard Puig Montella.

Date
    June 01, 2021

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "CMULES.H"
#include "dynamicFvMesh.H"
#include "singlePhaseTransportModel.H"
#include "sedIncompressibleTurbulenceModel.H"

#include "symmetryFvPatchFields.H"
#include "fixedFluxPressureFvPatchScalarField.H"

#include "dragModel.H"
#include "phaseModel.H"
#include "ppModel.H"

#include "kineticTheoryModel.H"
#include "granularRheologyModel.H"
#include "pimpleControl.H"
#include "fvOptions.H"
#include "fixedValueFvsPatchFields.H"

#include "cellCellStencilObject.H"
#include "zeroGradientFvPatchFields.H"
#include "localMin.H"
#include "interpolationCellPoint.H"
#include "transform.H"
#include "fvMeshSubset.H"
#include "oversetAdjustPhi.H"
#include "oversetPatchPhiErr.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Transient solver for incompressible, turbulent flow"
        " on a moving mesh."
    );
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createDynamicFvMesh.H"
    #include "initContinuityErrs.H"

    pimpleControl pimple(mesh);

    #include "readGravity.H"
    #include "createFields.H"
    #include "createTurbulence.H"
    #include "createUfSed.H"
    #include "createMRF.H"
    #include "createFvOptions.H"
    #include "createControls.H"
    #include "setCellMask.H"
    #include "setInterpolatedCells.H"
    #include "CourantNo.H"
    #include "setInitialDeltaT.H"
    #include "createFavreAveraging.H"

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
    if (SUSlocal)
    {
        Info<< "\nLocal Schmidt number activated" << endl;
    }
    else
    {
       if (max(SUS).value() == 0)
       {
           Info<< "Turbulence suspension term is neglected" << endl;
       }
       else if (max(SUS).value() > 0)
       {
           Info<< "Turbulence suspension term is included" << endl;
       }
       else
       {
           FatalErrorInFunction
               << "Turbulence suspension coefficient SUS can't be negative"
               << exit(FatalError);
       }
    }
    // Test on granular stress model
    if (kineticTheory.on() && granularRheology.on())
    {
        FatalErrorInFunction
            << "Kinetic theory and granular rheology are both set on."
            << " This option is not supported!" << exit(FatalError);
    }
    // Ct model combined with a particle phase LES model
    if
    (
        Ct.value() > 0
     && turbulencePropertiesa.get<word>("simulationType") == "LES"
    )
    {
        WarningInFunction
            << "Ct > 0 with a LES model for the particle phase:"
            << " the particle eddy viscosity Ct^2*nutb is added to the"
            << " particle SGS viscosity." << endl;
    }
    // stress formulation
    Switch faceMomentum
    (
        pimple.dict().lookupOrDefault<Switch>("faceMomentum", false)
    );
    Info<< "Choice for faceMomentum : "<<faceMomentum
        << endl;
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "fluidIsotropicTurbStress (-2/3 rhob beta k delta_ij in RAS) : "
        << fluidIsotropicTurbStress << endl;
    Info<< "\nStarting time loop\n" << endl;
    while (runTime.run())
    {
        #include "readTwoPhaseEulerFoamControls.H"
        #include "CourantNos.H"
        #include "alphaCourantNo.H"
        #include "setDeltaT.H"

        runTime++;
        Info<< "Time = " << runTime.timeName() << nl << endl;

        #include "gravityRamp.H"

        bool changed = mesh.update();

        if (changed)
        {
            Info << "MESH CHANGED" << endl;
            #include "setCellMask.H"
            #include "setInterpolatedCells.H"
            #include "correctPhiSedFaceMask.H"
            gh = (g & mesh.C()) - ghRef;
            ghf = (g & mesh.Cf()) - ghRef;

            fvc::makeRelative(phia, Ua);
            fvc::makeRelative(phib, Ub);
            surfaceScalarField alphaf = fvc::interpolate(alpha);
            surfaceScalarField betaf = scalar(1.0) - alphaf;
            phi = alphaf*phia + betaf*phib;

            //Calculate absolute flux from the mapped surface velocity
            if (correctPhi)
            {
               Info<< "correctPhi is on" << endl;
               #include "correctPhiSed.H"
            }
            fvc::makeRelative(phi, U);
        }

        //Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {
            #include "alphaEqn.H"
            #include "liftDragCoeffs.H"
            
            fvc::makeAbsolute(phia, Ua);
            fvc::makeAbsolute(phib, Ub);

            //Compute the granular stress: pff, nuFra, nuEffa and lambdaUa
            //from Kinetic Theory of granular flows or mu(I) rheology
            #include "callGranularStressDyM.H"
            
            fvc::makeRelative(phia, Ua);
            fvc::makeRelative(phib, Ub);
            fvc::makeRelative(phi, U);

            //And assemble and solve the pressure poisson equation
            //and apply the velocity correction step for both phases a and b
            if (faceMomentum)
            {
                #include "pUf/UEqns.H"
                #include "pUf/pEqn.H"
            }
            else
            {
                #include "pU/UEqns.H"
                #include "pU/pEqn.H"
            }
            #include "UaUbLimiter.H"

            if (pimple.turbCorr())
            {
                #include "updateTwoPhaseTurbulence.H"
                turbulenceb->correct();
                if (turbulencePropertiesb.get<word>("simulationType")=="LES")
                {
                    spherSigmaSGSb = turbulenceb->spherSigmaSGS();
                }
                // isotropic part of the fluid Reynolds stress,
                // -2/3 rhob beta k delta_ij, in RAS (fluidIsotropicTurbStress)
                else if
                (
                    fluidIsotropicTurbStress
                 && turbulencePropertiesb.get<word>("simulationType")=="RAS"
                )
                {
                    spherSigmaSGSb = turbulenceb->k();
                }
                if (debugInfo)
                {
                    Info << " max(nutb) = "
                         << max(turbulenceb->nut()).value() << endl;
                }
            }
        }
        if (debugInfo)
        {
            Info<< "min(Ua) = " << gMin(Ua)
                << "max(Ua) = " << gMax(Ua) << endl;
            Info<< "min(Ub) = " << gMin(Ub)
                << "max(Ub) = " << gMax(Ub) << nl << endl;
        }
        #include "OutputGradPOSC.H"
        #include "writeOutput.H"

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}
// ************************************************************************* //
