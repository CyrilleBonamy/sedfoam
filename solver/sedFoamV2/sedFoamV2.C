/*---------------------------------------------------------------------------*\
Application
    sedFoam_rbgh_v2

Description
    Test version of sedFoam_rbgh, compiled from the same source with the
    FLUIDKISO flag. The only difference is the default value of the switch
    fluidIsotropicTurbStress (constant/forceProperties), which is on here:
    the isotropic part of the fluid Reynolds stress, -2/3 rhob beta k
    delta_ij, is added to the fluid momentum equation when a RAS model is
    used for the fluid phase. sedFoam_rbgh gives the same result with
    fluidIsotropicTurbStress on;

    This file is inside the \dir solver/sedFoamV2 directory
\*---------------------------------------------------------------------------*/

#include "sedFoam.C"

// ************************************************************************* //
