/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the   **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
**                                                                    **
** Developed by:                                                      **
**   Frank McKenna (fmckenna@ce.berkeley.edu)                         **
**   Gregory L. Fenves (fenves@ce.berkeley.edu)                       **
**   Filip C. Filippou (filippou@ce.berkeley.edu)                     **
**                                                                    **
** ****************************************************************** */

#include <math.h>
#include <IMKPinching.h>
#include <elementAPI.h>
#include <Vector.h>
#include <OPS_Globals.h>
#include <algorithm>

#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <stdlib.h>
#include <string>

using namespace std;

void * OPS_ADD_RUNTIME_VPV(OPS_IMKPinching)
{

    static int numIMKPinchingMaterials = 0;
    if (numIMKPinchingMaterials == 0) {
        numIMKPinchingMaterials++;
        opslog << "IMK with Pinched Response - Code by AE_KI (Sep23)\n";
    }

    // Pointer to a uniaxial material that will be returned
    UniaxialMaterial *theMaterial = 0;

    int    iData[1];
    double dData[25];
    int numInt = 1;

    if (OPS_GetIntInput(&numInt, iData) != 0) {
        opserr << "WARNING invalid uniaxialMaterial IMKPinching tag" << endln;
        return 0;
    }

    int numDouble = 25;


    if (OPS_GetDoubleInput(&numDouble, dData) != 0) {
        opserr << "Invalid Args want: uniaxialMaterial IMKPinching tag? Ke? ";
        opserr << "posUp_0? posUpc_0? posUu_0? posFy_0? posFcapFy_0? posFresFy_0? ";
        opserr << "negUp_0? negUpc_0? negUu_0? negFy_0? negFcapFy_0? negFresFy_0? ";
        opserr << "LamdaS? LamdaC? LamdaA? LamdaK? Cs? Cc? Ca? Ck? D_pos? D_neg? kappaF? kappaD? ";
        return 0;
    }


    // Parsing was successful, allocate the material
    theMaterial = new IMKPinching(iData[0], dData[0],
        dData[1], dData[2], dData[3], dData[4], dData[5], dData[6],
        dData[7], dData[8], dData[9], dData[10], dData[11], dData[12],
        dData[13], dData[14], dData[15], dData[16], dData[17], dData[18], dData[19], dData[20],
        dData[21], dData[22],dData[23], dData[24]);

    if (theMaterial == 0) {
        opserr << "WARNING could not create uniaxialMaterial of type IMKPinching Material\n";
        return 0;
    }

    return theMaterial;
}

IMKPinching::IMKPinching(int tag, double p_Ke,
    double p_posUp_0, double p_posUpc_0, double p_posUu_0, double p_posFy_0, double p_posFcapFy_0, double p_posFresFy_0,
    double p_negUp_0, double p_negUpc_0, double p_negUu_0, double p_negFy_0, double p_negFcapFy_0, double p_negFresFy_0,
    double p_LAMBDA_S, double p_LAMBDA_C, double p_LAMBDA_A, double p_LAMBDA_K, double p_c_S, double p_c_C, double p_c_A, double p_c_K, double p_D_pos, double p_D_neg, double p_kappaF, double p_kappaD)
    : UniaxialMaterial(tag, MAT_TAG_IMKPinching), Ke(p_Ke),
    posUp_0(p_posUp_0), posUpc_0(p_posUpc_0), posUu_0(p_posUu_0), posFy_0(p_posFy_0), posFcapFy_0(p_posFcapFy_0), posFresFy_0(p_posFresFy_0),
    negUp_0(p_negUp_0), negUpc_0(p_negUpc_0), negUu_0(p_negUu_0), negFy_0(p_negFy_0), negFcapFy_0(p_negFcapFy_0), negFresFy_0(p_negFresFy_0),
    LAMBDA_S(p_LAMBDA_S), LAMBDA_C(p_LAMBDA_C), LAMBDA_A(p_LAMBDA_A), LAMBDA_K(p_LAMBDA_K), c_S(p_c_S), c_C(p_c_C), c_A(p_c_A), c_K(p_c_K), D_pos(p_D_pos), D_neg(p_D_neg), kappaF(p_kappaF), kappaD(p_kappaD)
{
    // Make sure these are all positive 
    if (negUp_0 < 0)
       negUp_0 = -negUp_0;
    if (negUpc_0 < 0)
       negUpc_0 = -negUpc_0;
    if (negUu_0 < 0)
       negUu_0 = -negUu_0;
    if (negFy_0 < 0)
       negFy_0 = -negFy_0;
    
    this->revertToStart();
}

IMKPinching::IMKPinching()
    :UniaxialMaterial(0, MAT_TAG_IMKPinching), Ke(0),
    posUp_0(0), posUpc_0(0), posUu_0(0), posFy_0(0), posFcapFy_0(0), posFresFy_0(0),
    negUp_0(0), negUpc_0(0), negUu_0(0), negFy_0(0), negFcapFy_0(0), negFresFy_0(0),
    LAMBDA_S(0), LAMBDA_C(0), LAMBDA_A(0), LAMBDA_K(0), c_S(0), c_C(0), c_A(0), c_K(0), D_pos(0), D_neg(0), kappaF(0), kappaD(0)
{
    this->revertToStart();
}

IMKPinching::~IMKPinching()
{
    // does nothing
}

int IMKPinching::setTrialStrain(double strain, double strainRate)
{
    //all variables to the last commit
    this->revertToLastCommit();

    //state determination algorithm: defines the current force and tangent stiffness
    const double Ui_1 = Ui;
    const double Fi_1 = Fi;
    Ui = strain; //set trial displacement
    const double dU = Ui - Ui_1;    // Incremental deformation at current step
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////  MAIN CODE //////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    if (Failure_Flag) {     // When a failure has already occured
        Fi = 0;
    } else if (dU == 0) {   // When deformation doesn't change from the last
        Fi = Fi_1;
    } else {
        double betaS = 0, betaC = 0, betaK = 0, betaA = 0;
        bool FailS = false, FailC = false, FailK = false, FailA = false;
        const bool onBackbone = (Branch > 1);
    ///////////////////////////////////////////////////////////////////////////////////////////
    /////////////////// WHEN REVERSAL /////////////////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////////////////////
        if ( (onBackbone && Fi_1 * dU < 0) || (onBackbone && Fi_1 == 0 && Ui_1 * dU <= 0) ) {
            Branch = 1;
    /////////////////////////// UPDATE PEAK POINTS ////////////////////////////////////////////
            if ( Fi_1 > 0 ){
                posUlocal = Ui_1;           // UPDATE LOCAL
                posFlocal = Fi_1;
                if ( Ui_1 > posUglobal ) {    // UPDATE GLOBAL
                    posUglobal = Ui_1;
                    posFglobal = Fi_1;
                }
            } else {
                negUlocal = Ui_1;           // UPDATE LOCAL
                negFlocal = Fi_1;
                if ( Ui_1 < negUglobal ) {    // UPDATE GLOBAL
                    negUglobal = Ui_1;
                    negFglobal = Fi_1;
                }
            }
    /////////////////// UPDATE UNLOADING STIFFNESS ////////////////////////////////////////////
            const double  EpjK = engAcml - 0.5 * (Fi_1 / Kunload) * Fi_1;
            const double  EiK = engAcml - engDspt - 0.5 * (Fi_1 / Kunload) * Fi_1;
            betaK = pow( (EiK / (engRefK - EpjK)), c_K );
            FailK = (betaK > 1);
            betaK = betaK < 0 ? 0 : (betaK > 1 ? 1 : betaK);
            Kunload *= (1 - betaK);
        }
        Fi = Fi_1 + Kunload * dU;
    ///////////////////////////////////////////////////////////////////////////////////////////
    /////////////////// WHEN NEW EXCURSION /////////////////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////////////////////
        if (Branch == 1 && Fi_1 * Fi <= 0.0) {
    /////////////////// UPDATE BACKBONE CURVE /////////////////////////////////////////////////
            const double Ei = max(0.0, engAcml - engDspt);
            betaS = pow((Ei / (engRefS - engAcml)), c_S);
            betaC = pow((Ei / (engRefC - engAcml)), c_C);
            betaA = pow((Ei / (engRefA - engAcml)), c_A);
            FailS = (betaS > 1);
            FailC = (betaC > 1);
            FailA = (betaA > 1);
            betaS = betaS < 0 ? 0 : (betaS > 1 ? 1 : betaS);
            betaC = betaC < 0 ? 0 : (betaC > 1 ? 1 : betaC);
            betaA = betaA < 0 ? 0 : (betaA > 1 ? 1 : betaA);
            engDspt = engAcml;
        // Positive
            if (dU > 0) {
                double FcapProj = posFcap - posKpc * posUcap;
            // Yield Point
                posFy *= (1 - betaS * D_pos);
                posKp *= (1 - betaS * D_pos); // Post-Yield Stiffness
                FcapProj *= (1 - betaC * D_pos);
                posUglobal *= (1 + betaA * D_pos); // Accelerated Reloading Stiffness
                posUy = posFy / Ke;
            // Capping Point
                const double FyProj = posFy - posKp*posUy;
                posUcap = posKp <= posKpc ? 0 : (FcapProj - FyProj) / (posKp - posKpc);
                posFcap = FyProj + posKp*posUcap;
            // When a part of backbone is beneath the residual strength
            // Global Peak on the Updated Backbone
                if (posUglobal < posUy) {           // Elastic Branch
                    posFglobal = Ke * posUglobal;
                }
                else if (posUglobal < posUcap) {    // Post-Yield Branch
                    posFglobal = posFy + posKp * (posUglobal - posUy);
                }
                else {                              // Post-Capping Branch
                    posFglobal = posFcap + posKpc * (posUglobal - posUcap);
                }
                if (posFglobal < posFres) {     // Residual Branch
                    posFglobal = posFres;
                }
                posUres = (posFres - posFcap + posKpc * posUcap) / posKpc;
            }
        // Negative
            else {
                double FcapProj = negFcap - negKpc * negUcap;
            // Yield Point
                negFy *= (1 - betaS * D_neg);
                negKp *= (1 - betaS * D_neg); // Post-Yield Stiffness
                FcapProj *= (1 - betaC * D_neg);
                negUglobal *= (1 + betaA * D_neg); // Accelerated Reloading Stiffness
                negUy = negFy / Ke;
            // Capping Point
                const double FyProj = negFy - negKp * negUy;
                negUcap = negKp <= negKpc ? 0 : (FcapProj - FyProj) / (negKp - negKpc);
                negFcap = FyProj + negKp * negUcap;
            // When a part of backbone is beneath the residual strength
            // Global Peak on the Updated Backbone
                if (negUy < negUglobal) {           // Elastic Branch
                    negFglobal = Ke * negUglobal;
                }
                else if (negUcap < negUglobal) {    // Post-Yield Branch
                    negFglobal = negFy + negKp * (negUglobal - negUy);
                }
                else {                              // Post-Capping Branch
                    negFglobal = negFcap + negKpc * (negUglobal - negUcap);
                }
                if (negFres < negFglobal) {     // Residual Branch
                    negFglobal = negFres;
                }
                negUres = (negFres - negFcap + negKpc * negUcap) / negKpc;
            }
    ////////////////////////// RELOADING TARGET DETERMINATION /////////////////////////////////
            if (dU > 0) {
                const double u0 = Ui_1 - (Fi_1 / Kunload);
                const double Uplstc = posUglobal - (posFglobal / Kunload);
                Upinch = (1 - kappaD) * Uplstc;
                Fpinch = kappaF * posFglobal * (Upinch - u0) / (posUglobal - u0);
                const double Kpinch = Fpinch / (Upinch - u0);
                const double Kglobal = posFglobal / (posUglobal - u0);
                const double Klocal = posFlocal / (posUlocal - u0);
                if (u0 < Upinch) {
                    Branch = 2;
                    Kreload = Kpinch;
                } else  if ( u0 < posUlocal && posFlocal < posFglobal && Klocal > Kglobal) {
                    Branch = 3;
                    Kreload = Klocal;
                } else {
                    Branch = 4;
                    Kreload = Kglobal;
                }
            }
            else {
                const double u0 = Ui_1 - (Fi_1 / Kunload);
                const double Uplstc = negUglobal - (negFglobal / Kunload);
                Upinch = (1 - kappaD) * Uplstc;
                Fpinch = kappaF * negFglobal * (Upinch - u0) / (negUglobal - u0);
                const double Kpinch = Fpinch / (Upinch - u0);
                const double Kglobal = negFglobal / (negUglobal - u0);
                const double Klocal = negFlocal / (negUlocal - u0);
                if (u0 > Upinch) {
                    Branch = 12;
                    Kreload = Kpinch;
                } else  if ( u0 > negUlocal && negFlocal > negFglobal && Klocal > Kglobal) {
                    Branch = 13;
                    Kreload = Klocal;
                } else {
                    Branch = 14;
                    Kreload = Kglobal;
                }
            }
         }
    ///////////////////////////////////////////////////////////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////////////////////
    ////////////////// BRANCH SHIFT CHECK AND TANGENT STIFFNESS UPDATE ////////////////////////
    ///////////////////////////////////////////////////////////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////////////////////
    //  Branch
    //      0:  Elastic
    //      1:  Unloading Branch
    //      2:  Towards Pinching Point  +
    //      3:  Towards Local Peak      +
    //      4:  Towards Global Peak     +
    //      5:  Towards Capping Point   +
    //      6:  Towards Residual Point  +
    //      7:  Residual Branch         +
    //      12: Towards Pinching Point  -
    //      13: Towards Local Peak      -
    //      14: Towards Global Peak     -
    //      15: Towards Capping Point   -
    //      16: Towards Residual Point  -
    //      17: Residual Branch         -
    // Branch shifting from 2 -> 3 -> 4 -> 5 -> 6 -> 7
        // int exBranch = Branch;
        if (Branch == 0 && Ui > posUy) {            // Yield in Positive
            Branch = 5;
        } else if (Branch == 0 && Ui < negUy) {     // Yield in Negative
            Branch = 15;
        } else if (Branch == 1 && Fi_1 > 0 && Ui > posUlocal) {
            const double Kpinch = (Fpinch - posFlocal) / (Upinch - posUlocal);
            const double Kglobal = (posFglobal - posFlocal) / (posUglobal - posUlocal);
            if (posUlocal < Upinch && posFlocal < Fpinch && Upinch < posUglobal && Fpinch < posFglobal && Kpinch < Kglobal) {
                Kreload = Kpinch;
                Branch = 2;                        // Pinching Branch
            } else {
                Kreload = Kglobal;
                Branch = 4;                        // Towards Global Peak
            }
        } else if (Branch == 1 && Fi_1 < 0 && Ui < negUlocal) {    // Back to Reloading (Negative)
            const double Kpinch = (Fpinch - negFlocal) / (Upinch - negUlocal);
            const double Kglobal = (negFglobal - negFlocal) / (negUglobal - negUlocal);
            if (negUglobal < Upinch && negFglobal < Fpinch && Upinch < negUlocal && Fpinch < negFlocal && Kpinch < Kglobal) {
                Kreload = Kpinch;
                Branch = 12;                   // Pinching Branch
            } else {
                Kreload = Kglobal;
                Branch = 14;                   // Towards Global Peak
            }
        }
    // Positive
        if (Branch == 2 && Ui > Upinch) {
            const double Kglobal = (posFglobal - Fpinch) / (posUglobal - Upinch);
            const double Klocal = (posFlocal - Fpinch) / (posUlocal - Upinch);
            if (Upinch < posUlocal && Fpinch < posFlocal && posFlocal < posFglobal && Klocal > Kglobal) {
                Kreload = Klocal;
                Branch = 3;
            } else {
                Kreload = Kglobal;
                Branch = 4;
            }
        }
        if (Branch == 3 && Ui > posUlocal) {
            Kreload = (posFglobal - posFlocal) / (posUglobal - posUlocal);
            Branch = 4;
        }
        if (Branch == 4 && Ui > posUglobal) {
            Branch = 5;
        }
        if (Branch == 5 && Ui > posUcap) {
            Branch = 6;
        }
        if (Branch == 6 && Ui > posUres) {
            Branch = 7;
        }
    // Negative
        if (Branch == 12 && Ui < Upinch) {
            const double Kglobal = (negFglobal - Fpinch) / (negUglobal - Upinch);
            const double Klocal = (negFlocal - Fpinch) / (negUlocal - Upinch);
            if (negFglobal < negFlocal && negUlocal < Upinch && negFlocal < Fpinch && Klocal > Kglobal) {
                Kreload = Klocal;
                Branch = 13;
            } else {
                Kreload = Kglobal;
                Branch = 14;
            }
        }
        if (Branch == 13 && Ui < negUlocal) {
            Kreload = (negFglobal - negFlocal) / (negUglobal - negUlocal);
            Branch = 14;
        }
        if (Branch == 14 && Ui < negUglobal) {
            Branch = 15;
        }
        if (Branch == 15 && Ui < negUcap) {
            Branch = 16;
        }
        if (Branch == 16 && Ui < negUres) {
            Branch = 17;
        }
    // Branch Change check
        // if (Branch!=exBranch) {
        //     std::cout << exBranch << " -> " << Branch << "\n";
        // }
    ///////////////////////////////////////////////////////////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////////////////////
    /////////////////////// COMPUTE FORCE BASED ON BRANCH /////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////////////////////
        if (Branch == 0) {
            Fi = Ke * Ui;
        } else if (Branch == 1) {
            Fi = Fi_1 + Kunload * dU;
    // Positive
        } else if (Branch == 2) {
            Fi = Fpinch + Kreload * (Ui - Upinch);
        } else if (Branch == 3) {
            Fi = posFlocal + Kreload * (Ui - posUlocal);
        } else if (Branch == 4) {
            Fi = posFglobal + Kreload * (Ui - posUglobal);
        } else if (Branch == 5) {
            Fi = posFcap + posKp * (Ui - posUcap);
        } else if (Branch == 6) {
            Fi = posFcap + posKpc * (Ui - posUcap);
        } else if (Branch == 7) {
            Fi = posFres;
    // Negative
        } else if (Branch == 12) {
            Fi = Fpinch + Kreload * (Ui - Upinch);
        } else if (Branch == 13) {
            Fi = negFlocal + Kreload * (Ui - negUlocal);
        } else if (Branch == 14) {
            Fi = negFglobal + Kreload * (Ui - negUglobal);
        } else if (Branch == 15) {
            Fi = negFcap + negKp * (Ui - negUcap);
        } else if (Branch == 16) {
            Fi = negFcap + negKpc * (Ui - negUcap);
        } else if (Branch == 17) {
            Fi = negFres;
        }
    ///////////////////////////////////////////////////////////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////////////////////
    // CHECK FOR FAILURE
    ///////////////////////////////////////////////////////////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////////////////////
        const bool FailPp = ( posFglobal == 0 );
        const bool FailPn = ( negFglobal == 0 );
        const bool FailDp = ( dU > 0 && Ui >=  posUu_0 );
        const bool FailDn = ( dU < 0 && Ui <= -negUu_0 );
        const bool FailRp = ( Branch == 7 && Fi <= 0);
        const bool FailRn = ( Branch == 17 && Fi >= 0);
        if (FailS || FailC || FailA || FailK || FailPp || FailPn || FailRp || FailRn || FailDp || FailDn) {
            Fi = 0;
            Failure_Flag = true;
        }

        engAcml += 0.5 * (Fi + Fi_1) * dU;   // Internal energy increment

        KgetTangent = (Fi - Fi_1) / dU;
    }
    if (KgetTangent == 0) {
        KgetTangent = 1e-6;
    }
///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////// END OF MAIN CODE ///////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    return 0;
}

double 
IMKPinching::getStress()
{
    return (Fi);
}

double 
IMKPinching::getTangent()
{
    return (KgetTangent);
}

double 
IMKPinching::getInitialTangent()
{
    return (Ke);
}

double 
IMKPinching::getStrain()
{
    return (Ui);
}

int 
IMKPinching::commitState()
{

    //commit trial  variables
// 12 Pos U and F
    cPosUy = posUy;
    cPosFy = posFy;
    cPosUcap = posUcap;
    cPosFcap = posFcap;
    cPosUlocal = posUlocal;
    cPosFlocal = posFlocal;
    cPosUglobal = posUglobal;
    cPosFglobal = posFglobal;
    cPosUres = posUres;
    cPosFres = posFres;
    cPosKp = posKp;
    cPosKpc = posKpc;
// 12 Neg U and F
    cNegUy = negUy;
    cNegFy = negFy;
    cNegUcap = negUcap;
    cNegFcap = negFcap;
    cNegUlocal = negUlocal;
    cNegFlocal = negFlocal;
    cNegUglobal = negUglobal;
    cNegFglobal = negFglobal;
    cNegUres = negUres;
    cNegFres = negFres;
    cNegKp = negKp;
    cNegKpc = negKpc;
// 2 Pinching
    cFpinch = Fpinch;
    cUpinch = Upinch;
// 3 State
    cUi = Ui;
    cFi = Fi;
// 2 Stiffness
    cKreload = Kreload;
    cKunload = Kunload;
// 2 Energy
    cEngAcml = engAcml;
    cEngDspt = engDspt;
// 2 Flag
    cFailure_Flag = Failure_Flag;
    cBranch = Branch;
    return 0;
}

int 
IMKPinching::revertToLastCommit()
{
    //the opposite of commit trial history variables
// 12 Positive U and F
    posUy = cPosUy;
    posFy = cPosFy;
    posUcap = cPosUcap;
    posFcap = cPosFcap;
    posUlocal = cPosUlocal;
    posFlocal = cPosFlocal;
    posUglobal = cPosUglobal;
    posFglobal = cPosFglobal;
    posUres = cPosUres;
    posFres = cPosFres;
    posKp = cPosKp;
    posKpc = cPosKpc;
// 12 Negative U and F
    negUy = cNegUy;
    negFy = cNegFy;
    negUcap = cNegUcap;
    negFcap = cNegFcap;
    negUlocal = cNegUlocal;
    negFlocal = cNegFlocal;
    negUglobal = cNegUglobal;
    negFglobal = cNegFglobal;
    negUres = cNegUres;
    negFres = cNegFres;
    negKp = cNegKp;
    negKpc = cNegKpc;
// 2 Pinching
    Fpinch = cFpinch;
    Upinch = cUpinch;
// 3 State Variables
    Ui = cUi;
    Fi = cFi;
// 2 Stiffness
    Kreload = cKreload;
    Kunload = cKunload;
// 2 Energy
    engAcml = cEngAcml;
    engDspt = cEngDspt;
// 2 Flag
    Failure_Flag = cFailure_Flag;
    Branch = cBranch;
    return 0;
}

int IMKPinching::revertToStart(void)
{
    /////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////\\
    //////////////////////////////////////////////////////////////////// ONE TIME CALCULATIONS ////////////////////////////////////////////////////////////////////\\
    //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////*/
// 14 Initial Values
    posUy_0 = posFy_0 / Ke;
    posUcap_0 = posUy_0 + posUp_0;
    posFcap_0 = posFcapFy_0*posFy_0;
    posKp_0 = (posFcap_0 - posFy_0) / posUp_0;
    posKpc_0 = posFcap_0 / posUpc_0;
    negUy_0 = negFy_0 / Ke;
    negUcap_0 = negUy_0 + negUp_0;
    negFcap_0 = negFcapFy_0*negFy_0;
    negKp_0 = (negFcap_0 - negFy_0) / negUp_0;
    negKpc_0 = negFcap_0 / negUpc_0;
    engRefS = LAMBDA_S * posFy_0;
    engRefC = LAMBDA_C * posFy_0;
    engRefA = LAMBDA_A * posFy_0;
    engRefK = LAMBDA_K * posFy_0;
// 12 Positive U and F
    posUy = cPosUy = posUy_0;
    posFy = cPosFy = posFy_0;
    posUcap = cPosUcap = posUcap_0;
    posFcap = cPosFcap = posFcap_0;
    posUlocal = cPosUlocal = posUy_0;
    posFlocal = cPosFlocal = posFy_0;
    posUglobal = cPosUglobal = posUy_0;
    posFglobal = cPosFglobal = posFy_0;
    posFres = cPosFres = posFy_0*posFresFy_0;
    posKp = cPosKp =  posKp_0;
    posKpc = cPosKpc = -posKpc_0;
    posUres = cPosUres = (posFres - posFcap) / posKpc + posUcap;
// 12 Negative U and F
    negUy = cNegUy = -negUy_0;
    negFy = cNegFy = -negFy_0;
    negUcap = cNegUcap = -negUcap_0;
    negFcap = cNegFcap = -negFcap_0;
    negUlocal = cNegUlocal = -negUy_0;
    negFlocal = cNegFlocal = -negFy_0;
    negUglobal = cNegUglobal = -negUy_0;
    negFglobal = cNegFglobal = -negFy_0;
    negFres = cNegFres = -negFy_0*negFresFy_0;
    negKp = cNegKp =  negKp_0;
    negKpc = cNegKpc = -negKpc_0;
    negUres = cNegUres = (negFres - negFcap) / negKpc + negUcap;
// 3 State Values
    Ui = cUi = 0;
    Fi = cFi = 0;
// 2 Stiffness
    Kreload = cKreload = Ke;
    Kunload = cKunload = Ke;
    KgetTangent = Ke;
// 2 Energy
    engAcml = cEngAcml = 0.0;
    engDspt = cEngDspt = 0.0;
// 2 Flag
    Failure_Flag = cFailure_Flag = false;
    Branch = cBranch = 0;
// 2 Pinching
    Fpinch = cFpinch = 0.0;
    Upinch = cUpinch = 0.0;
    return 0;
}

UniaxialMaterial *
IMKPinching::getCopy()
{
    IMKPinching *theCopy = new IMKPinching(this->getTag(), Ke,
        posUy_0, posUcap_0, posUu_0, posFy_0, posFcapFy_0, posFresFy_0,
        negUy_0, negUcap_0, negUu_0, negFy_0, negFcapFy_0, negFresFy_0,
        LAMBDA_S, LAMBDA_C, LAMBDA_A, LAMBDA_K, c_S, c_C, c_A, c_K, D_pos, D_neg, kappaF, kappaD);

    *theCopy = *this;

    return theCopy;
}


void 
IMKPinching::Print(OPS_Stream &s, int flag)
{
    if (flag == OPS_PRINT_PRINTMODEL_JSON) {
        this->UniaxialMaterial::Print(s, flag);
    }
    else
        s << "IMKPinching tag: " << this->getTag() << "\n";
}
