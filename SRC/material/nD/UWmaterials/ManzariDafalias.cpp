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
                                                                        
// Written: Alborz Ghofrani, Pedro Arduino
//            May 2013, University of Washington
// Last Modified: May 2019, Long Chen
// Description: This file contains the implementation for the ManzariDafalias class.

#include <ManzariDafalias.h>
#include <Voigt.hpp>
#include <ManzariDafalias3D.h>
#include <ManzariDafaliasPlaneStrain.h>
#include <MaterialResponse.h>

#include <string.h>

using namespace OpenSees;

#if defined(_WIN32) || defined(_WIN64)
#include <algorithm>
#define fmax std::max
#define fmin std::min
#endif

#define INT_MAXENE_MFE    0
#define INT_ModifiedEuler 1
#define INT_BackwardEuler 2
#define INT_RungeKutta    3
#define INT_MAXENE_FE     4
#define INT_ForwardEuler  5
#define INT_MAXENE_RK     6
#define INT_MAXSTR_MFE    7
#define INT_MAXSTR_RK     8
#define INT_MAXSTR_FE     9
#define INT_RungeKutta45  45 // By Jose Abell @ UANDES

const double        ManzariDafalias::root23          = sqrt(2.0/3.0);
const double        ManzariDafalias::maxStrainInc    = 1e-5;
const char unsigned ManzariDafalias::mMaxSubStep     = 10;
char  unsigned      ManzariDafalias::mElastFlag      = 1;

Vector              ManzariDafalias::mI1(6);
Matrix              ManzariDafalias::mIIco(6,6);
Matrix              ManzariDafalias::mIIcon(6,6);
Matrix              ManzariDafalias::mIImix(6,6);
Matrix              ManzariDafalias::mIIvol(6,6);
Matrix              ManzariDafalias::mIIdevCon(6,6);
Matrix              ManzariDafalias::mIIdevMix(6,6);
Matrix              ManzariDafalias::mIIdevCo(6,6);
ManzariDafalias::initTensors ManzariDafalias::initTensorOps;



// full constructor
ManzariDafalias::ManzariDafalias(int tag, double G0, double nu, 
    double e_init, double Mc, double c, double lambda_c, double e0, double ksi,
    double P_atm, double m, double h0, double ch, double nb, double A0, double nd,
    double z_max, double cz, double mDen, int integrationScheme, int tangentType, 
    int JacoType, double TolF, double TolR): NDMaterial(tag,ND_TAG_ManzariDafalias),
    mEpsilon(6), 
    mEpsilon_n(6),
    mEpsilonE(6),
    mEpsilonE_n(6),
    mSigma(6),
    mSigma_n(6),
    mAlpha(6),
    mAlpha_n(6),
    mAlpha_in(6),
    mAlpha_in_n(6),
    mFabric(6),
    mFabric_n(6),
    mCe(6,6),
    mCep(6,6),
    mCep_Consistent(6,6)
{
    m_G0        = G0;
    m_nu        = nu;
    m_e_init    = e_init;
    m_Mc        = Mc;
    m_c         = c;
    m_lambda_c  = lambda_c;
    m_e0        = e0;
    m_ksi       = ksi;
    m_P_atm     = P_atm;
    m_m         = m;
    m_h0        = h0;
    m_ch        = ch;
    m_nb        = nb;
    m_A0        = A0;
    m_nd        = nd;
    m_z_max     = z_max;
    m_cz        = cz;

    massDen                = mDen;
    mTolF                  = TolF;
    mTolR                  = TolR;
    mJacoType              = JacoType;
    mScheme                = integrationScheme;
    mTangType              = tangentType;
    mIter                  = 0;
    mUseElasticTan         = false;
    mStressCorrectionInUse = true;
    
    initialize();
}

// full constructor
ManzariDafalias::ManzariDafalias(int tag, int classTag, double G0, double nu, 
    double e_init, double Mc, double c, double lambda_c, double e0, double ksi,
    double P_atm, double m, double h0, double ch, double nb, double A0, double nd,
    double z_max, double cz, double mDen, int integrationScheme, int tangentType, 
    int JacoType, double TolF, double TolR)
: NDMaterial(tag, classTag),
    mEpsilon(6), 
    mEpsilon_n(6),
    mEpsilonE(6),
    mEpsilonE_n(6),
    mSigma(6),
    mSigma_n(6),
    mAlpha(6),
    mAlpha_n(6),
    mAlpha_in(6),
    mAlpha_in_n(6),
    mFabric(6),
    mFabric_n(6),
    mCe(6,6),
    mCep(6,6),
    mCep_Consistent(6,6)
{
    m_G0        = G0;
    m_nu        = nu;
    m_e_init    = e_init;
    m_Mc        = Mc;
    m_c         = c;
    m_lambda_c  = lambda_c;
    m_e0        = e0;
    m_ksi       = ksi;
    m_P_atm     = P_atm;
    m_m         = m;
    m_h0        = h0;
    m_ch        = ch;
    m_nb        = nb;
    m_A0        = A0;
    m_nd        = nd;
    m_z_max     = z_max;
    m_cz        = cz;

    massDen                = mDen;
    mTolF                  = TolF;
    mTolR                  = TolR;
    mJacoType              = JacoType;
    mScheme                = integrationScheme;
    mTangType              = tangentType;
    mIter                  = 0;
    mUseElasticTan         = false;
    mStressCorrectionInUse = true;
    
    initialize();
}


// specific-type full constructor... needed in parallel mode [J.Abell jaabell@miuandes.cl]
ManzariDafalias ::ManzariDafalias(int classTag) 
    : NDMaterial(0, classTag),
    mEpsilon(6), 
    mEpsilon_n(6),
    mEpsilonE(6),
    mEpsilonE_n(6),
    mSigma(6),
    mSigma_n(6),
    mAlpha(6),
    mAlpha_n(6),
    mAlpha_in(6),
    mAlpha_in_n(6),
    mFabric(6),
    mFabric_n(6),
    mCe(6,6),
    mCep(6,6),
    mCep_Consistent(6,6)
{
    m_G0        = 0.0;
    m_nu        = 0.0;
    m_e_init    = 0.0;
    m_Mc        = 0.0;
    m_c         = 0.0;
    m_lambda_c  = 0.0;
    m_e0        = 0.0;
    m_ksi       = 0.0;
    m_P_atm     = 0.0;
    m_m         = 0.0;
    m_h0        = 0.0;
    m_ch        = 0.0;
    m_nb        = 0.0;
    m_A0        = 0.0;
    m_nd        = 0.0;
    m_z_max     = 0.0;
    m_cz        = 0.0;

    massDen      = 0.0;
    mTolF        = 1.0e-7;
    mTolR        = 1.0e-7;
    mJacoType    = 1;
    mScheme      = 2;
    mTangType    = 2;
    mIter        = 0;
    mUseElasticTan= false;
    mStressCorrectionInUse = true;
    
    mElastFlag = 0;

    this->initialize();
}



// null constructor
ManzariDafalias ::ManzariDafalias() 
    : NDMaterial(0, ND_TAG_ManzariDafalias),
    mEpsilon(6), 
    mEpsilon_n(6),
    mEpsilonE(6),
    mEpsilonE_n(6),
    mSigma(6),
    mSigma_n(6),
    mAlpha(6),
    mAlpha_n(6),
    mAlpha_in(6),
    mAlpha_in_n(6),
    mFabric(6),
    mFabric_n(6),
    mCe(6,6),
    mCep(6,6),
    mCep_Consistent(6,6)
{
    m_G0        = 0.0;
    m_nu        = 0.0;
    m_e_init    = 0.0;
    m_Mc        = 0.0;
    m_c         = 0.0;
    m_lambda_c  = 0.0;
    m_e0        = 0.0;
    m_ksi       = 0.0;
    m_P_atm     = 0.0;
    m_m         = 0.0;
    m_h0        = 0.0;
    m_ch        = 0.0;
    m_nb        = 0.0;
    m_A0        = 0.0;
    m_nd        = 0.0;
    m_z_max     = 0.0;
    m_cz        = 0.0;

    massDen                = 0.0;
    mTolF                  = 1.0e-7;
    mTolR                  = 1.0e-7;
    mJacoType              = 1;
    mScheme                = 2;
    mTangType              = 2;
    mIter                  = 0;
    mUseElasticTan         = false;
    mStressCorrectionInUse = true;
    
    this->initialize();
}

// destructor
ManzariDafalias::~ManzariDafalias()
{
}

NDMaterial*
ManzariDafalias::getCopy(const char *type)
{
    if (strcmp(type,"PlaneStrain2D") == 0 || strcmp(type,"PlaneStrain") == 0) {
        ManzariDafaliasPlaneStrain *clone;
        clone = new ManzariDafaliasPlaneStrain(this->getTag(), m_G0,  m_nu,  m_e_init,  m_Mc,  
                       m_c, m_lambda_c,  m_e0,  m_ksi,  m_P_atm, m_m, m_h0, m_ch, m_nb, m_A0, 
                       m_nd, m_z_max, m_cz, massDen, mScheme, mTangType, mJacoType, mTolF, mTolR);
        return clone;
    }
    else if (strcmp(type,"ThreeDimensional")==0 || strcmp(type,"3D") ==0) {
        ManzariDafalias3D *clone;
             clone = new ManzariDafalias3D(this->getTag(), m_G0,  m_nu,  m_e_init,  m_Mc,  m_c, m_lambda_c,
                         m_e0,  m_ksi,  m_P_atm, m_m, m_h0, m_ch, m_nb, m_A0, m_nd, m_z_max, m_cz, massDen, 
                         mScheme, mTangType, mJacoType, mTolF, mTolR);
        return clone;
    }
    else {
        opserr << "ManzariDafalias::getCopy failed to get copy: " << type << endln;
        return nullptr;
    }
}

int 
ManzariDafalias::commitState()
{
    Vector n(6), d(6), b(6), R(6);
    double cos3Theta, h, psi, aB, aD, b0, A, D, B, C;

    mAlpha_in_n = mAlpha_in;

    mSigma_n    = mSigma;
    mEpsilon_n  = mEpsilon;
    mEpsilonE_n = mEpsilonE;
    mAlpha_n    = mAlpha;
    mFabric_n   = mFabric;
    mDGamma_n   = mDGamma;
    mVoidRatio  = m_e_init - (1 + m_e_init) * GetTrace(mEpsilon);

	// This is needed for the ManzariDafaliasRO subclass
    GetStateDependent(mSigma, mAlpha, mFabric, mVoidRatio, mAlpha_in, 
              n, d, b, cos3Theta, h, psi, aB, aD, b0, A, D, B, C, R);
    this->GetElasticModuli(mSigma, mVoidRatio, mK, mG, D);

//      double q = sqrt(1.5 * DoubleDot2_2_Contr(GetDevPart(mSigma), GetDevPart(mSigma)));
//      double p = one3*GetTrace(mSigma);
//      opserr << "Committed stress (tag = " << this->getTag() << ") = " << mSigma << "Yield = " << GetF(mSigma, mAlpha) << endln << "p = " << p << ", q = " << q << ", eta = " << q/p << endln;
 

    if (GetTrace(mSigma) > 0.01 * m_P_atm)
        mUseElasticTan = false;

    return 0;
}

int 
ManzariDafalias::revertToLastCommit()
{
    // need to be added
    return 0;
}

int 
ManzariDafalias::revertToStart()
{
    // added: C.McGann, U.Washington for InitialStateAnalysis
    if (ops_InitialStateAnalysis) {
        // do nothing, keep state variables from last step
    } else {
        // normal call for revertToStart (not initialStateAnalysis)
        this->initialize();
    }

    return 0;
}



Response*
ManzariDafalias::setResponse (const char **argv, int argc, OPS_Stream &output)
{
    if (strcmp(argv[0],"stress") == 0 || strcmp(argv[0],"stresses") == 0)
        return new MaterialResponse(this, 1, this->getStress());
    else if (strcmp(argv[0],"strain") == 0 || strcmp(argv[0],"strains") == 0)
        return new MaterialResponse(this, 2, this->getStrain());
    else if (strcmp(argv[0], "state") == 0)
        return new MaterialResponse(this, 3, this->getState());
    else if (strcmp(argv[0], "alpha") == 0 || strcmp(argv[0],"backstressratio") == 0)
        return new MaterialResponse(this, 4, this->getAlpha());
    else if (strcmp(argv[0], "fabric") == 0)
        return new MaterialResponse(this, 5, this->getFabric());
    else if (strcmp(argv[0], "alpha_in") == 0 || strcmp(argv[0],"alphain") == 0)
        return new MaterialResponse(this, 6, this->getAlpha_in());
    else if (strcmp(argv[0], "elasticstrains") == 0 || strcmp(argv[0],"estrains") == 0)
    {    
        return new MaterialResponse(this, 7, this->getEStrain());
    }
    else if (strcmp(argv[0], "plasticstrains") == 0 || strcmp(argv[0],"pstrains") == 0)
    {
        return new MaterialResponse(this, 8, this->getPStrain());
    }
    else
        return 0;
}

int
ManzariDafalias::getResponse(int responseID, Information &info)
{
    switch (responseID) {
        case -1:
            return -1;
        case 1:
            return info.setVector(this->getStress());

        case 2:
            return info.setVector(this->getStrain());

        case 3:
            return info.setVector(this->getState());

        case 4:
            return info.setVector(this->getAlpha());

        case 5:
            return info.setVector(this->getFabric());

        case 6:
            return info.setVector(this->getAlpha_in());

        case 7:// elasticstrains
            return info.setVector(this->getEStrain());

        case 8:// plasticstrains
            return info.setVector(this->getPStrain());
        default:
            return -1;
    }
}

int
ManzariDafalias::setParameter(const char **argv, int argc, Parameter &param)
{
    if (argc < 2)
        return -1;

    int theMaterialTag;
    theMaterialTag = atoi(argv[1]);

    if (theMaterialTag == this->getTag()) {

        if (strcmp(argv[0],"updateMaterialStage") == 0) {     // enforce elastic/elastoplastic response
            return param.addObject(1, this);
        }
        else if (strcmp(argv[0],"materialState") == 0) {     // enforce elastic/elastoplastic response
            return param.addObject(5, this);
        }
        else if (strcmp(argv[0],"IntegrationScheme") == 0) { // change integration scheme (Explicit/Implicit)
            return param.addObject(2, this);
        }
        else if (strcmp(argv[0],"Jacobian") == 0) {          // change type of Jacobian used for newton iterations
            return param.addObject(3, this);
        }
        else if ((strcmp(argv[0],"refShearModulus") == 0) ||
                 (strcmp(argv[0],"ShearModulus") == 0))    {   // change G0
            return param.addObject(6, this);
        }
        else if (strcmp(argv[0],"poissonRatio") == 0) {      // change nu
            return param.addObject(7, this);
        }
        else if (strcmp(argv[0],"voidRatio") == 0) {        // change e_init
            return param.addObject(8, this);
        }
        else if (strcmp(argv[0],"stressCorrection") == 0) {        // change stress correction state
            return param.addObject(9, this);
        }
    }
    return -1;
}

int
ManzariDafalias::updateParameter(int responseID, Information &info)
{
    // called updateMaterialStage in tcl file
    if (responseID == 1) {
        mElastFlag = info.theInt;
        if (mElastFlag == 1)
            Elastic2Plastic();
    }
    // called materialState in tcl file
    else if (responseID == 5) {
        mElastFlag = (int)info.theDouble;
        if (mElastFlag == 1)
            Elastic2Plastic();
    }
    // called update IntegrationScheme
    else if (responseID == 2) {
        mScheme = (int)info.theDouble;
    }
    // called update Jacobian
    else if (responseID == 3) {
        mJacoType = (int)info.theDouble;
    }
    // called update refShearModulus
    else if (responseID == 6) {
        m_G0 = info.theDouble;
    }
    // called update poissonRatio
    else if (responseID == 7) {
        m_nu = info.theDouble;
    }
    // called update voidRatio
    else if (responseID == 8) {
        double eps_v = GetTrace(mEpsilon);
        m_e_init = (info.theDouble + eps_v) / (1 - eps_v);
    }
	// flag to apply stress correction
    else if (responseID == 9) {
        mStressCorrectionInUse = (info.theInt == 0) ? false : true;
    }
    else {
            return -1;
    }
    
    return 0;
}


// Initialize Manzari Dafalias Material
void 
ManzariDafalias::initialize()
{
    // set Initial Ce with p = p_atm
    Vector mSig(6);
    mSig(0) = m_P_atm;
    mSig(1) = m_P_atm;
    mSig(2) = m_P_atm;

    // set minimum allowable p
    m_Pmin      = 1.0e-4 * m_P_atm;
    m_Presidual = 1.0e-2 * m_P_atm;

    // strain and stress terms
    mEpsilon.Zero();
    mEpsilon_n.Zero();
    mSigma.Zero();
    mSigma_n.Zero();

    mEpsilonE.Zero();
    mAlpha.Zero();
    mAlpha_n.Zero();
    mAlpha_in.Zero();
    mAlpha_in_n.Zero();
    mDGamma = 0.0;
    mFabric.Zero();
    mFabric_n.Zero();
    mVoidRatio = m_e_init;

    // calculate initial stiffness parameters
    GetElasticModuli(mSig,mVoidRatio,mK,mG);
    GetStiffness(mCe, mK,mG);
    mCep = mCe;
    mCep_Consistent = mCe;

    // calculate machine epsilon (used for FDM Jacobian)
    mEPS = machineEPS();

    mUseElasticTan = false;
}

//send back the state parameters to the recorders
const Vector 
ManzariDafalias::getState() const
 {
     Vector result(26);
     result.Assemble(mEpsilonE,0,1.0);
     result.Assemble(mAlpha,6,1.0);
     result.Assemble(mFabric,12,1.0);
     result.Assemble(mAlpha_in_n,18,1.0);
     result(24) = mVoidRatio;
     result(25) = mDGamma;

     return result;
 }

//send back alpha tensor
const Vector
ManzariDafalias::getAlpha() const
{
    return mAlpha;
}

//send back fabric tensor
const Vector
ManzariDafalias::getFabric() const
{
    return mFabric;
}

//send back alpha_in tensor
const Vector
ManzariDafalias::getAlpha_in() const
{
    return mAlpha_in_n;
}


void ManzariDafalias::integrate() 
{
    // update alpha_in in case of unloading
	// I assume full elastic step and check if the new stress direction is "dramatically" 
	// different from the stress path (in reference to the center of the yield surface). 
	// Another method is to use the change in the stress direction.
    Vector trialDirection(6), tmp(6);
	// trialDirection = GetNormalToYield(mSigma_n + mCe*(mEpsilon - mEpsilon_n), mAlpha_n);
	// trialDirection = mCe * (mEpsilon - mEpsilon_n);
	tmp = mEpsilon; tmp -= mEpsilon_n;
	trialDirection = mCe * tmp;

    // if (DoubleDot2_2_Contr(mAlpha_n - mAlpha_in_n, trialDirection) < 0.0)
	tmp = mAlpha_n; tmp -= mAlpha_in_n;
	if (DoubleDot2_2_Contr(tmp, trialDirection) < 0.0)
        mAlpha_in = mAlpha_n;
    else
        mAlpha_in = mAlpha_in_n;

    // Force elastic response
    if (mElastFlag == 0) {
        elastic_integrator(mSigma_n, mEpsilon_n, mEpsilonE_n, mEpsilon, mEpsilonE, mSigma, mAlpha, 
                mVoidRatio, mG, mK, mCe, mCep, mCep_Consistent);
    } 
    // ElastoPlastic response
    else {  
        // implicit schemes
        if (mScheme == INT_BackwardEuler)
            BackwardEuler_CPPM(mSigma_n, mEpsilon_n, mEpsilonE_n, mAlpha_n, mFabric_n, mAlpha_in,
                mEpsilon, mEpsilonE, mSigma, mAlpha, mFabric, mDGamma, mVoidRatio, mG, 
                mK, mCe, mCep, mCep_Consistent);
        // explicit schemes
        else
            explicit_integrator(mSigma_n, mEpsilon_n, mEpsilonE_n, mAlpha_n, mFabric_n, mAlpha_in,
                mEpsilon, mEpsilonE, mSigma, mAlpha, mFabric, mDGamma, mVoidRatio, mG, 
                mK, mCe, mCep, mCep_Consistent);
    }
}

void 
ManzariDafalias::elastic_integrator(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
        const Vector& NextStrain, Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha,
        double& NextVoidRatio, double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) const
{    
    Vector dStrain(6);
    
    // calculate elastic response
    // dStrain               = NextStrain - CurStrain;
	dStrain = NextStrain; dStrain -= CurStrain;
    NextVoidRatio         = m_e_init - (1 + m_e_init) * GetTrace(NextStrain);
    // NextElasticStrain     = CurElasticStrain + dStrain;
	NextElasticStrain = CurElasticStrain; NextElasticStrain += dStrain;
    GetElasticModuli(CurStress, NextVoidRatio, K, G); 
    GetStiffness(aC, K, G); aCep_Consistent = aCep = aC;
    // NextStress            = CurStress + DoubleDot4_2(aC,dStrain);
	Vector dStress(6); DoubleDot4_2(dStress, aC, dStrain);
	NextStress = CurStress; NextStress += dStress;

    //update State variables
    double p = one3 * GetTrace(NextStress)+ m_Presidual;
    if (p > small) {
        Vector devPartTmp0(6); GetDevPart(devPartTmp0, NextStress);
        NextAlpha = devPartTmp0 / p;
    }
    return;
}


void 
ManzariDafalias::explicit_integrator(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
        const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
        Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
        double& NextDGamma, double& NextVoidRatio,  double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) 
{    
    // function pointer to the integration scheme
    void (ManzariDafalias::*exp_int) (const Vector& , const Vector& , const Vector& , const Vector& , const Vector& , const Vector& , 
        const Vector& ,    Vector& , Vector& , Vector& , Vector& , double& , double& ,  double& , double& , 
        Matrix& , Matrix& , Matrix& ) ;
    
    switch (mScheme) {
        case INT_ForwardEuler     :    // Forward Euler
            exp_int = &ManzariDafalias::ForwardEuler;
            break;

        case INT_ModifiedEuler    :    // Modified Euler with error control
            exp_int = &ManzariDafalias::ModifiedEuler;
            break;

        case INT_RungeKutta       :    // Runge Kutta 4th order
            exp_int = &ManzariDafalias::RungeKutta4;
            break;

        case INT_RungeKutta45        :    // Runge Kutta 45 with error control after Sloan (J. Abell @ UANDES added)
            exp_int = &ManzariDafalias::RungeKutta45;
            break;        

        case INT_MAXSTR_FE        :    // Forward Euler constraining maximum strain increment
        case INT_MAXSTR_MFE       :    // Modified Euler constraining maximum strain increment
        case INT_MAXSTR_RK        :    // Runge-Kutta 4-th order constraining maximum strain increment
            exp_int = &ManzariDafalias::MaxStrainInc;
            break;

        case INT_MAXENE_FE        :    // Forward Euler constraining maximum energy increment
        case INT_MAXENE_MFE       :    // Modified Euler constraining maximum energy increment
        case INT_MAXENE_RK        :    //  Runge-Kutta 4-th order constraining maximum energy increment
            exp_int = &ManzariDafalias::MaxEnergyInc;
            break;
            
        default :
            exp_int = &ManzariDafalias::ModifiedEuler;
            break;
    }
    double elasticRatio, p, pn, f, fn;
    Vector dSigma(6), dStrain(6), dElasStrain(6);
    bool   p_tr_pos = true;

    NextVoidRatio          = m_e_init - (1 + m_e_init) * GetTrace(NextStrain);
    // dStrain                = NextStrain - CurStrain;
	dStrain = NextStrain; dStrain -= CurStrain;
	// NextElasticStrain     = CurElasticStrain + dStrain;
	NextElasticStrain = CurElasticStrain; NextElasticStrain += dStrain;
    GetStiffness(aC, K, G);
    DoubleDot4_2(dSigma, aC, dStrain);
    // NextStress             = CurStress + dSigma;
	NextStress = CurStress; NextStress += dSigma;
    f                      = GetF(NextStress, CurAlpha);
    p                      = one3 * GetTrace(NextStress) + m_Presidual;

    if (p < m_Presidual)
        p_tr_pos = false;

    if (p_tr_pos && (f <= mTolF))
    {
        // This is a pure elastic loading/unloading
        NextAlpha         = CurAlpha;
        NextFabric        = CurFabric;
        NextDGamma        = 0;
        aCep_Consistent = aCep = aC;

        return;

    } else {
        fn = GetF(CurStress, CurAlpha);
        pn = one3 * GetTrace(CurStress) + m_Presidual;
        if (pn < m_Presidual)
        {
            if (debugFlag) 
                opserr << "Manzari Dafalias (tag = " << this->getTag() << ") : p_n < 0, This should have not happened!" << endln;
            NextStress = m_Pmin * mI1;
            NextAlpha.Zero();
            return;
        }
        
        if (fn > mTolF)
        {
            // This is an illegal stress state! This shouldn't happen.
            if (debugFlag) opserr << "stress state outside the yield surface!" << endln;
            if (debugFlag) opserr << "ManzariDafalias : Encountered an illegal stress state! Tag: " << this->getTag() << endln;
            if (debugFlag) opserr << "                  f = " << GetF(CurStress, CurAlpha) << endln;
            (this->*exp_int)(CurStress, CurStrain, CurElasticStrain, CurAlpha, CurFabric, alpha_in, NextStrain, NextElasticStrain, NextStress, NextAlpha, 
                    NextFabric, NextDGamma, NextVoidRatio, G, K, aC, aCep, aCep_Consistent);

        } else if (fn < -mTolF) {
            // This is a transition from elastic to plastic
            elasticRatio = IntersectionFactor(CurStress, CurStrain, NextStrain, CurAlpha, 0.0, 1.0);
            // dSigma         = DoubleDot4_2(aC, elasticRatio*(NextStrain - CurStrain));
			dElasStrain = dStrain; dElasStrain *= elasticRatio;
			DoubleDot4_2(dSigma, aC, dElasStrain);
            // (this->*exp_int)(CurStress + dSigma, CurStrain + elasticRatio*(NextStrain - CurStrain), CurElasticStrain + elasticRatio*(NextStrain - CurStrain),
            //     CurAlpha, CurFabric, alpha_in, NextStrain, NextElasticStrain, NextStress, NextAlpha, NextFabric, NextDGamma, NextVoidRatio,
            //     G, K, aC, aCep, aCep_Consistent);
			(this->*exp_int)(CurStress + dSigma, CurStrain + dElasStrain, CurElasticStrain + dElasStrain,
				CurAlpha, CurFabric, alpha_in, NextStrain, NextElasticStrain, NextStress, NextAlpha, NextFabric, NextDGamma, NextVoidRatio,
				G, K, aC, aCep, aCep_Consistent);

        } else if (fabs(fn) < mTolF) {

            Vector normal(6); GetNormalToYield(normal, CurStress, CurAlpha);
            if (DoubleDot2_2_Contr(normal,dSigma)/(GetNorm_Contr(dSigma) == 0 ? 1.0 : GetNorm_Contr(dSigma)) > (- sqrt(mTolF))) {
                // This is a pure plastic step
                (this->*exp_int)(CurStress, CurStrain, CurElasticStrain, CurAlpha, CurFabric, alpha_in, NextStrain, NextElasticStrain, NextStress, NextAlpha, 
                    NextFabric, NextDGamma, NextVoidRatio, G, K, aC, aCep, aCep_Consistent);
            } else {
                // This is an elastic unloding followed by plastic loading
                elasticRatio = IntersectionFactor_Unloading(CurStress, CurStrain, NextStrain, CurAlpha);
                // dSigma         = DoubleDot4_2(aC, elasticRatio*(NextStrain - CurStrain));
				dElasStrain = dStrain; dElasStrain *= elasticRatio;
				DoubleDot4_2(dSigma, aC, dElasStrain);
                // (this->*exp_int)(CurStress + dSigma, CurStrain + elasticRatio*(NextStrain - CurStrain), CurElasticStrain + elasticRatio*(NextStrain - CurStrain),
                //     CurAlpha, CurFabric, alpha_in, NextStrain, NextElasticStrain, NextStress, NextAlpha, NextFabric, NextDGamma, NextVoidRatio,
                //     G, K, aC, aCep, aCep_Consistent);
				(this->*exp_int)(CurStress + dSigma, CurStrain + dElasStrain, CurElasticStrain + dElasStrain,
					CurAlpha, CurFabric, alpha_in, NextStrain, NextElasticStrain, NextStress, NextAlpha, NextFabric, NextDGamma, NextVoidRatio,
					G, K, aC, aCep, aCep_Consistent);
            }
        }
    }
}


void 
ManzariDafalias::MaxStrainInc(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
        const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
        Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric, 
        double& NextDGamma, double& NextVoidRatio,  double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) 
{
    static_cast<const ManzariDafalias*>(this)->MaxStrainInc(CurStress, CurStrain, CurElasticStrain,
        CurAlpha, CurFabric, alpha_in, NextStrain, NextElasticStrain, NextStress, NextAlpha, NextFabric,
        NextDGamma, NextVoidRatio, G, K, aC, aCep, aCep_Consistent);
}

void
ManzariDafalias::MaxStrainInc(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
        const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
        Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
        double& NextDGamma, double& NextVoidRatio,  double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) const
{        
    // function pointer to the integration scheme
    void (ManzariDafalias::*exp_int) (const Vector& , const Vector& , const Vector& , const Vector& , const Vector& , const Vector& , 
        const Vector& ,    Vector& , Vector& , Vector& , Vector& , double& , double& ,  double& , double& , 
        Matrix& , Matrix& , Matrix& ) const;
    
    switch (mScheme) {
        case INT_MAXSTR_FE    : // Forward Euler constraining maximum strain increment
            exp_int = &ManzariDafalias::ForwardEuler;
            break;

        default :
            exp_int = &ManzariDafalias::ForwardEuler;
            break;
    }
    
    NextDGamma = 0;

    Vector StrainInc(6); StrainInc = NextStrain - CurStrain;
    double maxInc = StrainInc(0);
    for(int ii=1; ii < 6; ii++)
        if(fabs(StrainInc(ii)) > fabs(maxInc)) 
            maxInc = StrainInc(ii);
    if (fabs(maxInc) > maxStrainInc){
        int numSteps = (int)floor(fabs(maxInc) / maxStrainInc) + 1;
        StrainInc = (NextStrain - CurStrain) / numSteps;    
    
        Vector cStress(6), cStrain(6), cAlpha(6), cFabric(6), cAlpha_in(6), cEStrain(6);
        Vector nStrain(6) ,nEStrain(6), nStress(6), nAlpha(6), nFabric(6), nAlpha_in(6);
        Matrix nCe(6,6), nCep(6,6), nCepC(6,6);
        double nDGamma, nVoidRatio, nG, nK;
                
        // create temporary variables
        cStress = CurStress; cStrain = CurStrain; cAlpha = CurAlpha; cFabric = CurFabric;
        cAlpha_in = alpha_in; cEStrain = CurElasticStrain;

        
        for(int ii = 1; ii <= numSteps; ii++)
        {
            nStrain = cStrain + StrainInc;

            (this->*exp_int)(cStress, cStrain, cEStrain, cAlpha, cFabric, cAlpha_in, nStrain, 
            nEStrain, nStress, nAlpha, nFabric, nDGamma, nVoidRatio, nG, nK, nCe, nCep, nCepC);

            cStress = nStress; cStrain = nStrain; cAlpha = nAlpha; cFabric = nFabric;
        }

        NextElasticStrain    = nEStrain;
        NextStress            = nStress;
        NextAlpha            = nAlpha;
        NextFabric            = nFabric;

        Vector n(6), d(6), b(6), R(6), dPStrain(6); 
        double Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, B, C, D;
        GetStateDependent(NextStress, NextAlpha, NextFabric, NextVoidRatio, alpha_in, n, d, b, Cos3Theta, h, psi, alphaBtheta, 
                alphaDtheta, b0,A, D, B, C, R);
    
        dPStrain     = CurElasticStrain + (NextStrain - CurStrain) - NextElasticStrain;
        NextDGamma   = dPStrain.Norm() / R.Norm();

        aC    = nCe;
        aCep  = GetElastoPlasticTangent(NextStress, NextDGamma, CurStrain, NextStrain, G, K, B, C, D, h, n, d, b);
        aCep_Consistent = aCep;

    } else {
        (this->*exp_int)(CurStress, CurStrain, CurElasticStrain, CurAlpha, CurFabric, alpha_in, NextStrain,
            NextElasticStrain, NextStress, NextAlpha, NextFabric, NextDGamma, NextVoidRatio, 
            G, K, aC, aCep, aCep_Consistent);
    }
}


void 
ManzariDafalias::MaxEnergyInc(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
        const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
        Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
        double& NextDGamma, double& NextVoidRatio,  double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) 
{    
    // function pointer to the integration scheme
    void (ManzariDafalias::*exp_int) (const Vector& , const Vector& , const Vector& , const Vector& , const Vector& , const Vector& , 
        const Vector& ,    Vector& , Vector& , Vector& , Vector& , double& , double& ,  double& , double& , 
        Matrix& , Matrix& , Matrix& ) ;
    
    switch (mScheme) {
        case INT_MAXENE_FE    : // Forward Euler constraining maximum energy increment
            exp_int = &ManzariDafalias::ForwardEuler;
            break;

        case INT_MAXENE_RK    : // Runge-Kutta 4-th order scheme
            exp_int = &ManzariDafalias::RungeKutta4;
            break;

        case INT_MAXENE_MFE    : // Modified Euler constraining maximum energy increment
            exp_int = &ManzariDafalias::ModifiedEuler;
            break;
            
        default :
            exp_int = &ManzariDafalias::ModifiedEuler;
            break;
    }

    double TolE = 1.0e-4;

    (this->*exp_int)(CurStress, CurStrain, CurElasticStrain, CurAlpha, CurFabric, alpha_in, NextStrain,
            NextElasticStrain, NextStress, NextAlpha, NextFabric, NextDGamma, NextVoidRatio, 
            G, K, aC, aCep, aCep_Consistent);
    
    
    

    if ((DoubleDot2_2_Mixed(NextStrain - CurStrain, NextStress - CurStress) > TolE))     // || (DoubleDot2_2_Mixed(NextStress - CurStress, NextStress - CurStress) > TolE))
    {
        if (debugFlag) opserr << "******* Energy Inc > tol --> use sub-stepping" << endln;
        Vector StrainInc(6); StrainInc = NextStrain - CurStrain;
        StrainInc = (NextStrain - CurStrain) / 2;    
    
        Vector cStress(6), cStrain(6), cAlpha(6), cFabric(6), cAlpha_in(6), cEStrain(6);
        Vector nStrain(6) ,nEStrain(6), nStress(6), nAlpha(6), nFabric(6), nAlpha_in(6);
        Matrix nCe(6,6), nCep(6,6), nCepC(6,6);
        double nDGamma, nVoidRatio, nG, nK;
        Vector n(6), d(6), b(6), R(6), dPStrain(6); 
        //double Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, B, C, D;
                
        // create temporary variables
        cStress = CurStress; cStrain = CurStrain; cAlpha = CurAlpha; cFabric = CurFabric;
        cAlpha_in = alpha_in; cEStrain = CurElasticStrain;

        
        for(int ii=1; ii <= 2; ii++)
        {
            nStrain = cStrain + StrainInc;

            (this->*exp_int)(cStress, cStrain, cEStrain, cAlpha, cFabric, cAlpha_in, nStrain, 
            nEStrain, nStress, nAlpha, nFabric, nDGamma, nVoidRatio, nG, nK, nCe, nCep, nCepC);

            cStress = nStress; cStrain = nStrain; cAlpha = nAlpha; cFabric = nFabric;
        }

        NextElasticStrain    = nEStrain;
        NextStress            = nStress;
        NextAlpha            = nAlpha;
        NextFabric            = nFabric;
        
        //GetStateDependent(NextStress, NextAlpha, NextFabric, NextVoidRatio, alpha_in, n, d, b, Cos3Theta, h, psi, alphaBtheta, 
        //        alphaDtheta, b0, A, D, B, C, R);
        //
        //dPStrain     = CurElasticStrain + (NextStrain - CurStrain) - NextElasticStrain;
        //NextDGamma   = dPStrain.Norm() / (R.Norm() == 0 ? 1.0 : R.Norm());
        //GetElasticModuli(NextStress, NextVoidRatio, K, G);
        //aC = GetStiffness(K, G);
        //aCep = GetElastoPlasticTangent(NextStress, NextDGamma, CurStrain, NextStrain, G, K, B, C, D, h, n, d, b);
        //aCep_Consistent = aCep;
        aC = nCe;
        aCep = nCep;
        aCep_Consistent = nCepC;
    }
}


void 
ManzariDafalias::ForwardEuler(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
        const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
        Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
        double& NextDGamma, double& NextVoidRatio,  double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) 
{
    static_cast<const ManzariDafalias*>(this)->ForwardEuler(CurStress, CurStrain, CurElasticStrain,
        CurAlpha, CurFabric, alpha_in, NextStrain, NextElasticStrain, NextStress, NextAlpha, NextFabric,
        NextDGamma, NextVoidRatio, G, K, aC, aCep, aCep_Consistent);
}

void
ManzariDafalias::ForwardEuler(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
        const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
        Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
        double& NextDGamma, double& NextVoidRatio,  double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) const
{    
    double CurVoidRatio = m_e_init - (1 + m_e_init) * GetTrace(CurStrain);
    NextVoidRatio     = m_e_init - (1 + m_e_init) * GetTrace(NextStrain);
    NextElasticStrain = CurElasticStrain + (NextStrain - CurStrain);
    GetStiffness(aC, K, G);
    Vector n(6), d(6), b(6), R(6), dPStrain(6); 
    double Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, B, C, D;
    GetStateDependent(CurStress, CurAlpha, CurFabric, CurVoidRatio, alpha_in, n, d, b, Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0,
        A, D, B, C, R);
    double dVolStrain = GetTrace(NextStrain - CurStrain);
    Vector dDevStrain(6); GetDevPart(dDevStrain, NextStrain - CurStrain);
    double p = one3 * GetTrace(CurStress) + m_Presidual;

    Vector r(6);
    if (p > small) {
        Vector devPartTmp2(6); GetDevPart(devPartTmp2, CurStress);
        Vector r = devPartTmp2 / p;
    }

    double Kp = two3 * p * h * DoubleDot2_2_Contr(b, n);
    
    Vector singleDotTmp1(6); SingleDot(singleDotTmp1, n,n);
    Vector singleDotTmp2(6); SingleDot(singleDotTmp2, n,singleDotTmp1);
    double temp4 = (Kp + 2.0*G*(B-C*GetTrace(singleDotTmp2)) 
        - K*D*DoubleDot2_2_Contr(n,r));

    // TODO: if temp4 == 0, the whole step is plastic. Take correct steps here.
    if (fabs(temp4) < small) temp4 = small;

    NextDGamma      = (2.0*G*DoubleDot2_2_Mixed(n,dDevStrain) - K*dVolStrain*DoubleDot2_2_Contr(n,r))/temp4;
    Vector singleDotTmp3(6); SingleDot(singleDotTmp3, n,n);
    auto variantTmp1 = dDevStrain; ToContraviant(variantTmp1, variantTmp1);
    Vector dSigma   = 2.0*G* variantTmp1 + K*dVolStrain*mI1 - Macauley(NextDGamma)*
              (2.0*G*(B*n-C*(singleDotTmp3-one3*mI1)) + K*D*mI1);
    Vector dAlpha   = Macauley(NextDGamma) * two3 * h * b;
    Vector dFabric  = -1.0 * Macauley(NextDGamma) * m_cz * Macauley(-1.0*D) * (m_z_max * n + CurFabric);
           auto variantTmp2 = R; ToCovariant(variantTmp2, variantTmp2);
           dPStrain = NextDGamma * variantTmp2;

    Matrix temp1 = 2.0*G*mIIdevMix + K*mIIvol;
    Vector temp2 = 2.0*G*n - DoubleDot2_2_Contr(n,r)*mI1;
    Vector singleDotTmp4(6); SingleDot(singleDotTmp4, n,n);
    Vector temp3 = 2.0*G*(B*n-C*(singleDotTmp4-one3*mI1)) + K*D*mI1;

    Matrix dyadicTmp5(6,6); Dyadic2_2(dyadicTmp5, temp3, temp2);
    aCep = temp1 - MacauleyIndex(NextDGamma) * dyadicTmp5 / temp4;
    aCep_Consistent = aCep;

    NextElasticStrain = CurElasticStrain + (NextStrain - CurStrain) - dPStrain;
    NextStress = CurStress + dSigma;
    NextAlpha  = CurAlpha  + dAlpha;
    NextFabric = CurFabric + dFabric;

    return;
}


void 
ManzariDafalias::ModifiedEuler(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
        const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
        Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
        double& NextDGamma, double& NextVoidRatio,  double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) 
{    
    double dVolStrain;
    Vector n(6), d(6), b(6), R(6), dDevStrain(6), r(6), dStrain(6), tmp0(6), tmp1(6), tmp2(6), tmp3(6);
    double Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0,A, B, C, D, p, Kp;

    double T = 0.0, dT = 1.0, dT_min = 1e-6 , TolE = 1e-4;
    
    Vector nStress(6), nAlpha(6), nFabric(6), ndPStrain(6);
    Vector dSigma1(6), dSigma2(6), dAlpha1(6), dAlpha2(6), dFabric1(6), dFabric2(6),
           dPStrain1(6), dPStrain2(6);
    Matrix aCep1(6,6), aCep2(6,6), aCep_thisStep(6,6), aD(6,6);
    double temp4, curStepError, q = 1.0;

    // NextElasticStrain = CurElasticStrain + (NextStrain - CurStrain);
	dStrain = NextStrain; dStrain -= CurStrain;
	NextElasticStrain = CurElasticStrain; NextElasticStrain += dStrain;

    GetStiffness(aC, K, G);
    GetCompliance(aD, K, G);

    NextStress = CurStress;
    NextAlpha = CurAlpha;
    NextFabric = CurFabric;

    p = one3 * GetTrace(NextStress) + m_Presidual;
    if (p < m_Pmin + m_Presidual)
    {
        if (debugFlag)
            opserr << "Tag = " << this->getTag() << " : I have a problem (p < 0) - This should not happen!!!" << endln;        
        Vector devPartTmp3(6); GetDevPart(devPartTmp3, NextStress);
        NextStress = devPartTmp3 + m_Pmin * mI1;
		p = m_Pmin;
    }
    // Set aCep_Consistent to zero for substepping process
    aCep_Consistent.Zero();

    while (T < 1.0)
    {
        // NextVoidRatio     = m_e_init - (1 + m_e_init) * GetTrace(NextStrain + T * (NextStrain - CurStrain));
		tmp0 = dStrain; tmp0 *= T; tmp0 += NextStrain;
		NextVoidRatio = m_e_init - (1 + m_e_init) * GetTrace(tmp0);
        
        // dVolStrain = dT * GetTrace(NextStrain - CurStrain);
        // dDevStrain = dT * GetDevPart(NextStrain - CurStrain);
		dVolStrain = dT * GetTrace(dStrain);
		Vector devPartTmp4(6); GetDevPart(devPartTmp4, dStrain);
		dDevStrain = dT * devPartTmp4;

        // Calc Delta 1
        p = one3 * GetTrace(NextStress) + m_Presidual;
        GetStateDependent(NextStress, NextAlpha, NextFabric, NextVoidRatio, alpha_in, n, d, b, Cos3Theta, h, psi, alphaBtheta, alphaDtheta, 
                b0, A, D, B, C, R);

        // r = GetDevPart(NextStress) / p;
		GetDevPart(r, NextStress); r /= p;
        Kp = two3 * p * h * DoubleDot2_2_Contr(b, n);

        Vector singleDotTmp6(6); SingleDot(singleDotTmp6, n,n);
        Vector singleDotTmp7(6); SingleDot(singleDotTmp7, n,singleDotTmp6);
        temp4 = (Kp + 2.0*G*(B-C*GetTrace(singleDotTmp7)) 
            - K*D*DoubleDot2_2_Contr(n,r));

        if (fabs(temp4) < small) 
        {
            // Neutral loading
            dSigma1.Zero();
            dAlpha1.Zero();
            dFabric1.Zero();
            dPStrain1 = dDevStrain + dVolStrain*mI1;
            
        } else {
            NextDGamma      = (2.0*G*DoubleDot2_2_Mixed(n,dDevStrain) - K*dVolStrain*DoubleDot2_2_Contr(n,r))/temp4;
             
            if (NextDGamma < -small)
            {
               if (debugFlag)
                    opserr << "dGamma cannot be negative! This should not happen. Setting dGamma = 0." << endln;
                NextDGamma = 0.0;
                auto variantTmp3 = dDevStrain; ToContraviant(variantTmp3, variantTmp3);
                dSigma1   = 2.0*G* variantTmp3 + K*dVolStrain*mI1;
                Vector devPartTmp6(6); GetDevPart(devPartTmp6, NextStress + dSigma1);
                Vector devPartTmp7(6); GetDevPart(devPartTmp7, NextStress);
                dAlpha1   = 3.0*(devPartTmp6 / GetTrace(NextStress + dSigma1) - devPartTmp7 / GetTrace(NextStress)) ;
                dFabric1.Zero();
                dPStrain1.Zero();
                mUseElasticTan = true;
            } else {
                // dSigma1   = 2.0*G* ToContraviant(dDevStrain) + K*dVolStrain*mI1 - Macauley(NextDGamma)*
                //   (2.0*G*(B*n-C*(SingleDot(n,n)-1.0/3.0*mI1)) + K*D*mI1);
				tmp0 = mI1; tmp0 *= (K * dVolStrain);
				tmp1 = n; tmp1 *= B;
				Vector singleDotTmp8(6); SingleDot(singleDotTmp8, n, n);
				tmp2 = mI1; tmp2 *= (-1.0 / 3.0); tmp2 += singleDotTmp8; tmp2 *= C;
				tmp1 -= tmp2; tmp1 *= (2.0 *G);
				tmp3 = mI1; tmp3 *= (K * D); tmp1 += tmp3; tmp1 *= (-Macauley(NextDGamma));
				ToContraviant(dSigma1, dDevStrain); dSigma1 *= (2.0 * G);
				dSigma1 += tmp0; dSigma1 += tmp1;

                // dAlpha1   = Macauley(NextDGamma) * two3 * h * b;
				dAlpha1 = b; dAlpha1 *= (Macauley(NextDGamma) * two3 * h);
                // dFabric1  = -1.0 * Macauley(NextDGamma) * m_cz * Macauley(-1.0*D) * (m_z_max * n + NextFabric);
				dFabric1 = n;
				dFabric1 *= m_z_max;
				dFabric1 += NextFabric;
				dFabric1 *= -1.0 * Macauley(NextDGamma) * m_cz * Macauley(-1.0 * D);
                // dPStrain1 = NextDGamma * ToCovariant(R);
				ToCovariant(dPStrain1, R); dPStrain1 *= NextDGamma;
            }
            aCep1 = GetElastoPlasticTangent(NextStress + dSigma1, NextDGamma, CurStrain, NextStrain, G, K, B, C, D, h, n, d, b);
        }

        // Calc Delta 2
        // p = one3 * GetTrace(NextStress + dSigma1) + m_Presidual;
		tmp0 = NextStress; tmp0 += dSigma1;    // tmp0 is NextStress + dSigma1 until calculating dSigma2
		p = one3 * GetTrace(tmp0) + m_Presidual;

        if (p < m_Presidual)
        {
            if (dT == dT_min)
                return;
            dT = fmax(0.1 * dT, dT_min);
            continue;
        }
            
        // GetStateDependent(NextStress + dSigma1, NextAlpha + dAlpha1, NextFabric + dFabric1, NextVoidRatio, alpha_in, n, d, b,
        //         Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, D, B, C, R);
		tmp1.Zero();  tmp1 += NextAlpha; tmp1 += dAlpha1;  // tmp1 is NextAlpha + dAlpha1 until calculating dSigma2
		tmp2.Zero();  tmp2 += NextFabric; tmp2 += dFabric1;  // tmp2 is NextFabric + dFabric1 until calculating dSigma2
		GetStateDependent(tmp0, tmp1, tmp2, NextVoidRatio, alpha_in, n, d, b,
			Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, D, B, C, R);
        // r = GetDevPart(NextStress + dSigma1) / p;
		GetDevPart(r, tmp0); r /= p;
        Kp = two3 * p * h * DoubleDot2_2_Contr(b, n);
        
        Vector singleDotTmp9(6); SingleDot(singleDotTmp9, n,n);
        Vector singleDotTmp10(6); SingleDot(singleDotTmp10, n,singleDotTmp9);
        temp4 = (Kp + 2.0*G*(B-C*GetTrace(singleDotTmp10)) 
            - K*D*DoubleDot2_2_Contr(n,r));

        if (fabs(temp4) < small) 
        {
            // Neutral loading
            dSigma2.Zero();
            dAlpha2.Zero();
            dFabric2.Zero();
            dPStrain2 = dDevStrain + dVolStrain*mI1;
        
        } else {

            NextDGamma      = (2.0*G*DoubleDot2_2_Mixed(n,dDevStrain) - K*dVolStrain*DoubleDot2_2_Contr(n,r))/temp4;

            if (NextDGamma < 0.0)
            {
                NextDGamma = 0.0;
                auto variantTmp4 = dDevStrain; ToContraviant(variantTmp4, variantTmp4);
                dSigma2   = 2.0*G* variantTmp4 + K*dVolStrain*mI1;
                Vector devPartTmp9(6); GetDevPart(devPartTmp9, NextStress + dSigma2);
                Vector devPartTmp10(6); GetDevPart(devPartTmp10, NextStress);
                dAlpha2   = 3.0*(devPartTmp9 / GetTrace(NextStress + dSigma2) - devPartTmp10 / GetTrace(NextStress)) ;
                dFabric2.Zero();
                dPStrain2.Zero();
                mUseElasticTan = true;
            } else {
                // dSigma2   = 2.0*G* ToContraviant(dDevStrain) + K*dVolStrain*mI1 - Macauley(NextDGamma)*
                //   (2.0*G*(B*n-C*(SingleDot(n,n)-1.0/3.0*mI1)) + K*D*mI1);
				tmp0 = mI1; tmp0 *= (K * dVolStrain);
				tmp1 = n; tmp1 *= B;
				Vector singleDotTmp11(6); SingleDot(singleDotTmp11, n, n);
				tmp2 = mI1; tmp2 *= (-1.0 / 3.0); tmp2 += singleDotTmp11; tmp2 *= C;
				tmp1 -= tmp2; tmp1 *= (2.0 *G);
				tmp3 = mI1; tmp3 *= (K * D); tmp1 += tmp3; tmp1 *= (-Macauley(NextDGamma));
				ToContraviant(dSigma2, dDevStrain); dSigma2 *= (2.0 * G);
				dSigma2 += tmp0; dSigma2 += tmp1;

                // dAlpha2   = Macauley(NextDGamma) * two3 * h * b;
				dAlpha2 = b; dAlpha2 *= (Macauley(NextDGamma) * two3 * h);
                // dFabric2  = -1.0 * Macauley(NextDGamma) * m_cz * Macauley(-1.0*D) * (m_z_max * n + NextFabric + dFabric1);
				dFabric2 = n;
				dFabric2 *= m_z_max;
				dFabric2 += NextFabric;
				dFabric2 += dFabric1;
				dFabric2 *= (-1.0 * Macauley(NextDGamma) * m_cz * Macauley(-1.0 * D));
                // dPStrain2 = NextDGamma * ToCovariant(R);
				ToCovariant(dPStrain2, R);  dPStrain2 *= NextDGamma;
            }
        }
        
        aCep2 = GetElastoPlasticTangent(NextStress + dSigma1, NextDGamma, CurStrain, NextStrain, G, K, B, C, D, h, n, d, b);

        // nStress = NextStress + 0.5 * (dSigma1 + dSigma2);
        // nAlpha  = NextAlpha  + 0.5 * (dAlpha1 + dAlpha2);
        // nFabric = NextFabric + 0.5 * (dFabric1 + dFabric2);
		nStress = dSigma1;
		nStress += dSigma2;
		nStress *= 0.5;
		nStress += NextStress;
		nFabric = dFabric1;
		nFabric += dFabric2;
		nFabric *= 0.5;
		nFabric += NextFabric;
		nAlpha = dAlpha1;
		nAlpha += dAlpha2;
		nAlpha *= 0.5;
		nAlpha += NextAlpha;

        p = one3 * GetTrace(nStress) + m_Presidual;
        
        if (p < m_Presidual)
        {
            if (dT == dT_min)
                return;
            dT = fmax(0.1 * dT, dT_min);
            continue;
        }

            double stressNorm = GetNorm_Contr(NextStress);
			tmp0 = dSigma2; tmp0 -= dSigma1;
            if (stressNorm < 0.5)
                // curStepError = GetNorm_Contr(dSigma2 - dSigma1);
				curStepError = GetNorm_Contr(tmp0);
            else 
                // curStepError = GetNorm_Contr(dSigma2 - dSigma1) / (2 * stressNorm);
				curStepError = GetNorm_Contr(tmp0) / (2 * stressNorm);
        
        if (curStepError > TolE)
        {
            if (debugFlag) 
                opserr << "--- Unsuccessful increment (tag = " << this->getTag() << "): Error =  " << curStepError << endln;
            if (debugFlag) 
                opserr << "                           T = " << T << ", dT = " << dT << endln;
            q = fmax(0.8 * sqrt(TolE / curStepError), 0.1);

            if (dT == dT_min) {
                mUseElasticTan = true;

				// NextElasticStrain -= 0.5* (dPStrain1 + dPStrain2);
				tmp0 = dPStrain1; tmp0 += dPStrain2; tmp0 *= 0.5;
				NextElasticStrain -= tmp0;
                NextStress = nStress;
                Vector devPartTmp11(6); GetDevPart(devPartTmp11, NextStress);
                double eta = sqrt(13.5) * GetNorm_Contr(devPartTmp11) / GetTrace(NextStress);
                if (eta > m_Mc) {
                    Vector devPartTmp12(6); GetDevPart(devPartTmp12, NextStress);
                    NextStress = one3 * GetTrace(NextStress) * mI1 + m_Mc / eta * devPartTmp12;
                }
                Vector devPartTmp13(6); GetDevPart(devPartTmp13, NextStress);
                Vector devPartTmp14(6); GetDevPart(devPartTmp14, CurStress);
                NextAlpha  = CurAlpha + 3.0 * (devPartTmp13/GetTrace(NextStress) - devPartTmp14/GetTrace(CurStress));
                
                T += dT;
            }
            dT = fmax(q * dT, dT_min);
        } else {
            
            if (debugFlag) 
                opserr << "+++ Successful increment: T = " << T << ", dT = " << dT << endln;

			// NextElasticStrain -= 0.5* (dPStrain1 + dPStrain2);
			tmp0 = dPStrain1; tmp0 += dPStrain2; tmp0 *= 0.5;
			NextElasticStrain -= tmp0;
            NextStress = nStress;
            NextAlpha  = nAlpha;
            NextFabric = nFabric;

            Stress_Correction(CurStress, CurStrain, CurElasticStrain, CurAlpha, CurFabric, alpha_in, NextStrain, NextElasticStrain, NextStress,
                NextAlpha, NextFabric, NextDGamma, NextVoidRatio, G, K, aC, aCep, aCep_Consistent);
            
            T += dT;

            // aCep_thisStep = 0.5 * (aCep1 + aCep2);
			aCep_thisStep = aCep1; aCep_thisStep += aCep2;
			aCep_thisStep *= 0.5;
            aCep_Consistent = aCep_thisStep * (aD * aCep_Consistent + T * mIImix);
        
            q = fmax(0.8 * sqrt(TolE / curStepError), 0.5);
            dT = fmax(q * dT, dT_min);
            dT = fmin(dT, 1 - T);
        }
    }
    return;
}


void 
ManzariDafalias::RungeKutta4(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
        const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
        Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
        double& NextDGamma, double& NextVoidRatio,  double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) 
{
    static_cast<const ManzariDafalias*>(this)->RungeKutta4(CurStress, CurStrain, CurElasticStrain,
        CurAlpha, CurFabric, alpha_in, NextStrain, NextElasticStrain, NextStress, NextAlpha, NextFabric,
        NextDGamma, NextVoidRatio, G, K, aC, aCep, aCep_Consistent);
}

void
ManzariDafalias::RungeKutta4(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
        const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
        Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
        double& NextDGamma, double& NextVoidRatio,  double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) const
{    
    double CurVoidRatio, dVolStrain;
    Vector n(6), d(6), b(6), R(6), dDevStrain(6), r(6); 
    double Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0,A, B, C, D, p, Kp;

    double T = 0.0, dT = 1.0;
    Vector nStress(6), nAlpha(6), nFabric(6), ndPStrain(6);
    Vector dSigma1(6), dSigma2(6), dSigma3(6), dSigma4(6), dSigma(6), 
        dAlpha1(6), dAlpha2(6), dAlpha3(6), dAlpha4(6), dAlpha(6), 
        dFabric1(6), dFabric2(6), dFabric3(6), dFabric4(6), dFabric(6),
        dPStrain1(6), dPStrain2(6), dPStrain3(6), dPStrain4(6), dPStrain(6);
    double temp4, q;
    
    CurVoidRatio      = m_e_init - (1 + m_e_init) * GetTrace(CurStrain);
    NextVoidRatio     = m_e_init - (1 + m_e_init) * GetTrace(NextStrain);
    NextElasticStrain = CurElasticStrain + (NextStrain - CurStrain);

    GetElasticModuli(CurStress, CurVoidRatio, K, G);
    GetStiffness(aC, K, G);

    NextStress = CurStress;
    NextAlpha = CurAlpha;
    NextFabric = CurFabric;

    while (T < 1.0)
    {
        NextVoidRatio     = m_e_init - (1 + m_e_init) * GetTrace(NextStrain + T * (NextStrain - CurStrain));
        
        dVolStrain = dT * GetTrace(NextStrain - CurStrain);
        Vector devPartTmp15(6); GetDevPart(devPartTmp15, NextStrain - CurStrain);
        dDevStrain = dT * devPartTmp15;

        // Calc Delta 1
        GetStateDependent(CurStress, CurAlpha, CurFabric , CurVoidRatio, alpha_in, n, d, b, Cos3Theta, h, psi, alphaBtheta, alphaDtheta, 
            b0, A, D, B, C, R);
        dVolStrain = GetTrace(NextStrain - CurStrain);
        GetDevPart(dDevStrain, NextStrain - CurStrain);
        p = one3 * GetTrace(CurStress) + m_Presidual;
        p = p < small ? small : p;
        Vector devPartTmp17(6); GetDevPart(devPartTmp17, CurStress);
        r = devPartTmp17 / p;
        Kp = two3 * p * h * DoubleDot2_2_Contr(b, n);
        
        Vector singleDotTmp12(6); SingleDot(singleDotTmp12, n,n);
        Vector singleDotTmp13(6); SingleDot(singleDotTmp13, n,singleDotTmp12);
        temp4 = (Kp + 2.0*G*(B-C*GetTrace(singleDotTmp13)) 
            - K*D*DoubleDot2_2_Contr(n,r));
        if (fabs(temp4) < small) temp4 = small;

        NextDGamma      = (2.0*G*DoubleDot2_2_Mixed(n,dDevStrain) - K*dVolStrain*DoubleDot2_2_Contr(n,r))/temp4;
        Vector singleDotTmp14(6); SingleDot(singleDotTmp14, n,n);
        auto variantTmp5 = dDevStrain; ToContraviant(variantTmp5, variantTmp5);
        dSigma1   = 2.0*G* variantTmp5 + K*dVolStrain*mI1 - Macauley(NextDGamma)*
             (2.0*G*(B*n-C*(singleDotTmp14-1.0/3.0*mI1)) + K*D*mI1);
        dAlpha1   = Macauley(NextDGamma) * two3 * h * b;
        dFabric1  = -1.0 * Macauley(NextDGamma) * m_cz * Macauley(-1.0*D) * (m_z_max * n + CurFabric);
        auto variantTmp6 = R; ToCovariant(variantTmp6, variantTmp6);
        dPStrain1 = NextDGamma * variantTmp6;

        // Calc Delta 2
        GetElasticModuli(CurStress + 0.5 * dSigma1, CurVoidRatio, K, G);
        GetStiffness(aC, K, G);
        GetStateDependent(CurStress + 0.5 * dSigma1, CurAlpha + 0.5 * dAlpha1, CurFabric + 0.5 * dFabric1, CurVoidRatio, alpha_in, 
            n, d, b, Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, D, B, C, R);
        p = one3 * GetTrace(CurStress + 0.5 * dSigma1) + m_Presidual;
        p = p < small ? small : p;
        Vector devPartTmp18(6); GetDevPart(devPartTmp18, CurStress + 0.5 * dSigma1);
        r = devPartTmp18 / p;
        Kp = two3 * p * h * DoubleDot2_2_Contr(b, n);
        
        Vector singleDotTmp15(6); SingleDot(singleDotTmp15, n,n);
        Vector singleDotTmp16(6); SingleDot(singleDotTmp16, n,singleDotTmp15);
        temp4 = (Kp + 2.0*G*(B-C*GetTrace(singleDotTmp16)) 
            - K*D*DoubleDot2_2_Contr(n,r));
        if (fabs(temp4) < small) temp4 = small;

        NextDGamma      = (2.0*G*DoubleDot2_2_Mixed(n,0.5*dDevStrain) - K*0.5*dVolStrain*DoubleDot2_2_Contr(n,r))/temp4;
        Vector singleDotTmp17(6); SingleDot(singleDotTmp17, n,n);
        auto variantTmp7 = dDevStrain; ToContraviant(variantTmp7, variantTmp7);
        dSigma2   = 2.0*G*0.5* variantTmp7 + K*0.5*dVolStrain*mI1 - Macauley(NextDGamma)*
              (2.0*G*(B*n-C*(singleDotTmp17-1.0/3.0*mI1)) + K*D*mI1);
        dAlpha2   = Macauley(NextDGamma) * two3 * h * b;
        dFabric2  = -1.0 * Macauley(NextDGamma) * m_cz * Macauley(-1.0*D) * (m_z_max * n + CurFabric + 0.5 * dFabric1);
        auto variantTmp8 = R; ToCovariant(variantTmp8, variantTmp8);
        dPStrain2 = NextDGamma * variantTmp8;

        // Calc Delta 3
        GetElasticModuli(CurStress + 0.5 * dSigma2, CurVoidRatio, K, G);
        GetStiffness(aC, K, G);
        GetStateDependent(CurStress + 0.5 * dSigma2, CurAlpha + 0.5 * dAlpha2, CurFabric + 0.5 * dFabric2, CurVoidRatio, alpha_in, 
            n, d, b, Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, D, B, C, R);
        p = one3 * GetTrace(CurStress + 0.5 * dSigma2) + m_Presidual;
        p = p < small ? small : p;
        Vector devPartTmp19(6); GetDevPart(devPartTmp19, CurStress + 0.5 * dSigma2);
        r = devPartTmp19 / p;
        Kp = two3 * p * h * DoubleDot2_2_Contr(b, n);
        
        Vector singleDotTmp18(6); SingleDot(singleDotTmp18, n,n);
        Vector singleDotTmp19(6); SingleDot(singleDotTmp19, n,singleDotTmp18);
        temp4 = (Kp + 2.0*G*(B-C*GetTrace(singleDotTmp19)) 
            - K*D*DoubleDot2_2_Contr(n,r));
        if (fabs(temp4) < small) temp4 = small;

        NextDGamma      = (2.0*G*DoubleDot2_2_Mixed(n,0.5*dDevStrain) - K*0.5*dVolStrain*DoubleDot2_2_Contr(n,r))/temp4;
        Vector singleDotTmp20(6); SingleDot(singleDotTmp20, n,n);
        auto variantTmp9 = dDevStrain; ToContraviant(variantTmp9, variantTmp9);
        dSigma3   = 2.0*G*0.5* variantTmp9 + K*0.5*dVolStrain*mI1 - Macauley(NextDGamma)*
             (2.0*G*(B*n-C*(singleDotTmp20-1.0/3.0*mI1)) + K*D*mI1);
        dAlpha3   = Macauley(NextDGamma) * two3 * h * b;
        dFabric3  = -1.0 * Macauley(NextDGamma) * m_cz * Macauley(-1.0*D) * (m_z_max * n + CurFabric + 0.5 * dFabric2);
        auto variantTmp10 = R; ToCovariant(variantTmp10, variantTmp10);
        dPStrain3 = NextDGamma * variantTmp10;

        // Calc Delta 4
        GetElasticModuli(CurStress + dSigma3, CurVoidRatio, K, G);
        GetStiffness(aC, K, G);
        GetStateDependent(CurStress + dSigma3, CurAlpha + dAlpha3, CurFabric + dFabric3, CurVoidRatio, alpha_in, 
            n, d, b, Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, D, B, C, R);
        p = one3 * GetTrace(CurStress + dSigma3) + m_Presidual;
        p = p < small ? small : p;
        Vector devPartTmp20(6); GetDevPart(devPartTmp20, CurStress + dSigma3);
        r = devPartTmp20 / p;
        Kp = two3 * p * h * DoubleDot2_2_Contr(b, n);
        
        Vector singleDotTmp21(6); SingleDot(singleDotTmp21, n,n);
        Vector singleDotTmp22(6); SingleDot(singleDotTmp22, n,singleDotTmp21);
        temp4 = (Kp + 2.0*G*(B-C*GetTrace(singleDotTmp22)) 
            - K*D*DoubleDot2_2_Contr(n,r));
        if (fabs(temp4) < small) temp4 = small;

        NextDGamma      = (2.0*G*DoubleDot2_2_Mixed(n,dDevStrain) - K*dVolStrain*DoubleDot2_2_Contr(n,r))/temp4;
        Vector singleDotTmp23(6); SingleDot(singleDotTmp23, n,n);
        auto variantTmp11 = dDevStrain; ToContraviant(variantTmp11, variantTmp11);
        dSigma4   = 2.0*G* variantTmp11 + K*dVolStrain*mI1 - Macauley(NextDGamma)*
             (2.0*G*(B*n-C*(singleDotTmp23-1.0/3.0*mI1)) + K*D*mI1);
        dAlpha4   = Macauley(NextDGamma) * two3 * h * b;
        dFabric4  = -1.0 * Macauley(NextDGamma) * m_cz * Macauley(-1.0*D) * (m_z_max * n + CurFabric + dFabric3);
        auto variantTmp12 = R; ToCovariant(variantTmp12, variantTmp12);
        dPStrain4 = NextDGamma * variantTmp12;
        
        // RK
        dSigma = (dSigma1 + dSigma4 + 2.0 * (dSigma2 + dSigma3)) / 6.0;
        dAlpha = (dAlpha1 + dAlpha4 + 2.0 * (dAlpha2 + dAlpha3)) / 6.0;
        dFabric = (dFabric1 + dFabric4 + 2.0 * (dFabric2 + dFabric3)) / 6.0;
        dPStrain = (dPStrain1 + dPStrain4 + 2.0 * (dPStrain2 + dPStrain3)) / 6.0;

        nStress = NextStress + dSigma;
        nAlpha  = NextAlpha  + dAlpha;
        nFabric = NextFabric + dFabric;


        if (false){ // Add a condition to make an adaptive integration increment
            //if (debugFlag) opserr << "---Unsuccessful increment: Error =  " << curStepError << endln;
            //if (debugFlag) opserr << "                           T = " << T << ", dT = " << dT << endln;
            q = 0.5;
            if (dT == 1e-4) {
                NextElasticStrain -= dPStrain;
                NextStress = nStress;
                NextAlpha  = nAlpha;
                NextFabric = nFabric;

                
                //Stress_Correction(CurStress, CurStrain, CurElasticStrain, CurAlpha, CurFabric, alpha_in, NextStrain, NextElasticStrain, NextStress,
                //    NextAlpha, NextFabric, NextAlpha_in, NextDGamma, NextVoidRatio, G, K, aC, aCep, aCep_Consistent);

                T += dT;
            }
            dT = fmax(q * dT, 1e-4);
        } else {
            
            //if (debugFlag) opserr << "+++Successful increment: T = " << T << ", dT = " << dT << endln;
            NextElasticStrain -= dPStrain;
            NextStress = nStress;
            NextAlpha  = nAlpha;
            NextFabric = nFabric;

            
            //Stress_Correction(CurStress, CurStrain, CurElasticStrain, CurAlpha, CurFabric, alpha_in, NextStrain, NextElasticStrain, NextStress,
            //    NextAlpha, NextFabric, NextAlpha_in, NextDGamma, NextVoidRatio, G, K, aC, aCep, aCep_Consistent);
        
            q = 1.1;
            T += dT;
            dT = fmax(q * dT, 1e-4);
            dT = fmin(dT, 1 - T);
        }
        
    }
    return;
}




// RK45 integrator added by Jose Abell @ UANDES. (www.joseabell.com)
// Theory by Scott Sloan. 
// Sloan, S. W., Abbo, A. J., & Sheng, D. (2001). 
//  " Refined explicit integration of elastoplastic models with automatic error control. ""
//  Engineering Computations, 18(1/2), 121–194. https://doi.org/10.1108/02644400110365842
void 
ManzariDafalias::RungeKutta45(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
        const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
        Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
        double& NextDGamma, double& NextVoidRatio,  double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) 
{    
    static bool do_once = true;

    if (do_once) {
        opserr << 
        "ManzariDafalias::RungeKutta45 - RK45 integrator added by Jose Abell @ UANDES. (www.joseabell.com). \n\
                                         Theory by Scott Sloan. " << endln;
        do_once = false;
    }

    double CurVoidRatio, dVolStrain;
    double T = 0.0, dT = 1.0, dT_min = 1e-3 , TolE = mTolR;
    double Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0,A, B, C, D, p, Kp;
    double temp4, q;

    //Static allocation so we can avoid mallocs and get maximum speed. This is not thread-safe
    static Vector n(6), d(6), b(6), R(6), dDevStrain(6), r(6); 
    static Vector nStress(6), nAlpha(6), nFabric(6), ndPStrain(6);
    static Vector dSigma1(6), dSigma2(6), dSigma3(6), dSigma4(6), dSigma5(6), dSigma6(6), dSigma(6), 
        dAlpha1(6), dAlpha2(6), dAlpha3(6), dAlpha4(6), dAlpha5(6), dAlpha6(6), dAlpha(6), 
        dFabric1(6), dFabric2(6), dFabric3(6), dFabric4(6), dFabric5(6), dFabric6(6), dFabric(6),
        dPStrain1(6), dPStrain2(6), dPStrain3(6), dPStrain4(6), dPStrain5(6), dPStrain6(6), dPStrain(6);
    static Matrix aCep1(6,6), aCep2(6,6), aCep3(6,6), aCep4(6,6), aCep5(6,6), aCep6(6,6), aCep_thisStep(6,6), aD(6,6);
    static Vector thisSigma(6), thisAlpha(6), thisFabric(6);    
    
    // Zero everything out for good measure. 
    n.Zero(); d.Zero(); b.Zero(); R.Zero(); dDevStrain.Zero(); r.Zero();
    nStress.Zero(); nAlpha.Zero(); nFabric.Zero(); ndPStrain.Zero();
    dSigma1.Zero(); dSigma2.Zero(); dSigma3.Zero(); dSigma4.Zero(); dSigma5.Zero(); dSigma6.Zero(); dSigma.Zero(); 
    dAlpha1.Zero(); dAlpha2.Zero(); dAlpha3.Zero(); dAlpha4.Zero(); dAlpha5.Zero(); dAlpha6.Zero(); dAlpha.Zero(); 
    dFabric1.Zero(); dFabric2.Zero(); dFabric3.Zero(); dFabric4.Zero(); dFabric5.Zero(); dFabric6.Zero(); dFabric.Zero();
    dPStrain1.Zero(); dPStrain2.Zero(); dPStrain3.Zero(); dPStrain4.Zero(); dPStrain5.Zero(); dPStrain6.Zero(); dPStrain.Zero();
    aCep1.Zero(); aCep2.Zero(); aCep3.Zero(); aCep4.Zero(); aCep5.Zero(); aCep6.Zero(); aCep_thisStep.Zero(); aD.Zero();
    thisSigma.Zero(); thisAlpha.Zero(); thisFabric.Zero();    
    
    CurVoidRatio      = m_e_init - (1 + m_e_init) * GetTrace(CurStrain);
    NextVoidRatio     = m_e_init - (1 + m_e_init) * GetTrace(NextStrain);
    NextElasticStrain = CurElasticStrain + (NextStrain - CurStrain);

    GetElasticModuli(CurStress, CurVoidRatio, K, G);
    GetStiffness(aC, K, G);
    GetCompliance(aD, K, G);

    NextStress = CurStress;
    NextAlpha = CurAlpha;
    NextFabric = CurFabric;

    p = one3 * GetTrace(NextStress);
    if (p < m_Pmin) {
        if (debugFlag)
            opserr << "ManzariDafalias::RungeKutta45() - Tag = " << this->getTag() << " : I have a problem (p < 0) - This should not happen!!!" << endln;        
        Vector devPartTmp21(6); GetDevPart(devPartTmp21, NextStress);
        NextStress = devPartTmp21 + m_Pmin * mI1;
        p = one3 * GetTrace(NextStress);
    }

    // Set aCep_Consistent to zero for substepping process
    aCep_Consistent.Zero();

    while (T < 1.0)
    {
        NextVoidRatio     = m_e_init - (1 + m_e_init) * GetTrace(NextStrain + T * (NextStrain - CurStrain));
        
        dVolStrain = dT * GetTrace(NextStrain - CurStrain);
        Vector devPartTmp22(6); GetDevPart(devPartTmp22, NextStrain - CurStrain);
        dDevStrain = dT * devPartTmp22;


        // Calc Delta 1
        thisSigma = NextStress;
        thisAlpha = NextAlpha;
        thisFabric = NextFabric;

        GetStateDependent(thisSigma, thisAlpha, thisFabric,  NextVoidRatio, alpha_in, n, d, b, Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, D, B, C, R);
        GetElasticModuli(thisSigma , NextVoidRatio, K, G);

        Vector devPartTmp23(6); GetDevPart(devPartTmp23, NextStress);
        r = devPartTmp23 / p;
        Kp = two3 * p * h * DoubleDot2_2_Contr(b, n);
        Vector singleDotTmp24(6); SingleDot(singleDotTmp24, n,n);
        Vector singleDotTmp25(6); SingleDot(singleDotTmp25, n,singleDotTmp24);
        temp4 = (Kp + 2.0*G*(B-C*GetTrace(singleDotTmp25)) 
            - K*D*DoubleDot2_2_Contr(n,r));
        if (fabs(temp4) < small) temp4 = small;
        NextDGamma      = (2.0*G*DoubleDot2_2_Mixed(n,dDevStrain) - K*dVolStrain*DoubleDot2_2_Contr(n,r))/temp4;
        Vector singleDotTmp26(6); SingleDot(singleDotTmp26, n,n);
        auto variantTmp13 = dDevStrain; ToContraviant(variantTmp13, variantTmp13);
        dSigma1   = 2.0*G* variantTmp13 + K*dVolStrain*mI1 - Macauley(NextDGamma)*
             (2.0*G*(B*n-C*(singleDotTmp26-1.0/3.0*mI1)) + K*D*mI1);
        dAlpha1   = Macauley(NextDGamma) * two3 * h * b;
        dFabric1   = -1.0 * Macauley(NextDGamma) * m_cz * Macauley(-1.0*D) * (m_z_max * n + thisFabric);
        auto variantTmp14 = R; ToCovariant(variantTmp14, variantTmp14);
        dPStrain1 = NextDGamma * variantTmp14;
        
        aCep1 = GetElastoPlasticTangent(thisSigma, NextDGamma, CurStrain, NextStrain, G, K, B, C, D, h, n, d, b);



        // Calc Delta 2
        thisSigma = NextStress  + 0.5*dSigma1;
        thisAlpha = NextAlpha   + 0.5*dAlpha1;
        thisFabric = NextFabric + 0.5*dFabric1;

        GetStateDependent(thisSigma, thisAlpha, thisFabric, NextVoidRatio,  alpha_in,  n, d, b, Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, D, B, C, R);
        Vector devPartTmp24(6); GetDevPart(devPartTmp24, NextStress);
        r = devPartTmp24 / p;
        Kp = two3 * p * h * DoubleDot2_2_Contr(b, n);
        Vector singleDotTmp27(6); SingleDot(singleDotTmp27, n,n);
        Vector singleDotTmp28(6); SingleDot(singleDotTmp28, n,singleDotTmp27);
        temp4 = (Kp + 2.0*G*(B-C*GetTrace(singleDotTmp28)) 
            - K*D*DoubleDot2_2_Contr(n,r));
        if (fabs(temp4) < small) temp4 = small;
        NextDGamma      = (2.0*G*DoubleDot2_2_Mixed(n,dDevStrain) - K*dVolStrain*DoubleDot2_2_Contr(n,r))/temp4;
        Vector singleDotTmp29(6); SingleDot(singleDotTmp29, n,n);
        auto variantTmp15 = dDevStrain; ToContraviant(variantTmp15, variantTmp15);
        dSigma2   = 2.0*G* variantTmp15 + K*dVolStrain*mI1 - Macauley(NextDGamma)*
             (2.0*G*(B*n-C*(singleDotTmp29-1.0/3.0*mI1)) + K*D*mI1);
        dAlpha2   = Macauley(NextDGamma) * two3 * h * b;
        dFabric2   = -1.0 * Macauley(NextDGamma) * m_cz * Macauley(-1.0*D) * (m_z_max * n + thisFabric);
        auto variantTmp16 = R; ToCovariant(variantTmp16, variantTmp16);
        dPStrain2 = NextDGamma * variantTmp16;

        aCep2 = GetElastoPlasticTangent(thisSigma, NextDGamma, CurStrain, NextStrain, G, K, B, C, D, h, n, d, b);


        // Calc Delta 3
        thisSigma = NextStress  + 0.25*(dSigma1  + dSigma2);
        thisAlpha = NextAlpha   + 0.25*(dAlpha1  + dAlpha2);
        thisFabric = NextFabric + 0.25*(dFabric1 + dFabric2);
        GetElasticModuli(thisSigma , NextVoidRatio, K, G);
        GetStateDependent(thisSigma, thisAlpha, thisFabric, NextVoidRatio,  alpha_in,  n, d, b, Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, D, B, C, R);
        Vector devPartTmp25(6); GetDevPart(devPartTmp25, NextStress);
        r = devPartTmp25 / p;
        Kp = two3 * p * h * DoubleDot2_2_Contr(b, n);
        Vector singleDotTmp30(6); SingleDot(singleDotTmp30, n,n);
        Vector singleDotTmp31(6); SingleDot(singleDotTmp31, n,singleDotTmp30);
        temp4 = (Kp + 2.0*G*(B-C*GetTrace(singleDotTmp31)) 
            - K*D*DoubleDot2_2_Contr(n,r));
        if (fabs(temp4) < small) temp4 = small;
        NextDGamma      = (2.0*G*DoubleDot2_2_Mixed(n,dDevStrain) - K*dVolStrain*DoubleDot2_2_Contr(n,r))/temp4;
        Vector singleDotTmp32(6); SingleDot(singleDotTmp32, n,n);
        auto variantTmp17 = dDevStrain; ToContraviant(variantTmp17, variantTmp17);
        dSigma3   = 2.0*G* variantTmp17 + K*dVolStrain*mI1 - Macauley(NextDGamma)*
             (2.0*G*(B*n-C*(singleDotTmp32-1.0/3.0*mI1)) + K*D*mI1);
        dFabric3   = -1.0 * Macauley(NextDGamma) * m_cz * Macauley(-1.0*D) * (m_z_max * n + thisFabric);
        auto variantTmp18 = R; ToCovariant(variantTmp18, variantTmp18);
        dPStrain3 = NextDGamma * variantTmp18;

        aCep3 = GetElastoPlasticTangent(thisSigma, NextDGamma, CurStrain, NextStrain, G, K, B, C, D, h, n, d, b);


        // Calc Delta 4
        thisSigma = NextStress  - dSigma2  + 2*dSigma3;
        thisAlpha = NextAlpha   - dAlpha2  + 2*dAlpha3;
        thisFabric = NextFabric - dFabric2 + 2*dFabric3;
        GetElasticModuli(thisSigma , NextVoidRatio, K, G);
        GetStateDependent(thisSigma, thisAlpha, thisFabric, NextVoidRatio,  alpha_in,  n, d, b, Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, D, B, C, R);
        Vector devPartTmp26(6); GetDevPart(devPartTmp26, NextStress);
        r = devPartTmp26 / p;
        Kp = two3 * p * h * DoubleDot2_2_Contr(b, n);
        Vector singleDotTmp33(6); SingleDot(singleDotTmp33, n,n);
        Vector singleDotTmp34(6); SingleDot(singleDotTmp34, n,singleDotTmp33);
        temp4 = (Kp + 2.0*G*(B-C*GetTrace(singleDotTmp34)) 
            - K*D*DoubleDot2_2_Contr(n,r));
        if (fabs(temp4) < small) temp4 = small;
        NextDGamma      = (2.0*G*DoubleDot2_2_Mixed(n,dDevStrain) - K*dVolStrain*DoubleDot2_2_Contr(n,r))/temp4;
        Vector singleDotTmp35(6); SingleDot(singleDotTmp35, n,n);
        auto variantTmp19 = dDevStrain; ToContraviant(variantTmp19, variantTmp19);
        dSigma4   = 2.0*G* variantTmp19 + K*dVolStrain*mI1 - Macauley(NextDGamma)*
             (2.0*G*(B*n-C*(singleDotTmp35-1.0/3.0*mI1)) + K*D*mI1);
        dFabric4   = -1.0 * Macauley(NextDGamma) * m_cz * Macauley(-1.0*D) * (m_z_max * n + thisFabric);
        auto variantTmp20 = R; ToCovariant(variantTmp20, variantTmp20);
        dPStrain4 = NextDGamma * variantTmp20;

        aCep4 = GetElastoPlasticTangent(thisSigma, NextDGamma, CurStrain, NextStrain, G, K, B, C, D, h, n, d, b);


        // Calc Delta 5
        thisSigma = NextStress  + (7*dSigma1  + 10*dSigma2  + dSigma4)/27;
        thisAlpha = NextAlpha   + (7*dAlpha1  + 10*dAlpha2  + dAlpha4)/27;
        thisFabric = NextFabric + (7*dFabric1 + 10*dFabric2 + dFabric4)/27;
        GetElasticModuli(thisSigma , NextVoidRatio, K, G);
        GetStateDependent(thisSigma, thisAlpha, thisFabric, NextVoidRatio,  alpha_in,  n, d, b, Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, D, B, C, R);
        Vector devPartTmp27(6); GetDevPart(devPartTmp27, NextStress);
        r = devPartTmp27 / p;
        Kp = two3 * p * h * DoubleDot2_2_Contr(b, n);
        Vector singleDotTmp36(6); SingleDot(singleDotTmp36, n,n);
        Vector singleDotTmp37(6); SingleDot(singleDotTmp37, n,singleDotTmp36);
        temp4 = (Kp + 2.0*G*(B-C*GetTrace(singleDotTmp37)) 
            - K*D*DoubleDot2_2_Contr(n,r));
        if (fabs(temp4) < small) temp4 = small;
        NextDGamma      = (2.0*G*DoubleDot2_2_Mixed(n,dDevStrain) - K*dVolStrain*DoubleDot2_2_Contr(n,r))/temp4;
        Vector singleDotTmp38(6); SingleDot(singleDotTmp38, n,n);
        auto variantTmp21 = dDevStrain; ToContraviant(variantTmp21, variantTmp21);
        dSigma5   = 2.0*G* variantTmp21 + K*dVolStrain*mI1 - Macauley(NextDGamma)*
             (2.0*G*(B*n-C*(singleDotTmp38-1.0/3.0*mI1)) + K*D*mI1);
        dAlpha5   = Macauley(NextDGamma) * two3 * h * b;
        dFabric5   =  -1.0 * Macauley(NextDGamma) * m_cz * Macauley(-1.0*D) * (m_z_max * n + thisFabric);
        auto variantTmp22 = R; ToCovariant(variantTmp22, variantTmp22);
        dPStrain5 = NextDGamma * variantTmp22;
   
        aCep5 = GetElastoPlasticTangent(thisSigma, NextDGamma, CurStrain, NextStrain, G, K, B, C, D, h, n, d, b);


        // Calc Delta 6
        thisSigma = NextStress  + (28*dSigma1  - 125*dSigma2  + 546*dSigma3  + 54*dSigma4  - 378*dSigma5)/625;
        thisAlpha = NextAlpha   + (28*dAlpha1  - 125*dAlpha2  + 546*dAlpha3  + 54*dAlpha4  - 378*dAlpha5)/625;
        thisFabric = NextFabric + (28*dFabric1 - 125*dFabric2 + 546*dFabric3 + 54*dFabric4 - 378*dFabric5)/625;
        GetElasticModuli(thisSigma , NextVoidRatio, K, G);
        GetStateDependent(thisSigma, thisAlpha, thisFabric, NextVoidRatio,  alpha_in,  n, d, b, Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, D, B, C, R);
        Vector devPartTmp28(6); GetDevPart(devPartTmp28, NextStress);
        r = devPartTmp28 / p;
        Kp = two3 * p * h * DoubleDot2_2_Contr(b, n);
        Vector singleDotTmp39(6); SingleDot(singleDotTmp39, n,n);
        Vector singleDotTmp40(6); SingleDot(singleDotTmp40, n,singleDotTmp39);
        temp4 = (Kp + 2.0*G*(B-C*GetTrace(singleDotTmp40)) 
            - K*D*DoubleDot2_2_Contr(n,r));
        if (fabs(temp4) < small) temp4 = small;
        NextDGamma      = (2.0*G*DoubleDot2_2_Mixed(n,dDevStrain) - K*dVolStrain*DoubleDot2_2_Contr(n,r))/temp4;
        Vector singleDotTmp41(6); SingleDot(singleDotTmp41, n,n);
        auto variantTmp23 = dDevStrain; ToContraviant(variantTmp23, variantTmp23);
        dSigma6   = 2.0*G* variantTmp23 + K*dVolStrain*mI1 - Macauley(NextDGamma)*
             (2.0*G*(B*n-C*(singleDotTmp41-1.0/3.0*mI1)) + K*D*mI1);
        dAlpha6   = Macauley(NextDGamma) * two3 * h * b;
        dFabric6   =  -1.0 * Macauley(NextDGamma) * m_cz * Macauley(-1.0*D) * (m_z_max * n + thisFabric);
        auto variantTmp24 = R; ToCovariant(variantTmp24, variantTmp24);
        dPStrain6 = NextDGamma * variantTmp24;

        aCep6 = GetElastoPlasticTangent(thisSigma, NextDGamma, CurStrain, NextStrain, G, K, B, C, D, h, n, d, b);




        // Update
        dSigma =   ( 14*dSigma1   + 35*dSigma4   + 162*dSigma5   + 125*dSigma6   ) / 336;
        dAlpha =   ( 14*dAlpha1   + 35*dAlpha4   + 162*dAlpha5   + 125*dAlpha6   ) / 336;
        dFabric =  ( 14*dFabric1  + 35*dFabric4  + 162*dFabric5  + 125*dFabric6  ) / 336;
        dPStrain = ( 14*dPStrain1 + 35*dPStrain4 + 162*dPStrain5 + 125*dPStrain6 ) / 336;

        nStress = NextStress + dSigma;
        nAlpha  = NextAlpha  + dAlpha;
        nFabric  = NextFabric  + dFabric;

        // Compute the error 
        p = one3 * GetTrace(nStress);
        
        if (p < 0)
        {
            if (dT == dT_min)
                return;
            dT = fmax(0.1 * dT, dT_min);
            continue;
        }

        double stressNorm = GetNorm_Contr(NextStress);
        double alphaNorm = GetNorm_Contr(NextAlpha);

        double curStepError1 = GetNorm_Contr(-42*dSigma1 - 224*dSigma3 - 21*dSigma4 + 162*dSigma5 + 125*dSigma6 )/336;
        if (stressNorm >= 0.5) {curStepError1 /= (2 * stressNorm);}
    
        double curStepError2 = GetNorm_Contr(-42*dAlpha1 - 224*dAlpha3 - 21*dAlpha4 + 162*dAlpha5 + 125*dAlpha6 )/336;
        if (alphaNorm >= 0.5) {curStepError2 /=  (2 * alphaNorm);}
    
        double curStepError = fmax(curStepError1, curStepError2);
    
        if (curStepError > TolE)
        {
            if (debugFlag) 
            {
                opserr << "--- Unsuccessful increment (tag = " << this->getTag() << "): Error =  " << curStepError << endln;
                opserr << "                           T = " << T << ", dT = " << dT << endln;
            }
            
            q = fmax(0.8 * sqrt(TolE / curStepError), 0.1);
            // q = fmax(0.8 * pow(TolE / curStepError, 0.2), 0.1);

            if (dT == dT_min) {
                // opserr << "--- ManzariDafalias::RungeKutta45() (tag = " << this->getTag() << "): Warning! Convergence not achieved."<< endln;
                mUseElasticTan = true;

                NextElasticStrain -= dPStrain;// 0.5* (dPStrain1 + dPStrain2);
                NextStress = nStress;
                Vector devPartTmp29(6); GetDevPart(devPartTmp29, NextStress);
                double eta = sqrt(13.5) * GetNorm_Contr(devPartTmp29) / GetTrace(NextStress);
                if (eta > m_Mc) {
                    Vector devPartTmp30(6); GetDevPart(devPartTmp30, NextStress);
                    NextStress = one3 * GetTrace(NextStress) * mI1 + m_Mc / eta * devPartTmp30;
                }
                Vector devPartTmp31(6); GetDevPart(devPartTmp31, NextStress);
                Vector devPartTmp32(6); GetDevPart(devPartTmp32, CurStress);
                NextAlpha  = CurAlpha + 3.0 * (devPartTmp31/GetTrace(NextStress) - devPartTmp32/GetTrace(CurStress));
                
                // ++N_nonconverged;
                // max_error = fmax(max_error, curStepError);

                T += dT;
            }
            dT = fmax(q * dT, dT_min);
        }
        else {
            
            if (debugFlag) 
                opserr << "+++ Successful increment: T = " << T << ", dT = " << dT <<  "  Error =  " << curStepError << endln;

            NextElasticStrain -= dPStrain;
            NextStress = nStress;
            NextAlpha  = nAlpha;
            NextFabric = nFabric;

            // Stress_Correction(CurStress, CurStrain, CurElasticStrain, CurAlpha, CurFabric, alpha_in, NextStrain, NextElasticStrain, NextStress,
            //     NextAlpha, NextFabric, NextDGamma, NextVoidRatio, G, K, aC, aCep, aCep_Consistent);

            T += dT;

            aCep_thisStep =   ( 14*aCep1 + 35*aCep4 + 162*aCep5 + 125*aCep6 ) /336;
            aCep_Consistent = aCep_thisStep * (aD * aCep_Consistent + T * mIImix);
        
            if (curStepError == 0)
                dT = 1 - T;
            else {
                // q = fmax(0.8 * sqrt(TolE / curStepError), 0.5);
                q = fmax(0.8 * pow(TolE / curStepError, 0.2), 0.5);
                dT = fmax(q * dT, dT_min);
                dT = fmin(dT, 1 - T);
            }
        }        
    }

    aCep = aCep_thisStep;

    return;
}





int 
ManzariDafalias::BackwardEuler_CPPM(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
        const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
        Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
        double& NextDGamma,    double& NextVoidRatio,  double& G, double& K, Matrix& Ce, Matrix& Cep, Matrix& Cep_Consistent, int implicitLevel) 
{
    int errFlag = 1, SchemeControl = 2, mMaxSubStep = 10;
    // errFalg 1 : newton converged and results are fine
    //         0 : newton did not converge in MaxIter number of iterations
    //        -1 : the jacobian is singular or system cannot be solved
    //        -2 : converged stress has p < 0
    //        -3 : max number of sub-stepping reached
    //        -4 : (n:n_tr) < 0

    // check if max number of substepping is reached
    if (implicitLevel > mMaxSubStep){
       if (debugFlag) 
              opserr << "ManzariDafalias (Tag: " << this->getTag() << "): SubStepping did not converge in " << mMaxSubStep << " substeps." << endln;
        return -3;
    }

    Vector TrialStress(6);
    Matrix aC(6,6), aCep(6,6), aCepConsistent(6,6);
    double CurVoidRatio;

    CurVoidRatio      = m_e_init - (1 + m_e_init) * GetTrace(CurStrain);
    NextVoidRatio     = m_e_init - (1 + m_e_init) * GetTrace(NextStrain);

    // elastic trial strain
    NextElasticStrain = CurElasticStrain + (NextStrain - CurStrain);
    NextAlpha         = CurAlpha;
    NextFabric        = CurFabric;
    NextDGamma        = 0.0;

    // elastic trial stress
    GetElasticModuli(CurStress, CurVoidRatio, mK, mG); 
    GetElasticModuli(CurStress, CurVoidRatio, K, G); // This is needed. Check why?
    GetStiffness(aC, K, G);
    Vector trialIncrement(6); DoubleDot4_2(trialIncrement, aC, NextElasticStrain - CurElasticStrain);
    TrialStress = CurStress + trialIncrement;

    // In case of pure elastic response
    NextStress     = TrialStress;
    aCepConsistent = aCep = aC;

    // Trial yield function
    double NextF = GetF(NextStress, NextAlpha);
    double p     = one3 * GetTrace(NextStress);
    if (p < m_Pmin) 
    {
        double NextDLambda = 0;
        if (debugFlag)
             opserr << "The trial stress is in the negative pressure region!" << endln;
    
		// if ((NextF <= mTolF) && (p >= 0))
		// {
		// 			NextDLambda = (m_Pmin - p) / K;
		// 			NextElasticStrain += one3 * NextDLambda * mI1;
		// 			NextStress -= K * NextDLambda * mI1;
		// 			NextDGamma = 0.0;
		// 			return 1;
		// }
		// 
		// 
        if (p < 0) NextStress = m_Pmin * mI1;



        Vector Delta0(20), Delta1(19), InVariants(44), Delta(20);
        SetManzariComponent(Delta1, NextStress, NextAlpha, NextFabric, NextDGamma);
        for(int ii = 0; ii < 19; ii++)
            Delta0(ii) = Delta1(ii);
        Delta0(19) = NextDLambda;
        SetManzariStateInVar(InVariants, NextStrain, CurStrain, CurStress, CurElasticStrain, CurAlpha, CurFabric,
                        CurVoidRatio, NextVoidRatio, alpha_in);

        // do newton iterations
		// Comment: I have already implemented the tension-cutoff surface. It seems that it's not working properly.
		// Using explicit integrator for the time being.
        //errFlag = NewtonIter2_negP(Delta0, InVariants, Delta, aCepConsistent);
		errFlag = 0;
        // check if newton converged
        if (errFlag == 1)
        {
            NextStress.Extract(Delta, 0, 1.0);
            NextAlpha.Extract(Delta, 6, 1.0);
            NextFabric.Extract(Delta, 12, 1.0);
            NextDGamma = Delta(18);
            NextDLambda = Delta(19);
            // check if the results are acceptable
            errFlag = Check(TrialStress, NextStress, CurAlpha, NextAlpha);
        } else {
            if (debugFlag) 
                opserr << "ManzariDafalias (Tag: " << this->getTag() << "): Explicit integration" << endln;
            
            explicit_integrator(CurStress, CurStrain, CurElasticStrain, CurAlpha, CurFabric, alpha_in, NextStrain, 
                        NextElasticStrain, NextStress, NextAlpha, NextFabric, NextDGamma, NextVoidRatio, 
                        G, K, aC, aCep, aCepConsistent);
            errFlag = 1;
        }

    } else if (NextF > mTolF) {// elastoplastic response
 
        // Vector n_tr(6);
        // n_tr = GetNormalToYield(NextStress, NextAlpha);

        // if (fabs(DoubleDot2_2_Contr(NextAlpha - alpha_in, n_tr)) < 1.0e-7)
        // {
        //     NextAlpha = GetDevPart(NextStress) / p;
        // }


        Vector Delta0(19), InVariants(44), Delta(19);

        SetManzariComponent(Delta0, NextStress, NextAlpha, NextFabric, NextDGamma);
        SetManzariStateInVar(InVariants, NextStrain, CurStrain, CurStress, CurElasticStrain, CurAlpha, CurFabric,
                        CurVoidRatio, NextVoidRatio, alpha_in);

        // do newton iterations
        errFlag = NewtonIter2(Delta0, InVariants, Delta, aCepConsistent);
        
        // check if newton converged
        if (errFlag == 1)
        {
            NextStress.Extract(Delta, 0, 1.0);
            NextAlpha.Extract(Delta, 6, 1.0);
            NextFabric.Extract(Delta, 12, 1.0);
            NextDGamma = Delta(18);
            // check if the results are acceptable
            errFlag = Check(TrialStress, NextStress, CurAlpha, NextAlpha);
        }

        // try the considerations to get an acceptable solution
        if (mScheme == INT_BackwardEuler)    // I can add the option for pure Backward Euler here.
        {
            // try different approaches and continue until a solution is found
            while(errFlag != 1)
            {
                if (errFlag == -1) SchemeControl = 3; // do an explicit integration
                if (errFlag == -2) SchemeControl = 2; // do sub-stepping

                Vector StrainInc(6), cStress(6), cStrain(6), cAlpha(6), cFabric(6), cAlpha_in(6), cEStrain(6);
                Vector nStrain(6) ,nEStrain(6), nStress(6), nAlpha(6), nFabric(6);
                Matrix nCe(6,6), nCep(6,6), nCepC(6,6);
                double nDGamma, nVoidRatio, nG, nK;
                int numSteps;

                // original strain increment
                StrainInc = NextStrain - CurStrain;

                // create temporary variables
                cStress = CurStress; cStrain = CurStrain; cAlpha = CurAlpha; cFabric = CurFabric;
                cAlpha_in = alpha_in; cEStrain = CurElasticStrain;

                if (SchemeControl == 1)
                {
                    // use numSteps steps of explicit integration as an initial guess to the newton iteration
                    numSteps = 50;
                    if (debugFlag) 
						opserr << "ManzariDafalias (Tag: " << this->getTag() << "): Explicit step as initial guess" << endln;
                    for(int ii=1; ii <= numSteps; ii++)
                    {
                        nStrain = cStrain + StrainInc / numSteps;
                        ForwardEuler(cStress, cStrain, cEStrain, cAlpha, cFabric, cAlpha_in, nStrain,
                                nEStrain, nStress, nAlpha, nFabric, nDGamma, nVoidRatio, 
                                nG, nK, nCe, nCep, nCepC);
                        //ModifiedEuler(cStress, cStrain, cEStrain, cAlpha, cFabric, cAlpha_in, nStrain,
                        //        nEStrain, nStress, nAlpha, nFabric, nDGamma, nVoidRatio, 
                        //        nG, nK, nCe, nCep, nCepC);
                        cStress = nStress; cStrain = nStrain; cAlpha = nAlpha; cFabric = nFabric; 
                    }
                    // do newton iterations
                    SetManzariComponent(Delta0, nStress, nAlpha, nFabric, nDGamma);
                    errFlag = NewtonIter2(Delta0, InVariants, Delta, aCepConsistent);
                    // check if newton converged
                    if (errFlag == 1) 
                    {
                        NextStress.Extract(Delta, 0, 1.0);
                        NextAlpha.Extract(Delta, 6, 1.0);
                        NextFabric.Extract(Delta, 12, 1.0);
                        NextDGamma = Delta(18);

                        // check validity of the solution
                        errFlag = Check(TrialStress, NextStress, CurAlpha, NextAlpha);
                        // if not valid do implicit substepping
                        if (errFlag != 1)
                        {
                            SchemeControl += 1;
                            continue;
                        }
                    } else {
                        SchemeControl += 1;
                        continue;
                    }
                // explicit guess did not work, now do implicit substepping
                } else if (SchemeControl == 2) {

                    if (debugFlag) 
                        opserr << "ManzariDafalias (Tag: " << this->getTag() << "): Implicit sub-stepping" << endln;

                    implicitLevel++;
                    nStrain = cStrain + StrainInc / 2;
                    // do a recursive BackwardEuler_CPPM on the first half of the strain increment
                    errFlag = BackwardEuler_CPPM(cStress, cStrain, cEStrain, cAlpha, cFabric, cAlpha_in, nStrain,
                                nEStrain, nStress, nAlpha, nFabric, nDGamma, nVoidRatio, 
                                nG, nK,nCe, nCep, nCepC, implicitLevel);
                    // check if maximum number of substepping levels is reached
                    if (errFlag == -3){
                        // do explicit integration over this strain increment
                        SchemeControl += 1;
                        continue;
                    }

                    cStress = nStress; cStrain = nStrain; cAlpha = nAlpha; cFabric = nFabric; 
                        
                    nStrain = cStrain + StrainInc / 2;
                    // do a recursive BackwardEuler_CPPM on the second half of the strain increment
                    errFlag = BackwardEuler_CPPM(cStress, cStrain, cEStrain, cAlpha, cFabric, cAlpha_in, nStrain, 
                        nEStrain, nStress, nAlpha, nFabric, nDGamma, nVoidRatio, nG, nK,nCe, nCep, 
                        nCepC, implicitLevel);
                    // check if maximum number of substepping levels is reached
                    if (errFlag == -3){
                        // do explicit integration over this strain increment
                        SchemeControl += 1;
                        continue;
                    }

                    // Update results from substepping
                    if (errFlag == 1)
                    {
                        NextStress = nStress;
                        NextAlpha  = nAlpha;
                        NextFabric = nFabric;
                        NextDGamma = nDGamma;
                        aC = nCe;
                        aCep = nCep;
                        aCepConsistent = nCepC;
                    } else {
                        SchemeControl += 1;
                        continue;
                    }

                } 
                // do explicit integration on this strain increment
                else {
                    if (debugFlag) 
                        opserr << "ManzariDafalias (Tag: " << this->getTag() << "): Explicit integration" << endln;
                    
                    explicit_integrator(CurStress, CurStrain, CurElasticStrain, CurAlpha, CurFabric, alpha_in, NextStrain, 
                                NextElasticStrain, NextStress, NextAlpha, NextFabric, NextDGamma, NextVoidRatio, 
                                G, K, aC, aCep, aCepConsistent);
                    errFlag = 1;
                }
            }
        }


        Vector n(6), d(6), b(6), R(6), dPStrain(6); 
        double Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, B, C, D;
        GetStateDependent(NextStress, NextAlpha, NextFabric, NextVoidRatio, alpha_in, n, d, b, Cos3Theta, h, psi, alphaBtheta, 
                alphaDtheta, b0, A, D, B, C, R);
    
        auto variantTmp25 = R; ToCovariant(variantTmp25, variantTmp25);
        dPStrain          = NextDGamma * variantTmp25;
        NextElasticStrain = CurElasticStrain + (NextStrain - CurStrain) - dPStrain;
        // GetElasticModuli(NextStress, CurVoidRatio, NextVoidRatio, NextElasticStrain, CurElasticStrain, K, G);
        // aC                = GetStiffness(K, G);
        aCep              = GetElastoPlasticTangent(NextStress, NextDGamma, CurStrain, NextStrain, G, K, B, C, D, h, n, d, b);
    }

    Ce = aC;
    Cep = aCep;
    Cep_Consistent = aCepConsistent;

    return errFlag;
}


double
ManzariDafalias::IntersectionFactor(const Vector& CurStress, const Vector& CurStrain, const Vector& NextStrain, const Vector& CurAlpha, 
    double a0, double a1) const
{
    double a = a0;
    double G, K, vR, f, f0, f1;
    Vector dSigma(6), dSigma0(6), dSigma1(6), strainInc(6);
    Matrix stiffness(6,6);

    strainInc = NextStrain - CurStrain;

    vR      = m_e_init - (1 + m_e_init) * GetTrace(CurStrain + a0 * strainInc);
    GetElasticModuli(CurStress, vR, K, G);
    GetStiffness(stiffness, K, G);
    DoubleDot4_2(dSigma0, stiffness, strainInc); dSigma0 *= a0;
    f0 = GetF(CurStress + dSigma0, CurAlpha);

    vR      = m_e_init - (1 + m_e_init) * GetTrace(CurStrain + a1 * strainInc);
    GetElasticModuli(CurStress, vR, K, G);
    GetStiffness(stiffness, K, G);
    DoubleDot4_2(dSigma1, stiffness, strainInc); dSigma1 *= a1;
    f1 = GetF(CurStress + dSigma1, CurAlpha);

    for (int i = 1; i <= 10; i++)
    {
        a    = a1 - f1 * (a1-a0)/(f1-f0);
        GetStiffness(stiffness, K, G);
        DoubleDot4_2(dSigma, stiffness, strainInc); dSigma *= a;
        f    = GetF(CurStress + dSigma, CurAlpha);
        if (fabs(f) < mTolF) 
        {
            if (debugFlag) opserr << "Found alpha in " << i << " steps" << ", alpha = " << a << endln;
            break;
        }
        if (f * f0 < 0)
        {
            a1 = a;
            f1 = f;
        } else {
            f1 = f1 * f0 / (f0 + f);
            a0 = a;
            f0 = f;
        }

        if (i == 10) 
        {
            if (debugFlag) opserr << "Didn't find alpha!" << endln;
            a = 0;
            break;
        }
    }
    if (a > 1 - small) a = 1.0;
    if (a < small) a = 0.0;
    return a;
}


double
ManzariDafalias::IntersectionFactor_Unloading(const Vector& CurStress, const Vector& CurStrain, const Vector& NextStrain, const Vector& CurAlpha) const
{
    double a = 0.0, a0 = 0.0 , a1 = 1.0, da;
    double G, K, vR, f;
    int nSub = 20;
    Vector dSigma(6), dSigma0(6), dSigma1(6), strainInc(6);
    Matrix stiffness(6,6);

    strainInc = NextStrain - CurStrain;
    
    
    vR    = m_e_init - (1 + m_e_init) * GetTrace(CurStrain ); 
    GetElasticModuli(CurStress, vR, K, G);
    GetStiffness(stiffness, K, G);
    DoubleDot4_2(dSigma, stiffness, strainInc);

    for (int i = 1; i < nSub; i++)
    {
        da = (a1 - a0)/2.0;
        a = a1 - da;
        f    = GetF(CurStress + a * dSigma, CurAlpha);
        if (f > mTolF)
        {
            a1 = a;
        } else if (f < -mTolF) {
            a0 = a;
            break;
        } else {
            if (debugFlag) 
                opserr << "Found alpha - Unloading" << ", a = " << a << endln;
            return a;
        }

        if (i == nSub) {
            if (debugFlag) 
                opserr << "Didn't find alpha! - Unloading" << ", a0 = " << a0 << ", a1 = " << a1 << endln;
            return 0.0;
        }
    } 
    if (debugFlag) 
        opserr << "Found alpha - Unloading" << ", a0 = " << a0 << ", a1 = " << a1 << endln;
    return IntersectionFactor(CurStress, CurStrain, NextStrain, CurAlpha, a0, a1);
}


void    
ManzariDafalias::Stress_Correction(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
        const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
        Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
        double& NextDGamma, double& NextVoidRatio,  double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) const
{
    if (!mStressCorrectionInUse) return;

    Vector n(6), d(6), b(6), dPStrain(6), R(6), devStress(6), dSigma(6), dAlpha(6), dSigmaP(6), aBar(6), zBar(6);
    Vector r(6), dfrOverdSigma(6), dfrOverdAlpha(6);
    double Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0;
    double A, B, C, D, p, fr, lambda, NextDLambda;
    int maxIter = 50;

    // see if p < 0
    p = one3 * GetTrace(NextStress) + m_Presidual;
    if (p < m_Pmin + m_Presidual)
    {
        p = m_Pmin + m_Presidual;
        if (false)
        {
        fr = GetF(NextStress, NextAlpha);
        if (fr < mTolF)
        {
            NextDLambda = (m_Pmin - p) / K;
            NextElasticStrain += one3 * NextDLambda * mI1;
            NextStress += K * NextDLambda * mI1;
            NextDGamma = 0.0;
            GetStiffness(aC, K, G); aCep_Consistent = aCep = aC;

        } else {

            // Do Newton iterations to find NextDGamma
            GetStateDependent(NextStress, NextAlpha, NextFabric, NextVoidRatio, alpha_in, n, d, b, Cos3Theta, h, psi, alphaBtheta, alphaDtheta, 
                    b0, A, D, B, C, R);
            GetDevPart(R, R);
            NextDGamma  = 0.0;
            NextDLambda = 0.0;

            Vector devPartTmp34(6); GetDevPart(devPartTmp34, NextStress);
            Vector N(6); N = devPartTmp34 - p*NextAlpha;
            double fr1  = GetNorm_Contr(N)-root23*m_m*p;
            double fr2  = m_Pmin - p;
            double J11, J12, J21, J22;

            for (int i = 1; i <= maxIter; i++)
            {
                J11 = DoubleDot2_2_Contr(N/GetNorm_Contr(N),-2.0*G*R+K*D*NextAlpha)+root23*m_m*K*D;
                J12 = DoubleDot2_2_Contr(N/GetNorm_Contr(N),-K*NextAlpha)-root23*m_m*K;
                J21 = K*D;
                J22 = -K;
                
                double det = 1.0 / (J11*J22-J12*J21);

                NextDGamma  -= det * (J22*fr1-J12*fr2);
                NextDLambda -= det * (J11*fr2-J21*fr1);

                Vector devPartTmp35(6); GetDevPart(devPartTmp35, NextStress);
                N = devPartTmp35 - p*NextAlpha - 2.0*G*NextDGamma*R + K*(D*NextDGamma-NextDLambda)*NextAlpha;

                fr1  = GetNorm_Contr(N)-root23*m_m*(p-K*(D*NextDGamma-NextDLambda));
                fr2  = m_Pmin - p + K*(D*NextDGamma-NextDLambda);


                if (fabs(fr1) + fabs(fr2)  < mTolF)
                    break;

                if(i == maxIter)
                {
                    if (debugFlag) 
                        opserr << "Still outside with f =  " << fr << endln;
                    NextStress = m_Pmin * mI1;
                    NextAlpha.Zero();
                    return;
                }
                
            }

            p = one3 * GetTrace(NextStress) + m_Presidual;

            Vector dPStrain(6);
            ToCovariant(dPStrain, NextDGamma * R + one3*(NextDGamma*D - NextDLambda) * mI1);
            NextElasticStrain -= dPStrain;
            NextStress -= aC * dPStrain;
        }

    }
        NextStress = p * mI1;
        NextAlpha.Zero();
        return;
    } else {
    
        // See if NextStress is outside yield surface
        fr = GetF(NextStress, NextAlpha);

        if (fabs(fr) < mTolF)
        {
            if (debugFlag) 
                opserr << "ManzariDafalias::StressCorrection() Stress state inside yield surface." << endln;
            return;
        } else {
            Vector nStress = NextStress;
            Vector nAlpha  = NextAlpha;
            for (int i = 1; i <= maxIter; i++)
            {
                if (debugFlag) 
                    opserr << "ManzariDafalias::StressCorrection() Stress state outside yield surface. Correction step =  " << i << ", f = " << fr << endln;
                
                GetDevPart(devStress, nStress);
            
                // do I need to update G and K? check this!
                // GetElasticModuli(CurStress, CurVoidRatio, K, G);

                GetStiffness(aC, K, G);

                GetStateDependent(nStress, nAlpha, NextFabric, NextVoidRatio, alpha_in, n, d, b, Cos3Theta, h, psi, alphaBtheta, alphaDtheta, 
                    b0, A, D, B, C, R);

                auto variantTmp26 = R; ToCovariant(variantTmp26, variantTmp26);
                Vector covariantR(6); covariantR = variantTmp26;
                DoubleDot4_2(dSigmaP, aC, covariantR);
                aBar = two3 * h * b;
                r = devStress / p ;
                dfrOverdSigma = n - one3 * DoubleDot2_2_Contr(n, r) * mI1;
                dfrOverdAlpha = - p * n;
                lambda = fr / (DoubleDot2_2_Contr(dfrOverdSigma, dSigmaP)-DoubleDot2_2_Contr(dfrOverdAlpha, aBar));

                if (fabs(GetF(nStress - lambda * dSigmaP, nAlpha + lambda * aBar)) < fabs(fr)) {
                    nStress -= lambda * dSigmaP;
                    nAlpha  += lambda * aBar;
                }
                else {
                    lambda = fr / DoubleDot2_2_Contr(dfrOverdSigma, dfrOverdSigma);
                    if (fabs(GetF(nStress - lambda * dfrOverdSigma, nAlpha)) < fabs(fr))
                        nStress -= lambda * dfrOverdSigma;
                    else
                    {
                        if (debugFlag)
                            opserr << "ManzariDafalias::StressCorrection() Couldn't decrease the yield function." << endln;
                        return;
                    }
                }
                
                fr = GetF(nStress, nAlpha);
                if (fabs(fr) < mTolF)
                {
                    NextStress = nStress;
                    NextAlpha  = nAlpha;
                    break;
                }

                if (i == maxIter)
                {
                    if (debugFlag) 
                        opserr << "Still outside with f =  " << fr << endln;
                    if (GetF(CurStress, NextAlpha) < mTolF)
                    {
                        Vector dSigma = NextStress - CurStress;
                        double alpha_up = 1.0;
                        double alpha_mid = 0.5;
                        double alpha_down = 0.0;
                        double fr_old = GetF(CurStress + alpha_mid * dSigma, NextAlpha);
                        for (int jj = 0; jj < maxIter; jj++)
                        {
                            if (fr_old < 0.0)
                            {
                               alpha_down = alpha_mid;
                               alpha_mid = 0.5 * (alpha_up + alpha_mid);
                            } else {
                               alpha_up = alpha_mid;
                               alpha_mid = 0.5 * (alpha_down + alpha_mid);
                            } 

                            fr_old = GetF(CurStress + alpha_mid * dSigma, NextAlpha);

                            if (fabs(fr_old) < mTolF)
                            {
                                NextStress = CurStress + alpha_mid * dSigma;
                                break;
                            }       
                            if(jj == maxIter)
                                //if (debugFlag) 
                                    opserr << "Still outside with f =  " << fr_old << endln;
                        }
                    } else {
                        NextStress = CurStress;
                        NextAlpha  = CurAlpha;
                        NextFabric = CurFabric;
                    }
                }
                
                p = one3 * GetTrace(NextStress) + m_Presidual;
            }
            Matrix compliance(6,6); GetCompliance(compliance, K, G);
            Vector elasticIncrement(6); DoubleDot4_2(elasticIncrement, compliance, NextStress - CurStress);
            NextElasticStrain = CurElasticStrain + elasticIncrement;
            aCep = GetElastoPlasticTangent(NextStress, NextDGamma, CurStrain, NextStrain, G, K, B, C, D, h, n, d, b);
            aCep_Consistent = aCep;
        }
    }
    return;
}


int
ManzariDafalias::NewtonIter(const Vector& xo, const Vector& inVar, Vector& x, Matrix& aCepPart)
{
    // Newton Iterations, returns 1 : converged 
    //                            0 : did not converge in MaxIter number of iterations
    //                           -1 : the jacobian is singular or system cannot be solved
    // This function uses the full Jacobian matrix
    
    int MaxIter = 50;
    int MaxLS   = 10;
    int ResSize = xo.Size();
    int errFlag = 0;
    bool jacoFlag = true;
    void (ManzariDafalias::*jacoFunc)(Matrix&, const Vector&, const Vector&) const;
    // Declare variables to be used
    static Vector sol(ResSize);
    static Vector R(ResSize), R2(ResSize);
    static Vector dX(ResSize);
    static Vector norms(ResSize+1);
	static Vector aux;
    static Matrix jaco(ResSize,ResSize);
    static Matrix jInv(ResSize,ResSize);
    double normR1, alpha;
    double aNormR1, aNormR2;

    switch (mJacoType) {
        case 0:
            jacoFunc = &ManzariDafalias::GetFDMJacobian;
            break;
        case 1:
            jacoFunc = &ManzariDafalias::GetJacobian;
            break;
        default :
            jacoFunc = &ManzariDafalias::GetJacobian;
    }

	if (!jacoFlag)
		SetManzariComponent(aux, mSigma_n, mAlpha_n, mFabric_n, mDGamma_n);

    sol = xo;
    alpha = 1.0;

	GetResidual(R, sol, inVar);
	aNormR1 = R.Norm();
	normR1 = 0.0;
	double tolMaterial = 1.0e-4 * aNormR1;

    for(mIter = 1; mIter <= MaxIter; mIter++)
    { 
		if (debugFlag) 
			opserr << "Iteration = " << (int)mIter << " , NewtonDecr = " << normR1 << " (tol = " << mTolR << ")" << ", Actual norm(R) = " << aNormR1 << endln;


		if (aNormR1 < mTolR + tolMaterial)
		{
			errFlag = 1;
			Matrix jInv(19, 19);
			jaco.Invert(jInv);
			aCepPart.Zero();
			aCepPart.Extract(jInv, 0, 0, 1.0);
			break;
		}

        if (jacoFlag)
            (this->*jacoFunc)(jaco, sol, inVar);
        else
            (this->*jacoFunc)(jaco, aux, inVar);
        
        errFlag = jaco.Solve(R, dX);
        if (errFlag != 0) 
        {
            if (debugFlag)
                opserr << "ManzariDafalias (Tag: " << this->getTag() << "): Singular Matrix in Newton iterations - Jacobian!" << endln;
            errFlag = -1;
            break;
        }
        

        //for (int i = 1; i <= MaxLS; i++)
        //{
        //    R2      = GetResidual(sol - alpha * dX, inVar);
        //    aNormR2 = R2.Norm();
        //    //if (debugFlag) 
        //        opserr << "            LS Iter = " << (int) i << " , alpha = " << alpha << " , norm(R) = " << aNormR2 << endln;
		//
        //    if (aNormR2 < aNormR1)
        //    {
        //        sol -= alpha * dX;
        //        normR1 = fabs(alpha*R2^dX);
        //        aNormR1 = aNormR2;
        //        alpha = 1.0;
        //        break;
        //    } else {
        //        if (i == MaxLS) {
        //            sol -=  dX;
        //            alpha = 1.0;
		//			R = GetResidual(sol , inVar);
		//			aNormR1 = R.Norm();
        //            break;
        //        }
        //        // double alpha_o = alpha;
        //        // alpha = alpha * alpha * aNormR1 / (2.0 * (aNormR2 + alpha * aNormR1 - aNormR1));
        //        // if (alpha < 0.8 * alpha_o) alpha = 0.8 * alpha_o;
		//		alpha *= 0.8;
        //    }
        //}

		sol -= dX;
		GetResidual(R, sol, inVar);
		aNormR1 = R.Norm();
		normR1 = -1.0 * R ^ dX;
		        
    }

    return errFlag;
}

int
ManzariDafalias::NewtonIter2(const Vector& xo, const Vector& inVar, Vector& sol, Matrix& aCepPart)
{
    // Newton Iterations, returns 1 : converged 
    //                            0 : did not converge in MaxIter number of iterations
    //                           -1 : the jacobian is singular or system cannot be solved

    int MaxIter = 30;
    int MaxLS   = 15;
    int errFlag = 0;
    
    // residuals and increments
    Vector delSig(6), delAlph(6), delZ(6);
    Vector del(19), res(19), res2(19);
    double normR1 = 1.0, alpha = 1.0;
    double aNormR1 = 1.0, aNormR2 = 1.0;
    
    sol = xo;
	res.Zero();
	NewtonRes(res, sol, inVar);
	aNormR1 = res.Norm();
	double tolR_loc = aNormR1 * mTolR + mTolR;

    if(debugFlag) 
        opserr << "ManzariDafalias (Tag: " << this->getTag() << ") Newton Iterations:" << endln;

    for (mIter = 1; mIter <= MaxIter; mIter++) {
		if (debugFlag)
			opserr << "Iteration = " << (int)mIter << " , NewtonDecr = " << normR1 << " (tol = " << mTolR << ")" << ", Actual norm(R) = " << aNormR1 << endln;

		if (aNormR1 < tolR_loc)
		{
			errFlag = 1;
			break;
		}

        errFlag        = NewtonSol(sol, inVar, del, aCepPart);
        if (errFlag < 0)
            return errFlag;

        normR1        = res^del;
        
        //if ((normR1 > 0) && fabs(normR1) > 1.0e-4)
        //    del = -1.0 * res;
        
        //for (int i = 1; i <= MaxLS; i++)
        //{
        //    if (alpha * del.Norm() < 1.0e-10)
        //    {
        //        sol += (alpha * del);
        //        alpha = 1.0;
        //        break;
        //    }
        //    
        //    res2    = NewtonRes(sol + (alpha * del), inVar);
        //    aNormR2 = res2.Norm();
		//
        //    if(debugFlag) 
        //        opserr << "            LS Iter = " << (int) i << " , alpha = " << alpha << " , norm(R) = " << aNormR2 << " (normR1 = " << aNormR1 << ")" << endln;
		//
        //    if ((aNormR2 <= aNormR1) || (aNormR2 < mTolR))
        //    {
        //        sol += (alpha * del);
        //        normR1 = alpha*(res2^del);
        //        aNormR1 = aNormR2;
        //        alpha = 1.0;
        //        break;
        //    } else {
        //        // double alpha_o = alpha;
        //        // alpha = alpha * alpha * aNormR1 / (2.0 * (aNormR2 + alpha * aNormR1 - aNormR1));
        //        // if (alpha < 0.8 * alpha_o) alpha = 0.8 * alpha_o;
        //        // 
        //        // alpha = -1.0 * normR2 / (2.0 * (f2 - f1 - normR2));
        //        // alpha = (alpha < 0.3 * alpha_o) ? 0.3 * alpha_o : alpha;
        //        // alpha = (alpha > 1.1 * alpha_o) ? 1.1 * alpha_o : alpha;
		//
        //        alpha *= 0.8;
        //    }
        //    
        //    if (i == MaxLS) {
        //        sol +=  del;
        //        alpha = 1.0;
        //        break;
        //    }
        //}

		sol += del;
		res.Zero();
		NewtonRes(res, sol, inVar);
		aNormR1 = res.Norm();
    }
    
    return errFlag;
}


void
ManzariDafalias::NewtonRes(Vector& result, const Vector& x, const Vector& inVar) const
{
    Vector eStrain(6), strain(6), curStrain(6), curEStrain(6), TrialElasticStrain(6), dEstrain(6); // Strain
    Vector stress(6), alpha(6), curStress(6), curAlpha(6), alpha_in(6);
    Vector fabric(6), curFabric(6);
    double dGamma, voidRatio;
    // state dependent variables
    Matrix aD(6,6);
    Vector n(6), d(6), b(6), R(6), devStress(6), r(6), aBar(6), zBar(6); 
    double Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, B, C, D;
        
    // residuals
    Vector R1(6); Vector R2(6); Vector R3(6); 
    double R4;
    
    // read the trial values
    stress.Extract(x, 0, 1.0);
    alpha.Extract(x, 6, 1.0);
    fabric.Extract(x, 12, 1.0);
    dGamma = x(18);

    // current iteration invariants
    strain.Extract(inVar, 0, 1.0);
    curStrain.Extract(inVar, 6, 1.0);
    curStress.Extract(inVar, 12, 1.0);
    curEStrain.Extract(inVar, 18, 1.0);
    curAlpha.Extract(inVar, 24, 1.0);
    curFabric.Extract(inVar, 30, 1.0);
    // curVoidRatio = inVar(36);
    voidRatio = inVar(37);
    alpha_in.Extract(inVar,38,1.0);

    // elastic trial strain
    TrialElasticStrain = curEStrain + (strain - curStrain);
    GetCompliance(aD, mK, mG);

    GetStateDependent(stress, alpha, fabric, voidRatio, alpha_in, n, d, b, Cos3Theta, h, psi, alphaBtheta, alphaDtheta, 
                      b0, A, D, B, C, R);

    // devStress = GetDevPart(stress);
    // p = one3 * GetTrace(stress);
    // p = p < small ? small : p;
    aBar = two3 * h * b;
    zBar = -1.0 * m_cz * Macauley(-1.0 * D) * (m_z_max * n + fabric);
        
    dEstrain = aD * (stress - curStress);
    eStrain = curEStrain + dEstrain;
        
    auto variantTmp27 = R; ToCovariant(variantTmp27, variantTmp27);
    R1 = eStrain - TrialElasticStrain + dGamma * variantTmp27;
    R2 = alpha   - curAlpha           - dGamma * aBar;
    R3 = fabric  - curFabric          - dGamma * zBar;
    R4 = GetF(stress, alpha);


    Vector res(19);
    // fill out residual vector
    res.Assemble(R1, 0, 1.0);
    res.Assemble(R2, 6, 1.0);
    res.Assemble(R3, 12, 1.0);
    res(18) = R4;

    result = res;
}

VectorND<19>
ManzariDafalias::NewtonRes(const VectorND<19>& x, const VectorND<44>& inVar) const
{
    VectorND<6> stress, alpha, fabric, strain, curStrain, curStress, curEStrain;
    VectorND<6> curAlpha, curFabric, alpha_in;
    for (int i = 0; i < 6; ++i) {
        stress(i) = x(i);
        alpha(i) = x(i + 6);
        fabric(i) = x(i + 12);
        strain(i) = inVar(i);
        curStrain(i) = inVar(i + 6);
        curStress(i) = inVar(i + 12);
        curEStrain(i) = inVar(i + 18);
        curAlpha(i) = inVar(i + 24);
        curFabric(i) = inVar(i + 30);
        alpha_in(i) = inVar(i + 38);
    }
    double dGamma = x(18), voidRatio = inVar(37);

    auto TrialElasticStrain = curEStrain + (strain - curStrain);
    auto aD = GetCompliance(mK, mG);

    VectorND<6> n, d, b, R;
    double Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, B, C, D;
    GetStateDependent(stress, alpha, fabric, voidRatio, alpha_in, n, d, b,
        Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, D, B, C, R);

    auto aBar = two3 * h * b;
    auto zBar = -1.0 * m_cz * Macauley(-1.0 * D) * (m_z_max * n + fabric);
    auto dEstrain = aD * (stress - curStress);
    auto eStrain = curEStrain + dEstrain;

    auto R1 = eStrain - TrialElasticStrain + dGamma * ToCovariant(R);
    auto R2 = alpha - curAlpha - dGamma * aBar;
    auto R3 = fabric - curFabric - dGamma * zBar;
    double R4 = GetF(stress, alpha);

    VectorND<19> res{};
    res.assemble(0, R1, 1.0);
    res.assemble(6, R2, 1.0);
    res.assemble(12, R3, 1.0);
    res(18) = R4;
    return res;
}


int 
ManzariDafalias::NewtonSol(const Vector &xo, const Vector &inVar, Vector& del, Matrix& Cep) const
{
    Vector eStrain(6), strain(6), curStrain(6), curEStrain(6), TrialElasticStrain(6), dEstrain(6); // Strain
    Vector stress(6), alpha(6), curStress(6), curAlpha(6), alpha_in(6);
    Vector fabric(6), curFabric(6);
    double dGamma, voidRatio;
    // state dependent variables
    Matrix aD(6,6), aC(6,6);
    Vector n(6), n2(6), d(6), b(6), R(6), devStress(6), r(6), aBar(6), zBar(6); 
    double Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, B, C, D, p, normR, gc;
        
    // analytical Jacobian
    double AlphaAlphaInDotN;
    // Differentials of quantities with respect to Sigma
    Matrix dnOverdSigma(6,6), dAbarOverdSigma(6,6), dROverdSigma(6,6), dZbarOverdSigma(6,6);
    Vector dPsiOverdSigma(6), db0OverdSigma(6), dCos3ThetaOverdSigma(6), dAdOverdSigma(6), dhOverdSigma(6),
        dgOverdSigma(6), dAlphaDOverdSigma(6), dCOverdSigma(6), dBOverdSigma(6), dAlphaBOverdSigma(6), dDOverdSigma(6);
    // Differentials of quantities with respect to Alpha
    Matrix dnOverdAlpha(6,6), dAbarOverdAlpha(6,6), dROverdAlpha(6,6), dZbarOverdAlpha(6,6);
    Vector dCos3ThetaOverdAlpha(6), dAdOverdAlpha(6), dhOverdAlpha(6), dgOverdAlpha(6), dAlphaDOverdAlpha(6), 
        dCOverdAlpha(6), dBOverdAlpha(6), dAlphaBOverdAlpha(6), dDOverdAlpha(6);
    // Differentials of quantities with respect to Fabric
    Matrix dZbarOverdFabric(6,6), dROverdFabric(6,6);
    Vector dAdOverdFabric(6), dDOverdFabric(6), dfOverdSigma(6), dfOverdAlpha(6);

    // Variables needed to solve the system of equations
    Matrix    DAlpha(6,6), DFabric(6,6), DSigma(6,6);
    Matrix    CAlpha(6,6), CFabric(6,6), CSigma(6,6), ASigma(6,6), ZSigma(6,6);
    Vector    ALambda(6), AConstant(6), ZLambda(6), ZConstant(6), LSigma(6), 
            SLambda(6), SConstant(6);
    double    LConstant;

    // Flags to consider the threshold values
    double dpFlag = 1.0, dnFlag = 1.0, dhFlag = 1.0;
    
    // residuals
    Vector R1(6); Vector R2(6); Vector R3(6); double R4;
    
    // read the trial values
    stress.Extract(xo, 0, 1.0);
    alpha.Extract(xo, 6, 1.0);
    fabric.Extract(xo, 12, 1.0);
    dGamma = xo(18);
        
    // current iteration invariants
    strain.Extract(inVar, 0, 1.0);
    curStrain.Extract(inVar, 6, 1.0);
    curStress.Extract(inVar, 12, 1.0);
    curEStrain.Extract(inVar, 18, 1.0);
    curAlpha.Extract(inVar, 24, 1.0);
    curFabric.Extract(inVar, 30, 1.0);
    // curVoidRatio = inVar(36);
    voidRatio = inVar(37);
    alpha_in.Extract(inVar,38,1.0);

    // elastic trial strain
    TrialElasticStrain = curEStrain + (strain - curStrain);
    GetStiffness(aC, mK, mG);
    GetCompliance(aD, mK, mG);

    GetStateDependent(stress, alpha, fabric, voidRatio, alpha_in, n, d, b, Cos3Theta, h, psi, alphaBtheta, alphaDtheta, 
                    b0, A, D, B, C, R);
    if (fabs(DoubleDot2_2_Contr(alpha - alpha_in,n)) <= 1.0e-10)
    {
        AlphaAlphaInDotN = 1.0e-10;
        dGamma = 0.0;
        dhFlag = 0.0;
    } else {
        AlphaAlphaInDotN = fabs(DoubleDot2_2_Contr(alpha - alpha_in,n));
        dhFlag = 1.0;
    }

    Vector singleDotTmp42(6); SingleDot(singleDotTmp42, n,n);
    n2 = singleDotTmp42;
    GetDevPart(devStress, stress);
    p = one3 * GetTrace(stress);
    p = p < small ? small : p;
    dpFlag = p < small ? 0.0 : 1.0;
    r = devStress - p * alpha;
    normR = GetNorm_Contr(r);
    dnFlag = (normR == 0 ? 0.0 : 1.0);
    gc = g(Cos3Theta, m_c);
    aBar = two3 * h * b;
    zBar = -1.0 * m_cz * Macauley(-1.0 * D) * (m_z_max * n + fabric);
        
    dEstrain = aD * (stress - curStress);
    eStrain = curEStrain + dEstrain;
        
    auto variantTmp28 = R; ToCovariant(variantTmp28, variantTmp28);
    R1 = eStrain - TrialElasticStrain + dGamma * variantTmp28;
    R2 = alpha   - curAlpha           - dGamma * aBar;
    R3 = fabric  - curFabric          - dGamma * zBar;
    R4 = GetF(stress, alpha);


    // d...OverdSigma : Arranged by order of dependence
    Matrix dyadicTmp43(6,6); Dyadic2_2(dyadicTmp43, n,mI1);
    Matrix dyadicTmp44(6,6); Dyadic2_2(dyadicTmp44, n,n);
    Matrix dyadicTmp45(6,6); Dyadic2_2(dyadicTmp45, alpha,mI1);
    dnOverdSigma          = dnFlag * ( 1.0 / normR * (mIIdevCon - dpFlag*one3*dyadicTmp45 - 
        dyadicTmp44 + dpFlag*one3*DoubleDot2_2_Contr(alpha,n)*dyadicTmp43));
    dPsiOverdSigma        = dpFlag * one3 * m_ksi * m_lambda_c / m_P_atm * pow(p/m_P_atm, m_ksi-1) * mI1;
    db0OverdSigma         = dpFlag*(-b0 / (6.0*p) * mI1);

    auto variantTmp29 = dnOverdSigma; ToCovariant(variantTmp29, variantTmp29);
    Vector doubleDotTmp29(6); DoubleDot2_4(doubleDotTmp29, n2, variantTmp29);
    dCos3ThetaOverdSigma  = 3.0 * sqrt(6.0) * doubleDotTmp29;
    auto variantTmp30 = dnOverdSigma; ToCovariant(variantTmp30, variantTmp30);
    Vector doubleDotTmp30(6); DoubleDot2_4(doubleDotTmp30, fabric, variantTmp30);
    dAdOverdSigma         = m_A0 * MacauleyIndex(DoubleDot2_2_Contr(fabric, n)) * 
        doubleDotTmp30;
    auto variantTmp31 = dnOverdSigma; ToCovariant(variantTmp31, variantTmp31);
    Vector doubleDotTmp31(6); DoubleDot2_4(doubleDotTmp31, alpha-alpha_in, variantTmp31);
    dhOverdSigma          = dhFlag * (1.0 / AlphaAlphaInDotN * (db0OverdSigma - 
        h*doubleDotTmp31));

    dgOverdSigma          = pow(gc,2.0) * (1.0-m_c)/(2.0*m_c) * dCos3ThetaOverdSigma;

    dAlphaDOverdSigma     = m_Mc * exp(m_nd * psi) * (dgOverdSigma + m_nd * gc * dPsiOverdSigma);
    dCOverdSigma          = 3.0 * sqrt(1.5) * (1 - m_c)/m_c * dgOverdSigma;
    dBOverdSigma          = 1.5 * (1.0 - m_c)/m_c * (dgOverdSigma * Cos3Theta + gc * dCos3ThetaOverdSigma);
    dAlphaBOverdSigma     = m_Mc * exp(-1.0*m_nb*psi) * (dgOverdSigma - m_nb * gc * dPsiOverdSigma);

	if (p < 0.05 * m_P_atm)
	{
		double be = 7.2713;
		double temp1 = exp(7.6349 - 7.2713 * p);
		double D_factor = 1.0 / (1.0 + (exp(7.6349 - 7.2713 * p)));
		auto variantTmp32 = dnOverdSigma; ToCovariant(variantTmp32, variantTmp32);
		Vector doubleDotTmp32(6); DoubleDot2_4(doubleDotTmp32, alpha, variantTmp32);
		dDOverdSigma = D_factor * (dAdOverdSigma * (root23 * alphaDtheta - DoubleDot2_2_Contr(alpha, n)) +
			A * (root23 * dAlphaDOverdSigma - doubleDotTmp32)) -
			one3 * Macauley(D) * be * temp1 / pow(1 + temp1, 2) * mI1;
	}
	else {
		auto variantTmp33 = dnOverdSigma; ToCovariant(variantTmp33, variantTmp33);
		Vector doubleDotTmp33(6); DoubleDot2_4(doubleDotTmp33, alpha, variantTmp33);
		dDOverdSigma = dAdOverdSigma * (root23 * alphaDtheta - DoubleDot2_2_Contr(alpha, n)) +
			A * (root23 * dAlphaDOverdSigma - doubleDotTmp33);
	}
    Matrix dyadicTmp46(6,6); Dyadic2_2(dyadicTmp46, n, dAlphaBOverdSigma);
    Matrix dyadicTmp47(6,6); Dyadic2_2(dyadicTmp47, root23*alphaBtheta*n-alpha, dhOverdSigma);
    dAbarOverdSigma       = two3 * (dyadicTmp47 + 
        root23 * h * (dyadicTmp46+alphaBtheta * dnOverdSigma));

    Matrix transDotSigma(6,6), singleDotSigma(6,6);
    Trans_SingleDot4T_2(transDotSigma, dnOverdSigma, n);
    SingleDot2_4(singleDotSigma, n, dnOverdSigma);
    Matrix dyadicTmp48(6,6); Dyadic2_2(dyadicTmp48, mI1, dDOverdSigma);
    Matrix dyadicTmp49(6,6); Dyadic2_2(dyadicTmp49, (n2 - one3 * mI1),dCOverdSigma);
    Matrix dyadicTmp50(6,6); Dyadic2_2(dyadicTmp50, n, dBOverdSigma);
    dROverdSigma          = B * dnOverdSigma + dyadicTmp50 - C * 
        (transDotSigma + singleDotSigma) -
        dyadicTmp49 + one3 * dyadicTmp48;
	Matrix dyadicTmp51(6,6); Dyadic2_2(dyadicTmp51, m_z_max*n + fabric, dDOverdSigma);
	dZbarOverdSigma       = m_cz * MacauleyIndex(-1.0 * D) * dyadicTmp51
		- m_cz * Macauley(-1.0 * D) * m_z_max * dnOverdSigma;

    // d...OverdAlpha : Arranged by order of dependence
    Matrix dyadicTmp52(6,6); Dyadic2_2(dyadicTmp52, n,n);
    dnOverdAlpha          = dnFlag * (p / normR * (dyadicTmp52 - mIIcon));

    auto variantTmp34 = dnOverdAlpha; ToCovariant(variantTmp34, variantTmp34);
    Vector doubleDotTmp34(6); DoubleDot2_4(doubleDotTmp34, n2, variantTmp34);
    dCos3ThetaOverdAlpha  = 3.0 * sqrt(6.0) * doubleDotTmp34;
    auto variantTmp35 = dnOverdAlpha; ToCovariant(variantTmp35, variantTmp35);
    Vector doubleDotTmp35(6); DoubleDot2_4(doubleDotTmp35, fabric, variantTmp35);
    dAdOverdAlpha         = m_A0 * MacauleyIndex(DoubleDot2_2_Contr(fabric, n)) * 
        doubleDotTmp35;
    auto variantTmp36 = dnOverdAlpha; ToCovariant(variantTmp36, variantTmp36);
    Vector doubleDotTmp36(6); DoubleDot2_4(doubleDotTmp36, alpha-alpha_in, variantTmp36);
    dhOverdAlpha          = dhFlag * (-1.0*h / AlphaAlphaInDotN * (n + 
        doubleDotTmp36));

    dgOverdAlpha          = pow(gc,2.0) * (1.0-m_c)/(2.0*m_c) * dCos3ThetaOverdAlpha;

    dAlphaDOverdAlpha     = m_Mc * exp(m_nd * psi) * dgOverdAlpha;
    dCOverdAlpha          = 3.0 * sqrt(1.5) * (1 - m_c)/m_c * dgOverdAlpha;
    dBOverdAlpha          = 1.5 * (1.0 - m_c)/m_c * (dgOverdAlpha * Cos3Theta + gc * dCos3ThetaOverdAlpha);
    dAlphaBOverdAlpha     = m_Mc * exp(-1.0*m_nb*psi) * dgOverdAlpha;

    auto variantTmp37 = dnOverdAlpha; ToCovariant(variantTmp37, variantTmp37);
    Vector doubleDotTmp37(6); DoubleDot2_4(doubleDotTmp37, alpha, variantTmp37);
    dDOverdAlpha          = dAdOverdAlpha * (root23 * alphaDtheta - 
        DoubleDot2_2_Contr(alpha, n)) + A * (root23 * dAlphaDOverdAlpha -
        n - doubleDotTmp37);
    Matrix dyadicTmp53(6,6); Dyadic2_2(dyadicTmp53, n, dAlphaBOverdAlpha);
    Matrix dyadicTmp54(6,6); Dyadic2_2(dyadicTmp54, root23*alphaBtheta*n-alpha, dhOverdAlpha);
    dAbarOverdAlpha       = two3 * (dyadicTmp54 +
        root23 * h * (dyadicTmp53+alphaBtheta * dnOverdAlpha) - h * mIIcon);

    Matrix transDotAlpha(6,6), singleDotAlpha(6,6);
    Trans_SingleDot4T_2(transDotAlpha, dnOverdAlpha, n);
    SingleDot2_4(singleDotAlpha, n, dnOverdAlpha);
    Matrix dyadicTmp55(6,6); Dyadic2_2(dyadicTmp55, mI1, dDOverdAlpha);
    Matrix dyadicTmp56(6,6); Dyadic2_2(dyadicTmp56, (n2 - one3 * mI1),dCOverdAlpha);
    Matrix dyadicTmp57(6,6); Dyadic2_2(dyadicTmp57, n, dBOverdAlpha);
    dROverdAlpha          = B * dnOverdAlpha + dyadicTmp57 - C * 
        (transDotAlpha + singleDotAlpha) -
        dyadicTmp56 + one3 * dyadicTmp55;
	Matrix dyadicTmp58(6,6); Dyadic2_2(dyadicTmp58, m_z_max*n + fabric, dDOverdAlpha);
	dZbarOverdAlpha       = m_cz * MacauleyIndex(-1.0 * D) * dyadicTmp58
		- m_cz * Macauley(-1.0 * D) * m_z_max * dnOverdAlpha;

    // d...OverdFabric : Arranged by order of dependence
    dAdOverdFabric        = m_A0 * MacauleyIndex(DoubleDot2_2_Contr(fabric, n)) * n;

    dDOverdFabric         = dAdOverdFabric * (root23 * alphaDtheta - DoubleDot2_2_Contr(alpha, n));
    
    Matrix dyadicTmp59(6,6); Dyadic2_2(dyadicTmp59, mI1, dDOverdFabric);
    dROverdFabric         = one3 * dyadicTmp59;

	Matrix dyadicTmp60(6,6); Dyadic2_2(dyadicTmp60, m_z_max*n + fabric, dDOverdFabric);
	dZbarOverdFabric      = m_cz * MacauleyIndex(-1.0 * D) * dyadicTmp60
		- m_cz * Macauley(-1.0 * D) *  mIIcon;

        
    dfOverdSigma        = n - one3 * (DoubleDot2_2_Contr(n, alpha) + root23 * m_m) * mI1;
    dfOverdAlpha        = -1.0 * p * n;

    // -------------------------------------------------------------------------
    // -------------------------------------------------------------------------
    // -------------------------------------------------------------------------
    // -------------------------------------------------------------------------
    // -------------------------------------------------------------------------
    // -------------------------------------------------------------------------
    // -------------------------------------------------------------------------
    // -------------------------------------------------------------------------
    // -------------------------------------------------------------------------
        
    // Jacobian
    Matrix J11(6,6), J12(6,6), J13(6,6); Vector J14(6);
    Matrix J21(6,6), J22(6,6);           Vector J24(6);
    Matrix J31(6,6), J32(6,6), J33(6,6); Vector J34(6);
    Vector J41(6), J42(6);
    
    // inv(J22), inv(J33)
    Matrix J22_1(6,6), J33_1(6,6);
    
    auto variantTmp38 = dROverdSigma; ToCovariant(variantTmp38, variantTmp38);
    J11        = aD + dGamma * mIIco * variantTmp38;
	auto variantTmp39 = dROverdAlpha; ToCovariant(variantTmp39, variantTmp39);
	J12        =      dGamma * mIIco * variantTmp39;
	auto variantTmp40 = dROverdFabric; ToCovariant(variantTmp40, variantTmp40);
	J13        =      dGamma * mIIco * variantTmp40;
    ToCovariant(J14, R);

    J21        =  -1.0*dGamma * dAbarOverdSigma * mIIco;
    J22        =  mIImix - dGamma * dAbarOverdAlpha * mIIco;
    J24        =  -1.0 *  aBar;

    J31        =  -1.0*dGamma * dZbarOverdSigma * mIIco;
    J32        =  -1.0*dGamma * dZbarOverdAlpha * mIIco;
    J33        =  mIImix - dGamma * dZbarOverdFabric * mIIco;
    J34        =  -1.0 * zBar; 

    ToCovariant(J41, dfOverdSigma);
    ToCovariant(J42, dfOverdAlpha);

    
    if (J22.Invert(J22_1) != 0)
    {
        if (debugFlag) opserr << "ManzariDafalias (Tag: " << this->getTag() << "): Singular Matrix in Newton iterations - CAlpha!" << endln;
        //J22_1 = mIImix;
        return -1;
    }

    if (J33.Invert(J33_1) != 0)
    {
        if (debugFlag) opserr << "ManzariDafalias (Tag: " << this->getTag() << "): Singular Matrix in Newton iterations - CFabric!" << endln;
        //J33_1 = mIImix;
        return -1;
    }
    

    ASigma         = -1.0 * J22_1 * J21;
    ALambda        = -1.0 * J22_1 * J24;
    AConstant      = -1.0 * J22_1 * R2;

    ZSigma         = -1.0 * J33_1 * (J31 + J32 * ASigma);
    ZLambda        = -1.0 * J33_1 * (J34 + J32 * ALambda);
    ZConstant      = -1.0 * J33_1 * (R3  + J32 * AConstant);

    LSigma         = -1.0 / (J42 ^ ALambda) * (J41 + (ASigma ^ J42))   ;
    LConstant      = -1.0 / (J42 ^ ALambda) * (R4  + (J42 ^ AConstant));

    SConstant      = R1 + J12 * (ALambda * LConstant + AConstant) + 
                    J13 * (ZLambda * LConstant + ZConstant) + J14 * LConstant;
    Matrix dyadicTmp61(6,6); Dyadic2_2(dyadicTmp61, J14, LSigma);
    Matrix dyadicTmp62(6,6); Dyadic2_2(dyadicTmp62, ZLambda, LSigma);
    Matrix dyadicTmp63(6,6); Dyadic2_2(dyadicTmp63, ALambda, LSigma);
    DSigma         = J11 + J12 * (ASigma + dyadicTmp63) + 
                    J13 * (ZSigma + dyadicTmp62) + dyadicTmp61;
    

    DSigma        = aC * DSigma;
    if (DSigma.Invert(CSigma) != 0) 
    {
        if (debugFlag) 
			opserr << "ManzariDafalias (Tag: " << this->getTag() << "): Singular Matrix in Newton iterations - Cep!" << endln;
        //CSigma = aC;
        return -1;
    } else
        CSigma = CSigma * aC;

    Vector delSig(6), delAlph(6), delZ(6);
    double delGamma;
    delSig        = -1.0 *  CSigma * SConstant;
    delGamma    = (LSigma ^ delSig) + LConstant;
    // Check if delGamma is NaN
    if (delGamma != delGamma)
    {
        if (debugFlag)
            opserr << "ManzariDafalias(Tag: " << this->getTag() << "): delGamma is NaN!" << endln;
		return -1;
    } else {
        delZ           = ZSigma * delSig + delGamma * ZLambda + ZConstant;
        delAlph        = ASigma * delSig + delGamma * ALambda + AConstant;
        Cep            = -1.0 * CSigma;
    }
    SetManzariComponent(del, delSig, delAlph, delZ, delGamma);
//
//       // Check
//       Matrix J(19,19);
//       J.Zero();
//       J.Assemble(J11,0,0 ,1.0);
//       J.Assemble(J12,0,6 ,1.0);
//       J.Assemble(J13,0,12,1.0);
//       J.Assemble(J14,0,18,1.0);
//   
//       J.Assemble(J21,6,0 ,1.0);
//       J.Assemble(J22,6,6 ,1.0);
//       J.Assemble(J24,6,18,1.0);
//   
//       J.Assemble(J31,12,0 ,1.0);
//       J.Assemble(J32,12,6 ,1.0);
//       J.Assemble(J33,12,12,1.0);
//       J.Assemble(J34,12,18,1.0);
//   
//       J.AssembleTranspose(J41,18,0 ,1.0);
//       J.AssembleTranspose(J42,18,6 ,1.0);
//       
//           Vector res(19);
//           // fill out residual vector
//           res.Assemble(R1, 0, 1.0);
//           res.Assemble(R2, 6, 1.0);
//           res.Assemble(R3, 12, 1.0);
//           res(18) = R4;
//   
//       Vector delta_test(19);
//       //J.Solve(res,delta_test);
//       //opserr << "Here is the Full Jacobian Solution: \n" << delta_test ;
//       //opserr << "Here is my Solution: \n" << -1.0*del ;
//       //opserr << "Here is the residual: \n" << res;
//       //opserr << "++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++" << endln << endln;
//   
//   //    del = delta_test;
//
    return 0;    
}



int
ManzariDafalias::NewtonSol(const VectorND<19>& xo, const VectorND<44>& inVar, VectorND<19>& del, MatrixND<6,6>& Cep) const
{
    VectorND<6> eStrain{}, strain{}, curStrain{}, curEStrain{}, TrialElasticStrain{}, dEstrain{};
    VectorND<6> stress{}, alpha{}, curStress{}, curAlpha{}, alpha_in{};
    VectorND<6> fabric{}, curFabric{};
    double dGamma, voidRatio;

    MatrixND<6,6> aD{}, aC{};
    VectorND<6> n{}, n2{}, d{}, b{}, R{}, devStress{}, r{}, aBar{}, zBar{};
    double Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, B, C, D, p, normR, gc;

    double AlphaAlphaInDotN;

    MatrixND<6,6> dnOverdSigma{}, dAbarOverdSigma{}, dROverdSigma{}, dZbarOverdSigma{};
    VectorND<6> dPsiOverdSigma{}, db0OverdSigma{}, dCos3ThetaOverdSigma{}, dAdOverdSigma{}, dhOverdSigma{}, dgOverdSigma{}, dAlphaDOverdSigma{}, dCOverdSigma{}, dBOverdSigma{}, dAlphaBOverdSigma{}, dDOverdSigma{};

    MatrixND<6,6> dnOverdAlpha{}, dAbarOverdAlpha{}, dROverdAlpha{}, dZbarOverdAlpha{};
    VectorND<6> dCos3ThetaOverdAlpha{}, dAdOverdAlpha{}, dhOverdAlpha{}, dgOverdAlpha{}, dAlphaDOverdAlpha{}, dCOverdAlpha{}, dBOverdAlpha{}, dAlphaBOverdAlpha{}, dDOverdAlpha{};

    MatrixND<6,6> dZbarOverdFabric{}, dROverdFabric{};
    VectorND<6> dAdOverdFabric{}, dDOverdFabric{}, dfOverdSigma{}, dfOverdAlpha{};

    MatrixND<6,6> DSigma{};
    MatrixND<6,6> CSigma{}, ASigma{}, ZSigma{};
    VectorND<6> ALambda{}, AConstant{}, ZLambda{}, ZConstant{}, LSigma{}, SConstant{};
    double    LConstant;

    double dpFlag = 1.0, dnFlag = 1.0, dhFlag = 1.0;

    VectorND<6> R1{}; VectorND<6> R2{}; VectorND<6> R3{}; double R4;

    for (int i = 0; i < 6; ++i) stress(i) = xo(i + 0);
    for (int i = 0; i < 6; ++i) alpha(i) = xo(i + 6);
    for (int i = 0; i < 6; ++i) fabric(i) = xo(i + 12);
    dGamma = xo(18);

    for (int i = 0; i < 6; ++i) strain(i) = inVar(i + 0);
    for (int i = 0; i < 6; ++i) curStrain(i) = inVar(i + 6);
    for (int i = 0; i < 6; ++i) curStress(i) = inVar(i + 12);
    for (int i = 0; i < 6; ++i) curEStrain(i) = inVar(i + 18);
    for (int i = 0; i < 6; ++i) curAlpha(i) = inVar(i + 24);
    for (int i = 0; i < 6; ++i) curFabric(i) = inVar(i + 30);

    voidRatio = inVar(37);
    for (int i = 0; i < 6; ++i) alpha_in(i) = inVar(i + 38);

    TrialElasticStrain = curEStrain + (strain - curStrain);
    aC = GetStiffness(mK, mG);
    aD = GetCompliance(mK, mG);

    GetStateDependent(stress, alpha, fabric, voidRatio, alpha_in, n, d, b, Cos3Theta, h, psi, alphaBtheta, alphaDtheta,
                    b0, A, D, B, C, R);
    if (fabs(DoubleDot2_2_Contr(alpha - alpha_in,n)) <= 1.0e-10)
    {
        AlphaAlphaInDotN = 1.0e-10;
        dGamma = 0.0;
        dhFlag = 0.0;
    } else {
        AlphaAlphaInDotN = fabs(DoubleDot2_2_Contr(alpha - alpha_in,n));
        dhFlag = 1.0;
    }

    auto singleDotTmp42 = SingleDot(n, n);
    n2 = singleDotTmp42;
    devStress = GetDevPart(stress);
    p = one3 * Voigt::Trace(stress);
    p = p < small ? small : p;
    dpFlag = p < small ? 0.0 : 1.0;
    r = devStress - p * alpha;
    normR = sqrt(DoubleDot2_2_Contr(r, r));
    dnFlag = (normR == 0 ? 0.0 : 1.0);
    gc = g(Cos3Theta, m_c);
    aBar = two3 * h * b;
    zBar = -1.0 * m_cz * Macauley(-1.0 * D) * (m_z_max * n + fabric);

    dEstrain = aD * (stress - curStress);
    eStrain = curEStrain + dEstrain;

    auto variantTmp28 = ToCovariant(R);
    R1 = eStrain - TrialElasticStrain + dGamma * variantTmp28;
    R2 = alpha   - curAlpha           - dGamma * aBar;
    R3 = fabric  - curFabric          - dGamma * zBar;
    R4 = GetF(stress, alpha);

    auto dyadicTmp43 = Dyadic2_2(n, Voigt::ivol);
    auto dyadicTmp44 = Dyadic2_2(n, n);
    auto dyadicTmp45 = Dyadic2_2(alpha, Voigt::ivol);
    dnOverdSigma          = dnFlag * ( 1.0 / normR * (Voigt::IIdevCon - dpFlag*one3*dyadicTmp45 -
        dyadicTmp44 + dpFlag*one3*DoubleDot2_2_Contr(alpha,n)*dyadicTmp43));
    dPsiOverdSigma        = dpFlag * one3 * m_ksi * m_lambda_c / m_P_atm * pow(p/m_P_atm, m_ksi-1) * Voigt::ivol;
    db0OverdSigma         = dpFlag*(-b0 / (6.0*p) * Voigt::ivol);

    auto variantTmp29 = ToCovariant(dnOverdSigma);
    auto doubleDotTmp29 = DoubleDot2_4(n2, variantTmp29);
    dCos3ThetaOverdSigma  = 3.0 * sqrt(6.0) * doubleDotTmp29;
    auto variantTmp30 = ToCovariant(dnOverdSigma);
    auto doubleDotTmp30 = DoubleDot2_4(fabric, variantTmp30);
    dAdOverdSigma         = m_A0 * MacauleyIndex(DoubleDot2_2_Contr(fabric, n)) *
        doubleDotTmp30;
    auto variantTmp31 = ToCovariant(dnOverdSigma);
    auto doubleDotTmp31 = DoubleDot2_4(alpha-alpha_in, variantTmp31);
    dhOverdSigma          = dhFlag * (1.0 / AlphaAlphaInDotN * (db0OverdSigma -
        h*doubleDotTmp31));

    dgOverdSigma          = pow(gc,2.0) * (1.0-m_c)/(2.0*m_c) * dCos3ThetaOverdSigma;

    dAlphaDOverdSigma     = m_Mc * exp(m_nd * psi) * (dgOverdSigma + m_nd * gc * dPsiOverdSigma);
    dCOverdSigma          = 3.0 * sqrt(1.5) * (1 - m_c)/m_c * dgOverdSigma;
    dBOverdSigma          = 1.5 * (1.0 - m_c)/m_c * (dgOverdSigma * Cos3Theta + gc * dCos3ThetaOverdSigma);
    dAlphaBOverdSigma     = m_Mc * exp(-1.0*m_nb*psi) * (dgOverdSigma - m_nb * gc * dPsiOverdSigma);

	if (p < 0.05 * m_P_atm)
	{
		double be = 7.2713;
		double temp1 = exp(7.6349 - 7.2713 * p);
		double D_factor = 1.0 / (1.0 + (exp(7.6349 - 7.2713 * p)));
		auto variantTmp32 = ToCovariant(dnOverdSigma);
		auto doubleDotTmp32 = DoubleDot2_4(alpha, variantTmp32);
		dDOverdSigma = D_factor * (dAdOverdSigma * (root23 * alphaDtheta - DoubleDot2_2_Contr(alpha, n)) +
			A * (root23 * dAlphaDOverdSigma - doubleDotTmp32)) -
			one3 * Macauley(D) * be * temp1 / pow(1 + temp1, 2) * Voigt::ivol;
	}
	else {
		auto variantTmp33 = ToCovariant(dnOverdSigma);
		auto doubleDotTmp33 = DoubleDot2_4(alpha, variantTmp33);
		dDOverdSigma = dAdOverdSigma * (root23 * alphaDtheta - DoubleDot2_2_Contr(alpha, n)) +
			A * (root23 * dAlphaDOverdSigma - doubleDotTmp33);
	}
    auto dyadicTmp46 = Dyadic2_2(n, dAlphaBOverdSigma);
    auto dyadicTmp47 = Dyadic2_2(root23*alphaBtheta*n-alpha, dhOverdSigma);
    dAbarOverdSigma       = two3 * (dyadicTmp47 +
        root23 * h * (dyadicTmp46+alphaBtheta * dnOverdSigma));

    MatrixND<6,6> transDotSigma{}, singleDotSigma{};
    transDotSigma = Trans_SingleDot4T_2(dnOverdSigma, n);
    singleDotSigma = SingleDot2_4(n, dnOverdSigma);
    auto dyadicTmp48 = Dyadic2_2(Voigt::ivol, dDOverdSigma);
    auto dyadicTmp49 = Dyadic2_2((n2 - one3 * Voigt::ivol), dCOverdSigma);
    auto dyadicTmp50 = Dyadic2_2(n, dBOverdSigma);
    dROverdSigma          = B * dnOverdSigma + dyadicTmp50 - C *
        (transDotSigma + singleDotSigma) -
        dyadicTmp49 + one3 * dyadicTmp48;
	auto dyadicTmp51 = Dyadic2_2(m_z_max*n + fabric, dDOverdSigma);
	dZbarOverdSigma       = m_cz * MacauleyIndex(-1.0 * D) * dyadicTmp51
		- m_cz * Macauley(-1.0 * D) * m_z_max * dnOverdSigma;

    auto dyadicTmp52 = Dyadic2_2(n, n);
    dnOverdAlpha          = dnFlag * (p / normR * (dyadicTmp52 - Voigt::IIcon));

    auto variantTmp34 = ToCovariant(dnOverdAlpha);
    auto doubleDotTmp34 = DoubleDot2_4(n2, variantTmp34);
    dCos3ThetaOverdAlpha  = 3.0 * sqrt(6.0) * doubleDotTmp34;
    auto variantTmp35 = ToCovariant(dnOverdAlpha);
    auto doubleDotTmp35 = DoubleDot2_4(fabric, variantTmp35);
    dAdOverdAlpha         = m_A0 * MacauleyIndex(DoubleDot2_2_Contr(fabric, n)) *
        doubleDotTmp35;
    auto variantTmp36 = ToCovariant(dnOverdAlpha);
    auto doubleDotTmp36 = DoubleDot2_4(alpha-alpha_in, variantTmp36);
    dhOverdAlpha          = dhFlag * (-1.0*h / AlphaAlphaInDotN * (n +
        doubleDotTmp36));

    dgOverdAlpha          = pow(gc,2.0) * (1.0-m_c)/(2.0*m_c) * dCos3ThetaOverdAlpha;

    dAlphaDOverdAlpha     = m_Mc * exp(m_nd * psi) * dgOverdAlpha;
    dCOverdAlpha          = 3.0 * sqrt(1.5) * (1 - m_c)/m_c * dgOverdAlpha;
    dBOverdAlpha          = 1.5 * (1.0 - m_c)/m_c * (dgOverdAlpha * Cos3Theta + gc * dCos3ThetaOverdAlpha);
    dAlphaBOverdAlpha     = m_Mc * exp(-1.0*m_nb*psi) * dgOverdAlpha;

    auto variantTmp37 = ToCovariant(dnOverdAlpha);
    auto doubleDotTmp37 = DoubleDot2_4(alpha, variantTmp37);
    dDOverdAlpha          = dAdOverdAlpha * (root23 * alphaDtheta -
        DoubleDot2_2_Contr(alpha, n)) + A * (root23 * dAlphaDOverdAlpha -
        n - doubleDotTmp37);
    auto dyadicTmp53 = Dyadic2_2(n, dAlphaBOverdAlpha);
    auto dyadicTmp54 = Dyadic2_2(root23*alphaBtheta*n-alpha, dhOverdAlpha);
    dAbarOverdAlpha       = two3 * (dyadicTmp54 +
        root23 * h * (dyadicTmp53+alphaBtheta * dnOverdAlpha) - h * Voigt::IIcon);

    MatrixND<6,6> transDotAlpha{}, singleDotAlpha{};
    transDotAlpha = Trans_SingleDot4T_2(dnOverdAlpha, n);
    singleDotAlpha = SingleDot2_4(n, dnOverdAlpha);
    auto dyadicTmp55 = Dyadic2_2(Voigt::ivol, dDOverdAlpha);
    auto dyadicTmp56 = Dyadic2_2((n2 - one3 * Voigt::ivol), dCOverdAlpha);
    auto dyadicTmp57 = Dyadic2_2(n, dBOverdAlpha);
    dROverdAlpha          = B * dnOverdAlpha + dyadicTmp57 - C *
        (transDotAlpha + singleDotAlpha) -
        dyadicTmp56 + one3 * dyadicTmp55;
	auto dyadicTmp58 = Dyadic2_2(m_z_max*n + fabric, dDOverdAlpha);
	dZbarOverdAlpha       = m_cz * MacauleyIndex(-1.0 * D) * dyadicTmp58
		- m_cz * Macauley(-1.0 * D) * m_z_max * dnOverdAlpha;

    dAdOverdFabric        = m_A0 * MacauleyIndex(DoubleDot2_2_Contr(fabric, n)) * n;

    dDOverdFabric         = dAdOverdFabric * (root23 * alphaDtheta - DoubleDot2_2_Contr(alpha, n));

    auto dyadicTmp59 = Dyadic2_2(Voigt::ivol, dDOverdFabric);
    dROverdFabric         = one3 * dyadicTmp59;

	auto dyadicTmp60 = Dyadic2_2(m_z_max*n + fabric, dDOverdFabric);
	dZbarOverdFabric      = m_cz * MacauleyIndex(-1.0 * D) * dyadicTmp60
		- m_cz * Macauley(-1.0 * D) *  Voigt::IIcon;

    dfOverdSigma        = n - one3 * (DoubleDot2_2_Contr(n, alpha) + root23 * m_m) * Voigt::ivol;
    dfOverdAlpha        = -1.0 * p * n;

    MatrixND<6,6> J11{}, J12{}, J13{}; VectorND<6> J14{};
    MatrixND<6,6> J21{}, J22{};           VectorND<6> J24{};
    MatrixND<6,6> J31{}, J32{}, J33{}; VectorND<6> J34{};
    VectorND<6> J41{}, J42{};

    MatrixND<6,6> J22_1{}, J33_1{};

    auto variantTmp38 = ToCovariant(dROverdSigma);
    J11        = aD + dGamma * Voigt::IIco * variantTmp38;
	auto variantTmp39 = ToCovariant(dROverdAlpha);
	J12        =      dGamma * Voigt::IIco * variantTmp39;
	auto variantTmp40 = ToCovariant(dROverdFabric);
	J13        =      dGamma * Voigt::IIco * variantTmp40;
    J14 = ToCovariant(R);

    J21        =  -1.0*dGamma * dAbarOverdSigma * Voigt::IIco;
    J22        =  Voigt::IImix - dGamma * dAbarOverdAlpha * Voigt::IIco;
    J24        =  -1.0 *  aBar;

    J31        =  -1.0*dGamma * dZbarOverdSigma * Voigt::IIco;
    J32        =  -1.0*dGamma * dZbarOverdAlpha * Voigt::IIco;
    J33        =  Voigt::IImix - dGamma * dZbarOverdFabric * Voigt::IIco;
    J34        =  -1.0 * zBar;

    J41 = ToCovariant(dfOverdSigma);
    J42 = ToCovariant(dfOverdAlpha);

    if (J22.invert(J22_1) != 0)
    {
        if (debugFlag) opserr << "ManzariDafalias (Tag: " << this->getTag() << "): Singular Matrix in Newton iterations - CAlpha!" << endln;

        return -1;
    }

    if (J33.invert(J33_1) != 0)
    {
        if (debugFlag) opserr << "ManzariDafalias (Tag: " << this->getTag() << "): Singular Matrix in Newton iterations - CFabric!" << endln;

        return -1;
    }

    ASigma         = -1.0 * J22_1 * J21;
    ALambda        = -1.0 * J22_1 * J24;
    AConstant      = -1.0 * J22_1 * R2;

    ZSigma         = -1.0 * J33_1 * (J31 + J32 * ASigma);
    ZLambda        = -1.0 * J33_1 * (J34 + J32 * ALambda);
    ZConstant      = -1.0 * J33_1 * (R3  + J32 * AConstant);

    LSigma         = -1.0 / (J42.dot(ALambda)) * (J41 + (ASigma ^ J42))   ;
    LConstant      = -1.0 / (J42.dot(ALambda)) * (R4  + (J42.dot(AConstant)));

    SConstant      = R1 + J12 * (ALambda * LConstant + AConstant) +
                    J13 * (ZLambda * LConstant + ZConstant) + J14 * LConstant;
    auto dyadicTmp61 = Dyadic2_2(J14, LSigma);
    auto dyadicTmp62 = Dyadic2_2(ZLambda, LSigma);
    auto dyadicTmp63 = Dyadic2_2(ALambda, LSigma);
    DSigma         = J11 + J12 * (ASigma + dyadicTmp63) +
                    J13 * (ZSigma + dyadicTmp62) + dyadicTmp61;

    DSigma        = aC * DSigma;
    if (DSigma.invert(CSigma) != 0)
    {
        if (debugFlag)
			opserr << "ManzariDafalias (Tag: " << this->getTag() << "): Singular Matrix in Newton iterations - Cep!" << endln;

        return -1;
    } else
        CSigma = CSigma * aC;

    VectorND<6> delSig{}, delAlph{}, delZ{};
    double delGamma;
    delSig        = -1.0 *  CSigma * SConstant;
    delGamma    = (LSigma.dot(delSig)) + LConstant;

    if (delGamma != delGamma)
    {
        if (debugFlag)
            opserr << "ManzariDafalias(Tag: " << this->getTag() << "): delGamma is NaN!" << endln;
		return -1;
    } else {
        delZ           = ZSigma * delSig + delGamma * ZLambda + ZConstant;
        delAlph        = ASigma * delSig + delGamma * ALambda + AConstant;
        Cep            = -1.0 * CSigma;
    }
    del = SetManzariComponent(delSig, delAlph, delZ, delGamma);
    return 0;
}


int
ManzariDafalias::NewtonIter3(const Vector& xo, const Vector& inVar, Vector& sol, Matrix& aCepPart)
{
    // Newton Iterations, returns 1 : converged 
    //                            0 : did not converge in MaxIter number of iterations
    //                           -1 : the jacobian is singular or system cannot be solved

    int MaxIter = 50;
    int MaxLS   = 15;
    int errFlag = 0;
    
    // residuals and increments
    Vector delSig(6), delAlph(6), delZ(6);
    Vector del(19), res(19), res2(19), JRes(19), sol2(19);
    double normR1 = 1.0, alpha = 1.0;
    double aNormR1 = 1.0, aNormR2 = 1.0;
    double normDel = 0.0;
    
    sol = xo;

    if(debugFlag) 
        opserr << "ManzariDafalias (Tag: " << this->getTag() << ") Newton Iterations:" << endln;

    for (mIter = 1; mIter <= MaxIter; mIter++) 
    {
        res.Zero(); // don't delete this. required because I'm using Assemble() which adds and not replaces

        errFlag        = NewtonSol2(sol, inVar, res, JRes, del, aCepPart);

        if (errFlag < 0)
            return errFlag;        

        normR1         = JRes^del;
        aNormR1        = res.Norm();
        normDel        = del.Norm();

        //if(debugFlag) 
            opserr << "Iteration = " << (int)mIter << " , NewtonDecr = " << normR1 <<   " (tol = " << mTolR << ")" << ", Actual norm(R) = " << aNormR1 << endln;
        
        if (aNormR1 < mTolR) 
        {
            errFlag = 1;
            break;
        }
        
        for (int i = 1; i <= MaxLS; i++)
        {
            if (alpha * normDel < 1.0e-10)
            {
                //sol = sol2;
                sol += (alpha * del);
                alpha = 1.0;
                break;
            }
            sol2 = sol + (alpha * del);
            NewtonRes(res2, sol2, inVar);

            aNormR2 = res2.Norm();

            //if ((f_new < f_old + alpha * fdd) || (aNormR2 < mTolR))
            if ((aNormR2 < aNormR1) || (aNormR2 < mTolR))
            {
                sol = sol2;
                alpha = 1.0;
                break;
            } else {
                alpha *= 0.8;
            }

            if (i == MaxLS) {
                sol +=  del;
                alpha = 1.0;
                break;
            }
        }
        
    }
    return errFlag;
}


int 
ManzariDafalias::NewtonSol2(const Vector &xo, const Vector &inVar, Vector& res, Vector& JRes, Vector& del, Matrix& Cep) const
{
    Vector eStrain(6), strain(6), curStrain(6), curEStrain(6), TrialElasticStrain(6), dEstrain(6); // Strain
    Vector stress(6), alpha(6), curStress(6), curAlpha(6), alpha_in(6);
    Vector fabric(6), curFabric(6);
    double dGamma, voidRatio;
    // state dependent variables
    Matrix aD(6,6), aC(6,6);
    Vector n(6), n2(6), d(6), b(6), R(6), devStress(6), r(6), aBar(6), zBar(6); 
    double Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, B, C, D, p, normR, gc;
        
    // analytical Jacobian
    double AlphaAlphaInDotN;
    // Differentials of quantities with respect to Sigma
    Matrix dnOverdSigma(6,6), dAbarOverdSigma(6,6), dROverdSigma(6,6), dZbarOverdSigma(6,6);
    Vector dPsiOverdSigma(6), db0OverdSigma(6), dCos3ThetaOverdSigma(6), dAdOverdSigma(6), dhOverdSigma(6),
        dgOverdSigma(6), dAlphaDOverdSigma(6), dCOverdSigma(6), dBOverdSigma(6), dAlphaBOverdSigma(6), dDOverdSigma(6);
    // Differentials of quantities with respect to Alpha
    Matrix dnOverdAlpha(6,6), dAbarOverdAlpha(6,6), dROverdAlpha(6,6), dZbarOverdAlpha(6,6);
    Vector dCos3ThetaOverdAlpha(6), dAdOverdAlpha(6), dhOverdAlpha(6), dgOverdAlpha(6), dAlphaDOverdAlpha(6), 
        dCOverdAlpha(6), dBOverdAlpha(6), dAlphaBOverdAlpha(6), dDOverdAlpha(6);
    // Differentials of quantities with respect to Fabric
    Matrix dZbarOverdFabric(6,6), dROverdFabric(6,6);
    Vector dAdOverdFabric(6), dDOverdFabric(6), dfOverdSigma(6), dfOverdAlpha(6);

    // Variables needed to solve the system of equations
    Matrix    DAlpha(6,6), DFabric(6,6), DSigma(6,6);
    Matrix    CAlpha(6,6), CFabric(6,6), CSigma(6,6), ASigma(6,6), ZSigma(6,6);
    Vector    ALambda(6), AConstant(6), ZLambda(6), ZConstant(6), LSigma(6), 
            SLambda(6), SConstant(6);
    double    LConstant;

    // Flags to consider the threshold values
    double dpFlag = 1.0, dnFlag = 1.0, dhFlag = 1.0;
    
    // residuals
    Vector R1(6); Vector R2(6); Vector R3(6); 
    double R4;
    
    // read the trial values
    stress.Extract(xo, 0, 1.0);
    alpha.Extract(xo, 6, 1.0);
    fabric.Extract(xo, 12, 1.0);
    dGamma = xo(18);

    // current iteration invariants
    strain.Extract(inVar, 0, 1.0);
    curStrain.Extract(inVar, 6, 1.0);
    curStress.Extract(inVar, 12, 1.0);
    curEStrain.Extract(inVar, 18, 1.0);
    curAlpha.Extract(inVar, 24, 1.0);
    curFabric.Extract(inVar, 30, 1.0);
    // curVoidRatio = inVar(36);
    voidRatio = inVar(37);
    alpha_in.Extract(inVar,38,1.0);

    // elastic trial strain
    TrialElasticStrain = curEStrain + (strain - curStrain);
    GetStiffness(aC, mK, mG);
    GetCompliance(aD, mK, mG);

    GetStateDependent(stress, alpha, fabric, voidRatio, alpha_in, n, d, b, Cos3Theta, h, psi, alphaBtheta, alphaDtheta, 
                    b0, A, D, B, C, R);
    if (DoubleDot2_2_Contr(alpha - alpha_in,n) <= 1.0e-3)
    {
        AlphaAlphaInDotN = 1.0e-4;
        dhFlag = 0.0;
    }
    else {
        AlphaAlphaInDotN = DoubleDot2_2_Contr(alpha - alpha_in,n);
        dhFlag = 1.0;
    }

    Vector singleDotTmp64(6); SingleDot(singleDotTmp64, n,n);
    n2 = singleDotTmp64;
    GetDevPart(devStress, stress);
    p = one3 * GetTrace(stress);

        
    //p = p < m_Pmin ? m_Pmin : p;
    //dpFlag = p < m_Pmin ? 0.0 : 1.0;
    r = devStress - p * alpha;
    normR = GetNorm_Contr(r);
    dnFlag = normR == 0 ? 0.0 : 1.0;
    gc = g(Cos3Theta, m_c);
    aBar = two3 * h * b;
    zBar = -1.0 * m_cz * Macauley(-1.0 * D) * (m_z_max * n + fabric);
        
    dEstrain = aD * (stress - curStress);
    eStrain = curEStrain + dEstrain;

    auto variantTmp41 = R; ToCovariant(variantTmp41, variantTmp41);
    R1 = eStrain - TrialElasticStrain + dGamma * variantTmp41;
    R2 = alpha   - curAlpha           - dGamma * aBar;
    R3 = fabric  - curFabric          - dGamma * zBar;
    R4 = GetF(stress, alpha);
    
    // fill out residual vector
    res.Assemble(R1, 0, 1.0);
    res.Assemble(R2, 6, 1.0);
    res.Assemble(R3, 12, 1.0);
    res(18) = R4;

    // d...OverdSigma : Arranged by order of dependence
    Matrix dyadicTmp65(6,6); Dyadic2_2(dyadicTmp65, n,mI1);
    Matrix dyadicTmp66(6,6); Dyadic2_2(dyadicTmp66, n,n);
    Matrix dyadicTmp67(6,6); Dyadic2_2(dyadicTmp67, alpha,mI1);
    dnOverdSigma          = dnFlag * ( 1.0 / normR * (mIIdevCon - dpFlag*one3*dyadicTmp67 - 
        dyadicTmp66 + dpFlag*one3*DoubleDot2_2_Contr(alpha,n)*dyadicTmp65));
    dPsiOverdSigma        = dpFlag * one3 * m_ksi * m_lambda_c / m_P_atm * pow(p/m_P_atm, m_ksi-1) * mI1;
    db0OverdSigma         = dpFlag*(-b0 / (6.0*p) * mI1);

    auto variantTmp42 = dnOverdSigma; ToCovariant(variantTmp42, variantTmp42);
    Vector doubleDotTmp42(6); DoubleDot2_4(doubleDotTmp42, n2, variantTmp42);
    dCos3ThetaOverdSigma  = 3.0 * sqrt(6.0) * doubleDotTmp42;
    auto variantTmp43 = dnOverdSigma; ToCovariant(variantTmp43, variantTmp43);
    Vector doubleDotTmp43(6); DoubleDot2_4(doubleDotTmp43, fabric, variantTmp43);
    dAdOverdSigma         = m_A0 * MacauleyIndex(DoubleDot2_2_Contr(fabric, n)) * 
        doubleDotTmp43;
    auto variantTmp44 = dnOverdSigma; ToCovariant(variantTmp44, variantTmp44);
    Vector doubleDotTmp44(6); DoubleDot2_4(doubleDotTmp44, alpha-alpha_in, variantTmp44);
    dhOverdSigma          = dhFlag * (1.0 / AlphaAlphaInDotN * (db0OverdSigma - 
        h*doubleDotTmp44));

    dgOverdSigma          = pow(gc,2.0) * (1.0-m_c)/(2.0*m_c) * dCos3ThetaOverdSigma;

    dAlphaDOverdSigma     = m_Mc * exp(m_nd * psi) * (dgOverdSigma + m_nd * gc * dPsiOverdSigma);
    dCOverdSigma          = 3.0 * sqrt(1.5) * (1 - m_c)/m_c * dgOverdSigma;
    dBOverdSigma          = 1.5 * (1.0 - m_c)/m_c * (dgOverdSigma * Cos3Theta + gc * dCos3ThetaOverdSigma);
    dAlphaBOverdSigma     = m_Mc * exp(-1.0*m_nb*psi) * (dgOverdSigma - m_nb * gc * dPsiOverdSigma);

    if (p < 0.001 * m_P_atm)
    {
        double be       = 207232.6584 * 2.0 * m_Pmin ;
        double temp1    = exp(20.72326584 - be*p);
        double D_factor = MacauleyIndex(D) / (1+temp1);
        auto variantTmp45 = dnOverdSigma; ToCovariant(variantTmp45, variantTmp45);
        Vector doubleDotTmp45(6); DoubleDot2_4(doubleDotTmp45, alpha, variantTmp45);
        dDOverdSigma    = (D_factor * dAdOverdSigma * (root23 * alphaDtheta - DoubleDot2_2_Contr(alpha, n)) +
             A * (root23 * dAlphaDOverdSigma - doubleDotTmp45)) - 
             one3 * Macauley(D) * be * temp1 / pow(1+temp1,2) * mI1 ;
    } else {
        auto variantTmp46 = dnOverdSigma; ToCovariant(variantTmp46, variantTmp46);
        Vector doubleDotTmp46(6); DoubleDot2_4(doubleDotTmp46, alpha, variantTmp46);
        dDOverdSigma          = dAdOverdSigma * (root23 * alphaDtheta - DoubleDot2_2_Contr(alpha, n)) +
             A * (root23 * dAlphaDOverdSigma - doubleDotTmp46);
    }
    Matrix dyadicTmp68(6,6); Dyadic2_2(dyadicTmp68, n, dAlphaBOverdSigma);
    Matrix dyadicTmp69(6,6); Dyadic2_2(dyadicTmp69, root23*alphaBtheta*n-alpha, dhOverdSigma);
    dAbarOverdSigma       = two3 * (dyadicTmp69 + 
        root23 * h * (dyadicTmp68+alphaBtheta * dnOverdSigma));

    Matrix transDotSigma(6,6), singleDotSigma(6,6);
    Trans_SingleDot4T_2(transDotSigma, dnOverdSigma, n);
    SingleDot2_4(singleDotSigma, n, dnOverdSigma);
    Matrix dyadicTmp70(6,6); Dyadic2_2(dyadicTmp70, mI1, dDOverdSigma);
    Matrix dyadicTmp71(6,6); Dyadic2_2(dyadicTmp71, (n2 - one3 * mI1),dCOverdSigma);
    Matrix dyadicTmp72(6,6); Dyadic2_2(dyadicTmp72, n, dBOverdSigma);
    dROverdSigma          = B * dnOverdSigma + dyadicTmp72 - C * 
        (transDotSigma + singleDotSigma) -
        dyadicTmp71 + one3 * dyadicTmp70;
    Matrix dyadicTmp73(6,6); Dyadic2_2(dyadicTmp73, m_z_max*n + fabric, dDOverdSigma);
    dZbarOverdSigma       = -1.0 * m_cz * MacauleyIndex(-1.0*D) * 
        (-1.0*dyadicTmp73 - m_z_max * D * dnOverdSigma);

    // d...OverdAlpha : Arranged by order of dependence
    Matrix dyadicTmp74(6,6); Dyadic2_2(dyadicTmp74, n,n);
    dnOverdAlpha          = dnFlag * (p / normR * (dyadicTmp74 - mIIcon));

    auto variantTmp47 = dnOverdAlpha; ToCovariant(variantTmp47, variantTmp47);
    Vector doubleDotTmp47(6); DoubleDot2_4(doubleDotTmp47, n2, variantTmp47);
    dCos3ThetaOverdAlpha  = 3.0 * sqrt(6.0) * doubleDotTmp47;
    auto variantTmp48 = dnOverdAlpha; ToCovariant(variantTmp48, variantTmp48);
    Vector doubleDotTmp48(6); DoubleDot2_4(doubleDotTmp48, fabric, variantTmp48);
    dAdOverdAlpha         = m_A0 * MacauleyIndex(DoubleDot2_2_Contr(fabric, n)) * 
        doubleDotTmp48;
    auto variantTmp49 = dnOverdAlpha; ToCovariant(variantTmp49, variantTmp49);
    Vector doubleDotTmp49(6); DoubleDot2_4(doubleDotTmp49, alpha-alpha_in, variantTmp49);
    dhOverdAlpha          = dhFlag * (-1.0*h / AlphaAlphaInDotN * (n + 
        doubleDotTmp49));

    dgOverdAlpha          = pow(gc,2.0) * (1.0-m_c)/(2.0*m_c) * dCos3ThetaOverdAlpha;

    dAlphaDOverdAlpha     = m_Mc * exp(m_nd * psi) * dgOverdAlpha;
    dCOverdAlpha          = 3.0 * sqrt(1.5) * (1 - m_c)/m_c * dgOverdAlpha;
    dBOverdAlpha          = 1.5 * (1.0 - m_c)/m_c * (dgOverdAlpha * Cos3Theta + gc * dCos3ThetaOverdAlpha);
    dAlphaBOverdAlpha     = m_Mc * exp(-1.0*m_nb*psi) * dgOverdAlpha;

    auto variantTmp50 = dnOverdAlpha; ToCovariant(variantTmp50, variantTmp50);
    Vector doubleDotTmp50(6); DoubleDot2_4(doubleDotTmp50, alpha, variantTmp50);
    dDOverdAlpha          = dAdOverdAlpha * (root23 * alphaDtheta - 
        DoubleDot2_2_Contr(alpha, n)) + A * (root23 * dAlphaDOverdAlpha -
        n - doubleDotTmp50);
    Matrix dyadicTmp75(6,6); Dyadic2_2(dyadicTmp75, n, dAlphaBOverdAlpha);
    Matrix dyadicTmp76(6,6); Dyadic2_2(dyadicTmp76, root23*alphaBtheta*n-alpha, dhOverdAlpha);
    dAbarOverdAlpha       = two3 * (dyadicTmp76 +
        root23 * h * (dyadicTmp75+alphaBtheta * dnOverdAlpha) - h * mIIcon);

    Matrix transDotAlpha(6,6), singleDotAlpha(6,6);
    Trans_SingleDot4T_2(transDotAlpha, dnOverdAlpha, n);
    SingleDot2_4(singleDotAlpha, n, dnOverdAlpha);
    Matrix dyadicTmp77(6,6); Dyadic2_2(dyadicTmp77, mI1, dDOverdAlpha);
    Matrix dyadicTmp78(6,6); Dyadic2_2(dyadicTmp78, (n2 - one3 * mI1),dCOverdAlpha);
    Matrix dyadicTmp79(6,6); Dyadic2_2(dyadicTmp79, n, dBOverdAlpha);
    dROverdAlpha          = B * dnOverdAlpha + dyadicTmp79 - C * 
        (transDotAlpha + singleDotAlpha) -
        dyadicTmp78 + one3 * dyadicTmp77;
    Matrix dyadicTmp80(6,6); Dyadic2_2(dyadicTmp80, m_z_max*n + fabric, dDOverdAlpha);
    dZbarOverdAlpha       = -1.0*m_cz*MacauleyIndex(-1.0*D) * (-1.0*
        dyadicTmp80 - m_z_max * D * dnOverdAlpha);

    // d...OverdFabric : Arranged by order of dependence
    dAdOverdFabric        = m_A0 * MacauleyIndex(DoubleDot2_2_Contr(fabric, n)) * n;

    dDOverdFabric         = dAdOverdFabric * (root23 * alphaDtheta - DoubleDot2_2_Contr(alpha, n));
    
    Matrix dyadicTmp81(6,6); Dyadic2_2(dyadicTmp81, mI1, dDOverdFabric);
    dROverdFabric         = one3 * dyadicTmp81;

    Matrix dyadicTmp82(6,6); Dyadic2_2(dyadicTmp82, m_z_max * n + fabric, dDOverdFabric);
    dZbarOverdFabric      = -1.0*m_cz* MacauleyIndex(-1.0*D) * 
        (-1.0*dyadicTmp82 - D * mIIcon);

        
    dfOverdSigma        = n - one3 * (DoubleDot2_2_Contr(n, alpha) + root23 * m_m) * mI1;
    dfOverdAlpha        = -1.0 * p * n;

    // -------------------------------------------------------------------------
    // -------------------------------------------------------------------------
    // -------------------------------------------------------------------------

    // Jacobian
    Matrix J11(6,6), J12(6,6), J13(6,6); Vector J14(6);
    Matrix J21(6,6), J22(6,6);           Vector J24(6);
    Matrix J31(6,6), J32(6,6), J33(6,6); Vector J34(6);
    Vector J41(6), J42(6);
    
    // inv(J22), inv(J33)
    Matrix J22_1(6,6), J33_1(6,6);
    
    auto variantTmp51 = dROverdSigma; ToCovariant(variantTmp51, variantTmp51);
    J11        = aD + dGamma * variantTmp51 * mIIco;
    auto variantTmp52 = dROverdAlpha; ToCovariant(variantTmp52, variantTmp52);
    J12        = dGamma * variantTmp52  * mIIco;
    auto variantTmp53 = dROverdFabric; ToCovariant(variantTmp53, variantTmp53);
    J13        = dGamma * variantTmp53 * mIIco;
    ToCovariant(J14, R);

    J21        =  -1.0*dGamma * dAbarOverdSigma * mIIco;
    J22        =  mIImix - dGamma * dAbarOverdAlpha * mIIco;
    J24        =  -1.0 *  aBar;

    J31        =  -1.0*dGamma * dZbarOverdSigma * mIIco;
    J32        =  -1.0*dGamma * dZbarOverdAlpha * mIIco;
    J33        =  mIImix - dGamma * dZbarOverdFabric * mIIco;
    J34        =  -1.0 * zBar; 

    ToCovariant(J41, dfOverdSigma);
    ToCovariant(J42, dfOverdAlpha);

    // JRes
    Vector temp(6); double temp2;
    temp = (J11^R1) + (J21^R2) + (J31^R3) + R4 * J41;
    JRes.Assemble(temp, 0, 1.0);
    temp = (J12^R1) + (J22^R2) + (J32^R3) + R4 * J42;
    JRes.Assemble(temp, 6, 1.0);
    temp = (J13^R1) + (J33^R3);
    JRes.Assemble(temp, 12, 1.0);
    temp2 = (J14^R1) + (J24^R2) + (J34^R3);
    JRes(18) = temp2;
    
    if (J22.Invert(J22_1) != 0)
    {
        if (debugFlag) opserr << "ManzariDafalias (Tag: " << this->getTag() << "): Singular Matrix in Newton iterations - CAlpha!" << endln;
        J22_1 = mIImix;
        //return -1;
    }

    if (J33.Invert(J33_1) != 0)
    {
        if (debugFlag) opserr << "ManzariDafalias (Tag: " << this->getTag() << "): Singular Matrix in Newton iterations - CFabric!" << endln;
        J33_1 = mIImix;
        //return -1;
    }

    auto variantTmp54 = J21; ToCovariant(variantTmp54, variantTmp54);
    ASigma       = -1.0 * J22_1 * variantTmp54;
    auto variantTmp55 = J24; ToCovariant(variantTmp55, variantTmp55);
    ALambda      = -1.0 * J22_1 * variantTmp55;
    auto variantTmp56 = R2; ToCovariant(variantTmp56, variantTmp56);
    AConstant    = -1.0 * J22_1 * variantTmp56;

    auto variantTmp57 = ASigma; ToContraviant(variantTmp57, variantTmp57);
    auto variantTmp58 = J31 + J32 * variantTmp57; ToCovariant(variantTmp58, variantTmp58);
    ZSigma       = -1.0 * J33_1 * variantTmp58;
    auto variantTmp59 = ALambda; ToContraviant(variantTmp59, variantTmp59);
    auto variantTmp60 = J34 + J32 * variantTmp59; ToCovariant(variantTmp60, variantTmp60);
    ZLambda      = -1.0 * J33_1 * variantTmp60;
    auto variantTmp61 = AConstant; ToContraviant(variantTmp61, variantTmp61);
    auto variantTmp62 = R3  + J32 * variantTmp61; ToCovariant(variantTmp62, variantTmp62);
    ZConstant    = -1.0 * J33_1 * variantTmp62;

    auto variantTmp63 = J42; ToContraviant(variantTmp63, variantTmp63);
    auto variantTmp64 = ALambda; ToContraviant(variantTmp64, variantTmp64);
    LSigma        = -1.0 / (J42 ^ (variantTmp64)) * (J41 + (ASigma ^ (variantTmp63)));
    auto variantTmp65 = AConstant; ToContraviant(variantTmp65, variantTmp65);
    auto variantTmp66 = ALambda; ToContraviant(variantTmp66, variantTmp66);
    LConstant    = -1.0 / (J42 ^ (variantTmp66)) * (R4  + (J42 ^ (variantTmp65)));

    auto variantTmp67 = ZLambda * LConstant + ZConstant; ToContraviant(variantTmp67, variantTmp67);
    auto variantTmp68 = ALambda * LConstant + AConstant; ToContraviant(variantTmp68, variantTmp68);
    SConstant   = R1 + J12 * variantTmp68 + 
                    J13 * variantTmp67 + J14 * LConstant;
    Matrix dyadicTmp83(6,6); Dyadic2_2(dyadicTmp83, J14, LSigma);
    Matrix dyadicTmp84(6,6); Dyadic2_2(dyadicTmp84, ZLambda, LSigma);
    Matrix dyadicTmp85(6,6); Dyadic2_2(dyadicTmp85, ALambda, LSigma);
    auto variantTmp69 = ZSigma + dyadicTmp84; ToContraviant(variantTmp69, variantTmp69);
    auto variantTmp70 = ASigma + dyadicTmp85; ToContraviant(variantTmp70, variantTmp70);
    DSigma        = J11 + J12 * variantTmp70 + 
                    J13 * variantTmp69 + dyadicTmp83;
    

    DSigma        = aC * DSigma;
    if (DSigma.Invert(CSigma) != 0) 
    {
        if (debugFlag) opserr << "ManzariDafalias (Tag: " << this->getTag() << "): Singular Matrix in Newton iterations - Cep!" << endln;
        CSigma = aC;
        //return -1;
    } else
        CSigma = CSigma * aC;

    Vector delSig(6), delAlph(6), delZ(6);
    double delGamma;
    delSig        = -1.0 *  CSigma * SConstant;
    delGamma    = (LSigma ^ delSig) + LConstant;
    // Check if delGamma is NaN
    if (delGamma != delGamma)
    {
        if (debugFlag)
            opserr << "ManzariDafalias(Tag: " << this->getTag() << "): delGamma is NaN!" << endln;
        delSig.Zero();
        delGamma = 0.0;
        delZ.Zero();
        delAlph.Zero();
        Cep = aC;
    } else {
        ToContraviant(delZ, ZSigma * delSig + delGamma * ZLambda + ZConstant);
        ToContraviant(delAlph, ASigma * delSig + delGamma * ALambda + AConstant);
        Cep         = CSigma;
    }
    SetManzariComponent(del, delSig, delAlph, delZ, delGamma);
    return 0;    
}





int
ManzariDafalias::NewtonIter2_negP(const Vector& xo, const Vector& inVar, Vector& sol, Matrix& aCepPart)
{
    // Newton Iterations, returns 1 : converged 
    //                            0 : did not converge in MaxIter number of iterations
    //                           -1 : the jacobian is singular or system cannot be solved

    int MaxIter = 30;
    int MaxLS   = 15;
    int errFlag = 0;
    
    // residuals and increments
    Vector delSig(6), delAlph(6), delZ(6);
    Vector del(20), res(20), res2(20);
    double normR1 = 1.0, alpha = 1.0;
    double aNormR1 = 1.0, aNormR2 = 1.0;

    sol = xo;
	res.Zero();
	NewtonRes_negP(res, sol, inVar);
	aNormR1 = res.Norm();
	double tolR_negP = aNormR1 * mTolR + mTolR;

    if(debugFlag) 
        opserr << "ManzariDafalias (Tag: " << this->getTag() << ") Newton Iterations:" << endln;

    for (mIter = 1; mIter <= MaxIter; mIter++)
    {
		if(debugFlag) 
			opserr << "Iteration = " << (int)mIter << ", Actual norm(R) = " << aNormR1 << " (tol = " << mTolR << ")" << endln;

		if (aNormR1 < tolR_negP)
		{
			errFlag = 1;
			break;
		}

        errFlag        = NewtonSol_negP(sol, inVar, del, aCepPart);

		if (errFlag < 0)
			return errFlag;

		double delNorm = del.Norm();
		if (delNorm < 1.0e-6)
		{
			if(debugFlag)
				opserr << "Not moving further..." << endln;
		}

        normR1        = res^del;
        
        if ((normR1 > 0) && fabs(normR1) > 1.0e-4)
            del = -1.0 * res;

        for (int i = 1; i <= MaxLS; i++)
        {
            if (alpha * del.Norm() < 1.0e-10)
            {
                sol += (alpha * del);
                alpha = 1.0;
                break;
            }
            
            NewtonRes_negP(res2, sol + (alpha * del), inVar);
            aNormR2 = res2.Norm();
		
            if(debugFlag) 
                opserr << "            LS Iter = " << (int) i << " , alpha = " << alpha << " , norm(R) = " << aNormR2 << " (normR1 = " << aNormR1 << ")" << endln;
		
            if ((aNormR2 <= aNormR1) || (aNormR2 < tolR_negP))
            {
                sol += (alpha * del);
                normR1 = alpha*(res2^del);
                aNormR1 = aNormR2;
				res = res2;
                alpha = 1.0;
                break;
            } else {
                // double alpha_o = alpha;
                // alpha = alpha * alpha * aNormR1 / (2.0 * (aNormR2 + alpha * aNormR1 - aNormR1));
                // if (alpha < 0.8 * alpha_o) alpha = 0.8 * alpha_o;
                // 
                // alpha = -1.0 * aNormR2 / (2.0 * (f2 - f1 - aNormR2));
                // alpha = (alpha < 0.3 * alpha_o) ? 0.3 * alpha_o : alpha;
                // alpha = (alpha > 1.1 * alpha_o) ? 1.1 * alpha_o : alpha;
		
                alpha *= 0.8;
            }
            
            if (i == MaxLS) {
                sol +=  del;
                alpha = 1.0;
                break;
            }
        }

		//sol += del;

		//res.Zero();
		//res = NewtonRes_negP(sol, inVar);
		//aNormR1 = res.Norm();
    }
    
         
    return errFlag;
}



int 
ManzariDafalias::NewtonSol_negP(const Vector &xo, const Vector &inVar, Vector& del, Matrix& Cep) const
{
    Vector eStrain(6), strain(6), curStrain(6), curEStrain(6), TrialElasticStrain(6), dEstrain(6); // Strain
    Vector stress(6), alpha(6), curStress(6), curAlpha(6), alpha_in(6);
    Vector fabric(6), curFabric(6);
    double dGamma, dLambda, voidRatio;
    // state dependent variables
    Matrix aD(6,6), aC(6,6);
    Vector n(6), n2(6), d(6), b(6), R(6), devStress(6), r(6), aBar(6), zBar(6); 
    double Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, B, C, D, p, normR, gc;
        
    // analytical Jacobian
    double AlphaAlphaInDotN;
    // Differentials of quantities with respect to Sigma
    Matrix dnOverdSigma(6,6), dAbarOverdSigma(6,6), dROverdSigma(6,6), dZbarOverdSigma(6,6);
    Vector dPsiOverdSigma(6), db0OverdSigma(6), dCos3ThetaOverdSigma(6), dAdOverdSigma(6), dhOverdSigma(6),
        dgOverdSigma(6), dAlphaDOverdSigma(6), dCOverdSigma(6), dBOverdSigma(6), dAlphaBOverdSigma(6), dDOverdSigma(6);
    // Differentials of quantities with respect to Alpha
    Matrix dnOverdAlpha(6,6), dAbarOverdAlpha(6,6), dROverdAlpha(6,6), dZbarOverdAlpha(6,6);
    Vector dCos3ThetaOverdAlpha(6), dAdOverdAlpha(6), dhOverdAlpha(6), dgOverdAlpha(6), dAlphaDOverdAlpha(6), 
        dCOverdAlpha(6), dBOverdAlpha(6), dAlphaBOverdAlpha(6), dDOverdAlpha(6);
    // Differentials of quantities with respect to Fabric
    Matrix dZbarOverdFabric(6,6), dROverdFabric(6,6);
    Vector dAdOverdFabric(6), dDOverdFabric(6), dfOverdSigma(6), dfOverdAlpha(6);

    // Variables needed to solve the system of equations
    Matrix    DAlpha(6,6), DFabric(6,6), DSigma(6,6);
    Matrix    CAlpha(6,6), CFabric(6,6), CSigma(6,6), ASigma(6,6), ZSigma(6,6);
    Vector    ALambda(6), AConstant(6), ZLambda(6), ZConstant(6), LSigma(6), 
            SLambda(6), SConstant(6);
    double    LConstant;

    // Flags to consider the threshold values
    double dpFlag = 1.0, dnFlag = 1.0, dhFlag = 1.0;
    
    // residuals
    Vector R1(6); Vector R2(6); Vector R3(6); double R4, R5;
    
    // read the trial values
    stress.Extract(xo, 0, 1.0);
    alpha.Extract(xo, 6, 1.0);
    fabric.Extract(xo, 12, 1.0);
    dGamma = xo(18);
    dLambda = xo(19);

    // current iteration invariants
    strain.Extract(inVar, 0, 1.0);
    curStrain.Extract(inVar, 6, 1.0);
    curStress.Extract(inVar, 12, 1.0);
    curEStrain.Extract(inVar, 18, 1.0);
    curAlpha.Extract(inVar, 24, 1.0);
    curFabric.Extract(inVar, 30, 1.0);
    // curVoidRatio = inVar(36);
    voidRatio = inVar(37);
    alpha_in.Extract(inVar,38,1.0);

    // elastic trial strain
    TrialElasticStrain = curEStrain + (strain - curStrain);
    GetStiffness(aC, mK, mG);
    GetCompliance(aD, mK, mG);

    GetStateDependent(stress, alpha, fabric, voidRatio, alpha_in, n, d, b, Cos3Theta, h, psi, alphaBtheta, alphaDtheta, 
                    b0, A, D, B, C, R);
    if (fabs(DoubleDot2_2_Contr(alpha - alpha_in,n)) <= 1.0e-10)
    {
        AlphaAlphaInDotN = 1.0e-10;
        dGamma = 0.0;
		dLambda = 0.0;
        dhFlag = 0.0;
    } else {
        AlphaAlphaInDotN = fabs(DoubleDot2_2_Contr(alpha - alpha_in,n));
        dhFlag = 1.0;
    }

    Vector singleDotTmp86(6); SingleDot(singleDotTmp86, n,n);
    n2 = singleDotTmp86;
    GetDevPart(devStress, stress);
    p = one3 * GetTrace(stress);
    p = p < small ? small : p;
    dpFlag = p < small ? 0.0 : 1.0;
    r = devStress - p * alpha;
    normR = GetNorm_Contr(r);
    dnFlag = (normR == 0 ? 0.0 : 1.0);
    gc = g(Cos3Theta, m_c);
    aBar = two3 * h * b;
    zBar = -1.0 * m_cz * Macauley(-1.0 * D) * (m_z_max * n + fabric);
        
    dEstrain = aD * (stress - curStress);
    eStrain = curEStrain + dEstrain;
        
    auto variantTmp71 = R; ToCovariant(variantTmp71, variantTmp71);
    R1 = eStrain - TrialElasticStrain + dGamma * variantTmp71 - one3 * dLambda * mI1;
    R2 = alpha   - curAlpha           - dGamma * aBar;
    R3 = fabric  - curFabric          - dGamma * zBar;
    R4 = GetF(stress, alpha);
    R5 = m_Pmin - one3 * GetTrace(stress);


    // d...OverdSigma : Arranged by order of dependence
    Matrix dyadicTmp87(6,6); Dyadic2_2(dyadicTmp87, n,mI1);
    Matrix dyadicTmp88(6,6); Dyadic2_2(dyadicTmp88, n,n);
    Matrix dyadicTmp89(6,6); Dyadic2_2(dyadicTmp89, alpha,mI1);
    dnOverdSigma          = dnFlag * ( 1.0 / normR * (mIIdevCon - dpFlag*one3*dyadicTmp89 - 
        dyadicTmp88 + dpFlag*one3*DoubleDot2_2_Contr(alpha,n)*dyadicTmp87));
    dPsiOverdSigma        = dpFlag * one3 * m_ksi * m_lambda_c / m_P_atm * pow(p/m_P_atm, m_ksi-1) * mI1;
    db0OverdSigma         = dpFlag*(-b0 / (6.0*p) * mI1);

    auto variantTmp72 = dnOverdSigma; ToCovariant(variantTmp72, variantTmp72);
    Vector doubleDotTmp72(6); DoubleDot2_4(doubleDotTmp72, n2, variantTmp72);
    dCos3ThetaOverdSigma  = 3.0 * sqrt(6.0) * doubleDotTmp72;
    auto variantTmp73 = dnOverdSigma; ToCovariant(variantTmp73, variantTmp73);
    Vector doubleDotTmp73(6); DoubleDot2_4(doubleDotTmp73, fabric, variantTmp73);
    dAdOverdSigma         = m_A0 * MacauleyIndex(DoubleDot2_2_Contr(fabric, n)) * 
        doubleDotTmp73;
    auto variantTmp74 = dnOverdSigma; ToCovariant(variantTmp74, variantTmp74);
    Vector doubleDotTmp74(6); DoubleDot2_4(doubleDotTmp74, alpha-alpha_in, variantTmp74);
    dhOverdSigma          = dhFlag * (1.0 / AlphaAlphaInDotN * (db0OverdSigma - 
        h*doubleDotTmp74));

    dgOverdSigma          = pow(gc,2.0) * (1.0-m_c)/(2.0*m_c) * dCos3ThetaOverdSigma;

    dAlphaDOverdSigma     = m_Mc * exp(m_nd * psi) * (dgOverdSigma + m_nd * gc * dPsiOverdSigma);
    dCOverdSigma          = 3.0 * sqrt(1.5) * (1 - m_c)/m_c * dgOverdSigma;
    dBOverdSigma          = 1.5 * (1.0 - m_c)/m_c * (dgOverdSigma * Cos3Theta + gc * dCos3ThetaOverdSigma);
    dAlphaBOverdSigma     = m_Mc * exp(-1.0*m_nb*psi) * (dgOverdSigma - m_nb * gc * dPsiOverdSigma);

	if (p < 0.05 * m_P_atm)
	{
		double be = 7.2713;
		double temp1 = exp(7.6349 - 7.2713 * p);
		double D_factor = 1.0 / (1.0 + (exp(7.6349 - 7.2713 * p)));
		auto variantTmp75 = dnOverdSigma; ToCovariant(variantTmp75, variantTmp75);
		Vector doubleDotTmp75(6); DoubleDot2_4(doubleDotTmp75, alpha, variantTmp75);
		dDOverdSigma = D_factor * (dAdOverdSigma * (root23 * alphaDtheta - DoubleDot2_2_Contr(alpha, n)) +
			A * (root23 * dAlphaDOverdSigma - doubleDotTmp75)) -
			one3 * Macauley(D) * be * temp1 / pow(1 + temp1, 2) * mI1;
	}
	else {
		auto variantTmp76 = dnOverdSigma; ToCovariant(variantTmp76, variantTmp76);
		Vector doubleDotTmp76(6); DoubleDot2_4(doubleDotTmp76, alpha, variantTmp76);
		dDOverdSigma = dAdOverdSigma * (root23 * alphaDtheta - DoubleDot2_2_Contr(alpha, n)) +
			A * (root23 * dAlphaDOverdSigma - doubleDotTmp76);
	}
    
    Matrix dyadicTmp90(6,6); Dyadic2_2(dyadicTmp90, n, dAlphaBOverdSigma);
    Matrix dyadicTmp91(6,6); Dyadic2_2(dyadicTmp91, root23*alphaBtheta*n-alpha, dhOverdSigma);
    dAbarOverdSigma       = two3 * (dyadicTmp91 + 
        root23 * h * (dyadicTmp90+alphaBtheta * dnOverdSigma));

    Matrix transDotSigma(6,6), singleDotSigma(6,6);
    Trans_SingleDot4T_2(transDotSigma, dnOverdSigma, n);
    SingleDot2_4(singleDotSigma, n, dnOverdSigma);
    Matrix dyadicTmp92(6,6); Dyadic2_2(dyadicTmp92, mI1, dDOverdSigma);
    Matrix dyadicTmp93(6,6); Dyadic2_2(dyadicTmp93, (n2 - one3 * mI1),dCOverdSigma);
    Matrix dyadicTmp94(6,6); Dyadic2_2(dyadicTmp94, n, dBOverdSigma);
    dROverdSigma          = B * dnOverdSigma + dyadicTmp94 - C * 
        (transDotSigma + singleDotSigma) -
        dyadicTmp93 + one3 * dyadicTmp92;
	Matrix dyadicTmp95(6,6); Dyadic2_2(dyadicTmp95, m_z_max*n + fabric, dDOverdSigma);
	dZbarOverdSigma       = m_cz * MacauleyIndex(-1.0 * D) * dyadicTmp95
		- m_cz * Macauley(-1.0 * D) * m_z_max * dnOverdSigma;

    // d...OverdAlpha : Arranged by order of dependence
    Matrix dyadicTmp96(6,6); Dyadic2_2(dyadicTmp96, n,n);
    dnOverdAlpha          = dnFlag * (p / normR * (dyadicTmp96 - mIIcon));

    auto variantTmp77 = dnOverdAlpha; ToCovariant(variantTmp77, variantTmp77);
    Vector doubleDotTmp77(6); DoubleDot2_4(doubleDotTmp77, n2, variantTmp77);
    dCos3ThetaOverdAlpha  = 3.0 * sqrt(6.0) * doubleDotTmp77;
    auto variantTmp78 = dnOverdAlpha; ToCovariant(variantTmp78, variantTmp78);
    Vector doubleDotTmp78(6); DoubleDot2_4(doubleDotTmp78, fabric, variantTmp78);
    dAdOverdAlpha         = m_A0 * MacauleyIndex(DoubleDot2_2_Contr(fabric, n)) * 
        doubleDotTmp78;
    auto variantTmp79 = dnOverdAlpha; ToCovariant(variantTmp79, variantTmp79);
    Vector doubleDotTmp79(6); DoubleDot2_4(doubleDotTmp79, alpha-alpha_in, variantTmp79);
    dhOverdAlpha          = dhFlag * (-1.0*h / AlphaAlphaInDotN * (n + 
        doubleDotTmp79));

    dgOverdAlpha          = pow(gc,2.0) * (1.0-m_c)/(2.0*m_c) * dCos3ThetaOverdAlpha;

    dAlphaDOverdAlpha     = m_Mc * exp(m_nd * psi) * dgOverdAlpha;
    dCOverdAlpha          = 3.0 * sqrt(1.5) * (1 - m_c)/m_c * dgOverdAlpha;
    dBOverdAlpha          = 1.5 * (1.0 - m_c)/m_c * (dgOverdAlpha * Cos3Theta + gc * dCos3ThetaOverdAlpha);
    dAlphaBOverdAlpha     = m_Mc * exp(-1.0*m_nb*psi) * dgOverdAlpha;

    auto variantTmp80 = dnOverdAlpha; ToCovariant(variantTmp80, variantTmp80);
    Vector doubleDotTmp80(6); DoubleDot2_4(doubleDotTmp80, alpha, variantTmp80);
    dDOverdAlpha          = dAdOverdAlpha * (root23 * alphaDtheta - 
        DoubleDot2_2_Contr(alpha, n)) + A * (root23 * dAlphaDOverdAlpha -
        n - doubleDotTmp80);
    Matrix dyadicTmp97(6,6); Dyadic2_2(dyadicTmp97, n, dAlphaBOverdAlpha);
    Matrix dyadicTmp98(6,6); Dyadic2_2(dyadicTmp98, root23*alphaBtheta*n-alpha, dhOverdAlpha);
    dAbarOverdAlpha       = two3 * (dyadicTmp98 +
        root23 * h * (dyadicTmp97+alphaBtheta * dnOverdAlpha) - h * mIIcon);

    Matrix transDotAlpha(6,6), singleDotAlpha(6,6);
    Trans_SingleDot4T_2(transDotAlpha, dnOverdAlpha, n);
    SingleDot2_4(singleDotAlpha, n, dnOverdAlpha);
    Matrix dyadicTmp99(6,6); Dyadic2_2(dyadicTmp99, mI1, dDOverdAlpha);
    Matrix dyadicTmp100(6,6); Dyadic2_2(dyadicTmp100, (n2 - one3 * mI1),dCOverdAlpha);
    Matrix dyadicTmp101(6,6); Dyadic2_2(dyadicTmp101, n, dBOverdAlpha);
    dROverdAlpha          = B * dnOverdAlpha + dyadicTmp101 - C * 
        (transDotAlpha + singleDotAlpha) -
        dyadicTmp100 + one3 * dyadicTmp99;
	Matrix dyadicTmp102(6,6); Dyadic2_2(dyadicTmp102, m_z_max*n + fabric, dDOverdAlpha);
	dZbarOverdAlpha       = m_cz * MacauleyIndex(-1.0 * D) * dyadicTmp102
		- m_cz * Macauley(-1.0 * D) * m_z_max * dnOverdAlpha;

    // d...OverdFabric : Arranged by order of dependence
    dAdOverdFabric        = m_A0 * MacauleyIndex(DoubleDot2_2_Contr(fabric, n)) * n;

    dDOverdFabric         = dAdOverdFabric * (root23 * alphaDtheta - DoubleDot2_2_Contr(alpha, n));
    
    Matrix dyadicTmp103(6,6); Dyadic2_2(dyadicTmp103, mI1, dDOverdFabric);
    dROverdFabric         = one3 * dyadicTmp103;

	Matrix dyadicTmp104(6,6); Dyadic2_2(dyadicTmp104, m_z_max*n + fabric, dDOverdFabric);
	dZbarOverdFabric      = m_cz * MacauleyIndex(-1.0 * D) * dyadicTmp104
		- m_cz * Macauley(-1.0 * D) *  mIIcon;

        
    dfOverdSigma        = n - one3 * (DoubleDot2_2_Contr(n, alpha) + root23 * m_m) * mI1;
    dfOverdAlpha        = -1.0 * p * n;

    // -------------------------------------------------------------------------
    // -------------------------------------------------------------------------
    // -------------------------------------------------------------------------
        
    // Jacobian
    Matrix J11(6,6), J12(6,6), J13(6,6); Vector J14(6); Vector J15(6);
    Matrix J21(6,6), J22(6,6);           Vector J24(6);
    Matrix J31(6,6), J32(6,6), J33(6,6); Vector J34(6);
    Vector J41(6), J42(6);
    Vector J51(5);
    
    // inv(J22), inv(J33)
    Matrix J22_1(6,6), J33_1(6,6);
    
    auto variantTmp81 = dROverdSigma; ToCovariant(variantTmp81, variantTmp81);
    J11        = aD + dGamma * mIIco * variantTmp81;
	auto variantTmp82 = dROverdAlpha; ToCovariant(variantTmp82, variantTmp82);
	J12        =      dGamma * mIIco * variantTmp82;
	auto variantTmp83 = dROverdFabric; ToCovariant(variantTmp83, variantTmp83);
	J13        =      dGamma * mIIco * variantTmp83;
    ToCovariant(J14, R);
    J15        = -one3 * mI1;

    J21        =  -1.0*dGamma * dAbarOverdSigma * mIIco;
    J22        =  mIImix - dGamma * dAbarOverdAlpha * mIIco;
    J24        =  -1.0 *  aBar;

    J31        =  -1.0*dGamma * dZbarOverdSigma * mIIco;
    J32        =  -1.0*dGamma * dZbarOverdAlpha * mIIco;
    J33        =  mIImix - dGamma * dZbarOverdFabric * mIIco;
    J34        =  -1.0 * zBar; 

    ToCovariant(J41, dfOverdSigma);
    ToCovariant(J42, dfOverdAlpha);

    J51        = -one3 * mI1;

    
    if (J22.Invert(J22_1) != 0)
    {
        if (debugFlag) opserr << "ManzariDafalias (Tag: " << this->getTag() << "): Singular Matrix in Newton iterations - CAlpha!" << endln;
        //J22_1 = mIImix;
        return -1;
    }

    if (J33.Invert(J33_1) != 0)
    {
        if (debugFlag) opserr << "ManzariDafalias (Tag: " << this->getTag() << "): Singular Matrix in Newton iterations - CFabric!" << endln;
        //J33_1 = mIImix;
        return -1;
    }

    ASigma         = -1.0 * J22_1 * J21;
    ALambda        = -1.0 * J22_1 * J24;
    AConstant      = -1.0 * J22_1 * R2;

    ZSigma         = -1.0 * J33_1 * (J31 + J32 * ASigma);
    ZLambda        = -1.0 * J33_1 * (J34 + J32 * ALambda);
    ZConstant      = -1.0 * J33_1 * (R3  + J32 * AConstant);

    LSigma         = -1.0 / (J42 ^ ALambda) * (J41 + (ASigma ^ J42))   ;
    LConstant      = -1.0 / (J42 ^ ALambda) * (R4  + (J42 ^ AConstant));

    SConstant      = R1 + J12 * (ALambda * LConstant + AConstant) + 
                    J13 * (ZLambda * LConstant + ZConstant) + J14 * LConstant;
    Matrix dyadicTmp105(6,6); Dyadic2_2(dyadicTmp105, J14, LSigma);
    Matrix dyadicTmp106(6,6); Dyadic2_2(dyadicTmp106, ZLambda, LSigma);
    Matrix dyadicTmp107(6,6); Dyadic2_2(dyadicTmp107, ALambda, LSigma);
    DSigma         = J11 + J12 * (ASigma + dyadicTmp107) + 
                    J13 * (ZSigma + dyadicTmp106) + dyadicTmp105;
    

    DSigma        = aC * DSigma;
    if (DSigma.Invert(CSigma) != 0) 
    {
        if (debugFlag) opserr << "ManzariDafalias (Tag: " << this->getTag() << "): Singular Matrix in Newton iterations - Cep!" << endln;
        //CSigma = aC;
        return -1;
    } else
        CSigma = CSigma * aC;

    Vector delSig(6), delAlph(6), delZ(6);
    double delGamma, delLambda;
    delLambda   = (3.0*(mI1^(CSigma * SConstant)) + 9.0*R5) / (mI1^( CSigma * mI1));
    delSig        = CSigma * (one3 * delLambda * mI1 - SConstant);
    delGamma    = (LSigma ^ delSig) + LConstant;
    // Check if delGamma is NaN
    if (delGamma != delGamma)
    {
        if (debugFlag)
            opserr << "ManzariDafalias(Tag: " << this->getTag() << "): delGamma is NaN!" << endln;
		return -1;
    } else {
        delZ           = ZSigma * delSig + delGamma * ZLambda + ZConstant;
        delAlph        = ASigma * delSig + delGamma * ALambda + AConstant;
        Cep            = -1.0 * CSigma;
    }
    Vector del_temp(19);
	del.Zero();
    SetManzariComponent(del_temp, delSig, delAlph, delZ, delGamma);
    for (int ii = 0; ii < 19; ii++)
        del(ii) = del_temp(ii);
    del(19)        = delLambda;

//       // Check
//       Matrix J(20,20);
//       J.Zero();
//       J.Assemble(J11,0,0 ,1.0);
//       J.Assemble(J12,0,6 ,1.0);
//       J.Assemble(J13,0,12,1.0);
// 	   J.Assemble(J14, 0, 18, 1.0);
// 	   J.Assemble(J15, 0, 19, 1.0);
//   
//       J.Assemble(J21,6,0 ,1.0);
//       J.Assemble(J22,6,6 ,1.0);
//       J.Assemble(J24,6,18,1.0);
//   
//       J.Assemble(J31,12,0 ,1.0);
//       J.Assemble(J32,12,6 ,1.0);
//       J.Assemble(J33,12,12,1.0);
//       J.Assemble(J34,12,18,1.0);
//   
//       J.AssembleTranspose(J41,18,0 ,1.0);
// 	   J.AssembleTranspose(J42, 18, 6, 1.0);
// 	   J.AssembleTranspose(J51, 19, 0, 1.0);
//       
//           Vector res(20);
//           // fill out residual vector
//           res.Assemble(R1, 0, 1.0);
//           res.Assemble(R2, 6, 1.0);
//           res.Assemble(R3, 12, 1.0);
// 		   res(18) = R4;
// 		   res(19) = R5;
//   
// 		   opserr << "Resdiual = " << res + J * del;
//       //Vector delta_test(19);
//       //J.Solve(res,delta_test);
//   
//       //opserr << "Here is the Full Jacobian Solution: \n" << delta_test ;
//       //opserr << "Here is my Solution: \n" << -1.0*del ;
//       //opserr << "Here is the residual: \n" << res;
//       //opserr << "++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++" << endln << endln;
//   
//   //    del = delta_test;
// 
    return 0;    
}


void
ManzariDafalias::NewtonRes_negP(Vector& result, const Vector& x, const Vector& inVar) const
{
    Vector eStrain(6), strain(6), curStrain(6), curEStrain(6), TrialElasticStrain(6), dEstrain(6); // Strain
    Vector stress(6), alpha(6), curStress(6), curAlpha(6), alpha_in(6);
    Vector fabric(6), curFabric(6);
    double dGamma, dLambda, voidRatio;
    // state dependent variables
    Matrix aD(6,6);
    Vector n(6), d(6), b(6), R(6), devStress(6), r(6), aBar(6), zBar(6); 
    double Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, B, C, D;
        
    // residuals
    Vector R1(6); Vector R2(6); Vector R3(6); double R4, R5;
    
    // read the trial values
    stress.Extract(x, 0, 1.0);
    alpha.Extract(x, 6, 1.0);
    fabric.Extract(x, 12, 1.0);
    dGamma = x(18);
    dLambda = x(19);

    // current iteration invariants
    strain.Extract(inVar, 0, 1.0);
    curStrain.Extract(inVar, 6, 1.0);
    curStress.Extract(inVar, 12, 1.0);
    curEStrain.Extract(inVar, 18, 1.0);
    curAlpha.Extract(inVar, 24, 1.0);
    curFabric.Extract(inVar, 30, 1.0);
    // curVoidRatio = inVar(36);
    voidRatio = inVar(37);
    alpha_in.Extract(inVar,38,1.0);

    // elastic trial strain
    TrialElasticStrain = curEStrain + (strain - curStrain);
    GetCompliance(aD, mK, mG);

    GetStateDependent(stress, alpha, fabric, voidRatio, alpha_in, n, d, b, Cos3Theta, h, psi, alphaBtheta, alphaDtheta, 
                    b0, A, D, B, C, R);

    // devStress = GetDevPart(stress);
    // p = one3 * GetTrace(stress);
    // p = p < small ? small : p;
    aBar = two3 * h * b;
    zBar = -1.0 * m_cz * Macauley(-1.0 * D) * (m_z_max * n + fabric);
        
    dEstrain = aD * (stress - curStress);
    eStrain = curEStrain + dEstrain;
        
    auto variantTmp84 = R; ToCovariant(variantTmp84, variantTmp84);
    R1 = eStrain - TrialElasticStrain + dGamma * variantTmp84 - dLambda * mI1;
    R2 = alpha   - curAlpha           - dGamma * aBar;
    R3 = fabric  - curFabric          - dGamma * zBar;
    R4 = GetF(stress, alpha);
    R5 = m_Pmin - one3 * GetTrace(stress);
    
                                                                                                                              

    Vector res(20);
    // fill out residual vector
    res.Assemble(R1, 0, 1.0);
    res.Assemble(R2, 6, 1.0);
    res.Assemble(R3, 12, 1.0);
    res(18) = R4;
    res(19) = R5;

    result = res;
}

VectorND<20>
ManzariDafalias::NewtonRes_negP(const VectorND<20>& x, const VectorND<44>& inVar) const
{
    VectorND<6> stress, alpha, fabric, alphaIn;
    VectorND<6> strain, curStrain, curStress, curEStrain, curAlpha, curFabric;
    for (int i = 0; i < 6; ++i) {
        stress(i) = x(i);
        alpha(i) = x(i + 6);
        fabric(i) = x(i + 12);
        strain(i) = inVar(i);
        curStrain(i) = inVar(i + 6);
        curStress(i) = inVar(i + 12);
        curEStrain(i) = inVar(i + 18);
        curAlpha(i) = inVar(i + 24);
        curFabric(i) = inVar(i + 30);
        alphaIn(i) = inVar(i + 38);
    }
    const double dGamma = x(18), dLambda = x(19), voidRatio = inVar(37);
    const auto trialElasticStrain = curEStrain + (strain - curStrain);
    const auto aD = GetCompliance(mK, mG);

    VectorND<6> n, d, b, R;
    double Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, B, C, D;
    GetStateDependent(stress, alpha, fabric, voidRatio, alphaIn, n, d, b,
        Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, D, B, C, R);

    const auto aBar = two3 * h * b;
    const auto zBar = -1.0 * m_cz * Macauley(-1.0 * D) * (m_z_max * n + fabric);
    const auto dEstrain = aD * (stress - curStress);
    const auto eStrain = curEStrain + dEstrain;
    const auto R1 = eStrain - trialElasticStrain + dGamma * ToCovariant(R) - dLambda * Voigt::ivol;
    const auto R2 = alpha - curAlpha - dGamma * aBar;
    const auto R3 = fabric - curFabric - dGamma * zBar;
    const double R4 = GetF(stress, alpha);
    const double R5 = m_Pmin - one3 * Voigt::Trace(stress);

    VectorND<20> res{};
    res.assemble(0, R1, 1.0);
    res.assemble(6, R2, 1.0);
    res.assemble(12, R3, 1.0);
    res(18) = R4;
    res(19) = R5;
    return res;
}



void
ManzariDafalias::GetResidual(Vector& result, const Vector& x, const Vector& inVar) const
{
    // This function returns a 19x1 vector containing the residuals (needs to be checked)
    // stress: NextStress, also for other variables

    VectorND<6> stress, alpha, fabric, alphaIn;
    VectorND<6> strain, curStrain, curStress, curEStrain, curAlpha, curFabric;
    for (int i = 0; i < 6; ++i) {
        stress(i) = x(i);
        alpha(i) = x(i + 6);
        fabric(i) = x(i + 12);
        strain(i) = inVar(i);
        curStrain(i) = inVar(i + 6);
        curStress(i) = inVar(i + 12);
        curEStrain(i) = inVar(i + 18);
        curAlpha(i) = inVar(i + 24);
        curFabric(i) = inVar(i + 30);
        alphaIn(i) = inVar(i + 38);
    }
    const double dGamma = x(18), voidRatio = inVar(37);

    auto trialElasticStrain = curEStrain + (strain - curStrain);

    VectorND<6> n, d, b, R;
    double Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, B, C, D;
    GetStateDependent(stress, alpha, fabric, voidRatio, alphaIn, n, d, b,
        Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, D, B, C, R);

    auto aBar = two3 * h * b;
    auto zBar = -1.0 * m_cz * Macauley(-1.0 * D) * (m_z_max * n + fabric);
    auto dEStrain = GetCompliance(mK, mG) * (stress - curStress);
    auto eStrain = curEStrain + dEStrain;

    auto g1 = eStrain - trialElasticStrain + dGamma * ToCovariant(R);
    auto g2 = alpha - curAlpha - dGamma * aBar;
    auto g3 = fabric - curFabric - dGamma * zBar;
    double g4 = GetF(stress, alpha);

    VectorND<19> residual{};
    residual.assemble(0, g1, 1.0);
    residual.assemble(6, g2, 1.0);
    residual.assemble(12, g3, 1.0);
    residual(18) = g4;
    Vector residualView(residual);
    result = residualView;
}


void 
ManzariDafalias::GetJacobian(Matrix& result, const Vector &x, const Vector &inVar) const
{
    // This function returns the full 19x19 Jacobian matrix
    // note: stress: NextStress, also for other variables

    VectorND<6> stress, alpha, fabric, alphaIn;
    for (int i = 0; i < 6; ++i) {
        stress(i) = x(i);
        alpha(i) = x(i + 6);
        fabric(i) = x(i + 12);
        alphaIn(i) = inVar(i + 38);
    }
    double dGamma = x(18);
    double voidRatio = inVar(37);
    double AlphaAlphaInDotN;
    double dpFlag = 1.0, dnFlag = 1.0, dhFlag = 1.0;

    VectorND<6> n, d, b, R;
    double Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, B, C, D;
    GetStateDependent(stress, alpha, fabric, voidRatio, alphaIn, n, d, b,
        Cos3Theta, h, psi, alphaBtheta, alphaDtheta, b0, A, D, B, C, R);
    AlphaAlphaInDotN = DoubleDot2_2_Contr(alpha - alphaIn, n);
    if (fabs(AlphaAlphaInDotN) <= small) {
        h = 1.0e10;
        AlphaAlphaInDotN = small;
        dhFlag = 0.0;
    }

    auto n2 = SingleDot(n, n);
    double p = one3 * Voigt::Trace(stress);
    p = p < small ? m_Pmin : p;
    dpFlag = p < small ? 0.0 : 1.0;
    auto r = GetDevPart(stress) - p * alpha;
    double normR = sqrt(DoubleDot2_2_Contr(r, r));
    dnFlag = normR == 0 ? 0.0 : 1.0;
    double gc = g(Cos3Theta, m_c);
    auto aBar = two3 * h * b;
    auto zBar = -1.0 * m_cz * Macauley(-1.0 * D) * (m_z_max * n + fabric);

    auto aDND = GetCompliance(mK, mG);
    
// analytical Jacobian
    // Differentials of quantities with respect to Sigma
    VectorND<6> dPsiOverdSigma, db0OverdSigma, dCos3ThetaOverdSigma, dAdOverdSigma, dhOverdSigma,
        dgOverdSigma, dAlphaDOverdSigma, dCOverdSigma, dBOverdSigma, dAlphaBOverdSigma, dDOverdSigma;
    // Differentials of quantities with respect to Alpha
    VectorND<6> dCos3ThetaOverdAlpha, dAdOverdAlpha, dhOverdAlpha, dgOverdAlpha, dAlphaDOverdAlpha,
        dCOverdAlpha, dBOverdAlpha, dAlphaBOverdAlpha, dDOverdAlpha;
    // Differentials of quantities with respect to Fabric
    VectorND<6> dAdOverdFabric, dDOverdFabric;

    // d...OverdSigma : Arranged by order of dependence
    auto dnOverdSigmaND = dnFlag * (1.0 / normR * (Voigt::IIdevCon - dpFlag*one3*Dyadic2_2(alpha, Voigt::ivol) -
        Dyadic2_2(n, n) + dpFlag*one3*DoubleDot2_2_Contr(alpha,n)*Dyadic2_2(n, Voigt::ivol)));
    dPsiOverdSigma        = dpFlag * one3 * m_ksi * m_lambda_c / m_P_atm * pow(p/m_P_atm, m_ksi-1) * Voigt::ivol;
    db0OverdSigma         = dpFlag*(-b0 / (6.0*p) * Voigt::ivol);

    auto covariantSigma = ToCovariant(dnOverdSigmaND);
    auto doubleDot = DoubleDot2_4(n2, covariantSigma);
    dCos3ThetaOverdSigma  = 3.0 * sqrt(6.0) * doubleDot;
    doubleDot = DoubleDot2_4(fabric, covariantSigma);
    dAdOverdSigma         = m_A0 * MacauleyIndex(DoubleDot2_2_Contr(fabric, n)) * doubleDot;
    doubleDot = DoubleDot2_4(alpha - alphaIn, covariantSigma);
    dhOverdSigma          = dhFlag * (1.0 / AlphaAlphaInDotN * (db0OverdSigma - h*doubleDot));

    dgOverdSigma          = pow(gc,2.0) * (1.0-m_c)/(2.0*m_c) * dCos3ThetaOverdSigma;

    dAlphaDOverdSigma     = m_Mc * exp(m_nd * psi) * (dgOverdSigma + m_nd * gc * dPsiOverdSigma);
    dCOverdSigma          = 3.0 * sqrt(1.5) * (1 - m_c)/m_c * dgOverdSigma;
    dBOverdSigma          = 1.5 * (1.0 - m_c)/m_c * (dgOverdSigma * Cos3Theta + gc * dCos3ThetaOverdSigma);
    dAlphaBOverdSigma     = m_Mc * exp(-1.0*m_nb*psi) * (dgOverdSigma - m_nb * gc * dPsiOverdSigma);

	if (p < 0.05 * m_P_atm)
	{
		double be = 7.2713;
		double temp1 = exp(7.6349 - 7.2713 * p);
		double D_factor = 1.0 / (1.0 + (exp(7.6349 - 7.2713 * p)));
		doubleDot = DoubleDot2_4(alpha, covariantSigma);
		dDOverdSigma = (D_factor * dAdOverdSigma * (root23 * alphaDtheta - DoubleDot2_2_Contr(alpha, n)) +
			A * (root23 * dAlphaDOverdSigma - doubleDot)) -
			one3 * Macauley(D) * be * temp1 / pow(1 + temp1, 2) * Voigt::ivol;
	}
	else {
		doubleDot = DoubleDot2_4(alpha, covariantSigma);
		dDOverdSigma = dAdOverdSigma * (root23 * alphaDtheta - DoubleDot2_2_Contr(alpha, n)) +
			A * (root23 * dAlphaDOverdSigma - doubleDot);
	}
    auto dAbarOverdSigmaND = two3 * (Dyadic2_2(root23*alphaBtheta*n-alpha, dhOverdSigma) +
        root23 * h * (Dyadic2_2(n, dAlphaBOverdSigma)+alphaBtheta * dnOverdSigmaND));

    auto dROverdSigmaND = B * dnOverdSigmaND + Dyadic2_2(n, dBOverdSigma) - C *
        (Trans_SingleDot4T_2(dnOverdSigmaND, n) + SingleDot2_4(n, dnOverdSigmaND)) -
        Dyadic2_2(n2 - one3 * Voigt::ivol, dCOverdSigma) + one3 * Dyadic2_2(Voigt::ivol, dDOverdSigma);
    auto dZbarOverdSigmaND = m_cz * MacauleyIndex(-1.0 * D) * Dyadic2_2(m_z_max*n + fabric, dDOverdSigma)
        - m_cz * Macauley(-1.0 * D) * m_z_max * dnOverdSigmaND;


    // d...OverdAlpha : Arranged by order of dependence
    auto dnOverdAlphaND = dnFlag * (p / normR * (Dyadic2_2(n, n) - Voigt::IIcon));

    auto covariantAlpha = ToCovariant(dnOverdAlphaND);
    doubleDot = DoubleDot2_4(n2, covariantAlpha);
    dCos3ThetaOverdAlpha  = 3.0 * sqrt(6.0) * doubleDot;
    doubleDot = DoubleDot2_4(fabric, covariantAlpha);
    dAdOverdAlpha         = m_A0 * MacauleyIndex(DoubleDot2_2_Contr(fabric, n)) * 
        doubleDot;
    doubleDot = DoubleDot2_4(alpha - alphaIn, covariantAlpha);
    dhOverdAlpha          = dhFlag * (-1.0*h / AlphaAlphaInDotN * (n + 
        doubleDot));

    dgOverdAlpha          = pow(gc,2.0) * (1.0-m_c)/(2.0*m_c) * dCos3ThetaOverdAlpha;

    dAlphaDOverdAlpha     = m_Mc * exp(m_nd * psi) * dgOverdAlpha;
    dCOverdAlpha          = 3.0 * sqrt(1.5) * (1 - m_c)/m_c * dgOverdAlpha;
    dBOverdAlpha          = 1.5 * (1.0 - m_c)/m_c * (dgOverdAlpha * Cos3Theta + gc * dCos3ThetaOverdAlpha);
    dAlphaBOverdAlpha     = m_Mc * exp(-1.0*m_nb*psi) * dgOverdAlpha;

    doubleDot = DoubleDot2_4(alpha, covariantAlpha);
    dDOverdAlpha          = dAdOverdAlpha * (root23 * alphaDtheta - 
        DoubleDot2_2_Contr(alpha, n)) + A * (root23 * dAlphaDOverdAlpha -
        n - doubleDot);
    auto dAbarOverdAlphaND = two3 * (Dyadic2_2(root23*alphaBtheta*n-alpha, dhOverdAlpha) +
        root23 * h * (Dyadic2_2(n, dAlphaBOverdAlpha)+alphaBtheta * dnOverdAlphaND) - h * Voigt::IIcon);

    auto dROverdAlphaND = B * dnOverdAlphaND + Dyadic2_2(n, dBOverdAlpha) - C *
        (Trans_SingleDot4T_2(dnOverdAlphaND, n) + SingleDot2_4(n, dnOverdAlphaND)) -
        Dyadic2_2(n2 - one3 * Voigt::ivol, dCOverdAlpha) + one3 * Dyadic2_2(Voigt::ivol, dDOverdAlpha);
    auto dZbarOverdAlphaND = m_cz * MacauleyIndex(-1.0 * D) * Dyadic2_2(m_z_max*n + fabric, dDOverdAlpha)
        - m_cz * Macauley(-1.0 * D) * m_z_max * dnOverdAlphaND;


    // d...OverdFabric : Arranged by order of dependence
    dAdOverdFabric        = m_A0 * MacauleyIndex(DoubleDot2_2_Contr(fabric, n)) * n;

    dDOverdFabric         = dAdOverdFabric * (root23 * alphaDtheta - DoubleDot2_2_Contr(alpha, n));
    
    auto dROverdFabricND = one3 * Dyadic2_2(Voigt::ivol, dDOverdFabric);
    auto dZbarOverdFabricND = m_cz * MacauleyIndex(-1.0 * D) * Dyadic2_2(m_z_max*n + fabric, dDOverdFabric)
        - m_cz * Macauley(-1.0 * D) * Voigt::IIcon;


    // Derivatives of residuals
    auto dR1OverdSigma = aDND + dGamma * Voigt::IIco * ToCovariant(dROverdSigmaND);
    auto dR1OverdAlpha = dGamma * Voigt::IIco * ToCovariant(dROverdAlphaND);
    auto dR1OverdFabric = dGamma * Voigt::IIco * ToCovariant(dROverdFabricND);
    auto dR1OverdDGamma = ToCovariant(R);

    auto dR2OverdSigma = -1.0*dGamma * dAbarOverdSigmaND * Voigt::IIco;
    auto dR2OverdAlpha = Voigt::IImix - dGamma * dAbarOverdAlphaND * Voigt::IIco;
    auto dR2OverdDGamma = -1.0 * aBar;

    auto dR3OverdSigma = -1.0*dGamma * dZbarOverdSigmaND * Voigt::IIco;
    auto dR3OverdAlpha = -1.0*dGamma * dZbarOverdAlphaND * Voigt::IIco;
    auto dR3OverdFabric = Voigt::IImix - dGamma * dZbarOverdFabricND * Voigt::IIco;
    auto dR3OverdDGamma = -1.0 * zBar;

    auto dR4OverdSigma = ToCovariant(n - one3 * (DoubleDot2_2_Contr(n,alpha) + root23 * m_m) * Voigt::ivol);
    auto dR4OverdAlpha = -1.0 * ToCovariant(p * n);

    MatrixND<19,19> j{};
    j.assemble(dR1OverdSigma, 0, 0, 1.0);
    j.assemble(dR1OverdAlpha, 0, 6, 1.0);
    j.assemble(dR1OverdFabric, 0, 12, 1.0);
    j.assemble(dR2OverdSigma, 6, 0, 1.0);
    j.assemble(dR2OverdAlpha, 6, 6, 1.0);
    j.assemble(dR3OverdSigma, 12, 0, 1.0);
    j.assemble(dR3OverdAlpha, 12, 6, 1.0);
    j.assemble(dR3OverdFabric, 12, 12, 1.0);
    for (int i = 0; i < 6; ++i) {
        j(i,18) += dR1OverdDGamma(i);
        j(i+6,18) += dR2OverdDGamma(i);
        j(i+12,18) += dR3OverdDGamma(i);
        j(18,i) += dR4OverdSigma(i);
        j(18,i+6) += dR4OverdAlpha(i);
    }
    Matrix jView(j.data(), 19, 19);
    result = jView;
}



void
ManzariDafalias::GetFDMJacobian(Matrix& result, const Vector& delta, const Vector& inVar) const
{
    int aSize = delta.Size();
    Matrix j(aSize, aSize);
    Vector x(aSize), fn(aSize), f(aSize);
    x = delta;
    GetResidual(fn, delta, inVar);
    double temp, h;
    for (int i=0; i < aSize; i++)
    {
        temp = x(i);
        h = sqrt(2.0 * mEPS);
        if (h == 0.0) h = mEPS;
        x(i) = temp + h;
        h = x(i) - temp;
        GetResidual(f, x, inVar);
        x(i) = temp;
        j.Assemble(((f - fn) / h),0,i,1.0);
    }
    result = j;
}



void 
ManzariDafalias::SetManzariComponent(Vector& result, const Vector& stress, const Vector& alpha,
                             const Vector& fabric, double dGamma) const
{
    // flush the all data field
    // mSize = 19;
    // Caution: Vector::Assemble() adds the number to current values
    Vector value(19);
    value.Assemble(stress, 0);        // Stress
    value.Assemble(alpha, 6);        // Alpha
    value.Assemble(fabric, 12);    // Fabric
    value(18) = dGamma;            // DGamma
    result = value;
}

VectorND<19>
ManzariDafalias::SetManzariComponent(const VectorND<6>& stress, const VectorND<6>& alpha,
                             const VectorND<6>& fabric, double dGamma) const
{
    VectorND<19> value{};
    value.assemble(0, stress, 1.0);
    value.assemble(6, alpha, 1.0);
    value.assemble(12, fabric, 1.0);
    value(18) = dGamma;
    return value;
}


void 
ManzariDafalias::SetManzariStateInVar(Vector& result, const Vector& nStrain, const Vector& cStrain, const Vector& cStress, const Vector& cEStrain, 
                const Vector& cAlpha, const Vector& cFabric, double cVoidRatio, double nVoidRatio, 
                const Vector& Alpha_in) const
{
    // flush the all data field
    // mSize = 44;
    // Caution: Vector::Assemble() adds the number to current values
    Vector value(44);
    value.Assemble(nStrain, 0);
    value.Assemble(cStrain, 6);
    value.Assemble(cStress, 12);
    value.Assemble(cEStrain, 18);
    value.Assemble(cAlpha, 24);
    value.Assemble(cFabric, 30);
    value(36) = cVoidRatio;
    value(37) = nVoidRatio;
    value.Assemble(Alpha_in, 38);
    result = value;
}

VectorND<44>
ManzariDafalias::SetManzariStateInVar(const VectorND<6>& nStrain, const VectorND<6>& cStrain,
        const VectorND<6>& cStress, const VectorND<6>& cEStrain, const VectorND<6>& cAlpha,
        const VectorND<6>& cFabric, double cVoidRatio, double nVoidRatio,
        const VectorND<6>& Alpha_in) const
{
    VectorND<44> result{};
    result.assemble(0, nStrain, 1.0);
    result.assemble(6, cStrain, 1.0);
    result.assemble(12, cStress, 1.0);
    result.assemble(18, cEStrain, 1.0);
    result.assemble(24, cAlpha, 1.0);
    result.assemble(30, cFabric, 1.0);
    result(36) = cVoidRatio;
    result(37) = nVoidRatio;
    result.assemble(38, Alpha_in, 1.0);
    return result;
}



MatrixND<6, 6>
ManzariDafalias::GetStiffness(double K, double G) const
{
    MatrixND<6, 6> C{};
    double a = K + 4.0*one3 * G;
    double b = K - 2.0*one3 * G;
    C(0,0) = C(1,1) = C(2,2) = a;
    C(3,3) = C(4,4) = C(5,5) = G;
    C(0,1) = C(0,2) = C(1,2) = b;
    C(1,0) = C(2,0) = C(2,1) = b;
    return C;
}

MatrixND<6, 6>
ManzariDafalias::GetCompliance(double K, double G) const
{
    MatrixND<6, 6> D{};
    double a = 1 / (9*K) + 1 / (3*G);
    double b = 1 / (9*K) - 1 / (6*G);
    double c = 1 / G;
    D(0,0) = D(1,1) = D(2,2) = a;
    D(3,3) = D(4,4) = D(5,5) = c;
    D(0,1) = D(0,2) = D(1,2) = b;
    D(1,0) = D(2,0) = D(2,1) = b;
    return D;
}

double
ManzariDafalias::machineEPS() const
{
    double eps = 1.0;
    while ( ((double) 1.0 + eps) > ((double) 1.0) )
        eps /= 2.0;
    return eps;
}


double 
ManzariDafalias::Macauley(double x) const
{
    // Macauley bracket
    return (x > 0 ? x : 0.0);
}


double 
ManzariDafalias::MacauleyIndex(double x) const
{
    // Macauley index
    return (x > 0 ? 1.0 : 0.0);
}


double 
ManzariDafalias::g(const double cos3theta, const double c) const
{
    return 2 * c / ((1 + c) - (1 - c) * cos3theta);
}


double 
ManzariDafalias::GetF(const Vector& nStress, const Vector& nAlpha) const
{
    // Manzari's yield function
    Vector s(6); GetDevPart(s, nStress);
    double p = one3 * GetTrace(nStress) + m_Presidual;
    s -= p * nAlpha;
    return GetNorm_Contr(s) - root23 * m_m * p;
}

double
ManzariDafalias::GetF(const VectorND<6>& nStress, const VectorND<6>& nAlpha) const
{
    auto s = GetDevPart(nStress);
    double p = one3 * Voigt::Trace(nStress) + m_Presidual;
    s -= p * nAlpha;
    return sqrt(DoubleDot2_2_Contr(s, s)) - root23 * m_m * p;
}


double 
ManzariDafalias::GetPSI(double e, double p) const
{
    return e - (m_e0 - m_lambda_c * pow((p / m_P_atm),m_ksi));
}


double 
ManzariDafalias::GetLodeAngle(const Vector& n) const
// Returns cos(3*theta)
{
    Vector singleDotTmp127(6); SingleDot(singleDotTmp127, n,n);
    Vector singleDotTmp128(6); SingleDot(singleDotTmp128, n,singleDotTmp127);
    double Cos3Theta = sqrt(6.0) * GetTrace(singleDotTmp128);
    Cos3Theta = Cos3Theta > 1 ? 1 : Cos3Theta;
    Cos3Theta = Cos3Theta < -1 ? -1 : Cos3Theta;
    return Cos3Theta;
}

double
ManzariDafalias::GetLodeAngle(const VectorND<6>& n) const
{
    auto n2 = SingleDot(n, n);
    auto n3 = SingleDot(n, n2);
    double Cos3Theta = sqrt(6.0) * Voigt::Trace(n3);
    Cos3Theta = Cos3Theta > 1 ? 1 : Cos3Theta;
    Cos3Theta = Cos3Theta < -1 ? -1 : Cos3Theta;
    return Cos3Theta;
}


void
ManzariDafalias::GetElasticModuli(const Vector& sigma, double en, double en1, const Vector& nEStrain, 
                const Vector& cEStrain, double &K, double &G) const
// Calculates G, K
{
    double pn = one3 * GetTrace(sigma);
    pn = (pn <= m_Pmin) ? m_Pmin : pn;

    // this part could make problems
    /*
    //if (fabs(GetTrace(nEStrain - cEStrain)) < small)
    if (fabs(en1 - en) < small)
    {
        G = m_G0 * m_P_atm * pow((2.97 - en),2) / (1 + en) * sqrt(pn / m_P_atm);
        K = two3 * (1 + m_nu) / (1 - 2 * m_nu) * G;
    } else {
        double ken = pow((2.97 - en),2) / (1+en);
        double ken1= pow((2.97 - en1),2) / (1+en1);
        double pn1 = pow((sqrt(pn) + 0.5* two3 * (1 + m_nu) / (1 - 2 * m_nu) * m_G0 * sqrt(m_P_atm) * (ken1*GetTrace(nEStrain) - ken*GetTrace(cEStrain))),2);
        K = (pn1-pn) / (GetTrace(nEStrain - cEStrain));
        G = 1.5 * (1 - 2 * m_nu) / (1 + m_nu) * K;
    }
    */
    if (mElastFlag == 0) 
        G = m_G0 * m_P_atm * pow((2.97 - m_e_init),2) / (1 + m_e_init);
    else
        G = m_G0 * m_P_atm * pow((2.97 - m_e_init),2) / (1 + m_e_init) * sqrt(pn / m_P_atm);
    K = two3 * (1 + m_nu) / (1 - 2 * m_nu) * G;
}


void
ManzariDafalias::GetElasticModuli(const Vector& sigma, double en, double &K, double &G, double D) const
// Calculates G, K
{
    double pn = one3 * GetTrace(sigma);
    pn = (pn <= m_Pmin) ? m_Pmin : pn;

    if (mElastFlag == 0) 
        G = m_G0 * m_P_atm * pow((2.97 - m_e_init),2) / (1 + m_e_init);
    else
        G = m_G0 * m_P_atm * pow((2.97 - m_e_init),2) / (1 + m_e_init) * sqrt(pn / m_P_atm);
    K = two3 * (1 + m_nu) / (1 - 2 * m_nu) * G;
}


void
ManzariDafalias::GetElasticModuli(const Vector& sigma, double en, double &K, double &G) const
// Calculates G, K
{
    double pn = one3 * GetTrace(sigma);
    pn = (pn <= m_Pmin) ? m_Pmin : pn;

    if (mElastFlag == 0) 
        G = m_G0 * m_P_atm * pow((2.97 - m_e_init),2) / (1 + m_e_init);
    else
        G = m_G0 * m_P_atm * pow((2.97 - m_e_init),2) / (1 + m_e_init) * sqrt(pn / m_P_atm);
    K = two3 * (1 + m_nu) / (1 - 2 * m_nu) * G;
}


void
ManzariDafalias::GetElasticModuli(const VectorND<6>& sigma, double en, double en1,
                const VectorND<6>& nEStrain, const VectorND<6>& cEStrain, double &K, double &G) const
{
    double pn = one3 * Voigt::Trace(sigma);
    pn = (pn <= m_Pmin) ? m_Pmin : pn;

    if (mElastFlag == 0)
        G = m_G0 * m_P_atm * pow((2.97 - m_e_init),2) / (1 + m_e_init);
    else
        G = m_G0 * m_P_atm * pow((2.97 - m_e_init),2) / (1 + m_e_init) * sqrt(pn / m_P_atm);
    K = two3 * (1 + m_nu) / (1 - 2 * m_nu) * G;
}

void
ManzariDafalias::GetElasticModuli(const VectorND<6>& sigma, double en, double &K, double &G, double D) const
{
    double pn = one3 * Voigt::Trace(sigma);
    pn = (pn <= m_Pmin) ? m_Pmin : pn;

    if (mElastFlag == 0)
        G = m_G0 * m_P_atm * pow((2.97 - m_e_init),2) / (1 + m_e_init);
    else
        G = m_G0 * m_P_atm * pow((2.97 - m_e_init),2) / (1 + m_e_init) * sqrt(pn / m_P_atm);
    K = two3 * (1 + m_nu) / (1 - 2 * m_nu) * G;
}

void
ManzariDafalias::GetElasticModuli(const VectorND<6>& sigma, double en, double &K, double &G) const
{
    double pn = one3 * Voigt::Trace(sigma);
    pn = (pn <= m_Pmin) ? m_Pmin : pn;

    if (mElastFlag == 0)
        G = m_G0 * m_P_atm * pow((2.97 - m_e_init),2) / (1 + m_e_init);
    else
        G = m_G0 * m_P_atm * pow((2.97 - m_e_init),2) / (1 + m_e_init) * sqrt(pn / m_P_atm);
    K = two3 * (1 + m_nu) / (1 - 2 * m_nu) * G;
}

void
ManzariDafalias::GetStiffness(Matrix& result, double K, double G) const
// returns the stiffness matrix in its contravarinat-contravariant form
{
    Matrix C(6,6);
    double a = K + 4.0*one3 * G;
    double b = K - 2.0*one3 * G;
    C(0,0) = C(1,1) = C(2,2) = a;
    C(3,3) = C(4,4) = C(5,5) = G;
    C(0,1) = C(0,2) = C(1,2) = b;
    C(1,0) = C(2,0) = C(2,1) = b;
    result = C;
}


void
ManzariDafalias::GetCompliance(Matrix& result, double K, double G) const
// returns the compliance matrix in its covariant-covariant form
{
    Matrix D(6,6);
    double a = 1 / (9*K) + 1 / (3*G);
    double b = 1 / (9*K) - 1 / (6*G);
    double c = 1 / G;
    D(0,0) = D(1,1) = D(2,2) = a;
    D(3,3) = D(4,4) = D(5,5) = c;
    D(0,1) = D(0,2) = D(1,2) = b;
    D(1,0) = D(2,0) = D(2,1) = b;
    result = D;
}


const Matrix&
ManzariDafalias::GetElastoPlasticTangent(const Vector& NextStress, const double& NextDGamma, 
                    const Vector& CurStrain, const Vector& NextStrain,
                    const double& G, const double& K, const double& B, 
                    const double& C,const double& D, const double& h, 
                    const Vector& n, const Vector& d, const Vector& b) const
{    
    double p = one3 * GetTrace(NextStress) + m_Presidual;
    p = (p < small + m_Presidual) ? small + m_Presidual : p;
    // Vector r = GetDevPart(NextStress) / p;
	Vector r(6); GetDevPart(r, NextStress); r /= p;
    double Kp = two3 * p * h * DoubleDot2_2_Contr(b, n);
    
    static Matrix aCep(6,6);
    aCep.Zero();

    Matrix aC(6,6);
    Vector temp0(6), temp1(6), temp2(6), R(6);
    double temp3;

    GetStiffness(aC, K, G);
    // R = ToCovariant((B * n ) - (C * (SingleDot(n,n)-one3*mI1)) + (one3 * D * mI1));
	temp0 = n; temp0 *= B;
	Vector singleDotTmp129(6); SingleDot(singleDotTmp129, n, n);
	temp1 = mI1; temp1 *= (-1.0 * one3); temp1 += singleDotTmp129; temp1 *= C;
	temp2 = mI1; temp2 *= (one3 * D);
	temp0 -= temp1; temp0 += temp2;
	ToCovariant(R, temp0);

    auto variantTmp99 = R; ToCovariant(variantTmp99, variantTmp99);
    Vector covariantR(6); covariantR = variantTmp99;
    DoubleDot4_2(temp1, aC, covariantR);
    // temp2 = DoubleDot2_4(ToCovariant(n - one3 * DoubleDot2_2_Contr(n,r) * mI1), aC);
	temp0 = mI1; temp0 *= (-1.0 * one3 * DoubleDot2_2_Contr(n, r)); temp0 += n;
	ToCovariant(temp0, temp0);
	DoubleDot2_4(temp2, temp0, aC);
    temp3 = DoubleDot2_2_Contr(temp2, R) + Kp;
    if (fabs(temp3) < small) {
      aCep = aC;
      return aCep;
    }
    
    // aCep = (aC - (MacauleyIndex(NextDGamma) / temp3 * (Dyadic2_2(temp1, temp2))));
	Matrix dyadicTmp130(6,6); Dyadic2_2(dyadicTmp130, temp1, temp2);
	aCep = dyadicTmp130;
	aCep *= (-1.0 * MacauleyIndex(NextDGamma) / temp3);
	aCep += aC;
    return aCep;
}


MatrixND<6,6>
ManzariDafalias::GetElastoPlasticTangent(const VectorND<6>& NextStress, double NextDGamma,
                    const VectorND<6>& CurStrain, const VectorND<6>& NextStrain,
                    double G, double K, double B,
                    double C, double D, double h,
                    const VectorND<6>& n, const VectorND<6>& d, const VectorND<6>& b) const
{
    double p = one3 * Voigt::Trace(NextStress) + m_Presidual;
    p = (p < small + m_Presidual) ? small + m_Presidual : p;
    auto r = GetDevPart(NextStress); r /= p;
    double Kp = two3 * p * h * DoubleDot2_2_Contr(b, n);

    auto aC = GetStiffness(K, G);
    auto temp0 = n; temp0 *= B;
    auto temp1 = Voigt::ivol; temp1 *= (-1.0 * one3); temp1 += SingleDot(n, n); temp1 *= C;
    auto temp2 = Voigt::ivol; temp2 *= (one3 * D);
    temp0 -= temp1; temp0 += temp2;
    auto R = ToCovariant(temp0);

    temp1 = DoubleDot4_2(aC, ToCovariant(R));
    temp0 = Voigt::ivol; temp0 *= (-1.0 * one3 * DoubleDot2_2_Contr(n, r)); temp0 += n;
    temp0 = ToCovariant(temp0);
    temp2 = DoubleDot2_4(temp0, aC);
    double temp3 = DoubleDot2_2_Contr(temp2, R) + Kp;
    if (fabs(temp3) < small)
        return aC;

    auto aCep = Dyadic2_2(temp1, temp2);
    aCep *= (-1.0 * MacauleyIndex(NextDGamma) / temp3);
    aCep += aC;
    return aCep;
}

void
ManzariDafalias::GetNormalToYield(Vector &result, const Vector &stress, const Vector &alpha) const
{
    VectorND<6> n{};
    if (!(fabs(one3 * GetTrace(stress) + m_Presidual) < small)) {
        VectorND<6> stressND, alphaND;
        stressND = stress;
        alphaND = alpha;
        n = GetNormalToYield(stressND, alphaND);
    }
    Vector nView(n);
    result = nView;
}

VectorND<6>
ManzariDafalias::GetNormalToYield(const VectorND<6>& stress, const VectorND<6>& alpha) const
{
    double p = one3 * Voigt::Trace(stress) + m_Presidual;
    VectorND<6> n{};
    if (!(fabs(p) < small)) {
        n = alpha; n *= (-p);
        n += GetDevPart(stress);
        double normN = sqrt(DoubleDot2_2_Contr(n, n));
        normN = (normN < small) ? 1.0 : normN;
        n /= normN;
    }
    return n;
}


int
ManzariDafalias::Check(const Vector& TrialStress, const Vector& stress, const Vector& CurAlpha, const Vector& NextAlpha) const
// Check if the solution of implicit integration makes sense
{
    int result = 1;
    
    if (GetTrace(stress) < 0) 
    {
        if(debugFlag)
            opserr << "p < 0 !!!!!! Check this : ManzariDafalias::Check()" << endln;
        //result = -2;
    }
    
    Vector n(6);    GetNormalToYield(n, stress, CurAlpha);
    Vector n_tr(6); GetNormalToYield(n_tr, TrialStress, CurAlpha);
    
    // check the direction of stress and trial stress
    if (DoubleDot2_2_Contr(n, n_tr) < 0) 
    {
        if(debugFlag)        
            opserr << "Direction of n and n_tr are more than 90 degrees apart!" << endln;
        result = -4;
    }
    
    // add any other checks here
    
    return result;
}

int
ManzariDafalias::Check(const VectorND<6>& TrialStress, const VectorND<6>& stress,
                       const VectorND<6>& CurAlpha, const VectorND<6>& NextAlpha) const
{
    int result = 1;

    if (Voigt::Trace(stress) < 0)
    {
        if (debugFlag)
            opserr << "p < 0 !!!!!! Check this : ManzariDafalias::Check()" << endln;
    }

    // Preserve the normal calculation's call boundary near the yield threshold.
    using NormalFn = VectorND<6> (ManzariDafalias::*)(const VectorND<6>&, const VectorND<6>&) const;
    NormalFn volatile normalFn = &ManzariDafalias::GetNormalToYield;
    auto n = (this->*normalFn)(stress, CurAlpha);
    auto n_tr = (this->*normalFn)(TrialStress, CurAlpha);
    if (DoubleDot2_2_Contr(n, n_tr) < 0)
    {
        if (debugFlag)
            opserr << "Direction of n and n_tr are more than 90 degrees apart!" << endln;
        result = -4;
    }

    return result;
}


void 
ManzariDafalias::GetStateDependent(const Vector &stress, const Vector &alpha, const Vector &fabric
                , const double &e, const Vector &alpha_in, Vector &n, Vector &d, Vector &b
                , double &cos3Theta, double &h, double &psi, double &alphaBtheta
                , double &alphaDtheta, double &b0, double& A, double& D, double& B
                , double& C, Vector& R) const
{
	Vector tmp0(6), tmp1(6);
    double D_factor = 1.0;
    double p = one3 * GetTrace(stress) + m_Presidual;
    p = (p < small) ? small : p;

    GetNormalToYield(n, stress, alpha);

    double AlphaAlphaInDotN;
    // AlphaAlphaInDotN = DoubleDot2_2_Contr(alpha - alpha_in,n);
	tmp0 = alpha; tmp0 -= alpha_in;
	AlphaAlphaInDotN = DoubleDot2_2_Contr(tmp0, n);

    psi = GetPSI(e, p);

    cos3Theta = GetLodeAngle(n);

    alphaBtheta = g(cos3Theta, m_c) * m_Mc * exp(-1.0 * m_nb * psi) - m_m;
    
    alphaDtheta = g(cos3Theta, m_c) * m_Mc * exp(m_nd * psi) - m_m;

    b0 = m_G0 * m_h0 * (1.0 - m_ch * e) / sqrt(p / m_P_atm);
    
    // d    = root23 * alphaDtheta * n - alpha;
	d = n; d *= (root23 * alphaDtheta); d -= alpha;
    // b    = root23 * alphaBtheta * n - alpha;
	b = n; b *= (root23 * alphaBtheta); b -= alpha;
        
	if (fabs(AlphaAlphaInDotN) < small)
		h = 1.0e10;
	else
		h = b0 / AlphaAlphaInDotN;

    A = m_A0 * (1 + Macauley(DoubleDot2_2_Contr(fabric, n)));

    D = A * DoubleDot2_2_Contr(d, n);

    // Apply a factor to D so it doesn't go very big when p is small
    if (p < 0.05 * m_P_atm)
    {
        D_factor = 1.0 / (1.0 + (exp(7.6349 - 7.2713 * p)));
    } else {
        D_factor = 1.0;
    }

    D *= D_factor;

    B = 1.0 + 1.5 * (1 - m_c)/ m_c * g(cos3Theta, m_c) * cos3Theta;

    C = 3.0 * sqrt(1.5) * (1 - m_c)/ m_c * g(cos3Theta, m_c);

    // R = B * n - C * (SingleDot(n,n) - one3 * mI1) + one3 * D * mI1;
	R = n; R *= B;
	Vector singleDotTmp131(6); SingleDot(singleDotTmp131, n, n);
	tmp0 = mI1; tmp0 *= (-1.0 * one3); tmp0 += singleDotTmp131; tmp0 *= C;
	tmp1 = mI1; tmp1 *= (one3 * D);
	R -= tmp0; R += tmp1;
}

void
ManzariDafalias::GetStateDependent(const VectorND<6>& stress, const VectorND<6>& alpha, const VectorND<6>& fabric,
        const double& e, const VectorND<6>& alpha_in, VectorND<6>& n, VectorND<6>& d, VectorND<6>& b,
        double& cos3Theta, double& h, double& psi, double& alphaBtheta, double& alphaDtheta,
        double& b0, double& A, double& D, double& B, double& C, VectorND<6>& R) const
{
    double p = one3 * Voigt::Trace(stress) + m_Presidual;
    p = (p < small) ? small : p;

    // Match the legacy normal calculation's call boundary in sensitive solver states.
    using NormalFn = VectorND<6> (ManzariDafalias::*)(const VectorND<6>&, const VectorND<6>&) const;
    NormalFn volatile normalFn = &ManzariDafalias::GetNormalToYield;
    n = (this->*normalFn)(stress, alpha);

    auto tmp0 = alpha; tmp0 -= alpha_in;
    double AlphaAlphaInDotN = DoubleDot2_2_Contr(tmp0, n);
    psi = GetPSI(e, p);
    cos3Theta = GetLodeAngle(n);
    alphaBtheta = g(cos3Theta, m_c) * m_Mc * exp(-1.0 * m_nb * psi) - m_m;
    alphaDtheta = g(cos3Theta, m_c) * m_Mc * exp(m_nd * psi) - m_m;
    b0 = m_G0 * m_h0 * (1.0 - m_ch * e) / sqrt(p / m_P_atm);
    d = n; d *= (root23 * alphaDtheta); d -= alpha;
    b = n; b *= (root23 * alphaBtheta); b -= alpha;
    if (fabs(AlphaAlphaInDotN) < small)
        h = 1.0e10;
    else
        h = b0 / AlphaAlphaInDotN;

    A = m_A0 * (1 + Macauley(DoubleDot2_2_Contr(fabric, n)));
    D = A * DoubleDot2_2_Contr(d, n);
    double D_factor = 1.0;
    if (p < 0.05 * m_P_atm)
        D_factor = 1.0 / (1.0 + (exp(7.6349 - 7.2713 * p)));
    D *= D_factor;
    B = 1.0 + 1.5 * (1 - m_c)/ m_c * g(cos3Theta, m_c) * cos3Theta;
    C = 3.0 * sqrt(1.5) * (1 - m_c)/ m_c * g(cos3Theta, m_c);

    R = n; R *= B;
    tmp0 = Voigt::ivol; tmp0 *= (-1.0 * one3); tmp0 += SingleDot(n, n); tmp0 *= C;
    auto tmp1 = Voigt::ivol; tmp1 *= (one3 * D);
    R -= tmp0; R += tmp1;
}

int
ManzariDafalias::Elastic2Plastic()
{
    if ((GetTrace(mSigma) < 3.0 * m_Pmin) || (GetTrace(mSigma_n) < 3.0 * m_Pmin))
    {
        mSigma = mSigma_n = m_Pmin * mI1;
        mAlpha.Zero();
        mAlpha_n.Zero();
        return 0;
    }
    Vector devPartTmp45(6); GetDevPart(devPartTmp45, mSigma);
    double curM = sqrt(1.5) * GetNorm_Contr(devPartTmp45);
    double p = one3 * GetTrace(mSigma) + m_Presidual;
    curM = curM / p;
    if (curM > m_Mc)
    {  
         m_Mc = 1.1 * curM;
    }
    return 0;
}






/*************************************************************/
/*************************************************************/
//            SYMMETRIC TENSOR OPERATIONS                    //
/*************************************************************/
/*************************************************************/
// In all the functions below, contravariant means a stress-like tensor
// and covariant means a strain-like tensor

double
ManzariDafalias::GetTrace(const Vector& v) const
// computes the trace of the input argument
{
    if (v.Size() != 6)
        opserr << "\n ERROR! ManzariDafalias::GetTrace requires vector of size(6)!" << endln;

    return (v(0) + v(1) + v(2));
}

void 
ManzariDafalias::GetDevPart(Vector& output, const Vector& aV) const
// computes the deviatoric part of the input tensor
{
    if (aV.Size() != 6)
        opserr << "\n ERROR! ManzariDafalias::GetDevPart requires vector of size(6)!" << endln;

    Vector result(6);
    double p = GetTrace(aV);
    result = aV;
    result(0) -= one3 * p;
    result(1) -= one3 * p;
    result(2) -= one3 * p;

    output = result;
}

void 
ManzariDafalias::SingleDot(Vector& output, const Vector& v1, const Vector& v2) const
// computes v1.v2, v1 and v2 should be both in their "contravariant" form
{
    if ((v1.Size() != 6) || (v2.Size() != 6))
        opserr << "\n ERROR! ManzariDafalias::SingleDot requires vector of size(6)!" << endln;

    Vector result(6);
    result(0) = v1(0)*v2(0) + v1(3)*v2(3) + v1(5)*v2(5);
    result(1) = v1(3)*v2(3) + v1(1)*v2(1) + v1(4)*v2(4);
    result(2) = v1(5)*v2(5) + v1(4)*v2(4) + v1(2)*v2(2);
    result(3) = 0.5*(v1(0)*v2(3) + v1(3)*v2(0) + v1(3)*v2(1) + v1(1)*v2(3) + v1(5)*v2(4) + v1(4)*v2(5));
    result(4) = 0.5*(v1(3)*v2(5) + v1(5)*v2(3) + v1(1)*v2(4) + v1(4)*v2(1) + v1(4)*v2(2) + v1(2)*v2(4));
    result(5) = 0.5*(v1(0)*v2(5) + v1(5)*v2(0) + v1(3)*v2(4) + v1(4)*v2(3) + v1(5)*v2(2) + v1(2)*v2(5));
    output = result;
}

double
ManzariDafalias::DoubleDot2_2_Contr(const Vector& v1, const Vector& v2) const
// computes doubledot product for vector-vector arguments, both "contravariant"
{
    if ((v1.Size() != 6) || (v2.Size() != 6))
        opserr << "\n ERROR! ManzariDafalias::DoubleDot2_2_Contr requires vector of size(6)!" << endln;
    
    double result = 0.0;
    for (int i = 0; i < v1.Size(); i++) {
        result += v1(i) * v2(i) + (i>2) * v1(i) * v2(i);
    }

    return result;
}

double
ManzariDafalias::DoubleDot2_2_Contr(const VectorND<6>& v1, const VectorND<6>& v2) const
{
    double result = 0.0;
    for (int i = 0; i < 6; i++) {
        result += v1(i) * v2(i) + (i>2) * v1(i) * v2(i);
    }
    return result;
}

double
ManzariDafalias::DoubleDot2_2_Cov(const Vector& v1, const Vector& v2) const
// computes doubledot product for vector-vector arguments, both "covariant"
{
    if ((v1.Size() != 6) || (v2.Size() != 6))
        opserr << "\n ERROR! ManzariDafalias::DoubleDot2_2_Cov requires vector of size(6)!" << endln;
    
    double result = 0.0;
    for (int i = 0; i < v1.Size(); i++) {
        result += v1(i) * v2(i) - (i>2) * 0.5 * v1(i) * v2(i);
    }

    return result;
}

double
ManzariDafalias::DoubleDot2_2_Mixed(const Vector& v1, const Vector& v2) const
// computes doubledot product for vector-vector arguments, one "covariant" and the other "contravariant"
{
    if ((v1.Size() != 6) || (v2.Size() != 6))
        opserr << "\n ERROR! ManzariDafalias::DoubleDot2_2_Mixed requires vector of size(6)!" << endln;
    
    double result = 0.0;
    for (int i = 0; i < v1.Size(); i++) {
        result += v1(i) * v2(i);
    }

    return result;
}

double
ManzariDafalias::GetNorm_Contr(const Vector& v) const
// computes contravariant (stress-like) norm of input 6x1 tensor
{
    if (v.Size() != 6)
        opserr << "\n ERROR! ManzariDafalias::GetNorm_Contr requires vector of size(6)!" << endln;

    double result=0.0;    
    result = sqrt(DoubleDot2_2_Contr(v,v));

    return result;
}


void 
ManzariDafalias::Dyadic2_2(Matrix& output, const Vector& v1, const Vector& v2) const
// computes dyadic product for two vector-storage arguments
// the coordinate form of the result depends on the coordinate form of inputs
{
    if ((v1.Size() != 6) || (v2.Size() != 6))
        opserr << "\n ERROR! ManzariDafalias::Dyadic2_2 requires vector of size(6)!" << endln;

    Matrix result(6,6);

    for (int i = 0; i < v1.Size(); i++) {
        for (int j = 0; j < v2.Size(); j++) 
            result(i,j) = v1(i) * v2(j);
    }
    
    output = result;
}

void
ManzariDafalias::DoubleDot4_2(Vector& result, const Matrix& m1, const Vector& v1) const
// computes doubledot product for matrix-vector arguments
// caution: second coordinate of the matrix should be in opposite variant form of vector
{
    if (v1.Size() != 6)
        opserr << "\n ERROR! ManzariDafalias::DoubleDot4_2 requires vector of size(6)!" << endln;
    if ((m1.noCols() != 6) || (m1.noRows() != 6)) 
        opserr << "\n ERROR! ManzariDafalias::DoubleDot4_2 requires 6-by-6 matrix " << endln;

    result = m1*v1;
}

void
ManzariDafalias::DoubleDot2_4(Vector& result, const Vector& v1, const Matrix& m1) const
// computes doubledot product for matrix-vector arguments
// caution: first coordinate of the matrix should be in opposite 
// variant form of vector
{
    if (v1.Size() != 6)
        opserr << "\n ERROR! ManzariDafalias::DoubleDot2_4 requires vector of size(6)!" << endln;
    if ((m1.noCols() != 6) || (m1.noRows() != 6)) 
        opserr << "\n ERROR! ManzariDafalias::DoubleDot2_4 requires 6-by-6 matrix " << endln;

    result = m1^v1;
}



void
ManzariDafalias::SingleDot2_4(Matrix& output, const Vector& v1, const Matrix& m1) const
// computes singledot product for vector-matrix arguments
// caution: this implementation is specific for contravariant forms
{
    if (v1.Size() != 6)
        opserr << "\n ERROR! ManzariDafalias::SingleDot2_4 requires vector of size(6)!" << endln;
    if ((m1.noCols() != 6) || (m1.noRows() != 6)) 
        opserr << "\n ERROR! ManzariDafalias::SingleDot2_4 requires 6-by-6 matrix " << endln;

    Matrix result(6,6);
    for (int i = 0; i < 6; i++){
        result(0,i) = m1(0,i) * v1(0) + m1(3,i) * v1(3) + m1(5,i) * v1(5);
        result(1,i) = m1(3,i) * v1(3) + m1(1,i) * v1(1) + m1(4,i) * v1(4);
        result(2,i) = m1(5,i) * v1(5) + m1(4,i) * v1(4) + m1(2,i) * v1(2);
        result(3,i) = 0.5 * (m1(0,i) * v1(3) + m1(3,i) * v1(1) + m1(5,i) * v1(4)
                            +m1(3,i) * v1(0) + m1(1,i) * v1(3) + m1(4,i) * v1(5));
        result(4,i) = 0.5 * (m1(3,i) * v1(5) + m1(1,i) * v1(4) + m1(4,i) * v1(2)
                            +m1(5,i) * v1(3) + m1(4,i) * v1(1) + m1(2,i) * v1(4));
        result(5,i) = 0.5 * (m1(0,i) * v1(5) + m1(3,i) * v1(4) + m1(5,i) * v1(2)
                            +m1(5,i) * v1(0) + m1(4,i) * v1(3) + m1(2,i) * v1(5));
    }
    output = result;
}

void
ManzariDafalias::Trans_SingleDot4T_2(Matrix& output, const Matrix& m1, const Vector& v1) const
// computes singledot product for matrix-vector arguments
// caution: this implementation is specific for contravariant forms
{
    if (v1.Size() != 6)
    opserr << "\n ERROR! ManzariDafalias::SingleDot4_2 requires vector of size(6)!" << endln;
    if ((m1.noCols() != 6) || (m1.noRows() != 6)) 
    opserr << "\n ERROR! ManzariDafalias::SingleDot4_2 requires 6-by-6 matrix " << endln;
    Matrix result(6,6);
    for (int i = 0; i < 6; i++){
        result(0,i) = m1(0,i) * v1(0) + m1(3,i) * v1(3) + m1(5,i) * v1(5);
        result(1,i) = m1(3,i) * v1(3) + m1(1,i) * v1(1) + m1(4,i) * v1(4);
        result(2,i) = m1(5,i) * v1(5) + m1(4,i) * v1(4) + m1(2,i) * v1(2);
        result(3,i) = 0.5 * (m1(0,i) * v1(3) + m1(3,i) * v1(1) + m1(5,i) * v1(4)
                            +m1(3,i) * v1(0) + m1(1,i) * v1(3) + m1(4,i) * v1(5));
        result(4,i) = 0.5 * (m1(3,i) * v1(5) + m1(1,i) * v1(4) + m1(4,i) * v1(2)
                            +m1(5,i) * v1(3) + m1(4,i) * v1(1) + m1(2,i) * v1(4));
        result(5,i) = 0.5 * (m1(0,i) * v1(5) + m1(3,i) * v1(4) + m1(5,i) * v1(2)
                            +m1(5,i) * v1(0) + m1(4,i) * v1(3) + m1(2,i) * v1(5));
    }
    output = result;
}



void 
ManzariDafalias::ToContraviant(Vector& result, const Vector& v1) const
{
    if (v1.Size() != 6)
        opserr << "\n ERROR! ManzariDafalias::ToContraviant requires vector of size(6)!" << endln;
    // aV(i) -> T(i,j) 1 = 11, 2=22, 3=33, 4=12, 5=23, 6=13
    Vector res = v1;
    res(3) *= 0.5;
    res(4) *= 0.5;
    res(5) *= 0.5;
    
    result = res;
}

void 
ManzariDafalias::ToCovariant(Vector& result, const Vector& v1) const
{
    if (v1.Size() != 6)
        opserr << "\n ERROR! ManzariDafalias::ToCovariant requires vector of size(6)!" << endln;
    // aV(i) -> T(i,j) 1 = 11, 2=22, 3=33, 4=12, 5=23, 6=13
    Vector res = v1;
    res(3) *= 2.0;
    res(4) *= 2.0;
    res(5) *= 2.0;
    
    result = res;
}

void 
ManzariDafalias::ToContraviant(Matrix& result, const Matrix& m1) const
{
    if ((m1.noCols() != 6) || (m1.noRows() != 6)) 
        opserr << "\n ERROR! ManzariDafalias::ToContraviant requires 6-by-6 matrix " << endln;
    // aV(i) -> T(i,j) 1 = 11, 2=22, 3=33, 4=12, 5=23, 6=13
    Matrix res = m1;
    for (int ii = 0; ii < 6; ii++)
    {
        res(3,ii) *= 0.5;
        res(4,ii) *= 0.5;
        res(5,ii) *= 0.5;
    }
    
    result = res;
}

void 
ManzariDafalias::ToCovariant(Matrix& result, const Matrix& m1) const
{
    if ((m1.noCols() != 6) || (m1.noRows() != 6)) 
        opserr << "\n ERROR! ManzariDafalias::ToCovariant requires 6-by-6 matrix " << endln;
    // aV(i) -> T(i,j) 1 = 11, 2=22, 3=33, 4=12, 5=23, 6=13
    Matrix res = m1;
    for (int ii = 0; ii < 6; ii++)
    {
        res(3,ii) *= 2.0;
        res(4,ii) *= 2.0;
        res(5,ii) *= 2.0;
    }
    
    result = res;
}

VectorND<6>
ManzariDafalias::GetDevPart(const VectorND<6>& aV) const
{
    auto result = aV;
    const double p = aV(0) + aV(1) + aV(2);
    result(0) -= one3 * p;
    result(1) -= one3 * p;
    result(2) -= one3 * p;
    return result;
}

VectorND<6>
ManzariDafalias::SingleDot(const VectorND<6>& v1, const VectorND<6>& v2) const
{
    VectorND<6> result;
    result(0) = v1(0)*v2(0) + v1(3)*v2(3) + v1(5)*v2(5);
    result(1) = v1(3)*v2(3) + v1(1)*v2(1) + v1(4)*v2(4);
    result(2) = v1(5)*v2(5) + v1(4)*v2(4) + v1(2)*v2(2);
    result(3) = 0.5*(v1(0)*v2(3) + v1(3)*v2(0) + v1(3)*v2(1) + v1(1)*v2(3) + v1(5)*v2(4) + v1(4)*v2(5));
    result(4) = 0.5*(v1(3)*v2(5) + v1(5)*v2(3) + v1(1)*v2(4) + v1(4)*v2(1) + v1(4)*v2(2) + v1(2)*v2(4));
    result(5) = 0.5*(v1(0)*v2(5) + v1(5)*v2(0) + v1(3)*v2(4) + v1(4)*v2(3) + v1(5)*v2(2) + v1(2)*v2(5));
    return result;
}

MatrixND<6,6>
ManzariDafalias::Dyadic2_2(const VectorND<6>& v1, const VectorND<6>& v2) const
{
    MatrixND<6,6> result{};
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            result(i,j) = v1(i) * v2(j);
    return result;
}

VectorND<6>
ManzariDafalias::DoubleDot4_2(const MatrixND<6,6>& m1, const VectorND<6>& v1) const
{
    VectorND<6> result{};
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            result(j) += m1(j,i) * v1(i);
    return result;
}

VectorND<6>
ManzariDafalias::DoubleDot2_4(const VectorND<6>& v1, const MatrixND<6,6>& m1) const
{
    VectorND<6> result{};
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            result(i) += m1(j,i) * v1(j);
    return result;
}



MatrixND<6,6>
ManzariDafalias::SingleDot2_4(const VectorND<6>& v1, const MatrixND<6,6>& m1) const
{
    MatrixND<6,6> result{};
    for (int i = 0; i < 6; ++i) {
        result(0,i) = m1(0,i) * v1(0) + m1(3,i) * v1(3) + m1(5,i) * v1(5);
        result(1,i) = m1(3,i) * v1(3) + m1(1,i) * v1(1) + m1(4,i) * v1(4);
        result(2,i) = m1(5,i) * v1(5) + m1(4,i) * v1(4) + m1(2,i) * v1(2);
        result(3,i) = 0.5 * (m1(0,i) * v1(3) + m1(3,i) * v1(1) + m1(5,i) * v1(4)
                            +m1(3,i) * v1(0) + m1(1,i) * v1(3) + m1(4,i) * v1(5));
        result(4,i) = 0.5 * (m1(3,i) * v1(5) + m1(1,i) * v1(4) + m1(4,i) * v1(2)
                            +m1(5,i) * v1(3) + m1(4,i) * v1(1) + m1(2,i) * v1(4));
        result(5,i) = 0.5 * (m1(0,i) * v1(5) + m1(3,i) * v1(4) + m1(5,i) * v1(2)
                            +m1(5,i) * v1(0) + m1(4,i) * v1(3) + m1(2,i) * v1(5));
    }
    return result;
}

MatrixND<6,6>
ManzariDafalias::Trans_SingleDot4T_2(const MatrixND<6,6>& m1, const VectorND<6>& v1) const
{
    return SingleDot2_4(v1, m1);
}


VectorND<6>
ManzariDafalias::ToContraviant(const VectorND<6>& v1) const
{
    auto result = v1;
    result(3) *= 0.5;
    result(4) *= 0.5;
    result(5) *= 0.5;
    return result;
}

VectorND<6>
ManzariDafalias::ToCovariant(const VectorND<6>& v1) const
{
    auto result = v1;
    result(3) *= 2.0;
    result(4) *= 2.0;
    result(5) *= 2.0;
    return result;
}

MatrixND<6,6>
ManzariDafalias::ToContraviant(const MatrixND<6,6>& m1) const
{
    MatrixND<6,6> result = m1;
    for (int i = 0; i < 6; ++i) {
        result(3,i) *= 0.5;
        result(4,i) *= 0.5;
        result(5,i) *= 0.5;
    }
    return result;
}

MatrixND<6,6>
ManzariDafalias::ToCovariant(const MatrixND<6,6>& m1) const
{
    MatrixND<6,6> result = m1;
    for (int i = 0; i < 6; ++i) {
        result(3,i) *= 2.0;
        result(4,i) *= 2.0;
        result(5,i) *= 2.0;
    }
    return result;
}

// send back the strain
const Vector& 
ManzariDafalias::getEStrain() 
{
    opserr << "ManzariDafalias::getEStrain - base class function called. This is an error\n ";
    return mEpsilonE; 
} 

const Vector& 
ManzariDafalias::getPStrain() 
{
    opserr << "ManzariDafalias::getPStrain - base class function called. This is an error\n ";
    static Vector result(6);
    result = mEpsilon - mEpsilonE;
    return result; 
} 


void 
ManzariDafalias::Print(OPS_Stream &s, int flag )
{
    if (flag == OPS_PRINT_PRINTMODEL_JSON) {
        s << OPS_PRINT_JSON_MATE_INDENT << "{";
        s << "\"name\": " << this->getTag() << ", ";
        s << "\"type\": \"" << this->getType() << "\", ";
        s << "\"G0\": " << m_G0 << ", ";
        s << "\"nu\": " << m_nu << ", ";
        s << "\"e_init\": " << m_e_init << ", ";
        s << "\"Mc\": " << m_Mc << ", ";
        s << "\"c\": " << m_c << ", ";
        s << "\"lambda_c\": " << m_lambda_c << ", ";
        s << "\"e0\": " << m_e0 << ", ";
        s << "\"ksi\": " << m_ksi;
        s << "}";
        return;
    }
    else {
        s << "ManzariDafalias Material, tag: " << this->getTag() << endln;
        s << "Type: " << this->getType() << endln;
    }
}
