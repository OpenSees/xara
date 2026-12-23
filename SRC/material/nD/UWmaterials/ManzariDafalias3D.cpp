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
                                                                       
// Created: Pedro Arduino, UW, 11.2011
//
// Description: This file contains the implementation of the ManzariDafalias3D class.

#include "ManzariDafalias3D.h"

#include <elementAPI.h>
void * OPS_ADD_RUNTIME_VPV(OPS_ManzariDafaliasMaterial)
{
  static int numManzariDafaliasMaterials = 0;
  if (numManzariDafaliasMaterials == 0) 
    opslog << "ManzariDafalias nDmaterial - Written: A.Ghofrani, P.Arduino, U.Washington\n";					
	numManzariDafaliasMaterials++;		

  NDMaterial *theMaterial = 0;

  int numArgs = OPS_GetNumRemainingInputArgs();

  if (numArgs < 19) {
    opserr << "Want: nDMaterial ManzariDafalias tag? G0? nu? e_init? Mc? c? lambda_c? e0? ksi?" <<
        " P_atm? m? h0? Ch? nb? A0? nd? z_max? cz? Rho? <IntScheme? TanType? JacoType? TolF? TolR?>" << endln;
    return 0;    
  }
  
  int    tag;
  double dData[18];
  double oData[5];

  oData[0] = 1;          // IntScheme
  oData[1] = 0;          // TanType
  oData[2] = 1;          // JacoType
  oData[3] = 1.0e-7;     // TolF
  oData[4] = 1.0e-7;     // TolR

  int numData = 1;
  if (OPS_GetInt(&numData, &tag) != 0) {
    opserr << "WARNING invalid nDMaterial ManzariDafalias material tag" << endln;
    return 0;
  }

  numData = 18;
  if (OPS_GetDouble(&numData, dData) != 0) {
    opserr << "WARNING invalid material data for nDMaterial ManzariDafalias material  with tag: " << tag << endln;
    return 0;
  }

  numData = numArgs - 19;
  if (numData != 0) {
    if (OPS_GetDouble(&numData, oData) != 0) {
        opserr << "WARNING invalid material data for nDMaterial ManzariDafalias material  with tag: " << tag << endln;
        return 0;
    }
  }

  theMaterial = new ManzariDafalias3D(tag, 
                      dData[0] , dData[1] , dData[2] , dData[3] , dData[4] , dData[5],
                      dData[6] , dData[7] , dData[8] , dData[9] , dData[10], dData[11],
                      dData[12], dData[13], dData[14], dData[15], dData[16], dData[17], 
                      (int)oData[0],(int)oData[1], (int)oData[2], oData[3], oData[4]);

  return theMaterial;
}


Vector ManzariDafalias3D::mEpsilon_M(6);
Vector ManzariDafalias3D::mSigma_M(6);

// full constructor
ManzariDafalias3D::ManzariDafalias3D(int tag, double G0, double nu, double e_init, double Mc, double c, double lambda_c, double e0, double ksi,
	double P_atm, double m, double h0, double ch, double nb, double A0, double nd, double z_max, double cz, double mDen, int integrationScheme, 
	int tangentType, int JacoType, double TolF, double TolR)
:ManzariDafalias(tag, ND_TAG_ManzariDafalias3D, G0, nu, e_init, Mc, c, lambda_c, e0, ksi, P_atm, m, h0, ch, nb, A0, nd, z_max, cz, mDen,
				integrationScheme, tangentType, JacoType, TolF, TolR)
{

}


// null constructor
ManzariDafalias3D::ManzariDafalias3D() 
  : ManzariDafalias(ND_TAG_ManzariDafalias3D)
{  

}

// destructor
ManzariDafalias3D::~ManzariDafalias3D() 
{ 
} 

// make a clone of this material
NDMaterial* 
ManzariDafalias3D::getCopy() 
{ 
    ManzariDafalias3D  *clone;
    clone = new ManzariDafalias3D();
    *clone = *this;
    return clone;
}

// send back type of material
const char* 
ManzariDafalias3D::getType() const 
{
  return "ThreeDimensional";
}

// send back order of strain
int 
ManzariDafalias3D::getOrder() const 
{
  return 6; 
} 

// get the strain and integrate plasticity equations
int 
ManzariDafalias3D::setTrialStrain(const Vector &strain_from_element) 
{
	mEpsilon = -1.0 * strain_from_element; // -1.0 is for geotechnical sign convention
	this->integrate();

	return 0 ;
}

// unused trial strain functions
int 
ManzariDafalias3D::setTrialStrain(const Vector &v, const Vector &r)
{
    return this->setTrialStrain(v);
}

// send back the strain
const Vector& 
ManzariDafalias3D::getStrain() 
{
	mEpsilon_M = -1.0 * mEpsilon;
	return mEpsilon_M; // -1.0 is for geotechnical sign convention
} 

// send back the strain
const Vector& 
ManzariDafalias3D::getEStrain() 
{
	mEpsilon_M = -1.0 * mEpsilonE;
	return mEpsilon_M; // -1.0 is for geotechnical sign convention
} 

const Vector& 
ManzariDafalias3D::getPStrain() 
{
	mEpsilon_M = -1.0 * (mEpsilon - mEpsilonE);
	return mEpsilon_M; // -1.0 is for geotechnical sign convention
} 


// send back the stress 
const Vector& 
ManzariDafalias3D::getStress() 
{
	// this->integrate();
	mSigma_M = -1.0 * mSigma;
 	return mSigma_M; // -1.0 is for geotechnical sign convention
}

const Vector&
ManzariDafalias3D::getStressToRecord()
{
	return getStress();
}

// send back the tangent 
const Matrix& 
ManzariDafalias3D::getTangent() 
{
    if (mTangType == 0)
		return mCe;
	else if (mTangType == 1)
		return mCep;
	else
		return mCep_Consistent;
} 

// send back the tangent 
const Matrix& 
ManzariDafalias3D::getInitialTangent() 
{
  return mCe;
}

//send back the state parameters
const Vector 
ManzariDafalias3D::getState() const
{
	Vector result(26);
	result.Assemble(mEpsilonE,0,1.0);
	result.Assemble(mAlpha,6,1.0);
	result.Assemble(mFabric,12,1.0);
	result.Assemble(mAlpha_in,18,1.0);
	result(24) = mVoidRatio;
	result(25) = mDGamma;

	return result;
}
