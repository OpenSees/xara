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
//
// Written: fmk 
// Created: 02/99
// Revision: A
//
// Purpose: This file contains the code for iSPlementing the methods
// of the LagrangeSP_FE class interface.
//
/*
R = -C*U + G
    .R = generalized residual vector
    .C = constraint matrix
    .U = generalized solution vector (displacement, lagrange multipliers)
    .G = imposed displacement values
| Ru |    | 0  A | | u |   | 0 |
|    | = -|      |*|   | + |   |
| Rl |    | A  0 | | l |   | g |
*/

#include <LagrangeSP_FE.h>
#include <stdlib.h>

#include <Domain.h>
#include <Node.h>
#include <DOF_Group.h>
#include <Integrator.h>
#include <SP_Constraint.h>

LagrangeSP_FE::LagrangeSP_FE(int tag, Domain &theDomain, SP_Constraint &TheSP,
			     DOF_Group &theGroup, double Alpha)
: FE_Element(tag, 2,2),
  myID(2),
  alpha(Alpha), tang(2,2), resid(2), theSP(&TheSP), theDofGroup(&theGroup)
{
  theNode = theDomain.getNode(theSP->getNodeTag());    
  if (theNode == 0) {
    opserr << "WARNING LagrangeSP_FE::LagrangeSP_FE()";
    opserr << "- no asscoiated Node\n";
    exit(-1);
  }

  // set the myDOF_Groups tags indicating the attached id's of the
  // DOF_Group objects
  DOF_Group *theNodesDOFs = theNode->getDOF_GroupPtr();
  if (theNodesDOFs == 0) {
    opserr << "WARNING LagrangeSP_FE::LagrangeSP_FE()";
    opserr << " - no DOF_Group with Constrained Node\n";
    exit(-1);	
  }    

  myDOF_Groups(0) = theNodesDOFs->getTag();
  myDOF_Groups(1) = theDofGroup->getTag();
}

// void setID(int index, int value);
//	Method to set the correSPonding index of the ID to value.
int
LagrangeSP_FE::setID(AnalysisModel& theModel)
{
  int result = 0;

  // first determine the IDs in myID for those DOFs marked
  // as constrained DOFs, this is obtained from the DOF_Group
  // associated with the constrained node
  DOF_Group *theNodesDOFs = theNode->getDOF_GroupPtr();
  if (theNodesDOFs == 0) {
    opserr << "WARNING LagrangeSP_FE::setID()";
    opserr << " - no DOF_Group with Constrained Node\n";
    return -1;
  }    

  int restrainedDOF = theSP->getDOF_Number();
  const ID &theNodesID = theNodesDOFs->getID();
  
  if (restrainedDOF < 0 || restrainedDOF >= theNodesID.Size()) {
    opserr << "WARNING LagrangeSP_FE::setID()";
    opserr << " - restrained DOF invalid\n";
    return -2;
  }    	
  
  myID(0) = theNodesID(restrainedDOF);
  myID(1) = (theDofGroup->getID())(0);
  
  return result;
}


const Matrix &
LagrangeSP_FE::getTangent(Integrator *theIntegrator)
{
  if (theIntegrator != nullptr)
    theIntegrator->formEleTangent(this);
  return tang;
}

void
LagrangeSP_FE::addKtToTang(double fact)
{
  tang(0, 1) += fact * alpha;
  tang(1, 0) += fact * alpha;
}

const Vector &
LagrangeSP_FE::getResidual(Integrator *theIntegrator)
{
  if (theIntegrator != nullptr)
    theIntegrator->formEleResidual(this);
  return resid;
}

void
LagrangeSP_FE::addRtoResidual(double fact)
{
  if (fact == 0.0)
    return;

  const int dof = theSP->getDOF_Number();
  const Vector &disp = theNode->getTrialDisp();
  const Vector &lambda = theDofGroup->getTrialDisp();
  if (dof < 0 || dof >= disp.Size() || lambda.Size() != 1) {
    opserr << "LagrangeSP_FE::addRtoResidual() - invalid constraint DOF\n";
    return;
  }

  const double scale = fact * alpha;
  resid(0) -= scale * lambda(0);
  resid(1) += scale * (theSP->getValue() - (disp(dof) - theSP->getInitialValue()));
}

void
LagrangeSP_FE::addCouplingForce(const Vector &x, double coefficient)
{
  const int u = myID(0);
  const int lambda = myID(1);
  if (lambda >= 0 && lambda < x.Size())
    resid(0) += coefficient * x(lambda);
  if (u >= 0 && u < x.Size())
    resid(1) += coefficient * x(u);
}

const Vector &
LagrangeSP_FE::getTangForce(const Vector &x, double fact)
{
  resid.Zero();
  addCouplingForce(x, fact * tang(0, 1));
  return resid;
}

const Vector &
LagrangeSP_FE::getK_Force(const Vector &x, double fact)
{
  resid.Zero();
  addK_Force(x, fact);
  return resid;
}

void
LagrangeSP_FE::addK_Force(const Vector &x, double fact)
{
  addCouplingForce(x, fact * alpha);
}
