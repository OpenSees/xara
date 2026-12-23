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
//===--------------------------------------------------------------===//
//
// Copyright (c) 2026, OpenSees/Xara Developers
//
// Xara modifications are licensed under BSD-2-Clause; see LICENSE.txt.
// Inherited OpenSees material remains subject to its applicable terms.
// The OpenSees COPYRIGHT file referenced above is provided in this
// repository as about/OPENSEES_COPYRIGHT.
//
//===--------------------------------------------------------------===//
//
// Purpose: This file contains the code for implementing the methods
// of the LagrangeMP_FE class interface.
//
// Written: fmk 
// Created: 02/99
// Revision: A
//
#include <LagrangeMP_FE.h>
#include <stdlib.h>

#include <Domain.h>
#include <Node.h>
#include <DOF_Group.h>
#include <Integrator.h>
#include <MP_Constraint.h>

LagrangeMP_FE::LagrangeMP_FE(int tag, Domain &theDomain, MP_Constraint &TheMP,
                             DOF_Group &theGroup, double Alpha)
: FE_Element(tag, 3, TheMP.getConstrainedDOFs().Size() + TheMP.getRetainedDOFs().Size() + theGroup.getNumDOF()),
  myID(TheMP.getConstrainedDOFs().Size() + TheMP.getRetainedDOFs().Size() + theGroup.getNumDOF()),
  alpha(Alpha), theMP(&TheMP),
  theConstrainedNode(0), theRetainedNode(0), theDofGroup(&theGroup),
  tang(myID.Size(), myID.Size()), resid(myID.Size()), localResponse(myID.Size())
{
  theRetainedNode = theDomain.getNode(theMP->getNodeRetained());    
  theConstrainedNode = theDomain.getNode(theMP->getNodeConstrained());

  if (theRetainedNode == 0) {
    opserr << "WARNING LagrangeMP_FE::LagrangeMP_FE()";
    opserr << "- no asscoiated Retained Node\n";
    exit(-1);
  }
  
  if (theConstrainedNode == 0) {
    opserr << "WARNING LagrangeMP_FE::LagrangeMP_FE()";
    opserr << "- no asscoiated Constrained Node\n";
    exit(-1);
  }
  
  // set the myDOF_Groups tags indicating the attached id's of the
  // DOF_Group objects
  DOF_Group *theConstrainedNodesDOFs = theConstrainedNode->getDOF_GroupPtr();
  if (theConstrainedNodesDOFs == 0) {
    opserr << "WARNING LagrangeMP_FE::LagrangeMP_FE()";
    opserr << " - no DOF_Group with Constrained Node\n";
    exit(-1);        
  }    

  DOF_Group *theRetainedNodesDOFs = theRetainedNode->getDOF_GroupPtr();
  if (theRetainedNodesDOFs == 0) {
    opserr << "WARNING LagrangeMP_FE::LagrangeMP_FE()";
    opserr << " - no DOF_Group with Retained Node\n";
    exit(-1);        
  }            


  myDOF_Groups(0) = theConstrainedNodesDOFs->getTag();
  myDOF_Groups(1) = theRetainedNodesDOFs->getTag();
  myDOF_Groups(2) = theDofGroup->getTag();
}


// void setID(int index, int value);
//        Method to set the correMPonding index of the ID to value.
int
LagrangeMP_FE::setID(AnalysisModel& theModel)
{
  int result = 0;

  // first determine the IDs in myID for those DOFs marked
  // as constrained DOFs, this is obtained from the DOF_Group
  // associated with the constrained node
  if (theConstrainedNode == nullptr) {
    opserr << "WARNING LagrangeMP_FE::setID()";
    opserr << "- no asscoiated Constrained Node\n";
    return -1;
  }
  DOF_Group *theConstrainedNodesDOFs = theConstrainedNode->getDOF_GroupPtr();
  if (theConstrainedNodesDOFs == 0) {
    opserr << "WARNING LagrangeMP_FE::setID(void)";
    opserr << " - no DOF_Group with Constrained Node\n";
    return -2;
  }    

  const ID &constrainedDOFs = theMP->getConstrainedDOFs();
  const ID &theConstrainedNodesID = theConstrainedNodesDOFs->getID();    
  
  int size1 = constrainedDOFs.Size();
  for (int i=0; i<size1; i++) {
    int constrained = constrainedDOFs(i);
    if (constrained < 0 || 
      constrained >= theConstrainedNode->getNumberDOF()) {
      
      opserr << "WARNING LagrangeMP_FE::setID(void) - unknown DOF ";
      opserr << constrained << " at Node\n";
      myID(i) = -1; // modify so nothing will be added to equations
      result = -3;
    }            
    else {
      if (constrained >= theConstrainedNodesID.Size()) {
        opserr << "WARNING LagrangeMP_FE::setID(void) - ";
        opserr << " Nodes DOF_Group too small\n";
        myID(i) = -1; // modify so nothing will be added to equations
        result = -4;
      }
      else
        myID(i) = theConstrainedNodesID(constrained);
    }
  }

  // now determine the IDs for the retained dof's
  if (theRetainedNode == nullptr) {
    opserr << "WARNING LagrangeMP_FE::setID(void)";
    opserr << "- no asscoiated Retained Node\n";
    return -1;
  }
  DOF_Group *theRetainedNodesDOFs = theRetainedNode->getDOF_GroupPtr();
  if (theRetainedNodesDOFs == nullptr) {
    opserr << "WARNING LagrangeMP_FE::setID()";
    opserr << " - no DOF_Group with Retained Node\n";
    return -2;
  }    
  
  const ID &RetainedDOFs = theMP->getRetainedDOFs();
  const ID &theRetainedNodesID = theRetainedNodesDOFs->getID();    

  int size2 = RetainedDOFs.Size();
  for (int j=0; j<size2; j++) {
    int retained = RetainedDOFs(j);
    if (retained < 0 || retained >= theRetainedNode->getNumberDOF()) {
      opserr << "WARNING LagrangeMP_FE::setID() - unknown DOF ";
      opserr << retained << " at Node\n";
      myID(j+size1) = -1; // modify so nothing will be added
      result = -3;
    }
    else {
      if (retained >= theRetainedNodesID.Size()) {
        opserr << "WARNING LagrangeMP_FE::setID(void) - ";
        opserr << " Nodes DOF_Group too small\n";
        myID(j+size1) = -1; // modify so nothing will be added 
        result = -4;
      }
      else
        myID(j+size1) = theRetainedNodesID(retained);
    }
  }

  // finally set the ID corresponding to the ID's at the LagrangeDOF_Group
  const ID &theGroupsID = theDofGroup->getID();
  int size3 = theGroupsID.Size();
  for (int k=0; k<size3; k++) 
    myID(k+size1+size2) = theGroupsID(k);
  
  
  return result;
}



const Matrix &
LagrangeMP_FE::getTangent(Integrator *theIntegrator)
{
  if (theIntegrator != nullptr)
    theIntegrator->formEleTangent(this);
  return tang;
}

void
LagrangeMP_FE::addKtToTang(double fact)
{
  if (fact == 0.0)
    return;

  // Equation order is [u_c, u_r, lambda], with constraint -u_c + C u_r = 0.
  const Matrix &C = theMP->getConstraint();
  const int nc = C.noRows();
  const int firstLambda = nc + C.noCols();
  const double scale = fact * alpha;

  for (int i = 0; i < nc; ++i) {
    tang(firstLambda + i, i) -= scale;
    tang(i, firstLambda + i) -= scale;
  }
  tang.Assemble(C, firstLambda, nc, scale);
  tang.AssembleTranspose(C, nc, firstLambda, scale);
}

const Vector &
LagrangeMP_FE::getResidual(Integrator *theIntegrator)
{
  if (theIntegrator != nullptr)
    theIntegrator->formEleResidual(this);
  return resid;
}

void
LagrangeMP_FE::addRtoResidual(double fact)
{
  if (fact == 0.0)
    return;

  const ID &constrained = theMP->getConstrainedDOFs();
  const ID &retained = theMP->getRetainedDOFs();
  const Vector &uc = theConstrainedNode->getTrialDisp();
  const Vector &ur = theRetainedNode->getTrialDisp();
  const Vector &uc0 = theMP->getConstrainedDOFsInitialDisplacement();
  const Vector &ur0 = theMP->getRetainedDOFsInitialDisplacement();
  const Vector &lambda = theDofGroup->getTrialDisp();
  for (int i = 0; i < constrained.Size(); ++i) {
    const int dof = constrained(i);
    if (dof < 0 || dof >= uc.Size()) {
      opserr << "LagrangeMP_FE::addRtoResidual() - invalid constrained DOF\n";
      return;
    }
    localResponse(i) = uc(dof);
  }
  for (int j = 0; j < retained.Size(); ++j) {
    const int dof = retained(j);
    if (dof < 0 || dof >= ur.Size()) {
      opserr << "LagrangeMP_FE::addRtoResidual() - invalid retained DOF\n";
      return;
    }
    localResponse(constrained.Size() + j) = ur(dof);
  }
  localResponse.Assemble(uc0, 0, -1.0);
  localResponse.Assemble(ur0, constrained.Size(), -1.0);
  for (int i = 0; i < lambda.Size(); ++i)
    localResponse(constrained.Size() + retained.Size() + i) = lambda(i);

  addConstraintForce(localResponse, -fact);
}

void
LagrangeMP_FE::addConstraintForce(const Vector &local, double fact)
{
  // Apply the physical coupling independently of the integrator's tangent.
  const Matrix &C = theMP->getConstraint();
  const int nc = C.noRows();
  const int nr = C.noCols();
  const int firstLambda = nc + nr;
  const double scale = fact * alpha;
  for (int i = 0; i < nc; ++i) {
    const double lambda = local(firstLambda + i);
    double gap = -local(i);
    resid(i) -= scale * lambda;
    for (int j = 0; j < nr; ++j) {
      gap += C(i, j) * local(nc + j);
      resid(nc + j) += scale * C(i, j) * lambda;
    }
    resid(firstLambda + i) += scale * gap;
  }
}

void
LagrangeMP_FE::gather(const Vector &x)
{
  for (int i = 0; i < myID.Size(); ++i) {
    const int eq = myID(i);
    localResponse(i) = (eq >= 0 && eq < x.Size()) ? x(eq) : 0.0;
  }
}

const Vector &
LagrangeMP_FE::getTangForce(const Vector &x, double fact)
{
  gather(x);
  resid.addMatrixVector(0.0, tang, localResponse, fact);
  return resid;
}

const Vector &
LagrangeMP_FE::getK_Force(const Vector &x, double fact)
{
  resid.Zero();
  addK_Force(x, fact);
  return resid;
}

void
LagrangeMP_FE::addK_Force(const Vector &x, double fact)
{
  if (fact != 0.0) {
    gather(x);
    addConstraintForce(localResponse, fact);
  }
}
