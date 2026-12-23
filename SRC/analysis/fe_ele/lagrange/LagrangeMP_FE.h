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
////===--------------------------------------------------------------===//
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
// Written: fmk 
// Created: 02/99
// Revision: A
//
// Description: This file contains the class definition for LagrangeMP_FE.
// LagrangeMP_FE is a subclass of FE_Element which handles MP_Constraints
// using the Lagrange method.
//
// What: "@(#) LagrangeMP_FE.h, revA"
//
#ifndef LagrangeMP_FE_h
#define LagrangeMP_FE_h

#include <FE_Element.h>
#include <ID.h>
#include <Matrix.h>
#include <Vector.h>

class Element;
class Integrator;
class AnalysisModel;
class Domain;
class MP_Constraint;
class Node;
class DOF_Group;

class LagrangeMP_FE: public FE_Element
{
  public:
    LagrangeMP_FE(int tag, Domain &theDomain, MP_Constraint &theMP, 
		  DOF_Group &theDofGrp, double alpha = 1.0);
    const char *getClassName() const override {return "LagrangeMP_FE";}

    // public methods
    int  setID(AnalysisModel&) final;
    const ID &getID() const final {return myID;}
    const Matrix &getTangent(Integrator *) final;
    void zeroTangent() final {tang.Zero();}
    void addKtToTang(double fact = 1.0) final;
    void addKiToTang(double fact = 1.0) final {addKtToTang(fact);}

    const Vector &getResidual(Integrator *) final;
    void zeroResidual() final {resid.Zero();}
    void addRtoResidual(double fact = 1.0) final;
    void addRIncInertiaToResidual(double fact) final {addRtoResidual(fact);}

    const Vector &getTangForce(const Vector &x, double fact = 1.0) final;
    const Vector &getK_Force(const Vector &x, double fact = 1.0) final;
    const Vector &getKi_Force(const Vector &x, double fact = 1.0) final {return getK_Force(x, fact);}
    void addK_Force(const Vector &x, double fact = 1.0) final;
    const Vector &getC_Force(const Vector &, double = 1.0) final {resid.Zero(); return resid;}
    const Vector &getM_Force(const Vector &, double = 1.0) final {resid.Zero(); return resid;}

  private:
    void gather(const Vector &x);
    void addConstraintForce(const Vector &local, double fact);

    ID myID;
    double alpha;
    
    MP_Constraint *theMP;
    Node *theConstrainedNode;
    Node *theRetainedNode;    

    DOF_Group *theDofGroup;
    Matrix tang;
    Vector resid;
    Vector localResponse;
};

#endif


