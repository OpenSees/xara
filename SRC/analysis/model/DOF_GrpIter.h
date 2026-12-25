//===----------------------------------------------------------------------===//
//
//                                   xara
//                             https://xara.dev
//
//===----------------------------------------------------------------------===//
//
// Copyright (c) 2026, OpenSees/Xara Developers
// All rights reserved.  No warranty, explicit or implicit, is provided.
//
// SPDX-License-Identifier: BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//
// Description: This file contains the class definition for DOF_GrpIter.
// DOF_GrpIter is an abstract base class. A DOF_GrpIter is an iter 
// for returning the DOF_Groups of an object of class AnalysisModel. 
// DOF_GrpIters must be written for each subclass of AnalysisModel.
//
#pragma once
class DOF_Group;
class TaggedObjectStorage;
class TaggedObjectIter;
