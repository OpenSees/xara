//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
//
// Copyright (c) 2025, OpenSees/Xara Developers
// All rights reserved.  No warranty, explicit or implicit, is provided.
//
// This source code is licensed under the BSD 2-Clause License.
// See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//
#pragma once

// Maximum number of integration points. 
// Large values can noticeably impact compile time.
#ifdef _DEBUG
 #define MAX_NIP 8
#elif defined(XARA_RELEASE)
 #define MAX_NIP 20
#else
 #define MAX_NIP 15
#endif
// #define MAX_NIP 6

#define FRAME_MAX_NEN 5

#include <array>
#include <vector>
#include <Rotations.h>

#include <element/utilities.h>
#include <FrameSection.h>
class Element;
class CrdTransf;
class BeamIntegration;
namespace OpenSees {
  class FrameTransformBuilder;
}

using namespace OpenSees;
struct FrameOptions {
  int mass_flag;
  int use_mass;
  int shear_flag;
  int geom_flag;
  Rotations::Parameters rotation_type;
};


typedef std::array<int, FRAME_MAX_NEN> FrameNodeList;
/*
typedef struct {
  std::array<int,9> nodes;
  int nen;
} FrameNodeList;
*/
// typedef std::vector<int> FrameNodeList;


//
// Factory functions for template elements
//
Element*
CreateMixedFrame(int tag,
                 int ndf,
                 const NodePair& nodes,
                 std::vector<FrameSection*>& sections,
                 BeamIntegration& beamIntegr,
                 FrameTransformBuilder& tb,
                 const FrameOptions& options,
                 double mass, int max_iter, double tol);


Element*
CreateForceFrame(int tag,
                 int ndf,
                 const NodePair& nodes,
                 std::vector<FrameSection*>& sections,
                 BeamIntegration& beamIntegr,
                 FrameTransformBuilder& tb,
                 FrameOptions& options,
                 double mass, int max_iter, double tol);


Element*
CreateExactFrame(int tag,
                 int ndf,
                 unsigned nen,
                 const char* name,
                 const FrameNodeList& nodev,
                 std::vector<FrameSection*>& sections,
                 BeamIntegration& beamIntegr,
                 CrdTransf& theTransf,
                 FrameTransformBuilder& tb,
                 const FrameOptions& options,
                 double mass);
