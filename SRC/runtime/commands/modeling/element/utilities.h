#pragma once
#include <array>
#include <Parsing.h>
#include <Matrix3D.h>
#include <Vector3D.h>

class Domain;
class CrdTransf;
class BeamIntegration;
class BeamIntegrationRule;


extern BeamIntegration*     GetBeamIntegration(TCL_Char* type, int);
extern BeamIntegrationRule* GetHingeStencil(int argc, TCL_Char ** const argv);

namespace Xara {
typedef std::array<int, 2> NodePair;
};
namespace Xara::Parsing {

using OpenSees::Matrix3D;

int
CheckFrameAxes(Domain& domain,
                int iNode, int jNode, 
                CrdTransf& transform);


int
ReadLinkAxes(Tcl_Interp *interp, 
              ArgSize argc, 
              TCL_Char ** const argv, 
              int ndm, 
              const Vector3D& dx, Matrix3D& R);


int
ReadLinkAxes(Tcl_Interp *interp, 
              ArgSize argc, TCL_Char ** const argv, 
              int ndm,
              ModelRegistry& registry,
              const std::array<int, 2>& nodes, 
              Matrix3D& R);


}
