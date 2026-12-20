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
// This source code is licensed under the BSD 2-Clause License.
// See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//
#include <Node.h>
#include <Domain.h>
#include <Logging.h>
#include <Parsing.h>
#include <CrdTransf.h>
#include <Vector3D.h>
#include <Matrix3D.h>
#include <optional>
#include <ModelRegistry.h>

namespace Xara::Parsing {

using OpenSees::Matrix3D;

int
CheckFrameAxes(Domain& domain,
                int iNode, int jNode,
                CrdTransf& transform)
{
  Node* ni = domain.getNode(iNode);
  Node* nj = domain.getNode(jNode);
  if (ni == nullptr || nj == nullptr) {
    opserr << OpenSees::PromptValueError << "nodes not found with tags "
           << iNode << " and " << jNode
           << OpenSees::SignalMessageEnd;
  }

  if (transform.initialize(ni, nj) != 0) {
    if (transform.getInitialLength() <= 0.0) {
      opserr << OpenSees::PromptModelError 
            << "element has zero or negative initial length "
            << transform.getInitialLength()
            << "; check for duplicate nodes"
            << OpenSees::SignalMessageEnd;
    }
    else {
      opserr << OpenSees::PromptModelError 
            << "transformation with tag " << transform.getTag()
            << " could not be initialized with nodes "
            << iNode << " and " << jNode
            << "; check orientation"
            << OpenSees::SignalMessageEnd;
    }
    return TCL_ERROR;
  }
  return TCL_OK;
}

int
ReadLinkAxes(Tcl_Interp *interp, ArgSize argc, TCL_Char ** const argv, 
              int ndm, const Vector3D& dx, Matrix3D& R)
{
  //
  // written: cmp
  //
  const Vector3D Ex{1.0, 0.0, 0.0},
                 Ey{0.0, 1.0, 0.0},
                 Ez{0.0, 0.0, 1.0};

  std::optional<Vector3D> e_x;
  std::optional<Vector3D> e_y;
  std::optional<Vector3D> e_z;
  enum class VectorSource {User, Global, Nodes, None} 
    x_source = VectorSource::None;

  const double length = dx.norm();


  Vector3D v1, v2;
  int n_orient = 0;
  for (int i=0; i<argc; ++i) {
    if (strcmp(argv[i], "-orient") == 0) {

      for (int k=0; k<3; ++k) {
        if (i + 1 >= argc) {
          opserr << OpenSees::PromptValueError
                  << "insufficient arguments after -orient\n";
          return TCL_ERROR;
        }
        if (ReadFloat(interp, argv[++i], &v1(k)) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                  << "invalid -orient vector component\n";
          return TCL_ERROR;
        }
      }
      n_orient++;
      if (i +3 < argc) {
        for (int k=0; k<3; ++k) {
          if (ReadFloat(interp, argv[++i], &v2[k]) != TCL_OK) {
            if (k == 0) {
              break;
            }
            else {
              // If we got some components but then failed, treat as error
              opserr << OpenSees::PromptValueError
                      << "invalid -orient y component\n";
              return TCL_ERROR;
            }
          }
          if (k == 2) {
            // Successfully read 3 values for second vector
            n_orient++;
            break;
          }
        }
      }
    }
    else if (strcmp(argv[i], "-x") == 0) {
      Vector3D v;
      for (int k=0; k<3; ++k) {
        if (i + 1 >= argc) {
          opserr << OpenSees::PromptValueError
                  << "insufficient arguments after -x\n";
          return TCL_ERROR;
        }
        if (ReadFloat(interp, argv[++i], &v[k]) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                  << "invalid -x component\n";
          return TCL_ERROR;
        }
      }
      e_x = v;
    }
    else if (strcmp(argv[i], "-y") == 0) {
      Vector3D v;
      for (int k=0; k<3; ++k) {
        if (i + 1 >= argc) {
          opserr << OpenSees::PromptValueError
                  << "insufficient arguments after -y\n";
          return TCL_ERROR;
        }
        if (ReadFloat(interp, argv[++i], &v[k]) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                  << "invalid -y component\n";
          return TCL_ERROR;
        }
      }
      e_y = v;
    }

    // else if (strcmp(argv[i], "-angle") == 0) {
    //   if (i + 1 >= argc || ReadFloat(interp, argv[++i], &angle.emplace()) != TCL_OK) {
    //     opserr << OpenSees::PromptValueError
    //             << "invalid angle\n";
    //     return TCL_ERROR;
    //   }
    // }
  }


  if (length > 1e-12) {
    if (n_orient == 2 || e_x.has_value()) {
      opserr << OpenSees::PromptValueError
              << "x orientation not allowed for non zero-length link\n";
    }
    e_x = dx;
    x_source = VectorSource::Nodes;
  }
  else {
    // zero-length; ex required
    if (!e_x.has_value()) {
      if (n_orient > 0) {
        e_x = v1;
        x_source = VectorSource::User;
      } else {
        e_x = Ex;
        x_source = VectorSource::Global;
        // opserr << OpenSees::PromptValueError
        //         << "x orientation required for zero-length link\n";
        // return TCL_ERROR;
      }
    }
  }
  e_x = (*e_x)/e_x->norm();

  // e_y
  if (!e_y.has_value()) {
    if (n_orient == 2)
      e_y = v2;
    else if (ndm == 1)
      e_y = Ey;
    else  if (ndm == 2) {
      // if (length > 1e-12)
      // e_y = Vector3D{-(*e_x)[1], (*e_x)[0], 0.0};
      e_y = Ez.cross(*e_x);
      // else
      //   e_y = Ey;
    }
    else if (ndm == 3) {
      if (x_source == VectorSource::Global) {
        e_y = Ey;
      }
      // else if (x_source == VectorSource::Nodes) {
      //   // For nodal dx, use global vertical as secondary if not colinear
      //   Vector3D globalY{0.0, 1.0, 0.0};
      //   if (std::abs(e_x->dot(globalY)) < 0.99)
      //     e_y = globalY;
      //   else
      //     e_y = Vector3D{1.0, 0.0, 0.0};
      // }
      // else {
      //   opserr << OpenSees::PromptValueError
      //           << "y orientation required for 3D link\n";
      //   return TCL_ERROR;
      // }
      else {
        opserr << OpenSees::PromptValueError
                << "y orientation required for 3D link\n";
        return TCL_ERROR;
      }
    }
  }

  e_y = (*e_y)/e_y->norm();
  e_z = e_x->cross(*e_y);
  e_y = e_z->cross(*e_x);

  //
  // Validate
  //
  if (e_z->norm() < 1e-12) {
    opserr << OpenSees::PromptValueError
            << "invalid orientation, x and y are parallel\n";
    return TCL_ERROR;
  }
  if (e_x->dot(*e_y) > 1e-12) {
    opserr << OpenSees::PromptValueError
            << "invalid orientation, ex and ey are not orthogonal\n";
    return TCL_ERROR;
  }
  if (e_x->dot(*e_z) > 1e-12) {
    opserr << OpenSees::PromptValueError
            << "invalid orientation, ex and ez are not orthogonal\n";
    return TCL_ERROR;
  }
  if (e_y->dot(*e_z) > 1e-12) {
    opserr << OpenSees::PromptValueError
            << "invalid orientation, ey and ez are not orthogonal\n";
    return TCL_ERROR;
  }

  for (int i=0; i<3; ++i) {
    R(0,i) = (*e_x)[i];
    R(1,i) = (*e_y)[i];
    R(2,i) = (*e_z)[i];
  }
  return TCL_OK;
}


int
ReadLinkAxes(Tcl_Interp *interp, 
              ArgSize argc, TCL_Char ** const argv, 
              int ndm,
              ModelRegistry& registry,
              const std::array<int, 2>& nodes, 
              Matrix3D& R)
{
  Vector3D dx{};
  Domain& domain = *registry.getDomain();
  Node *ndI = domain.getNode(nodes[0]);
  Node *ndJ = domain.getNode(nodes[1]);
  if (ndI == nullptr || ndJ == nullptr) {
    opserr << OpenSees::PromptValueError << "invalid node tag(s)\n";
    return TCL_ERROR;
  }
  const Vector &end1 = ndI->getCrds();
  const Vector &end2 = ndJ->getCrds();
  for (int i=0; i<ndm; ++i)
    dx(i) = end2(i) - end1(i);
  
  return ReadLinkAxes(interp, argc, argv, ndm, dx, R);
}

}