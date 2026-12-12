//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
//
// Copyright (c) 2025, Claudio M. Perez
// All rights reserved.  No warranty, explicit or implicit, is provided.
//
// This source code is licensed under the BSD 2-Clause License.
// See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//
// Description: This file contains the implementation of the commands used
// to add zero length elements to the model.
//
// Written: fmk
// Created: 01/00
//
#include <array>
#include <vector>
#include <stdlib.h>
#include <string.h>
#include <Parsing.h>
#include <Logging.h>

#include <ZeroLength.h>
#include <ZeroLengthND.h>
#include <ZeroLengthSection.h>
#include <ZeroLengthContact2D.h>
#include <ZeroLengthRocking.h>
#include <ZeroLengthContact3D.h>
#include <ModelRegistry.h>
#include <ID.h>
#include <Node.h>
#include <Vector.h>
#include <Domain.h>
#include <UniaxialMaterial.h>
#include <NDMaterial.h>
#include <FrameSection.h>
#include <SectionForceDeformation.h>
#include <Matrix3D.h>
#include <Vector3D.h>

#include <element/utilities.h>
using namespace OpenSees;
using namespace Xara::Parsing;


int
TclCommand_addZeroLength(ClientData clientData, Tcl_Interp *interp, ArgSize argc,
                              TCL_Char ** const argv)
{
  ModelRegistry* builder = (ModelRegistry*)clientData;
  Domain* domain = builder->getDomain();

  // Syntax:
  // element ZeroLength eleTag? iNode? jNode? 
  //          -mat matID1? ... -dir dirMat1? .. 
  //          <-orient x1? x2? x3? y1? y2? y3?>

  // the spatial dimension of the problem
  const int ndm = builder->getNDM();

  //
  // first scan the command line to obtain eleID, iNode, jNode, material ID's
  // and their directions, and the orientation of ele xPrime and yPrime not
  // along the global x and y axis
  //

  int eleTag;
  std::array<int, 2> nodes;

  // a quick check on number of args
  if (argc < 9) {
    opserr << "WARNING too few arguments "
           << "\n";
    return TCL_ERROR;
  }

  // get the ele tag
  if (Tcl_GetInt(interp, argv[2], &eleTag) != TCL_OK) {
    opserr << "WARNING invalied eleTag " << argv[2]
           << "\n";
    return TCL_ERROR;
  }

  // get the two end nodes
  int argi = 3;
  int nen = 2;
  if (ReadNodeList<2>(interp,argc,argv, nodes,nen,argi) != TCL_OK)
    return TCL_ERROR;

  Matrix3D T{};

  if (ReadLinkAxes(interp, argc-argi, argv+argi, ndm, *builder,nodes, T) != TCL_OK)
    return TCL_ERROR;

  std::vector<int> mat_tags;
  std::vector<int> dof_tags;
  std::vector<int> dmp_tags;

  // finally check the command line to see if user specified orientation
  int doRayleighDamping = 0;

  while (argi < argc) {
    if (strcmp(argv[argi], "-doRayleigh") == 0) {
      doRayleighDamping = 1;
      argi++;
      if (argi < argc)
        if ((Tcl_GetInt(interp, argv[argi], &doRayleighDamping) == TCL_OK))
          argi++;
    }
    else if ((strcmp(argv[argi], "-dir") == 0) || 
             (strcmp(argv[argi], "-dof") == 0)) {
      argi++;
      while (argi < argc && argv[argi][0] != '-') {
        int dofID;
        if (Tcl_GetInt(interp, argv[argi], &dofID) != TCL_OK) {
          break;
        }
        dof_tags.push_back(dofID);
        argi++;
      }
    }
    else if ((strcmp(argv[argi], "-mat") == 0) || 
             (strcmp(argv[argi], "-mats") == 0)) {
      argi++;
      while (argi < argc && argv[argi][0] != '-') {
        int matID;
        if (Tcl_GetInt(interp, argv[argi], &matID) != TCL_OK) {
          break;
        }
        mat_tags.push_back(matID);
        argi++;
      }
    }
    else if (strcmp(argv[argi], "-dampMats") == 0) {
      doRayleighDamping = 2;
      argi++;
      while (argi < argc && argv[argi][0] != '-') {
        int matID;
        if (Tcl_GetInt(interp, argv[argi], &matID) != TCL_OK) {
          break;
        }
        dmp_tags.push_back(matID);
        argi++;
      }

    } else
      argi++;
  }

  if (dof_tags.size() == 0) {
    opserr << OpenSees::PromptValueError 
           << "no directions specified for element " << eleTag
           << "\n";
    return TCL_ERROR;
  }
  if (mat_tags.size() == 0) {
    opserr << OpenSees::PromptValueError 
           << "no materials specified for element " << eleTag
           << "\n";
    return TCL_ERROR;
  }
  if (dof_tags.size() != mat_tags.size()) {
    opserr << OpenSees::PromptValueError 
           << "number of materials, directions and damping materials do not match\n";
    return TCL_ERROR;
  }
  if (doRayleighDamping == 2 && dmp_tags.size() != mat_tags.size()) {
    opserr << OpenSees::PromptValueError 
           << "number of materials, directions and damping materials do not match\n";
    return TCL_ERROR;
  }

  //
  // Get the material pointers from the model builder
  //
  int numMat = mat_tags.size();
  UniaxialMaterial **theMats = new UniaxialMaterial *[numMat];
  UniaxialMaterial **theDampMats = new UniaxialMaterial *[numMat];
  ID theDirns(numMat);
  for (int i=0; i<numMat; ++i) {
    UniaxialMaterial *theMat = builder->getTypedObject<UniaxialMaterial>(mat_tags[i]);
    if (theMat == nullptr) {
      delete[] theMats;
      delete[] theDampMats;
      return TCL_ERROR;
    }
    theMats[i] = theMat;

    if (doRayleighDamping == 2) {
      UniaxialMaterial *theDampMat = builder->getTypedObject<UniaxialMaterial>(dmp_tags[i]);
      if (theDampMat == nullptr) {
        delete[] theMats;
        delete[] theDampMats;
        return TCL_ERROR;
      }
      theDampMats[i] = theDampMat;
    }

    theDirns(i) = dof_tags[i] - 1;
  }

  //
  // now we create the element and add it to the domain
  //

  Element *theEle = nullptr;

  if (doRayleighDamping != 2)
    theEle = new ZeroLength(eleTag, ndm, nodes[0], nodes[1],
                            T,
                            numMat, theMats,
                            theDirns, doRayleighDamping);
  else
    theEle = new ZeroLength(eleTag, ndm, nodes[0], nodes[1], 
                            T,
                            numMat, theMats,
                            theDampMats, theDirns, doRayleighDamping);


  if (domain->addElement(theEle) == false) {
    delete[] theMats;
    return TCL_ERROR;
  }

  // return the memory we stole and return OK
  delete[] theMats;
  delete[] theDampMats;
  return TCL_OK;
}

int
TclCommand_addZeroLengthSection(ClientData clientData, Tcl_Interp *interp,
                                     int argc, TCL_Char ** const argv)
{

  ModelRegistry* builder = (ModelRegistry*)clientData;
  Domain* domain = builder->getDomain();
  int ndm = builder->getNDM(); // the spatial dimension of the problem

  //
  // first scan the command line to obtain eleID, iNode, jNode, material ID's
  // and their directions, and the orientation of ele xPrime and yPrime not
  // along the global x and y axis
  //

  int eleTag;
  std::array<int, 2> nodes{};

  // a quick check on number of args
  if (argc < 6) {
    opserr << "WARNING too few arguments "
           << "want - element zeroLengthSection eleTag? iNode? jNode? "
           << "secTag? "
           << "<-orient x1? x2? x3? y1? y2? y3?>\n";
    return TCL_ERROR;
  }

  // get the ele tag
  if (Tcl_GetInt(interp, argv[2], &eleTag) != TCL_OK) {
    opserr << "WARNING invalied eleTag " << argv[2]
           << "\n";
    return TCL_ERROR;
  }

  // get the two end nodes
  if (Tcl_GetInt(interp, argv[3], &nodes[0]) != TCL_OK) {
    opserr << "WARNING invalied iNode " << argv[3]
           << "\n";
    return TCL_ERROR;
  }

  if (Tcl_GetInt(interp, argv[4], &nodes[1]) != TCL_OK) {
    opserr << "WARNING invalid jNode " << argv[4]
           << "\n";
    return TCL_ERROR;
  }

  int argi = 5;
  Matrix3D T{};
  {    
    if (ReadLinkAxes(interp,argc-argi,argv+argi,ndm,*builder, nodes, T) != TCL_OK)
      return TCL_ERROR;
  }


  int secTag;
  bool gotSection = false;
  // try as positional argument
  if (Tcl_GetInt(interp, argv[argi], &secTag) == TCL_OK) {
    gotSection = true;
  }
  argi++;

  int doRayleighDamping = 1;

  // finally check the command line to see if user specified orientation
  while (argi < argc) {
    if (strcmp(argv[argi], "-doRayleigh") == 0) {
      doRayleighDamping = 1;
      argi++;
      if (argi < argc)
        if ((Tcl_GetInt(interp, argv[argi], &doRayleighDamping) == TCL_OK))
          argi++;
    }
    else if (strcmp(argv[argi], "-section") == 0) {
      argi++;
      if (argi >= argc) {
        opserr << OpenSees::PromptValueError 
               << "no section tag specified after -section flag "
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (Tcl_GetInt(interp, argv[argi], &secTag) != TCL_OK) {
        opserr << OpenSees::PromptValueError 
               << "invalid section tag " << argv[argi]
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      gotSection = true;
      argi++;
    }
    else
      argi++;
  }

  //
  // Parsing complete
  //
  if (!gotSection) {
    opserr << OpenSees::PromptValueError 
           << "no section tag specified for element " << eleTag
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }
  FrameSection *theSection = builder->getTypedObject<FrameSection>(secTag);
  if (theSection == nullptr)
    return TCL_ERROR;

  Element *theEle = new ZeroLengthSection(eleTag, ndm, nodes[0], nodes[1], T,
                                          *theSection, doRayleighDamping);

  if (domain->addElement(theEle) == false)
    return TCL_ERROR;

  return TCL_OK;
}

//
// add by Gang Wang for Contact Element
// Tcl parse of zeroLengthContact2D command
//
// Command:
//
// element zeroLengthContact2D $tag $secondaryNd $primaryNd $Kn $Kt $fs
// $ContactDirction
//
//
int
TclCommand_addZeroLengthContact2D(ClientData clientData, Tcl_Interp *interp,
                                       int argc, TCL_Char ** const argv)
{
  ModelRegistry* builder = (ModelRegistry*)clientData;
  Domain* domain = builder->getDomain();

  //
  // first scan the command line to obtain eleID, SecondaryNode, PrimaryNode,
  //
  int eleTag, iNode, jNode;


  // a quick check on number of args
  if (argc < 11) {
    opserr << "WARNING too few arguments "
           << "want - element ZeroLengthContact2D eleTag? iNode? jNode? Kn? "
              "Kt? fs? -normal Nx? Ny?";
    return TCL_ERROR;
  }

  // get the ele tag
  if (Tcl_GetInt(interp, argv[2], &eleTag) != TCL_OK) {
    opserr << "WARNING invalied eleTag " << argv[2]
           << "\n";
    return TCL_ERROR;
  }

  // get the two end nodes
  if (Tcl_GetInt(interp, argv[3], &iNode) != TCL_OK) {
    opserr << "WARNING invalied iNode " << argv[3] << "\n";

    return TCL_ERROR;
  }

  if (Tcl_GetInt(interp, argv[4], &jNode) != TCL_OK) {
    opserr << "WARNING invalid jNode " << argv[4] << "\n";
    return TCL_ERROR;
  }

  double Kn, Kt, fs;

  // read the material properties
  if (Tcl_GetDouble(interp, argv[5], &Kn) != TCL_OK) {
    opserr << "WARNING invalid Kn " << argv[5] << "\n";
    return TCL_ERROR;
  }

  if (Tcl_GetDouble(interp, argv[6], &Kt) != TCL_OK) {
    opserr << "WARNING invalid Kt " << argv[6] << "\n";
    return TCL_ERROR;
  }

  if (Tcl_GetDouble(interp, argv[7], &fs) != TCL_OK) {
    opserr << "WARNING invalid fs " << argv[7] << "\n";
    return TCL_ERROR;
  }

  // changed to specify any contact normal direction
  if (strcmp(argv[8], "-normal") != 0) {
    opserr << "ZeroLengthContact2D:: expecting "
           << "- element ZeroLengthContact2D eleTag? iNode? jNode? Kn? Kt? fs? "
              "-normal Nx? Ny? \n";
    return TCL_ERROR;
  }

  Vector NormalDir(2);

  int argi = 9;

  double value;
  // read the NormalDir values
  for (int i = 0; i < 2; i++) {
    if (Tcl_GetDouble(interp, argv[argi], &value) != TCL_OK) {
      opserr << "ZeroLengthContact2D:: invalid -normal value for ele " << eleTag
             << "- element ZeroLengthContact2D eleTag? iNode? jNode? Kn? Kt? "
                "fs? -normal Nx? Ny? \n";

      return TCL_ERROR;
    } else {
      argi++;
      NormalDir(i) = value;
    }
  }

  //
  // now we create the element and add it to the domain
  //

  Element *theEle;

  theEle = new ZeroLengthContact2D(eleTag, iNode, jNode, Kn, Kt, fs, NormalDir);

  if (theEle == 0) {
    return TCL_ERROR;
  }

  if (domain->addElement(theEle) == false) {
    return TCL_ERROR;
  }

  // return the memory we stole and return OK
  return TCL_OK;
}

// add by Gang Wang for Contact Element
// Tcl parse of zeroLengthContact3D command

// Command:
//
// element zeroLengthContact3D $tag $secondaryNd $primaryNd $Kn $Kt $fs $c
// $ContactDir
//
//

int
TclCommand_addZeroLengthContact3D(ClientData clientData, Tcl_Interp *interp,
                                  ArgSize argc, TCL_Char ** const argv)
{
  ModelRegistry* builder = (ModelRegistry*)clientData;
  Domain* domain = builder->getDomain();

  //
  // first scan the command line to obtain eleID, SecondaryNode, PrimaryNode,

  int eleTag, iNode, jNode;

  // a quick check on number of args
  if (argc < 10) {
    opserr << "ZeroLengthContact3D::WARNING too few arguments "
           << "want - element ZeroLengthContact3D eleTag? iNode? jNode? Kn? "
              "Kt? fs? c? dir?";
    return TCL_ERROR;
  }

  // get the ele tag
  if (Tcl_GetInt(interp, argv[2], &eleTag) != TCL_OK) {
    opserr << "ZeroLengthContact3D::WARNING invalied eleTag " << argv[2]
           << "\n";
    return TCL_ERROR;
  }

  // get the two end nodes
  if (Tcl_GetInt(interp, argv[3], &iNode) != TCL_OK) {
    opserr << "ZeroLengthContact3D::WARNING invalied iNode " << argv[3] << "\n";

    return TCL_ERROR;
  }

  if (Tcl_GetInt(interp, argv[4], &jNode) != TCL_OK) {
    opserr << "ZeroLengthContact3D::WARNING invalid jNode " << argv[4] << "\n";
    return TCL_ERROR;
  }

  double Kn, Kt, fs, c;

  // read the material properties
  if (Tcl_GetDouble(interp, argv[5], &Kn) != TCL_OK) {
    opserr << "ZeroLengthContact3D::WARNING invalid Kn " << argv[5] << "\n";
    return TCL_ERROR;
  }

  if (Tcl_GetDouble(interp, argv[6], &Kt) != TCL_OK) {
    opserr << "ZeroLengthContact3D::WARNING invalid Kt " << argv[6] << "\n";
    return TCL_ERROR;
  }

  if (Tcl_GetDouble(interp, argv[7], &fs) != TCL_OK) {
    opserr << "ZeroLengthContact3D::WARNING invalid fs " << argv[7] << "\n";
    return TCL_ERROR;
  }

  if (Tcl_GetDouble(interp, argv[8], &c) != TCL_OK) {
    opserr << "ZeroLengthContact3D::WARNING invalid c " << argv[8] << "\n";
    return TCL_ERROR;
  }

  int dir;

  if (Tcl_GetInt(interp, argv[9], &dir) != TCL_OK) {
    opserr << "ZeroLengthContact3D::WARNING invalid direction " << argv[9]
           << "\n";
    return TCL_ERROR;
  }

  //
  // now we create the element and add it to the domain
  //

  Element *theEle;

  double originX, originY;
  originX = 0;
  originY = 0;

  if (dir == 0) {
    if (argc == 12) {
      if (Tcl_GetDouble(interp, argv[10], &originX) != TCL_OK) {
        opserr << "ZeroLengthContact3D::WARNING invalid originX " << argv[9]
               << "\n";
        return TCL_ERROR;
      }
      if (Tcl_GetDouble(interp, argv[11], &originY) != TCL_OK) {
        opserr << "ZeroLengthContact3D::WARNING invalid originY " << argv[10]
               << "\n";
        return TCL_ERROR;
      }
    }
  }

  theEle = new ZeroLengthContact3D(eleTag, iNode, jNode, dir, Kn, Kt, fs, c,
                                   originX, originY);


  if (domain->addElement(theEle) == false) {
    return TCL_ERROR;
  }

  // return the memory we stole and return OK
  return TCL_OK;
}

int
TclCommand_addZeroLengthND(ClientData clientData, Tcl_Interp *interp, int argc,
                            TCL_Char ** const argv)
{
  ModelRegistry* builder = (ModelRegistry*)clientData;
  Domain* domain = builder->getDomain();
  int ndm = builder->getNDM(); // the spatial dimension of the problem

  //
  // first scan the command line to obtain eleID, iNode, jNode, material ID's
  // and their directions, and the orientation of ele xPrime and yPrime not
  // along the global x and y axis
  //

  int eleTag, iNode, jNode;

  // a quick check on number of args
  if (argc < 6) {
    opserr << "WARNING too few arguments %s %s %s\n"
           << "want - element zeroLengthND eleTag? iNode? jNode? "
           << "NDTag? <1DTag?>"
           << "<-orient x1? x2? x3? y1? y2? y3?>\n";
    return TCL_ERROR;
  }

  // get the ele tag
  if (Tcl_GetInt(interp, argv[2], &eleTag) != TCL_OK) {
    opserr << "WARNING invalied eleTag " << argv[2]
           << " - element zeroLengthND eleTag? iNode? jNode? NDTag? <1DTag?> "
              "<-orient x1? x2? x3? y1? y2? y3?>\n";

    return TCL_ERROR;
  }

  // get the two end nodes
  if (Tcl_GetInt(interp, argv[3], &iNode) != TCL_OK) {
    opserr << "WARNING invalied iNode " << argv[3]
           << "- element zeroLengthND eleTag? iNode? jNode? "
           << "NDTag? <1DTag?>"
           << "<-orient x1? x2? x3? y1? y2? y3?>\n";
    return TCL_ERROR;
  }

  if (Tcl_GetInt(interp, argv[4], &jNode) != TCL_OK) {
    opserr << "WARNING invalid jNode " << argv[4]
           << "- element zeroLengthND eleTag? iNode? jNode? "
           << "NDTag? <1DTag?> <-orient x1? x2? x3? y1? y2? y3?>\n";
    return TCL_ERROR;
  }

  int NDTag;

  if (Tcl_GetInt(interp, argv[5], &NDTag) != TCL_OK) {
    opserr << "WARNING invalid NDTag "
           << argv[5]
           << "\n";

    return TCL_ERROR;
  }

  UniaxialMaterial *the1DMat = 0;

  int argi = 6;

  if (argc > 6 && strcmp(argv[6], "-orient") != 0) {

    int uniTag;

    if (Tcl_GetInt(interp, argv[6], &uniTag) != TCL_OK) {
      opserr << "WARNING invalid NDTag " << argv[5]
             << "- element zeroLengthND eleTag? iNode? jNode? "
             << "NDTag? <1DTag?> <-orient x1? x2? x3? y1? y2? y3?>\n";
      return TCL_ERROR;
    }

    the1DMat = builder->getTypedObject<UniaxialMaterial>(uniTag);

    if (the1DMat == nullptr)
      opserr << "WARNING UniaxialMaterial " << uniTag
             << " not found in model, proceeding without\n";

    argi = 7;
  }

  // create the vectors for the element orientation
  Vector x(3);
  x(0) = 1.0;
  x(1) = 0.0;
  x(2) = 0.0;
  Vector y(3);
  y(0) = 0.0;
  y(1) = 1.0;
  y(2) = 0.0;

  // finally check the command line to see if user specified orientation
  if (argi < argc) {
    if (strcmp(argv[argi], "-orient") == 0) {
      if (argc < (argi + 7)) {
        opserr << "WARNING not enough parameters after -orient flag for ele "
               << eleTag << "- element zeroLengthND eleTag? iNode? jNode? "
               << "NDTag? <1DTag?> <-orient x1? x2? x3? y1? y2? y3?>\n";
        return TCL_ERROR;
      } else {
        argi++;
        double value;
        // read the x values
        for (int i = 0; i < 3; i++) {
          if (Tcl_GetDouble(interp, argv[argi], &value) != TCL_OK) {
            opserr << "WARNING invalid -orient value for ele  " << eleTag
                   << argv[argi]
                   << "- element zeroLengthND eleTag? iNode? jNode? "
                   << "NDTag? <1DTag?> <-orient x1? x2? x3? y1? y2? y3?>\n";

            return TCL_ERROR;
          } else {
            argi++;
            x(i) = value;
          }
        }
        // read the y values
        for (int j = 0; j < 3; j++) {
          if (Tcl_GetDouble(interp, argv[argi], &value) != TCL_OK) {
            opserr << "WARNING invalid -orient value for ele  " << eleTag << " "
                   << argv[argi]
                   << "- element zeroLengthND eleTag? iNode? jNode? "
                   << "NDTag? <1DTag?> <-orient x1? x2? x3? y1? y2? y3?>\n";
            return TCL_ERROR;
          } else {
            argi++;
            y(j) = value;
          }
        }
      }
    }
  }

  //
  // now we create the element and add it to the domain
  //

  NDMaterial *theNDMat = builder->getTypedObject<NDMaterial>(NDTag); // OPS_getNDMaterial(NDTag);
  if (theNDMat == nullptr)
    return TCL_ERROR;


  Element *theEle = nullptr;

  if (the1DMat == nullptr)
    theEle = new ZeroLengthND(eleTag, ndm, iNode, jNode, x, y, *theNDMat);
  else
    theEle =
        new ZeroLengthND(eleTag, ndm, iNode, jNode, x, y, *theNDMat, *the1DMat);

  if (theEle == 0)
    return TCL_ERROR;

  if (domain->addElement(theEle) == false)
    return TCL_ERROR;

  return TCL_OK;
}

int
TclCommand_addZeroLengthRocking(ClientData clientData, Tcl_Interp *interp,
                                     int argc, TCL_Char ** const argv)
{
  ModelRegistry* builder = (ModelRegistry*)clientData;
  Domain* domain = builder->getDomain();
  int ndm = builder->getNDM(); // the spatial dimension of the problem

  //
  // first scan the command line to obtain eleID, iNode, jNode, and the
  // orientation of ele xPrime and yPrime not along the global x and y axis
  //

  int eleTag, iNode, jNode;

  // a quick check on number of args
  if (argc < 9) {
    opserr << "WARNING too few arguments "
           << "want - element ZeroLengthRocking eleTag? iNode? jNode? "
           << "kr? radius? theta0? kappa? <-orient x1? x2? x3? y1? y2? y3?>\n";

    return TCL_ERROR;
  }

  // get the ele tag
  if (Tcl_GetInt(interp, argv[2], &eleTag) != TCL_OK) {
    opserr << "WARNING invalied eleTag " << argv[2]
           << "- element ZeroLengthRocking eleTag? iNode? jNode? "
           << "kr? radius? theta0? kappa? <-orient x1? x2? x3? y1? y2? y3?>\n";
    return TCL_ERROR;
  }

  // get the two end nodes
  if (Tcl_GetInt(interp, argv[3], &iNode) != TCL_OK) {
    opserr << "WARNING invalied iNode " << argv[3]
           << "- element ZeroLengthRocking eleTag? iNode? jNode? "
           << "kr? radius? theta0? kappa? <-orient x1? x2? x3? y1? y2? y3?>\n";

    return TCL_ERROR;
  }

  if (Tcl_GetInt(interp, argv[4], &jNode) != TCL_OK) {
    opserr << "WARNING invalid jNode " << argv[4]
           << "- element ZeroLengthRocking eleTag? iNode? jNode? "
           << "kr? radius? theta0? kappa? <-orient x1? x2? x3? y1? y2? y3?>\n";
    return TCL_ERROR;
  }

  // look for rocking required inputs
  double kr = 0;
  double R = 0;
  double theta = 0;
  double kap = 1.0e12;

  // rotational stiffness
  if (Tcl_GetDouble(interp, argv[5], &kr) != TCL_OK) {
    opserr << "WARNING invalid kr " << argv[5]
           << "- element ZeroLengthRocking eleTag? iNode? jNode? "
           << "kr? radius? theta0? kappa? <-orient x1? x2? x3? y1? y2? y3?>\n";
    return TCL_ERROR;
  }

  // rocking radius
  if (Tcl_GetDouble(interp, argv[6], &R) != TCL_OK) {
    opserr << "WARNING invalid radius " << argv[6]
           << "- element ZeroLengthRocking eleTag? iNode? jNode? "
           << "kr? radius? theta0? kappa? <-orient x1? x2? x3? y1? y2? y3?>\n";
    return TCL_ERROR;
  }

  // theta0
  if (Tcl_GetDouble(interp, argv[7], &theta) != TCL_OK) {
    opserr << "WARNING invalid theta0 " << argv[7]
           << "- element ZeroLengthRocking eleTag? iNode? jNode? "
           << "kr? radius? theta0? kappa? <-orient x1? x2? x3? y1? y2? y3?>\n";
    return TCL_ERROR;
  }

  // kappa
  if (Tcl_GetDouble(interp, argv[8], &kap) != TCL_OK) {
    opserr << "WARNING invalid kappa " << argv[8]
           << "- element ZeroLengthRocking eleTag? iNode? jNode? "
           << "kr? radius? theta0? kappa? <-orient x1? x2? x3? y1? y2? y3?>\n";
    return TCL_ERROR;
  }

  // create the vectors for the element orientation
  Vector x(3);
  x(0) = 1.0;
  x(1) = 0.0;
  x(2) = 0.0;
  Vector y(3);
  y(0) = 0.0;
  y(1) = 1.0;
  y(2) = 0.0;
  double xi = 1.0e-8;
  double dTol = 1.0e-7;
  double vTol = 1.0e-7;
  int argi = 9;

  while (argi < argc) {
    if (strcmp(argv[argi], "-orient") == 0) {
      if (argc < (argi + 7)) {
        opserr
            << "WARNING not enough parameters after -orient flag for ele "
            << eleTag << "- element ZeroLengthRocking eleTag? iNode? jNode? "
            << "kr? radius? theta0? kappa? <-orient x1? x2? x3? y1? y2? y3?>\n";
        return TCL_ERROR;

      } else {
        argi++;
        double value;
        // read the x values
        for (int i = 0; i < 3; i++) {
          if (Tcl_GetDouble(interp, argv[argi], &value) != TCL_OK) {
            opserr << "WARNING invalid -orient value for ele  " << eleTag
                   << argv[i] << "- element ZeroLength eleTag? iNode? jNode? "
                   << "kr? radius? theta0? kappa? <-orient x1? x2? x3? y1? y2? "
                      "y3?>\n";
            return TCL_ERROR;
          } else {
            argi++;
            x(i) = value;
          }
        }
        // read the y values
        for (int j = 0; j < 3; j++) {
          if (Tcl_GetDouble(interp, argv[argi], &value) != TCL_OK) {
            opserr << "WARNING invalid -orient value for ele  " << eleTag
                   << argv[argi]
                   << "- element ZeroLength eleTag? iNode? jNode? "
                   << "kr? radius? theta0? kappa? <-orient x1? x2? x3? y1? y2? "
                      "y3?>\n";
            return TCL_ERROR;
          } else {
            argi++;
            y(j) = value;
          }
        }
      }

    } else if (strcmp(argv[argi], "-xi") == 0) {
      if (argc < (argi + 2)) {
        opserr << "WARNING not enough parameters after -xi flag for ele "
               << eleTag << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      } else {
        argi++;
        if (Tcl_GetDouble(interp, argv[argi], &xi) != TCL_OK) {
          opserr << "WARNING invalid -xi value for ele  " << eleTag << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        } else
          argi++;
      }

    } else if (strcmp(argv[argi], "-dTol") == 0) {
      if (argc < (argi + 2)) {
        opserr << "WARNING not enough parameters after -dTol flag for ele "
               << eleTag << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      } else {
        argi++;
        if (Tcl_GetDouble(interp, argv[argi], &dTol) != TCL_OK) {
          opserr << "WARNING invalid -dTol value for ele  " << eleTag << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        } else
          argi++;
      }

    } else if (strcmp(argv[argi], "-vTol") == 0) {
      if (argc < (argi + 2)) {
        opserr << "WARNING not enough parameters after -vTol flag for ele "
               << eleTag << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      } else {
        argi++;
        if (Tcl_GetDouble(interp, argv[argi], &vTol) != TCL_OK) {
          opserr << "WARNING invalid -vTol value for ele  " << eleTag << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        } else
          argi++;
      }

    } else
      argi++;
  }

  //
  // now we create the element and add it to the domain
  //
  Element *theEle;
  theEle = new ZeroLengthRocking(eleTag, ndm, iNode, jNode, x, y, kr, R, theta,
                                 kap, xi, dTol, vTol);
  if (theEle == 0)
    return TCL_ERROR;

  if (domain->addElement(theEle) == false)
    return TCL_ERROR;

  return TCL_OK;
}

//
// Description: This file contains the function to parse input
// for TwoNodeLink elements.
//
// Written: Andreas Schellenberg (andreas.schellenberg@gmail.com)
// Created: 08/08
// Revision: A
//
#include <string.h>
#include <cassert>
#include <Node.h>
#include <Domain.h>
#include <Logging.h>
#include <Parsing.h>
#include <ArgumentTracker.h>
#include <ID.h>
#include <Vector.h>
#include <UniaxialMaterial.h>
#include <FrameSection.h>
#include <ModelRegistry.h>
#include <VectorND.h>


#include <TwoNodeLink.h>
#include <TwoNodeLinkSection.h>

using namespace Xara;


int
TclCommand_addTwoNodeLink(ClientData clientData, Tcl_Interp *interp,
                          ArgSize argc, TCL_Char ** const argv)
{
  assert(clientData != nullptr);
  ModelRegistry *builder = (ModelRegistry*)clientData;

  // element TwoNodeLink eleTag iNode jNode -mat {m1 ...}|m1 m2 ...
  //                             -dir {d1 ...}|d1 d2 ...
  //   <-orient <x1 x2 x3> <y1 x2 y3> | -orient <x1 x2 x3> (NDM=1,2)
  //   | -orient <y1 y2 y3> (NDM=3 with x from nodes)>
  //   <-pDelta Mratios> <-shearDist sDratios> <-doRayleigh> <-mass m>


  const int ndm = builder->getNDM();

  if (argc < 8) {
    opserr << OpenSees::PromptValueError
           << "insufficient arguments for element " << argv[1] << "\n";
    return TCL_ERROR;
  }

  int tag;
  if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
    opserr << OpenSees::PromptValueError << "invalid element tag " << argv[2] << "\n";
    return TCL_ERROR;
  }

  int argi = 3;
  int nen = 2;
  std::array<int, 2> nodes;
  
  if (ReadNodeList<2>(interp,argc,argv, nodes,nen,argi) != TCL_OK)
    return TCL_ERROR;


  //
  // Orientation
  //
  Matrix3D T{};
  {
    if (ReadLinkAxes(interp,argc-argi,argv+argi, ndm, *builder, nodes, T) != TCL_OK)
      return TCL_ERROR;
  }

  std::vector<UniaxialMaterial*> mats;
  std::vector<int> dirs_vec;
  Vector Mratio;
  Vector sDistI;
  int doRayleigh = 0;
  double mass = 0.0;

  //
  // Keyword loop
  //
  while (argi < argc) {
    if (strcmp(argv[argi], "-mat") == 0) {
      if (argi + 1 >= argc) {
        opserr << OpenSees::PromptValueError
               << "-mat requires arguments\n";
        return TCL_ERROR;
      }
      // Back-compat detection:
      // If argv[argi+2] exists and is an int, treat as unpacked sequence starting at argi+1.
      // Otherwise treat argv[argi+1] as a Tcl list.
      bool unpacked = false;
      if (argi + 2 < argc) {
        int tmp;
        if (Tcl_GetInt(interp, argv[argi+2], &tmp) == TCL_OK)
          unpacked = true;
      }

      if (unpacked) {
        int j = argi + 1;
        int mt;
        while (j < argc && Tcl_GetInt(interp, argv[j], &mt) == TCL_OK) {
          UniaxialMaterial *umat = builder->getTypedObject<UniaxialMaterial>(mt);
          if (umat == nullptr) {
            return TCL_ERROR;
          }
          mats.push_back(umat);
          j++;
        }
        if (mats.empty()) {
          opserr << OpenSees::PromptValueError
                 << "no materials provided after -mat\n";
          return TCL_ERROR;
        }
        argi = j; // advance past all parsed ints
      }
      else {
        int list_argc;
        TCL_Char **list_argv;
        if (Tcl_SplitList(interp, argv[argi+1], &list_argc, &list_argv) != TCL_OK || list_argc < 1) {
          opserr << OpenSees::PromptValueError << "invalid material list after -mat\n";
          return TCL_ERROR;
        }
        for (int i=0; i<list_argc; ++i) {
          int mt;
          if (Tcl_GetInt(interp, list_argv[i], &mt) != TCL_OK) {
            opserr << OpenSees::PromptValueError << "invalid material tag "
                   << list_argv[i]
                   << "\n";
            Tcl_Free((char*)list_argv);
            return TCL_ERROR;
          }
          UniaxialMaterial *umat = builder->getTypedObject<UniaxialMaterial>(mt);
          if (umat == nullptr) {
            Tcl_Free((char*)list_argv);
            return TCL_ERROR;
          }
          mats.push_back(umat);
        }
        Tcl_Free((char*)list_argv);
        argi += 2; // "-mat" + list token
      }
    }

    else if (strcmp(argv[argi], "-dir") == 0 || strcmp(argv[argi], "-dof") == 0) {
      if (argi + 1 >= argc) {
        opserr << OpenSees::PromptValueError
               << "-dir requires arguments\n";
        return TCL_ERROR;
      }
      bool unpacked = false;
      if (argi + 2 < argc) {
        int tmp;
        if (Tcl_GetInt(interp, argv[argi+2], &tmp) == TCL_OK)
          unpacked = true;
      }

      if (unpacked) {
        int j = argi + 1;
        int d;
        while (j < argc && Tcl_GetInt(interp, argv[j], &d) == TCL_OK) {
          dirs_vec.push_back(d);
          j++;
        }
        if (dirs_vec.empty()) {
          opserr << OpenSees::PromptValueError
                 << "no directions provided after -dir\n";
          return TCL_ERROR;
        }
        argi = j; // advance past all parsed ints
      } else {
        int list_argc;
        TCL_Char **list_argv;
        if (Tcl_SplitList(interp, argv[argi+1], &list_argc, &list_argv) != TCL_OK || list_argc < 1) {
          opserr << OpenSees::PromptValueError
                 << "invalid direction list after -dir\n";
          return TCL_ERROR;
        }
        for (int i=0; i<list_argc; ++i) {
          int d;
          if (Tcl_GetInt(interp, list_argv[i], &d) != TCL_OK) {
            opserr << OpenSees::PromptValueError
                   << "invalid direction " << list_argv[i] << "\n";
            Tcl_Free((char*)list_argv);
            return TCL_ERROR;
          }
          dirs_vec.push_back(d);
        }
        Tcl_Free((char*)list_argv);
        argi += 2; // "-dir" + list token
      }
    }

    else if (strcmp(argv[argi], "-pDelta") == 0) {
      argi++;
      Mratio.resize(4); Mratio.Zero();
      if (ndm == 2) {
        if (argi + 2 > argc) {
          opserr << OpenSees::PromptValueError << "insufficient data for -pDelta\n";
          return TCL_ERROR;
        }
        for (int k=2; k<4; ++k) {
          if (ReadFloat(interp, argv[argi++], &Mratio(k)) != TCL_OK) {
            opserr << OpenSees::PromptValueError << "invalid -pDelta value\n";
            return TCL_ERROR;
          }
        }
      } else {
        if (argi + 4 > argc) {
          opserr << OpenSees::PromptValueError << "insufficient data for -pDelta\n";
          return TCL_ERROR;
        }
        for (int k=0; k<4; ++k) {
          if (ReadFloat(interp, argv[argi++], &Mratio(k)) != TCL_OK) {
            opserr << OpenSees::PromptValueError << "invalid -pDelta value\n";
            return TCL_ERROR;
          }
        }
      }
    }

    else if (strcmp(argv[argi], "-shearDist") == 0) {
      argi++;
      sDistI.resize(2); sDistI(0)=0.0; sDistI(1)=0.5;
      if (ndm == 2) {
        if (argi + 1 > argc) {
          opserr << OpenSees::PromptValueError << "insufficient data for -shearDist\n";
          return TCL_ERROR;
        }
        if (ReadFloat(interp, argv[argi++], &sDistI(0)) != TCL_OK) {
          opserr << OpenSees::PromptValueError << "invalid -shearDist value\n";
          return TCL_ERROR;
        }
      } else {
        if (argi + 2 > argc) {
          opserr << OpenSees::PromptValueError << "insufficient data for -shearDist\n";
          return TCL_ERROR;
        }
        if (ReadFloat(interp, argv[argi++], &sDistI(0)) != TCL_OK ||
            ReadFloat(interp, argv[argi++], &sDistI(1)) != TCL_OK) {
          opserr << OpenSees::PromptValueError << "invalid -shearDist value\n";
          return TCL_ERROR;
        }
      }
    }

    else if (strcmp(argv[argi], "-doRayleigh") == 0) {
      argi++;
      doRayleigh = 1;
    }

    else if (strcmp(argv[argi], "-mass") == 0) {
      argi++;
      if (argi >= argc) {
        opserr << OpenSees::PromptValueError << "insufficient mass value\n";
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[argi++], &mass) != TCL_OK) {
        opserr << OpenSees::PromptValueError << "invalid -mass value\n";
        return TCL_ERROR;
      }
    }

    else {
      argi++;
      // opserr << OpenSees::PromptParseError << "unexpected option " << argv[argi] << "\n";
      // return TCL_ERROR;
    }
  }

  //
  // Validate -mat / -dir
  //
  if (mats.empty()) {
    opserr << OpenSees::PromptValueError << "no materials provided\n";
    return TCL_ERROR;
  }
  if (dirs_vec.size() != mats.size()) {
    opserr << OpenSees::PromptValueError
           << "wrong number of directions, expected " 
           << static_cast<int>(mats.size())
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  ID dirs((int)mats.size());
  for (int i=0; i<(int)mats.size(); ++i)
    dirs(i) = dirs_vec[i] - 1; // 1-based to 0-based

  //
  // Create and add element
  //
  Element *theEle = new TwoNodeLink(tag, ndm, 
                                    nodes[0], nodes[1],
                                    dirs, &mats[0],
                                    T,
                                    Mratio, sDistI,
                                    doRayleigh, mass);

  if (!builder->getDomain()->addElement(theEle)) {
    opserr << OpenSees::PromptValueError
           << "could not add element to the domain\n";
    delete theEle;
    return TCL_ERROR;
  }

  return TCL_OK;
}


int
TclCommand_addTwoNodeLinkSection(ClientData clientData, Tcl_Interp *interp,
                                  ArgSize argc, TCL_Char ** const argv)
{
  assert(clientData != nullptr);
  ModelRegistry *builder = (ModelRegistry*)clientData;

  // Usage:
  // element TwoNodeLinkSection eleTag iNode jNode secTag
  //   <-orient <x1 x2 x3> <y1 y2 y3> | -orient <x1 x2 x3> (NDM=1,2)
  //   | -orient <y1 y2 y3> (NDM=3 with x from nodes)>
  //   <-pDelta Mratios> <-shearDist sDratios> <-doRayleigh> <-mass m>

  const int ndm = builder->getNDM();

  if (argc < 6) {
    opserr << OpenSees::PromptValueError
           << "insufficient arguments for element " << argv[1] << "\n";
    return TCL_ERROR;
  }

  int tag, iNode, jNode, secTag;
  if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
    opserr << OpenSees::PromptValueError << "invalid element tag " << argv[2] << "\n";
    return TCL_ERROR;
  }
  if (Tcl_GetInt(interp, argv[3], &iNode) != TCL_OK) {
    opserr << OpenSees::PromptValueError << "invalid iNode " << argv[3] << "\n";
    return TCL_ERROR;
  }
  if (Tcl_GetInt(interp, argv[4], &jNode) != TCL_OK) {
    opserr << OpenSees::PromptValueError << "invalid jNode " << argv[4] << "\n";
    return TCL_ERROR;
  }
  if (Tcl_GetInt(interp, argv[5], &secTag) != TCL_OK) {
    opserr << OpenSees::PromptValueError 
           << "invalid section tag " << argv[5] 
           << OpenSees::SignalMessageEnd;
    return TCL_ERROR;
  }

  // Fetch section
  SectionForceDeformation *theSection =
      builder->getTypedObject<FrameSection>(secTag);
  if (theSection == nullptr) {
    opserr << OpenSees::PromptValueError
           << "no SectionForceDeformation with tag " << secTag 
           << "\n";
    return TCL_ERROR;
  }

  // Default orientation: x = end2 - end1; y = (0,1,0)
  Matrix3D T{};
  {
    Domain *theDomain = builder->getDomain();
    Node *ndI = theDomain->getNode(iNode);
    Node *ndJ = theDomain->getNode(jNode);
    if (ndI == nullptr || ndJ == nullptr) {
      opserr << OpenSees::PromptValueError << "invalid node tag(s)\n";
      return TCL_ERROR;
    }
    const Vector &end1 = ndI->getCrds();
    const Vector &end2 = ndJ->getCrds();
    Vector3D dx{};
    for (int i=0; i<ndm; ++i)
      dx(i) = end2(i) - end1(i);
    if (ReadLinkAxes(interp, argc-6, argv+6, ndm, dx, T) != TCL_OK)
      return TCL_ERROR;
  }

  //
  // Options
  //
  Vector Mratio;   // will be resized on demand
  Vector sDistI;   // will be resized on demand
  int doRayleigh = 0;
  double mass = 0.0;

  // Parse keyword options
  int i = 6;
  while (i < argc) {
    if (strcmp(argv[i], "-pDelta") == 0) {
      i++;
      Mratio.resize(4); Mratio.Zero();
      if (ndm == 2) {
        // Read 2 values into the last two entries (matches your pointer offset logic)
        if (i + 2 > argc) {
          opserr << OpenSees::PromptValueError << "insufficient data for -pDelta\n";
          return TCL_ERROR;
        }
        for (int k=2; k<4; ++k) {
          if (ReadFloat(interp, argv[i++], &Mratio(k)) != TCL_OK) {
            opserr << OpenSees::PromptValueError << "invalid -pDelta value\n";
            return TCL_ERROR;
          }
        }
      } else {
        if (i + 4 > argc) {
          opserr << OpenSees::PromptValueError << "insufficient data for -pDelta\n";
          return TCL_ERROR;
        }
        for (int k=0; k<4; ++k) {
          if (ReadFloat(interp, argv[i++], &Mratio(k)) != TCL_OK) {
            opserr << OpenSees::PromptValueError << "invalid -pDelta value\n";
            return TCL_ERROR;
          }
        }
      }
    }

    else if (strcmp(argv[i], "-shearDist") == 0) {
      i++;
      sDistI.resize(2); sDistI(0) = 0.0; sDistI(1) = 0.5; // default for 2D path matches your code
      if (ndm == 2) {
        if (i + 1 > argc) {
          opserr << OpenSees::PromptValueError 
                 << "insufficient data for -shearDist"
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        if (ReadFloat(interp, argv[i++], &sDistI(0)) != TCL_OK) {
          opserr << OpenSees::PromptValueError 
                 << "invalid shearDist value"
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        // sDistI(1) stays 0.5 as in your original
      }
      else {
        if (i + 2 > argc) {
          opserr << OpenSees::PromptValueError 
                 << "insufficient data for shearDist"
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
        if (ReadFloat(interp, argv[i++], &sDistI(0)) != TCL_OK ||
            ReadFloat(interp, argv[i++], &sDistI(1)) != TCL_OK) {
          opserr << OpenSees::PromptValueError
                 << "invalid shearDist"
                 << OpenSees::SignalMessageEnd;
          return TCL_ERROR;
        }
      }
    }

    else if (strcmp(argv[i], "-doRayleigh") == 0) {
      i++;
      doRayleigh = 1;
    }

    else if (strcmp(argv[i], "-mass") == 0) {
      i++;
      if (i >= argc) {
        opserr << OpenSees::PromptValueError
               << "insufficient mass values"
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
      if (ReadFloat(interp, argv[i++], &mass) != TCL_OK) {
        opserr << OpenSees::PromptValueError
               << "invalid -mass value"
               << OpenSees::SignalMessageEnd;
        return TCL_ERROR;
      }
    }

    else {
      i++;
      // opserr << OpenSees::PromptParseError
      //        << "unexpected option " << argv[i]
      //        << OpenSees::SignalMessageEnd;
      // return TCL_ERROR;
    }
  }

  // Create element (full signature)
  Element *theEle = new TwoNodeLinkSection(tag, ndm, iNode, jNode,
                                           *theSection, 
                                           T,
                                           Mratio, sDistI,
                                           doRayleigh, mass);

  if (!builder->getDomain()->addElement(theEle)) {
    opserr << OpenSees::PromptValueError
           << "could not add element to the domain"
           << OpenSees::SignalMessageEnd;
    delete theEle;
    return TCL_ERROR;
  }

  return TCL_OK;
}
