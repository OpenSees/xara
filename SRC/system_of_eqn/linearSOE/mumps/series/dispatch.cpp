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
#include <Logging.h>
#include <Parsing.h>
#include <cstring>
#include <mumps/MumpsOptions.h>

#if defined(XARA_USE_PARALLEL_MUMPS)
#  include <MumpsParallelSOE.h>
#  include <MumpsParallelSolver.h>
#else
#  define XARA_HAVE_MUMPS02
#  include <MumpsSOE.h>
#  include <MumpsSolver.h>
#  include <MumpsSequentialSOE02.h>
#  include <MumpsSequentialSOE03.h>
#endif


LinearSOE*
TclDispatch_newMumpsLinearSOE(ClientData clientData, 
                              Tcl_Interp* interp,
                              Tcl_Size argc, 
                              G3_Char ** const argv)
{
  const bool mumps03 = std::strstr(argv[1], "03") != nullptr;
  int matType = mumps03 ? 1 : 0; // 0: unsymmetric,
                                 // 1: symmetric positive definite, 
                                 // 2: symmetric general
  
  MumpsUserOptions options {
    .numbering = MumpsUserOptions::ICNTL7::Automatic,
    .scaling   = MumpsUserOptions::ICNTL8::Automatic,
    .workspace_increase = 20,
    .verbosity = 0
  };

  int argi = 2;
  while (argi < argc) {
    if (ArgMatch(argv[argi], "-ICNTL14") || ArgMatch(argv[argi], "-workspace")) {
      if (argi + 1 >= argc) {
        opserr << OpenSees::PromptValueError << argv[argi] << " requires an argument"
               << OpenSees::SignalMessageEnd;
        return nullptr;
      }
      if (Tcl_GetInt(interp, argv[argi + 1], &options.workspace_increase) != TCL_OK) {
        opserr << OpenSees::PromptValueError << argv[argi] 
               << " requires an integer, got '"
               << argv[argi + 1] << "'" << OpenSees::SignalMessageEnd;
        return nullptr;
      }
      argi += 2;
    }
    else if (ArgMatch(argv[argi], "-ICNTL7") || ArgMatch(argv[argi], "-ordering")) {
      if (argi + 1 >= argc) {
        opserr << OpenSees::PromptValueError << argv[argi] << " requires an argument"
               << OpenSees::SignalMessageEnd;
        return nullptr;
      }
      using Mode = MumpsUserOptions::ICNTL7;
      const char* value = argv[argi + 1];
      int code;
      if (ArgMatch(value, "automatic"))
        options.numbering = Mode::Automatic;
      else if (ArgMatch(value, "amd"))
        options.numbering = Mode::AMD;
      // else if (ArgMatch(value, "user"))
      //   options.numbering = Mode::User;
      else if (ArgMatch(value, "amf"))
        options.numbering = Mode::AMF;
      else if (ArgMatch(value, "scotch"))
        options.numbering = Mode::Scotch;
      else if (ArgMatch(value, "pord"))
        options.numbering = Mode::PORD;
      else if (ArgMatch(value, "metis"))
        options.numbering = Mode::METIS;
      else if (ArgMatch(value, "qamd"))
        options.numbering = Mode::QAMD;
      else if (Tcl_GetInt(nullptr, value, &code) == TCL_OK && code >=0 && code != 1)
        options.numbering = static_cast<Mode>(code);
      else {
        opserr << OpenSees::PromptValueError 
               << "unrecognized value '" << value
               << "' for " << argv[argi]
               << OpenSees::SignalMessageEnd;
        return nullptr;
      }
      argi += 2;
    }
    else if (ArgMatch(argv[argi], "-ICNTL8") || ArgMatch(argv[argi], "-scaling")) {
      if (argi + 1 >= argc) {
        opserr << OpenSees::PromptValueError << argv[argi] << " requires an argument"
               << OpenSees::SignalMessageEnd;
        return nullptr;
      }
      using Mode = MumpsUserOptions::ICNTL8;
      const char* value = argv[argi + 1];
      int code;
      if (ArgMatch(value, "automatic"))
        options.scaling = Mode::Automatic;
      else if (ArgMatch(value, "none"))
        options.scaling = Mode::None;
      else if (ArgMatch(value, "diagonal"))
        options.scaling = Mode::Diagonal;
      else if (ArgMatch(value, "column"))
        options.scaling = Mode::Column;
      else if (ArgMatch(value, "infinity"))
        options.scaling = Mode::Infinity;
      else if (ArgMatch(value, "iterative"))
        options.scaling = Mode::Iterative;
      else if (ArgMatch(value, "iterative02"))
        options.scaling = Mode::Iterative02;
      else if (Tcl_GetInt(nullptr, value, &code) == TCL_OK && code >=0)
        options.scaling = static_cast<Mode>(code);
      else {
        opserr << OpenSees::PromptValueError << "unrecognized value '" << value
               << "' for " << argv[argi]
               << OpenSees::SignalMessageEnd;
        return nullptr;
      }
      argi += 2;
    }
    else if (ArgMatch(argv[argi], "-ICNTL10") || ArgMatch(argv[argi], "-iterations")) {
      if (argi + 1 >= argc) {
        opserr << OpenSees::PromptValueError << argv[argi] << " requires an argument"
               << OpenSees::SignalMessageEnd;
        return nullptr;
      }
      if (Tcl_GetInt(interp, argv[argi + 1], &options.iterations) != TCL_OK) {
        opserr << OpenSees::PromptValueError << argv[argi] << " requires an integer, got '"
               << argv[argi + 1] << "'" << OpenSees::SignalMessageEnd;
        return nullptr;
      }
      argi += 2;
    }
    else if (ArgMatch(argv[argi], "-ICNTL4") || ArgMatch(argv[argi], "-verbosity")) {
      if (argi + 1 >= argc) {
        opserr << OpenSees::PromptValueError 
               << argv[argi] << " requires an argument"
               << OpenSees::SignalMessageEnd;
        return nullptr;
      }
      if (Tcl_GetInt(interp, argv[argi + 1], &options.verbosity) != TCL_OK) {
        opserr << OpenSees::PromptValueError << argv[argi] << " requires an integer, got '"
               << argv[argi + 1] << "'" 
               << OpenSees::SignalMessageEnd;
        return nullptr;
      }
      argi += 2;
    }
    else if (ArgMatch(argv[argi], "-ICNTL16") || ArgMatch(argv[argi], "-threads")) {
      if (argi + 1 >= argc) {
        opserr << OpenSees::PromptValueError << argv[argi] << " requires an argument"
               << OpenSees::SignalMessageEnd;
        return nullptr;
      }
      if (Tcl_GetInt(interp, argv[argi + 1], &options.threads) != TCL_OK) {
        opserr << OpenSees::PromptValueError 
               << argv[argi] << " requires an integer, got '"
               << argv[argi + 1] << "'" 
               << OpenSees::SignalMessageEnd;
        return nullptr;
      }
      argi += 2;
    }
    else if (mumps03 && (ArgMatch(argv[argi], "-matrixType") || ArgMatch(argv[argi], "-symmetric"))) {
      const char *value = argi + 1 < argc ? argv[argi + 1] : nullptr;
      const bool numeric = value && Tcl_GetInt(nullptr, value, &matType) == TCL_OK;
      if (numeric && (matType == 1 || matType == 2))
        argi += 2;
      else if (ArgMatch(argv[argi], "-symmetric") && !numeric && (!value || value[0] == '-')) {
        matType = 2;
        ++argi;
      }
      else {
        opserr << OpenSees::PromptValueError 
               << "Invalid matrix flag "
               << OpenSees::SignalMessageEnd;
        return nullptr;
      }
    }
    else if (ArgMatch(argv[argi], "-symmetric")) {
      if (argi + 1 < argc && Tcl_GetInt(nullptr, argv[argi + 1], &matType) == TCL_OK) {
        if (matType < 0 || matType > 2) {
          opserr << OpenSees::PromptValueError << "invalid -symmetric '" << argv[argi + 1]
                 << "'. Unsymmetric matrix assumed" << OpenSees::SignalMessageEnd;
          matType = 0;
        }
        argi += 2;
      }
      else {
        matType = 2;
        ++argi;
      }
    }
    else if (ArgMatch(argv[argi], "-matrixType")) {
      if (argi + 1 >= argc) {
        opserr << OpenSees::PromptValueError << argv[argi] << " requires an argument"
               << OpenSees::SignalMessageEnd;
        return nullptr;
      }
      const char* value = argv[argi + 1];
      const bool isInteger = Tcl_GetInt(nullptr, value, &matType) == TCL_OK;
      if (!isInteger && value[0] == '-') {
        opserr << OpenSees::PromptValueError << argv[argi] << " requires an argument"
               << OpenSees::SignalMessageEnd;
        return nullptr;
      }
      if (!isInteger || matType < 0 || matType > 2) {
        opserr << OpenSees::PromptValueError << "invalid -matrixType '" << argv[argi + 1]
               << "'. Unsymmetric matrix assumed" 
               << OpenSees::SignalMessageEnd;
        matType = 0;
      }
      argi += 2;
    }
    else
      ++argi;
  }

  //
  // Construct the SOE
  //
  LinearSOE* theSOE = nullptr;

#if defined(XARA_USE_PARALLEL_MUMPS)
  theSOE = new MumpsParallelSOE(*new MumpsParallelSolver(options), matType);
#else
#if defined(XARA_HAVE_MUMPS02)
  if (mumps03)
    return new MumpsSequentialSOE03(options, matType == 1
        ? MumpsSymmetry::PositiveDefinite : MumpsSymmetry::GeneralSymmetric);
  if (std::strstr(argv[1], "02") != 0)
    theSOE = new MumpsSequentialSOE02(options);
  else
#endif
    theSOE = new MumpsSOE(*new MumpsSolver(options), matType);
#endif

  return theSOE;
}
