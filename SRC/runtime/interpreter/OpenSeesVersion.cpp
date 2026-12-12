//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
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
#include <tcl.h>
#include <stdlib.h>
#include <string.h>
#include <Logging.h>
#include "OpenSeesVersion.h"
#include "Interpreter.h"
#include <runtimeAPI.h>
#include <G3_Runtime.h>

#if defined(_WIN32)
#include <windows.h>
#endif

namespace Xara {

int
SetCompatibilityVersion(const char *version_str, OpenSeesVersion& version)
{
  if (strcmp(version_str, "O3") == 0) {
    version = OpenSeesVersion::O3;
    return TCL_OK;
  }
  else if (strcmp(version_str, "latest") == 0) {
    version = OpenSeesVersion::XaraLatest;
    return TCL_OK;
  }
  else if (strcmp(version_str, "xara_latest") == 0) {
    version = OpenSeesVersion::XaraLatest;
    return TCL_OK;
  }
  else {
    return TCL_ERROR;
  }
}


int
SetCompatibilityVersion(G3_Runtime &runtime)
{
  runtime.m_version = OpenSeesVersion::XaraLatest;

#if defined(_WIN32)
  char buffer[128];
  DWORD length = GetEnvironmentVariableA(
      "XARA_COMPATIBILITY_VERSION", buffer, sizeof(buffer));

  if (length == 0) {
    // Missing or empty: use the default.
    return TCL_OK;
  }

  if (length >= sizeof(buffer)) {
    opserr << "ERROR: XARA_COMPATIBILITY_VERSION is too long\n";
    return TCL_ERROR;
  }

  return SetCompatibilityVersion(buffer, runtime.m_version);
#else
  const char *version_str = getenv("XARA_COMPATIBILITY_VERSION");
  if (version_str != nullptr)
    return SetCompatibilityVersion(version_str, runtime.m_version);

  return TCL_OK;
#endif
}


int 
SetCompatibilityVersion(Tcl_Interp *interp, const char *version_str)
{
  G3_Runtime *runtime = G3_getRuntime(interp);
  if (runtime == nullptr) {
    opserr << "ERROR: runtime is null in SetCompatibilityVersion\n";
    return TCL_ERROR;
  }

  return SetCompatibilityVersion(version_str, runtime->m_version);
}

OpenSeesVersion 
GetCompatibilityVersion(Tcl_Interp *interp)
{
  OpenSeesVersion version = OpenSeesVersion::XaraLatest;
  G3_Runtime *runtime = G3_getRuntime(interp);
  if (runtime != nullptr) {
    version = runtime->m_version;
  }
  return version;
}

}