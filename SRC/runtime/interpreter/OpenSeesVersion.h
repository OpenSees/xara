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
#pragma once
#include "Interpreter.h"

namespace Xara {

enum class OpenSeesVersion : int {
  O3 = 300,
  X1 = 3000,
  XaraLatest = 9999
};


int SetCompatibilityVersion(G3_Runtime &runtime);

int SetCompatibilityVersion(Tcl_Interp *interp, const char *version);

OpenSeesVersion GetCompatibilityVersion(Tcl_Interp *interp);

} // namespace Xara
