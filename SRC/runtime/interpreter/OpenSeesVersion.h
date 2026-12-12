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
