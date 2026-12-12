//
// TODO: add OPS_GetDoubleListInput here
//
#include <vector> 
#include <string>

#include <cstring>
#if defined(_MSC_VER) && !defined(strcasecmp)
#  include <string.h>
#  define strcasecmp _stricmp
#else
#  include <strings.h>
#endif

#include <tcl.h>

namespace Xara {

bool
ArgMatch(const char* const s1, const char* const s2)
{
  return std::strcmp(s1, s2) == 0;
}


bool
ArgMatch(Tcl_Obj* o1, const char* const s2)
{
  return std::strcmp(Tcl_GetString(o1), s2) == 0;
}


}

static int
ReadFloat(const std::string& text, double& num)
{
  num = 0.0;
  try {
    num = std::stod(text);
    return TCL_OK;
  }
  catch (...) {
    return TCL_ERROR;
  }
}


// Adapted from ASDEA's string_to_list_of_doubles
bool 
SplitFloatList(const std::string& text, char sep, std::vector<double>& out) 
{
  if (out.size() > 0)
    out.clear();

  std::size_t start = 0, end = 0;

  while (true) {
    end = text.find(sep, start);
    if (end == std::string::npos) {
      double value;
      if (start < text.size()) {
        if (ReadFloat(text.substr(start), value) != TCL_OK)
          return false;
        out.push_back(value);
      }
      break;
    }
    std::string subs = text.substr(start, end - start);
    if (subs.size() > 0) {
      double value;
      if (ReadFloat(subs, value) != TCL_OK)
        return false;
      out.push_back(value);
    }
    start = end + 1;
  }
  return true;
}

// #include <Domain.h>
// #include <Logging.h>
// #include <Node.h>
// int
// CheckNodes(Tcl_Interp* interp, Domain* domain, int nc, int* nv, int nu[2], int ns[2])
// {
//   for (int i=0; i<nc; i++) {
//     Node* node = domain->getNode(nv[i]);
//     if (node == nullptr) {
//       opserr << OpenSees::PromptModelError << "Node " << nv[i] << "does not exist"
//              << OpenSees::SignalMessageEnd;
//       return TCL_ERROR;
//     }

//     const int ndf = node->getNumberDOF();
//     if (ndf < nu[0] || ndf > nu[1]) {
//       opserr << OpenSees::PromptModelError
//              << "Unsupported number of DOFS at node " << nv[i]
//              << OpenSees::SignalMessageEnd;
//       return TCL_ERROR;
//     }

//     const int ndm = node->getCrds().Size();
//     if (ndm < ns[0] || ndm > ns[1]) {
//       opserr << OpenSees::PromptModelError
//              << "Unsupported spatial dimension at node " << nv[i]
//              << OpenSees::SignalMessageEnd;
//       return TCL_ERROR;
//     }
//   }
//   return TCL_OK;
// }


