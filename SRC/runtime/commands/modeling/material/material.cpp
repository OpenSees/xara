/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
** Developed by:                                                      **
**   Frank McKenna (fmckenna@ce.berkeley.edu)                         **
**   Gregory L. Fenves (fenves@ce.berkeley.edu)                       **
**   Filip C. Filippou (filippou@ce.berkeley.edu)                     **
**                                                                    **
** With a lot of additions by                                         **
**   Boris Jeremic    (jeremic@ucdavis.edu)                           **
**   Zaohui Yang      (zhyang@ucdavis.edu)                            **
**   Zhao Cheng       (zcheng@ucdavis.edu)                            **
**                                                                    **
** ****************************************************************** */
//
#include <tcl.h>
#include <string.h>
#include <Logging.h>
#include <Parsing.h>
#include <ModelRegistry.h>

#include <PressureDependentElastic3D.h>

#include <PlaneStressMaterial.h>
#include <PlateFiberMaterial.h>
#include <BeamFiberMaterial.h>


Tcl_CmdProc TclCommand_newPlasticMaterial;
Tcl_CmdProc TclCommand_newElasticMaterial;
Tcl_CmdProc XaraMatCmd_FariaPlasticDamage;
Tcl_CmdProc XaraMatCmd_CamClayPlastic;
Tcl_CmdProc XaraMatCmd_DruckerPrager02;



int
TclCommand_addMaterial(ClientData clientData, Tcl_Interp* interp, 
                        ArgSize argc, TCL_Char** const argv)
{
  static
  std::unordered_map<std::string, Tcl_CmdProc*> MaterialLibrary = {
    {"ElasticIsotropic",          TclCommand_newElasticMaterial},
    {"Elastic",                   TclCommand_newElasticMaterial},
    {"Isotropic",                 TclCommand_newElasticMaterial},
    {"J2",                        TclCommand_newPlasticMaterial},
    {"Hardening",                 TclCommand_newPlasticMaterial},
    {"J2Simplified",              TclCommand_newPlasticMaterial},
    {"J2BeamFiber",               TclCommand_newPlasticMaterial},
    {"J2BeamThread",              TclCommand_newPlasticMaterial},
    {"J2PlateFiber",              TclCommand_newPlasticMaterial},
    {"J2PlateFibre",              TclCommand_newPlasticMaterial},
    {"DruckerPrager",             TclCommand_newPlasticMaterial},
    
    {"GeneralizedJ2",             TclCommand_newPlasticMaterial},
    {"NonlinearJ2",               TclCommand_newPlasticMaterial},

    {"PlasticDamageConcrete",     XaraMatCmd_FariaPlasticDamage},
    {"FariaPlasticDamage",        XaraMatCmd_FariaPlasticDamage},
    {"CamClayPlastic",            XaraMatCmd_CamClayPlastic},
    {"CapPlasticity",             XaraMatCmd_DruckerPrager02},
    {"DruckerPlasticity02",       XaraMatCmd_DruckerPrager02},
  };


  if (argc < 2) {
    opserr << OpenSees::PromptValueError
           << "missing argument type"
           << "\n";
    return TCL_ERROR;
  }

  auto cmd = MaterialLibrary.find(std::string(argv[1]));
  if (cmd != MaterialLibrary.end())
    return (*cmd->second)(clientData, interp, argc, &argv[0]);

  opserr << OpenSees::PromptValueError
         << "unknown material type "
         << argv[1]
         << "\n";
  return TCL_ERROR;
}

