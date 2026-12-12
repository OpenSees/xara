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

#include <vector>
#include <runtime/interpreter/Interpreter.h>
#include <MachineBroker.h>
#include <memory>

class XaraClassBroker;
class Channel;

#define MODEL_CHANNELS

namespace Xara {
// struct Interpreter;

class ProcessContext {
public:
  ProcessContext();
  ~ProcessContext();
  int getProcessID() {return theMachine ? theMachine->getPID() : 0;}
  int getProcessCount() {return theMachine ? theMachine->getNP() : 1;}

  Channel** getChannels() const {return theChannels;}
  int getNumChannels() const {return numChannels;}

  int setup(Tcl_Interp* interp);
  int clean(Tcl_Interp* interp) {return 0;}

private:
  XaraClassBroker *m_obroker;
  // ModelRegistry embeds this context and is compiled once for both runtimes.
  std::unique_ptr<MachineBroker> theMachine;
  Channel** theChannels;
  int numChannels;
};

} // namespace 
