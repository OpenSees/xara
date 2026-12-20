#===----------------------------------------------------------------------===//
#
#                                   xara
#                              https://xara.so
#
#===----------------------------------------------------------------------===//
#
# Copyright (c) 2025, OpenSees/Xara Developers
# All rights reserved.  No warranty, explicit or implicit, is provided.
#
# This source code is licensed under the BSD 2-Clause License.
# See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
#
#===----------------------------------------------------------------------===//

"""
This module implements the OpenSeesPy interface. Imports can be performed 
exactly as one would from openseespy, for example:

>>> import opensees.openseespy as ops

>>> from opensees.openseespy import node, model

>>> from opensees.openseespy import *

"""

from xara._model._model import (
    Model,
    OpenSeesPy,
    _OVERWRITTEN,
    _Attributes,
)


# A list of symbol names that are importable
# from this module. All of these are dynamically
# resolved by the function __getattr__ below.
__all__ = [
# 
    "tcl",
    "OpenSeesError",
    "invoke",
    *_Attributes
]


# The global singleton, for backwards compatibility
try:
    _openseespy = OpenSeesPy()
except:
    _openseespy = None


def __getattr__(name: str):
    # For reference:
    #   https://peps.python.org/pep-0562/#id4
    if name in _OVERWRITTEN:
        return getattr(_openseespy, name)
    else:
        return _openseespy._partial(_openseespy._invoke_proc, name)


