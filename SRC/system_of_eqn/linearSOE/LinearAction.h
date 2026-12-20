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
// SPDX-License-Identifier: BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//
#pragma once
#include <Vector.h>
#include <LinearSOE.h>


class LinearAction
{
  public:
    virtual ~LinearAction() = default;

    virtual int apply(const Vector& x, Vector& b) = 0;
    virtual int solve(const Vector& b, Vector& x) = 0;
};
