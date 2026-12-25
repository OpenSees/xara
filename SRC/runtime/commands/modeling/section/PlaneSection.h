//===----------------------------------------------------------------------===//
//
//                                   xara
//                             https://xara.dev
//
//===----------------------------------------------------------------------===//
//
// Copyright (c) 2025, OpenSees/Xara Developers
// All rights reserved.  No warranty, explicit or implicit, is provided.
//
// SPDX-License-Identifier: BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//
// Written: cmp
//
#pragma once
#include <TaggedObject.h>


template<typename MatT>
class PlaneSection: public TaggedObject {

  public:

    PlaneSection(int tag, MatT& material, double thickness) 
    : TaggedObject(tag)
    , material(&material)
    , thickness(thickness) 
    {
    }

    ~PlaneSection() {
      delete material;
    }

    double getThickness() const
    {
      return thickness;
    }

    MatT* getMaterial() const
    {
      return material;
    }

  private:
    const double thickness;
    MatT* material;
};

