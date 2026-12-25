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
// Written: Claudio M. Perez
//
#pragma once
#include <array>
#include <cstdio>
#include <iterator>
#include <map>
#include <TaggedObject.h>
#include <VectorND.h>
#include <Vector3D.h>
#include <Rotations.h>

#include <FrameTransform.h>

namespace OpenSees {

class FrameTransformBuilder : public TaggedObject {
public:
    enum class TransformType {
      Unknown,
      Linear_O3,
      LinearIsometric_X1,

      Corotational_O3,
      // Corotational_X1,
      Corotational02_X1,
      Corotational03_X1,
      Corotational04_X1,
      Corotational05_X1,
      Corotational06_X1,

      Spherical_X1,
      Identity_X1,

      PDelta_O3,
      PDelta_X1,
    };

    FrameTransformBuilder(int ndm, int tag, TransformType type, const char *n) 
    : ndm(ndm), 
      TaggedObject(tag), 
      vz{{0, 0, 0}}, 
      offsets{},
      offset_flags(0),
      type(type)
    {
      std::snprintf(name, sizeof(name), "%s", n);
    }

    virtual ~FrameTransformBuilder() {}

    template<int nn, int ndf>
    FrameTransform<nn, ndf> *
    create(int flags = 0,
           Rotations::Parameters rotation_type = Rotations::Parameters::None);

    void 
    Print(OPS_Stream&s, int flag) override
    {
      if (flag == OPS_PRINT_PRINTMODEL_JSON) {
        s << OPS_PRINT_JSON_MATE_INDENT << "{";
        s << "\"name\": " << this->getTag() << ", ";
        s << "\"type\": \"" << name << "\"";
        s << ", ";
        s << "\"vz\": [" << vz[0] << ", " << vz[1] << ", " << vz[2] << "]";
        if (offsets.size() > 0) {
          s << ", \"offsets\": {";
          for (auto it = offsets.begin(); it != offsets.end(); ++it) {
            s << it->first << ": [" << it->second[0] << ", " << it->second[1] << ", " << it->second[2] << "]";
            if (std::next(it) != offsets.end())
                s << ", ";
          }
        }
        s << "}";
      }
    }

    int ndm;
    int tag;
    char name[128];
    Vector3D vz;
    std::map<int, Vector3D> offsets;
    int offset_flags;
    TransformType type;
};

} // namespace OpenSees


