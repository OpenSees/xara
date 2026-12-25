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
// Written: Claudio M. Perez
//
#include "FrameTransformBuilder.hpp"

#include <LinearFrameTransf.h>
#include <SouzaFrameTransf.h>
#include <PDeltaFrameTransf3d.h>
#include <EuclidFrameTransf.h>
#include <Isometry/RankinIsometry.h>
#include <Isometry/CrisfieldIsometry.h>
#include <Isometry/BattiniIsometry.h>
#include <Isometry/LinearIsometry.h>
#include <Isometry/SphericalIsometry.h>
#include <Isometry/IdentityIsometry.h>
#if 0
#include <Isometry/LinearRankin.h>
#include <Isometry/Crisfield06.h>
#endif

namespace OpenSees {

template<int nn, int ndf>
FrameTransform<nn, ndf> *
FrameTransformBuilder::create(int flags, Rotations::Parameters rotation_type)
{
  int c_flags = offset_flags;
  if (flags)
    c_flags |= flags;

  std::array<Vector3D, nn> *offset_array = nullptr;
  std::array<Vector3D, nn>  offset_data{};

  if (offsets.size() > 0) {
    offset_array = &offset_data;
    for (int i = 0; i < nn; ++i) {
      auto it = offsets.find(i+1);
      if (it != offsets.end())
        (*offset_array)[i] = it->second;
    }
  }

  int tag = this->getTag();

  switch (type) {
    case TransformType::Linear_O3:
      return new LinearFrameTransf<nn, ndf> (tag, vz, offset_array, c_flags);
    case TransformType::LinearIsometric_X1:
#if 0
      return new EuclidFrameTransf<nn, ndf, LinearRankin<nn>> (tag, vz, offset_array, c_flags, rotation_type);
#else
      return new EuclidFrameTransf<nn, ndf, LinearIsometry<nn>> (tag, vz, offset_array, c_flags);
#endif
    case TransformType::PDelta_O3:
    case TransformType::PDelta_X1: {
      bool ctan = (type == TransformType::PDelta_O3) ? false : true;
      if constexpr (nn == 2)
        return new PDeltaFrameTransf<nn, ndf> (tag, vz, offset_array, c_flags, ctan);
    }
    case TransformType::Corotational_O3:
      if constexpr (ndf == 6 && nn==2)
        return new SouzaFrameTransf<nn, ndf> (tag, vz, offset_array, c_flags);
      else
        return new EuclidFrameTransf<nn, ndf, CrisfieldIsometry<nn,false>> (tag, vz, offset_array, c_flags, rotation_type);

    case TransformType::Corotational02_X1:
      return new EuclidFrameTransf<nn, ndf, RankinIsometry<nn>> (tag, vz, offset_array, c_flags);
    case TransformType::Corotational03_X1:
      return new EuclidFrameTransf<nn, ndf, BattiniIsometry<nn>> (tag, vz, offset_array, c_flags);
    case TransformType::Corotational04_X1:
      return new EuclidFrameTransf<nn, ndf, CrisfieldIsometry<nn,true>> (tag, vz, offset_array, c_flags);
    case TransformType::Corotational05_X1:
      return new EuclidFrameTransf<nn, ndf, CrisfieldIsometry<nn,false>> (tag, vz, offset_array, c_flags);
#if 0
    case TransformType::Corotational06_X1:
      return new EuclidFrameTransf<nn, ndf, Crisfield06<nn>> (tag, vz, offset_array, c_flags);
#endif
    case TransformType::Spherical_X1:
      return new EuclidFrameTransf<nn, ndf, SphericalIsometry<nn>> (tag, vz, offset_array, c_flags, rotation_type);
    case TransformType::Identity_X1:
      return new EuclidFrameTransf<nn, ndf, IdentityIsometry<nn>> (tag, vz, offset_array, c_flags, rotation_type);
    default:
      return nullptr;
  }
}

// Supported combinations of node count and degrees of freedom per node.
#define INSTANTIATE_CREATE(NN, NDF)                                      \
  template FrameTransform<NN, NDF> *                                     \
  FrameTransformBuilder::create<NN, NDF>(int, Rotations::Parameters);

INSTANTIATE_CREATE(2, 6)
INSTANTIATE_CREATE(3, 6)
INSTANTIATE_CREATE(4, 6)
INSTANTIATE_CREATE(5, 6)
INSTANTIATE_CREATE(6, 6)
INSTANTIATE_CREATE(7, 6)
// 7-DOFs
INSTANTIATE_CREATE(2, 7)
INSTANTIATE_CREATE(3, 7)
INSTANTIATE_CREATE(4, 7)
INSTANTIATE_CREATE(5, 7)

#undef INSTANTIATE_CREATE

} // namespace OpenSees
