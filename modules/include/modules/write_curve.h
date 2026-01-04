// Copyright (c) 2025 Yuta Noma
// This file is licensed under the GNU General Public License v3.0 or later.
// See the LICENSE file for details.

#pragma once

#include "geometrycentral/surface/vertex_position_geometry.h"

using namespace geometrycentral;
using namespace geometrycentral::surface;

namespace modules {
void write_curve(
  const std::string &fname,
  std::vector<Vector3> &nodes,
  std::vector<std::array<int, 2>> &segments
);
}