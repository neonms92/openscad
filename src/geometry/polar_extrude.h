#pragma once

#include <memory>

#include "core/PolarExtrudeNode.h"
#include "geometry/Geometry.h"
#include "geometry/Polygon2d.h"

std::unique_ptr<Geometry> polarPolygon(const PolarExtrudeNode& node, const Polygon2d& poly);
