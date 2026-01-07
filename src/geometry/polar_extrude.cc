#include "polar_extrude.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cmath>
#include <iterator>
#include <memory>
#include <utility>
#include <vector>

#include "core/PolarExtrudeNode.h"
#include "core/CurveDiscretizer.h"
#include "geometry/GeometryUtils.h"
#include "geometry/Geometry.h"
#include "geometry/PolySetBuilder.h"
#include "geometry/PolySetUtils.h"
#include "geometry/Polygon2d.h"
#include "geometry/linalg.h"
#include "geometry/PolySet.h"
#include "utils/calc.h"
#include "utils/degree_trig.h"
#include "utils/printutils.h"

/*!
   Polar extrude projects a 2D polygon onto a spheroid or cylindrical surface.

   Each point (x, y) in the 2D polygon maps to a 3D point on the curved surface:
   - For spheroid (rx and ry both non-zero):
     - phi = (x/rx) * (π/2)  [longitude angle]
     - theta = (y/ry) * (π/2)  [latitude angle]
     - Point = [rx*cos(theta)*cos(phi), ry*cos(theta)*sin(phi), ry*sin(theta)]

   - For cylinder around Y axis (rx=0): x is angular, y is linear
   - For cylinder around X axis (ry=0): x is linear, y is angular

   The solid volume is created by connecting each polygon point to the origin (sphere)
   or to the corresponding axis point (cylinder), forming triangular faces.
 */
std::unique_ptr<Geometry> polarPolygon(const PolarExtrudeNode& node, const Polygon2d& poly)
{
  // Validate parameters
  if (node.rx < 0 || node.ry < 0) {
    LOG(message_group::Error,
        "polar_extrude() does not support negative radii (rx=%1$.2f, ry=%2$.2f)",
        node.rx, node.ry);
    return nullptr;
  }

  // Treat 0 as infinity (no curvature in that dimension)
  const bool rx_infinite = (node.rx == 0);
  const bool ry_infinite = (node.ry == 0);

  if (rx_infinite && ry_infinite) {
    LOG(message_group::Warning,
        "polar_extrude() with both rx=0 and ry=0 produces no curvature");
    return nullptr;
  }

  // Segment the polygon based on angular resolution
  Polygon2d segmented_poly;

  for (const auto& outline : poly.outlines()) {
    Outline2d new_outline;
    new_outline.positive = outline.positive;

    const size_t n = outline.vertices.size();
    for (size_t i = 0; i < n; ++i) {
      const auto& v1 = outline.vertices[i];
      const auto& v2 = outline.vertices[(i + 1) % n];

      // Add the first vertex
      new_outline.vertices.push_back(v1);

      // Calculate angular span of this edge
      double angle_span = 0;
      if (!rx_infinite && !ry_infinite) {
        // Spheroid - check both dimensions
        double dx_angle = std::abs((v2[0] - v1[0]) / node.rx) * 90.0;
        double dy_angle = std::abs((v2[1] - v1[1]) / node.ry) * 90.0;
        angle_span = std::max(dx_angle, dy_angle);
      } else if (rx_infinite && !ry_infinite) {
        // Cylinder around Y - x is angular
        angle_span = std::abs((v2[0] - v1[0]) / node.ry) * 90.0;
      } else if (!rx_infinite && ry_infinite) {
        // Cylinder around X - y is angular
        angle_span = std::abs((v2[1] - v1[1]) / node.rx) * 90.0;
      }

      // Determine number of segments needed for this edge
      const double max_radius = std::max(rx_infinite ? node.ry : node.rx,
                                         ry_infinite ? node.rx : node.ry);
      int num_segments = 1;
      if (angle_span > 0) {
        auto seg_count = node.discretizer.getCircularSegmentCount(max_radius, angle_span);
        num_segments = seg_count.value_or(std::max(1, static_cast<int>(angle_span / 12.0)));
      }

      // Subdivide the edge if needed
      if (num_segments > 1) {
        for (int seg = 1; seg < num_segments; ++seg) {
          double t = static_cast<double>(seg) / num_segments;
          Vector2d interpolated = v1 + (v2 - v1) * t;
          new_outline.vertices.push_back(interpolated);
        }
      }
    }

    segmented_poly.addOutline(new_outline);
  }

  std::vector<Vector3d> vertices;
  PolygonIndices indices;

  // First, tessellate the original polygon to get the surface cap triangulation
  auto tessellated = segmented_poly.tessellate();
  size_t surface_base_idx = 0;

  // Process each outline in the segmented polygon
  for (const auto& outline : segmented_poly.outlines()) {
    const size_t n = outline.vertices.size();
    if (n < 3) continue;

    const size_t base_idx = vertices.size();

    // Generate surface vertices and corresponding axis vertices
    for (const auto& v : outline.vertices) {
      const double x = v[0];
      const double y = v[1];

      Vector3d surface_pos;
      Vector3d axis_pos;

      if (rx_infinite && !ry_infinite) {
        // Cylinder around Y axis
        // x is angular position around the axis
        // y is linear position along Y axis
        const double theta = (x / node.ry) * (M_PI / 2.0);
        surface_pos = Vector3d(
          node.ry * std::cos(theta),
          y,
          node.ry * std::sin(theta)
        );
        axis_pos = Vector3d(0, y, 0);
      } else if (!rx_infinite && ry_infinite) {
        // Cylinder around X axis
        // x is linear position along X axis
        // y is angular position around the axis
        const double phi = (y / node.rx) * (M_PI / 2.0);
        surface_pos = Vector3d(
          x,
          node.rx * std::cos(phi),
          node.rx * std::sin(phi)
        );
        axis_pos = Vector3d(x, 0, 0);
      } else {
        // Spheroid
        // x maps to longitude (phi)
        // y maps to latitude (theta)
        const double phi = (x / node.rx) * (M_PI / 2.0);
        const double theta = (y / node.ry) * (M_PI / 2.0);

        surface_pos = Vector3d(
          node.rx * std::cos(theta) * std::cos(phi),
          node.ry * std::cos(theta) * std::sin(phi),
          node.ry * std::sin(theta)
        );
        axis_pos = Vector3d(0, 0, 0);  // Origin for sphere
      }

      vertices.push_back(surface_pos);
      vertices.push_back(axis_pos);
    }

    // Create triangular faces for the sides (connecting surface to axis)
    for (size_t i = 0; i < n; ++i) {
      size_t next_i = (i + 1) % n;

      // Vertex indices
      const int surf_i = base_idx + i * 2;
      const int axis_i = base_idx + i * 2 + 1;
      const int surf_next = base_idx + next_i * 2;
      const int axis_next = base_idx + next_i * 2 + 1;

      // For spheroid, all axis points are the same (origin), so we only need one triangle per edge
      if (!rx_infinite && !ry_infinite) {
        // Triangle: origin -> surface[i] -> surface[next_i]
        if (outline.positive) {
          indices.push_back({axis_i, surf_i, surf_next});
        } else {
          indices.push_back({axis_i, surf_next, surf_i});
        }
      } else {
        // For cylinders, create two triangles per edge (a quad)
        if (outline.positive) {
          // Triangle 1: axis[i] -> surface[i] -> surface[next_i]
          indices.push_back({axis_i, surf_i, surf_next});
          // Triangle 2: axis[i] -> surface[next_i] -> axis[next_i]
          indices.push_back({axis_i, surf_next, axis_next});
        } else {
          // Reverse winding for holes
          indices.push_back({axis_i, surf_next, surf_i});
          indices.push_back({axis_i, axis_next, surf_next});
        }
      }
    }

    surface_base_idx += n;
  }

  // Add the tessellated surface cap faces
  // Map the tessellated indices to our surface vertices (every other vertex, starting at 0)
  for (const auto& face : tessellated->indices) {
    boost::container::small_vector<int, 4> mapped_face;
    for (int idx : face) {
      mapped_face.push_back(idx * 2);  // Surface vertices are at even indices
    }
    indices.push_back(mapped_face);
  }

  auto final_polyset = std::make_unique<PolySet>(3, false);
  final_polyset->setTriangular(true);
  final_polyset->setConvexity(node.convexity);
  final_polyset->vertices = std::move(vertices);
  final_polyset->indices = std::move(indices);

  return final_polyset;
}
