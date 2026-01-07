#pragma once

#include <memory>
#include <string>
#include "core/CurveDiscretizer.h"
#include "core/node.h"
#include "core/ModuleInstantiation.h"
#include "core/Value.h"

class CurveDiscretizer;

class PolarExtrudeNode : public AbstractPolyNode
{
public:
  VISITABLE();
  PolarExtrudeNode(const ModuleInstantiation *mi, CurveDiscretizer discretizer)
    : AbstractPolyNode(mi), discretizer(std::move(discretizer))
  {
    convexity = 0;
    rx = 1.0;
    ry = 1.0;
  }
  std::string toString() const override;
  std::string name() const override { return "polar_extrude"; }

  int convexity;
  CurveDiscretizer discretizer;
  double rx, ry;
};
