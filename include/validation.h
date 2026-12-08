#pragma once
#include <string>
#include <vector>
#include "geometry.h"
#include "torsion.h"

namespace torq {

bool isPositiveFinite(double v);
bool isFinite(double v);

std::vector<std::string> validateGeometry(const Geometry& g);
std::vector<std::string> validateMaterial(const Material& m);
std::vector<std::string> validateLoad(const Load& l);
std::vector<std::string> validatePoints(const std::vector<Point>& pts);

} // namespace torq