#pragma once
#include <string>
#include <vector>
#include "geometry.h"

namespace torq {

struct Material {
    std::string name;
    double G = 0.0;
    double allowableShear = 0.0;
};

struct Load {
    double torque = 0.0;
    double length = 0.0;
};

enum class PointStatus {
    InsideMaterial,
    InsideHole,
    OutsideSection,
    NotOnWall
};

struct PointResult {
    Point position;
    PointStatus status = PointStatus::InsideMaterial;
    double tauZx = 0.0;
    double tauZy = 0.0;
    double tau = 0.0;
    int wallIndex = -1;
    std::string note;
};

struct ProfileSample {
    double position;
    double tau;
};

struct AnalysisResult {
    bool valid = false;
    std::vector<std::string> errors;
    std::vector<std::string> warnings;

    std::string sectionName;
    std::string materialName;
    std::string method;
    std::string methodLimitations;

    double torsionConstant = 0.0;
    bool hasPolarMoment = false;
    double polarMoment = 0.0;
    double area = 0.0;
    double enclosedArea = 0.0;

    double twistAngleRad = 0.0;
    double twistAngleDeg = 0.0;

    double tauMax = 0.0;
    std::string tauMaxLocation;

    bool allowableChecked = false;
    bool passes = false;
    double safetyFactor = 0.0;

    bool numerical = false;
    double gridCellSize = 0.0;
    int gridNodes = 0;

    std::vector<PointResult> points;
    std::vector<ProfileSample> profileX;
    std::vector<ProfileSample> profileY;
    std::vector<double> wallStress;
};

class TorsionEngine {
public:
    static AnalysisResult analyze(
        const Geometry& g,
        const Material& m,
        const Load& l,
        const std::vector<Point>& queryPoints,
        int gridResolution = 160
    );
};

} // namespace torq