#pragma once
#include <cstddef>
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

struct PointTorque {
    double position = 0.0; // Posição ao longo do eixo (m)
    double torque = 0.0;   // Torque aplicado (N.m), com sinal (+ ou -)
};

struct ShaftSegment {
    double startPos = 0.0; // Posição inicial do trecho (m)
    double endPos = 0.0;   // Posição final do trecho (m)
    Geometry geometry;
    Material material;
    std::vector<Point> queryPoints;
    int gridResolution = 160;
};

struct ShaftBuildOptions {
    double totalLength = 0.0;
    Geometry defaultGeometry;
    Material defaultMaterial;
    std::vector<Point> defaultQueryPoints;
    int defaultGridResolution = 160;
    bool splitAtTorques = true;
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

struct RadialSample {
    double rho = 0.0; // Raio a partir do centro (m)
    double tau = 0.0; // Tensão de cisalhamento (Pa)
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
    std::vector<RadialSample> radialProfile;
    std::vector<double> wallStress;
};

struct SegmentResult {
    double startPos = 0.0;
    double endPos = 0.0;
    double length = 0.0;
    double internalTorque = 0.0;
    AnalysisResult analysis;
};

struct ShaftAnalysisResult {
    bool valid = false;
    std::vector<std::string> errors;
    std::vector<std::string> warnings;

    std::vector<SegmentResult> segments;

    double totalTwistAngleRad = 0.0;
    double totalTwistAngleDeg = 0.0;

    double maxShearStress = 0.0;
    std::size_t maxShearSegmentIndex = 0;
    std::string maxShearLocation;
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

    static ShaftAnalysisResult analyzeShaft(
        const std::vector<ShaftSegment>& segments,
        std::vector<PointTorque> torques,
        const ShaftBuildOptions& options = {}
    );
};

} // namespace torq