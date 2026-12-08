#pragma once
#include <string>
#include <vector>
#include "geometry.h"

namespace torq {

struct Material {
    std::string name;
    double G = 0.0;               // módulo de elasticidade transversal
    double allowableShear = 0.0;  // tensão de cisalhamento admissível
};

struct Load {
    double torque = 0.0;  // momento de torção T (com sinal)
    double length = 0.0;  // comprimento da barra L
};

enum class PointStatus {
    InsideMaterial,
    InsideHole,
    OutsideSection,
    NotOnWall  // parede fina: ponto fora da parede
};

struct PointResult {
    Point position;
    PointStatus status = PointStatus::InsideMaterial;
    double tauZx = 0.0;
    double tauZy = 0.0;
    double tau = 0.0;     // módulo da tensão de cisalhamento
    int wallIndex = -1;   // parede fina: índice (base 0) do lado mais próximo
    std::string note;
};

struct ProfileSample {
    double position;  // coordenada ao longo do eixo
    double tau;       // módulo da tensão
};

struct AnalysisResult {
    bool valid = false;
    std::vector<std::string> errors;
    std::vector<std::string> warnings;

    std::string sectionName;
    std::string materialName;
    std::string method;
    std::string methodLimitations;

    double torsionConstant = 0.0;  // J (constante de torção)
    bool hasPolarMoment = false;
    double polarMoment = 0.0;      // momento polar de inércia
    double area = 0.0;             // área de material
    double enclosedArea = 0.0;     // Am (parede fina)

    double twistAngleRad = 0.0;
    double twistAngleDeg = 0.0;

    double tauMax = 0.0;
    std::string tauMaxLocation;

    bool allowableChecked = false;
    bool passes = false;
    double safetyFactor = 0.0;

    // método numérico
    bool numerical = false;
    double gridCellSize = 0.0;
    int gridNodes = 0;

    std::vector<PointResult> points;
    std::vector<ProfileSample> profileX;  // tau ao longo de uma reta horizontal pelo centroide
    std::vector<ProfileSample> profileY;  // tau ao longo de uma reta vertical pelo centroide
    std::vector<double> wallStress;       // parede fina: tau em cada lado
};

class TorsionEngine {
public:
    // gridResolution: células na maior dimensão (usado só nos métodos numéricos).
    static AnalysisResult analyze(const Geometry& g, const Material& m, const Load& l,
                                  const std::vector<Point>& queryPoints,
                                  int gridResolution = 160);
};

} // namespace torq