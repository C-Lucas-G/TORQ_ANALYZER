#pragma once
#include <string>
#include <vector>

namespace torq {

struct Point {
    double x = 0.0;
    double y = 0.0;
};

enum class SectionType {
    CircularSolid,
    CircularHollow,
    RectangularSolid,   // inclui quadrada maciça (largura == altura)
    RectangularHollow,  // inclui quadrada vazada (largura == altura)
    ThinWallClosed,     // seção fechada de parede fina (linha média)
    CustomSolid,        // polígono qualquer, maciço
    CustomHollow        // polígono qualquer com um ou mais furos
};

struct Geometry {
    SectionType type = SectionType::CircularSolid;

    // Circular: diâmetro externo e interno (interno ignorado na maciça)
    double outerDiameter = 0.0;
    double innerDiameter = 0.0;

    // Retangular: largura (eixo x), altura (eixo y), espessura da parede (vazada)
    double width = 0.0;
    double height = 0.0;
    double wallThickness = 0.0;

    // Parede fina: vértices da linha média (polígono fechado, sem repetir o
    // primeiro ponto). thickness[i] é a espessura do lado que liga o vértice i
    // ao vértice i+1 (o último lado liga o último vértice ao primeiro).
    std::vector<Point> midline;
    std::vector<double> thickness;

    // Personalizada: contorno externo e furos (polígonos, sem repetir o 1º ponto)
    std::vector<Point> outer;
    std::vector<std::vector<Point>> holes;
};

Geometry makeCircularSolid(double d);
Geometry makeCircularHollow(double D, double d);
Geometry makeRectangularSolid(double b, double h);
Geometry makeRectangularHollow(double b, double h, double t);
Geometry makeSquareSolid(double a);
Geometry makeSquareHollow(double a, double t);
Geometry makeThinWallClosed(const std::vector<Point>& midline,
                            const std::vector<double>& thickness);
Geometry makeThinWallClosedUniform(const std::vector<Point>& midline, double t);
Geometry makeCustomSolid(const std::vector<Point>& outer);
Geometry makeCustomHollow(const std::vector<Point>& outer,
                          const std::vector<std::vector<Point>>& holes);

std::string sectionName(const Geometry& g);

// Utilidades geométricas
double polygonSignedArea(const std::vector<Point>& poly);  // > 0 se anti-horário
double segmentLength(const Point& a, const Point& b);
double distancePointToSegment(const Point& p, const Point& a, const Point& b);
bool pointInPolygon(const Point& p, const std::vector<Point>& poly);  // par-ímpar

// Propriedades geométricas
double sectionArea(const Geometry& g);   // área de material
Point sectionCentroid(const Geometry& g);  // centroide (0,0 nas seções centradas)
// Momento polar de inércia em torno do centroide. Retorna false quando não se aplica
// (parede fina de forma qualquer).
bool polarMoment(const Geometry& g, double& ip);

} // namespace torq