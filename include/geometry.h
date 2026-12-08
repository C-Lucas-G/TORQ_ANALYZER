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
    RectangularSolid,
    RectangularHollow,
    ThinWallClosed,
    CustomSolid,
    CustomHollow
};

struct Geometry {
    SectionType type = SectionType::CircularSolid;

    double outerDiameter = 0.0;
    double innerDiameter = 0.0;

    double width = 0.0;
    double height = 0.0;
    double wallThickness = 0.0;

    std::vector<Point> midline;
    std::vector<double> thickness;

    std::vector<Point> outer;
    std::vector<std::vector<Point>> holes;
};

Geometry makeCircularSolid(double d);
Geometry makeCircularHollow(double D, double d);
Geometry makeRectangularSolid(double b, double h);
Geometry makeRectangularHollow(double b, double h, double t);
Geometry makeSquareSolid(double a);
Geometry makeSquareHollow(double a, double t);

Geometry makeThinWallClosed(
    const std::vector<Point>& midline,
    const std::vector<double>& thickness
);

Geometry makeThinWallClosedUniform(
    const std::vector<Point>& midline,
    double t
);

Geometry makeCustomSolid(const std::vector<Point>& outer);

Geometry makeCustomHollow(
    const std::vector<Point>& outer,
    const std::vector<std::vector<Point>>& holes
);

std::string sectionName(const Geometry& g);

double polygonSignedArea(const std::vector<Point>& poly);
double segmentLength(const Point& a, const Point& b);

double distancePointToSegment(
    const Point& p,
    const Point& a,
    const Point& b
);

bool pointInPolygon(
    const Point& p,
    const std::vector<Point>& poly
);

double sectionArea(const Geometry& g);
Point sectionCentroid(const Geometry& g);

bool polarMoment(const Geometry& g, double& ip);

} // namespace torq