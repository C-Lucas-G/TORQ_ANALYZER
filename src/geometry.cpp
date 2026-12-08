#include "geometry.h"
#include <algorithm>
#include <cmath>

namespace torq {

namespace {

constexpr double kPi = 3.14159265358979323846;

struct Moments {
    double A = 0.0;    // área
    double Qx = 0.0;   // integral de x dA
    double Qy = 0.0;   // integral de y dA
    double Ixx = 0.0;  // integral de y^2 dA (em torno da origem)
    double Iyy = 0.0;  // integral de x^2 dA (em torno da origem)
};

// Momentos de um polígono (positivos independentemente da orientação).
Moments loopMoments(const std::vector<Point>& poly) {
    Moments m;
    const size_t n = poly.size();
    for (size_t i = 0; i < n; ++i) {
        const Point& a = poly[i];
        const Point& b = poly[(i + 1) % n];
        const double c = a.x * b.y - b.x * a.y;
        m.A += c / 2.0;
        m.Qx += (a.x + b.x) * c / 6.0;
        m.Qy += (a.y + b.y) * c / 6.0;
        m.Ixx += (a.y * a.y + a.y * b.y + b.y * b.y) * c / 12.0;
        m.Iyy += (a.x * a.x + a.x * b.x + b.x * b.x) * c / 12.0;
    }
    if (m.A < 0.0) {
        m.A = -m.A;
        m.Qx = -m.Qx;
        m.Qy = -m.Qy;
        m.Ixx = -m.Ixx;
        m.Iyy = -m.Iyy;
    }
    return m;
}

// Material = contorno externo menos os furos.
Moments customMoments(const Geometry& g) {
    Moments t = loopMoments(g.outer);
    if (g.type == SectionType::CustomHollow) {
        for (const std::vector<Point>& hole : g.holes) {
            const Moments h = loopMoments(hole);
            t.A -= h.A;
            t.Qx -= h.Qx;
            t.Qy -= h.Qy;
            t.Ixx -= h.Ixx;
            t.Iyy -= h.Iyy;
        }
    }
    return t;
}

} // namespace

Geometry makeCircularSolid(double d) {
    Geometry g;
    g.type = SectionType::CircularSolid;
    g.outerDiameter = d;
    return g;
}

Geometry makeCircularHollow(double D, double d) {
    Geometry g;
    g.type = SectionType::CircularHollow;
    g.outerDiameter = D;
    g.innerDiameter = d;
    return g;
}

Geometry makeRectangularSolid(double b, double h) {
    Geometry g;
    g.type = SectionType::RectangularSolid;
    g.width = b;
    g.height = h;
    return g;
}

Geometry makeRectangularHollow(double b, double h, double t) {
    Geometry g;
    g.type = SectionType::RectangularHollow;
    g.width = b;
    g.height = h;
    g.wallThickness = t;
    return g;
}

Geometry makeSquareSolid(double a) { return makeRectangularSolid(a, a); }

Geometry makeSquareHollow(double a, double t) { return makeRectangularHollow(a, a, t); }

Geometry makeThinWallClosed(const std::vector<Point>& midline,
                            const std::vector<double>& thickness) {
    Geometry g;
    g.type = SectionType::ThinWallClosed;
    g.midline = midline;
    g.thickness = thickness;
    return g;
}

Geometry makeThinWallClosedUniform(const std::vector<Point>& midline, double t) {
    return makeThinWallClosed(midline, std::vector<double>(midline.size(), t));
}

Geometry makeCustomSolid(const std::vector<Point>& outer) {
    Geometry g;
    g.type = SectionType::CustomSolid;
    g.outer = outer;
    return g;
}

Geometry makeCustomHollow(const std::vector<Point>& outer,
                          const std::vector<std::vector<Point>>& holes) {
    Geometry g;
    g.type = SectionType::CustomHollow;
    g.outer = outer;
    g.holes = holes;
    return g;
}

std::string sectionName(const Geometry& g) {
    const double big = std::max(g.width, g.height);
    const bool square = big > 0.0 && std::fabs(g.width - g.height) <= 1e-12 * big;
    switch (g.type) {
    case SectionType::CircularSolid:
        return "Circular maciça";
    case SectionType::CircularHollow:
        return "Circular vazada";
    case SectionType::RectangularSolid:
        return square ? "Quadrada maciça" : "Retangular maciça";
    case SectionType::RectangularHollow:
        return square ? "Quadrada vazada" : "Retangular vazada";
    case SectionType::ThinWallClosed:
        return "Seção fechada de parede fina";
    case SectionType::CustomSolid:
        return "Personalizada maciça";
    case SectionType::CustomHollow:
        return "Personalizada vazada";
    }
    return "Desconhecida";
}

double polygonSignedArea(const std::vector<Point>& poly) {
    const size_t n = poly.size();
    if (n < 3) return 0.0;
    double s = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const Point& a = poly[i];
        const Point& b = poly[(i + 1) % n];
        s += a.x * b.y - b.x * a.y;
    }
    return 0.5 * s;
}

double segmentLength(const Point& a, const Point& b) {
    return std::hypot(b.x - a.x, b.y - a.y);
}

double distancePointToSegment(const Point& p, const Point& a, const Point& b) {
    const double dx = b.x - a.x;
    const double dy = b.y - a.y;
    const double len2 = dx * dx + dy * dy;
    if (len2 <= 0.0) return std::hypot(p.x - a.x, p.y - a.y);
    double t = ((p.x - a.x) * dx + (p.y - a.y) * dy) / len2;
    t = std::max(0.0, std::min(1.0, t));
    return std::hypot(p.x - (a.x + t * dx), p.y - (a.y + t * dy));
}

bool pointInPolygon(const Point& p, const std::vector<Point>& poly) {
    const size_t n = poly.size();
    if (n < 3) return false;
    bool inside = false;
    for (size_t i = 0, j = n - 1; i < n; j = i++) {
        const Point& a = poly[i];
        const Point& b = poly[j];
        if (((a.y > p.y) != (b.y > p.y)) &&
            (p.x < (b.x - a.x) * (p.y - a.y) / (b.y - a.y) + a.x))
            inside = !inside;
    }
    return inside;
}

double sectionArea(const Geometry& g) {
    switch (g.type) {
    case SectionType::CircularSolid:
        return kPi * g.outerDiameter * g.outerDiameter / 4.0;
    case SectionType::CircularHollow:
        return kPi * (g.outerDiameter * g.outerDiameter -
                      g.innerDiameter * g.innerDiameter) / 4.0;
    case SectionType::RectangularSolid:
        return g.width * g.height;
    case SectionType::RectangularHollow:
        return g.width * g.height -
               (g.width - 2.0 * g.wallThickness) * (g.height - 2.0 * g.wallThickness);
    case SectionType::ThinWallClosed: {
        const size_t n = g.midline.size();
        double a = 0.0;
        for (size_t i = 0; i < n && i < g.thickness.size(); ++i)
            a += segmentLength(g.midline[i], g.midline[(i + 1) % n]) * g.thickness[i];
        return a;
    }
    case SectionType::CustomSolid:
    case SectionType::CustomHollow:
        return customMoments(g).A;
    }
    return 0.0;
}

Point sectionCentroid(const Geometry& g) {
    Point c;
    if (g.type == SectionType::CustomSolid || g.type == SectionType::CustomHollow) {
        const Moments m = customMoments(g);
        if (m.A > 0.0) {
            c.x = m.Qx / m.A;
            c.y = m.Qy / m.A;
        }
    }
    return c;
}

bool polarMoment(const Geometry& g, double& ip) {
    switch (g.type) {
    case SectionType::CircularSolid:
        ip = kPi * std::pow(g.outerDiameter, 4.0) / 32.0;
        return true;
    case SectionType::CircularHollow:
        ip = kPi * (std::pow(g.outerDiameter, 4.0) - std::pow(g.innerDiameter, 4.0)) / 32.0;
        return true;
    case SectionType::RectangularSolid:
        ip = g.width * g.height * (g.width * g.width + g.height * g.height) / 12.0;
        return true;
    case SectionType::RectangularHollow: {
        const double bi = g.width - 2.0 * g.wallThickness;
        const double hi = g.height - 2.0 * g.wallThickness;
        ip = (g.width * g.height * (g.width * g.width + g.height * g.height) -
              bi * hi * (bi * bi + hi * hi)) / 12.0;
        return true;
    }
    case SectionType::ThinWallClosed:
        return false;
    case SectionType::CustomSolid:
    case SectionType::CustomHollow: {
        const Moments m = customMoments(g);
        if (!(m.A > 0.0)) return false;
        const double cx = m.Qx / m.A;
        const double cy = m.Qy / m.A;
        ip = (m.Ixx + m.Iyy) - m.A * (cx * cx + cy * cy);
        return true;
    }
    }
    return false;
}

} // namespace torq