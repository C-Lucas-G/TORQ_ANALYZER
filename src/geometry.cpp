#include "geometry.h"
#include <algorithm>
#include <cmath>

namespace torq {

namespace {

constexpr double kPi = 3.14159265358979323846;

struct Moments {
    double A = 0.0;
    double Qx = 0.0;
    double Qy = 0.0;
    double Ixx = 0.0;
    double Iyy = 0.0;
};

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

        m.Ixx += (
            a.y * a.y +
            a.y * b.y +
            b.y * b.y
        ) * c / 12.0;

        m.Iyy += (
            a.x * a.x +
            a.x * b.x +
            b.x * b.x
        ) * c / 12.0;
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

Geometry makeSquareSolid(double a) {
    return makeRectangularSolid(a, a);
}

Geometry makeSquareHollow(double a, double t) {
    return makeRectangularHollow(a, a, t);
}

Geometry makeThinWallClosed(
    const std::vector<Point>& midline,
    const std::vector<double>& thickness
) {
    Geometry g;
    g.type = SectionType::ThinWallClosed;
    g.midline = midline;
    g.thickness = thickness;
    return g;
}

Geometry makeThinWallClosedUniform(
    const std::vector<Point>& midline,
    double t
) {
    return makeThinWallClosed(
        midline,
        std::vector<double>(midline.size(), t)
    );
}

Geometry makeCustomSolid(const std::vector<Point>& outer) {
    Geometry g;
    g.type = SectionType::CustomSolid;
    g.outer = outer;
    return g;
}

Geometry makeCustomHollow(
    const std::vector<Point>& outer,
    const std::vector<std::vector<Point>>& holes
) {
    Geometry g;
    g.type = SectionType::CustomHollow;
    g.outer = outer;
    g.holes = holes;
    return g;
}

std::string sectionName(const Geometry& g) {
    switch (g.type) {
    case SectionType::CircularSolid:
        return "Circular macica";

    case SectionType::CircularHollow:
        return "Circular vazada";

    case SectionType::RectangularSolid:
        return "Retangular macica";

    case SectionType::RectangularHollow:
        return "Retangular vazada";

    case SectionType::ThinWallClosed:
        return "Parede fina fechada";

    case SectionType::CustomSolid:
        return "Poligonal macica";

    case SectionType::CustomHollow:
        return "Poligonal vazada";
    }

    return "Desconhecida";
}

double polygonSignedArea(const std::vector<Point>& poly) {
    double area = 0.0;

    if (poly.size() < 3) {
        return 0.0;
    }

    for (size_t i = 0; i < poly.size(); ++i) {
        const Point& a = poly[i];
        const Point& b = poly[(i + 1) % poly.size()];

        area += a.x * b.y - b.x * a.y;
    }

    return area / 2.0;
}

double segmentLength(const Point& a, const Point& b) {
    return std::hypot(b.x - a.x, b.y - a.y);
}

double distancePointToSegment(
    const Point& p,
    const Point& a,
    const Point& b
) {
    const double dx = b.x - a.x;
    const double dy = b.y - a.y;

    const double length2 = dx * dx + dy * dy;

    if (length2 <= 0.0) {
        return std::hypot(p.x - a.x, p.y - a.y);
    }

    const double t = std::clamp(
        ((p.x - a.x) * dx + (p.y - a.y) * dy) / length2,
        0.0,
        1.0
    );

    const double px = a.x + t * dx;
    const double py = a.y + t * dy;

    return std::hypot(p.x - px, p.y - py);
}

bool pointInPolygon(
    const Point& p,
    const std::vector<Point>& poly
) {
    bool inside = false;

    const size_t n = poly.size();

    if (n < 3) {
        return false;
    }

    for (size_t i = 0, j = n - 1; i < n; j = i++) {
        const Point& a = poly[i];
        const Point& b = poly[j];

        const bool intersect =
            ((a.y > p.y) != (b.y > p.y)) &&
            (p.x < (b.x - a.x) * (p.y - a.y) /
                (b.y - a.y) + a.x);

        if (intersect) {
            inside = !inside;
        }
    }

    return inside;
}

double sectionArea(const Geometry& g) {
    switch (g.type) {
    case SectionType::CircularSolid:
        return kPi * g.outerDiameter * g.outerDiameter / 4.0;

    case SectionType::CircularHollow:
        return kPi * (
            g.outerDiameter * g.outerDiameter -
            g.innerDiameter * g.innerDiameter
        ) / 4.0;

    case SectionType::RectangularSolid:
        return g.width * g.height;

    case SectionType::RectangularHollow:
        return g.width * g.height -
            (g.width - 2.0 * g.wallThickness) *
            (g.height - 2.0 * g.wallThickness);

    case SectionType::ThinWallClosed: {
        double area = 0.0;

        for (size_t i = 0; i < g.midline.size(); ++i) {
            const Point& a = g.midline[i];
            const Point& b =
                g.midline[(i + 1) % g.midline.size()];

            area += a.x * b.y - b.x * a.y;
        }

        return std::abs(area) / 2.0;
    }

    case SectionType::CustomSolid:
    case SectionType::CustomHollow:
        return customMoments(g).A;
    }

    return 0.0;
}

Point sectionCentroid(const Geometry& g) {
    switch (g.type) {
    case SectionType::CircularSolid:
    case SectionType::CircularHollow:
    case SectionType::RectangularSolid:
    case SectionType::RectangularHollow:
        return {0.0, 0.0};

    case SectionType::ThinWallClosed: {
        double area2 = 0.0;
        double cx = 0.0;
        double cy = 0.0;

        const size_t n = g.midline.size();

        for (size_t i = 0; i < n; ++i) {
            const Point& a = g.midline[i];
            const Point& b = g.midline[(i + 1) % n];

            const double c = a.x * b.y - b.x * a.y;

            area2 += c;
            cx += (a.x + b.x) * c;
            cy += (a.y + b.y) * c;
        }

        if (std::abs(area2) < 1e-15) {
            return {0.0, 0.0};
        }

        return {
            cx / (3.0 * area2),
            cy / (3.0 * area2)
        };
    }

    case SectionType::CustomSolid:
    case SectionType::CustomHollow: {
        const Moments m = customMoments(g);

        if (std::abs(m.A) < 1e-15) {
            return {0.0, 0.0};
        }

        return {
            m.Qx / m.A,
            m.Qy / m.A
        };
    }
    }

    return {0.0, 0.0};
}

bool polarMoment(const Geometry& g, double& ip) {
    constexpr double pi = 3.14159265358979323846;

    switch (g.type) {
    case SectionType::CircularSolid:
        ip = pi * std::pow(g.outerDiameter, 4) / 32.0;
        return true;

    case SectionType::CircularHollow:
        ip = pi * (
            std::pow(g.outerDiameter, 4) -
            std::pow(g.innerDiameter, 4)
        ) / 32.0;
        return true;

    case SectionType::RectangularSolid:
    case SectionType::RectangularHollow:
    case SectionType::CustomSolid:
    case SectionType::CustomHollow:
    case SectionType::ThinWallClosed:
        return false;
    }

    return false;
}

} // namespace torq