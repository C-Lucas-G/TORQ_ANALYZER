#include "validation.h"
#include <algorithm>
#include <cmath>

namespace torq {

bool isFinite(double v) {
    return std::isfinite(v);
}

bool isPositiveFinite(double v) {
    return std::isfinite(v) && v > 0.0;
}

namespace {

double cross(const Point& o, const Point& a, const Point& b) {
    return (a.x - o.x) * (b.y - o.y) -
           (a.y - o.y) * (b.x - o.x);
}

bool onSegment(const Point& a, const Point& b, const Point& p) {
    return std::min(a.x, b.x) <= p.x &&
           p.x <= std::max(a.x, b.x) &&
           std::min(a.y, b.y) <= p.y &&
           p.y <= std::max(a.y, b.y);
}

bool segmentsIntersect(
    const Point& p1,
    const Point& p2,
    const Point& p3,
    const Point& p4
) {
    const double d1 = cross(p3, p4, p1);
    const double d2 = cross(p3, p4, p2);
    const double d3 = cross(p1, p2, p3);
    const double d4 = cross(p1, p2, p4);

    if (
        ((d1 > 0 && d2 < 0) || (d1 < 0 && d2 > 0)) &&
        ((d3 > 0 && d4 < 0) || (d3 < 0 && d4 > 0))
    ) {
        return true;
    }

    if (d1 == 0 && onSegment(p3, p4, p1)) return true;
    if (d2 == 0 && onSegment(p3, p4, p2)) return true;
    if (d3 == 0 && onSegment(p1, p2, p3)) return true;
    if (d4 == 0 && onSegment(p1, p2, p4)) return true;

    return false;
}

bool loopSelfIntersects(const std::vector<Point>& poly) {
    const size_t n = poly.size();

    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            if (j == i + 1 || (i == 0 && j == n - 1)) {
                continue;
            }

            if (segmentsIntersect(
                poly[i],
                poly[(i + 1) % n],
                poly[j],
                poly[(j + 1) % n]
            )) {
                return true;
            }
        }
    }

    return false;
}

bool loopsIntersect(
    const std::vector<Point>& a,
    const std::vector<Point>& b
) {
    for (size_t i = 0; i < a.size(); ++i) {
        for (size_t j = 0; j < b.size(); ++j) {
            if (segmentsIntersect(
                a[i],
                a[(i + 1) % a.size()],
                b[j],
                b[(j + 1) % b.size()]
            )) {
                return true;
            }
        }
    }

    return false;
}

bool checkLoop(
    const std::vector<Point>& poly,
    const std::string& name,
    std::vector<std::string>& e
) {
    const size_t n = poly.size();

    if (n < 3) {
        e.push_back(
            name + ": são necessários pelo menos 3 vértices."
        );
        return false;
    }

    for (const Point& p : poly) {
        if (!isFinite(p.x) || !isFinite(p.y)) {
            e.push_back(
                name + ": as coordenadas devem ser números finitos."
            );
            return false;
        }
    }

    for (size_t i = 0; i < n; ++i) {
        if (!(segmentLength(
            poly[i],
            poly[(i + 1) % n]
        ) > 0.0)) {
            e.push_back(
                name + ": há vértices consecutivos coincidentes."
            );
            return false;
        }
    }

    if (!(std::fabs(polygonSignedArea(poly)) > 0.0)) {
        e.push_back(
            name + ": o contorno não delimita uma área."
        );
        return false;
    }

    if (loopSelfIntersects(poly)) {
        e.push_back(
            name + ": o contorno se cruza (deve ser um polígono simples)."
        );
        return false;
    }

    return true;
}

} // namespace

std::vector<std::string> validateGeometry(const Geometry& g) {
    std::vector<std::string> e;

    switch (g.type) {
    case SectionType::CircularSolid: {
        if (!isPositiveFinite(g.outerDiameter)) {
            e.push_back(
                "O diâmetro deve ser positivo e finito."
            );
        }
        break;
    }

    case SectionType::CircularHollow: {
        const bool okD = isPositiveFinite(g.outerDiameter);
        const bool okd = isPositiveFinite(g.innerDiameter);

        if (!okD) {
            e.push_back(
                "O diâmetro externo deve ser positivo e finito."
            );
        }

        if (!okd) {
            e.push_back(
                "O diâmetro interno deve ser positivo e finito."
            );
        }

        if (okD && okd && g.innerDiameter >= g.outerDiameter) {
            e.push_back(
                "O diâmetro interno deve ser menor que o diâmetro externo."
            );
        }

        break;
    }

    case SectionType::RectangularSolid: {
        if (!isPositiveFinite(g.width)) {
            e.push_back(
                "A largura deve ser positiva e finita."
            );
        }

        if (!isPositiveFinite(g.height)) {
            e.push_back(
                "A altura deve ser positiva e finita."
            );
        }

        break;
    }

    case SectionType::RectangularHollow: {
        const bool okW = isPositiveFinite(g.width);
        const bool okH = isPositiveFinite(g.height);
        const bool okT = isPositiveFinite(g.wallThickness);

        if (!okW) {
            e.push_back(
                "A largura externa deve ser positiva e finita."
            );
        }

        if (!okH) {
            e.push_back(
                "A altura externa deve ser positiva e finita."
            );
        }

        if (!okT) {
            e.push_back(
                "A espessura da parede deve ser positiva e finita."
            );
        }

        if (
            okW && okH && okT &&
            2.0 * g.wallThickness >= std::min(g.width, g.height)
        ) {
            e.push_back(
                "A espessura da parede deve ser menor que metade da menor dimensão externa."
            );
        }

        break;
    }

    case SectionType::ThinWallClosed: {
        const size_t n = g.midline.size();

        if (n >= 3 && g.thickness.size() != n) {
            e.push_back(
                "É necessária uma espessura para cada lado da linha média."
            );
            break;
        }

        if (!checkLoop(g.midline, "Linha média", e)) {
            break;
        }

        for (double t : g.thickness) {
            if (!isPositiveFinite(t)) {
                e.push_back(
                    "Todas as espessuras devem ser positivas e finitas."
                );
                break;
            }
        }

        break;
    }

    case SectionType::CustomSolid:
    case SectionType::CustomHollow: {
        const bool outerOk =
            checkLoop(g.outer, "Contorno externo", e);

        if (g.type == SectionType::CustomSolid) {
            if (!g.holes.empty()) {
                e.push_back(
                    "A seção maciça não admite furos: use a seção vazada."
                );
            }
            break;
        }

        if (g.holes.empty()) {
            e.push_back(
                "A seção vazada precisa de pelo menos um furo."
            );
            break;
        }

        bool holesOk = true;

        for (size_t k = 0; k < g.holes.size(); ++k) {
            if (!checkLoop(
                g.holes[k],
                "Furo " + std::to_string(k + 1),
                e
            )) {
                holesOk = false;
            }
        }

        if (!outerOk || !holesOk) {
            break;
        }

        for (size_t k = 0; k < g.holes.size(); ++k) {
            const std::string name =
                "Furo " + std::to_string(k + 1);

            if (loopsIntersect(g.outer, g.holes[k])) {
                e.push_back(
                    name + " cruza ou toca o contorno externo."
                );
                continue;
            }

            bool allInside = true;

            for (const Point& p : g.holes[k]) {
                if (!pointInPolygon(p, g.outer)) {
                    allInside = false;
                }
            }

            if (!allInside) {
                e.push_back(
                    name + " deve estar inteiramente dentro do contorno externo."
                );
            }
        }

        for (size_t a = 0; a < g.holes.size(); ++a) {
            for (size_t b = a + 1; b < g.holes.size(); ++b) {
                const std::string name =
                    "Furos " + std::to_string(a + 1) +
                    " e " + std::to_string(b + 1);

                if (loopsIntersect(g.holes[a], g.holes[b])) {
                    e.push_back(
                        name + " se cruzam ou se tocam."
                    );
                } else if (
                    pointInPolygon(g.holes[b][0], g.holes[a]) ||
                    pointInPolygon(g.holes[a][0], g.holes[b])
                ) {
                    e.push_back(
                        name + ": um furo está dentro do outro."
                    );
                }
            }
        }

        break;
    }
    }

    return e;
}

std::vector<std::string> validateMaterial(const Material& m) {
    std::vector<std::string> e;

    if (!isPositiveFinite(m.G)) {
        e.push_back(
            "O módulo de elasticidade transversal G deve ser positivo e finito."
        );
    }

    if (!isPositiveFinite(m.allowableShear)) {
        e.push_back(
            "A tensão admissível deve ser positiva e finita."
        );
    }

    return e;
}

std::vector<std::string> validateLoad(const Load& l) {
    std::vector<std::string> e;

    if (!isFinite(l.torque) || l.torque == 0.0) {
        e.push_back(
            "O torque deve ser finito e diferente de zero."
        );
    }

    if (!isPositiveFinite(l.length)) {
        e.push_back(
            "O comprimento da barra deve ser positivo e finito."
        );
    }

    return e;
}

std::vector<std::string> validatePoints(const std::vector<Point>& pts) {
    std::vector<std::string> e;

    for (size_t i = 0; i < pts.size(); ++i) {
        if (!isFinite(pts[i].x) || !isFinite(pts[i].y)) {
            e.push_back(
                "As coordenadas do ponto " +
                std::to_string(i + 1) +
                " devem ser números finitos."
            );
        }
    }

    return e;
}

} // namespace torq