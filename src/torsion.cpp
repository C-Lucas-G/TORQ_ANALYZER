#include "torsion.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include "calculations.h"
#include "numeric.h"
#include "validation.h"

namespace torq {

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr int kProfileSamples = 101;
constexpr double kPosEps = 1e-9;

void finalize(AnalysisResult& r, const Material& m, const Load& l) {
    r.twistAngleRad = twistAngle(
        l.torque,
        l.length,
        m.G,
        r.torsionConstant
    );

    r.twistAngleDeg =
        r.twistAngleRad * 180.0 / kPi;

    if (m.allowableShear > 0.0) {
        r.allowableChecked = true;
        r.passes = r.tauMax <= m.allowableShear;

        r.safetyFactor = (r.tauMax > 0.0)
            ? m.allowableShear / r.tauMax
            : std::numeric_limits<double>::infinity();
    }
}

// Circular maciça e vazada
void analyzeCircular(
    const Geometry& g,
    const Load& l,
    const std::vector<Point>& pts,
    AnalysisResult& r
) {
    const bool hollow =
        (g.type == SectionType::CircularHollow);

    const double D = g.outerDiameter;
    const double d = hollow ? g.innerDiameter : 0.0;

    const double ro = D / 2.0;
    const double ri = d / 2.0;

    const double T = l.torque;

    const double J = hollow
        ? circularHollowJ(D, d)
        : circularSolidJ(D);

    r.method = hollow
        ? "Torção de Saint-Venant, seção circular vazada: "
          "J = pi (D^4 - d^4)/32, tau = T rho / J, theta = T L / (G J)"
        : "Torção de Saint-Venant, seção circular maciça: "
          "J = pi d^4/32, tau = T rho / J, theta = T L / (G J)";

    r.methodLimitations =
        "Solução exata para barra prismática de seção circular, material linear elástico "
        "e homogêneo, torque constante, seções planas permanecem planas (sem empenamento). "
        "Válida longe dos pontos de aplicação do torque e de variações de seção.";

    r.torsionConstant = J;
    r.hasPolarMoment = true;
    r.polarMoment = J;
    r.area = sectionArea(g);

    r.tauMax = std::fabs(
        circularShear(T, J, ro)
    );

    r.tauMaxLocation =
        "superfície externa (rho = D/2)";

    const double tol = 1e-9 * ro;

    for (const Point& p : pts) {
        PointResult pr;
        pr.position = p;

        const double rho = std::hypot(p.x, p.y);

        if (rho > ro + tol) {
            pr.status = PointStatus::OutsideSection;
            pr.note = "Ponto fora da seção.";

        } else if (hollow && rho < ri - tol) {
            pr.status = PointStatus::InsideHole;
            pr.note = "Ponto no furo (sem material): tensão nula.";

        } else {
            pr.status = PointStatus::InsideMaterial;

            pr.tauZx = -T * p.y / J;
            pr.tauZy = T * p.x / J;

            pr.tau = std::hypot(
                pr.tauZx,
                pr.tauZy
            );
        }

        r.points.push_back(pr);
    }

    for (int i = 0; i < kProfileSamples; ++i) {
        const double s =
            -ro + 2.0 * ro * i / (kProfileSamples - 1);

        const double rho = std::fabs(s);

        const double tau =
            (hollow && rho < ri)
            ? 0.0
            : std::fabs(T) * rho / J;

        r.profileX.push_back({s, tau});
        r.profileY.push_back({s, tau});
    }

    const double rStart = hollow ? ri : 0.0;
    for (int i = 0; i < kProfileSamples; ++i) {
        const double rho =
            rStart + (ro - rStart) * i / (kProfileSamples - 1);
        const double tau = std::fabs(circularShear(T, J, rho));
        r.radialProfile.push_back({rho, tau});
    }
}

// Retangular e quadrada maciça
void analyzeRectSolid(
    const Geometry& g,
    const Load& l,
    const std::vector<Point>& pts,
    AnalysisResult& r
) {
    const double w = g.width;
    const double h = g.height;
    const double T = l.torque;

    r.method =
        "Saint-Venant para seção retangular: função de tensões de Prandtl "
        "(série de Fourier); J = a b^3 [1/3 - 64b/(pi^5 a) soma tanh(n pi a/2b)/n^5]";

    r.methodLimitations =
        "Barra prismática maciça retangular (ou quadrada), material linear elástico. "
        "Seções transversais empenam. A tensão máxima ocorre no ponto médio dos lados "
        "maiores e é nula nos cantos. Séries truncadas em 400 termos (erro desprezível "
        "nos pontos interiores; convergência mais lenta muito próximo dos cantos).";

    r.torsionConstant =
        rectangularTorsionConstant(w, h);

    r.hasPolarMoment =
        polarMoment(g, r.polarMoment);

    r.area = sectionArea(g);

    r.tauMax =
        std::fabs(rectangularMaxShear(T, w, h));

    r.tauMaxLocation =
        "ponto médio dos lados maiores";

    const double tolX = 1e-9 * w;
    const double tolY = 1e-9 * h;

    for (const Point& p : pts) {
        PointResult pr;
        pr.position = p;

        if (
            std::fabs(p.x) > w / 2.0 + tolX ||
            std::fabs(p.y) > h / 2.0 + tolY
        ) {
            pr.status = PointStatus::OutsideSection;
            pr.note = "Ponto fora da seção.";

        } else {
            pr.status = PointStatus::InsideMaterial;

            const double x = std::max(
                -w / 2.0,
                std::min(w / 2.0, p.x)
            );

            const double y = std::max(
                -h / 2.0,
                std::min(h / 2.0, p.y)
            );

            rectangularShearAt(
                T,
                w,
                h,
                x,
                y,
                pr.tauZx,
                pr.tauZy
            );

            pr.tau = std::hypot(
                pr.tauZx,
                pr.tauZy
            );
        }

        r.points.push_back(pr);
    }

    for (int i = 0; i < kProfileSamples; ++i) {
        const double x =
            -w / 2.0 + w * i / (kProfileSamples - 1);

        const double y =
            -h / 2.0 + h * i / (kProfileSamples - 1);

        double zx = 0.0;
        double zy = 0.0;

        rectangularShearAt(
            T, w, h, x, 0.0, zx, zy
        );

        r.profileX.push_back({
            x,
            std::hypot(zx, zy)
        });

        rectangularShearAt(
            T, w, h, 0.0, y, zx, zy
        );

        r.profileY.push_back({
            y,
            std::hypot(zx, zy)
        });
    }
}

// Parede fina fechada (Bredt-Batho)
void analyzeThinWall(
    const Geometry& g,
    const std::vector<Point>& mid,
    const std::vector<double>& th,
    const Load& l,
    const std::vector<Point>& pts,
    AnalysisResult& r
) {
    const bool rectHollow =
        (g.type == SectionType::RectangularHollow);

    ThinWallProps props;

    if (!thinWallProperties(mid, th, props)) {
        r.errors.push_back(
            "Falha ao calcular as propriedades da parede fina."
        );
        return;
    }

    const size_t n = mid.size();

    const double T = l.torque;
    const double Am = props.enclosedArea;

    const double orient =
        (polygonSignedArea(mid) >= 0.0) ? 1.0 : -1.0;

    r.method =
        "Bredt-Batho (seção fechada de parede fina, uma célula): "
        "tau = T/(2 Am t), J = 4 Am^2 / integral(ds/t)";

    r.methodLimitations =
        "Válido para tubo fechado de uma célula com paredes finas em relação às demais "
        "dimensões. A tensão é considerada uniforme na espessura e constante em cada lado; "
        "concentrações de tensão em cantos não são consideradas. Seções abertas e "
        "multicelulares não são suportadas. Am é a área limitada pela linha média.";

    r.torsionConstant = props.J;
    r.enclosedArea = Am;
    r.area = sectionArea(g);

    r.hasPolarMoment =
        polarMoment(g, r.polarMoment);

    r.wallStress.resize(n);

    double tmax = -1.0;
    size_t imax = 0;
    double thMax = 0.0;

    for (size_t i = 0; i < n; ++i) {
        const double tau = std::fabs(
            thinWallShear(T, Am, th[i])
        );

        r.wallStress[i] = tau;
        thMax = std::max(thMax, th[i]);

        if (tau > tmax) {
            tmax = tau;
            imax = i;
        }
    }

    r.tauMax = tmax;

    if (rectHollow) {
        r.tauMaxLocation =
            "todas as paredes (espessura uniforme)";
    } else {
        r.tauMaxLocation =
            "lado " + std::to_string(imax + 1) +
            " (parede de menor espessura, t = " +
            std::to_string(th[imax]) + ")";
    }

    if (rectHollow) {
        const double ratio =
            g.wallThickness / std::min(g.width, g.height);

        if (ratio > 0.1) {
            r.warnings.push_back(
                "Parede relativamente grossa (t / menor dimensão = " +
                std::to_string(ratio) +
                " > 0,10): a teoria de parede fina perde precisão."
            );
        }

    } else {
        const double ratio =
            thMax / std::sqrt(Am);

        if (ratio > 0.1) {
            r.warnings.push_back(
                "Espessura grande em relação à seção (t_max / raiz(Am) = " +
                std::to_string(ratio) +
                " > 0,10): a teoria de parede fina perde precisão."
            );
        }
    }

    r.warnings.push_back(
        "Concentração de tensão em cantos reentrantes não é considerada."
    );

    double scale = 1e-12;

    for (const Point& p : mid) {
        scale = std::max(
            scale,
            std::max(std::fabs(p.x), std::fabs(p.y))
        );
    }

    const double tol = 1e-9 * scale;

    for (const Point& p : pts) {
        PointResult pr;
        pr.position = p;

        int best = 0;

        double bestDist =
            std::numeric_limits<double>::infinity();

        for (size_t i = 0; i < n; ++i) {
            const double d = distancePointToSegment(
                p,
                mid[i],
                mid[(i + 1) % n]
            );

            if (d < bestDist) {
                bestDist = d;
                best = static_cast<int>(i);
            }
        }

        pr.wallIndex = best;

        if (rectHollow) {
            const double hw = g.width / 2.0;
            const double hh = g.height / 2.0;
            const double t = g.wallThickness;

            const bool inOuter =
                std::fabs(p.x) <= hw + tol &&
                std::fabs(p.y) <= hh + tol;

            const bool inInner =
                std::fabs(p.x) < hw - t - tol &&
                std::fabs(p.y) < hh - t - tol;

            if (!inOuter) {
                pr.status = PointStatus::OutsideSection;
                pr.note = "Ponto fora da seção.";

            } else if (inInner) {
                pr.status = PointStatus::InsideHole;
                pr.note =
                    "Ponto no vazio interno (sem material): tensão nula.";

            } else {
                pr.status = PointStatus::InsideMaterial;
            }

        } else {
            if (bestDist <= th[best] / 2.0 + tol) {
                pr.status = PointStatus::InsideMaterial;
            } else {
                pr.status = PointStatus::NotOnWall;
                pr.note =
                    "O ponto não pertence à parede (distância à linha média maior que t/2): "
                    "tensão não definida.";
            }
        }

        if (pr.status == PointStatus::InsideMaterial) {
            const Point& a = mid[best];
            const Point& b = mid[(best + 1) % n];

            const double len = segmentLength(a, b);

            const double dx = (b.x - a.x) / len;
            const double dy = (b.y - a.y) / len;

            const double q =
                thinWallShear(T, Am, th[best]) * orient;

            pr.tauZx = q * dx;
            pr.tauZy = q * dy;

            pr.tau = std::fabs(
                thinWallShear(T, Am, th[best])
            );
        }

        r.points.push_back(pr);
    }
}

int countReentrantCorners(
    const std::vector<std::vector<Point>>& loops
) {
    int count = 0;

    for (size_t k = 0; k < loops.size(); ++k) {
        const std::vector<Point>& poly = loops[k];
        const size_t n = poly.size();

        const double orient =
            (polygonSignedArea(poly) >= 0.0) ? 1.0 : -1.0;

        for (size_t i = 0; i < n; ++i) {
            const Point& a = poly[(i + n - 1) % n];
            const Point& b = poly[i];
            const Point& c = poly[(i + 1) % n];

            const double ux = b.x - a.x;
            const double uy = b.y - a.y;

            const double vx = c.x - b.x;
            const double vy = c.y - b.y;

            const double turn =
                std::atan2(
                    ux * vy - uy * vx,
                    ux * vx + uy * vy
                ) * orient;

            const bool reentrant =
                (k == 0)
                ? (turn < -0.1745)
                : (turn > 0.1745);

            if (reentrant) {
                ++count;
            }
        }
    }

    return count;
}

// Numérico: seção qualquer (maciça/vazada) e retangular vazada grossa
void analyzeNumeric(
    const Geometry& g,
    const std::vector<std::vector<Point>>& loops,
    const Load& l,
    const std::vector<Point>& pts,
    int resolution,
    bool thickRectHollow,
    AnalysisResult& r
) {
    PrandtlSolver solver(loops, resolution);

    std::string err;

    if (!solver.solve(err)) {
        r.errors.push_back(err);
        return;
    }

    const double T = l.torque;
    const double J = solver.torsionConstant();
    const double k = std::fabs(T) / J;

    r.numerical = true;
    r.gridCellSize = solver.cellSize();
    r.gridNodes = solver.nodeCount();

    r.method = thickRectHollow
        ? "Seção retangular vazada de parede grossa: função de tensões de Prandtl resolvida "
          "numericamente (volumes finitos, malha regular, gradientes conjugados, condição de "
          "circulação no furo)"
        : "Função de tensões de Prandtl resolvida numericamente (volumes finitos, malha "
          "regular, gradientes conjugados; furos com condição de circulação). "
          "J = 2 integral(phi dA) + 2 soma(c_k A_k)";

    r.methodLimitations =
        "Solução numérica aproximada: o erro diminui ao refinar a malha. Seção prismática, "
        "material linear elástico, empenamento livre. Perto do contorno, a tensão em pontos "
        "interiores tende a ser subestimada; a tensão máxima usa extrapolação até o contorno. "
        "Em cantos reentrantes a tensão teórica é infinita e o valor numérico depende da "
        "malha. Pontos exatamente sobre o contorno podem ser classificados como fora da "
        "seção: use pontos ligeiramente internos.";

    r.torsionConstant = J;
    r.area = sectionArea(g);

    r.hasPolarMoment =
        polarMoment(g, r.polarMoment);

    r.tauMax = k * solver.maxGradient();

    const Point loc = solver.maxGradientLocation();

    r.tauMaxLocation =
        "contorno do material, próximo de (" +
        std::to_string(loc.x) + "; " +
        std::to_string(loc.y) + ")";

    r.warnings.push_back(
        "Resultado numérico (malha com " +
        std::to_string(r.gridNodes) +
        " nós, célula = " +
        std::to_string(r.gridCellSize) +
        "): a precisão depende da resolução da malha."
    );

    if (r.gridNodes < 500) {
        r.warnings.push_back(
            "Malha grossa (menos de 500 nós): aumente a resolução."
        );
    }

    const int reentrant =
        countReentrantCorners(loops);

    if (reentrant > 0) {
        r.warnings.push_back(
            "A seção possui " +
            std::to_string(reentrant) +
            " canto(s) reentrante(s): a tensão teórica nesses cantos é infinita, então o "
            "valor numérico de tau_max depende da malha e não deve ser usado como valor "
            "de projeto sem raio de concordância."
        );
    }

    for (const Point& p : pts) {
        PointResult pr;
        pr.position = p;

        if (!solver.pointInMaterial(p)) {
            if (pointInPolygon(p, loops[0])) {
                pr.status = PointStatus::InsideHole;
                pr.note =
                    "Ponto no furo (sem material): tensão nula.";
            } else {
                pr.status = PointStatus::OutsideSection;
                pr.note = "Ponto fora da seção.";
            }

        } else {
            double dpdx = 0.0;
            double dpdy = 0.0;

            if (solver.gradientAt(p, dpdx, dpdy)) {
                pr.status = PointStatus::InsideMaterial;

                pr.tauZx = (T / J) * dpdy;
                pr.tauZy = -(T / J) * dpdx;

                pr.tau = std::hypot(
                    pr.tauZx,
                    pr.tauZy
                );

            } else {
                pr.status = PointStatus::OutsideSection;
                pr.note =
                    "Não foi possível avaliar a tensão neste ponto com a malha atual.";
            }
        }

        r.points.push_back(pr);
    }

    double minx = std::numeric_limits<double>::infinity();
    double maxx = -minx;
    double miny = minx;
    double maxy = -minx;

    for (const Point& p : loops[0]) {
        minx = std::min(minx, p.x);
        maxx = std::max(maxx, p.x);

        miny = std::min(miny, p.y);
        maxy = std::max(maxy, p.y);
    }

    const Point c = sectionCentroid(g);

    for (int i = 0; i < kProfileSamples; ++i) {
        const double f =
            static_cast<double>(i) / (kProfileSamples - 1);

        double gx = 0.0;
        double gy = 0.0;

        Point px;
        px.x = minx + (maxx - minx) * f;
        px.y = c.y;

        double tauX = 0.0;

        if (solver.gradientAt(px, gx, gy)) {
            tauX = k * std::hypot(gx, gy);
        }

        r.profileX.push_back({px.x, tauX});

        Point py;
        py.x = c.x;
        py.y = miny + (maxy - miny) * f;

        double tauY = 0.0;

        if (solver.gradientAt(py, gx, gy)) {
            tauY = k * std::hypot(gx, gy);
        }

        r.profileY.push_back({py.y, tauY});
    }
}

const ShaftSegment* findSegmentAt(
    const std::vector<ShaftSegment>& segments,
    double pos
) {
    for (const ShaftSegment& seg : segments) {
        if (pos >= seg.startPos - kPosEps && pos <= seg.endPos + kPosEps) {
            return &seg;
        }
    }
    return nullptr;
}

std::vector<ShaftSegment> buildAutoSegments(
    const std::vector<ShaftSegment>& baseSegments,
    const std::vector<PointTorque>& torques,
    const ShaftBuildOptions& opts,
    std::vector<std::string>& errors
) {
    std::vector<ShaftSegment> source = baseSegments;

    if (source.empty()) {
        if (!(opts.totalLength > 0.0) || !std::isfinite(opts.totalLength)) {
            errors.push_back(
                "Informe trechos (segments) ou um comprimento total válido (totalLength > 0)."
            );
            return {};
        }

        ShaftSegment single;
        single.startPos = 0.0;
        single.endPos = opts.totalLength;
        single.geometry = opts.defaultGeometry;
        single.material = opts.defaultMaterial;
        single.queryPoints = opts.defaultQueryPoints;
        single.gridResolution = opts.defaultGridResolution;
        source.push_back(std::move(single));
    }

    const double minPos = source.front().startPos;
    const double maxPos = source.back().endPos;

    for (const PointTorque& pt : torques) {
        if (!std::isfinite(pt.position) || !std::isfinite(pt.torque)) {
            errors.push_back("Há torque com posição ou valor não finito.");
            return {};
        }
        if (pt.position < minPos - kPosEps || pt.position > maxPos + kPosEps) {
            errors.push_back(
                "Há um torque aplicado fora do comprimento do eixo."
            );
            return {};
        }
    }

    if (!opts.splitAtTorques || torques.empty()) {
        return source;
    }

    std::vector<double> cuts;
    for (const ShaftSegment& seg : source) {
        cuts.push_back(seg.startPos);
        cuts.push_back(seg.endPos);
    }
    for (const PointTorque& pt : torques) {
        cuts.push_back(pt.position);
    }

    std::sort(cuts.begin(), cuts.end());

    std::vector<double> uniqueCuts;
    for (double c : cuts) {
        if (uniqueCuts.empty() || std::fabs(c - uniqueCuts.back()) > kPosEps) {
            uniqueCuts.push_back(c);
        }
    }

    std::vector<ShaftSegment> split;
    for (std::size_t i = 0; i + 1 < uniqueCuts.size(); ++i) {
        const double a = uniqueCuts[i];
        const double b = uniqueCuts[i + 1];
        if (b - a <= kPosEps) {
            continue;
        }

        const double mid = 0.5 * (a + b);
        const ShaftSegment* parent = findSegmentAt(source, mid);
        if (!parent) {
            continue;
        }

        ShaftSegment piece = *parent;
        piece.startPos = a;
        piece.endPos = b;
        split.push_back(std::move(piece));
    }

    return split;
}

} // namespace

AnalysisResult TorsionEngine::analyze(
    const Geometry& g,
    const Material& m,
    const Load& l,
    const std::vector<Point>& queryPoints,
    int gridResolution
) {
    AnalysisResult r;

    r.sectionName = sectionName(g);
    r.materialName = m.name;

    auto append = [&r](const std::vector<std::string>& v) {
        r.errors.insert(
            r.errors.end(),
            v.begin(),
            v.end()
        );
    };

    append(validateGeometry(g));
    append(validateMaterial(m));
    append(validateLoad(l));
    append(validatePoints(queryPoints));

    if (gridResolution < 20 || gridResolution > 800) {
        r.errors.push_back(
            "A resolução da malha deve estar entre 20 e 800."
        );
    }

    if (!r.errors.empty()) {
        return r;
    }

    switch (g.type) {
    case SectionType::CircularSolid:
    case SectionType::CircularHollow:
        analyzeCircular(g, l, queryPoints, r);
        break;

    case SectionType::RectangularSolid:
        analyzeRectSolid(g, l, queryPoints, r);
        break;

    case SectionType::RectangularHollow: {
        const double ratio =
            g.wallThickness / std::min(g.width, g.height);

        if (ratio > 0.1) {
            const double hw = g.width / 2.0;
            const double hh = g.height / 2.0;
            const double t = g.wallThickness;

            std::vector<Point> outer;
            outer.push_back({-hw, -hh});
            outer.push_back({hw, -hh});
            outer.push_back({hw, hh});
            outer.push_back({-hw, hh});

            std::vector<Point> inner;
            inner.push_back({-(hw - t), -(hh - t)});
            inner.push_back({hw - t, -(hh - t)});
            inner.push_back({hw - t, hh - t});
            inner.push_back({-(hw - t), hh - t});

            std::vector<std::vector<Point>> loops;
            loops.push_back(outer);
            loops.push_back(inner);

            analyzeNumeric(
                g,
                loops,
                l,
                queryPoints,
                gridResolution,
                true,
                r
            );

        } else {
            const double bm = g.width - g.wallThickness;
            const double hm = g.height - g.wallThickness;

            std::vector<Point> mid;
            mid.push_back({-bm / 2.0, -hm / 2.0});
            mid.push_back({bm / 2.0, -hm / 2.0});
            mid.push_back({bm / 2.0, hm / 2.0});
            mid.push_back({-bm / 2.0, hm / 2.0});

            const std::vector<double> th(
                4,
                g.wallThickness
            );

            analyzeThinWall(
                g,
                mid,
                th,
                l,
                queryPoints,
                r
            );
        }

        break;
    }

    case SectionType::ThinWallClosed:
        analyzeThinWall(
            g,
            g.midline,
            g.thickness,
            l,
            queryPoints,
            r
        );
        break;

    case SectionType::CustomSolid:
    case SectionType::CustomHollow: {
        std::vector<std::vector<Point>> loops;
        loops.push_back(g.outer);

        if (g.type == SectionType::CustomHollow) {
            for (const std::vector<Point>& hole : g.holes) {
                loops.push_back(hole);
            }
        }

        analyzeNumeric(
            g,
            loops,
            l,
            queryPoints,
            gridResolution,
            false,
            r
        );

        break;
    }
    }

    if (!r.errors.empty()) {
        return r;
    }

    finalize(r, m, l);

    r.valid = true;

    return r;
}

ShaftAnalysisResult TorsionEngine::analyzeShaft(
    const std::vector<ShaftSegment>& segments,
    std::vector<PointTorque> torques,
    const ShaftBuildOptions& options
) {
    ShaftAnalysisResult out;

    std::vector<ShaftSegment> workSegments =
        buildAutoSegments(segments, torques, options, out.errors);

    if (!out.errors.empty()) {
        return out;
    }

    if (workSegments.empty()) {
        out.errors.push_back(
            "O eixo precisa conter pelo menos um trecho válido."
        );
        return out;
    }

    std::sort(
        torques.begin(),
        torques.end(),
        [](const PointTorque& a, const PointTorque& b) {
            return a.position < b.position;
        }
    );

    double totalExternalTorque = 0.0;
    for (const PointTorque& pt : torques) {
        totalExternalTorque += pt.torque;
    }
    if (std::fabs(totalExternalTorque) > 1e-6) {
        out.warnings.push_back(
            "A soma dos torques externos aplicados não é nula (desequilíbrio = " +
            std::to_string(totalExternalTorque) +
            " N·m): verifique se falta algum torque ou reação de engaste."
        );
    }

    double maxTau = -1.0;

    for (std::size_t i = 0; i < workSegments.size(); ++i) {
        const ShaftSegment& seg = workSegments[i];
        const double len = seg.endPos - seg.startPos;

        if (!(len > 0.0)) {
            out.errors.push_back(
                "Trecho " + std::to_string(i + 1) +
                " possui comprimento inválido (endPos deve ser maior que startPos)."
            );
            continue;
        }

        const double midPos = seg.startPos + 0.5 * len;
        double internalTorque = 0.0;

        for (const PointTorque& pt : torques) {
            if (pt.position <= midPos + kPosEps) {
                internalTorque += pt.torque;
            }
        }

        Load segLoad;
        segLoad.torque = internalTorque;
        segLoad.length = len;

        AnalysisResult res = TorsionEngine::analyze(
            seg.geometry,
            seg.material,
            segLoad,
            seg.queryPoints,
            seg.gridResolution
        );

        if (!res.valid) {
            out.errors.push_back(
                "Falha na análise do trecho " + std::to_string(i + 1) + ":"
            );
            out.errors.insert(
                out.errors.end(),
                res.errors.begin(),
                res.errors.end()
            );
            continue;
        }

        out.warnings.insert(
            out.warnings.end(),
            res.warnings.begin(),
            res.warnings.end()
        );

        out.totalTwistAngleRad += res.twistAngleRad;

        if (res.tauMax > maxTau) {
            maxTau = res.tauMax;
            out.maxShearStress = res.tauMax;
            out.maxShearSegmentIndex = i;
            out.maxShearLocation =
                "Trecho " + std::to_string(i + 1) +
                " (" + res.tauMaxLocation + ")";
        }

        SegmentResult segRes;
        segRes.startPos = seg.startPos;
        segRes.endPos = seg.endPos;
        segRes.length = len;
        segRes.internalTorque = internalTorque;
        segRes.analysis = std::move(res);

        out.segments.push_back(std::move(segRes));
    }

    if (!out.errors.empty()) {
        return out;
    }

    out.totalTwistAngleDeg =
        out.totalTwistAngleRad * 180.0 / kPi;

    out.valid = true;

    return out;
}

} // namespace torq