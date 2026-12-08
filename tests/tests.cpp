#include <cmath>
#include <iostream>
#include <limits>
#include <vector>
#include "calculations.h"
#include "geometry.h"
#include "torsion.h"
#include "validation.h"

static int failures = 0;

#define CHECK(cond)                                                        \
    do {                                                                   \
        if (!(cond)) {                                                     \
            std::cerr << "FALHOU: " #cond " (linha " << __LINE__ << ")\n"; \
            ++failures;                                                    \
        }                                                                  \
    } while (0)

#define CHECK_NEAR(actual, expected, tol)                                          \
    do {                                                                           \
        const double a_ = (actual);                                                \
        const double e_ = (expected);                                              \
        if (!(std::fabs(a_ - e_) <= (tol))) {                                      \
            std::cerr << "FALHOU: " #actual " = " << a_ << ", esperado " << e_     \
                      << " (linha " << __LINE__ << ")\n";                          \
            ++failures;                                                            \
        }                                                                          \
    } while (0)

static torq::Material steel() {
    torq::Material m;
    m.name = "Aço";
    m.G = 80000.0;
    m.allowableShear = 100.0;
    return m;
}

static torq::Load load(double T, double L) {
    torq::Load l;
    l.torque = T;
    l.length = L;
    return l;
}

static std::vector<torq::Point> circle(double R, int n) {
    std::vector<torq::Point> pts;

    for (int i = 0; i < n; ++i) {
        const double a =
            2.0 * 3.14159265358979323846 * i / n;

        torq::Point p;
        p.x = R * std::cos(a);
        p.y = R * std::sin(a);

        pts.push_back(p);
    }

    return pts;
}

static std::vector<torq::Point> square(double a) {
    std::vector<torq::Point> pts;

    pts.push_back({-a / 2.0, -a / 2.0});
    pts.push_back({a / 2.0, -a / 2.0});
    pts.push_back({a / 2.0, a / 2.0});
    pts.push_back({-a / 2.0, a / 2.0});

    return pts;
}

static double rel(double a, double b) {
    return std::fabs(a - b) / std::fabs(b);
}

int main() {
    using namespace torq;

    const double inf =
        std::numeric_limits<double>::infinity();

    const double nan =
        std::numeric_limits<double>::quiet_NaN();

    // Validação básica
    CHECK(isPositiveFinite(1.0));
    CHECK(!isPositiveFinite(0.0));
    CHECK(!isPositiveFinite(inf));
    CHECK(!isPositiveFinite(nan));

    // Circular maciça: d = 50 mm, T = 1e6 N.mm, L = 1000 mm
    {
        std::vector<Point> pts;

        pts.push_back({10.0, 0.0});
        pts.push_back({0.0, 40.0});

        const AnalysisResult r =
            TorsionEngine::analyze(
                makeCircularSolid(50.0),
                steel(),
                load(1.0e6, 1000.0),
                pts
            );

        CHECK(r.valid);
        CHECK_NEAR(r.torsionConstant, 613592.3, 1.0);
        CHECK_NEAR(r.tauMax, 40.7437, 1e-3);
        CHECK_NEAR(r.twistAngleRad, 0.0203718, 1e-5);

        CHECK(r.points.size() == 2);

        CHECK_NEAR(r.points[0].tau, 16.2975, 1e-3);

        CHECK(
            r.points[1].status ==
            PointStatus::OutsideSection
        );

        CHECK(r.allowableChecked && r.passes);
    }

    // Circular vazada: D = 50, d = 30
    {
        std::vector<Point> pts;
        pts.push_back({0.0, 10.0});

        const AnalysisResult r =
            TorsionEngine::analyze(
                makeCircularHollow(50.0, 30.0),
                steel(),
                load(1.0e6, 1000.0),
                pts
            );

        CHECK(r.valid);
        CHECK_NEAR(r.torsionConstant, 534071.0, 2.0);
        CHECK_NEAR(r.tauMax, 46.8103, 5e-3);

        CHECK(
            r.points[0].status ==
            PointStatus::InsideHole
        );
    }

    // Quadrada maciça 100 x 100
    {
        const double J =
            rectangularTorsionConstant(100.0, 100.0);

        CHECK_NEAR(J / 1.0e8, 0.1406, 3e-4);

        const double tau =
            rectangularMaxShear(1.0e6, 100.0, 100.0);

        CHECK_NEAR(tau, 4.80, 0.02);
    }

    // Retangular 100 x 50: ponto no meio do lado maior = tensão máxima
    {
        std::vector<Point> pts;

        pts.push_back({0.0, 25.0});
        pts.push_back({0.0, 0.0});

        const AnalysisResult r =
            TorsionEngine::analyze(
                makeRectangularSolid(100.0, 50.0),
                steel(),
                load(1.0e6, 1000.0),
                pts
            );

        CHECK(r.valid);
        CHECK_NEAR(r.points[0].tau, r.tauMax, 0.01);
        CHECK_NEAR(r.points[1].tau, 0.0, 1e-9);
    }

    // Parede fina: tubo quadrado, linha média 90 x 90, t = 10
    {
        std::vector<Point> mid = square(90.0);

        std::vector<Point> pts;
        pts.push_back({45.0, 0.0});
        pts.push_back({0.0, 0.0});

        const AnalysisResult r =
            TorsionEngine::analyze(
                makeThinWallClosedUniform(mid, 10.0),
                steel(),
                load(1.0e6, 1000.0),
                pts
            );

        CHECK(r.valid);
        CHECK_NEAR(r.torsionConstant, 7.29e6, 1.0);
        CHECK_NEAR(r.tauMax, 6.1728, 1e-3);
        CHECK_NEAR(r.twistAngleRad, 0.00171468, 1e-6);
        CHECK_NEAR(r.points[0].tau, 6.1728, 1e-3);

        CHECK(
            r.points[1].status ==
            PointStatus::NotOnWall
        );
    }

    // Retangular vazada fina (Bredt): t/menor dimensão = 0,10
    {
        const AnalysisResult r =
            TorsionEngine::analyze(
                makeSquareHollow(100.0, 10.0),
                steel(),
                load(1.0e6, 1000.0),
                std::vector<Point>()
            );

        CHECK(r.valid);
        CHECK(!r.numerical);
        CHECK_NEAR(r.torsionConstant, 7.29e6, 1.0);
        CHECK_NEAR(r.tauMax, 6.1728, 1e-3);
    }

    // Entradas inválidas
    {
        const AnalysisResult r =
            TorsionEngine::analyze(
                makeCircularHollow(30.0, 50.0),
                steel(),
                load(1.0e6, 1000.0),
                std::vector<Point>()
            );

        CHECK(!r.valid);
        CHECK(!r.errors.empty());

        const AnalysisResult r2 =
            TorsionEngine::analyze(
                makeCircularSolid(50.0),
                steel(),
                load(0.0, 1000.0),
                std::vector<Point>()
            );

        CHECK(!r2.valid);
    }

    // ETAPA 2B: métodos numéricos
    std::cout << "\n--- Métodos numéricos (malha 160) ---\n";

    // Quadrado 100 x 100 como polígono genérico,
    // comparado com a série de Saint-Venant
    {
        std::vector<Point> pts;
        pts.push_back({0.0, 40.0});

        const AnalysisResult r =
            TorsionEngine::analyze(
                makeCustomSolid(square(100.0)),
                steel(),
                load(1.0e6, 1000.0),
                pts
            );

        CHECK(r.valid);
        CHECK(r.numerical);

        const double Jref =
            rectangularTorsionConstant(100.0, 100.0);

        const double tref =
            std::fabs(
                rectangularMaxShear(
                    1.0e6,
                    100.0,
                    100.0
                )
            );

        double zx = 0.0;
        double zy = 0.0;

        rectangularShearAt(
            1.0e6,
            100.0,
            100.0,
            0.0,
            40.0,
            zx,
            zy
        );

        const double pref = std::hypot(zx, zy);

        std::cout
            << "Quadrado:   erro J = "
            << rel(r.torsionConstant, Jref) * 100.0
            << " %, erro tau_max = "
            << rel(r.tauMax, tref) * 100.0
            << " %, erro tau(0;40) = "
            << rel(r.points[0].tau, pref) * 100.0
            << " %\n";

        CHECK(rel(r.torsionConstant, Jref) < 0.05);
        CHECK(rel(r.tauMax, tref) < 0.08);
    }

    // Círculo d = 50 (polígono de 360 lados)
    // comparado com a solução analítica
    {
        std::vector<Point> pts;
        pts.push_back({0.0, 20.0});

        const AnalysisResult r =
            TorsionEngine::analyze(
                makeCustomSolid(circle(25.0, 360)),
                steel(),
                load(1.0e6, 1000.0),
                pts
            );

        CHECK(r.valid);

        const double Jref = circularSolidJ(50.0);
        const double tref = 1.0e6 * 25.0 / Jref;
        const double pref = 1.0e6 * 20.0 / Jref;

        std::cout
            << "Círculo:    erro J = "
            << rel(r.torsionConstant, Jref) * 100.0
            << " %, erro tau_max = "
            << rel(r.tauMax, tref) * 100.0
            << " %, erro tau(0;20) = "
            << rel(r.points[0].tau, pref) * 100.0
            << " %\n";

        CHECK(rel(r.torsionConstant, Jref) < 0.05);

        // Regressão: o gradiente na fronteira circular não pode ser inflado
        // pelo truncamento artificial da distância nó-contorno.
        CHECK(rel(r.tauMax, tref) < 0.03);
        CHECK(rel(r.points[0].tau, pref) < 0.05);
    }

    // Coroa circular D = 50, d = 30 (furo: condição de circulação)
    {
        std::vector<std::vector<Point>> holes;
        holes.push_back(circle(15.0, 360));

        std::vector<Point> pts;
        pts.push_back({0.0, 20.0});

        const AnalysisResult r =
            TorsionEngine::analyze(
                makeCustomHollow(circle(25.0, 360), holes),
                steel(),
                load(1.0e6, 1000.0),
                pts
            );

        CHECK(r.valid);

        const double Jref =
            circularHollowJ(50.0, 30.0);

        const double tref =
            1.0e6 * 25.0 / Jref;

        const double pref =
            1.0e6 * 20.0 / Jref;

        std::cout
            << "Coroa:      erro J = "
            << rel(r.torsionConstant, Jref) * 100.0
            << " %, erro tau_max = "
            << rel(r.tauMax, tref) * 100.0
            << " %, erro tau(0;20) = "
            << rel(r.points[0].tau, pref) * 100.0
            << " %\n";

        CHECK(rel(r.torsionConstant, Jref) < 0.05);

        // A mesma regressão deve valer para a fronteira interna e externa.
        CHECK(rel(r.tauMax, tref) < 0.03);
        CHECK(rel(r.points[0].tau, pref) < 0.05);
    }

    // Retangular vazada grossa (t/menor dimensão = 0,30):
    // convergência com a malha
    {
        const AnalysisResult a =
            TorsionEngine::analyze(
                makeSquareHollow(100.0, 30.0),
                steel(),
                load(1.0e6, 1000.0),
                std::vector<Point>(),
                80
            );

        const AnalysisResult b =
            TorsionEngine::analyze(
                makeSquareHollow(100.0, 30.0),
                steel(),
                load(1.0e6, 1000.0),
                std::vector<Point>(),
                160
            );

        CHECK(a.valid && b.valid);
        CHECK(a.numerical && b.numerical);

        std::cout
            << "Quadrada vazada t=30: J(80) = "
            << a.torsionConstant
            << ", J(160) = "
            << b.torsionConstant
            << ", diferença = "
            << rel(a.torsionConstant, b.torsionConstant) * 100.0
            << " %, tau_max(160) = "
            << b.tauMax
            << " MPa\n";

        CHECK(
            rel(a.torsionConstant, b.torsionConstant) < 0.03
        );
    }

    // Furo fora do contorno externo deve ser rejeitado
    {
        std::vector<std::vector<Point>> holes;
        holes.push_back(circle(15.0, 60));

        std::vector<Point> far = circle(15.0, 60);

        for (Point& p : far) {
            p.x += 100.0;
        }

        holes[0] = far;

        const AnalysisResult r =
            TorsionEngine::analyze(
                makeCustomHollow(circle(25.0, 60), holes),
                steel(),
                load(1.0e6, 1000.0),
                std::vector<Point>()
            );

        CHECK(!r.valid);
    }

    if (failures == 0) {
        std::cout << "Todos os testes passaram.\n";
    }

    return failures == 0 ? 0 : 1;
}