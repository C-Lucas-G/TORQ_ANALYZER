#pragma once
#include <vector>
#include "geometry.h"

namespace torq {

// ---------- Seção circular ----------
double circularSolidJ(double d);                       // J = pi d^4 / 32
double circularHollowJ(double D, double d);            // J = pi (D^4 - d^4) / 32
double circularShear(double T, double J, double rho);  // tau = T rho / J

// ---------- Seção retangular maciça (Saint-Venant) ----------
// w = largura (x), h = altura (y). A origem fica no centro do retângulo.
double rectangularTorsionConstant(double w, double h);
// Tensão máxima, no ponto médio dos lados maiores (módulo com o sinal de T).
double rectangularMaxShear(double T, double w, double h);
// Componentes da tensão em (x, y).
void rectangularShearAt(double T, double w, double h, double x, double y,
                        double& tauZx, double& tauZy);

// ---------- Seção fechada de parede fina (Bredt-Batho) ----------
struct ThinWallProps {
    double enclosedArea = 0.0;  // Am: área limitada pela linha média
    double sumLoverT = 0.0;     // integral de ds/t ao longo da linha média
    double J = 0.0;             // 4 Am^2 / integral(ds/t)
    double perimeter = 0.0;     // perímetro da linha média
};
bool thinWallProperties(const std::vector<Point>& midline,
                        const std::vector<double>& thickness, ThinWallProps& out);
double thinWallShear(double T, double Am, double t);  // tau = T / (2 Am t)

// ---------- Ângulo de torção ----------
double twistAngle(double T, double L, double G, double J);  // theta = T L / (G J)

} // namespace torq