#pragma once
#include <vector>
#include "geometry.h"

namespace torq {

// Seção circular
double circularSolidJ(double d);
double circularHollowJ(double D, double d);
double circularShear(double T, double J, double rho);

// Seção retangular maciça
double rectangularTorsionConstant(double w, double h);
double rectangularMaxShear(double T, double w, double h);

void rectangularShearAt(
    double T,
    double w,
    double h,
    double x,
    double y,
    double& tauZx,
    double& tauZy
);

// Seção fechada de parede fina
struct ThinWallProps {
    double enclosedArea = 0.0;
    double sumLoverT = 0.0;
    double J = 0.0;
    double perimeter = 0.0;
};

bool thinWallProperties(
    const std::vector<Point>& midline,
    const std::vector<double>& thickness,
    ThinWallProps& out
);

double thinWallShear(double T, double Am, double t);

// Ângulo de torção
double twistAngle(double T, double L, double G, double J);

} // namespace torq