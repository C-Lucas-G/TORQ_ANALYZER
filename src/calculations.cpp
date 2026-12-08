#include "calculations.h"
#include <algorithm>
#include <cmath>

namespace torq {

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr int kTerms = 400;  // termos ímpares das séries (n = 1, 3, 5, ...)

// cosh(a)/cosh(b) e sinh(a)/cosh(b) para 0 <= a <= b, sem estouro numérico.
double coshRatio(double a, double b) {
    return std::exp(a - b) * (1.0 + std::exp(-2.0 * a)) / (1.0 + std::exp(-2.0 * b));
}
double sinhRatio(double a, double b) {
    return std::exp(a - b) * (1.0 - std::exp(-2.0 * a)) / (1.0 + std::exp(-2.0 * b));
}

// Gradiente de phi/(G*theta) para o retângulo |x| <= w/2, |y| <= h/2, com a série
// desenvolvida ao longo da largura w. phi é a função de tensões de Prandtl:
//   phi = G*theta*[(w^2/4 - x^2) - (8 w^2/pi^3) * soma((-1)^k/n^3 *
//         cosh(n pi y/w)/cosh(n pi h/2w) * cos(n pi x/w))],  n = 2k+1.
void phiGradient(double w, double h, double x, double y, double& dpdx, double& dpdy) {
    double sx = 0.0;
    double sy = 0.0;
    const double ay = std::fabs(y);
    const double sgnY = (y >= 0.0) ? 1.0 : -1.0;
    for (int k = 0; k < kTerms; ++k) {
        const double n = 2.0 * k + 1.0;
        const double sign = (k % 2 == 0) ? 1.0 : -1.0;
        const double a = n * kPi * ay / w;
        const double b = n * kPi * h / (2.0 * w);
        sx += sign / (n * n) * coshRatio(a, b) * std::sin(n * kPi * x / w);
        sy += sign / (n * n) * sgnY * sinhRatio(a, b) * std::cos(n * kPi * x / w);
    }
    const double c = 8.0 * w / (kPi * kPi);
    dpdx = -2.0 * x + c * sx;
    dpdy = -c * sy;
}

} // namespace

// ---------- Circular ----------
double circularSolidJ(double d) { return kPi * std::pow(d, 4.0) / 32.0; }

double circularHollowJ(double D, double d) {
    return kPi * (std::pow(D, 4.0) - std::pow(d, 4.0)) / 32.0;
}

double circularShear(double T, double J, double rho) { return T * rho / J; }

// ---------- Retangular ----------
// J = a b^3 [ 1/3 - (64 b)/(pi^5 a) * soma( tanh(n pi a/2b)/n^5 ) ],  a >= b
double rectangularTorsionConstant(double w, double h) {
    const double a = std::max(w, h);
    const double b = std::min(w, h);
    double sum = 0.0;
    for (int k = 0; k < kTerms; ++k) {
        const double n = 2.0 * k + 1.0;
        sum += std::tanh(n * kPi * a / (2.0 * b)) / std::pow(n, 5.0);
    }
    return a * b * b * b *
           (1.0 / 3.0 - 64.0 * b / (std::pow(kPi, 5.0) * a) * sum);
}

// tau_max = G theta b [ 1 - (8/pi^2) soma( 1/(n^2 cosh(n pi a/2b)) ) ],  G theta = T/J
double rectangularMaxShear(double T, double w, double h) {
    const double a = std::max(w, h);
    const double b = std::min(w, h);
    const double J = rectangularTorsionConstant(w, h);
    double sum = 0.0;
    for (int k = 0; k < kTerms; ++k) {
        const double n = 2.0 * k + 1.0;
        sum += 1.0 / (n * n * std::cosh(n * kPi * a / (2.0 * b)));
    }
    return (T / J) * b * (1.0 - 8.0 / (kPi * kPi) * sum);
}

void rectangularShearAt(double T, double w, double h, double x, double y,
                        double& tauZx, double& tauZy) {
    const double gTheta = T / rectangularTorsionConstant(w, h);
    double dpdx = 0.0;
    double dpdy = 0.0;
    if (w <= h) {
        // série ao longo do lado menor (w): convergência mais rápida
        phiGradient(w, h, x, y, dpdx, dpdy);
        tauZx = gTheta * dpdy;   // tau_zx =  dphi/dy
        tauZy = -gTheta * dpdx;  // tau_zy = -dphi/dx
    } else {
        // troca dos eixos: x' = y, y' = x, largura da série = h
        phiGradient(h, w, y, x, dpdx, dpdy);
        tauZx = gTheta * dpdx;   // dphi/dy (original) = dphi/dx'
        tauZy = -gTheta * dpdy;  // dphi/dx (original) = dphi/dy'
    }
}

// ---------- Parede fina ----------
bool thinWallProperties(const std::vector<Point>& midline,
                        const std::vector<double>& thickness, ThinWallProps& out) {
    const size_t n = midline.size();
    if (n < 3 || thickness.size() != n) return false;
    double sum = 0.0;
    double per = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double len = segmentLength(midline[i], midline[(i + 1) % n]);
        if (!(thickness[i] > 0.0) || !(len > 0.0)) return false;
        sum += len / thickness[i];
        per += len;
    }
    const double am = std::fabs(polygonSignedArea(midline));
    if (!(am > 0.0)) return false;
    out.enclosedArea = am;
    out.sumLoverT = sum;
    out.perimeter = per;
    out.J = 4.0 * am * am / sum;
    return true;
}

double thinWallShear(double T, double Am, double t) { return T / (2.0 * Am * t); }

// ---------- Ângulo de torção ----------
double twistAngle(double T, double L, double G, double J) { return T * L / (G * J); }

} // namespace torq