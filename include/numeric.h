#pragma once
#include <string>
#include <vector>
#include "geometry.h"

namespace torq {

// Resolve a função de tensões de Prandtl (normalizada por G*theta) numa malha regular.
//   laplaciano(phi) = -2,  phi = 0 no contorno externo,  phi = c_k no furo k.
// As constantes c_k vêm da condição de circulação: integral(tau_s ds) = 2 A_k.
class PrandtlSolver {
public:
    // loops[0] = contorno externo; loops[1..] = furos.
    // resolution = número de células na maior dimensão da seção.
    PrandtlSolver(const std::vector<std::vector<Point>>& loops, int resolution);

    bool solve(std::string& error);

    double torsionConstant() const { return J_; }
    double maxGradient() const { return maxGrad_; }          // max |grad phi| / (G theta)
    Point maxGradientLocation() const { return maxLoc_; }
    double cellSize() const { return h_; }
    int nodeCount() const { return static_cast<int>(nodes_.size()); }

    bool pointInMaterial(const Point& p) const;
    // Gradiente de phi/(G theta) em p. tau_zx = (T/J) dpdy, tau_zy = -(T/J) dpdx.
    bool gradientAt(const Point& p, double& dpdx, double& dpdy) const;

private:
    struct Edge {
        Point a;
        Point b;
        int loop = 0;
    };
    struct Node {
        int nbr[4] = {-1, -1, -1, -1};   // vizinho de material (E, W, N, S) ou -1
        double a[4] = {1.0, 1.0, 1.0, 1.0};  // distância ao vizinho / contorno, em células
        int loop[4] = {-1, -1, -1, -1};  // contorno atingido (0 = externo, k = furo k) ou -1
                double cosAxis[4] = {1.0, 1.0, 1.0, 1.0};  // |normal da aresta . direção da malha|
        double diag = 0.0;
    };

        bool firstCrossing(const Point& p, double dx, double dy, double& t, int& loop,
                       double& cosAxis) const;
    void apply(const std::vector<double>& x, std::vector<double>& y) const;
    bool cg(const std::vector<double>& b, std::vector<double>& x) const;
    double boundaryValue(int loop) const;

    std::vector<std::vector<Point>> loops_;
    int resolution_;
    double h_ = 0.0;
    double x0_ = 0.0;
    double y0_ = 0.0;
    int nx_ = 0;
    int ny_ = 0;
    std::vector<Edge> edges_;
    std::vector<int> gridIndex_;  // nx*ny: índice do nó de material ou -1
    std::vector<Node> nodes_;
    std::vector<double> phi_;
    std::vector<double> gx_;
    std::vector<double> gy_;
    std::vector<double> holeConst_;
    double J_ = 0.0;
    double maxGrad_ = 0.0;
    Point maxLoc_;
};

} // namespace torq