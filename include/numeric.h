#pragma once
#include <string>
#include <vector>
#include "geometry.h"

namespace torq {

class PrandtlSolver {
public:
    PrandtlSolver(
        const std::vector<std::vector<Point>>& loops,
        int resolution
    );

    bool solve(std::string& error);

    double torsionConstant() const { return J_; }
    double maxGradient() const { return maxGrad_; }
    Point maxGradientLocation() const { return maxLoc_; }
    double cellSize() const { return h_; }
    int nodeCount() const {
        return static_cast<int>(nodes_.size());
    }

    bool pointInMaterial(const Point& p) const;

    bool gradientAt(
        const Point& p,
        double& dpdx,
        double& dpdy
    ) const;

private:
    struct Edge {
        Point a;
        Point b;
        int loop = 0;
    };

    struct Node {
        int nbr[4] = {-1, -1, -1, -1};
        double a[4] = {1.0, 1.0, 1.0, 1.0};
        int loop[4] = {-1, -1, -1, -1};
        double cosAxis[4] = {1.0, 1.0, 1.0, 1.0};
        double diag = 0.0;
    };

    bool firstCrossing(
        const Point& p,
        double dx,
        double dy,
        double& t,
        int& loop,
        double& cosAxis
    ) const;

    void apply(
        const std::vector<double>& x,
        std::vector<double>& y
    ) const;

    bool cg(
        const std::vector<double>& b,
        std::vector<double>& x
    ) const;

    double boundaryValue(int loop) const;

    std::vector<std::vector<Point>> loops_;
    int resolution_;

    double h_ = 0.0;
    double x0_ = 0.0;
    double y0_ = 0.0;

    int nx_ = 0;
    int ny_ = 0;

    std::vector<Edge> edges_;
    std::vector<int> gridIndex_;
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