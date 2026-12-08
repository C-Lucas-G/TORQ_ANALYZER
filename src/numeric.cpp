#include "numeric.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace torq {

namespace {

const int kDi[4] = {1, -1, 0, 0};  // E, W, N, S
const int kDj[4] = {0, 0, 1, -1};

// Limite apenas para evitar divisão por zero quando um nó cai praticamente
// sobre a fronteira. Não usar um piso grande: isso distorce a distância real
// nó-contorno e superestima o gradiente (principalmente em contornos curvos).
constexpr double kBoundaryDistanceEpsilon = 1e-8;
constexpr int kMaxIter = 20000;
constexpr double kTol = 1e-11;

double dot(const std::vector<double>& a, const std::vector<double>& b) {
    double s = 0.0;
    for (size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
    return s;
}

// Eliminação de Gauss com pivotamento parcial; resultado em rhs.
bool solveDense(std::vector<std::vector<double>>& M, std::vector<double>& rhs) {
    const size_t n = rhs.size();
    for (size_t c = 0; c < n; ++c) {
        size_t piv = c;
        for (size_t r = c + 1; r < n; ++r)
            if (std::fabs(M[r][c]) > std::fabs(M[piv][c])) piv = r;
        if (std::fabs(M[piv][c]) < 1e-14) return false;
        std::swap(M[piv], M[c]);
        std::swap(rhs[piv], rhs[c]);
        for (size_t r = c + 1; r < n; ++r) {
            const double f = M[r][c] / M[c][c];
            for (size_t k = c; k < n; ++k) M[r][k] -= f * M[c][k];
            rhs[r] -= f * rhs[c];
        }
    }
    for (size_t ii = n; ii-- > 0;) {
        double s = rhs[ii];
        for (size_t k = ii + 1; k < n; ++k) s -= M[ii][k] * rhs[k];
        rhs[ii] = s / M[ii][ii];
    }
    return true;
}

} // namespace

PrandtlSolver::PrandtlSolver(const std::vector<std::vector<Point>>& loops, int resolution)
    : loops_(loops), resolution_(resolution) {}

bool PrandtlSolver::pointInMaterial(const Point& p) const {
    if (loops_.empty() || !pointInPolygon(p, loops_[0])) return false;
    for (size_t k = 1; k < loops_.size(); ++k)
        if (pointInPolygon(p, loops_[k])) return false;
    return true;
}

double PrandtlSolver::boundaryValue(int loop) const {
    if (loop <= 0) return 0.0;
    return holeConst_[static_cast<size_t>(loop - 1)];
}

// Primeiro cruzamento do segmento p -> p + (dx, dy) com alguma aresta.
bool PrandtlSolver::firstCrossing(const Point& p, double dx, double dy, double& tBest,
                                  int& loopBest, double& cosBest) const {
    bool found = false;
    tBest = 2.0;
    cosBest = 1.0;
    const double dlen = std::hypot(dx, dy);
    for (const Edge& e : edges_) {
        const double ex = e.b.x - e.a.x;
        const double ey = e.b.y - e.a.y;
        const double denom = dx * ey - dy * ex;
        if (std::fabs(denom) < 1e-300) continue;
        const double apx = e.a.x - p.x;
        const double apy = e.a.y - p.y;
        const double t = (apx * ey - apy * ex) / denom;
        const double u = (apx * dy - apy * dx) / denom;
        if (t > 1e-12 && t <= 1.0 + 1e-12 && u >= 0.0 && u <= 1.0 && t < tBest) {
            tBest = t;
            loopBest = e.loop;
            cosBest = std::fabs(denom) / (std::hypot(ex, ey) * dlen);
            found = true;
        }
    }
    if (found && tBest > 1.0) tBest = 1.0;
    return found;
}

void PrandtlSolver::apply(const std::vector<double>& x, std::vector<double>& y) const {
    for (size_t k = 0; k < nodes_.size(); ++k) {
        const Node& nd = nodes_[k];
        double s = nd.diag * x[k];
        for (int d = 0; d < 4; ++d)
            if (nd.nbr[d] >= 0) s -= x[static_cast<size_t>(nd.nbr[d])];
        y[k] = s;
    }
}

// Gradientes conjugados com pré-condicionador de Jacobi (matriz simétrica positiva definida).
bool PrandtlSolver::cg(const std::vector<double>& b, std::vector<double>& x) const {
    const size_t n = nodes_.size();
    x.assign(n, 0.0);
    const double bnorm = std::sqrt(dot(b, b));
    if (bnorm == 0.0) return true;

    std::vector<double> r = b;
    std::vector<double> z(n);
    std::vector<double> p(n);
    std::vector<double> Ap(n);
    for (size_t i = 0; i < n; ++i) z[i] = r[i] / nodes_[i].diag;
    p = z;
    double rz = dot(r, z);

    for (int it = 0; it < kMaxIter; ++it) {
        apply(p, Ap);
        const double pAp = dot(p, Ap);
        if (!(pAp > 0.0)) return false;
        const double alpha = rz / pAp;
        for (size_t i = 0; i < n; ++i) {
            x[i] += alpha * p[i];
            r[i] -= alpha * Ap[i];
        }
        if (std::sqrt(dot(r, r)) <= kTol * bnorm) return true;
        for (size_t i = 0; i < n; ++i) z[i] = r[i] / nodes_[i].diag;
        const double rzNew = dot(r, z);
        const double beta = rzNew / rz;
        for (size_t i = 0; i < n; ++i) p[i] = z[i] + beta * p[i];
        rz = rzNew;
    }
    return false;
}

bool PrandtlSolver::solve(std::string& error) {
    if (loops_.empty() || loops_[0].size() < 3) {
        error = "Contorno externo inválido.";
        return false;
    }
    if (resolution_ < 10) {
        error = "Resolução da malha insuficiente.";
        return false;
    }

    // ---- malha ----
    double minx = std::numeric_limits<double>::infinity();
    double maxx = -minx;
    double miny = minx;
    double maxy = -minx;
    for (const Point& p : loops_[0]) {
        minx = std::min(minx, p.x);
        maxx = std::max(maxx, p.x);
        miny = std::min(miny, p.y);
        maxy = std::max(maxy, p.y);
    }
    const double W = maxx - minx;
    const double H = maxy - miny;
    if (!(W > 0.0 && H > 0.0)) {
        error = "A seção tem dimensão nula.";
        return false;
    }
    h_ = std::max(W, H) / resolution_;
    // deslocamentos irregulares evitam nós exatamente sobre vértices/arestas
    x0_ = minx - 0.87137 * h_;
    y0_ = miny - 0.78391 * h_;
    nx_ = static_cast<int>(std::ceil(W / h_)) + 3;
    ny_ = static_cast<int>(std::ceil(H / h_)) + 3;

    edges_.clear();
    for (size_t k = 0; k < loops_.size(); ++k) {
        const size_t n = loops_[k].size();
        for (size_t i = 0; i < n; ++i) {
            Edge e;
            e.a = loops_[k][i];
            e.b = loops_[k][(i + 1) % n];
            e.loop = static_cast<int>(k);
            edges_.push_back(e);
        }
    }

    gridIndex_.assign(static_cast<size_t>(nx_) * static_cast<size_t>(ny_), -1);
    nodes_.clear();
    std::vector<int> nodeI;
    std::vector<int> nodeJ;
    for (int j = 0; j < ny_; ++j) {
        for (int i = 0; i < nx_; ++i) {
            Point p;
            p.x = x0_ + i * h_;
            p.y = y0_ + j * h_;
            if (pointInMaterial(p)) {
                gridIndex_[static_cast<size_t>(j) * nx_ + i] = static_cast<int>(nodes_.size());
                nodes_.push_back(Node());
                nodeI.push_back(i);
                nodeJ.push_back(j);
            }
        }
    }
    if (nodes_.empty()) {
        error = "Nenhum nó da malha caiu dentro do material: aumente a resolução.";
        return false;
    }

    // ---- conectividade ----
    for (size_t k = 0; k < nodes_.size(); ++k) {
        Node& nd = nodes_[k];
        const int i = nodeI[k];
        const int j = nodeJ[k];
        Point p;
        p.x = x0_ + i * h_;
        p.y = y0_ + j * h_;
        nd.diag = 0.0;
        for (int d = 0; d < 4; ++d) {
            const int ni = i + kDi[d];
            const int nj = j + kDj[d];
            int q = -1;
            if (ni >= 0 && nj >= 0 && ni < nx_ && nj < ny_)
                q = gridIndex_[static_cast<size_t>(nj) * nx_ + ni];
            if (q >= 0) {
                nd.nbr[d] = q;
                nd.a[d] = 1.0;
                nd.loop[d] = -1;
                nd.diag += 1.0;
            } else {
                double t = 1.0;
                int lp = 0;
                double cs = 1.0;
                if (!firstCrossing(p, kDi[d] * h_, kDj[d] * h_, t, lp, cs)) {
                    t = 1.0;
                    lp = 0;
                    cs = 1.0;
                }
                nd.cosAxis[d] = cs;
                nd.nbr[d] = -1;
                nd.a[d] = std::max(t, kBoundaryDistanceEpsilon);
                nd.loop[d] = lp;
                nd.diag += 1.0 / nd.a[d];
            }
        }
    }

    // ---- solução base (phi0: contornos em zero, fonte 2) ----
    const size_t n = nodes_.size();
    const double h2 = h_ * h_;
    std::vector<double> phi0;
    {
        std::vector<double> b0(n, 2.0 * h2);
        if (!cg(b0, phi0)) {
            error = "O solver numérico não convergiu.";
            return false;
        }
    }

    // ---- soluções unitárias dos furos (psi_m = 1 no furo m) ----
    const size_t nh = loops_.size() - 1;
    std::vector<std::vector<double>> psi(nh);
    for (size_t m = 0; m < nh; ++m) {
        std::vector<double> bm(n, 0.0);
        for (size_t k = 0; k < n; ++k)
            for (int d = 0; d < 4; ++d)
                if (nodes_[k].loop[d] == static_cast<int>(m + 1))
                    bm[k] += 1.0 / nodes_[k].a[d];
        if (!cg(bm, psi[m])) {
            error = "O solver numérico não convergiu (furo).";
            return false;
        }
    }

    // ---- constantes dos furos pela condição de circulação ----
    holeConst_.assign(nh, 0.0);
    if (nh > 0) {
        std::vector<std::vector<double>> M(nh, std::vector<double>(nh, 0.0));
        std::vector<double> rhs(nh, 0.0);
        for (size_t k = 0; k < nh; ++k)
            rhs[k] = 2.0 * std::fabs(polygonSignedArea(loops_[k + 1]));
        for (size_t p = 0; p < n; ++p) {
            for (int d = 0; d < 4; ++d) {
                const int lp = nodes_[p].loop[d];
                if (lp < 1) continue;
                const size_t kk = static_cast<size_t>(lp - 1);
                const double w = 1.0 / nodes_[p].a[d];
                M[kk][kk] += w;
                rhs[kk] += w * phi0[p];
                for (size_t m = 0; m < nh; ++m) M[kk][m] -= w * psi[m][p];
            }
        }
        if (!solveDense(M, rhs)) {
            error = "Falha ao determinar as constantes dos furos.";
            return false;
        }
        holeConst_ = rhs;
    }

    phi_ = phi0;
    for (size_t m = 0; m < nh; ++m)
        for (size_t k = 0; k < n; ++k) phi_[k] += holeConst_[m] * psi[m][k];

    // ---- constante de torção ----
    double sumPhi = 0.0;
    for (size_t k = 0; k < n; ++k) sumPhi += phi_[k];
    J_ = 2.0 * h2 * sumPhi;
    for (size_t m = 0; m < nh; ++m)
        J_ += 2.0 * holeConst_[m] * std::fabs(polygonSignedArea(loops_[m + 1]));
    if (!(J_ > 0.0) || !std::isfinite(J_)) {
        error = "A constante de torção calculada é inválida.";
        return false;
    }

    // ---- gradientes nos nós (diferença de 3 pontos com espaçamento irregular) ----
    gx_.assign(n, 0.0);
    gy_.assign(n, 0.0);
    for (size_t k = 0; k < n; ++k) {
        const Node& nd = nodes_[k];
        double v[4];
        double dist[4];
        for (int d = 0; d < 4; ++d) {
            if (nd.nbr[d] >= 0) {
                v[d] = phi_[static_cast<size_t>(nd.nbr[d])];
                dist[d] = h_;
            } else {
                v[d] = boundaryValue(nd.loop[d]);
                dist[d] = nd.a[d] * h_;
            }
        }
        const double f = phi_[k];
        gx_[k] = (dist[1] * dist[1] * (v[0] - f) - dist[0] * dist[0] * (v[1] - f)) /
                 (dist[0] * dist[1] * (dist[0] + dist[1]));
        gy_[k] = (dist[3] * dist[3] * (v[2] - f) - dist[2] * dist[2] * (v[3] - f)) /
                 (dist[2] * dist[3] * (dist[2] + dist[3]));
    }

    // ---- gradiente máximo: nós + extrapolação quadrática até o contorno ----
    maxGrad_ = 0.0;
    maxLoc_ = Point();
    for (size_t k = 0; k < n; ++k) {
        const double g = std::hypot(gx_[k], gy_[k]);
        if (g > maxGrad_) {
            maxGrad_ = g;
            maxLoc_.x = x0_ + nodeI[k] * h_;
            maxLoc_.y = y0_ + nodeJ[k] * h_;
        }
    }
    for (size_t k = 0; k < n; ++k) {
        const Node& nd = nodes_[k];
        const double gmag = std::hypot(gx_[k], gy_[k]);
        if (!(gmag > 0.0)) continue;
        for (int d = 0; d < 4; ++d) {
            if (nd.nbr[d] >= 0) continue;
            const int qOpp = nd.nbr[d ^ 1];  // próximo nó, para dentro do material
            if (qOpp < 0) continue;
            const double s1 = nd.a[d] * h_;
            const double s2 = s1 + h_;
            const double f0 = boundaryValue(nd.loop[d]);
            const double f1 = phi_[k];
            const double f2 = phi_[static_cast<size_t>(qOpp)];
            const double fp = -f0 * (s1 + s2) / (s1 * s2) + f1 * s2 / (s1 * h_) -
                              f2 * s1 / (s2 * h_);
            const double cosT = nd.cosAxis[d];
            if (cosT < 0.5) continue;
            const double cand = std::fabs(fp) / cosT;
            if (cand > maxGrad_) {
                maxGrad_ = cand;
                maxLoc_.x = x0_ + nodeI[k] * h_ + kDi[d] * s1;
                maxLoc_.y = y0_ + nodeJ[k] * h_ + kDj[d] * s1;
            }
        }
    }
    return true;
}

bool PrandtlSolver::gradientAt(const Point& p, double& dpdx, double& dpdy) const {
    if (!pointInMaterial(p)) return false;
    const double fx = (p.x - x0_) / h_;
    const double fy = (p.y - y0_) / h_;
    const int i0 = static_cast<int>(std::floor(fx));
    const int j0 = static_cast<int>(std::floor(fy));
    const double tx = fx - i0;
    const double ty = fy - j0;

    double sw = 0.0;
    double sx = 0.0;
    double sy = 0.0;
    for (int dj = 0; dj <= 1; ++dj) {
        for (int di = 0; di <= 1; ++di) {
            const int i = i0 + di;
            const int j = j0 + dj;
            if (i < 0 || j < 0 || i >= nx_ || j >= ny_) continue;
            const int k = gridIndex_[static_cast<size_t>(j) * nx_ + i];
            if (k < 0) continue;
            const double w = (di ? tx : 1.0 - tx) * (dj ? ty : 1.0 - ty);
            sw += w;
            sx += w * gx_[static_cast<size_t>(k)];
            sy += w * gy_[static_cast<size_t>(k)];
        }
    }
    if (sw > 1e-12) {
        dpdx = sx / sw;
        dpdy = sy / sw;
        return true;
    }

    // alternativa: nó de material mais próximo (até 2 células)
    double best = std::numeric_limits<double>::infinity();
    int bestK = -1;
    for (int j = j0 - 2; j <= j0 + 3; ++j) {
        for (int i = i0 - 2; i <= i0 + 3; ++i) {
            if (i < 0 || j < 0 || i >= nx_ || j >= ny_) continue;
            const int k = gridIndex_[static_cast<size_t>(j) * nx_ + i];
            if (k < 0) continue;
            const double d2 = (i - fx) * (i - fx) + (j - fy) * (j - fy);
            if (d2 < best) {
                best = d2;
                bestK = k;
            }
        }
    }
    if (bestK < 0) return false;
    dpdx = gx_[static_cast<size_t>(bestK)];
    dpdy = gy_[static_cast<size_t>(bestK)];
    return true;
}

} // namespace torq