// Dimension-free scalar inequalities for N-periodic slip, physical units.
// Compile with strict IEEE arithmetic. No floating-point trigonometry.
#include "lattice_bounds.hpp"
#include <cstdint>
#include <iostream>
#include <iomanip>

namespace {
constexpr double a0 = 29. / 32, a1 = 37. / 32, h0 = 23. / 32, h1 = 5. / 4;
constexpr double A = 15. / 16, B = 65. / 64, f = 13. / 16, g = 29. / 32;
constexpr int M = 8;
// All five decimal enclosures, including rounding slack, in slip_bounds.py.
const I e(-3.38212347862, -3.38212347860), z6(1.01734306198, 1.01734306199),
    z12(1.00024608655, 1.00024608656), J3(0.00668894769, 0.00668894770),
    J6(0.00000456713, 0.00000456714);

I horiz(I a) {
    return z12 * squared(power(reciprocal(a), 6) - z6 * reciprocal(z12)) -
           squared(z6) * reciprocal(z12);
}

I row(I a, I x, I y) {
    I t(0), aa = squared(a), yy = squared(y);
    for (int j = -M; j <= M; ++j) {
        I b = power(reciprocal(aa * squared(x + I(j)) + yy), 3);
        t = t + squared(b - I(1)) - I(1);
    }
    static const double R =
        (I(4) * reciprocal(I(5)) * power(reciprocal(I(a0)), 6) * power(reciprocal(I(M - .5)), 5))
            .hi;
    return t + I(-R, 0);
}

I scalar(I a, I x, I y) {
    I dc = reciprocal(a) * (J6 * power(reciprocal(y), 11) - I(2) * J3 * power(reciprocal(y), 5));
    return horiz(a) + row(a, x, y) + row(a, 0, 2 * y) + dc + sym(1. / 8192) - e -
           I(1. / 64) * squared(x - I(.5));
}

bool pd(I a, double x, I y) {
    // H+W minus a lower bound on the least eigenvalue and the omitted row tail.
    static const double R =
        (I(96) * power(reciprocal(I(A)), 8) * power(reciprocal(I(M - .5)), 5)).hi;
    I diagonal = I(32) + I(R);
    I aa =
          I(156) * z12 * power(reciprocal(a), 14) - I(84) * z6 * power(reciprocal(a), 8) - diagonal,
      ay(0), yy = I(0) - diagonal;
    for (int j = -M; j <= M; ++j) {
        I l2 = squared(I(x + j));
        I w = reciprocal(squared(a) * l2 + squared(y)), v = power(w, 3);
        I q = I(12) * v * w * (I(1) - v), r = I(12) * v * squared(w) * (I(14) * v - I(8));
        aa = aa + q * l2 + r * squared(a * l2);
        ay = ay + r * a * l2 * y;
        yy = yy + q + r * squared(y);
    }
    return aa.lo > 0 && yy.lo > 0 && (aa * yy - squared(ay)).lo > 0;
}

struct Proof {
    std::uint64_t leaves = 0;
    int deepest = 0;
    bool hessian;
    void cover(I a, I x, I y, double target, int depth = 0) {
        if (hessian ? pd(a, x.lo, y) : scalar(a, x, y).lo > target) {
            ++leaves;
            deepest = std::max(deepest, depth);
            return;
        }
        if (depth >= 60) {
            std::cerr << std::setprecision(16) << "failed at " << a.lo << "," << x.lo << "," << y.lo
                      << " target " << target << " lower " << scalar(a, x, y).lo << '\n';
            throw std::runtime_error("cover");
        }
        double da = a.hi - a.lo, dx = x.hi - x.lo, dy = y.hi - y.lo;
        int axis = da >= dx && da >= dy ? 0 : dx >= dy ? 1 : 2;
        I q[3] = {a, x, y};
        double right = q[axis].hi;
        double mid = (q[axis].lo + right) / 2;
        if (!(q[axis].lo < mid && mid < right))
            throw std::runtime_error("resolution");
        q[axis].hi = mid;
        cover(q[0], q[1], q[2], target, depth + 1);
        q[axis] = I(mid, right);
        cover(q[0], q[1], q[2], target, depth + 1);
    }
    void report(const char *what) const {
        std::cout << what << "," << leaves << "," << deepest << std::endl;
    }
};
} // namespace

int main() {
    const I a(a0, a1), y(h0, h1), x(0, .5), local(A, B);
    std::cout << "test,boxes,max_depth" << std::endl;
    Proof curvature{0, 0, true};
    curvature.cover(local, 0, local, 0);
    curvature.cover(local, .5, I(f, g), 0);
    curvature.report("nearest Hessian > 32");
    Proof wall{};
    for (double v : {a0, a1})
        wall.cover(v, x, y, 3. / 8);
    for (double v : {h0, h1})
        wall.cover(a, x, v, 3. / 4);
    wall.report("boundary");
    Proof freeGap{};
    for (I band : {I(h0, f), I(g, h1)})
        freeGap.cover(a, x, band, 3. / 64);
    for (I band : {I(a0, A), I(B, a1)})
        freeGap.cover(band, x, I(f, g), 0);
    freeGap.report("ordinary");
    Proof pin{};
    for (I band : {I(a0, A), I(B, a1)})
        pin.cover(band, 0, y, 3. / 4);
    for (I band : {I(h0, A), I(B, h1)})
        pin.cover(local, 0, band, 3. / 4);
    pin.cover(local, 0, local, 45. / 64);
    pin.report("aligned");
}
