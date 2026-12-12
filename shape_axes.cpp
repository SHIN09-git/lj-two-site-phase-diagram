// Simultaneous stationarity in height and shift on both shear axes.
// Coordinates d,e are independent; H=d+e.
// On the aligned axis we only need the centered path d=e.
#include "phase_rows.hpp"
#include <string>
namespace edges {
using namespace phase_rows;
constexpr double upper = 549. / 256;
struct Field {
    I val, d, e, dd, de, ee;
    void add(const Derivatives &a, int i, int j, int mult = 1) {
        val = val + I(mult) * a.value;
        d = d + I(mult * i) * a.y;
        e = e + I(mult * j) * a.y;
        dd = dd + I(mult * i * i) * a.yy;
        de = de + I(mult * i * j) * a.yy;
        ee = ee + I(mult * j * j) * a.yy;
    }
};
Field eval(bool half, int p, I d, I e, I h) {
    const int l = 2 * p;
    static const std::array<I, 2> center{{ref_row(3), ref_row(6)}};
    Field a{center[p == 6]};
    auto row_at = [&](bool offset, I y, int i, int j, int mult = 1) {
        if (y.lo >= 1.5) {
            a.add(vertical(y, p), i, j, mult);
        } else {
            auto z = stored(offset ? .5 : 0., y).evaluate(p == 3, p == 6);
            a.add(z, i, j, mult);
        }
    };
    row_at(true, d, 1, 0);
    row_at(!half, e, 0, 1);
    for (int n = 1; n <= remote_count; ++n) {
        const bool odd = half && n % 2;
        row_at(odd, I(n) * h, n, n, 2);
        row_at(!odd, I(n) * h + d, n + 1, n);
        row_at(!half || odd, I(n) * h + e, n, n + 1);
    }
    I error = I(4) * tail(h.lo, l);
    I k = I(remote_count + 1) * reciprocal(remote_count) * reciprocal(h.lo);
    auto g = sym((I(l) * k * error).hi), q = sym((I(l * (l + 1)) * squared(k) * error).hi);
    a.val = a.val + I(0, error.hi);
    a.d = a.d + g;
    a.e = a.e + g;
    a.dd = a.dd + q;
    a.de = a.de + q;
    a.ee = a.ee + q;
    return a;
}
struct Count {
    std::uint64_t outside{}, energy{}, gradient{}, neg{}, pos{};
} count;
bool check(bool half, I d, I e, bool debug = false) {
    I h = d + e;
    if (d.lo > e.hi || h.hi < (half ? bottom : 1.) || h.lo > upper) {
        ++count.outside;
        return true;
    }
    h = intersect(h, {half ? bottom : 1., upper});
    if (width(d) > .03125 || width(e) > .03125)
        return false;
    if (rows.size() > 32768)
        rows.clear();
    auto t = eval(half, 3, d, e, h), u = eval(half, 6, d, e, h);
    if (t.val.lo <= 0 || u.val.lo <= 0)
        return false;
    if ((squared(t.val) - I(3) * u.val).hi < 0) {
        ++count.energy;
        return true;
    }
    I beta = u.val * reciprocal(t.val);
    I g = u.d - I(2) * beta * t.d, k = u.e - I(2) * beta * t.e;
    if (excludes(g) || excludes(k)) {
        ++count.gradient;
        return true;
    }
    I a = I(2) * beta, b = a * reciprocal(t.val);
    I A = u.dd - a * t.dd - b * squared(t.d);
    I B = u.de - a * t.de - b * t.d * t.e;
    I C = u.ee - a * t.ee - b * squared(t.e);
    I test = half ? A * C - squared(B) : A + I(2) * B + C;
    if (h.hi < 1.25 && test.hi < 0) {
        ++count.neg;
        return true;
    }
    if (h.lo > 1.25 && test.lo > 0) {
        ++count.pos;
        return true;
    }
    if (debug) {
        std::cerr << " T,U,beta,g,k,A,B,C,test ";
        for (I v : {t.val, u.val, beta, g, k, A, B, C, test})
            std::cerr << " [" << v.lo << "," << v.hi << "]";
        std::cerr << "\n";
    }
    return false;
}
void verify(bool half, I d, I e, int depth = 0) {
    if (check(half, d, e))
        return;
    if (depth > 58) {
        std::cerr << std::setprecision(16) << "unexpected critical point " << half << " " << d.lo
                  << " " << d.hi << " " << e.lo << " " << e.hi;
        check(half, d, e, true);
        throw std::runtime_error("unresolved height");
    }
    if (!half) {
        I x(d.lo, mid(d)), y(mid(d), d.hi);
        verify(false, x, x, depth + 1);
        verify(false, y, y, depth + 1);
    } else if (width(d) >= width(e)) {
        verify(true, {d.lo, mid(d)}, e, depth + 1);
        verify(true, {mid(d), d.hi}, e, depth + 1);
    } else {
        verify(true, d, {e.lo, mid(e)}, depth + 1);
        verify(true, d, {mid(e), e.hi}, depth + 1);
    }
}
// For H>=547/256 and H/2<=e<=9/8 the two nearest rows have
// distance y in [1,9/8].  On either row e>=max(y,547/256-y).
void tall() {
    const I base = height::far_part({1., 9. / 8}, {1., 9. / 8}, 3, false).value;
    for (int i = 0; i < 64; ++i) {
        I y(1 + i / 512., 1 + (i + 1) / 512.);
        I gamma = power(reciprocal(std::max({top / 2, y.lo, (I(top) - y).lo})), 6);
        for (int j = 0; j < 64; ++j) {
            I x(j / 128., (j + 1) / 128.);
            auto a = Row(x, y).evaluate(negate(gamma), 1);
            if ((I(1) + a.value - I(.5) * gamma * base).lo <= 0)
                throw std::runtime_error("tall force");
        }
    }
}
} // namespace edges
int main(int argc, char **argv) try {
    using namespace edges;
    height::check_arithmetic();
    tall();
    int start = argc >= 2 ? std::stoi(argv[1]) : -1, end = argc >= 3 ? std::stoi(argv[2]) : 18;
    if (start < -1 || end > 18 || start >= end)
        throw std::runtime_error("range");
    std::cout << "part,outside,energy,gradient,negative,positive\n";
    for (int j = start; j < end; ++j) {
        count = {};
        if (j < 0)
            verify(false, {.5, upper / 2}, {.5, upper / 2});
        else
            verify(true, {j / 16., (j + 1) / 16.}, {3. / 8, 19. / 8});
        std::cout << j << "," << count.outside << "," << count.energy << "," << count.gradient
                  << "," << count.neg << "," << count.pos << std::endl;
    }
    return 0;
} catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
}
