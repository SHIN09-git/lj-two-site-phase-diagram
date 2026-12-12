// Spherical section of the marked two-site energy at distance 1/sqrt(2).
// For the nearest atom at this distance both neighboring gaps are >=1/2.
#include "force_blocks.hpp"
#include "stacking_rows.hpp"
namespace distlj {
using namespace allcrit;
constexpr double r = 1. / 2048;
struct Count {
    std::uint64_t empty{}, value{}, gradient{}, center{};
} count;

void local() {
    I box(.5 - r, .5 + r);
    Box q{box, box, box, box};
    auto t = complete(q, 3), u = complete(q, 6);
    auto X = hess(t, u, false), Y = hess(t, u, true);
    I scale = I(.5) * squared(t.v * reciprocal(u.v));
    Block A{scale * X.a - I(64), scale * X.b, scale * X.c - I(64)};
    Block B{scale * Y.a + I(64), scale * Y.b, scale * Y.c};
    if (!(A.index() == 0 && B.index() == 0))
        throw std::runtime_error("center quadratic forms");
}

bool check(I x, I z, I e, bool debug = false) {
    I d = intersect(stacklj::root(I(.5) - squared(x)), {.5, .75});
    if ((d + e).lo > top) {
        ++count.empty;
        return true;
    }
    if (x.lo >= .5 - r && d.hi <= .5 + r && z.lo >= .5 - r && z.hi <= .5 + r && e.hi <= .5 + r) {
        ++count.center;
        return true;
    }
    if (width(z) > .125 || width(e) > .125 || width(x) > .125)
        return false;
    if (rows.size() > 32768)
        rows.clear();
    Box b{x, d, z, e};
    auto a = complete(b, 3, false), c = complete(b, 6, false);
    if (a.v.lo <= 0 || c.v.lo <= 0)
        return false;
    if ((squared(a.v) - I(267) * reciprocal(50) * c.v).hi < 0) {
        ++count.value;
        return true;
    }
    I k = I(2) * c.v * reciprocal(a.v);
    I X = c.x - k * a.x, Z = c.z - k * a.z, D = c.d - k * a.d, E = c.e - k * a.e;
    I g = X - x * reciprocal(d) * D;
    if (excludes(Z) || E.hi < 0 || (e.lo > .5 && E.lo > 0) || g.lo > 0 || (x.hi < .5 && g.hi < 0)) {
        ++count.gradient;
        return true;
    }
    if (debug) {
        std::cerr << std::setprecision(15) << "x,d,z,e,energy,g,Z,E";
        for (I v : {x, d, z, e, negate(I(.5) * squared(a.v) * reciprocal(c.v)), g, Z, E})
            std::cerr << " [" << v.lo << "," << v.hi << "]";
        std::cerr << std::endl;
    }
    return false;
}
void cover(I x, I z, I e, int depth = 0) {
    if (check(x, z, e))
        return;
    if (depth > 58) {
        check(x, z, e, true);
        throw std::runtime_error("distance");
    }
    if (width(x) >= std::max(width(z), width(e))) {
        cover({x.lo, mid(x)}, z, e, depth + 1);
        cover({mid(x), x.hi}, z, e, depth + 1);
    } else if (width(z) >= width(e)) {
        cover(x, {z.lo, mid(z)}, e, depth + 1);
        cover(x, {mid(z), z.hi}, e, depth + 1);
    } else {
        cover(x, z, {e.lo, mid(e)}, depth + 1);
        cover(x, z, {mid(e), e.hi}, depth + 1);
    }
}
} // namespace distlj
int main(int argc, char **argv) try {
    using namespace distlj;
    height::check_arithmetic();
    local();
    int start = argc > 1 ? std::stoi(argv[1]) : 0, stop = argc > 2 ? std::stoi(argv[2]) : 8;
    if (start < 0 || stop > 8 || start >= stop)
        throw std::runtime_error("range");
    std::cout << "part,empty,energy,gradient,center\n";
    for (int j = start; j < stop; ++j) {
        count = {};
        cover({j / 16., (j + 1) / 16.}, {0, 1}, {.5, 2.5});
        std::cout << j << "," << count.empty << "," << count.value << "," << count.gradient << ","
                  << count.center << std::endl;
    }
    return 0;
} catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
}
