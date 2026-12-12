// In a marked cell, any path that changes the lift of u within the
// central shear strip has to cross u=0 mod 1. Prove E>-3 on this section.
#include "phase_rows.hpp"
#include <string>

namespace barrier {
using namespace phase_rows;
struct Count {
    std::uint64_t collision{}, energy{};
} count;
bool check(I t, I v, I h) {
    const I x = intersect(t * v, {0, .25});
    const I d = v * h;
    const I e = (I(1) - v) * h;
    const I z = intersect(I(1) - t * (I(1) - v), {.5, 1});
    auto r2 = squared(x) + squared(d);
    if (r2.hi <= 25. / 256) {
        ++count.collision;
        return true;
    }
    if (r2.lo < .04 || width(x) > .125 || width(z) > .25 || width(d) > .125 || width(e) > .25)
        return false;
    if (rows.size() > 32768)
        rows.clear();
    auto rest = outer(x, d, z, e);
    const Row &a = stored(x, d), &b = stored(z, e);
    auto local = [&](I l, I k) { return a.evaluate(l, k).value + b.evaluate(l, k).value; };
    const I T = local(1, 0) + rest[0].value, U = local(0, 1) + rest[1].value;
    if ((squared(T) - I(6) * U).hi < 0) {
        ++count.energy;
        return true;
    }
    const I C(mid(T)), m = I(2) * C;
    const I gap =
        local(m, -6) + m * rest[0].value - I(6) * rest[1].value - squared(C) + squared(T - C);
    if (gap.hi < 0) {
        ++count.energy;
        return true;
    }
    return false;
}
void cover(I t, I v, I h, int depth = 0) {
    if (check(t, v, h))
        return;
    if (depth > 52)
        throw std::runtime_error("unresolved seam");
    if (width(t) >= std::max(2 * width(v), width(h) * .5)) {
        cover({t.lo, mid(t)}, v, h, depth + 1);
        cover({mid(t), t.hi}, v, h, depth + 1);
    } else if (width(v) * 2 >= width(h) * .5) {
        cover(t, {v.lo, mid(v)}, h, depth + 1);
        cover(t, {mid(v), v.hi}, h, depth + 1);
    } else {
        cover(t, v, {h.lo, mid(h)}, depth + 1);
        cover(t, v, {mid(h), h.hi}, depth + 1);
    }
}
} // namespace barrier
int main() try {
    using namespace barrier;
    height::check_arithmetic();
    std::cout << "part,collision,energy\n";
    for (int i = 0; i < 8; ++i) {
        count = {};
        cover({i / 16., (i + 1) / 16.}, {0, .5}, {1, top});
        std::cout << i << "," << count.collision << "," << count.energy << std::endl;
    }
    return 0;
} catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
}
