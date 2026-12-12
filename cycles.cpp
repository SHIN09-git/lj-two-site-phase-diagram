// A low path along the four sides of a square and a filling over its interior.
// The signs are for energy per atom, after minimizing the scale pointwise.
#include "force_blocks.hpp"
namespace circuits {
using namespace allcrit;
constexpr double side_r = 1. / 32, middle_r = 1. / 32;
constexpr double md = 919855. / 1048576, me = 1040988. / 1048576, dr = 1. / 32768;
const I D(md - dr, md + dr), B(me - dr, me + dr);
enum Mode { side_axis, side, corner, band, origin, outer_x, outer_z_plus, outer_z_minus };
const char *names[] = {"side_axis", "side",    "corner",       "band",
                       "origin",    "outer_x", "outer_z_plus", "outer_z_minus"};
struct Count {
    std::uint64_t energy{}, curve{};
} count;
bool test(Mode m, Box q, bool debug = false) {
    if (width(q.z) > .125 || width(q.x) > .125 || width(q.d) > .125 || width(q.e) > .125)
        return false;
    if (rows.size() > 32768)
        rows.clear();
    auto [x, d, z, e] = q;
    bool middle = m == origin;
    bool lateral = m == side_axis;
    auto a = complete(q, 3, middle || lateral), b = complete(q, 6, middle || lateral);
    if (a.v.lo <= 0 || b.v.lo <= 0)
        return false;
    if (middle || lateral) {
        auto mat = hess(a, b, false);
        if ((middle && mat.index() == 2) || (lateral && mat.c.hi < 0)) {
            ++count.curve;
            return true;
        }
        return false;
    }
    // E must be strictly below the corresponding certified comparison level.
    I threshold = m == side     ? I(30165) * reciprocal(10000)
                  : m == corner ? I(773. / 256)
                  : m == band   ? I(43. / 16)
                                : I(26705) * reciprocal(10000);
    if ((squared(a.v) - I(2) * threshold * b.v).lo > 0) {
        ++count.energy;
        return true;
    }
    if (debug) {
        std::cerr << names[m] << " x,d,z,e,E,\n";
        for (auto v : {x, d, z, e, negate(I(.5) * squared(a.v) * reciprocal(b.v))})
            std::cerr << " [" << v.lo << "," << v.hi << "]";
        std::cerr << "\n";
    }
    return false;
}
void cover(Mode m, Box q, int depth = 0) {
    if (test(m, q))
        return;
    if (depth > 56) {
        test(m, q, true);
        throw std::runtime_error("unresolved loop");
    }
    Box p = q;
    I *a[] = {&q.x, &q.d, &q.z, &q.e}, *b[] = {&p.x, &p.d, &p.z, &p.e};
    double weights[] = {width(q.x), width(q.d) * 2, width(q.z), width(q.e) * 2};
    if (m == side || m == side_axis)
        weights[1] = weights[3] = 0;
    int k = int(std::max_element(weights, weights + 4) - weights);
    double midpt = mid(*a[k]);
    if (!(a[k]->lo < midpt && midpt < a[k]->hi))
        throw std::runtime_error("subdivision");
    a[k]->hi = b[k]->lo = midpt;
    cover(m, q, depth + 1);
    cover(m, p, depth + 1);
}
void run(Mode m, Box q) {
    count = {};
    cover(m, q);
    std::cout << names[m] << "," << count.energy << "," << count.curve << std::endl;
}
} // namespace circuits
int main() try {
    using namespace circuits;
    height::check_arithmetic();
    std::cout << "region,energy,curvature" << std::endl;
    run(side_axis, {.5, D, {0, side_r}, B});
    run(side, {.5, D, {side_r, .5}, B});
    run(corner, {.5, {55. / 64, 1}, .5, {55. / 64, 1}});
    run(band, {.5, {7. / 8, 1}, {0, .5}, {63. / 64, 1}});
    run(origin, {{0, middle_r}, 1, {-middle_r, middle_r}, 1});
    run(outer_x, {{middle_r, .5}, 1, {-.5, .5}, 1});
    run(outer_z_plus, {{0, middle_r}, 1, {middle_r, .5}, 1});
    run(outer_z_minus, {{0, middle_r}, 1, {-.5, -middle_r}, 1});
    return 0;
} catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
}
