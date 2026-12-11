// Certify the full displacement torus as the cell angle decreases at fixed side ratio three.
#include "shear_lattice.hpp"
#include <cfenv>
#include <iostream>
#include <iomanip>
#include <iterator>
#include <memory>
#include <string>

using namespace shear;
struct Box {
    I u, v;
};
bool contains(Box a, Box b) {
    return a.u.lo <= b.u.lo && b.u.hi <= a.u.hi && a.v.lo <= b.v.lo && b.v.hi <= a.v.hi;
}
bool pd(I a, I b, I c) { return a.lo > 0 && c.lo > 0 && (a * c - squared(b)).lo > 0; }
constexpr double pivot = 2.125; // switches proof charts, not the transition
constexpr double last = 2.1357421875;
constexpr double acute_end = 4579. / 2048;
constexpr double core_u = .0625, core_v = .0390625;
const Box core{{.5 - core_u, .5 + core_u}, {.5 - core_v, .5 + core_v}};

struct Counts {
    std::uint64_t outer = 0, slabs = 0;
};
struct Slice {
    int k, n;
    I g;
    Model model;
    bool critical;
    Box target{};
    double trial;
    Counts count{};
    Box unresolved{};
    std::unique_ptr<Patch> center_patch;
    std::unique_ptr<Slice> lower, upper;

    Slice(int basis, int limit, I gg, Box box, double x, double y)
        : k(basis), n(limit), g(gg), model(k, n, g), critical(true), target(box),
          trial(model.energy(x, y, 0).at(0, 0).hi) {}

    Slice(int k_, int n_, I gg, bool c) : k(k_), n(n_), g(gg), model(k, n, g), critical(c) {
        if (critical && g.lo >= last) {
            target = core;
            trial = model.energy(.5, .5, 0).at(0, 0).hi;
            return;
        }
        // These floating-point guides only select a trial and a box. They have
        // no authority to reject a displacement.
        const double anchors[][3] = {
            {0, .292534, .500000},    {.5, .296897, .500000},   {1, .311405, .500000},
            {1.5, .342374, .500000},  {1.75, .370449, .500295}, {1.95, .408, .50025},
            {2, .423295, .5},         {2.05, .443489, .498955}, {2.08, .460648, .499646},
            {2.10, .474603, .506670}, {2.11, .481427, .515535}, {2.12, .487809, .529077},
            {2.125, .49099, .5377},   {2.14, .5, .57}};
        double g0 = mid(g), x = 0, y = 0;
        for (size_t i = 1; i < sizeof(anchors) / sizeof(anchors[0]); i++)
            if (g0 <= anchors[i][0]) {
                double t = (g0 - anchors[i - 1][0]) / (anchors[i][0] - anchors[i - 1][0]);
                y = anchors[i - 1][1] + t * (anchors[i][1] - anchors[i - 1][1]);
                x = anchors[i - 1][2] + t * (anchors[i][2] - anchors[i - 1][2]) - (g0 - k) * y;
                break;
            }
        // Refine by ordinary Newton steps on finite sums, used only as a guide.
        Model guide(k, 12, g0);
        for (int i = 0; i < 4; i++) {
            auto e = guide.energy(x, y, 2);
            double a = 2 * mid(e.at(2, 0)), b = mid(e.at(1, 1)), c2 = 2 * mid(e.at(0, 2)),
                   det = a * c2 - b * b;
            if (!(a > 0 && det > 0))
                break;
            double ex = mid(e.at(1, 0)), ey = mid(e.at(0, 1));
            double dx = (c2 * ex - b * ey) / det, dy = (a * ey - b * ex) / det;
            if (std::max(std::abs(dx), std::abs(dy)) > .025)
                break;
            x -= dx;
            y -= dy;
        }
        double hu = .026, hv = .013;
        if (g0 > 2.05) {
            hu = .014;
            hv = .007;
        }
        if (g0 > 2.09) {
            hu = .007;
            hv = .0035;
        }
        if (g0 > 2.111) {
            hu = .0035;
            hv = .0016;
        }
        target = c ? core : Box{{x - hu, x + hu}, {y - hv, y + hv}};
        if (!c && !(target.u.lo > 0 && target.u.hi < 1 && target.v.lo > 0 && target.v.hi < .5))
            throw std::runtime_error("the two regular neighborhoods must be disjoint");
        trial = model.energy(x, y, 0).at(0, 0).hi;
        // The two horizontal neighbors and the near pair at unit distance give
        // energy F<-4 at P=1/2, vertical distance sqrt(3)/2, since h>2.
        trial = std::min(trial, -4.);
    }

    // An entire collision neighborhood, including the excluded point itself.
    bool collision(Box z) const {
        if (z.v.hi > 1. / 32 || (z.u.hi > 1. / 16 && z.u.lo < 15. / 16))
            return false;
        // In this box q <= (1/16+0.501/32)^2+9/32^2 < 1/32.
        // For other sites on ordinary index ring j the reduced coordinates
        // have maximum absolute value >=j-1/16, after translating the pole to 0.
        // For j>=1 use 8 sum j^-5 <= 10 for each sublattice.
        I stretch = model.h2.lo >= 4 ? I(4) * reciprocal(3) : I(3) * reciprocal(2);
        I B = I(20) * power(stretch, 6);
        return (negate(squared(I(1) + power(I(1. / 32), 3) * B))).lo > trial;
    }

    bool convex(Box z, int depth = 0) const {
        auto p = model.energy(z.u, z.v, 2);
        if (pd(I(2) * p.at(2, 0), p.at(1, 1), I(2) * p.at(0, 2)))
            return true;
        if (depth == 0) {
            auto middle = model.energy(mid(z.u), mid(z.v), 2);
            if (!pd(I(2) * middle.at(2, 0), middle.at(1, 1), I(2) * middle.at(0, 2)))
                return false;
        }
        if (depth >= 14)
            return false;
        auto a = z, b = z;
        if (width(z.u) > 2 * width(z.v))
            a.u.hi = b.u.lo = mid(z.u);
        else
            a.v.hi = b.v.lo = mid(z.v);
        return convex(a, depth + 1) && convex(b, depth + 1);
    }

    bool prune(const Patch &p, Box z) const {
        if (p.coeff(z.u, z.v, 0, 0).lo > trial)
            return true;
        I ex = p.coeff(z.u, z.v, 1, 0), ey = p.coeff(z.u, z.v, 0, 1);
        if (excludes(ex) || excludes(ey))
            return true;
        I a = I(2) * p.coeff(z.u, z.v, 2, 0), b = p.coeff(z.u, z.v, 1, 1),
          c = I(2) * p.coeff(z.u, z.v, 0, 2);
        if (a.hi < 0 || c.hi < 0 || (a * c - squared(b)).hi < 0)
            return true;
        // A preconditioned stationary equation can exclude a thin tilted region.
        double a0 = mid(a), b0 = mid(b), c0 = mid(c);
        if ((k == strip_basis || g.lo >= edge_start) && p.degree == 2) {
            // The patch Hessian bounds the entire segment from its anchor to z.
            // Combine the two equations before multiplying by spatial increments.
            const I fx = p.center.at(1, 0), fy = p.center.at(0, 1), dx = z.u - I(p.x),
                    dy = z.v - I(p.y);
            if (excludes(I(c0) * fx - I(b0) * fy + (I(c0) * a - I(b0) * b) * dx +
                         (I(c0) * b - I(b0) * c) * dy) ||
                excludes(I(a0) * fy - I(b0) * fx + (I(a0) * b - I(b0) * a) * dx +
                         (I(a0) * c - I(b0) * b) * dy))
                return true;
        }
        return excludes(I(c0) * ex - I(b0) * ey) || excludes(I(a0) * ey - I(b0) * ex);
    }

    bool outer(Box z, int depth = 0, const Patch *parent = nullptr, int age = 0) {
        if (contains(target, z) || collision(z)) {
            ++count.outer;
            return true;
        }
        // Use a Taylor form anchored at the inversion center; its odd terms
        // vanish exactly for every g. This retains accuracy near the soft mode.
        if (!critical && contains(core, z)) {
            if (!center_patch)
                center_patch = std::make_unique<Patch>(model, core.u, core.v, 4, .5, .5);
            if (prune(*center_patch, z)) {
                ++count.outer;
                return true;
            }
        }
        // Avoid a pole in the first few boxes. Subdivision reaches the
        // analytic collision neighborhood before evaluating their lattice sums.
        bool pole = z.v.lo == 0 && (z.u.lo == 0 || z.u.hi == 1);
        std::unique_ptr<Patch> patch;
        if (!pole) {
            if (parent && prune(*parent, z)) {
                ++count.outer;
                return true;
            }
            if (!parent || age >= 5) {
                if (model.energy(z.u, z.v, 0).at(0, 0).lo > trial) {
                    ++count.outer;
                    return true;
                }
                patch = std::make_unique<Patch>(model, z.u, z.v, 2);
                parent = patch.get();
                age = 0;
                if (prune(*parent, z)) {
                    ++count.outer;
                    return true;
                }
            }
        }
        if (k == strip_basis && width(g) > 1. / 4194304 &&
            std::max(width(z.u), 2 * width(z.v)) <= .25 * width(g)) {
            // Only revisit the still undecided spatial box on a narrower parameter range.
            if (!lower) {
                lower = std::make_unique<Slice>(k, n, I(g.lo, mid(g)), target, .5, .5);
                upper = std::make_unique<Slice>(k, n, I(mid(g), g.hi), target, .5, .5);
            }
            return lower->outer(z, depth) && upper->outer(z, depth);
        }
        if (depth >= 34) {
            // Let a narrower angle slice resolve parameter overestimation.
            unresolved = z;
            return false;
        }
        auto a = z, b = z;
        if (width(z.u) > 2 * width(z.v))
            a.u.hi = b.u.lo = mid(z.u);
        else
            a.v.hi = b.v.lo = mid(z.v);
        return outer(a, depth + 1, parent, age + 1) && outer(b, depth + 1, parent, age + 1);
    }
    Counts totals() const {
        Counts answer{count.outer, 1};
        if (lower) {
            auto a = lower->totals(), b = upper->totals();
            answer.outer += a.outer + b.outer;
            answer.slabs = a.slabs + b.slabs;
        }
        return answer;
    }
};

Counts aggregate;
void check_slice(int k, int n, I g, bool critical, bool localized = false, int depth = 0) {
    Slice s(k, n, g, critical);
    bool stable = critical || s.convex(s.target);
    Box domain = localized ? Box{core.u, {core.v.lo, .5}} : Box{{0, 1}, {0, .5}};
    if (stable && s.outer(domain)) {
        aggregate.outer += s.count.outer;
        aggregate.slabs++;
        return;
    }
    if (depth >= 17 || width(g) < 1e-7) {
        std::cerr << std::setprecision(16) << "unresolved angle " << g.lo << " " << g.hi
                  << " target " << s.target.u.lo << " " << s.target.u.hi << " " << s.target.v.lo
                  << " " << s.target.v.hi << " convex " << stable << " last u,v "
                  << mid(s.unresolved.u) << " " << mid(s.unresolved.v) << "\n";
        throw std::runtime_error("global check failed");
    }
    check_slice(k, n, {g.lo, mid(g)}, critical, localized, depth + 1);
    check_slice(k, n, {mid(g), g.hi}, critical, localized, depth + 1);
}

// Coordinates below only guide the subdivision; every rejection is an interval test.
std::pair<double, double> edge_guide(int k, double g) {
    const double anchors[][3] = {
        {edge_start, .48535, .49688}, {2.25, .46128, .491965},  {2.26, .44934, .48965},
        {2.28, .42879, .48585},       {2.30, .41042, .48260},   {2.32, .39333, .47968},
        {2.35, .3694, .4757},         {2.40, .33291, .46988},   {2.44, .30627, .46575},
        {2.48, .28156, .46202},       {2.5, .26986, .46027},    {2.52, .25856, .45861},
        {2.60, .21682, .45268},       {2.65, .1929, .4496},     {2.70, .16986, .44707},
        {2.75, .14675, .44555},       {2.80, .12144, .44622},   {2.82, .10967, .44779},
        {2.85, .087659, .453355},     {2.87, .066142, .462008}, {2.88, .049916, .470186},
        {2.885, .038326, .47665},     {2.89, .019466, .487904}, {edge_end, 0, .5}};
    for (size_t i = 1; i < std::size(anchors); i++)
        if (g <= anchors[i][0]) {
            const auto &a = anchors[i - 1], &b = anchors[i];
            double f = (g - a[0]) / (b[0] - a[0]), v = a[2] + f * (b[2] - a[2]);
            return {a[1] + f * (b[1] - a[1]) + (k - 2) * v, v};
        }
    throw std::runtime_error("guide outside parameter range");
}

const Box half_torus{{0, 1}, {0, .5}};
const Box edge_core{{.5 - 1. / 32, .5 + 1. / 32}, {.5 - 1. / 32, .5 + 1. / 32}};
Box around(double x, double y, double hx, double hy) {
    return {{x - hx, x + hx}, {y - hy, y + hy}};
}

void edge_localize(int k, int n, I g, Box domain, Box wide, bool fine = false, int depth = 0) {
    const double gm = mid(g);
    auto [x, y] = edge_guide(k, gm);
    Box target = wide;
    if (fine) {
        double hx = .014, hy = .006;
        if (gm < 2.32 || gm > 2.85) {
            hx = .004;
            hy = .002;
        }
        target = around(x, y, hx, hy);
        if (!(target.v.hi < .5 && target.v.lo > 0 && target.u.lo > 0 && target.u.hi < 1))
            throw std::runtime_error("regular neighborhoods must be disjoint");
    }
    Slice s(k, n, g, target, x, y);
    bool stable = !fine || s.convex(target);
    if (stable && s.outer(domain)) {
        aggregate.outer += s.count.outer;
        aggregate.slabs++;
        return;
    }
    if (depth >= 18 || width(g) < 1e-8) {
        std::cerr << std::setprecision(16) << "unresolved g " << g.lo << " " << g.hi << " fine "
                  << fine << " convex " << stable << " target " << x << " " << y << " last "
                  << mid(s.unresolved.u) << " " << mid(s.unresolved.v) << std::endl;
        throw std::runtime_error("edge localization failed");
    }
    edge_localize(k, n, {g.lo, gm}, domain, wide, fine, depth + 1);
    edge_localize(k, n, {gm, g.hi}, domain, wide, fine, depth + 1);
}

void edge_global(double lo, double hi) {
    if (!(edge_start <= lo && lo < hi && hi <= edge_end))
        throw std::runtime_error("invalid edge range");
    for (double a = lo; a < hi;) {
        int k = a < 2.5 ? 2 : 3;
        double b = std::min(hi, a + 1. / 128);
        for (double stop : {regular_start, 2.5, midpoint_start})
            if (a < stop)
                b = std::min(b, stop);
        I g(a, b);
        auto [u, v] = edge_guide(k, mid(g));
        Box coarse = around(u, v, .14, .08);
        edge_localize(k, 6, g, half_torus, coarse);
        coarse.v.hi = std::min(.5, coarse.v.hi);
        if (a < regular_start || a >= midpoint_start) {
            edge_localize(k, 8, g, coarse, a < regular_start ? core : edge_core);
        } else {
            Box wide = around(u, v, .050, .025);
            edge_localize(k, 8, g, coarse, wide);
            wide.v.hi = std::min(.5, wide.v.hi);
            edge_localize(k, 10, g, wide, wide, true);
        }
        std::cout << std::setprecision(std::numeric_limits<double>::max_digits10) << "g through "
                  << b << " slabs " << aggregate.slabs << " accepted boxes " << aggregate.outer
                  << std::endl;
        a = b;
    }
}

void strip_global(double start, double end, bool bridge = false) {
    if (!((bridge ? strip_end : strip_start) <= start && start < end &&
          end <= (bridge ? bridge_end : strip_end)))
        throw std::runtime_error("invalid fixed-shear range");
    const Box target = around(.5, .5, bridge ? bridge_radius_u : strip_radius, strip_radius);
    for (double a = start; a < end;) {
        const double b = std::min(end, a + 1. / 16);
        Slice s(strip_basis, 8, I(a, b), target, .5, .5);
        if (!s.outer(half_torus))
            throw std::runtime_error("fixed-shear full torus unresolved");
        auto c = s.totals();
        aggregate.outer += c.outer;
        aggregate.slabs += c.slabs;
        std::cout << std::setprecision(17) << "lambda through " << b << " parameter leaves "
                  << aggregate.slabs << " accepted boxes " << aggregate.outer << std::endl;
        a = b;
    }
}

int main(int argc, char **argv) {
    static_assert(std::numeric_limits<double>::is_iec559 &&
                  std::numeric_limits<double>::digits == 53);
    if (std::fegetround() != FE_TONEAREST)
        throw std::runtime_error("round-to-nearest required");
    if (argc > 1 && std::string(argv[1]) == "strip-bridge") {
        strip_global(strip_end, bridge_end, true);
        return 0;
    }
    if (argc > 1 && std::string(argv[1]) == "strip") {
        strip_global(argc > 2 ? std::stod(argv[2]) : strip_start,
                     argc > 3 ? std::stod(argv[3]) : strip_end);
        return 0;
    }
    if (argc > 1 && std::string(argv[1]) == "edge") {
        edge_global(argc > 2 ? std::stod(argv[2]) : edge_start,
                    argc > 3 ? std::stod(argv[3]) : edge_end);
        return 0;
    }
    bool acute = argc > 1 && std::string(argv[1]) == "acute";
    int requested = argc > 1 && !acute ? std::stoi(argv[1]) : 0;
    if (requested != 0 && (requested < 5 || requested > 64))
        throw std::runtime_error("invalid cutoff");
    double start = acute ? last : 0., end = acute ? acute_end : last;
    double lo = argc > 2 ? std::stod(argv[2]) : start, hi = argc > 3 ? std::stod(argv[3]) : end;
    if (!(start <= lo && lo < hi && hi <= end))
        throw std::runtime_error("invalid range");
    for (double a = lo; a < hi;) {
        int k = a < .5 ? 0 : (a < 1.5 ? 1 : 2);
        double step = acute ? 13. / 1024 : .03125;
        double b = std::min({a + step, hi, k < 2 ? k + .5 : end, a < pivot ? pivot : end});
        for (double end : {1.875, 2.09375, 2.109375})
            if (a < end)
                b = std::min(b, end);
        int n = requested
                    ? requested
                    : (a < 1.875 || a >= pivot ? 6 : (a < 2.09375 ? 8 : (a < 2.109375 ? 10 : 12)));
        if (a >= 2.09375 && a < pivot) {
            check_slice(k, 6, {a, b}, true);
            check_slice(k, n, {a, b}, false, true);
        } else
            check_slice(k, n, {a, b}, a >= pivot);
        std::cout << std::setprecision(13) << "g through " << b << " slabs " << aggregate.slabs
                  << " accepted boxes " << aggregate.outer << std::endl;
        a = b;
    }
}
