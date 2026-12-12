// Common enclosures for complete rows in the finite-height strip.
#pragma once
#include "height_rows.hpp"
#include "phase_series.hpp"

namespace phase_rows {
using namespace phase;
using namespace height;
constexpr int remote_count = 9;
struct Box {
    I x, d, z, e;
};
inline std::map<Key, Row> rows;
inline const Row &stored(I x, I y) {
    return rows.try_emplace(Key{x.lo, x.hi, y.lo, y.hi}, x, y).first->second;
}
inline I abs_interval(I x) {
    if (x.lo >= 0)
        return x;
    if (x.hi <= 0)
        return negate(x);
    return I(0, absmax(x));
}
// For y>=1, bound the nonzero modes at a dyadic lower bound.
inline const FourierError &remote_error(int p, double y) {
    if (y < 1)
        throw std::runtime_error("row too near");
    static const FourierError table[][6] = {{{3, 2}, {3, 3}, {3, 4}, {3, 5}, {3, 6}, {3, 8}},
                                            {{6, 2}, {6, 3}, {6, 4}, {6, 5}, {6, 6}, {6, 8}}};
    return table[p == 6]
                [y >= 4 ? 5 : (y >= 3 ? 4 : (y >= 2.5 ? 3 : (y >= 2 ? 2 : (y >= 1.5 ? 1 : 0))))];
}
inline Derivatives vertical(I y, int p) {
    const auto &e = remote_error(p, y.lo);
    int s = 2 * p - 1;
    const I inv = reciprocal(y), v = integral_constant(p) * power(inv, s);
    return {v + e.val, e.first,  negate(I(s) * v * inv) + e.first,
            e.second,  e.second, I(s * (s + 1)) * squared(inv) * v + e.second};
}
inline I tail(I h, int l) {
    I a = reciprocal(h), b = reciprocal(remote_count);
    return I(2) * power(a, l) * power(b, l - 1) * reciprocal(l - 1) +
           I(2 * l) * reciprocal(l - 1) * power(a, l - 1) * power(b, l - 2) * reciprocal(l - 2);
}
inline I ref_row(int p) {
    I v(0);
    for (int j = 1; j <= 32; ++j)
        v = v + I(2) * power(reciprocal(j), 2 * p);
    return v + I(0, (I(2) * power(reciprocal(32), 2 * p - 1) * reciprocal(2 * p - 1)).hi);
}
inline I background(int p, I phase, I h) {
    // Only the first pair of background rows can require a phase.
    static const I center[] = {ref_row(3), ref_row(6)};
    I bg = center[p == 6];
    if (h.lo >= 1.5)
        return bg + I(2) * vertical(h, p).value;
    I x = abs_interval(phase);
    x = intersect(x, {0, 1});
    const auto &near = stored(x, h);
    return bg + I(2) * near.evaluate(p == 3, p == 6).value;
}
inline Fields higher(I d, I e) {
    I h = intersect(d + e, {bottom, top});
    Fields all{};
    for (int i = 0; i < 2; ++i) {
        int p = i ? 6 : 3, l = 2 * p;
        auto &out = all[i];
        for (int n = 2; n <= remote_count; ++n) {
            I y = I(n) * h;
            out = out + vertical(y + d, p) + reflect_y(vertical(y + e, p));
            out.value = out.value + I(2) * vertical(y, p).value;
        }
        out.value = out.value + I(0, (I(4) * tail(h.lo, l)).hi);
        I a = sym((I(2 * l) * tail(h.lo, l + 1)).hi),
          b = sym((I(2 * l * (l + 1)) * tail(h.lo, l + 2)).hi);
        out.x = out.x + a;
        out.y = out.y + a;
        out.xx = out.xx + b;
        out.xy = out.xy + b;
        out.yy = out.yy + b;
    }
    return all;
}
inline const Fields &cache_higher(I d, I e) {
    static std::map<Key, Fields> cache;
    if (cache.size() > 32768)
        cache.clear();
    auto [it, added] = cache.try_emplace(Key{d.lo, d.hi, e.lo, e.hi});
    if (added)
        it->second = higher(d, e);
    return it->second;
}
inline Derivatives distant_one(I x, I y, int p) {
    if (y.lo >= 1.5)
        return vertical(y, p);
    I arg = x - I(std::floor(mid(x)));
    if (arg.hi > 1)
        arg = arg - I(1);
    bool reflect = arg.hi <= 0;
    if (reflect)
        arg = negate(arg);
    // When straddling phase zero evaluate by symmetry and enclose odd terms.
    bool both = arg.lo < 0;
    arg = abs_interval(arg);
    if (arg.hi > 1)
        throw std::runtime_error("phase range");
    auto val = stored(arg, y).evaluate(p == 3, p == 6);
    if (reflect) {
        val.x = negate(val.x);
        val.xy = negate(val.xy);
    }
    if (both) {
        val.x = sym(absmax(val.x));
        val.xy = sym(absmax(val.xy));
    }
    return val;
}
inline Fields outer(I x, I d, I z, I e) {
    const I h = intersect(d + e, {bottom, top}), t = x - z;
    Fields s = cache_higher(d, e);
    for (int i = 0; i < 2; ++i) {
        int p = i ? 6 : 3;
        auto &a = s[i];
        a = a + distant_one(x + t, h + d, p) + reflect_y(distant_one(z - t, h + e, p));
        a.value = a.value + background(p, t, h);
    }
    return s;
}

} // namespace phase_rows
