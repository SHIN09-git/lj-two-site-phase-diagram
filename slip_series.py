"""Fourier components in physical row coordinates, through order two."""

from dataclasses import dataclass

from flint import arb

from height_points import evaluate, polynomials
from slip_bounds import C, require


@dataclass
class Jet:
    value: arb
    a: arb
    y: arb
    aa: arb
    ay: arb
    yy: arb

    def __add__(self, other):
        return Jet(
            *(i + j for i, j in zip(self.entries(), other.entries(), strict=True))
        )

    def __sub__(self, other):
        return Jet(
            *(i - j for i, j in zip(self.entries(), other.entries(), strict=True))
        )

    def entries(self):
        return self.value, self.a, self.y, self.aa, self.ay, self.yy


def horizontal(a):
    p, q = arb(12).zeta() * a**-12, -2 * arb(6).zeta() * a**-6
    return Jet(
        p + q, (-12 * p - 6 * q) / a, arb(0), (156 * p + 42 * q) / a**2, arb(0), arb(0)
    )


def component(p):
    s = 2 * p - 1
    # For a term z^m exp(-z)/(a Y^s), multiply each derivative by
    # a^i Y^j before collecting coefficients.
    P = polynomials(p)[0]
    polys = [[arb(0)] * (len(P) + 2) for _ in range(6)]
    for m, c in enumerate(P):
        d = s - m
        terms = [
            (1,),
            (-m - 1, 1),
            (-d, -1),
            ((m + 1) * (m + 2), -2 * (m + 2), 1),
            ((m + 1) * d, m + 2 - d, -1),
            (d * (d + 1), 2 * d, 1),
        ]
        for Q, values in zip(polys, terms, strict=True):
            for j, v in enumerate(values):
                Q[m + j] += c * v
    return s, (-2 if p == 3 else 1) * C(p), polys


class Series:
    def __init__(self, cut=32):
        self.cut = cut
        self.pi2 = 2 * arb.pi()
        self.terms = [component(p) for p in (3, 6)]
        require(cut >= 32, "harmonic cutoff")
        for s, c, polys in self.terms:
            for poly in polys:
                require(sum(abs(x) for x in poly) < 1000, "coefficient sum")
            require(
                2 * abs(c) * arb(16) / 15 * (arb(16) / 13) ** s * 2 < 100, "prefactor"
            )
        # For q=k*l>cut, z>=5q, all entries (with y derivatives weighted
        # by k) together use at most 10^6 z^7 exp(-z) per mode pair.
        self.error = self.tail(cut + 1)
        require(self.error < arb("1e-46"), "omitted harmonics")

    @staticmethod
    def tail(j):
        return (
            10**6
            * j
            * (5 * j) ** 7
            * (-5 * arb(j)).exp()
            / (1 - (arb(j + 1) / j) ** 8 * (-arb(5)).exp())
        )

    def mode(self, a, y, half, first, last, order=2):
        """Finite harmonic sum, endpoints included. Mode zero is the DC."""
        size = (1, 3, 6)[order]
        out = [arb(0) for _ in range(6)]
        if first <= last:
            for s, c, polys in self.terms:
                w = c / a * y**-s
                for l in range(first, last + 1):
                    z = self.pi2 * l * y / a
                    factor = (
                        w if not l else (-2 if half and l % 2 else 2) * (-z).exp() * w
                    )
                    for j in range(size):
                        out[j] += factor * evaluate(polys[j], z)
        return Jet(
            out[0],
            out[1] / a,
            out[2] / y,
            out[3] / a**2,
            out[4] / (a * y),
            out[5] / y**2,
        )

    def regular_dc(self, a, b, start=1):
        # Sum W_DC(a,k*b), with derivatives w.r.t. (a,b).
        out = [arb(0) for _ in range(6)]
        for s, c, polys in self.terms:
            t = c / a * b**-s * arb(s).zeta(arb(start))
            for j, poly in enumerate(polys):
                out[j] += t * poly[0]
        return Jet(
            out[0],
            out[1] / a,
            out[2] / b,
            out[3] / a**2,
            out[4] / (a * b),
            out[5] / b**2,
        )

    def regular(self, a, b):
        require(
            arb(15) / 16 <= a <= arb(65) / 64 and b >= arb(13) / 16, "regular range"
        )
        out = horizontal(a) + self.regular_dc(a, b)
        for k in range(1, self.cut + 1):
            t = self.mode(a, k * b, k % 2, 1, self.cut // k)
            out += Jet(t.value, t.a, k * t.y, t.aa, k * t.ay, k * k * t.yy)
        return Jet(*(v + arb(0, self.error) for v in out.entries()))
