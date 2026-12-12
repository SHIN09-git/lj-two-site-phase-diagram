"""Illustrations for the angular paper. No pixel or plot is used in a certificate."""

from functools import cache
from math import cos, pi, sin, sqrt

from figures import (
    BLUE,
    DARK,
    GRAY,
    LINE,
    MUTE,
    OCHRE,
    SEA,
    TAN,
    TEAL,
    WHITE,
    boundary,
    box,
    curve,
    dot,
    grid,
    label,
    line,
    make,
)


@cache
def outline():
    data = boundary()
    ray = [complex(x, y) for x, y in data[::12] + [data[-1]]]
    top = ray + [-z.conjugate() for z in reversed(ray)]
    return top + [-1 / z for z in top]


def upper():
    c = make("fig-domains", 221)
    X = lambda x: 44 + 84 * x
    Y = lambda y: 18 + 84 * y
    loc = lambda z: (X(z.real), Y(z.imag))
    for j in range(4):
        line(c, X(j), Y(0), X(j), Y(2.29), LINE, 0.7)
        label(c, X(j), 5, str(j), 8, MUTE, align="center")
        if j < 3:
            for q, r in [(j, 0.5), (j, 0.25), (j + 0.5, 0.25)]:
                curve(
                    c,
                    [
                        (X(q + r + r * cos(phi)), Y(r * sin(phi)))
                        for phi in grid(0, pi, 100)
                    ],
                    LINE,
                    0.65,
                )
            for f in (
                lambda z: z / (1 + z),
                lambda z: z / (1 + 2 * z),
                lambda z: (z + 1) / (z + 2),
            ):
                curve(c, [loc(f(z) + j) for z in outline()], TEAL, 0.6, SEA, True)
        curve(c, [loc(z + j) for z in outline()], TEAL, 0.95, SEA, True)
        line(c, X(j), Y(0.465), X(j), Y(2.14), "#75A7A4", 0.5, [2, 2])
        curve(
            c,
            [(X(j + x), Y(sqrt(1 - x * x))) for x in grid(-0.13087, 0.13087, 30)],
            TEAL,
            0.42,
        )
    line(c, X(-0.4), Y(0), X(3.38), Y(0), MUTE, 0.9)
    for j in [1, 2]:
        line(c, 8, Y(j), 15, Y(j), LINE, 0.6)
        label(c, 5, Y(j) - 2.5, str(j), 7.8, MUTE, align="right")
    label(c, 12, 209, "Y", 9, DARK, "Helvetica-Oblique")
    label(c, 329, 5, "X", 9, DARK, "Helvetica-Oblique")
    pts = [(X(sqrt(5) * cos(t)), Y(sqrt(5) * sin(t))) for t in grid(pi / 2, 0, 250)]
    curve(c, pts, OCHRE, 1.6)
    dot(c, *pts[0], 2.5, OCHRE, WHITE, 1)
    dot(c, *pts[-1], 2.6, OCHRE)
    label(c, pts[-1][0] + 2, 5, "R", 8.3, OCHRE, "Helvetica-Oblique")
    label(c, X(0) + 6, Y(2.24) + 3, "90 degrees", 8, OCHRE)
    label(c, X(0), Y(1.44), "K", 10, TEAL, "Helvetica-Bold", "center")
    line(c, 342, 10, 342, 212, LINE)
    label(c, 353, 195, "One angular path", 10, DARK, "Helvetica-Bold")
    label(c, 353, 181, "R = square root of 5", 8.6, MUTE)
    for j, (title, info, col) in enumerate(
        [
            ("One minimum", "Copies of K", TEAL),
            ("Two minima", "Outside the copies", OCHRE),
            ("Cell angle", "Decreasing to zero", OCHRE),
        ]
    ):
        y = 152 - 46 * j
        if j == 0:
            box(c, 353, y - 2, 14, 8, SEA)
            line(c, 353, y - 2, 367, y - 2, TEAL)
        elif j == 1:
            curve(
                c,
                [(353, y - 2), (367, y - 2), (367, y + 6), (353, y + 6)],
                LINE,
                0.6,
                WHITE,
                True,
            )
        else:
            line(c, 353, y + 2, 367, y + 2, OCHRE, 1.4)
        label(c, 372, y - 1, title, 8.7, DARK, "Helvetica-Bold")
        label(c, 353, y - 14, info, 8.2, MUTE)
    label(c, 353, 15, "Selected copies only", 8.1, MUTE)
    c.save()


@cache
def side():
    out = []
    for x, y in boundary():
        r = 1 + x * x + y * y
        out.append(((r - 2) / r, 2 * x / r))
    return [(-v, u) for v, u in out[::-1]] + out


def klein():
    c = make("fig-neck", 202)
    label(c, 5, 187, "A   One centered component", 9.5, DARK, "Helvetica-Bold")
    X = lambda v: 92 + 125 * v
    Y = lambda u: 99 + 340 * u
    xs = side()
    hollow = [(X(v), Y(u)) for v, u in xs] + [(X(v), Y(-u)) for v, u in reversed(xs)]
    curve(c, hollow, TEAL, 1, SEA, True)
    line(c, X(-0.7), Y(0), X(0.7), Y(0), MUTE, 0.5)
    line(c, X(0), Y(-0.171), X(0), Y(0.18), MUTE, 0.5)
    line(c, X(-0.6), Y(19 / 145), X(0.6), Y(19 / 145), OCHRE, 1.25)
    dot(c, X(0), Y(0), 1.45, DARK)
    label(c, 179, Y(0) - 3, "V", 8.1, MUTE, "Helvetica-Oblique")
    label(c, X(0) - 3, Y(0.192), "U", 8.1, MUTE, "Helvetica-Oblique")
    label(c, 40, Y(0.06), "K", 9, TEAL, "Helvetica-Bold")
    label(c, 9, 17, "The upper edge is enlarged at right.", 8.2, MUTE)
    line(c, 194, 10, 194, 192, LINE)
    label(c, 205, 187, "B   Four crossings near the waist", 9.5, DARK, "Helvetica-Bold")
    X = lambda v: 352 + 277 * v
    Y = lambda u: 36 + 127000 * (u - 0.1306)
    bot = 0.1306
    dat = [(v, u) for v, u in xs if u > bot and abs(v) <= 0.381]
    pts = [(X(v), Y(u)) for v, u in dat]
    curve(
        c, pts + [(pts[-1][0], Y(bot)), (pts[0][0], Y(bot))], None, fill=SEA, close=True
    )
    for j in [0.1306, 0.1308, 0.1310, 0.1312, 0.1314]:
        label(c, 235, Y(j) - 2.5, f"{j:.4f}", 7.9, MUTE, align="right")
        line(c, X(-0.40), Y(j), X(0.39), Y(j), LINE, 0.43)
    for v in [-0.3, 0, 0.3]:
        line(c, X(v), Y(bot), X(v), Y(0.13145), LINE, 0.52)
        label(c, X(v), Y(bot) - 11, f"{v:g}", 8, MUTE, align="center")
    curve(c, pts, TEAL, 1.2)
    line(
        c,
        X(-0.26362075),
        Y(0.131390743),
        X(0.26362075),
        Y(0.131390743),
        BLUE,
        0.88,
        [2, 2],
    )
    y = Y(19 / 145)
    line(c, X(-0.4), y, X(0.39), y, OCHRE, 1.2)
    for v in [-0.343116525, -0.113701282, 0.113701282, 0.343116525]:
        dot(c, X(v), y, 2.1, OCHRE, WHITE, 1)
    for x, v in [(0, 0.131390743)]:
        label(c, X(x), Y(v) + 8, "Convex hull", 8, BLUE, "Helvetica", "center")
    label(c, 352, 102, "U = 19 / 145", 8.1, OCHRE, "Helvetica", "center")
    label(c, 352, 6, "V along the component", 8.5, MUTE, align="center")
    label(c, 209, 153, "U", 8, MUTE, "Helvetica-Oblique")
    c.save()


def compare():
    c = make("fig-tests", 179)
    for j in (0, 1):
        x0 = 29 + 238 * j
        lo, hi, bot, top = (
            (0.49, 0.65, 0, 0.26) if not j else (-0.565, 0.565, 0.120, 0.136)
        )

        def X(v, x0=x0, lo=lo, hi=hi):
            return x0 + 193 * (v - lo) / (hi - lo)

        def Y(u, bot=bot, top=top):
            return 32 + 108 * (u - bot) / (top - bot)

        title = ["A   At a crossed edge", "B   At the unvisited third edge"][j]
        label(c, x0 - 22, 166, title, 9.7, DARK, "Helvetica-Bold")
        pts = [(X(v), Y(u)) for v, u in side() if lo <= v <= hi and bot <= u <= top]
        curve(
            c,
            pts + [(pts[-1][0], Y(bot)), (pts[0][0], Y(bot))],
            None,
            fill=SEA,
            close=True,
        )
        for u in (
            [0, 0.08, 0.16, 0.24] if not j else [0.120, 0.124, 0.128, 0.132, 0.136]
        ):
            line(c, X(lo), Y(u), X(hi), Y(u), LINE, 0.45)
            label(
                c,
                x0 - 3,
                Y(u) - 2.5,
                f"{u:.3f}" if j else f"{u:.2f}",
                7.5,
                MUTE,
                align="right",
            )
        for v in [0.50, 0.54, 0.58, 0.62] if not j else [-0.5, -0.25, 0, 0.25, 0.5]:
            label(
                c, X(v), 21, f"{v:.2f}" if not j else f"{v:g}", 8, MUTE, align="center"
            )
            line(c, X(v), Y(bot), X(v), Y(top), LINE, 0.4)
        curve(c, pts, TEAL, 1.2)
        for i, (a, col) in enumerate(
            [[(5, OCHRE), (6, BLUE)], [(14, OCHRE), (13, BLUE)]][j]
        ):
            P = (a + sqrt(a * a + 4 * a)) / 2 + 1
            vals = [
                (v, (a - 1 - (a + 1) * v) / a if not j else 2 / (P + 1 / P))
                for v in grid(lo, hi, 200)
            ]
            curve(c, [(X(v), Y(u)) for v, u in vals if bot <= u <= top], col, 1.4)
            x = x0 + 6 + 89 * i
            line(c, x, 152, x + 13, 152, col, 1.35)
            label(
                c,
                x + 17,
                149,
                "a = " + str(a) + ["   enters", "   misses"][i],
                8.3,
                col,
            )
        label(c, x0 + 95, 4, "V", 8.5, DARK, "Helvetica-Oblique", "center")
        label(c, x0 - 23, 146, "|U|" if not j else "U", 8.2, MUTE, "Helvetica-Oblique")
    line(c, 232, 8, 232, 171, LINE)
    c.save()


def rare():
    c = make("fig-rare", 183)
    label(c, 3, 169, "A   Two cyclic orders", 9.7, DARK, "Helvetica-Bold")
    label(c, 3, 152, "Each block begins with the same 42 letters.", 8.3, MUTE)
    caps = {"U": "5, 13", "V": "6, 6", "Z": "5, 8"}
    for j, order in enumerate(["UZV", "UVZ"]):
        y = 107 - j * 68
        for i, ch in enumerate(order):
            x = 4 + i * 64
            box(c, x, y, 57, 32, TAN if (i == 1 and j) else GRAY)
            label(c, x + 28.5, y + 19, ch, 10, DARK, "Helvetica-Bold", "center")
            label(c, x + 28.5, y + 6, "D    " + caps[ch], 8.2, MUTE, align="center")
            if i < 2:
                line(c, x + 57, y + 16, x + 64, y + 16, LINE, 0.8)
        col = BLUE if j == 0 else OCHRE
        label(
            c,
            3,
            y - 13,
            ["The orbit misses K.", "The word 13 D 6 forces entry."][j],
            9,
            col,
            "Helvetica-Bold",
        )
    label(c, 3, 6, "Insert 1 after each letter to form the digits.", 8.1, MUTE)
    line(c, 207, 4, 207, 178, LINE)
    label(c, 220, 169, "B   Local quadratic profiles", 9.7, DARK, "Helvetica-Bold")
    X = lambda v: 349 + 46 * v
    Y = lambda z: 67 + 3 * z
    box(c, X(-2.35), Y(-10), X(2.35) - X(-2.35), 30, SEA)
    for j in [-10, 0, 10, 20]:
        line(
            c,
            X(-2.35),
            Y(j),
            X(2.35),
            Y(j),
            MUTE if j == 0 else LINE,
            0.65 if j == 0 else 0.4,
        )
        label(c, 235, Y(j) - 2.6, str(j), 8, MUTE, align="right")
    for k in [-2, -1, 0, 1, 2]:
        line(c, X(k), Y(-10), X(k), Y(26), LINE, 0.4)
        label(c, X(k), 25, str(k), 8, MUTE, align="center")
    for val, col, txt in [
        (9.688927194408, BLUE, "UZV"),
        (-6.682587583325, OCHRE, "UVZ"),
    ]:
        curve(
            c,
            [(X(z), Y(val + 3.219651128 * z * z)) for z in grid(-2.23, 2.23, 180)],
            col,
            1.4,
        )
        label(c, X(0), Y(val) + 5, txt, 8.5, col, "Helvetica-Bold", "center")
    for z in [-1.44068131, 1.44068131]:
        dot(c, X(z), Y(0), 2.1, OCHRE, WHITE, 1)
    label(c, 258, 6, "Height relative to the minimum in units of 10", 8.2, MUTE)
    label(
        c,
        258
        + c.stringWidth(
            "Height relative to the minimum in units of 10", "Helvetica", 8.2
        ),
        9,
        "-23",
        6.2,
        MUTE,
    )
    label(c, 241, 151, "Boundary residual in units of 10", 8.2, MUTE)
    label(
        c,
        241 + c.stringWidth("Boundary residual in units of 10", "Helvetica", 8.2),
        154,
        "-46",
        6.2,
        MUTE,
    )
    c.save()


def angular():
    upper()
    klein()
    compare()
    rare()


if __name__ == "__main__":
    angular()
