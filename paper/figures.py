"""Draw the vector plates for the two manuscripts (ReportLab only).
All input points are used solely for illustration.
"""

import csv
from math import sqrt
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

BASE = Path(__file__).resolve().parents[1]
TMP = BASE / "tmp" / "pdfs"
W = 466
DARK = "#183444"
MUTE = "#425B68"
LINE = "#BCD0D2"
TEAL = "#006B63"
SEA = "#D7EEEB"
OCHRE = "#9D431F"
TAN = "#FAEBD9"
BLUE = "#285580"
GRAY = "#F3F6F6"
WHITE = "#FFFFFF"


def make(key, height):
    TMP.mkdir(parents=True, exist_ok=True)
    c = Canvas(
        str(TMP / (key + ".pdf")), pagesize=(W, height), invariant=1, pageCompression=1
    )
    c.setAuthor("SHIN09-git")
    c.setTitle(key)
    c.setLineJoin(1)
    return c


def label(c, x, y, txt, size=9, color=DARK, face="Helvetica", align="left"):
    c.setFillColor(HexColor(color))
    c.setFont(face, size)
    {"left": c.drawString, "right": c.drawRightString, "center": c.drawCentredString}[
        align
    ](x, y, txt)


def line(c, x, y, X, Y, color=LINE, width=0.55, dash=None):
    c.setLineWidth(width)
    c.setStrokeColor(HexColor(color))
    if dash:
        c.setDash(dash)
    c.line(x, y, X, Y)
    if dash:
        c.setDash()


def curve(c, pts, col=TEAL, lw=1.2, fill=None, close=False):
    p = c.beginPath()
    p.moveTo(*pts[0])
    for pair in pts[1:]:
        p.lineTo(*pair)
    if close:
        p.close()
    c.setLineWidth(lw)
    if col:
        c.setStrokeColor(HexColor(col))
    if fill:
        c.setFillColor(HexColor(fill))
    c.drawPath(p, stroke=int(bool(col)), fill=int(bool(fill)))


def dot(c, x, y, r=2.2, col=DARK, fill=None, w=0.7):
    c.setLineWidth(w)
    c.setStrokeColor(HexColor(col))
    c.setFillColor(HexColor(fill or col))
    c.circle(x, y, r, fill=1, stroke=int(bool(w)))


def box(c, x, y, w, h, fill):
    c.setFillColor(HexColor(fill))
    c.rect(x, y, w, h, stroke=0, fill=1)


def grid(a, b, n):
    return [a + (b - a) * i / n for i in range(n + 1)]


def boundary():
    # join the checked curves, clipping away the two supporting margins
    out = []
    with (BASE / "phase_model.csv").open(encoding="ascii") as src:
        next(src)
        for row in csv.reader(src):
            inv, j, b, *coeff = map(int, row)
            for u in grid(-1, 1, 38):
                x = (j + (1 + u) / 2) / b
                y = 0
                for v in reversed(coeff):
                    y = y * u + v / 2**144
                t, h = (x, y) if inv else (y, x)
                if 0.9913990783867584 <= h:
                    if inv and h < 2:
                        continue
                    out.append((t, h))
    return [(0.1308734784969292, 0.9913990783867584)] + sorted(out, key=lambda z: z[1])


def phase():
    c = make("fig-phase", 230)
    X = lambda t: 30 + 565 * t
    Y = lambda h: 28 + 120 * (h - 0.8)
    pts = boundary()
    eq = [(X(t), Y(sqrt(1 - t * t))) for t in grid(0, 0.5, 200)]
    curve(c, eq + [(X(0.5), Y(2.4)), (X(0), Y(2.4))], None, fill="#FAF1E6", close=True)
    xy = [(X(t), Y(h)) for t, h in pts]
    arc = [(X(t), Y(sqrt(1 - t * t))) for t in grid(0, pts[0][0], 100)]
    curve(c, arc + xy, None, fill=SEA, close=True)
    for h in [1, 1.25, 1.5, 1.75, 2, 2.25]:
        line(c, X(0), Y(h), X(0.5), Y(h), "#C0D1D3", 0.32)
        label(c, 24, Y(h) - 2.6, f"{h:.2f}", 8, MUTE, align="right")
    for i in range(6):
        t = i / 10
        line(c, X(t), Y(0.8), X(t), Y(0.8) - 3, MUTE)
        label(c, X(t), Y(0.8) - 13, f"{t:.1f}", 8, MUTE, align="center")
    line(c, X(0), Y(0.8), X(0.5), Y(0.8), MUTE)
    line(c, X(0), Y(0.8), X(0), Y(2.4), MUTE)
    curve(c, eq, MUTE, 0.9)
    curve(c, xy, TEAL, 1.8)
    line(c, X(0.2), Y(sqrt(0.96)), X(0.2), Y(2.4), BLUE, 0.75, [3, 2])
    for h in [2.05874406618, 1.41883751995]:
        dot(c, X(0.2), Y(h), 2.3, BLUE, WHITE, 1.1)
    for (t, h), s, dx, dy in [
        (pts[-1], "R", 6, 4),
        ((0.25649521977, 1.85234686373), "M", 6, -2),
        (pts[0], "S", 3, -11),
    ]:
        dot(c, X(t), Y(h), 2.4, TEAL, TEAL)
        label(c, X(t) + dx, Y(h) + dy, s, 9, TEAL, "Helvetica-Bold")
    label(c, 35, 212, "H", 9, MUTE, "Helvetica-Oblique")
    label(c, 171, 2, "Horizontal offset  t", 8.7, DARK, align="center")
    label(c, 83, 138, "Centered", 10, TEAL, "Helvetica-Bold", "center")
    label(c, 253, 141, "Split pair", 10, OCHRE, "Helvetica-Bold", "center")
    label(c, 254, 131, "related by inversion", 8, OCHRE, align="center")
    label(c, X(0.2) + 5, 211, "t = 0.20", 8.5, BLUE)
    line(c, 332, 13, 332, 219, LINE)
    label(c, 348, 209, "At fixed offset  0.20", 10, DARK, "Helvetica-Bold")
    label(c, 348, 196, "Decreasing the height", 8.5, MUTE)
    for i, (h, title, col, fill) in enumerate(
        [
            ("Above 2.05874", "Two minima", OCHRE, TAN),
            ("1.41884 to 2.05874", "One minimum", TEAL, SEA),
            ("Below 1.41884", "Two minima", OCHRE, TAN),
        ]
    ):
        y = 166 - 57 * i
        box(c, 348, y - 21, 3, 42, col)
        label(c, 359, y + 8, title, 9.5, col, "Helvetica-Bold")
        label(c, 359, y - 5, h, 8.4, DARK)
        label(
            c,
            359,
            y - 16,
            ["Above upper crossing", "Between crossings", "Within reduced domain"][i],
            7.7,
            MUTE,
        )
    label(c, 348, 14, "Both crossings are continuous.", 8.2, DARK)
    c.save()


def lattice(c, xc, yc, t, H, p, d, scale, w, h):
    x0, y0 = xc - (1 + t) * scale / 2, yc - H * scale / 2
    verts = [
        (x0 + scale * (j + i * t), y0 + scale * i * H)
        for j, i in [(0, 0), (1, 0), (1, 1), (0, 1)]
    ]
    box(c, xc - w / 2, yc - h / 2, w, h, GRAY)
    curve(c, verts, TEAL, 0.8, SEA, True)
    for n in range(-6, 7):
        for m in range(-6, 7):
            for i in (0, 1):
                x, y = x0 + (m + n * t + i * p) * scale, y0 + (n * H + i * d) * scale
                if abs(x - xc) < w / 2 - 2 and abs(y - yc) < h / 2 - 2:
                    dot(
                        c,
                        x,
                        y,
                        1.75 if scale < 21 else 2.05,
                        DARK if not i else OCHRE,
                        w=0,
                    )


def stationary():
    c = make("fig-stationary", 130)
    for j, (txt, t, h, p, d, r, ix) in enumerate(
        [
            ("Triangle", 0, sqrt(3), 0.5, sqrt(3) / 2, 18, 0),
            ("Staggered", 0.5, 1.8700057, 0.5, 0.8772421, 18, 1),
            ("Square C", 0, 1, 0.5, 0.5, 25.456, 1),
            ("Square V", 0, 2, 0, 1, 18, 2),
            ("Honeycomb", 0.5, sqrt(3) / 2, 0.5, sqrt(3) / 6, 31.177, 2),
        ]
    ):
        x = 45 + j * 94
        lattice(c, x, 72, t, h, p, d, r, 88, 84)
        label(c, x, 119, txt, 9.2, DARK, "Helvetica-Bold", "center")
        label(
            c,
            x,
            15,
            "Index " + str(ix),
            9,
            TEAL if ix == 0 else OCHRE,
            "Helvetica-Bold",
            "center",
        )
        label(
            c,
            x,
            4,
            [
                "ground state",
                "transition",
                "diagonal cell",
                "row sliding",
                "threefold site",
            ][j],
            8,
            MUTE,
            align="center",
        )
    c.save()


def shear():
    c = make("fig-shear", 155)
    profiles = {key: [] for key in ["bravais", "two_site"]}
    with (BASE / "barrier_paths.csv").open(encoding="ascii") as f:
        for r in csv.DictReader(f):
            if r["path"] == "bravais":
                profiles["bravais"].append(
                    [float(r[k]) for k in ["tau", "above_triangle", "u", "v"]]
                )

    # The side of the phase grid used in the proof. The tiny vertical
    # segments at integer shear are the gap adjustments at the corners.
    def relaxed(z):
        T, U = 0.0, 0.0
        H = 1.8700057234908818
        d = 0.8772421365946457
        for n in range(-10, 11):
            for m in range(-25, 26):
                for i in range(2):
                    if n == m == i == 0:
                        continue
                    a = (
                        (m + n * (0.5 - z) + i * 0.5) ** 2 + (n * H + i * d) ** 2
                    ) ** -3
                    T += a
                    U += a * a
        return 3.3821234786110663 - 0.5 * T * T / U

    side = [(t, relaxed(0.5 - t)) for t in grid(0, 1, 160)]
    for k in [0, 1]:
        profiles["two_site"] += [(k + t, e, 0, 0) for t, e in [(0, 0), *side, (1, 0)]]
    X = lambda t: 29 + 135 * t
    Y = lambda y: 25 + y * 152
    for j in range(5):
        t = j / 2
        line(c, X(t), Y(0), X(t), Y(0.78), LINE, 0.45)
        label(c, X(t), Y(0) - 11, f"{t:g}", 8, MUTE, align="center")
    for j in [0, 0.2, 0.4, 0.6]:
        line(c, X(0), Y(j), X(2), Y(j), LINE, 0.5)
        label(c, 24, Y(j) - 3, f"{j:.1f}", 8, MUTE, align="right")
    for path, col in [("bravais", OCHRE), ("two_site", TEAL)]:
        r = profiles[path]
        curve(c, [(X(t), Y(e)) for t, e, u, v in r], col, 1.6)
        q = max(r, key=lambda e: e[1])
        dot(c, X(q[0]), Y(q[1]), 2.3, col)
    dot(c, X(1.5), Y(0.36580615), 2.3, TEAL)
    label(c, 164, 3, "Marked shear", 8.6, MUTE, align="center")
    label(c, 28, 147, "Excess energy per atom", 8.6, DARK, "Helvetica-Bold")
    label(c, 164, 141, "0.71168", 8.6, OCHRE, "Helvetica-Bold", "center")
    label(c, 123, 88, "0.36581", 8.6, TEAL, "Helvetica-Bold", "center")
    line(c, 324, 9, 324, 149, LINE)
    for i, (name, col, v) in enumerate(
        [
            ("Bravais path", OCHRE, "Square bottleneck"),
            ("Relaxed shift", TEAL, "Staggered bottleneck"),
        ]
    ):
        y = 127 - i * 54
        line(c, 341, y + 3, 358, y + 3, col, 2)
        label(c, 365, y, name, 9.6, col, "Helvetica-Bold")
        label(c, 341, y - 14, v, 8.9, DARK)
    label(c, 341, 25, "48.60% reduction", 11, DARK, "Helvetica-Bold")
    label(c, 341, 12, "in the minimax barrier", 8.6, MUTE)
    c.save()


def topology():
    c = make("fig-attachments", 124)
    for i, (title, action) in enumerate(
        [
            ("A   Triangular wells", "One vertex per open tile"),
            ("B   Staggered saddles", "Adjacent wells join"),
            ("C   Square level", "V fills each cycle"),
            ("D   New directions", "C joins different grids"),
        ]
    ):
        x = 54 + 119 * i
        label(c, x, 113, title, 8.5, DARK, "Helvetica-Bold", "center")
        label(c, x, 4, action, 8.1, MUTE, align="center")
        if i < 3:
            for j in range(2):
                for k in range(2):
                    y, z = x - 37 + 37 * j, 23 + 37 * k
                    if i == 2:
                        box(c, y, z, 37, 37, SEA)
                    if i:
                        curve(
                            c,
                            [(y, z), (y + 37, z), (y + 37, z + 37), (y, z + 37)],
                            TEAL,
                            1.1,
                            close=True,
                        )
                    if i == 2:
                        dot(c, y + 18.5, z + 18.5, 2.2, TEAL, WHITE, 1)
            for j in range(3):
                for k in range(3):
                    y, z = x - 37 + 37 * j, 23 + 37 * k
                    if i == 1 and j < 2:
                        dot(c, y + 18.5, z, 2.1, OCHRE)
                    if i == 1 and k < 2:
                        dot(c, y, z + 18.5, 2.1, OCHRE)
                    dot(c, y, z, 2.6, DARK)
        else:
            nodes = [(x - 39, 45), (x + 2, 89), (x + 39, 45), (x + 2, 23)]
            for j, k in [(0, 1), (1, 2), (2, 3), (0, 3), (0, 2)]:
                a, b = nodes[j]
                d, e = nodes[k]
                line(c, a, b, d, e, DARK, 1)
                dot(c, (a + d) / 2, (b + e) / 2, 2.1, OCHRE)
            for p in nodes:
                dot(c, *p, 4.8, TEAL, SEA, 1.3)
    c.save()


def primary():
    phase()
    stationary()
    shear()
    topology()


if __name__ == "__main__":
    primary()
