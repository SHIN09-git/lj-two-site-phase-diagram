"""Rigorous dimension bounds for ratios that eventually stay in the split phase.
The weighted polynomial checks use Arb enclosures and exact integer arithmetic.
"""

from collections import deque

from flint import arb, ctx

from angle_periods import bans


def dfa():
    """Suffix automaton of the forbidden list, trimmed and compressed."""
    F = bans()
    alphabet = range(5, 28)
    levels = [{}]
    out = set()
    for w in sorted(F):
        u = 0
        for a in w:
            if a not in levels[u]:
                levels[u][a] = len(levels)
                levels.append({})
            u = levels[u][a]
        out.add(u)
    fail = [0] * len(levels)
    q = deque(levels[0].values())
    for a in alphabet:
        levels[0].setdefault(a, 0)
    while q:
        i = q.popleft()
        row = levels[i]
        for a in alphabet:
            j = levels[fail[i]][a]
            if a not in row:
                row[a] = j
                continue
            v = row[a]
            fail[v] = j
            if j in out:
                out.add(v)
            q.append(v)
    keep = set(range(len(levels))) - out
    while True:
        new = {i for i in keep if any(j in keep for j in levels[i].values())}
        if new == keep:
            break
        keep = new
    dist = {i: 0 for i in keep}
    while True:
        marks = {}
        fresh = {}
        for i in sorted(keep):
            row = tuple(dist.get(levels[i][a], -1) for a in alphabet)
            fresh[i] = marks.setdefault(row, len(marks))
        if fresh == dist:
            break
        dist = fresh
    return [tuple((a, j) for a, j in zip(alphabet, row) if j >= 0) for row in marks]


K = 17
S = 1 << 152
U, V = 3, 20


def prepare(rows):
    pairs = sorted({e for row in rows for e in row})
    key = {e: i for i, e in enumerate(pairs)}
    return pairs, [tuple(key[e] for e in row) for row in rows]


def matrix(s):
    # Each element encloses S times one binomial-series coefficient.
    power = 2 * arb(s)
    if not 0 < power < 1:
        raise ArithmeticError("tail ratio condition")
    values = {}
    for a in range(5, 28):
        m = a + 2
        z = arb(m) ** (-power) * S
        columns = []
        for k in range(K):
            x = z
            q = []
            for ell in range(K + 1):
                lo = x.lower().floor().unique_fmpz()
                hi = x.upper().ceil().unique_fmpz()
                q.append((int(lo), int(hi)))
                x = x * (power + k + ell) / ((ell + 1) * m)
            columns.append(q)
            z = z / m
        values[a] = columns
    return values


def predict(pairs, rows, s, steps):
    # Only a proposal. Packing and convergence are not used for validation.
    cols = matrix(s)
    width = 334
    packed = {
        a: [sum(c[k][l][0] << (l * width) for l in range(K)) for k in range(K)]
        for a, c in cols.items()
    }
    f = [[S] + [0] * (K - 1) for _ in rows]
    fmask = (1 << (width - 152)) - 1
    shifts = [j * width + 152 for j in range(K)]
    targets = [(packed[a], j) for a, j in pairs]
    for _ in range(steps):
        transform = [sum(x * y for x, y in zip(f[j], b)) for b, j in targets]
        g = [sum(transform[j] for j in row) for row in rows]
        f = [[(x >> j) & fmask for j in shifts] for x in g]
    return f


def prove(pairs, rows, f, s, lower):
    cols = matrix(s)
    out = []
    for a, j in pairs:
        c = cols[a]
        v = f[j]
        out.append(
            [
                sum(v[k] * c[k][l][0 if lower else 1] for k in range(K))
                for l in range(K + 1)
            ]
        )
    units = [U**l * V ** (K - l) for l in range(K + 1)]
    margin = None
    for i, row in enumerate(rows):
        if min(f[i]) < 0 or f[i][0] <= 0:
            raise ArithmeticError("test function")
        dest = [out[j] for j in row]
        totals = [sum(v) for v in zip(*dest)]
        z = [t - x * S if lower else x * S - t for t, x in zip(totals, f[i])]
        m = z[0] * units[0] + sum(min(z[l], 0) * units[l] for l in range(1, K))
        if not lower:
            m -= 2 * totals[K] * units[K]
        margin = m if margin is None else min(margin, m)
    print(
        "lower" if lower else "upper",
        s,
        "margin",
        float(arb(margin) / (V**K * S * S)),
        flush=True,
    )
    if not margin > 0:
        raise ArithmeticError("dimension inequality")


def run():
    ctx.prec = 256
    rows = dfa()
    pairs, edges = prepare(rows)
    print(len(rows), sum(map(len, rows)), len(pairs), flush=True)
    if len(rows) != 5960 or sum(map(len, rows)) != 49914 or not all(rows):
        raise ArithmeticError("transition counts")
    f = predict(pairs, edges, "0.485904346701011243611434603", 102)
    prove(pairs, edges, f, "0.48590434670101124361143460", True)
    prove(pairs, edges, f, "0.48590434670101124361143461", False)


if __name__ == "__main__":
    run()
