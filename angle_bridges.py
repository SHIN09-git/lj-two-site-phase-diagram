"""Finite bridge check for the dimension of the zero-frequency and equality sets.
This is a standard-library check of the suffix graph given angle_rules.csv.
"""

from collections import deque

from angle_periods import COMMON, bans, windows


def check():
    # Work directly with allowed suffixes of the uncompressed forbidden trie.
    forbidden = bans()
    prefixes = {w[:i] for w in forbidden for i in range(len(w))}

    def step(v, a):
        w = (*v, a)
        # Before the last digit no forbidden word has been seen. We must
        # reject *every* forbidden suffix, not only the longest prefix match.
        if any(w[-j:] in forbidden for j in range(2, len(w) + 1, 2)):
            return None
        for j in range(len(w)):
            if w[j:] in prefixes:
                return w[j:]
        return ()

    reached = {()}
    todo = deque([()])
    pred = {}
    forward = {}
    while todo:
        v = todo.popleft()
        dest = {}
        for a in range(5, 28):
            w = step(v, a)
            if w is None:
                continue
            dest[a] = w
            pred.setdefault(w, set()).add(v)
            if w not in reached:
                reached.add(w)
                todo.append(w)
        forward[v] = dest
    keep = reached
    while True:
        nxt = {v for v in keep if any(w in keep for w in forward[v].values())}
        if nxt == keep:
            break
        keep = nxt

    reset = ()
    for _ in range(44):
        reset = forward[reset][6]
    if reset not in keep or forward[reset][6] != reset:
        raise ArithmeticError("six is not recurrent")

    # First reach a state allowing an infinite tail of sixes. Then add 44 sixes.
    good = keep.copy()
    for _ in range(44):
        good = {v for v in good if forward[v].get(6) in good}
    sizes = [len(good)]
    for _ in range(8):
        if good == keep:
            break
        good |= set().union(*(pred.get(v, set()) for v in good))
        sizes.append(len(good))
    if good != keep or sizes != [18184, 20010, 20907, 21384, 21707]:
        raise ArithmeticError("bridge", sizes)

    special = (13, *COMMON, 6)
    seq = (6,) * 44 + (8, 5) * 44 + special + (6,) * 44
    hits = [
        (i, k)
        for k in range(2, 45, 2)
        for i, w in enumerate(windows(seq, k))
        if w in forbidden
    ]
    if hits != [(132, 44)]:
        raise ArithmeticError("bridge splice", hits)
    print("reachable states", len(reached), "with infinite extension", len(keep))
    print("can reach an all-six continuation in 0,1,... steps", sizes)
    print("four-step bound and 44-letter buffer verified. Splice", hits)


if __name__ == "__main__":
    check()
