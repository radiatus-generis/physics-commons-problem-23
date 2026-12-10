#!/usr/bin/env python3
"""Exact algebraic kissing configurations from textbook definitions (no external coordinate downloads).

d=5:  D5 root system (40 vectors in Z^5).
d=6:  E6 root system (72 vectors in Z[sqrt(3)]^6, m=3).
d=7:  E7 root system (126 vectors in Z[sqrt(2)]^7, m=2).
d=9:  Leech-Sloane P9a construction (306 vectors in Z^9) from the 18-block (9, 18, 4) constant-weight
      binary code (derived design of S(3,4,10)).
d=10: Leech-Sloane P10b Construction A (500 vectors in Z^10) from the Steiner system S(3,4,10)
      (30 blocks of weight 4, pairwise intersection <= 2).
d=11: Leech-Sloane P11a Construction A (582 vectors in Z^11) from an A(11,4,4) = 35 constant-weight
      binary code (35 blocks of weight 4, pairwise intersection <= 2).
"""
import itertools
import json
import random
import sys


def d5():
    """D5 root system: 40 vectors (+-1, +-1, 0, 0, 0) in Z^5."""
    vectors = []
    for i, j in itertools.combinations(range(5), 2):
        for a in (1, -1):
            for b in (1, -1):
                x = [0] * 5
                x[i] = a
                x[j] = b
                vectors.append(x)
    return {"vectors": vectors}


def e6_zsqrt3():
    """E6 root system in Z[sqrt(3)]^6 (m=3): 72 vectors of norm^2 = 8."""
    vectors = []
    for i, j in itertools.combinations(range(5), 2):
        for a in (2, -2):
            for b in (2, -2):
                x = [0] * 6
                x[i] = a
                x[j] = b
                vectors.append(x)
    for signs in itertools.product((1, -1), repeat=5):
        prod = 1
        for s in signs:
            prod *= s
        vectors.append(list(signs) + [[0, prod]])
    return {"m": 3, "vectors": vectors}


def e7_zsqrt2():
    """E7 root system in Z[sqrt(2)]^7 (m=2): 126 vectors of norm^2 = 8."""
    vectors = []
    for i, j in itertools.combinations(range(6), 2):
        for a in (2, -2):
            for b in (2, -2):
                x = [0] * 7
                x[i] = a
                x[j] = b
                vectors.append(x)
    for s in (2, -2):
        vectors.append([0] * 6 + [[0, s]])
    for signs in itertools.product((1, -1), repeat=6):
        if signs.count(-1) % 2 == 1:
            for s in (1, -1):
                vectors.append(list(signs) + [[0, s]])
    return {"m": 2, "vectors": vectors}


def s3_4_10():
    """Construct the 30 blocks of the Steiner system S(3, 4, 10) via PGL(2, 9) on PG(1, 3) subset PG(1, 9)."""
    els = [(a, b) for a in range(3) for b in range(3)]

    def mul(x, y):
        return ((x[0] * y[0] - x[1] * y[1]) % 3, (x[0] * y[1] + x[1] * y[0]) % 3)

    def add(x, y):
        return ((x[0] + y[0]) % 3, (x[1] + y[1]) % 3)

    def neg(x):
        return ((-x[0]) % 3, (-x[1]) % 3)

    def inv(x):
        for y in els:
            if mul(x, y) == (1, 0):
                return y
        raise ZeroDivisionError

    idx = {e: k for k, e in enumerate(els)}
    inf = 9
    base = [idx[(0, 0)], idx[(1, 0)], idx[(2, 0)], inf]

    def mob(a, b, c, d, p):
        if p == inf:
            return inf if c == (0, 0) else idx[mul(a, inv(c))]
        x = els[p]
        num = add(mul(a, x), b)
        den = add(mul(c, x), d)
        return inf if den == (0, 0) else idx[mul(num, inv(den))]

    blocks = set()
    for a in els:
        for b in els:
            for c in els:
                for d in els:
                    if add(mul(a, d), neg(mul(b, c))) == (0, 0):
                        continue
                    blocks.add(frozenset(mob(a, b, c, d, p) for p in base))
    assert len(blocks) == 30
    return [sorted(b) for b in sorted(blocks)]


def search_code(n, target, seed=1):
    """Randomized swap search for target 4-subsets of [n] with pairwise intersection <= 2."""
    quads = list(itertools.combinations(range(n), 4))
    rnd = random.Random(seed)
    triples_of = {q: list(itertools.combinations(q, 3)) for q in quads}
    while True:
        cur = []
        used = {}
        for _ in range(25000):
            q = rnd.choice(quads)
            conf = [used[t] for t in triples_of[q] if t in used]
            if not conf:
                cur.append(q)
                for t in triples_of[q]:
                    used[t] = q
            elif len(set(conf)) == 1 and rnd.random() < 0.3:
                old = conf[0]
                cur.remove(old)
                for t in triples_of[old]:
                    del used[t]
                cur.append(q)
                for t in triples_of[q]:
                    used[t] = q
            if len(cur) >= target:
                return [list(c) for c in cur]


def constr_a(n, blocks):
    """Leech-Sloane Construction A: +-2 e_i and (+-1)^4 on each weight-4 block."""
    vectors = []
    for i in range(n):
        for s in (2, -2):
            x = [0] * n
            x[i] = s
            vectors.append(x)
    for b in blocks:
        for signs in itertools.product((1, -1), repeat=4):
            x = [0] * n
            for k, s in zip(b, signs):
                x[k] = s
            vectors.append(x)
    return {"vectors": vectors}


def main(out_path):
    c10 = s3_4_10()
    c9 = [b for b in c10 if 9 not in b]
    assert len(c9) == 18
    c11 = search_code(11, 35, seed=1)

    sub = {
        "5": d5(),
        "6": e6_zsqrt3(),
        "7": e7_zsqrt2(),
        "9": constr_a(9, c9),
        "10": constr_a(10, c10),
        "11": constr_a(11, c11),
    }
    for k, obj in sub.items():
        print(f"d={k}: {len(obj['vectors'])} vectors", file=sys.stderr)
    with open(out_path, "w") as f:
        json.dump(sub, f, separators=(",", ":"))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "submission/kissing.json")
