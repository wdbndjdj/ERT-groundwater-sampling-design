"""Exact, synthetic checks of the four-port lemma; no input files."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import comb
from pathlib import Path


E = tuple(combinations(range(1, 5), 2))
F = tuple((a, b) for a, b in combinations(range(6), 2)
          if set(E[a]).isdisjoint(E[b]))
INC = tuple(tuple(int(i in e) for e in E) for i in range(1, 5))
DELTAS = tuple(map(Q, ("0", "1/8", "1/4", "1/3", "1/2", "3/4")))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def identity_grid(d=20):
    """Enumerate weak compositions of d into six cells (stars and bars)."""
    shapes, supports = Counter(), set()
    signs = tuple(tuple(2 * row[a] - 1 for a, _ in F) for row in INC)
    assert {s for row in signs for s in (row, tuple(-v for v in row))} == \
        set(product((-1, 1), repeat=3))
    for bars in combinations(range(d + 5), 5):
        x = tuple(b - a - 1 for a, b in zip((-1,) + bars, bars + (d + 5,)))
        assert sum(x) == d
        y = list(x)
        for a, b in F:
            m = min(x[a], x[b])
            y[a] -= m
            y[b] -= m
        residual = sum(y)
        offsets = tuple(2 * dot(row, x) - d for row in INC)
        signed = tuple(x[a] - x[b] for a, b in F)
        assert offsets == tuple(dot(s, signed) for s in signs)
        assert residual == max(map(abs, offsets)) == sum(map(abs, signed))
        support = tuple(E[j] for j, w in enumerate(y) if w)
        supports.add(support)
        assert all(not set(a).isdisjoint(b) for a, b in combinations(support, 2))
        if len(support) <= 2:
            shape = ("empty", "one_edge", "two_adjacent_edges")[len(support)]
        else:
            assert len(support) == 3
            if set.intersection(*map(set, support)):
                shape = "star"
            else:
                assert len(set.union(*map(set, support))) == 3
                shape = "triangle"
        shapes[shape] += 1
    assert sum(shapes.values()) == comb(d + 5, 5) and len(supports) == 27
    return {"denominator": d, "laws": sum(shapes.values()),
            "residual_supports": len(supports), "shapes": dict(shapes)}


def affine_solution(rows):
    """Solve A x = b + delta*c by exact Gauss-Jordan reduction of [A|b|c]."""
    a = [list(map(Q, r)) for r in rows]
    for j in range(6):
        pivot = next((i for i in range(j, 6) if a[i][j]), None)
        if pivot is None:
            return None
        a[j], a[pivot] = a[pivot], a[j]
        a[j] = [z / a[j][j] for z in a[j]]
        for i in range(6):
            if i != j and a[i][j]:
                a[i] = [z - a[i][j] * v for z, v in zip(a[i], a[j])]
    return tuple((r[-2], r[-1]) for r in a)


def enumerate_vertices():
    """Use only the raw equality, nonnegativity and 8 marginal inequalities."""
    total = (1,) * 6 + (1, 0)
    boundaries = [tuple(int(i == j) for j in range(6)) + (0, 0) for i in range(6)]
    boundaries += [row + (Q(1, 2), sign) for row in INC for sign in (-1, 1)]
    found = {d: set() for d in DELTAS}
    full_rank = 0
    for active in combinations(boundaries, 5):
        solution = affine_solution((total,) + active)
        if solution is None:
            continue
        full_rank += 1
        for d in DELTAS:
            x = tuple(b + d * c for b, c in solution)
            if min(x) < 0 or any(abs(dot(row, x) - Q(1, 2)) > d for row in INC):
                continue
            assert sum(x) == 1
            found[d].add(x)
    return found, full_rank


def objective_checks(d, vertices):
    """Compare the vertices and both exposed faces; integers after exact scaling."""
    scale = 2 * d.denominator
    t = min(2 * d, Q(1))
    w = scale * t
    assert w.denominator == 1 and (scale - w) % 2 == 0
    w = int(w)
    h = (scale - w) // 2

    def mix(pair, j):
        return tuple(h * (i in pair) + w * (i == j) for i in range(6))

    predicted = {mix(pair, j) for pair in F for j in range(6)}
    observed = {tuple(scale * z for z in x) for x in vertices}
    assert observed == predicted
    observed = {tuple(map(int, x)) for x in observed}
    assert len(observed) == (3 if not t else 6 if t == 1 else 18)
    cases = list(product((-1, 0, 1), repeat=6))
    cases += [(-10**30, 41, 25, -71, 23, 10**30), (0, 2, 3, 9, 4, 21)]
    unique = Counter()
    for loss in cases:
        values = {x: dot(loss, x) for x in observed}
        pair_sums = {p: loss[p[0]] + loss[p[1]] for p in F}
        for ext in (min, max):
            target = ext(values.values())
            best_pair = ext(pair_sums.values())
            best_edge = ext(loss)
            assert target == h * best_pair + w * best_edge
            opt = {x for x, value in values.items() if value == target}
            pairs = [p for p, value in pair_sums.items() if value == best_pair]
            edges = [j for j, value in enumerate(loss) if value == best_edge]
            assert opt == {mix(p, j) for p in pairs for j in edges}
            assert (len(opt) == 1) == ((not h or len(pairs) == 1)
                                       and (not w or len(edges) == 1))
            unique[ext.__name__] += int(len(opt) == 1)
    return {"delta": str(d), "t": str(t), "vertices": len(vertices),
            "synthetic_losses": len(cases), "extremum_and_face_checks": 2 * len(cases),
            "unique_optima": dict(unique)}


def counterexample():
    """At n=6,k=3 balanced lotteries need not contain complementary triples."""
    ports = frozenset(range(1, 7))
    support = tuple(frozenset(map(int, label)) for label in ("123", "145", "246", "356"))
    assert all(sum(i in s for s in support) == 2 for i in ports)
    assert not any(ports - s in support for s in support)
    loss = {frozenset(s): int(frozenset(s) not in support) for s in combinations(ports, 3)}
    assert sum(loss[s] for s in support) == 0
    assert min(loss[s] + loss[ports - s] for s in loss) == 1
    return {"n": 6, "k": 3, "balanced_min": 0, "complementary_min": "1/2",
            "residual_mass": 1, "max_marginal_deviation": 0}


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled; run without -O.")
    grid = identity_grid()
    vertices, full_rank = enumerate_vertices()
    checks = [objective_checks(d, vertices[d]) for d in DELTAS]
    report = {"status": "PASS", "inputs": "synthetic only", "grid": grid,
              "candidate_bases": comb(14, 5), "full_rank_bases": full_rank,
              "checks": checks, "total_extremum_and_face_checks": sum(
                  c["extremum_and_face_checks"] for c in checks),
              "nonextension": counterexample()}
    data = json.dumps(report, indent=2) + "\n"
    Path(__file__).with_name("verification.json").write_text(data, encoding="utf-8")
    print(data, end="")


if __name__ == "__main__":
    main()
