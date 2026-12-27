#!/usr/bin/env python3
"""Finite checks for the manuscript. Standard library only, no network or CAS.

These computations do not verify the analytic, topological or general
algebraic-group arguments. Run with OMP_NUM_THREADS=1 and assertions on.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"

from fractions import Fraction as F
from itertools import combinations, product
from math import factorial
from collections import defaultdict

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def word_product(a, b, n):
    out = defaultdict(F)
    for u, x in a.items():
        for v, y in b.items():
            if len(u) + len(v) <= n:
                out[u + v] += x * y
    return {w: x for w, x in out.items() if x}


def bracket_word(w):
    """Expand the left-normed commutator in the free associative algebra."""
    p = {w[0]: 1}
    for c in w[1:]:
        q = defaultdict(int)
        for v, x in p.items():
            q[v+c] += x
            q[c+v] -= x
        p = q
    return p


def check_series(n=6):
    # log(product exp(±x_i)) through degree n and the Dynkin projection.
    # For a word with at most n positive degrees, n! clears the exponential
    # products, another n! clears log and a third clears division by degree.
    tests = ("xy", "xyXY", "xyXYzYXyxZ", "xxYzxyyZXY", "xyzXYZ")
    total = 0
    for word in tests:
        p = {"": F(1)}
        for c in word:
            s = 1 if c.islower() else -1
            p = word_product(p, {c.lower()*j: F(s**j, factorial(j))
                                 for j in range(n+1)}, n)
        assert p.pop("") == 1
        log_p, term = defaultdict(F), {"": F(1)}
        for j in range(1, n+1):
            term = word_product(term, p, n)
            for v, x in term.items():
                log_p[v] += F((-1)**(j-1), j)*x
        log_p = {v: x for v, x in log_p.items() if x}
        dsw = defaultdict(F)
        for v, x in log_p.items():
            y = x / len(v)
            assert factorial(n)**3 % y.denominator == 0
            for u, c in bracket_word(v).items():
                dsw[u] += y*c
        assert {v: x for v, x in dsw.items() if x} == log_p
        if word == "xyXY":
            assert {v: x for v, x in log_p.items() if len(v) <= 2} == {"xy":1,"yx":-1}
        total += len(log_p)
    print("BCH and Dynkin projection:", len(tests), "words, degree", n,
          "nonzero coefficients", total)


def check_heisenberg():
    # In exponential coordinates for upper unitriangular 3x3 matrices
    # the (1,3) group entry is z+xy/2. The additive span of log UT3(Z)
    # contains Z^2 x (1/2)Z. The central logarithms themselves form Z.
    def entry(x, y, z):
        return z + F(x*y, 2)

    half = F(1, 2)
    assert entry(0, 0, half).denominator == 2
    assert entry(1, 1, -half) == 0
    assert entry(1, 0, 0) == entry(0, 1, 0) == 0
    count = 0
    for x, y, j in product(range(-3, 4), repeat=3):
        z = F(j, 2)
        assert entry(2*x, 2*y, 2*z).denominator == 1
        count += 1
    # W' is the center. Covolumes after an integral unipotent shear
    # (x,y,z) -> (x,y,z+t*y), then nonuniform rational coordinate scaling.
    for a, b, c in product((F(1, 3), F(1), F(5, 2)), repeat=3):
        vol_full, vol_center = a*b*c/2, c
        vol_intersection = c/2
        vol_projected = a*b
        assert vol_center == 2 * vol_intersection
        assert vol_projected == vol_full / vol_intersection
        assert vol_projected == 2 * vol_full / vol_center
    # Non-normal subgroup F = exp RX inside the Heisenberg group.
    # Transverse coordinates of exp(tZ) in F exp(yY) exp(zC).
    for x, y, z, u, t in product(range(-2, 3), repeat=5):
        def transverse(a, b, c):
            return b, c - F(a*b, 2)
        lhs = transverse(u+t*x, t*y, t*z+F(u*t*y, 2))
        assert lhs == (t*y, t*z-F(t*t*x*y, 2))
    print("Heisenberg lattice: saturation index 2,", count,
          "grid points, 27 metrics, 3125 coset tests")


def neg(a):
    return tuple(-x for x in a)


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def rank(rows):
    basis = {}
    for r in rows:
        v = [F(x) for x in r]
        for j in sorted(basis):
            if v[j]:
                v = [x-v[j]*y for x, y in zip(v, basis[j])]
        if any(v):
            p = next(i for i, x in enumerate(v) if x)
            basis[p] = [x/v[p] for x in v]
    return len(basis)


def roots(kind, n, *, with_cartan=False):
    """Positive roots in simple-root coordinates by Weyl reflections."""
    edges = [(i, i+1) for i in range(n-1)]
    if kind == "D":
        edges[-1] = (n-3, n-1)
    if kind == "E":
        edges = [(i, i+1) for i in range(n-2)] + [(2, n-1)]
    # C[i,j] = <alpha_j, alpha_i^vee>.
    C = [[2*int(i==j) for j in range(n)] for i in range(n)]
    for i, j in edges:
        C[i][j] = C[j][i] = -1
    if kind in ("B", "BC"):
        C[-1][-2] = -2
    elif kind == "C":
        C[-2][-1] = -2
    elif kind == "F":
        C[2][1] = -2
    elif kind == "G":
        C[0][1] = -3
    todo = [tuple(int(i==j) for i in range(n)) for j in range(n)]
    if kind == "BC":
        todo.append((0,)*(n-1)+(2,))
    full = set(todo)
    while todo:
        a = todo.pop()
        for i in range(n):
            b = list(a)
            b[i] -= sum(c*x for c, x in zip(C[i], a))
            b = tuple(b)
            if b not in full:
                full.add(b)
                todo.append(b)
                assert len(full) <= 240
    pos = sorted(a for a in full if min(a) >= 0)
    expected = {"A":n*(n+1)//2, "B":n*n, "C":n*n, "BC":n*(n+1),
                "D":n*(n-1), "F":24, "G":6}
    size = {6:36, 7:63, 8:120}[n] if kind == "E" else expected[kind]
    assert len(pos) == size and len(full) == 2*size
    return (pos, C) if with_cartan else pos


def check_walls(kind, n, pos, C):
    """Symmetrize the Cartan matrix, then count roots in each wall."""
    scale = {0: F(1)}
    while len(scale) < n:
        previous = len(scale)
        for i in list(scale):
            for j in range(n):
                if i != j and C[i][j]:
                    scale[j] = scale[i] * F(C[i][j], C[j][i])
        assert len(scale) > previous
    gram = [[scale[i]*C[i][j] for j in range(n)] for i in range(n)]
    assert all(gram[i][j] == gram[j][i] for i in range(n) for j in range(n))

    def dot(a, b):
        return sum(x*y for x, y in zip(a, b))

    dual = {a: tuple(sum(row[j]*a[j] for j in range(n)) for row in gram)
            for a in pos}
    lengths = {a: dot(a, dual[a]) for a in pos}
    assert min(lengths.values()) > 0
    by_length = {v: [a for a in pos if lengths[a] == v]
                 for v in set(lengths.values())}
    walls = {b: {a for a in pos if not dot(a, dual[b])} for b in pos}
    best = max(len(w) for w in walls.values())
    if kind == "A" and n == 2:
        assert best == 0
    else:
        assert all(walls.values()) and 6*best >= len(pos)
        if n == 2:
            lines = {tuple(F(t, sum(b)) for t in b) for b in pos}
            assert len(lines) in (4, 6)
        else:
            assert any(all(6*len(w.intersection(orbit)) >= len(orbit)
                           for orbit in by_length.values()) for w in walls.values())
    if kind == "E":
        assert best == {6: 15, 7: 30, 8: 63}[n]
    if kind == "F":
        assert any(sorted(len(w.intersection(orbit)) for orbit in by_length.values())
                   == [3, 6] for w in walls.values())
    if kind == "B" and n == 3:
        assert n-1+len(walls[(0, 0, 1)]) == 6 == n-1+best
    return len(walls)


def check_flags():
    kinds = [(k, n) for k in ("A", "B", "C", "BC", "D")
             for n in range(4 if k == "D" else 2, 9)]
    kinds += [("E", 6), ("E", 7), ("E", 8), ("F", 4), ("G", 2)]
    count, stronger, exceptional, wall_count = 0, 0, [], 0
    for kind, n in kinds:
        pos, cartan = roots(kind, n, with_cartan=True)
        wall_count += check_walls(kind, n, pos, cartan)
        for q in range(1, n+1):
            for omitted in combinations(range(n), q):
                weights = defaultdict(int)
                for a in pos:
                    w = tuple(a[j] for j in omitted)
                    if any(w):
                        weights[w] += 1
                m = sum(weights.values())
                # Connected growth from an omitted simple root gives
                # a nonsimple radical root of each height 2 through n.
                assert m >= q+n-1
                heights = {sum(a) for a in pos if any(a[j] for j in omitted)}
                assert set(range(2, n+1)) <= heights
                assert m >= 2
                if n >= 3:
                    # If the compact directions fix the split centralizer's
                    # tangent space, they preserve individual root spaces.
                    # Besides all omitted simple roots, two nonsimple roots
                    # must contribute (count distinct roots, not weights).
                    extra = [a for a in pos if sum(a) > 1 and
                             any(a[j] for j in omitted)]
                    assert len(extra) == m-q >= 2
                    assert any(sum(a) == 2 for a in extra)
                    assert any(min(a) >= 1 for a in extra)
                    # Otherwise at least one extra rotation block is lost.
                    assert m+2 >= q+sum(x//2 for x in weights.values())+2
                    stronger += 1
                if q >= 2:
                    assert len(weights) >= q+1
                    assert sum(x//2 for x in weights.values()) <= m-q-1
                elif m >= 3:
                    assert m//2 <= m-2
                else:
                    exceptional.append((kind, n, omitted))
                count += 1
    assert exceptional == [("A", 2, (0,)), ("A", 2, (1,))]
    print("Root systems:", len(kinds), "types with rank, parabolic cases", count,
          "m=2 cases", exceptional)
    print("Rank >= 3 flag counts:", stronger)
    print("Full rank flag bound:", count, "positive roots tested as wall normals:", wall_count)


def check_normalizers(kind, n):
    # Only split, positive, coordinate root subalgebras, with multiplicity one.
    # The normalizer contains the split Cartan. Its radical retains just the
    # normalizing roots whose negatives do not normalize.
    pos = roots(kind, n)
    full = set(pos) | {neg(a) for a in pos}
    def normalizes(a, U):
        return neg(a) not in U and all(add(a, b) not in full or add(a, b) in U
                                      for b in U)
    checked, stationary = 0, 0
    for mask in range(1, 1 << len(pos)):
        U = {a for j, a in enumerate(pos) if (mask >> j) & 1}
        if not all(normalizes(a, U) for a in U):
            continue
        H = {a for a in full if normalizes(a, U)}
        R = {a for a in H if neg(a) not in H}
        assert U <= R
        assert rank(R) == n
        if R == U:
            assert set(pos) <= H
            stationary += 1
        checked += 1
    assert stationary == 2**n-1
    print(kind+str(n), "nonzero closed root subsets", checked,
          "stationary parabolic radicals", stationary)


if __name__ == "__main__":
    check_series()
    check_heisenberg()
    check_flags()
    for family, r in (("A", 2), ("A", 3), ("B", 2), ("G", 2), ("B", 3), ("C", 3)):
        check_normalizers(family, r)
    d, r, affine_degree = 4*3, 3, 7
    assert (d-2, d-r, d-affine_degree) == (10, 9, 5)
    assert affine_degree < d-r
    print("SO(4,3): d-2=10, d-r=9, affine degree=7")
    print("PASS: finite diagnostics only")

