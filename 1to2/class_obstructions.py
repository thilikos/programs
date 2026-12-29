#!/usr/bin/env python3
"""Class obstructions for a limiting density below two.

usage:  python3 class_obstructions.py DELTA [--strict] [--graphs FILE] [--limit N]

DELTA is a rational number, for example 3/2.  The program describes the parametric graphs that define the class
obstructions of the property "the limiting density is at most DELTA" or, with --strict, of the property "the limiting
density is smaller than DELTA".  It uses Theorem 1.2 and Theorem 5.7 of "Obstructions for Minor-Closed Classes of Limiting
Densities Below Two".  README.md explains how the graphs F of the packings are computed.

  --graphs FILE   write all graphs F of the packings to FILE.  If the name of FILE ends with .txt, then every line contains the
                  number of vertices, the number of edges, and the edges of one graph; otherwise the format is graph6
  --limit N       write no FILE if there are more than N graphs F (default 20000), and do not print the daisies or the chains if
                  there are more than N of them (default 60)

The set of the graphs F is complete for DELTA < 9/5, for DELTA = 9/5 with --strict, and for DELTA = 2 with --strict."""
import argparse, os, sys
from fractions import Fraction as Q
from math import floor, ceil, lcm

HERE = os.path.dirname(os.path.abspath(__file__))

# ---------------------------------------------------------------- limiting densities
def a(j): return Q(0) if j == 0 else 2 - Q(1, j)

def interval(r):
    """the integer j >= 1 with a(j-1) <= r < a(j)"""
    return floor(1 / (2 - r)) + 1 if r >= 1 else 1

def largest_density(r, strict=False):
    """the largest limiting density that is at most r (strict: smaller than r), for 0 <= r < 2; Section 1.1 of the paper"""
    if strict and r <= 0: return None
    ok = (lambda x: x < r) if strict else (lambda x: x <= r)
    if r < 1 or (strict and r == 1):
        if r == 1: return None                      # 1 is an accumulation point
        t = floor(1 / (1 - r))
        while not ok(Q(t - 1, t)): t -= 1
        return Q(t - 1, t)
    k = interval(r); best = a(k - 1)
    if not ok(best): return None                    # r = a(k-1) is an accumulation point
    for t in range(k):
        c = 2 * k - t - 1; n = floor(Q(c, 1) / (k * (a(k) - r)))
        n -= (n - 1 - t) % k
        while n >= k + 1 + t and n > c * (k - 1):
            x = a(k) - Q(c, k * n)
            if ok(x): best = max(best, x); break
            n -= k
    return best

# ---------------------------------------------------------------- graphs
def adjacency(n, E):
    A = [set() for _ in range(n)]
    for x, y in E: A[x].add(y); A[y].add(x)
    return A

def canon(n, A, col=None):
    """canonical form of a graph with colored vertices (refinement and individualization; twins are treated once)"""
    col = [0] * n if col is None else list(col); rank = {x: i for i, x in enumerate(sorted(set(col)))}; best = [None]
    def rec(c):
        k = len(set(c))
        while True:
            s = [(c[v], tuple(sorted(c[u] for u in A[v]))) for v in range(n)]
            ids = {x: i for i, x in enumerate(sorted(set(s)))}; c = [ids[x] for x in s]
            if len(ids) == k: break
            k = len(ids)
        cells = {}
        for v in range(n): cells.setdefault(c[v], []).append(v)
        cell = next((cells[x] for x in sorted(cells) if len(cells[x]) > 1), None)
        if cell is None:
            f = tuple(sorted((min(c[x], c[y]), max(c[x], c[y])) for x in range(n) for y in A[x] if x < y))
            f = (tuple(col[v] for v in sorted(range(n), key=c.__getitem__)), f)
            if best[0] is None or f < best[0]: best[0] = f
            return
        done = []
        for v in cell:
            if any(A[v] - {u} == A[u] - {v} for u in done): continue
            done.append(v); d = [2 * x + 1 for x in c]; d[v] -= 1; rec(d)
    rec([rank[x] for x in col])
    return (n,) + best[0]

def graph6(n, E):
    s = {(min(e), max(e)) for e in E}; b = [int((i, j) in s) for j in range(1, n) for i in range(j)]
    b += [0] * (-len(b) % 6)
    head = chr(n + 63) if n < 63 else '~' + ''.join(chr((n >> k & 63) + 63) for k in (12, 6, 0))
    return head + ''.join(chr(63 + int(''.join(map(str, b[i:i + 6])), 2)) for i in range(0, len(b), 6))

def from_graph6(s):
    n = ord(s[0]) - 63; b = [(ord(c) - 63) >> k & 1 for c in s[1:] for k in range(5, -1, -1)]
    pairs = [(i, j) for j in range(1, n) for i in range(j)]
    return n, [e for e, x in zip(pairs, b) if x]

_trees = {2: [(2, [(0, 1)])]}
def two_trees(b):
    """all 2-trees with b vertices"""
    if b not in _trees:
        seen = {}
        for n, E in two_trees(b - 1):
            for x, y in E:
                F = E + [(x, n), (y, n)]; seen.setdefault(canon(n + 1, adjacency(n + 1, F)), (n + 1, F))
        _trees[b] = list(seen.values())
    return _trees[b]

def marked(G, k):
    """one member of every orbit of the vertices (k = 1) or of the unordered pairs of vertices (k = 2)"""
    n, E = G; A = adjacency(n, E); seen = {}
    for x in range(n):
        for y in (range(x + 1, n) if k == 2 else [x]):
            c = [int(v in (x, y)) for v in range(n)]; seen.setdefault(canon(n, A, c), (x, y)[:k])
    return list(seen.values())

# ---------------------------------------------------------------- cycle indices: {(c_1, c_2, ...): coefficient}
def padd(P, R, f=1):
    for m, c in R.items():
        P[m] = P.get(m, 0) + f * c
        if not P[m]: del P[m]
    return P
def norm(m):
    m = list(m)
    while m and not m[-1]: m.pop()
    return tuple(m)
def mmul(m, l):
    if len(m) < len(l): m, l = l, m
    return tuple(x + (l[i] if i < len(l) else 0) for i, x in enumerate(m))
def weight(m): return sum((i + 1) * c for i, c in enumerate(m))
def pmul(P, R, N):
    out = {}
    for m, c in P.items():
        w = weight(m)
        for l, d in R.items():
            if w + weight(l) <= N: k = mmul(m, l); out[k] = out.get(k, 0) + c * d
    return out
def scale(P, k, N): # p_i -> p_{ki}
    out = {}
    for m, c in P.items():
        if k * weight(m) <= N:
            l = [0] * (k * len(m))
            for i, x in enumerate(m): l[k * (i + 1) - 1] = x
            out[tuple(l)] = c
    return out
def derivative(P): return {norm((m[0] - 1,) + m[1:]): c * m[0] for m, c in P.items() if m and m[0]}
def at_one(P): return sum(P.values())

_series = {}
def by_degree(f):
    """the function n -> f(n), where every value is computed once"""
    memo = {}
    def g(n):
        if n not in memo: memo[n] = f(n)
        return memo[n]
    return g
def homogeneous_product(f, g, n):
    """the part of weight n of the product of two power series that are given by their parts f(i), g(i) of weight i"""
    out = {}
    for i in range(n + 1):
        for m, c in f(i).items():
            for l, d in g(n - i).items(): k = mmul(m, l); out[k] = out.get(k, 0) + c * d
    return out
def exponential(e):
    """the parts of exp(E), where e(n) is n times the part of weight n of E; e(n) may use the parts of weight smaller than n"""
    S = by_degree(lambda n: {(): Q(1)} if n == 0 else {m: c / n for m, c in homogeneous_product(lambda i: e(i) if i else {}, lambda i: S(i) if i < n else {}, n).items()})
    return S
def two_tree_series(N):
    """A: 2-trees rooted at an oriented edge (the two endpoints are not counted), B: the part of the reversal of this edge,
    Z[b]: the sum of the cycle indices of the automorphism groups of the 2-trees with b vertices, b <= N"""
    if N in _series: return _series[N]
    def times_p(P, k): return {mmul(m, (0,) * (k - 1) + (1,)): c for m, c in P.items()}
    def at(S, k, n): return scale(S(n // k), k, n) if n % k == 0 else {}        # part of weight n after p_i -> p_{ki}
    def part_A(n):                                  # A = exp(sum over k of (1/k) p_k A(p_k, p_2k, ...)^2)
        out = {}
        for k in range(1, n + 1):
            if n % k == 0: padd(out, times_p(at(A2, k, n - k), k), Q(n, k))
        return out
    A = exponential(part_A); A2 = by_degree(lambda n: homogeneous_product(A, A, n))
    def part_B(n):
        out = {}
        for k in range(1, n + 1):
            if k % 2: padd(out, times_p(at(A, 2 * k, n - k), k), Q(n, k))
            elif n % k == 0: padd(out, times_p(at(A2, k, n - k), k), Q(n, k))
        return out
    B = exponential(part_B); Z = {}
    for b in range(2, N + 1):
        z = padd({}, {mmul(m, (2,)): c for m, c in A(b - 2).items()}, Q(1, 2)); padd(z, times_p(B(b - 2), 2), Q(1, 2))
        if b >= 3:
            padd(z, {mmul(m, (3,)): c for m, c in homogeneous_product(A2, A, b - 3).items()}, Q(-1, 3)); padd(z, times_p(at(A, 3, b - 3), 3), Q(1, 3))
        Z[b] = {norm(m): c for m, c in z.items()}
    whole = lambda S: {norm(m): c for n in range(N + 1) for m, c in S(n).items()}
    _series[N] = whole(A), whole(B), Z
    return _series[N]

def daisies_and_chains(b):
    """(number of 2-trees T with b vertices, number of the pairs (T,x), number of the pairs (T,{x,y})), up to isomorphism.
    These are Z, dZ/dp_1, and (d^2Z/dp_1^2)/2 + dZ/dp_2 at p_1 = p_2 = ... = 1, where Z = two_tree_series(b)[2][b].  So it is
    sufficient to compute the series for p_1 = 1+u, p_2 = 1+w, p_3 = p_4 = ... = 1 modulo u^3, uw, and w^2.
    An element c + d*u + e*u^2 + f*w is the tuple (c, d, e, f), and a series is the sequence of its coefficients."""
    N = b; zero = (Q(0),) * 4; one = (Q(1), Q(0), Q(0), Q(0))
    P = lambda k: (Q(1), Q(int(k == 1)), Q(0), Q(int(k == 2)))
    add = lambda x, y, f=1: tuple(s + f * t for s, t in zip(x, y))
    mul = lambda x, y: (x[0] * y[0], x[0] * y[1] + x[1] * y[0], x[0] * y[2] + x[1] * y[1] + x[2] * y[0], x[0] * y[3] + x[3] * y[0])
    sub = lambda x, k: x if k == 1 else (x[0], Q(0), Q(0), x[1]) if k == 2 else (x[0], Q(0), Q(0), Q(0))   # p_i -> p_{ki}
    def at(S, k, n): return sub(S[n // k], k) if n % k == 0 else zero           # coefficient of x^n after p_i -> p_{ki}
    def product(f, g, n):
        t = zero
        for i in range(n + 1):
            x, y = f(i), g(n - i)
            if x != zero and y != zero: t = add(t, mul(x, y))
        return t
    def exponential(coefficient):                                               # coefficient(n) may use S[0..n-1]
        S.append(one); E = [zero]
        for n in range(1, N + 1):
            E.append(coefficient(n)); t = zero
            for i in range(1, n + 1): t = add(t, mul(E[i], S[n - i]), i)
            S.append(tuple(x / n for x in t))
    def term(n):
        t = zero
        for k in range(1, n + 1):
            if n % k == 0: t = add(t, mul(P(k), sub(product(A.__getitem__, A.__getitem__, n // k - 1), k)), Q(1, k))
        return t
    A = S = []; exponential(term)
    def term(n):
        t = zero
        for k in range(1, n + 1):
            if k % 2 and (n - k) % (2 * k) == 0: t = add(t, mul(P(k), at(A, 2 * k, n - k)), Q(1, k))
            if k % 2 == 0 and n % k == 0: t = add(t, mul(P(k), sub(product(A.__getitem__, A.__getitem__, n // k - 1), k)), Q(1, k))
        return t
    B = S = []; exponential(term)
    p1, p2 = P(1), P(2); C = [product(A.__getitem__, A.__getitem__, n) for n in range(N + 1)]
    z = add(tuple(x / 2 for x in mul(mul(p1, p1), A[b - 2])), mul(p2, B[b - 2]), Q(1, 2))
    if b >= 3: z = add(add(z, mul(mul(p1, mul(p1, p1)), product(A.__getitem__, C.__getitem__, b - 3)), Q(-1, 3)), at(A, 3, b - 3), Q(1, 3))
    assert all(x.denominator == 1 for x in (z[0], z[1], z[2] + z[3]))
    return int(z[0]), int(z[1]), int(z[2] + z[3])

# ---------------------------------------------------------------- types of blocks
class Type:
    """a set of 2-connected graphs (or K_2) with n vertices, m edges, and the same numbers M[k] = maximum number of edges of a
    connected proper minor with k vertices"""
    def __init__(s, name, n, m, M, Z, graphs):
        s.name, s.n, s.m, s.M, s.Z, s.graphs = name, n, m, M, Z, graphs
        s.lo = max(Q(x, k) for k, x in enumerate(M, 1)); s.hi = min(Q(m - x, n - k) for k, x in enumerate(M[:-1], 1))
        s.dZ = derivative(Z); s.number = at_one(Z)
    def w(s, r): return s.m - r * (s.n - 1)
    def gap(s, r): return s.w(r) - max(x - r * (k - 1) for k, x in enumerate(s.M, 1))

def special_blocks(l, p, q):
    """the blocks with 2n-3 edges that are not 2-trees; see README.md"""
    def pairs(b, adjacent):
        out = {}
        for n, E in two_trees(b):
            A = adjacency(n, E)
            for x in range(n):
                for y in range(n):
                    if x != y and (y in A[x]) == adjacent:
                        c = [0] * n; c[x], c[y] = 1, 2; out.setdefault(canon(n, A, c), (n, E, x, y))
        return list(out.values())
    res = {}
    for nl, EL, x, y in pairs(l, False):
        for P in pairs(p, True):
            for R in pairs(q, True):
                N = nl + 1; E = {tuple(sorted(e)) for e in EL}
                for (k, F, u, v), X in ((P, x), (R, y)):
                    mp = {u: X, v: nl}
                    for z in range(k):
                        if z not in mp: mp[z] = N; N += 1
                    E |= {tuple(sorted((mp[c], mp[d]))) for c, d in F}
                E = sorted(E); res.setdefault(canon(N, adjacency(N, E)), (N, E))
    return list(res.values())

def special_cycle_index(l, p, q):
    from itertools import permutations
    N = max(p, q, l) * 2; A, B, _ = two_tree_series(max(p, q)); edge = lambda b: {m: c for m, c in A.items() if weight(m) == b - 2}
    fix, flip = {}, {}                              # the automorphisms of L that fix x and y, or exchange x and y
    for n, E in two_trees(l):
        S = {frozenset(e) for e in E}; aut = [g for g in permutations(range(n)) if all(frozenset((g[u], g[v])) in S for u, v in E)]
        for x in range(n):
            for y in range(n):
                if x != y and frozenset((x, y)) not in S:
                    for g in aut:
                        if {g[x], g[y]} == {x, y}:
                            seen, cyc = {x, y}, [0] * n
                            for v in range(n):
                                k = 0
                                while v not in seen: seen.add(v); v = g[v]; k += 1
                                if k: cyc[k - 1] += 1
                            padd(fix if g[x] == x else flip, {norm(cyc): Q(1, len(aut))})
    inf = 10 ** 6; Z = {}; body = pmul(pmul(fix, edge(p), inf), edge(q), inf)
    padd(Z, pmul({(3,): Q(1)}, body, inf), Q(1, 2) if p == q else Q(1))
    if p == q: padd(Z, pmul({(1, 1): Q(1)}, pmul(flip, scale(edge(p), 2, inf), inf), inf), Q(1, 2))
    return {norm(m): c for m, c in Z.items()}

def block_types(r):
    types = [Type('K_2', 2, 1, (0, 0), {(2,): Q(1, 2), (0, 1): Q(1, 2)}, lambda: [(2, [(0, 1)])])]
    top = min(16, floor((1 + r) / (2 - r)) + 2); Z = two_tree_series(max(top, 3))[2]
    for b in range(3, max(top, 3) + 1):
        name = {3: 'K_3', 4: 'D (diamond)'}.get(b, 'T%d' % b)
        types.append(Type(name, b, 2 * b - 3, (0,) + tuple(2 * k - 3 for k in range(2, b)) + (2 * b - 4,), Z[b], lambda b=b: two_trees(b)))
    cur = None; data = []
    with open(os.path.join(HERE, 'blocks.txt')) as f:
        for line in f:
            t = line.split()
            if not t or t[0] == '#': continue
            if t[0] == 'class':
                Z1 = {tuple(map(int, x.split(':')[0].split(','))): Q(x.split(':')[1]) for x in t[5].split(';')}
                cur = []; data.append((t[1], int(t[2]), int(t[3]), tuple(map(int, t[4].split(','))), Z1, cur))
            else: cur += t
    for name, n, m, M, Z1, gs in data: types.append(Type(name, n, m, M, Z1, lambda gs=gs: [from_graph6(g) for g in gs]))
    for (l, p, q), M in (((4, 5, 5), (0, 1, 3, 6, 8, 10, 12, 13, 15, 17, 18)),
                         ((4, 6, 6), (0, 1, 3, 6, 8, 10, 12, 14, 15, 17, 19, 21, 22)),
                         ((4, 6, 7), (0, 1, 3, 6, 8, 10, 12, 14, 16, 17, 19, 21, 23, 24)),
                         ((5, 6, 6), (0, 1, 3, 6, 8, 10, 12, 14, 16, 17, 19, 21, 23, 24)),
                         ((4, 7, 7), (0, 1, 3, 6, 8, 10, 12, 14, 16, 17, 19, 21, 23, 25, 26))):
        n = l + p + q - 3; name = 'S(%d,%d,%d)' % (l, p, q)
        if Q(max(Q(x, k) for k, x in enumerate(M, 1))) <= r: types.append(Type(name, n, 2 * n - 3, M, special_cycle_index(l, p, q), lambda t=(l, p, q): special_blocks(*t)))
    return types

EXPLAIN = {'K_2': 'one edge', 'K_3': 'the triangle', 'D (diamond)': 'K_4 without one edge', 'K_4': 'the complete graph with four vertices',
           'K_5^-': 'K_5 without one edge', 'U6': 'the 2-connected graph with 6 vertices and 11 edges in blocks.txt'}
def explain(t):
    if t.name in EXPLAIN: return EXPLAIN[t.name]
    if t.name[0] == 'T': return 'any 2-tree with %d vertices (%d graphs)' % (t.n, t.number)
    if t.name[0] == 'W': return 'any of the %d graphs with %d vertices and %d edges in the class %s of blocks.txt' % (t.number, t.n, t.m, t.name)
    l, p, q = t.name[2:-1].split(',')
    return ('any of the %d graphs with %d vertices and %d edges of the following form: a 2-tree with %s vertices, two non-adjacent vertices x and y of it, '
            'a new vertex v, a 2-tree with %s vertices that contains the edge vx, and a 2-tree with %s vertices that contains the edge vy' % (t.number, t.n, t.m, l, p, q))

# ---------------------------------------------------------------- the graphs F: multisets of blocks
def rows(r, strict):
    """all multisets of blocks such that the connected graphs with these blocks are the graphs F"""
    ts = [t for t in block_types(r) if t.w(r) > 0 and r < t.hi and (t.lo < r if strict else t.lo <= r)]
    ts.sort(key=lambda t: (t.gap(r), t.w(r))); W = [t.w(r) for t in ts]; G = [t.gap(r) for t in ts]; out = []
    big = (lambda s: s >= r) if strict else (lambda s: s > r); small = (lambda s: s < r) if strict else (lambda s: s <= r)
    def rec(i, s, g, ms):                           # g: the minimum gap of the chosen blocks
        if ms and big(s):
            if small(s - g): out.append(dict(ms))
            return
        for k in range(i, len(ts)):
            h = G[k] if g is None else g            # the types are sorted by their gaps
            if small(s + W[k] - h): rec(k, s + W[k], h, {**ms, ts[k]: ms.get(ts[k], 0) + 1})
    rec(0, Q(0), None, {})
    return sorted(out, key=lambda M: (1 + sum((t.n - 1) * x for t, x in M.items()), len(M), sorted((t.name, x) for t, x in M.items())))

def number_of_graphs(M):
    """the number of connected graphs whose blocks are given by M, up to isomorphism; see README.md, Section 3.4.
    All series have integer coefficients and are computed degree by degree; the degree is the number of blocks."""
    ts = list(M); top = tuple(M[t] for t in ts); D = sum(top); zero = (0,) * len(ts); one = {zero: 1}
    if D == 1: return int(ts[0].number)
    def product(f, g, n):                           # the part of degree n of a product
        out = {}
        for i in range(n + 1):
            P, R = f(i), g(n - i)
            if P and R:
                for m, c in P.items():
                    for l, d in R.items():
                        k = tuple(map(int.__add__, m, l))
                        if all(map(int.__le__, k, top)): out[k] = out.get(k, 0) + c * d
        return out
    def at_powers(P, k): return P if k == 1 else {tuple(k * x for x in m): c for m, c in P.items() if all(k * x <= y for x, y in zip(m, top))}
    def shift(P, i, k): return {m[:i] + (m[i] + k,) + m[i + 1:]: c for m, c in P.items() if m[i] + k <= top[i]}
    memo = {}
    def monomial(m):                                # p_1^m[0] p_2^m[1] ... with p_i = R(x^i)
        if m not in memo:
            i = len(m)
            if i == 0: f = lambda n: one if n == 0 else {}
            elif sum(m) == 1: f = by_degree(lambda n: at_powers(R(n // i), i) if n % i == 0 else {})
            elif m[-1] == 1: f = by_degree(lambda n, g=monomial(norm(m[:-1])), h=monomial((0,) * (i - 1) + (1,)): product(g, h, n))
            elif sum(m) > m[-1]: f = by_degree(lambda n, g=monomial(norm(m[:-1])), h=monomial((0,) * (i - 1) + m[-1:]): product(g, h, n))
            else: f = by_degree(lambda n, g=monomial(m[:-1] + (m[-1] - 1,)), h=monomial((0,) * (i - 1) + (1,)): product(g, h, n))
            memo[m] = f
        return memo[m]
    def substitute(Z):                              # Z[R]
        den = lcm(*(c.denominator for c in Z.values())); L = [(int(c * den), monomial(m)) for m, c in Z.items()]
        def f(n):
            out = {}
            for c, g in L:
                for m, d in g(n).items(): out[m] = out.get(m, 0) + c * d
            assert all(c % den == 0 for c in out.values())
            return {m: c // den for m, c in out.items() if c}
        return by_degree(f)
    dZ = [substitute(t.dZ) for t in ts]
    def e(n):                                       # n times the part of degree n of the exponent
        out = {}
        for k in range(1, n + 1):
            if n % k == 0:
                for i in range(len(ts)): padd(out, shift(at_powers(dZ[i](n // k - 1), k), i, k), n // k)
        return out
    e = by_degree(e)
    R = by_degree(lambda n: one if n == 0 else {m: c // n for m, c in product(lambda i: e(i) if i else {}, lambda i: R(i) if i < n else {}, n).items()})
    for n in range(D + 1): R(n)
    x = R(D).get(top, 0)
    for i, t in enumerate(ts):
        m = top[:i] + (top[i] - 1,) + top[i + 1:]; x += substitute(t.Z)(D - 1).get(m, 0) - product(R, dZ[i], D - 1).get(m, 0)
    return x

class Gluer:
    """generates all connected graphs with given blocks; two graphs are compared with their block-cut trees"""
    def __init__(s): s.ids = {}; s.forms = {}; s.memo = {}; s.lists = {}
    def id(s, x): return s.ids.setdefault(x, len(s.ids))
    def blocks(s, t):
        if t.name not in s.lists: s.lists[t.name] = [((t.name, i), G, adjacency(*G), [x[0] for x in marked(G, 1)]) for i, G in enumerate(t.graphs())]
        return s.lists[t.name]
    def form(s, B, col):
        k = (B[0], col)
        if k not in s.forms: s.forms[k] = s.id((B[0], canon(B[1][0], B[2], col)))
        return s.forms[k]
    def code(s, F):                                 # F = (number of vertices, [(block, vertices)])
        n, bl = F; at = [[] for _ in range(n)]
        for i, (B, vs) in enumerate(bl):
            for v in vs: at[v].append(i)
        def vertex(v, i): return s.id(tuple(sorted(block(j, v) for j in at[v] if j != i)))
        def block(i, v): B, vs = bl[i]; return s.form(B, tuple(-1 if u == v else vertex(u, i) for u in vs))
        # the center of the block-cut tree
        nb = {('b', i): {('v', v) for v in vs if len(at[v]) > 1} for i, (B, vs) in enumerate(bl)}
        for v in range(n):
            if len(at[v]) > 1: nb['v', v] = {('b', i) for i in at[v]}
        while len(nb) > 1:
            leaves = [x for x in nb if len(nb[x]) == 1]
            for x in leaves:
                for y in nb.pop(x): nb[y].discard(x)
        (kind, x), = nb
        return ('v', vertex(x, None)) if kind == 'v' else ('b', block(x, None))
    def graphs(s, M):
        key = tuple(sorted((t.name, x) for t, x in M.items()))
        if key in s.memo: return s.memo[key]
        out = {}
        for t in M:
            rest = {u: x - (u is t) for u, x in M.items() if x - (u is t)}
            for F in (s.graphs(rest) if rest else [(1, [])]):
                for B in s.blocks(t):
                    for v in B[3]:
                        for u in range(F[0]):
                            vs = []; N = F[0]
                            for x in range(B[1][0]):
                                if x == v: vs.append(u)
                                else: vs.append(N); N += 1
                            H = (N, F[1] + [(B, tuple(vs))]); out.setdefault(s.code(H), H)
        s.memo[key] = list(out.values())
        return s.memo[key]
    @staticmethod
    def edges(F): return F[0], [(vs[x], vs[y]) for B, vs in F[1] for x, y in B[1][1]]

# ---------------------------------------------------------------- output
NAMES = {canon(n, adjacency(n, E)): s for s, (n, E) in {
    'K_2': (2, [(0, 1)]), 'K_3': (3, [(0, 1), (0, 2), (1, 2)]), 'the diamond D': (4, [(0, 1), (0, 2), (1, 2), (0, 3), (1, 3)]),
    'the 3-diamond M_3': (5, [(0, 1)] + [(i, x) for i in (0, 1) for x in (2, 3, 4)]),
    'the fan F_4': (5, [(0, x) for x in (1, 2, 3, 4)] + [(1, 2), (2, 3), (3, 4)])}.items()}
def show(G):
    n, E = G; s = NAMES.get(canon(n, adjacency(n, E)))
    return (s + ', ' if s else '') + 'edges ' + ' '.join('%d-%d' % (x + 1, y + 1) for x, y in sorted(E))


def line(G, file):
    n, E = G
    return ('%d vertices, %d edges: %s' % (n, len(E), ' '.join('%d-%d' % (x + 1, y + 1) for x, y in sorted(tuple(sorted(e)) for e in E))) if file.endswith('.txt') else graph6(n, E)) + '\n'

def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter, description=__doc__)
    ap.add_argument('delta'); ap.add_argument('--strict', action='store_true'); ap.add_argument('--graphs'); ap.add_argument('--limit', type=int)
    o = ap.parse_args(); show_limit = o.limit or 60; file_limit = o.limit or 20000
    try: r = Q(o.delta)
    except (ValueError, ZeroDivisionError): ap.error('DELTA must be a rational number, for example 3/2')
    if r < 0 or r > 2 or (r == 2 and not o.strict): ap.error('DELTA must satisfy 0 <= DELTA < 2, or DELTA = 2 together with --strict')
    strict = o.strict; sign = '<' if strict else '<='
    print('Property: the limiting density is %s %s.' % (sign, r))
    print('Every class obstruction is the class of all minors of the members (k = 1, 2, 3, ...) of one of the following sequences of graphs.')
    if r == 2:
        F = open(os.path.join(HERE, 'strict_two.txt')).read().split()
        print('\n1. PACKINGS k*F (k disjoint copies of F), for the %d graphs F of Appendix B of the paper (graph6):\n   %s' % (len(F), ' '.join(F)))
        print('2. K_4-DAISIES D_k(K_4): k copies of K_4 with one common vertex.\n3. K_4-CHAINS C_k(K_4): k copies of K_4 in a row; consecutive copies have one common vertex.')
        print('4. k-DIAMONDS M_k: two adjacent vertices, and k vertices that are adjacent to both of them.\n5. FANS F_k: a path with k vertices, and one vertex that is adjacent to all of them.')
        print('\nNumber of class obstructions: %d' % (len(F) + 4))
        if o.graphs:
            with open(o.graphs, 'w') as f: f.writelines(line(from_graph6(g), o.graphs) for g in F)
            print('All %d graphs F are in the file %s.' % (len(F), o.graphs))
        return
    acc = r == 0 or (r >= 1 and 1 / (2 - r) == floor(1 / (2 - r)))
    d = largest_density(r)
    if d != r: print('%s is not a limiting density. The largest limiting density below it is %s.' % (r, d))
    if strict and not acc:
        d = largest_density(r, True); strict = False
        print('No limiting density lies between %s and %s, so this is the property "at most %s" (Theorem 5.7).' % (d, r, d))
    elif d != r: print('So this is the property "at most %s" (Theorem 5.7).' % d)
    r = d
    if strict and r == 0:
        print('\nThe only class obstruction is defined by the packings k*K_1 (the graphs without edges).\n\nNumber of class obstructions: 1'); return
    j = floor(1 / (2 - r)) if strict else interval(r)
    print('Theorem 1.2.%s applies with j = %d%s.' % ('ii' if strict else 'i', j, '' if strict else ' (%s <= %s < %s)' % (a(j - 1), r, a(j))))
    total = 0; complete = r < Q(9, 5) or (strict and r == Q(9, 5))
    print('\n1. PACKINGS k*F: k disjoint copies of a connected graph F with density %s %s, all of whose proper minors have density %s %s.'
          % ('>=' if strict else '>', r, '<' if strict else '<=', r))
    if complete:
        R = rows(r, strict); used = {t.name: t for M in R for t in M}; numbers = [number_of_graphs(M) for M in R]; total += sum(numbers)
        print('   F is any connected graph whose blocks are given by one row of this table; the blocks can be glued at any vertices.\n')
        print('   %8s %6s %14s   %s' % ('vertices', 'edges', 'graphs F', 'blocks of F'))
        for M, x in zip(R, numbers):
            n = 1 + sum((t.n - 1) * k for t, k in M.items()); m = sum(t.m * k for t, k in M.items())
            print('   %8d %6d %14d   %s' % (n, m, x, ' + '.join('%d x %s' % (k, t.name) for t, k in sorted(M.items(), key=lambda y: y[0].n))))
        print('   %8s %6s %14d   total\n   Names of the blocks:' % ('', '', total))
        for t in sorted(used.values(), key=lambda t: (t.n, t.m)):
            print('     %-12s %s' % (t.name, explain(t)))
            if t.n >= 5 and t.number <= 8:
                for G in t.graphs(): print('     %-12s   %s' % ('', show(G)))
        if o.graphs:
            if total > file_limit: print('   No file was written: there are more than %d graphs F (use --limit).' % file_limit)
            else:
                g = Gluer()
                with open(o.graphs, 'w') as f:
                    for M, x in zip(R, numbers):
                        L = g.graphs(M); assert len(L) == x, 'the two computations of the number of graphs disagree'
                        f.writelines(line(g.edges(F), o.graphs) for F in L)
                print('   All %d graphs F are in the file %s.' % (total, o.graphs))
    else:
        k = interval(r); v = (3 * k - 1) / (k * (2 - r) - 1); v = ceil(v) - 1 if strict else floor(v)
        print('   The program does not compute these graphs for this value: its table of blocks is complete only below 9/5.\n   Every such graph F has at most %d vertices (Theorem 3.11).' % v)
    _, nD, nC = daisies_and_chains(j + 1); item = 2
    def trees(k): return [(G, x) for G in two_trees(j + 1) for x in marked(G, k)]
    print('\n%d. DAISIES D_k(T,x): k copies of T that have only the vertex x in common, where T is a 2-tree with %d vertices.\n   Number of choices of (T,x): %d' % (item, j + 1, nD))
    if j == 1: print('   T = K_2, so these are the stars.')
    elif nD <= show_limit:
        for G, x in trees(1): print('   T = %s;  x = %d' % (show(G), x[0] + 1))
    total += nD
    if strict:
        item += 1
        print('\n%d. CHAINS C_k(T;x,y): k copies of T in a row, where y in copy i is identified with x in copy i+1, and T is a 2-tree with %d vertices.\n   Number of choices of (T;x,y): %d' % (item, j + 1, nC))
        if j == 1: print('   T = K_2, so these are the paths.')
        elif nC <= show_limit:
            for G, x in trees(2): print('   T = %s;  {x,y} = {%d,%d}' % (show(G), x[0] + 1, x[1] + 1))
        total += nC
    if j >= 2: item += 1; total += 1; print('\n%d. k-DIAMONDS M_k: two adjacent vertices, and k vertices that are adjacent to both of them.' % item)
    if j >= 4: item += 1; total += 1; print('\n%d. K_4-DAISIES D_k(K_4): k copies of K_4 with one common vertex.' % item)
    print('\nNumber of class obstructions%s: %d' % ('' if complete else ' that are not packing classes', total))

if __name__ == '__main__': main()
