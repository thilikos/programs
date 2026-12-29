#!/usr/bin/env python3
"""Tests of class_obstructions.py: (1) the numbers that are printed in the paper, (2) the limiting densities, and (3) a comparison
of the graphs F with an exhaustive search that does not use blocks (minimal.c).  Needs geng (nauty) and a C compiler."""
import os, subprocess, sys, tempfile
from math import ceil, floor
from multiprocessing import Pool
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
from class_obstructions import (Q, Gluer, a, adjacency, at_one, block_types, canon, daisies_and_chains, derivative, from_graph6,
                                interval, largest_density, marked, number_of_graphs, rows, special_blocks, two_tree_series, two_trees)
MAX_N = 10
THRESHOLDS = [(Q(x), s) for x, s in (('0', 0), ('1/2', 0), ('2/3', 0), ('3/4', 0), ('4/5', 0), ('1', 1), ('1', 0), ('6/5', 0), ('5/4', 0), ('9/7', 0),
              ('4/3', 0), ('15/11', 0), ('3/2', 1), ('3/2', 0), ('20/13', 0), ('17/11', 0), ('14/9', 0), ('8/5', 0), ('5/3', 1), ('5/3', 0),
              ('12/7', 0), ('7/4', 1), ('7/4', 0), ('16/9', 0), ('9/5', 1))]

def search(x):
    """the graphs F with n vertices for one threshold: exhaustive search, compared with the program"""
    exe, r, s, n = x; m = ceil(r * n) if s else floor(r * n) + 1
    if n - 1 <= m <= n * (n - 1) // 2:
        geng = subprocess.Popen(['geng', '-cq', str(n), '%d:%d' % (m, m)], stdout=subprocess.PIPE)
        A = subprocess.run([exe, str(r.numerator), str(r.denominator), str(s)], stdin=geng.stdout, capture_output=True, text=True).stdout.split()
        assert geng.wait() == 0
    else: A = []
    R = [M for M in rows(r, bool(s)) if 1 + sum((t.n - 1) * k for t, k in M.items()) == n]
    ok = sum(map(number_of_graphs, R)) == len(A); sets = False
    if len(A) <= 1000:
        g = Gluer(); sets = True; form = lambda n, E: canon(n, adjacency(n, E))
        ok &= {form(*from_graph6(y)) for y in A} == {form(*g.edges(F)) for M in R for F in g.graphs(M)}
    return r, s, n, len(A), ok, sets

def search_two(exe):
    form = lambda y: canon(from_graph6(y)[0], adjacency(*from_graph6(y))); A = set()
    for n in range(5, 10):
        geng = subprocess.Popen(['geng', '-cqd3', str(n), '%d:%d' % (2 * n, 2 * n)], stdout=subprocess.PIPE)
        A |= set(map(form, subprocess.run([exe, '2', '1', '1'], stdin=geng.stdout, capture_output=True, text=True).stdout.split())); assert geng.wait() == 0
    return A == {form(y) for y in open(os.path.join(HERE, '..', 'strict_two.txt')).read().split() if from_graph6(y)[0] <= 9}

def special(x):
    return x, len(special_blocks(*x)) == [t for t in block_types(Q(9, 5)) if t.name == 'S(%d,%d,%d)' % x][0].number

def densities():
    """the set of the limiting densities below 9/5 by the definition in the paper, compared with the function largest_density"""
    S = {Q(t - 1, t) for t in range(1, 60)}
    for k in range(2, 7):
        S.add(a(k - 1))
        for t in range(k):
            for m in range(1, 300):
                n = m * k + 1 + t
                if n > (2 * k - t - 1) * (k - 1): S.add(a(k) - Q(2 * k - t - 1, k * n))
    S = sorted(S)
    for q in range(1, 31):
        for p in range(0, ceil(Q(9, 5) * q)):
            r = Q(p, q)
            if largest_density(r) != max(x for x in S if x <= r): return False
            if r > 0 and not (r >= 1 and (1 / (2 - r)).denominator == 1) and largest_density(r, True) != max(x for x in S if x < r): return False
    return True

def largest():
    """Theorem 4 of README.md for all r = p/q with 1 <= r < 9/5 and q <= 30, except for values very close to a(j); and the partitions of Theorem 3"""
    size = lambda M: 1 + sum((t.n - 1) * k for t, k in M.items())
    for q in range(1, 31):
        for p in range(q, ceil(Q(9, 5) * q)):
            r = Q(p, q); j = interval(r); sigma = j * (2 - r) - 1
            if sigma < Q(1, 30): continue
            if max(map(size, rows(r, False))) != j * floor(r / sigma) + j + 1 or max(map(size, rows(r, True))) != j * ceil(r / sigma) + 1: return False
    tree = lambda t: t.name in ('K_3', 'D (diamond)') or t.name[0] == 'T'
    return [sum(all(map(tree, M)) for M in rows(a(j - 1), False)) for j in (2, 3, 4, 5)] == [2, 5, 11, 22]

def trees():
    T = [1, 1, 1, 2, 5, 12, 39, 136, 529, 2171]; D = [1, 1, 2, 5, 16, 57, 232, 994, 4494, 20916]; C = [1, 1, 3, 9, 36, 154, 736, 3628, 18515, 95940]
    ok = [daisies_and_chains(j + 1) for j in range(1, 11)] == list(zip(T, D, C)); Z = two_tree_series(11)[2]
    ok &= all(at_one(Z[b]) == T[b - 2] and at_one(derivative(Z[b])) == D[b - 2] for b in range(2, 12))
    return ok and all((len(G), sum(len(marked(H, 1)) for H in G), sum(len(marked(H, 2)) for H in G)) == daisies_and_chains(b) for b in range(2, 9) for G in [two_trees(b)])

if __name__ == '__main__':
    bad = 0
    def report(text, ok):
        global bad
        bad += not ok; print('%-6s %s' % ('pass' if ok else 'FAIL', text), flush=True)
    paper = [('0', 0, 1), ('1', 0, 2), ('6/5', 0, 3), ('5/4', 0, 7), ('9/7', 0, 9), ('4/3', 0, 21), ('15/11', 0, 32), ('3/2', 0, 227), ('1', 1, 1), ('3/2', 1, 30)]
    report('numbers of the packing classes in the paper', all(sum(map(number_of_graphs, rows(Q(x), bool(s)))) == y for x, s, y in paper))
    report('numbers of 2-trees, daisies, and chains for j <= 10', trees())
    report('limiting densities below 9/5 with denominators up to 30', densities())
    report('maximum number of vertices (Theorem 4), and partitions (Theorem 3)', largest())
    with tempfile.TemporaryDirectory() as d, Pool(min(12, os.cpu_count() or 1)) as pool:
        exe = os.path.join(d, 'minimal'); subprocess.run(['cc', '-O2', '-o', exe, os.path.join(HERE, 'minimal.c')], check=True)
        sp = pool.map_async(special, [(4, 5, 5), (4, 6, 6), (5, 6, 6), (4, 6, 7), (4, 7, 7)], 1)
        jobs = [(exe, r, s, n) for r, s in THRESHOLDS for n in range(1, MAX_N + 1)]; jobs.sort(key=lambda x: -x[3])
        two = pool.apply_async(search_two, (exe,)); res = pool.map(search, jobs, 1)
        for r, s in THRESHOLDS:
            L = sorted(x[2:] for x in res if x[:2] == (r, s))
            report('graphs F for density %s %s, number for n = 1, ..., %d: %s' % ('>=' if s else '>', r, MAX_N, ' '.join(str(x[1]) for x in L)), all(x[2] for x in L))
        print('       (the two sets of graphs were compared in %d cases, and only the numbers in %d cases)' % (sum(x[5] for x in res), sum(not x[5] for x in res)))
        for x, ok in sp.get(): report('number of the special blocks S(%d,%d,%d)' % x, ok)
        report('strict threshold 2: the graphs with at most 9 vertices in strict_two.txt', two.get())
    print('all tests passed' if not bad else '%d TESTS FAILED' % bad); sys.exit(bad > 0)
