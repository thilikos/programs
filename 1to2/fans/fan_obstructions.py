#!/usr/bin/env python3
"""The minor-minimal graphs outside the class of all minors of fans (Theorem A.19 of the paper).

usage:  python3 fan_obstructions.py [--max-n N]

A fan is a path together with one new vertex that is adjacent to all vertices of the path.  Let Fan be the class of all minors of
fans.  By Lemma A.18 of the paper, a graph G belongs to Fan if and only if G is a linear forest, or G has a vertex v such that G-v
is empty or a linear forest.  A linear forest is a graph whose connected components are paths.

The program tests (1) that each of the ten graphs H_1, ..., H_10 of Theorem A.19 is a minor-minimal graph outside Fan, and (2) that
no other graph with at most N vertices has this property (default N = 9).  A minor-minimal graph outside Fan has no isolated
vertex: if G-v is a minor of a fan and v is an isolated vertex, then G is a minor of a larger fan.  So the program tests only the
graphs without isolated vertices.  Needs geng and labelg (nauty)."""
import argparse, os, subprocess, sys
from multiprocessing import Pool

H = {1: (4, [(0, 1), (0, 2), (1, 2), (0, 3), (1, 3), (2, 3)]),
     2: (5, [(0, 2), (1, 2), (0, 3), (1, 3), (0, 4), (1, 4)]),
     3: (6, [(0, 1), (2, 3), (2, 4), (3, 4), (0, 5), (1, 5)]),
     4: (6, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3), (0, 4), (0, 5)]),
     5: (6, [(0, 1), (0, 2), (1, 2), (0, 3), (1, 3), (1, 4), (0, 5)]),
     6: (7, [(0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (3, 6)]),
     7: (7, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 4), (4, 5), (4, 6)]),
     8: (7, [(0, 1), (0, 2), (0, 3), (1, 4), (2, 4), (4, 5), (4, 6)]),
     9: (8, [(0, 1), (0, 2), (0, 3), (4, 5), (4, 6), (4, 7)]),
     10: (8, [(0, 2), (1, 2), (0, 3), (1, 3), (0, 4), (1, 5), (2, 6), (3, 7)])}

def decode(s):
    """graph6 -> (number of vertices, edges), for graphs with at most 62 vertices"""
    n = ord(s[0]) - 63; bits = [(ord(c) - 63) >> k & 1 for c in s[1:] for k in range(5, -1, -1)]
    return n, [e for e, x in zip([(i, j) for j in range(1, n) for i in range(j)], bits) if x]

def encode(n, E):
    S = {(min(e), max(e)) for e in E}; bits = [int((i, j) in S) for j in range(1, n) for i in range(j)]; bits += [0] * (-len(bits) % 6)
    return chr(n + 63) + ''.join(chr(63 + int(''.join(map(str, bits[i:i + 6])), 2)) for i in range(0, len(bits), 6))

def is_linear_forest(n, E, removed=None):
    """Is the graph without the vertex 'removed' empty or a linear forest?"""
    neighbors = [[] for _ in range(n)]; edges = 0
    for a, b in E:
        if removed not in (a, b): neighbors[a].append(b); neighbors[b].append(a); edges += 1
    if any(len(x) > 2 for x in neighbors): return False
    seen = {removed}; components = 0
    for s in range(n):
        if s not in seen:
            components += 1; seen.add(s); stack = [s]
            while stack:
                for w in neighbors[stack.pop()]:
                    if w not in seen: seen.add(w); stack.append(w)
    return edges == n - (removed is not None) - components                                  # the graph has no cycle

def in_fan(n, E): return is_linear_forest(n, E) or any(is_linear_forest(n, E, v) for v in range(n))

def one_step_minors(n, E):
    """all graphs that are obtained by deleting one vertex, deleting one edge, or contracting one edge"""
    for v in range(n): yield n - 1, [(a - (a > v), b - (b > v)) for a, b in E if v not in (a, b)]
    for i, (a, b) in enumerate(E):
        yield n, E[:i] + E[i + 1:]
        F = {tuple(sorted((a if x == b else x, a if y == b else y))) for x, y in E if (x, y) != (a, b)}
        yield n - 1, [(x - (x > b), y - (y > b)) for x, y in F]

def is_obstruction(n, E): return not in_fan(n, E) and all(in_fan(*x) for x in one_step_minors(n, E))

def test(s): return is_obstruction(*decode(s))

def canonical(L): return set(subprocess.run(['labelg', '-q'], input='\n'.join(L) + '\n', capture_output=True, text=True, check=True).stdout.split()) if L else set()

if __name__ == '__main__':
    ap = argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter, description=__doc__)
    ap.add_argument('--max-n', type=int, default=9, help='maximum number of vertices (default 9)'); N = ap.parse_args().max_n; ok = True
    for i, (n, E) in H.items():
        x = is_obstruction(n, E); ok &= x; print('H_%d: %d vertices, %d edges, %s' % (i, n, len(E), 'minor-minimal graph outside Fan' if x else 'TEST FAILED'))
    ten = canonical([encode(n, E) for n, E in H.values()]); ok &= len(ten) == 10
    with Pool(min(12, os.cpu_count() or 1)) as pool:
        for n in range(1, N + 1):
            L = subprocess.run(['geng', '-q', '-d1', str(n)], capture_output=True, text=True).stdout.split()
            found = canonical([s for s, x in zip(L, pool.map(test, L, 500)) if x]); expected = {s for s in ten if ord(s[0]) - 63 == n}; ok &= found == expected
            print('%d vertices: %6d graphs without isolated vertices, %d minor-minimal graphs outside Fan, %s' % (n, len(L), len(found), 'all of them among H_1, ..., H_10' if found <= ten else 'NOT ALL OF THEM AMONG H_1, ..., H_10'))
    print('all tests passed' if ok else 'A TEST FAILED'); sys.exit(not ok)
