#!/usr/bin/env python3
"""Builds the table blocks.txt again, and compares it with ../blocks.txt.  Needs geng (nauty) and a C compiler; about two
seconds.  README.md explains why these numbers of vertices and edges are sufficient for r < 9/5."""
import os, subprocess, sys, tempfile
from multiprocessing import Pool
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
from class_obstructions import Q, adjacency, at_one, from_graph6, norm, padd

def cycle_index(n, A):
    """the cycle index of the automorphism group of a graph with the adjacency sets A"""
    out = {}; order = 0; g = [-1] * n; used = [False] * n
    def rec(i):
        nonlocal order
        if i == n:
            order += 1; seen = set(); c = [0] * n
            for v in range(n):
                k = 0
                while v not in seen: seen.add(v); v = g[v]; k += 1
                if k: c[k - 1] += 1
            c = norm(c); out[c] = out.get(c, 0) + 1; return
        for v in range(n):
            if not used[v] and len(A[v]) == len(A[i]) and all((u in A[i]) == (g[u] in A[v]) for u in range(i)):
                g[i] = v; used[v] = True; rec(i + 1); used[v] = False
    rec(0); return {c: Q(x, order) for c, x in out.items()}

CLASSES = [('K_4', 4, 6), ('W5', 5, 8), ('K_5^-', 5, 9), ('W6', 6, 10), ('U6', 6, 11), ('W7', 7, 12), ('W8', 8, 14), ('W9', 9, 16), ('W10', 10, 18)]
EMPTY = [(7, 13), (8, 15), (9, 17)]                 # 2n-1 edges: no block below 9/5
def job(x):
    exe, n, m, part, parts = x; Z = {}; found = []
    geng = subprocess.Popen(['geng', '-Cq', str(n), '%d:%d' % (m, m)] + (['%d/%d' % (part, parts)] if parts > 1 else []), stdout=subprocess.PIPE)
    for line in subprocess.run([exe], stdin=geng.stdout, capture_output=True, text=True, check=True).stdout.split('\n'):
        t = line.split()
        if t and max(Q(int(y), i) for i, y in enumerate(t[3:], 1)) < Q(9, 5):
            found.append((t[0], tuple(map(int, t[3:])))); padd(Z, cycle_index(n, adjacency(*from_graph6(t[0]))))
    assert geng.wait() == 0
    return n, m, found, Z

if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as d:
        exe = os.path.join(d, 'blocks'); subprocess.run(['cc', '-O2', '-o', exe, os.path.join(HERE, 'blocks.c')], check=True)
        jobs = [(exe, n, m, i, 48 if n == 10 else 1) for n, m in [c[1:] for c in CLASSES] + EMPTY for i in range(48 if n == 10 else 1)]
        with Pool(min(12, os.cpu_count() or 1)) as pool: res = pool.map(job, jobs, 1)
    new = {}
    for n, m, found, Z in res:
        G, Z0 = new.setdefault((n, m), (set(), {})); G.update(found); padd(Z0, Z)
    old = {}
    for line in open(os.path.join(HERE, '..', 'blocks.txt')):
        t = line.split()
        if t and t[0] == 'class':
            M = tuple(map(int, t[4].split(','))); G = set()
            old[t[1], int(t[2]), int(t[3])] = G, {tuple(map(int, y.split(':')[0].split(','))): Q(y.split(':')[1]) for y in t[5].split(';')}, M
        elif t and t[0] != '#': G.update((g, M) for g in t)
    ok = set(old) == set(CLASSES)
    for name, n, m in CLASSES:
        G, Z, M = old[name, n, m]; same = new[n, m] == (G, Z) and at_one(Z) == len(G); ok &= same
        print('%-6s n=%2d m=%2d  %5d graphs  %s' % (name, n, m, len(new[n, m][0]), 'equal to blocks.txt' if same else 'DIFFERENT FROM blocks.txt'))
    for n, m in EMPTY:
        ok &= not new[n, m][0]; print('       n=%2d m=%2d  %5d graphs' % (n, m, len(new[n, m][0])))
    print('all tests passed' if ok else 'A TEST FAILED'); sys.exit(not ok)
