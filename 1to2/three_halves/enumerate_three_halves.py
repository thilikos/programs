#!/usr/bin/env python3
"""The 227 minor-minimal graphs of density greater than 3/2 (Section 5.3 of the paper).

usage:  python3 enumerate_three_halves.py [--output FILE]

The program finds all graphs F, up to isomorphism, such that F has density greater than 3/2 and every proper minor of F with at
least one vertex has density at most 3/2.  By the paper, such a graph F has n = 5, 7, 9, 11, or 13 vertices and floor(3n/2)+1
edges.  The program generates all connected graphs with these numbers of vertices and edges and with minimum degree at least two.
It removes graphs in two steps:

1. filter_graph6.c keeps the graphs in which every edge lies in a triangle and every proper induced subgraph has density at most
   3/2.  Every graph F has these properties.
2. has_dense_proper_minor tests all proper minors of each remaining graph: it deletes vertices and contracts edges repeatedly.

The program does not use the blocks of the graphs, so it is independent of class_obstructions.py.  The result is compared with the
file three_halves.g6 (graph6 format, one graph per line).  Needs Python 3.10, a C compiler, and geng and labelg (nauty)."""
import argparse, os, subprocess, sys, tempfile
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
PARTS = {5: 1, 7: 1, 9: 1, 11: 4, 13: 96}           # number of vertices: number of parts of the search

def decode(record):
    """graph6 -> (number of vertices, tuple of the neighborhoods as bit masks)"""
    n = ord(record[0]) - 63; adjacent = [0] * n; k = 0
    for j in range(1, n):
        for i in range(j):
            if (ord(record[1 + k // 6]) - 63) >> (5 - k % 6) & 1: adjacent[i] |= 1 << j; adjacent[j] |= 1 << i
            k += 1
    return n, tuple(adjacent)

def encode(adjacent):
    n = len(adjacent); bits = [adjacent[i] >> j & 1 for j in range(1, n) for i in range(j)]; bits += [0] * (-len(bits) % 6)
    return chr(n + 63) + ''.join(chr(63 + int(''.join(map(str, bits[i:i + 6])), 2)) for i in range(0, len(bits), 6))

def canonical(records):
    """the set of the canonical forms of some graphs with the same number of vertices"""
    if not records: return set()
    out = subprocess.run(['labelg', '-q', '-g'], input='\n'.join(records) + '\n', capture_output=True, text=True, check=True).stdout.split()
    assert len(out) == len(records), 'labelg returned a wrong number of graphs'
    return set(out)

def delete_vertex(adjacent, v):
    low = (1 << v) - 1
    return tuple((x & low) | (x >> v + 1 << v) for u, x in enumerate(adjacent) if u != v)

def contract_edge(adjacent, u, v):
    """the edge uv becomes the vertex u"""
    new = list(adjacent); new[u] = (adjacent[u] | adjacent[v]) & ~(1 << u | 1 << v)
    for w in range(len(new)):
        if w not in (u, v) and new[u] >> w & 1: new[w] |= 1 << u
    return delete_vertex(new, v)

def has_dense_proper_minor(record):
    """Is there a proper minor of density greater than 3/2?  It is sufficient to test the graphs that are obtained by deleting
    vertices and contracting edges, if the deletion of one edge gives density at most 3/2.  This holds here, because a graph with n
    vertices and floor(3n/2) edges has density at most 3/2."""
    n = decode(record)[0]; level = {record}
    for k in range(n, 1, -1):
        smaller = set()
        for x in level:
            _, adjacent = decode(x)
            if k < n and sum(y.bit_count() for y in adjacent) > 3 * k: return True          # 2m > 3k
            for u in range(k):
                smaller.add(encode(delete_vertex(adjacent, u)))
                for v in range(u + 1, k):
                    if adjacent[u] >> v & 1: smaller.add(encode(contract_edge(adjacent, u, v)))
        level = canonical(sorted(smaller))
    return False

def search(job):
    """one part of the graphs with n vertices: (n, number of graphs after step 1, graphs after step 2)"""
    program, n, part = job; m = 3 * n // 2 + 1
    geng = subprocess.Popen(['geng', '-cq', '-d2', str(n), '%d:%d' % (m, m), '%d/%d' % (part, PARTS[n])], stdout=subprocess.PIPE)
    out = subprocess.run([program], stdin=geng.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, check=True).stdout.split()
    geng.stdout.close()
    if geng.wait() != 0: raise RuntimeError('geng failed')
    return n, len(out), [x for x in out if not has_dense_proper_minor(x)]

def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter, description=__doc__)
    ap.add_argument('--output', help='write the graphs to this file (graph6)'); o = ap.parse_args()
    with tempfile.TemporaryDirectory() as d:
        program = os.path.join(d, 'filter_graph6')
        subprocess.run(['cc', '-O3', '-std=c11', os.path.join(HERE, 'filter_graph6.c'), '-o', program], check=True)
        jobs = [(program, n, part) for n in sorted(PARTS, reverse=True) for part in range(PARTS[n])]
        with Pool(min(12, os.cpu_count() or 1)) as pool: results = pool.map(search, jobs, 1)
    found = {}
    for n in sorted(PARTS):
        found[n] = canonical(sorted(x for k, _, L in results if k == n for x in L))
        print('%2d vertices, %2d edges: %5d graphs after step 1, %3d graphs after step 2' % (n, 3 * n // 2 + 1, sum(c for k, c, _ in results if k == n), len(found[n])))
    print('total: %d graphs' % sum(map(len, found.values())))
    known = open(os.path.join(HERE, 'three_halves.g6')).read().split(); same = True
    for n in PARTS: same &= canonical([x for x in known if ord(x[0]) - 63 == n]) == found[n]
    print('the result is equal to three_halves.g6' if same and len(known) == sum(map(len, found.values())) else 'THE RESULT IS DIFFERENT FROM three_halves.g6')
    if o.output:
        with open(o.output, 'w') as f: f.writelines(x + '\n' for n in sorted(found) for x in sorted(found[n]))
    sys.exit(not same)

if __name__ == '__main__': main()
