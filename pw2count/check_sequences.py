"""Appendix C, paragraph "Gluing", second part: the 2-graphs of the classes with k bulbs (Subsection 6.1).

The program takes all sequences (T_1, B_1, T_2, ..., B_k, T_{k+1}), k >= 1, of isomorphism classes of abstract stems and
abstract bulbs with at most N vertices in total, and it glues the pieces of each sequence into a 2-graph
(G, p_1, p_{k+1}). It checks the following statements.

  1. Each of these 2-graphs has exactly one decomposition into such a sequence (the program searches all of them).
  2. The construction in the proof of the lemma that gives the generating functions W^(k+1) B^k gives back the pieces.
  3. For all k, n, and m, the number of labeled 2-graphs with n vertices and m edges, and the number of their isomorphism
     classes, are the coefficients of W(x,y)^(k+1) B(x,y)^k and of W_u(x,y)^(k+1) B_u(x,y)^k.
  4. A 2-graph with n vertices has at most 2n-3 edges.

usage:  python3 check_sequences.py [N]        (default: N = 9, a few seconds)
"""
import itertools
import sys
import time
from collections import Counter, defaultdict
from functools import lru_cache
from math import factorial
from multiprocessing import Pool

import series
from canonical import canonical_form
from decomposition import extension, members
from generation import abstract_bulbs, abstract_stems, is_abstract_bulb, is_abstract_stem
from graphs import blocks, components, number_of_edges, to_masks

is_abstract_bulb, is_abstract_stem = lru_cache(None)(is_abstract_bulb), lru_cache(None)(is_abstract_stem)


def glue(sequence):
    """The 2-graph G glued from the sequence (T_1, B_1, ..., B_k, T_{k+1}), the list of the poles, and the list of the
    vertex sets of the pieces. The pole p_1 is the vertex 0, and the pole p_{k+1} is the vertex 1."""
    k = len(sequence) // 2
    poles = [0, *range(2, k + 1), 1]
    G = {p: set() for p in poles}
    parts = []
    for j, piece in enumerate(sequence):
        i, is_bulb = divmod(j, 2)
        roots = poles[i:i + 2] if is_bulb else [poles[i]]
        name = roots + list(range(len(G), len(G) + len(piece) - len(roots)))
        for v, N in zip(name, piece):
            G.setdefault(v, set()).update(name[w] for w in range(len(piece)) if N >> w & 1)
        parts.append(set(name))
    return G, poles, parts


def decompositions(G, a, b):
    """All decompositions of the 2-graph (G, a, b), each given by the list of its poles and by the list of the vertex
    sets of its pieces.

    Every internal pole of a decomposition separates a from b in G; so the program tries all sets of vertices with this
    property. A connected component of G minus the poles is adjacent to one pole or to two consecutive poles. In the
    second case, it is in the bulb between these poles. In the first case, the program tries the stem at this pole and
    each bulb at this pole."""
    side = {}                                           # v -> the component of G-v that contains a
    for v in set(G) - {a, b}:
        K = next(K for K in components(G, set(G) - {v}) if a in K)
        if b not in K:
            side[v] = K
    separating = sorted(side, key=lambda v: sum(w in side[v] for w in side))            # in the order from a to b
    result = []
    for r in range(len(separating) + 1):
        for inner in itertools.combinations(separating, r):
            poles = [a, *inner, b]
            last = 2 * len(poles) - 2                   # the pieces have the numbers 0 (T_1), 1 (B_1), ..., last
            K, options = components(G, set(G) - set(poles)), []
            for component in K:
                at = [i for i, p in enumerate(poles) if G[p] & component]
                if len(at) == 1:
                    options.append([j for j in (2 * at[0], 2 * at[0] - 1, 2 * at[0] + 1) if 0 <= j <= last])
                else:
                    assert len(at) == 2 and at[1] == at[0] + 1
                    options.append([2 * at[0] + 1])
            for choice in itertools.product(*options):
                rest = [[] for _ in range(last + 1)]
                for component, j in zip(K, choice):
                    rest[j] += sorted(component)
                if all(is_abstract_bulb(to_masks(G, poles[j // 2:j // 2 + 2] + rest[j])) if j % 2
                       else is_abstract_stem(to_masks(G, [poles[j // 2]] + rest[j])) for j in range(last, -1, -1)):
                    result.append((poles, [set(poles[j // 2:j // 2 + 1 + j % 2] + rest[j]) for j in range(last + 1)]))
    return result


def reconstruction(G, a, b):
    """The poles and the pieces, by the construction in the proof: the bulbs are the extensions of the blocks of G that
    contain an edge of an (a,b)-path, and the stem at a pole is the union of the members at this pole that contain no
    other vertex of the neighboring blocks."""
    previous, queue = {a: None}, [a]
    for v in queue:
        for w in G[v]:
            if w not in previous:
                previous[w] = v
                queue.append(w)
    path = [b]
    while path[-1] != a:
        path.append(previous[path[-1]])
    path.reverse()
    all_blocks, Z = blocks(G), []
    for e in zip(path, path[1:]):
        block = next(Y for Y in all_blocks if set(e) <= Y)
        if not Z or Z[-1] != block:
            Z.append(block)
    poles = [a] + [next(iter(X & Y)) for X, Y in zip(Z, Z[1:])] + [b]
    parts = []
    for i, p in enumerate(poles):
        neighboring = set().union(*Z[max(i - 1, 0):i + 1]) - {p}
        parts.append({p}.union(*(M for M in members(G, p) if not M & neighboring)))
        if i < len(Z):
            parts.append(extension(G, Z[i], p, poles[i + 1]))
    return poles, parts


def check(sequence):
    """Checks one sequence. Returns k, the numbers of vertices and of edges of G, the canonical form of (G, p_1, p_{k+1}),
    and the number of its automorphisms that fix p_1 and p_{k+1}."""
    G, poles, parts = glue(sequence)
    n, m = len(G), number_of_edges(G)
    assert decompositions(G, 0, 1) == [(poles, parts)], ('exactly one decomposition', sequence)
    assert reconstruction(G, 0, 1) == (poles, parts), ('the construction in the proof', sequence)
    assert m == sum(bin(N).count('1') for piece in sequence for N in piece) // 2 <= 2 * n - 3, ('edges', sequence)
    form, a = canonical_form(to_masks(G, sorted(G)), 2)
    return len(sequence) // 2, n, m, form, a


def sequences(N, stems, bulbs):
    """All sequences with at most N vertices in total; stems[s] and bulbs[s] are the lists of the abstract stems with s
    vertices (with the root) and of the abstract bulbs with s non-pole vertices."""
    def extend(sequence, free):                         # free: the number of vertices that can still be used
        if len(sequence) % 2 == 0:                      # the next piece is a stem
            for s in range(1, free + 1):
                for T in stems[s]:
                    if sequence:
                        yield sequence + (T,)
                    yield from extend(sequence + (T,), free - s)
        else:                                           # the next piece is a bulb; at least one vertex is left for a stem
            for s in range(free):
                for B in bulbs[s]:
                    yield from extend(sequence + (B,), free - s)
    yield from extend((), N)


if __name__ == '__main__':
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    start = time.time()
    numbers = defaultdict(Counter)                      # (labeled, k, n) -> Counter: number of edges -> number of 2-graphs
    forms, total = set(), 0
    with Pool() as pool:
        stems, bulbs = dict(abstract_stems(N, pool)), dict(abstract_bulbs(N - 2, pool))
        for k, n, m, form, a in pool.imap_unordered(check, sequences(N, stems, bulbs), chunksize=100):
            numbers[True, k, n][m] += factorial(n) // a
            numbers[False, k, n][m] += 1
            forms.add(form)
            total += 1
    assert len(forms) == total, 'two different sequences give the same 2-graph'
    print('%d sequences, k <= %d; each 2-graph has exactly one decomposition   (%.1f s)'
          % (total, max(k for labeled, k, n in numbers), time.time() - start))
    for labeled in (True, False):
        objects = series.labeled_objects(N) if labeled else series.unlabeled_objects(N)
        B = series.bulbs(N, labeled)
        W = series.Series(objects['W'].c)
        for k in range(1, N):
            f = W ** (k + 1) * B ** k
            for n in range(k + 1, N + 1):
                assert numbers[labeled, k, n] == f.numbers(n, labeled), (labeled, k, n)
        print('%s with 2, ..., %d vertices: %s' % ('labeled 2-graphs' if labeled else 'isomorphism classes of 2-graphs', N, ' '.join(
            str(sum(sum(c.values()) for (l, k, i), c in numbers.items() if (l, i) == (labeled, n))) for n in range(2, N + 1))))
    print('OK: all numbers agree with the generating functions, for all k, all n, and all numbers of edges')
