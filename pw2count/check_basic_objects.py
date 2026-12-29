"""Appendix C, paragraph "Basic objects": Table 5 and Table 6.

The program generates all connected graphs with at most N vertices, without a root and with a root, up to isomorphism,
and it finds among them the caterpillars (J), the apex caterpillars (T), the abstract stems (W), the locks (H), the rooted
caterpillars (R, and R1, R2 if the longest path from the root has length at least 1, 2), the rooted double caterpillars (Z)
and the strong ones (Z*). For every number of vertices and of edges, it compares the numbers of labeled objects and of
isomorphism classes with the coefficients of the series of the two tables.

The locks, the rooted caterpillars, and the rooted double caterpillars are found with their definitions (or, for the double
caterpillars, the observation that characterizes them) by excluded rooted minors. This also tests the functions
implant_type and has_extreme_minor, which other programs use for these objects.

usage:  python3 check_basic_objects.py        (N = 7, and N = 8 for abstract stems; a few seconds)
"""
from collections import Counter, defaultdict
from math import factorial
from multiprocessing import Pool

import series
from canonical import canonical_form, next_level
from classification import DOUBLE_CATERPILLAR, LOCK, ROOTED_CATERPILLAR, implant_type
from decomposition import has_extreme_minor, is_apex_caterpillar, is_caterpillar, is_stem
from generation import abstract_stems, reached
from graphs import contract_edge, delete_edge, edges, from_masks, graph, is_connected, number_of_edges, to_masks

N = 7

# the 1-graphs of the definitions; the root is the vertex 0
PATTERNS = {
    'path': graph([(0, 1), (1, 2)]),                                              # a path of length two from the root
    'two paths': graph([(0, 1), (1, 2), (0, 3), (3, 4)]),                         # two such paths
    'triangle': graph([(0, 1), (1, 2), (2, 0)]),                                  # the three 1-graphs of the definition
    'three paths': graph([(0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6)]),       # of extremes
    'edge and two paths': graph([(0, 1), (1, 2), (2, 3), (1, 4), (4, 5)]),
}


def everything(nb):
    return True


def connected(roots, pool):
    """All connected graphs with at most N vertices (roots = 0), or all connected 1-graphs (roots = 1)."""
    level, result = [(0,)], [(0,)]
    for _ in range(N - 1):
        level = next_level(level, roots, everything, pool)
        result += level
    return result


def smaller(nb):
    """The forms of the connected 1-graphs that are obtained by deleting or contracting one edge of a 1-graph."""
    G, result = from_masks(nb), set()
    for u, v in edges(G):                                       # u < v, so the root remains the vertex 0
        for H in (delete_edge(G, u, v), contract_edge(G, u, v)):
            if is_connected(H):
                result.add(canonical_form(to_masks(H, sorted(H)), 1)[0])
    return canonical_form(nb, 1)[0], result


def rooted_minors(one_graphs, pool):
    """For the form of each connected 1-graph, the set of the names of the patterns that it contains as rooted minors.

    As the patterns are connected, a connected 1-graph contains a pattern if and only if it is this pattern, or if a
    connected 1-graph obtained from it by deleting or contracting one edge contains it."""
    contained = {}
    name = {canonical_form(to_masks(P, sorted(P)), 1)[0]: text for text, P in PATTERNS.items()}
    ordered = sorted(one_graphs, key=lambda nb: sum(bin(M).count('1') for M in nb))        # by the number of edges
    for form, minors in pool.imap(smaller, ordered, chunksize=50):
        contained[form] = {name[form]} if form in name else set()
        contained[form] = contained[form].union(*(contained[H] for H in minors))
    return contained


def height(nb):
    """The length of the longest path that starts at the root, in a tree."""
    distance, sphere = 0, 1
    while True:
        larger = sphere
        for v, M in enumerate(nb):
            if sphere >> v & 1:
                larger |= M
        if larger == sphere:
            return distance
        distance, sphere = distance + 1, larger


def classes(nb, minors):
    """The names of the classes of 1-graphs that contain the connected 1-graph nb."""
    G, V = from_masks(nb), set(range(len(nb)))
    result = set()
    if not minors & {'path', 'triangle'}:
        result.add('H')
    if not minors & {'two paths', 'triangle'}:
        result.add('R')
        result.update(name for r, name in ((1, 'R1'), (2, 'R2')) if height(nb) >= r)
    if not minors & {'triangle', 'three paths', 'edge and two paths'}:
        result.add('Z')
        if 'R' not in result:
            result.add('Z_star')
    if len(V) >= 2 and is_apex_caterpillar(G, V, 0):
        result.add('T')
    if is_stem(G, V, 0):
        result.add('W')
    # the functions that recognize these 1-graphs in other programs
    kind = implant_type(G, V, 0)
    assert ('H' in result, 'R' in result, 'Z' in result) == (kind == LOCK, kind <= ROOTED_CATERPILLAR, kind <= DOUBLE_CATERPILLAR)
    assert ('Z' in result) == (not has_extreme_minor(G, V, 0))
    return result


if __name__ == '__main__':
    numbers = defaultdict(Counter)                              # (class, labeled, n) -> Counter: number of edges -> number
    with Pool() as pool:
        for nb in connected(0, pool):
            if is_caterpillar(from_masks(nb), set(range(len(nb)))):
                m = number_of_edges(from_masks(nb))
                numbers['J', True, len(nb)][m] += factorial(len(nb)) // canonical_form(nb)[1]
                numbers['J', False, len(nb)][m] += 1
        one_graphs = connected(1, pool)
        minors = rooted_minors(one_graphs, pool)
        stems = dict(abstract_stems(N + 1, pool))
    for nb in one_graphs + stems[N + 1]:
        n, m = len(nb), sum(bin(M).count('1') for M in nb) // 2
        form, a = canonical_form(nb, 1)
        for name in classes(nb, minors[form]) if n <= N else ['W']:
            numbers[name, True, n][m] += factorial(n) // a
            numbers[name, False, n][m] += 1
    print('%d connected graphs with a root and at most %d vertices' % (len(one_graphs), N))
    for labeled in (True, False):
        objects = series.labeled_objects(N + 1) if labeled else series.unlabeled_objects(N + 1)
        print('labeled objects' if labeled else 'isomorphism classes')
        for name in ('H', 'J', 'T', 'W', 'R', 'R1', 'R2', 'Z', 'Z_star'):
            for n in range(1, N + 1 + (name == 'W')):
                assert numbers[name, labeled, n] == objects[name].numbers(n, labeled), (name, labeled, n)
            print('    %-7s with 1, 2, ... vertices: %s' % (name.replace('_star', '*'), ' '.join(
                str(sum(numbers[name, labeled, n].values())) for n in range(1, N + 1 + (name == 'W')))))
    print('OK: all numbers agree with the series, for every number of edges')
