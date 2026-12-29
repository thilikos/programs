"""Generation of all small graphs, abstract stems, and abstract bulbs, up to isomorphism, one vertex at a time.

A graph is a tuple of integers (see canonical.py). The root of a stem is the vertex 0, and the poles p1 and p2 of a bulb
are the vertices 0 and 1. Isomorphisms fix the roots. The three classes that are generated contain, with every graph,
the graphs obtained from it by deleting edges at the last vertex or by deleting the last vertex, as canonical.py needs.
"""
from canonical import next_level
from pathwidth import masks_pathwidth_at_most


def reached(nb, start, removed=0):
    """The set of the vertices that a path from start reaches in the graph without the vertices of the set removed."""
    result = new = 1 << start
    while new:
        v = new.bit_length() - 1
        new ^= 1 << v
        found = nb[v] & ~result & ~removed
        result |= found
        new |= found
    return result


def _pathwidth_at_most_two(nb):
    return masks_pathwidth_at_most(nb, 2)


def connected_graphs(N, pool, roots=0):
    """For n = 1, ..., N, all connected graphs of pathwidth at most two with n vertices, without a root or with one root.

    Every connected graph with n >= 2 vertices has at least two vertices that are not cut vertices, and one of them is not
    the root; so the graph is obtained from a connected graph with n-1 vertices by adding a vertex."""
    level = [(0,)]
    for n in range(1, N + 1):
        if n > 1:
            level = next_level(level, roots, _pathwidth_at_most_two, pool)
        yield n, level


def is_abstract_stem(nb):
    """True if the graph is connected and the graph without the root is a forest of caterpillars.

    A graph is a forest of caterpillars if and only if it has no cycle and no vertex of it has three neighbors of degree
    at least two."""
    n = len(nb)
    rest = [0] + [N & ~1 for N in nb[1:]]                       # the graph without the edges at the root
    seen, trees = 1, 0
    for v in range(1, n):
        if not seen >> v & 1:
            seen |= reached(rest, v)
            trees += 1
    if sum(bin(N).count('1') for N in rest) != 2 * (n - 1 - trees):
        return False
    inner = sum(1 << v for v in range(1, n) if bin(rest[v]).count('1') >= 2)
    return all(bin(N & inner).count('1') <= 2 for N in rest) and reached(nb, 0) == (1 << n) - 1


def abstract_stems(N, pool):
    """For n = 1, ..., N, all abstract stems with n vertices (the root is one of them)."""
    level = [(0,)]
    for n in range(1, N + 1):
        if n > 1:
            level = next_level(level, 1, is_abstract_stem, pool)
        yield n, level


def with_triangles(nb):
    """The graph obtained from B by adding, for each pole, two adjacent vertices that are adjacent to this pole."""
    n = len(nb)
    a, b, c, d = (1 << n + i for i in range(4))
    return (nb[0] | a | b, nb[1] | c | d) + tuple(nb[2:]) + (1 | b, 1 | a, 2 | d, 2 | c)


def condition_3(nb):
    return masks_pathwidth_at_most(with_triangles(nb), 2)


def conditions_1_and_2(nb):
    n = len(nb)
    everything = (1 << n) - 1
    if reached(nb, 0) != everything or any(reached(nb, 1 - p, 1 << p) != everything ^ 1 << p for p in (0, 1)):
        return False
    if any(not reached(nb, 0, 1 << v) & 2 for v in range(2, n)):
        return False
    if nb[0] & 2:                                               # the edge p1p2 is not a bridge
        return bool(reached((nb[0] ^ 2, nb[1] ^ 1) + tuple(nb[2:]), 0) & 2)
    return True


def is_abstract_bulb(nb):
    """The characterization of abstract bulbs of Subsection 4.2: B is the edge p1p2, or

      (1) B is connected and p1 and p2 are not cut vertices of B,
      (2) p1 and p2 belong to a common 2-connected block of B, and
      (3) the graph obtained from B by adding a triangle at each pole has pathwidth at most two.
    """
    if len(nb) == 2:
        return nb[0] == 2
    return conditions_1_and_2(nb) and condition_3(nb)


def abstract_bulbs(N, pool):
    """For n = 0, ..., N, all abstract bulbs with n non-pole vertices.

    The program generates all 2-graphs that satisfy condition (3) and in which each non-pole vertex is adjacent to a
    pole or to an earlier vertex, and selects the abstract bulbs among them."""
    level = [(0, 0), (2, 1)]
    for n in range(N + 1):
        if n:
            level = next_level(level, 2, condition_3, pool)
        yield n, [nb for nb in level if len(nb) == 2 and nb[0] == 2 or len(nb) > 2 and conditions_1_and_2(nb)]


if __name__ == '__main__':
    import time
    from math import factorial
    from multiprocessing import Pool
    from canonical import canonical_form
    with Pool() as pool:
        for title, generator, N, roots in (('connected graphs of pathwidth at most two', connected_graphs, 9, 0),
                                           ('abstract stems', abstract_stems, 8, 1), ('abstract bulbs', abstract_bulbs, 6, 2)):
            start = time.time()
            print(title)
            for n, graphs in generator(N, pool):
                free = n if roots == 2 else n - roots             # the number of vertices that are not roots
                labeled = sum(factorial(free) // a for form, a in pool.starmap(canonical_form, [(g, roots) for g in graphs]))
                if roots == 1:
                    labeled *= n                                  # the root of a stem has a label
                print('    n = %d: %6d isomorphism classes, %9d labeled   (%.1f s)'
                      % (n, len(graphs), labeled, time.time() - start))
