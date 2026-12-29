"""Canonical forms of small graphs with roots, and the generation of all graphs of a class one vertex at a time.

Here a graph is a tuple of integers: bit j of nb[i] is 1 if and only if the vertices i and j are adjacent.
"""
from math import factorial


def _refine(nb, cells):
    """Divides the cells (tuples of vertices) until any two vertices of a cell have, for every cell, the same number
    of neighbors in it. The order of the new cells respects isomorphisms."""
    changed = True
    while changed:
        changed = False
        for splitter in [sum(1 << v for v in cell) for cell in cells]:
            new = []
            for cell in cells:
                if len(cell) == 1:
                    new.append(cell)
                    continue
                parts = {}
                for v in cell:
                    parts.setdefault(bin(nb[v] & splitter).count('1'), []).append(v)
                if len(parts) > 1:
                    changed = True
                new += [tuple(parts[k]) for k in sorted(parts)]
            cells = new
    return cells


def _twins(nb, cell):
    """The classes of twins in the cell: vertices that can be exchanged without changing the graph."""
    classes = {}
    for v in cell:
        classes.setdefault(nb[v], []).append(v)
    if len(classes) == len(cell):
        classes = {}
        for v in cell:
            classes.setdefault(nb[v] | 1 << v, []).append(v)
    return list(classes.values())


def canonical_form(nb, roots=0):
    """A pair (form, a). Two graphs have the same form if and only if there is an isomorphism between them that fixes
    each of the vertices 0, ..., roots-1; a is the number of automorphisms of the graph that fix these vertices."""
    n = len(nb)

    def search(cells):
        cells = _refine(nb, cells)
        factor = 1
        for i, cell in enumerate(cells):
            if len(cell) > 1:
                classes = _twins(nb, cell)
                if len(classes) == 1:                  # all orders of these vertices give the same matrix
                    factor *= factorial(len(cell))
                    continue
                best, number = -1, 0
                for twins in classes:                  # the choice of v among its twins makes no difference
                    v = twins[0]
                    code, a = search(cells[:i] + [(v,), tuple(w for w in cell if w != v)] + cells[i + 1:])
                    if code > best:
                        best, number = code, 0
                    if code == best:
                        number += a * len(twins)
                return best, number
        order = [v for cell in cells for v in cell]
        code = 0
        for i, v in enumerate(order):
            for w in order[:i]:
                code = code << 1 | (nb[v] >> w & 1)
        return code, factor

    others = {}
    for v in range(roots, n):
        others.setdefault(bin(nb[v]).count('1'), []).append(v)
    form, a = search([(v,) for v in range(roots)] + [tuple(others[d]) for d in sorted(others)])
    return (n, form), a


def with_new_vertex(nb, S):
    """The graph with a new vertex that is adjacent to the vertices of S (a set, given as an integer)."""
    n = len(nb)
    return tuple(N | (S >> v & 1) << n for v, N in enumerate(nb)) + (S,)


def extensions(nb, belongs):
    """All graphs of a class that are obtained from nb by adding a vertex adjacent to a non-empty set S of vertices.

    belongs(nb) tells if a graph is in the class. The class contains every graph obtained from one of its members by
    deleting edges at the last vertex; so S is tested only if every set obtained from S by removing one of its elements
    was successful (or is empty)."""
    n = len(nb)
    level = [1 << v for v in range(n) if belongs(with_new_vertex(nb, 1 << v))]
    successful = set(level)
    while level:
        for S in level:
            yield with_new_vertex(nb, S)
        level = [S | 1 << v for S in level for v in range(S.bit_length(), n) if 1 << v in successful]
        level = [S for S in level if all(S ^ 1 << v in successful for v in range(n) if S >> v & 1)
                 and belongs(with_new_vertex(nb, S))]
        successful.update(level)


def _extensions_up_to_isomorphism(arguments):
    graphs, roots, belongs = arguments
    return {canonical_form(H, roots)[0]: H for G in graphs for H in extensions(G, belongs)}


def next_level(graphs, roots, belongs, pool):
    """One graph from each isomorphism class of the extensions of the given graphs (isomorphisms fix the roots)."""
    chunks = [(graphs[i:i + 50], roots, belongs) for i in range(0, len(graphs), 50)]
    result = {}
    for part in pool.imap_unordered(_extensions_up_to_isomorphism, chunks):
        for form, H in part.items():
            result.setdefault(form, H)
    return [result[form] for form in sorted(result)]


if __name__ == '__main__':
    import itertools
    import random
    # comparison with all permutations of the vertices, for random graphs with six vertices and 0, 1, or 2 roots
    random.seed(1)
    seen = {}
    for trial in range(300):
        roots = trial % 3
        pairs = [e for e in itertools.combinations(range(6), 2) if random.random() < random.choice([0.2, 0.5])]
        codes = []
        for p in itertools.permutations(range(roots, 6)):
            p = tuple(range(roots)) + p
            nb = [0] * 6
            for u, v in pairs:
                nb[p[u]] |= 1 << p[v]
                nb[p[v]] |= 1 << p[u]
            codes.append(tuple(nb))
        form, a = canonical_form(codes[0], roots)
        assert a == codes.count(codes[0])
        for nb in random.sample(codes, 20):
            assert canonical_form(nb, roots) == (form, a)
        assert seen.setdefault((roots, form), max(codes)) == max(codes)
    print('OK: canonical forms')
