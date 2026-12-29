"""Appendix C, paragraph "Gluing", first part: the lemma on gluing ends, bulbs, and stems (Subsection 3.4).

The program builds random graphs by gluing abstract bulbs, abstract stems, and abstract ends that satisfy the conditions of
the lemma. It checks that each graph has pathwidth at most two, and that its bulbs, its stems at the internal poles, and its
ends are exactly the given ones.

The pieces are taken from lists with one piece from each isomorphism class (isomorphisms fix the roots): the abstract bulbs
with at most five non-pole vertices, the abstract stems with at most six vertices, and the abstract ends with at most eight
vertices. The program takes at random the type of an end (a caterpillar, another tree, or a graph with a cycle), then the
number of vertices of the piece, and then a piece with this number of vertices.

usage:  python3 check_gluing.py [number [seed]]        (default: 2977 random graphs, as in the paper; about two seconds)

A random graph with more than 22 vertices is not used.
"""
import random
import sys
from collections import Counter
from multiprocessing import Pool

from check_small_graphs import poles
from decomposition import F, bulbs, extension, is_apex_caterpillar, is_caterpillar, members
from generation import abstract_bulbs, abstract_stems, connected_graphs
from graphs import from_masks, number_of_edges, pathwidth_at_most

TYPES = 'a caterpillar', 'another tree', 'a graph with a cycle'


class Union:
    """The union of graphs that are glued at the vertices 0, ..., k (the poles)."""

    def __init__(self, k):
        self.G = {p: set() for p in range(k + 1)}

    def add(self, H, *roots):
        """Adds a copy of H. The vertices 0, 1, ... of H become the given roots. Returns the vertex set of the copy."""
        name = dict(enumerate(roots))
        for v in H:
            if v not in name:
                name[v] = len(self.G)
                self.G[name[v]] = set()
        for v in H:
            self.G[name[v]] |= {name[w] for w in H[v]}
        return set(name.values())


def type_of_end(nb):
    """None if the connected 1-graph (E,p) with the root p = 0 is not an abstract end, and otherwise one of TYPES.

    The program glues a triangle with the vertices p, q, v and a second triangle at q to E. The 1-graph (E,p) is an
    abstract end if the first triangle, with the poles p and q, is the block of a bulb of this graph G and p is a pole of no
    other bulb of G: then (E,p) is the end of G at p. By the lemma, every abstract end has this property."""
    E, union = from_masks(nb), Union(1)
    triangle = {i: {0, 1, 2} - {i} for i in range(3)}
    union.add(E, 0)
    union.add(triangle, 0, 1)
    union.add(triangle, 1)
    G = union.G
    if not pathwidth_at_most(G, 2):
        return None
    B = bulbs(G)
    if poles(B)[0] != 1 or not any({p1, p2} == {0, 1} for Z, p1, p2 in B):
        return None
    if number_of_edges(E) >= len(E):
        return TYPES[2]
    return TYPES[0] if is_caterpillar(E, set(E)) else TYPES[1]


def random_graph(k):
    """The union of random pieces as in the lemma, with k bulbs: the graph, the vertex sets of the pieces, and the types of
    the two ends."""
    def piece(table):
        return random.choice(table[random.choice(sorted(table))])

    union, given_bulbs, given_stems, given_ends, bridge, types = Union(k), {}, {}, {}, [], []
    for i in range(k):
        B = piece(LISTS['bulbs'])
        given_bulbs[i, i + 1] = union.add(B, i, i + 1)
        bridge.append(len(B) == 2)
    for i in range(1, k):
        given_stems[i] = union.add(piece(LISTS['stems']), i)
    for i, next_to_a_bridge in ((0, bridge[0]), (k, bridge[-1])):
        types.append(random.choice(TYPES[1:] if next_to_a_bridge else TYPES))
        given_ends[i] = union.add(piece(LISTS[types[-1]]), i)
    return union.G, given_bulbs, given_stems, given_ends, types


def check(G, given_bulbs, given_stems, given_ends):
    """The statements of the lemma."""
    assert pathwidth_at_most(G, 2), 'the pathwidth is not at most two'
    B = bulbs(G)
    assert {(p1, p2): extension(G, Z, p1, p2) for Z, p1, p2 in B} == given_bulbs, 'the bulbs are not the given ones'
    for i, stem in given_stems.items():
        assert {i}.union(*(M for M in members(G, i) if is_apex_caterpillar(G, M, i))) == stem, 'stems'
    for i, end in given_ends.items():
        Z = next(Z for Z, p1, p2 in B if i in (p1, p2))
        assert F(G, Z, i) == end, 'ends'


def run(task):
    """Checks the given number of random graphs. Returns the numbers of the types of the ends."""
    number, seed = task
    random.seed(seed)
    types = Counter()
    while number:
        G, *given, new = random_graph(random.choice([1, 2, 3]))
        if len(G) <= 22:
            check(G, *given)
            types.update(new)
            number -= 1
    return types


def use(lists):
    global LISTS
    LISTS = lists


if __name__ == '__main__':
    number = int(sys.argv[1]) if len(sys.argv) > 1 else 2977
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    lists = {name: {} for name in ('bulbs', 'stems') + TYPES}                # name -> number of vertices -> list of pieces
    with Pool() as pool:
        for name, generator, N in (('bulbs', abstract_bulbs, 5), ('stems', abstract_stems, 6)):
            for n, level in generator(N, pool):
                for nb in level:
                    lists[name].setdefault(len(nb), []).append(from_masks(nb))
        for n, level in connected_graphs(8, pool, roots=1):
            for nb, name in zip(level, pool.map(type_of_end, level, chunksize=50)):
                if name:
                    lists[name].setdefault(n, []).append(from_masks(nb))
    for name, table in lists.items():
        print('abstract %-34s %5d isomorphism classes, with %d to %d vertices' % (
            (name if name in ('bulbs', 'stems') else 'ends, ' + name) + ':', sum(map(len, table.values())), min(table), max(table)))
    parts = [min(200, number - k) for k in range(0, number, 200)]
    with Pool(initializer=use, initargs=(lists,)) as pool:
        types = sum(pool.imap_unordered(run, [(n, seed * 1000003 + k) for k, n in enumerate(parts)]), Counter())
    print('the %d ends of the random graphs: %s' % (2 * number, ', '.join('%d times %s' % (types[t], t) for t in TYPES)))
    print('OK: %d random graphs, each with pathwidth at most two and with exactly the given bulbs, stems, and ends' % number)
