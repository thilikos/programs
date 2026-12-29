"""Appendix C, paragraph "Obstructions".

1. Each of the 110 graphs of Figure 3 has pathwidth three, every graph obtained from it by deleting or contracting one
   edge has pathwidth at most two, and its number of vertices and its cyclomatic number agree with its code.
2. The ten graphs of the proof of Lemma 11 (a triangle with one of three rooted graphs glued at each vertex) and the
   twenty graphs of the proof of Lemma 13 (three of four rooted graphs glued at their roots) are obstructions.

usage:  python3 check_obstructions.py        (about one second)
"""
import itertools
from graphs import contract_edge, delete_edge, edges, graph, is_connected, isomorphic, number_of_edges, pathwidth_at_most
from obstructions import OBSTRUCTIONS, obstruction_code


def check_minimality():
    for code, G in OBSTRUCTIONS.items():
        vertices, cyclomatic, _ = map(int, code.split('-'))
        assert is_connected(G) and len(G) == vertices and number_of_edges(G) - len(G) + 1 == cyclomatic, code
        assert pathwidth_at_most(G, 3) and not pathwidth_at_most(G, 2), code
        for u, v in edges(G):
            assert pathwidth_at_most(delete_edge(G, u, v), 2) and pathwidth_at_most(contract_edge(G, u, v), 2), code
    for G, H in itertools.combinations(OBSTRUCTIONS.values(), 2):
        assert len(G) != len(H) or not isomorphic(G, H)
    print('%d pairwise non-isomorphic graphs of pathwidth three; every graph obtained by deleting or contracting an edge'
          ' has pathwidth at most two' % len(OBSTRUCTIONS))


def legs(center, names):
    """The edges of paths of length two that start at the vertex center."""
    return [e for a in names for e in ((center, a + '1'), (a + '1', a + '2'))]


# rooted graphs, as lists of edges; the root is 'root'
AT_A_TRIANGLE = {
    'triangle': [('root', 'u'), ('u', 'v'), ('v', 'root')],
    'spider with center at the root': legs('root', 'abc'),
    'spider with a leg that ends at the root': [('root', 'c')] + legs('c', 'ab'),
}
AT_ONE_VERTEX = {
    'triangle joined to the root by an edge': [('root', 'u'), ('u', 'v'), ('v', 'w'), ('w', 'u')],
    'root adjacent to the center of the spider': [('root', 'c')] + legs('c', 'abd'),
    'root adjacent to the middle vertex of a leg': [('root', 'a1')] + legs('c', 'abd'),
    'root adjacent to the last vertex of a leg': [('root', 'a2')] + legs('c', 'abd'),
}


def glued(parts, roots, more_edges=()):
    """The union of the edges more_edges and of disjoint copies of the parts, with the given vertices as roots."""
    result = list(more_edges)
    for i, (part, root) in enumerate(zip(parts, roots)):
        result += [tuple(root if v == 'root' else (i, v) for v in e) for e in part]
    return graph(result)


def check_gluings():
    triangle = [('x', 'y'), ('y', 'z'), ('z', 'x')]
    for table, roots, more, text in ((AT_A_TRIANGLE, 'xyz', triangle, 'Lemma 11: gluings at a triangle'),
                                     (AT_ONE_VERTEX, 'xxx', (), 'Lemma 13: gluings at one vertex')):
        codes = [obstruction_code(glued(parts, roots, more))
                 for parts in itertools.combinations_with_replacement(table.values(), 3)]
        assert None not in codes and len(set(codes)) == len(codes)
        print('%s: %d different obstructions: %s' % (text, len(codes), ', '.join(codes)))


if __name__ == '__main__':
    check_minimality()
    check_gluings()
    print('OK')
