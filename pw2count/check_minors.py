"""Appendix C, paragraph "Bulbs": the graphs H^triangle in the proofs of the five observations of Section 4, and the
example at the end of Section 4.

In each of these proofs, a graph H with the poles p1 and p2 is built from pieces, and the proof uses that the graph
H^triangle, obtained from H by adding a triangle at each pole, contains a given obstruction as a minor. The program
builds the graphs H from the text of the proofs and from the figure with the 2-graphs (T), (D2), ..., (S), and tests
all these statements.

usage:  python3 check_minors.py        (about one second)
"""
import random

from graphs import contract_edge, edges, graph, number_of_edges, pathwidth_at_most
from obstructions import OBSTRUCTIONS


def path(names):
    """The edges of the path through the vertices with the given names, for example path('p1 a q p2')."""
    names = names.split()
    return list(zip(names, names[1:]))


def with_triangles(H):
    """The graph H^triangle, for a list H of edges."""
    return graph(H + [e for p in ('p1', 'p2') for e in ((p, p + 's'), (p, p + 't'), (p + 's', p + 't'))])


def is_spanning_subgraph(T, M):
    """True if there is a bijection from V(T) to V(M) that maps edges of T to edges of M."""
    order, rest = [], set(T)
    while rest:
        v = max(rest, key=lambda u: (sum(w in T[u] for w in order), len(T[u]), str(u)))
        order.append(v)
        rest.remove(v)

    def extend(image):
        if len(image) == len(order):
            return True
        v = order[len(image)]
        earlier = [image[w] for w in T[v] if w in image]
        for z in M:
            if z not in image.values() and len(M[z]) >= len(T[v]) and all(y in M[z] for y in earlier):
                image[v] = z
                if extend(image):
                    return True
                del image[v]
        return False

    return len(T) == len(M) and extend({})


def is_minor(T, G):
    """True if the connected graph T is a minor of the connected graph G. As both graphs are connected, this means that
    T is a spanning subgraph of a graph obtained from G by contracting |V(G)|-|V(T)| edges."""
    level = [(G, {v: frozenset([v]) for v in G})]
    for _ in range(len(G) - len(T)):
        new = {}
        for H, parts in level:                         # parts[v]: the vertices of G that are contracted to v
            for u, v in edges(H):
                merged = {w: P for w, P in parts.items() if w != v}
                merged[u] = parts[u] | parts[v]
                new.setdefault(frozenset(merged.values()), (H, u, v, merged))
        level = [(contract_edge(H, u, v), merged) for H, u, v, merged in new.values()]
    return any(number_of_edges(H) >= number_of_edges(T) and is_spanning_subgraph(T, H) for H, parts in level)


def implant_lock():
    """The implant on a vertex x that is not a base is a lock: the types (P), (L), (C), and (U) of the two sides of x."""
    def side(i, t):
        p, other = 'p%d' % i, 'p%d' % (3 - i)
        if t == 'P':
            return path('%s b%d c%d x' % (p, i, i))
        third = {'L': 'l%d' % i, 'C': 'z', 'U': other}[t]                  # the other endpoint of an edge at a_i
        return path('%s a%d x' % (p, i)) + [('a%d' % i, third)]

    table = {'PP': '13-3-4', 'PL': '13-3-3', 'LL': '13-3-2', 'PC': '12-3-1', 'PU': '12-3-1', 'LC': '12-3-1',
             'LU': '12-3-1', 'CC': '8-3-1', 'CU': '8-2-4'}
    for types, code in table.items():
        for t1, t2 in dict.fromkeys((types, types[::-1])):
            down = path('p1 z p2') if 'C' in types else path('p1 p2')
            yield '(%s), (%s)' % (t1, t2), side(1, t1) + side(2, t2) + path('x c d') + down, code


def implant_caterpillar():
    """The implant on a vertex that is not a colliding base is a rooted caterpillar."""
    implant = path("q c d") + path("q c' d'")
    yield '(D2)', path('p1 q y x p2') + implant + path('p1 p2'), '13-3-6'
    yield '(DL)', path('p1 q x p2') + path('x l') + implant + path('p1 p2'), '13-3-5'
    yield '(DC)', path('p1 q x p2') + path('x z') + implant + path('p1 z p2'), '12-3-1'
    yield '(U)', path('p1 q x p2') + path('x p1') + implant + path('p1 p2'), '12-3-1'


# the 2-graphs of the figure of the 2-graphs used in the proofs
FIGURE = {
    'T': path('p1 a q p2') + path('p1 q'),
    'D2': path('p1 q y x p2') + path('q c d'),
    'DL': path('p1 q x p2') + path('q c d') + path('x l'),
    'DC': path('p1 q x p2') + path('q c d'),
    'TT': path('p1 a q b p2') + path('p1 q p2'),
    'TD': path('p1 a q r p2') + path('p1 q') + path("r c' d'"),
    'Y': path('p1 q p2') + path('q c d') + path("q c' d'"),
    'C': path('p1 d p2') + path('p1 p2'),
    'S': path('p1 s p2') + path('s g h'),
}


def glued(up, down, edge=()):
    """The union of two 2-graphs of the figure, glued at their poles, and possibly of an edge between a vertex of the
    first one and a vertex of the second one."""
    def rename(name, side):
        return name if name in ('p1', 'p2') else name + side
    H = [(rename(u, '-up'), rename(v, '-up')) for u, v in FIGURE[up]]
    H += [(rename(u, '-down'), rename(v, '-down')) for u, v in FIGURE[down]]
    return H + ([(edge[0] + '-up', edge[1] + '-down')] if edge else [])


def doors_at_a_pole():
    """Pencils and strong doors on both B-paths at the same pole."""
    for up, down, code in (('T', 'T', '8-3-1'), ('T', 'D2', '11-2-2'), ('T', 'DL', '11-2-1'),
                           ('D2', 'D2', '15-1-3'), ('D2', 'DL', '15-1-2'), ('DL', 'DL', '15-1-1')):
        yield '(%s), (%s)' % (up, down), glued(up, down), code
    for down, end, code in (('T', 'q', '8-3-1'), ('D2', 'q', '14-2-5'), ('DL', 'q', '14-2-4'), ('DC', 'x', '11-2-1')):
        yield '(DC), (%s) and the edge from x to %s' % (down, end), glued('DC', down, ('x', end)), code


def doors_at_both_poles():
    """Pencils and strong doors on the up-path at both poles."""
    for down, codes in (('C', ('6-4-1', '8-3-1', '12-4-1')), ('S', ('8-3-1', '11-2-1', '14-3-2'))):
        for up, code in zip(('TT', 'TD', 'Y'), codes):
            yield '(%s), (%s)' % (up, down), glued(up, down), code


def three_bulb_implants():
    """The implants of a 3-bulb are rooted caterpillars."""
    yield '(Y), (C)', glued('Y', 'C'), '12-4-1'


def test_of_the_method(trials=200):
    """A graph has pathwidth at most two if and only if no obstruction is a minor of it. The program compares the two
    sides of this statement on random connected graphs with nine vertices."""
    random.seed(1)
    number = 0
    for _ in range(trials):
        G = graph([(v, random.randrange(v)) for v in range(1, 9)])                    # a random tree
        for _ in range(random.randint(1, 5)):
            u, v = random.sample(range(9), 2)
            G[u].add(v)
            G[v].add(u)
        found = any(is_minor(T, G) for T in OBSTRUCTIONS.values() if len(T) <= len(G))
        assert found == (not pathwidth_at_most(G, 2))
        number += found
    print('test of the method on %d random graphs, %d of them with an obstruction as a minor: OK' % (trials, number))


if __name__ == '__main__':
    test_of_the_method()
    number = 0
    for observation in (implant_lock, implant_caterpillar, doors_at_a_pole, doors_at_both_poles, three_bulb_implants):
        print(observation.__doc__)
        for name, H, code in observation():
            G = with_triangles(H)
            assert is_minor(OBSTRUCTIONS[code], G), (observation.__name__, name)
            assert not pathwidth_at_most(G, 2)
            number += 1
            print('    %-36s H^triangle has %2d vertices and %2d edges and contains %s'
                  % (name, len(G), number_of_edges(G), code))
    print('all %d statements hold' % number)

    # the example at the end of Section 4
    B = path("p1 u p2") + path("u c d") + path("u c' d'") + path("p1 d1 d2 p2") + path("d2 g h")
    assert pathwidth_at_most(graph(B), 2) and pathwidth_at_most(with_triangles(B), 3)
    assert not pathwidth_at_most(with_triangles(B), 2)
    print('Example at the end of Section 4: the graph obtained from B by adding a triangle at each pole has pathwidth three')
    print('OK')
