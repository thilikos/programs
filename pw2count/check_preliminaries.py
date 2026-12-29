"""Appendix C, paragraph "Preliminaries": minors of the subdivided ladders L_r (Section 2 and Appendix A).

  1. The construction in the proof of the lemma on minors of subdivided ladders is tested on random graphs that have a
     path decomposition into triangles and on random graphs of pathwidth at most two.
  2. An exact search computes the smallest r such that the 2-caterpillar of the figure is a minor of L_r. As L_r is a
     subgraph of L_{r+1}, the 2-caterpillar is a minor of L_r if and only if r is at least this number.

The column j of L_r consists of the vertices a_j, s_j, b_j. A model of a graph G in L_r is given by the list of its
columns: the column (x, y, z) means that a_j, s_j, and b_j are in the branch sets Y_x, Y_y, and Y_z.

usage:  python3 check_preliminaries.py [number [seed]]       (default: 3000 random graphs of each type, about one second)
"""
import os
import random
import sys
import time
from itertools import combinations

from graphs import edges, graph, induced, is_connected, number_of_edges


def subdivided_ladder(r):
    return graph([((c, j), ('s', j)) for j in range(r) for c in 'ab']
                 + [((c, j), (c, j + 1)) for j in range(r - 1) for c in 'ab'])


def is_model(G, columns):
    """True if every branch set Y_v, for a vertex v of G, is non-empty and connected, and if every edge uv of G is given by
    an edge between Y_u and Y_v."""
    L = subdivided_ladder(len(columns))
    label = {(c, j): v for j, column in enumerate(columns) for c, v in zip('asb', column)}
    Y = {v: {h for h in L if label[h] == v} for v in G}
    adjacent = {frozenset((label[h], label[k])) for h, k in edges(L)}
    return (all(Y[v] and is_connected(induced(L, Y[v])) for v in G)
            and all(frozenset(e) in adjacent for e in edges(G)))


# The construction in the proof of the lemma

def sets_of_size_three(X):
    """The sets P_1, ..., P_m of the proof, for a path decomposition X_1, ..., X_k of width at most two whose vertices are
    the integers 0, 1, 2, ...; the dummy vertices are the integers -1, -2, -3, ..."""
    R = [set(X[0])]
    for S in X[1:]:
        for v in sorted(R[-1] - S):
            R.append(R[-1] - {v})
        for v in sorted(S - R[-1]):
            R.append(R[-1] | {v})
    dummies = iter(range(-1, -2 * len(R) - 10, -1))
    P = [R[0] | {next(dummies) for _ in range(3 - len(R[0]))}]
    for old, new in zip(R, R[1:]):
        if new < old:
            P.append(P[-1] - old | new | {next(dummies)})
        else:
            P.append(P[-1] - {min(P[-1])} | new)             # min(P[-1]) is a dummy vertex, as the set old has at most two
    assert all(len(S) == 3 and {v for v in S if v >= 0} == T for S, T in zip(P, R))
    assert all(len(S & T) == 2 for S, T in zip(P, P[1:]))
    return P


def columns_of_the_proof(P):
    """The columns 1, ..., m+1 of the model that the proof defines for the sets P_1, ..., P_m."""
    first = P[0] & P[1] if len(P) > 1 else set(sorted(P[0])[1:])
    (p,), (q, w) = P[0] - first, first
    t, u = w, q                                              # a_i is in Y_t and b_i is in Y_u
    columns = [(p, p, q), (w, w, q)]
    for i in range(1, len(P)):
        w, = P[i] - P[i - 1]
        common = P[i] & P[i + 1] if i + 1 < len(P) else {t, u}
        if common == {t, w}:
            u = w
        elif common == {u, w}:
            t = w
        columns.append((t, w, u))
    return columns


def random_triangles(rng):
    """The sets of a path decomposition into triangles: consecutive sets have two common vertices."""
    P = [{0, 1, 2}]
    for v in range(3, rng.randint(3, 25)):
        P.append(set(rng.sample(sorted(P[-1]), 2)) | {v})
    return P


def random_decomposition(rng):
    """A random path decomposition of width at most two."""
    X, n = [{0}], 1
    for _ in range(rng.randint(0, 12)):
        S = {v for v in X[-1] if rng.random() < 0.6}
        while len(S) < 3 and rng.random() < 0.7:
            S.add(n)
            n += 1
        X.append(S)
    return X


def graph_of(sets, rng=None):
    """The graph on the union of the sets in which the vertices of each set are pairwise adjacent. If rng is given, each
    edge is deleted with probability 0.3."""
    E = {e for S in sets for e in combinations(sorted(S), 2)}
    return graph([e for e in sorted(E) if rng is None or rng.random() < 0.7], sorted(set().union(*sets)))


# The exact search

def smallest_ladder(G):
    """Returns the columns of a model of the connected graph G in L_r, for the smallest possible r, and None if G is not a
    minor of a subdivided ladder.

    As G is connected, a vertex of the ladder that is in no branch set can be added to a branch set; so it is enough to
    consider models whose branch sets contain all vertices of the ladder. The search adds the columns one by one. After
    the column j, a state consists of
        t, u    the vertices of G such that a_j is in Y_t and b_j is in Y_u;
        done    the set of the other vertices v of G such that Y_v contains a vertex of the first j columns;
        linked  if t = u: the vertices a_j and b_j are in the same component of the graph induced by the vertices of Y_t
                in the first j columns; if t != u: some edge in the first j columns joins Y_t and Y_u.
    No vertex of a later column is in Y_v if v is in done. So, when v is put into done, Y_v must be connected, and for
    each neighbor w of v there must be an edge between Y_v and Y_w; the program checks this for the column that is added."""
    vertices = frozenset(G)
    single = {}                                              # {x, z} -> the vertices w whose neighbors are in {x, z}
    for w in G:
        if len(G[w]) <= 2:
            for x in G:
                for z in G:
                    if G[w] <= {x, z} and w not in (x, z):
                        single.setdefault((x, z), []).append(w)

    def middle(x, z, free):
        """The possible vertices y for a column (x, y, z): Y_y is {s_j}, or y is x or z."""
        return {x, z}.union(w for w in single.get((x, z), ()) if w in free)

    def next_columns(t, u, done, linked):
        free = vertices - done - {t, u}
        missing_t = G[t] - done - ({u} if linked else set())     # the neighbors of t without an edge to Y_t
        missing_u = G[u] - done - ({t} if linked else set())
        for x in free | {t, u}:
            if t != u and x != t and not missing_t <= {x}:
                continue
            for z in free | {t, u}:
                if t != u:                                   # Y_t continues in a_{j+1}, or it is complete; the same for Y_u
                    possible = (x == t or z != t) and (z == u or x != u and missing_u <= {z})
                elif x == z == t:
                    possible = True
                else:                                        # Y_t continues in at most one of a_{j+1} and b_{j+1}
                    possible = linked and (t in (x, z) or missing_t <= {x, z})
                if possible:
                    for y in middle(x, z, free):
                        if x == z:
                            now_linked = y == x or (t == u == x and linked)
                        else:
                            now_linked = y in (x, z) or (t == u and t in (x, z)) or ((t, u) == (x, z) and linked)
                        yield (x, y, z), (x, z, done | {t, u, y} - {x, z}, now_linked)

    def is_complete(t, u, done, linked):
        return done | {t, u} == vertices and (linked or t != u and u not in G[t])

    states = {}                                              # state -> (last column, previous state)
    for x in G:
        for z in G:
            for y in middle(x, z, vertices):
                states.setdefault((x, z, frozenset({y} - {x, z}), y in (x, z)), ((x, y, z), None))
    layer = list(states)
    while layer:
        for state in layer:
            if is_complete(*state):
                columns = []
                while state is not None:
                    column, state = states[state]
                    columns.append(column)
                return columns[::-1]
        new = []
        for state in layer:
            for column, next_state in next_columns(*state):
                if next_state not in states:
                    states[next_state] = column, state
                    new.append(next_state)
        layer = new
    return None


if __name__ == '__main__':
    number, seed = [int(a) for a in sys.argv[1:3]] + [3000, 1][len(sys.argv) - 1:]
    start, rng = time.time(), random.Random(seed)
    for k in range(number):
        P = random_triangles(rng)
        G, columns = graph_of(P), columns_of_the_proof(P)
        assert number_of_edges(G) == 2 * len(G) - 3 and len(columns) == len(G) - 1 and is_model(G, columns)
    print('%d random graphs with a path decomposition into triangles: the construction gives a model   (%.1f s)'
          % (number, time.time() - start))
    for k in range(number):
        X = random_decomposition(rng)
        G, P = graph_of(X, rng), sets_of_size_three(X)
        columns = columns_of_the_proof(P)
        assert len(columns) == len(P) + 1 and is_model(graph_of(P), columns) and is_model(G, columns)
    print('%d random graphs of pathwidth at most two: the construction gives a model   (%.1f s)'
          % (number, time.time() - start))

    for r, G in ((1, graph([(0, 1), (1, 2)])), (2, graph(combinations(range(3), 2))), (None, graph(combinations(range(4), 2))),
                 (3, graph([(p, v) for p in 'pq' for v in range(3)]))):
        columns = smallest_ladder(G)                         # the path of length two, K_3, K_4, and K_{2,3}
        assert columns is None if r is None else len(columns) == r and is_model(G, columns)

    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'two_caterpillar.txt')) as f:
        G = graph([tuple(map(int, e.split('-'))) for line in f if not line.startswith('#') for e in line.split()])
    columns = smallest_ladder(G)
    assert is_model(G, columns)
    print('the 2-caterpillar with %d vertices is a minor of L_r if and only if r >= %d   (%.1f s)'
          % (len(G), len(columns), time.time() - start))
    assert len(columns) == 39
    print('OK')
