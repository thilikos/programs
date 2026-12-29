"""The objects of Section 3 of the paper: extremes, bulbs, stems, attachments, ends, and enhancements.

G is a connected graph (see graphs.py). Subgraphs that are induced by their vertices are given by their vertex sets;
a block is given by its vertex set.
"""
from graphs import blocks, components, induced, number_of_edges


def members(G, v):
    """The vertex sets of the members of C_G(v): v with each connected component of G-v."""
    return [C | {v} for C in components(G, set(G) - {v})]


def flaps(G, Z, x):
    """The vertex sets of the x-flaps of the block Z."""
    return [M for M in members(G, x) if M & Z == {x}]


def F(G, Z, x):
    """The vertex set of F_G(Z, x), the union of the x-flaps of Z (or {x})."""
    return {x}.union(*flaps(G, Z, x))


def is_caterpillar(G, S):
    """True if G[S] is a caterpillar: a tree in which the vertices of degree at least two induce a path (or no graph)."""
    H = induced(G, S)
    if number_of_edges(H) != len(S) - 1 or len(components(H)) != 1:
        return False
    spine = {v for v in S if len(H[v]) >= 2}
    return all(len(H[v] & spine) <= 2 for v in spine)


def is_apex_caterpillar(G, M, x):
    """True if (G[M], x) is an apex caterpillar, for a member M of C_G(x)."""
    return is_caterpillar(G, M - {x})


def has_extreme_minor(G, S, p):
    """True if the 1-graph (G[S], p) contains one of the three graphs of the definition of extremes as a rooted minor.

    G[S] is connected. If it has a cycle, it contains the triangle. If it is a tree, it contains the second graph if and
    only if p has three neighbors of degree at least two, and the third graph if and only if some vertex c different
    from p has two neighbors of degree at least two that are not on the path from p to c."""
    H = induced(G, S)
    if number_of_edges(H) >= len(S):
        return True
    parent, stack = {p: None}, [p]
    while stack:
        u = stack.pop()
        for w in H[u]:
            if w not in parent:
                parent[w] = u
                stack.append(w)
    for c in S:
        branches = sum(1 for a in H[c] if a != parent[c] and len(H[a]) >= 2)
        if branches >= (3 if c == p else 2):
            return True
    return False


def extremes(G, Z):
    """The extremes of the block Z."""
    return [x for x in sorted(Z) if has_extreme_minor(G, F(G, Z, x), x)]


def member_with(G, p, q):
    """The vertex set of the member of C_G(p) that contains q."""
    return next(M for M in members(G, p) if q in M)


def is_weak(G, p1, p2):
    """True if the internal block with extremes p1 and p2 is weak."""
    return any(is_apex_caterpillar(G, member_with(G, p, q), p) for p, q in ((p1, p2), (p2, p1)))


def bulbs(G):
    """The bulbs of G: a list of triples (block, p1, p2)."""
    result = []
    for Z in blocks(G):
        X = extremes(G, Z)
        if len(X) == 2 and not is_weak(G, *X):
            result.append((Z, X[0], X[1]))
    return result


def extension(G, Z, p1, p2):
    """The vertex set of the (p1,p2)-extension of the block Z."""
    return Z.union(*(F(G, Z, z) for z in Z - {p1, p2}))


def is_stem(G, S, v):
    """True if (G[S], v) is an abstract stem: G[S] is connected and G[S]-v is a forest of caterpillars."""
    H = induced(G, S)
    return len(components(H)) == 1 and all(is_caterpillar(H, C) for C in components(H, S - {v}))


def enhancement(G, a1, a2):
    """The (a1,a2)-enhancement of G. The vertices of G are integers; the new vertices are the next six integers."""
    H = {v: set(N) for v, N in G.items()}
    n = max(G)
    for k, a in enumerate((a1, a2)):
        z, p, q = (n + 3 * k + j for j in (1, 2, 3))
        for u, v in ((a, z), (a, p), (z, p), (z, q), (p, q)):
            H.setdefault(u, set()).add(v)
            H.setdefault(v, set()).add(u)
    return H
