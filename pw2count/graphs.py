"""Graphs. A graph is a dictionary that maps each vertex to the set of its neighbors."""
from pathwidth import masks_pathwidth_at_most


def graph(edges, vertices=()):
    """The graph with the given edges, and with the given additional vertices."""
    G = {v: set() for v in vertices}
    for u, v in edges:
        G.setdefault(u, set()).add(v)
        G.setdefault(v, set()).add(u)
    return G


def edges(G):
    """The edges of G, each edge once."""
    position = {v: i for i, v in enumerate(G)}
    return [(u, v) for u in G for v in G[u] if position[u] < position[v]]


def number_of_edges(G):
    return sum(len(N) for N in G.values()) // 2


def induced(G, S):
    """The subgraph of G induced by the set S."""
    return {v: G[v] & S for v in S}


def components(G, S=None):
    """The vertex sets of the connected components of G[S] (of G, if S is not given)."""
    rest = set(G) if S is None else set(S)
    result = []
    while rest:
        v = rest.pop()
        component, stack = {v}, [v]
        while stack:
            for w in G[stack.pop()] & rest:
                rest.remove(w)
                component.add(w)
                stack.append(w)
        result.append(component)
    return result


def is_connected(G):
    return len(components(G)) == 1


def blocks(G):
    """The vertex sets of the blocks of G with at least one edge (algorithm of Tarjan)."""
    number, low, stack, result = {}, {}, [], []

    def visit(u, parent):
        number[u] = low[u] = len(number)
        for w in G[u]:
            if w == parent:
                continue
            if w not in number:
                stack.append((u, w))
                visit(w, u)
                low[u] = min(low[u], low[w])
                if low[w] >= number[u]:
                    block = set()
                    while True:
                        e = stack.pop()
                        block |= set(e)
                        if e == (u, w):
                            break
                    result.append(block)
            elif number[w] < number[u]:
                stack.append((u, w))
                low[u] = min(low[u], number[w])

    for v in G:
        if v not in number:
            visit(v, None)
    return result


def pathwidth_at_most(G, k):
    """True if G has pathwidth at most k (G has at most 23 vertices)."""
    return masks_pathwidth_at_most(to_masks(G), k)


def delete_edge(G, u, v):
    H = {w: set(N) for w, N in G.items()}
    H[u].remove(v)
    H[v].remove(u)
    return H


def contract_edge(G, u, v):
    """The graph obtained by contracting the edge uv; the new vertex is called u."""
    H = {w: set(N) for w, N in G.items() if w != v}
    for w in G[v] - {u}:
        H[w].add(u)
        H[u].add(w)
        H[w].remove(v)
    H[u].remove(v)
    return H


def from_masks(nb):
    """The graph given by a tuple of integers (see canonical.py), as a dictionary with the vertices 0, 1, 2, ..."""
    return {v: {w for w in range(len(nb)) if N >> w & 1} for v, N in enumerate(nb)}


def to_masks(G, order=None):
    """The subgraph of G induced by the given vertices, as a tuple of integers: order[i] becomes the vertex i."""
    position = {v: i for i, v in enumerate(G if order is None else order)}
    return tuple(sum(1 << position[w] for w in G[v] if w in position) for v in position)


def isomorphisms(G, H, roots=()):
    """All isomorphisms from G to H that map u to v for each pair (u, v) of roots, as dictionaries."""
    if len(G) != len(H) or number_of_edges(G) != number_of_edges(H):
        return
    colors = [{v: 0 for v in K} for K in (G, H)]
    for i, (u, v) in enumerate(roots, 1):
        colors[0][u], colors[1][v] = i, i
    for _ in range(4):                       # an isomorphism respects the colors; four rounds of refinement
        new = [{v: (c[v], sorted(c[w] for w in K[v])) for v in K} for K, c in zip((G, H), colors)]
        names = {repr(s): i for i, s in enumerate(sorted(list(new[0].values()) + list(new[1].values())))}
        colors = [{v: names[repr(s)] for v, s in c.items()} for c in new]
    if sorted(colors[0].values()) != sorted(colors[1].values()):
        return
    order, rest = [], list(G)                # the order in which the images are chosen: neighbors of earlier vertices first
    while rest:
        best = max(rest, key=lambda v: (sum(w in G[v] for w in order), len(G[v])))
        order.append(best)
        rest.remove(best)

    def extend(phi, used):
        if len(phi) == len(order):
            yield dict(phi)
            return
        u = order[len(phi)]
        for v in H:
            if v not in used and colors[0][u] == colors[1][v] and all((w in G[u]) == (phi[w] in H[v]) for w in phi):
                phi[u] = v
                used.add(v)
                yield from extend(phi, used)
                used.remove(v)
                del phi[u]

    yield from extend({}, set())


def isomorphic(G, H, roots=()):
    """True if there is an isomorphism from G to H that maps u to v for each pair (u, v) of roots."""
    return next(isomorphisms(G, H, roots), None) is not None


if __name__ == '__main__':
    P4, K13 = graph([(0, 1), (1, 2), (2, 3)]), graph([(0, 1), (0, 2), (0, 3)])
    C5 = graph([(i, (i + 1) % 5) for i in range(5)])
    assert len(list(isomorphisms(P4, P4))) == 2 and len(list(isomorphisms(K13, K13))) == 6
    assert len(list(isomorphisms(C5, C5))) == 10 and not isomorphic(P4, K13)
    assert isomorphic(P4, P4, [(0, 3)]) and not isomorphic(P4, P4, [(0, 1)])
    assert from_masks(to_masks(C5)) == C5 and sorted(map(len, blocks(P4))) == [2, 2, 2]
    assert isomorphic(contract_edge(C5, 0, 1), graph([(0, 1), (1, 2), (2, 3), (3, 0)]))
    print('OK: graphs')
