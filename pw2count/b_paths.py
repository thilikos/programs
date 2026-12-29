"""The B-paths of a bulb, computed from their definition by dynamic programming.

The choices of the B-paths are the cycles of the central block through p1 and p2 with the maximum number of vertices and,
subject to this, with the maximum number of flaps. The function optimal_cycles finds them without generating all cycles
through the poles, so it can be used for large bulbs.

The program takes the edges of the central block in a fixed order, and it decides for each edge whether the edge is on
the cycle. The frontier is the set of the vertices that belong to an edge already taken and to an edge not yet taken. A
state consists of the mate of each vertex v of the frontier. The mate of v is v if no chosen edge contains v, the other
endpoint of the path of chosen edges that ends at v if exactly one chosen edge contains v, and None if two chosen edges
contain v. For each state, the program keeps the best value, that is, the number of vertices contained in two chosen
edges and the number of flaps at these vertices, and the number of sets of chosen edges with this state and this value.

usage:  python3 b_paths.py [N]      compares the results with the set of all cycles through the poles, for all bulbs with
                                    at most N non-pole vertices (default: N = 7, about five seconds)
"""
import random
import sys
from multiprocessing import Pool

from classification import Bulb, choices, value
from generation import abstract_bulbs
from graphs import from_masks


def order_of_the_block(bulb):
    """An order of the vertices of the central block that starts with p1. The next vertex is always a vertex with the
    maximum number of placed neighbors and, subject to this, with the minimum number of other neighbors."""
    neighbors = {v: bulb.B[v] & bulb.block for v in bulb.block}
    order, placed, candidates = [], set(), {bulb.poles[0]}
    while candidates:
        v = max(sorted(candidates), key=lambda v: (len(neighbors[v] & placed), -len(neighbors[v] - placed)))
        order.append(v)
        placed.add(v)
        candidates = (candidates | neighbors[v]) - placed
    return order


def optimal_cycles(bulb, number, rng):
    """Returns the best value (number of vertices, number of flaps) of a cycle through the poles, the number of cycles with
    this value, and a list of the given number of such cycles. These cycles are taken at random, independently and with
    the same probability for each cycle. A cycle is given by its two (p1,p2)-paths."""
    order = order_of_the_block(bulb)
    position = {v: i for i, v in enumerate(order)}
    edges = [(u, v) for v in order for u in sorted(bulb.B[v] & bulb.block, key=position.get) if position[u] < position[v]]
    first, last = {}, {}
    for k, e in enumerate(edges):
        for v in e:
            first.setdefault(v, k)
            last[v] = k
    flaps = {v: 0 if v in bulb.poles else bulb.flaps[v] for v in order}

    # layers[k]: the states before the edge with index k, each with its best value, the number of sets of chosen edges with
    # this value, and the list of its predecessors (state, number of sets, True if the edge with index k-1 is chosen)
    layers = [{(): ((0, 0), 1, [])}]
    complete = []                                        # (value, number of sets, index of the last edge, state before it)
    for k, (u, v) in enumerate(edges):
        new = {}

        def add(mate, val, sets, state, chosen):
            for w in (u, v):
                if last[w] == k:                         # w leaves the frontier
                    m = mate.pop(w)
                    if m is not None and (m != w or w in bulb.poles):
                        return
            key = tuple(sorted(mate.items()))
            if key not in new or val > new[key][0]:
                new[key] = val, sets, [(state, sets, chosen)]
            elif val == new[key][0]:
                new[key] = val, new[key][1] + sets, new[key][2] + [(state, sets, chosen)]

        for state, (val, sets, _) in layers[-1].items():
            mate = dict(state)
            for w in (u, v):
                if first[w] == k:
                    mate[w] = w
            a, b = mate[u], mate[v]
            if a is not None and b is not None:          # the edge uv is chosen
                inner = [w for w, m in ((u, a), (v, b)) if m != w]
                val_with_uv = val[0] + len(inner), val[1] + sum(flaps[w] for w in inner)
                joined = dict(mate)
                joined[u] = joined[v] = None
                if a == v:                               # the edge uv completes a cycle
                    if (all(m is None or m == w for w, m in joined.items())
                            and all(first[p] <= k and joined.get(p) is None for p in bulb.poles)):
                        complete.append((val_with_uv, sets, k, state))
                else:
                    joined[a], joined[b] = b, a
                    add(joined, val_with_uv, sets, state, True)
            add(mate, val, sets, state, False)
        layers.append(new)

    best = max(c[0] for c in complete)
    complete = [c for c in complete if c[0] == best]
    total = sum(c[1] for c in complete)

    def take(choices, r):
        """The element that contains the set with the index r, if the sets are numbered element by element."""
        for c in choices:
            if r < c[1]:
                return c
            r -= c[1]

    cycles = []
    for _ in range(number):
        _, _, k, state = take(complete, rng.randrange(total))
        chosen = [edges[k]]
        for j in range(k, 0, -1):
            _, sets, previous = layers[j][state]
            state, _, uses = take(previous, rng.randrange(sets))
            if uses:
                chosen.append(edges[j - 1])
        cycles.append(two_paths(chosen, *bulb.poles))
    return best, total, cycles


def two_paths(cycle, p1, p2):
    """The two (p1,p2)-paths of a cycle that is given by its edges."""
    neighbors = {}
    for u, v in cycle:
        neighbors.setdefault(u, []).append(v)
        neighbors.setdefault(v, []).append(u)
    paths = []
    for v in neighbors[p1]:
        P = [p1, v]
        while P[-1] != p2:
            P.append(next(w for w in neighbors[P[-1]] if w != P[-2]))
        paths.append(P)
    return tuple(paths)


def compare(nb):
    """For one bulb: the value and the number of the optimal cycles, and each cycle that is taken at random, agree with
    the set of all cycles through the poles."""
    bulb = Bulb(from_masks(nb), 0, 1)
    listed = choices(bulb)
    best, total, cycles = optimal_cycles(bulb, 3, random.Random(0))
    assert {value(bulb, *names) for names in listed} == {best} and len(listed) == 2 * total
    assert all(C in listed and C[::-1] in listed for C in cycles)
    return total


if __name__ == '__main__':
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    bulbs, more = 0, 0
    with Pool() as pool:
        for n, B in abstract_bulbs(N, pool):
            if n > 0:
                totals = pool.map(compare, B, chunksize=100)
                bulbs += len(totals)
                more += sum(total > 1 for total in totals)
    print('%d non-trivial bulbs with at most %d non-pole vertices; %d of them have more than one optimal cycle' % (bulbs, N, more))
    print('OK: the dynamic program finds the same cycles as the search through all cycles')
