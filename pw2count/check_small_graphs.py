"""Appendix C, paragraph "Connected graphs with few vertices".

The program generates the connected graphs of pathwidth at most two with 2, ..., N vertices, one from each isomorphism
class, and checks, on each of them, the statements of Section 3 of the paper.

usage:  python3 check_small_graphs.py [N]        (default: N = 10, a few seconds)
"""
import itertools
import sys
from collections import Counter
from multiprocessing import Pool

from decomposition import (F, bulbs, enhancement, extension, extremes, flaps, has_extreme_minor, is_apex_caterpillar,
                           is_caterpillar, is_stem, is_weak, members)
from generation import connected_graphs
from graphs import blocks, components, from_masks, pathwidth_at_most


def poles(bulbs_of_G):
    """The number of bulbs at each pole of G."""
    return Counter(p for Z, p1, p2 in bulbs_of_G for p in (p1, p2))


def check_blocks_and_members(G, number):
    """The statements of Subsection 3.1."""
    for v in G:
        assert is_caterpillar(G, set(G)) or has_extreme_minor(G, set(G), v), 'Observation: member that is no caterpillar'
        not_apex = [M for M in members(G, v) if not is_apex_caterpillar(G, M, v)]
        assert len(not_apex) <= 2, 'Lemma: at most two members at a vertex are not apex caterpillars'
    for Z in blocks(G):
        X = extremes(G, Z)
        assert len(X) <= 2, 'Lemma: a block has at most two extremes'
        if len(X) == 2:
            number['internal blocks'] += 1
            if is_weak(G, *X):
                number['weak internal blocks'] += 1
                assert len(Z) == 2, 'Lemma: every weak internal block is a bridge'
    B = bulbs(G)
    assert not B or max(poles(B).values()) <= 2, 'Corollary: a pole is a pole of at most two bulbs'
    for x in G:
        for M in members(G, x):
            if any(Z <= M for Z, p1, p2 in B):
                number['members that contain the block of a bulb'] += 1
                assert not is_apex_caterpillar(G, M, x), 'Lemma: a member with the block of a bulb is no apex caterpillar'


def check_decomposition(G, B, number):
    """The statements of Subsection 3.2 on a graph G with at least one bulb; B is the list of its bulbs."""
    number['graphs with a bulb'] += 1
    P = poles(B)
    # the bulbs and the poles form a path whose endpoints are the two extremal poles
    neighbors = {p: set() for p in P}
    for Z, p1, p2 in B:
        neighbors[p1].add(p2)
        neighbors[p2].add(p1)
    assert len(P) == len(B) + 1 and len(components(neighbors)) == 1 and max(P.values()) <= 2, 'Lemma: sequence of bulbs'
    pieces = [extension(G, *bulb) for bulb in B]
    for p in P:
        attachments = [M for M in members(G, p) if M & set(P) == {p}]
        stem = {p}.union(*(M for M in members(G, p) if is_apex_caterpillar(G, M, p)))
        assert is_stem(G, stem, p)
        if P[p] == 2:                                          # internal pole
            assert {p}.union(*attachments) == stem, 'Lemma: the attachments at an internal pole form the stem'
        else:                                                  # extremal pole
            Z = next(Z for Z, p1, p2 in B if p in (p1, p2))
            extremal = [M for M in attachments if not is_apex_caterpillar(G, M, p)]
            assert len(extremal) <= 1, 'at most one extremal attachment'
            assert F(G, Z, p) == stem.union(*extremal), 'the end is the union of the stem and of the extremal attachment'
            assert has_extreme_minor(G, F(G, Z, p), p) and not (len(Z) == 2 and is_caterpillar(G, F(G, Z, p))), 'ends'
        pieces += attachments
    assert set().union(*pieces) == set(G), 'the bulbs and the attachments cover G'
    for S, T in itertools.combinations(pieces, 2):
        assert S & T <= set(P) and len(S & T) <= 1, 'two bulbs or attachments meet at most in a common pole'


def bulbs_after_enhancement(G, a1, a2):
    """The set of the bulbs (block, poles) of the (a1,a2)-enhancement of G, or None if its pathwidth is not at most two."""
    H = enhancement(G, a1, a2)
    if not pathwidth_at_most(H, 2):
        return None
    return {(frozenset(Z), frozenset((p1, p2))) for Z, p1, p2 in bulbs(H)}


def check_enhancements(G, number):
    """The two lemmas on enhancements of Subsection 3.3."""
    not_bridges = [Z for Z in blocks(G) if len(Z) >= 3]
    apex = {(frozenset(Z), x, frozenset(M)): is_apex_caterpillar(G, M, x)
            for Z in not_bridges for x in Z for M in flaps(G, Z, x)}
    for Z in not_bridges:
        if all(value for (Y, x, M), value in apex.items() if Y == Z):
            number['enhancements of one block'] += 1
            assert any(bulbs_after_enhancement(G, a1, a2) == {(frozenset(Z), frozenset((a1, a2)))}
                       for a1, a2 in itertools.combinations(sorted(Z), 2)), 'Lemma: enhancement of one block'
    for Z1, Z2 in itertools.combinations(not_bridges, 2):
        if len(Z1 & Z2) != 1:
            continue
        v, = Z1 & Z2
        if all(value for (Y, x, M), value in apex.items() if (Y == Z1 and not Z2 <= M) or (Y == Z2 and not Z1 <= M)):
            number['enhancements of two blocks'] += 1
            assert any(bulbs_after_enhancement(G, a1, a2) == {(frozenset(Z1), frozenset((a1, v))),
                                                              (frozenset(Z2), frozenset((v, a2)))}
                       for a1 in Z1 - {v} for a2 in Z2 - {v}), 'Lemma: enhancement of two blocks'


def check_factorization(G, B, number):
    """Every extremal attachment has a factorization vertex (Subsection 3.3)."""
    P = poles(B)
    for p in P:
        if P[p] == 2:
            continue
        for M in members(G, p):
            if M & set(P) != {p} or is_apex_caterpillar(G, M, p):
                continue
            number['extremal attachments that are not trivial'] += 1
            Y = next(Y for Y in blocks(G) if p in Y and Y <= M)
            found = False
            for t in Y - {p}:
                # A is the union of the (p,t)-extension S of the block Y and of the t-stem of G, and (S, p, t) is a bulb
                # of its own (p,t)-enhancement, so it is an abstract bulb
                S = extension(G, Y, p, t)
                stem = {t}.union(*(N for N in members(G, t) if is_apex_caterpillar(G, N, t)))
                H = {v: G[v] & S for v in S}
                after = bulbs_after_enhancement(H, p, t)
                if S | stem == M and after and (frozenset(Y), frozenset((p, t))) in after:
                    found = True
                    break
            assert found, 'Lemma: factorization vertex'


def check_injection(G, number):
    """The injective map of the lemma on connected graphs without bulbs (Subsection 3.5), for a graph without bulbs."""
    number['graphs without bulbs'] += 1

    def heavy(M, x):
        return not is_apex_caterpillar(G, M, x)

    for Z in blocks(G):
        assert sum(1 for z in Z if any(heavy(M, z) for M in flaps(G, Z, z))) <= 1, 'claim (*)'
    if any(not any(heavy(M, a) for M in members(G, a)) for a in G):
        number['graphs without bulbs that are stems'] += 1
        return
    size, x, M = min(((len(M), x, M) for x in G for M in members(G, x) if heavy(M, x)), key=lambda t: t[:2])
    others = [N for N in members(G, x) if heavy(N, x) and N != M]
    assert len(others) <= 1
    Z = next(Z for Z in blocks(G) if x in Z and Z <= M)
    if others:                                                 # Case 2
        number['graphs without bulbs, Case 2'] += 1
        Y = next(Y for Y in blocks(G) if x in Y and Y <= others[0])
        assert len(Z) >= 3 and len(Y) >= 3
        choices = [(a1, a2, {frozenset(Z), frozenset(Y)}) for a1 in Z - {x} for a2 in Y - {x}]
    else:                                                      # Case 1
        number['graphs without bulbs, Case 1'] += 1
        assert len(Z) >= 3
        choices = [(a1, a2, {frozenset(Z)}) for a1, a2 in itertools.combinations(sorted(Z), 2)]
    for a1, a2, expected in choices:
        after = bulbs_after_enhancement(G, a1, a2)
        if after is None or {Y for Y, P in after} != expected:
            continue
        # the extremal poles are a1 and a2, and the extremal attachments are the two copies of K_4 minus an edge
        H = enhancement(G, a1, a2)
        number_of_bulbs = Counter(p for Y, P in after for p in P)
        if {p for p, k in number_of_bulbs.items() if k == 1} != {a1, a2}:
            continue
        n = max(G)
        copies = {a1: {a1, n + 1, n + 2, n + 3}, a2: {a2, n + 4, n + 5, n + 6}}
        if all([N for N in members(H, a) if N & set(number_of_bulbs) == {a} and not is_apex_caterpillar(H, N, a)]
               == [copies[a]] for a in (a1, a2)):
            return
    raise AssertionError('injective map')


def check(nb):
    """All checks for a graph, given as a tuple of integers (see canonical.py)."""
    G, number = from_masks(nb), Counter()
    try:
        B = bulbs(G)
        check_blocks_and_members(G, number)
        check_enhancements(G, number)
        if B:
            check_decomposition(G, B, number)
            check_factorization(G, B, number)
        else:
            check_injection(G, number)
    except AssertionError as error:
        raise AssertionError('%s: fails for the graph %s' % (error, nb))
    return number


if __name__ == '__main__':
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    total, checked = Counter(), 0
    with Pool() as pool:
        for n, graphs in connected_graphs(N, pool):
            if n >= 2:
                for number in pool.imap_unordered(check, graphs, chunksize=50):
                    total += number
                checked += len(graphs)
                print('%2d vertices: %6d graphs checked, %6d with at most %d vertices' % (n, len(graphs), checked, n))
    for text, value in sorted(total.items()):
        print('%8d  %s' % (value, text))
    print('OK: all statements hold')
