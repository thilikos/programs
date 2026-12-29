"""Appendix C, paragraph "Bulbs": all abstract bulbs with at most N non-pole vertices.

The program generates one abstract bulb from each isomorphism class (isomorphisms fix the poles) and checks:

  1. The numbers of labeled abstract bulbs and of isomorphism classes, for every number of non-pole vertices and of
     edges, are the coefficients of B(x,y) and of B_u(x,y).
  2. For every choice of the B-paths, the facts and observations of Section 4 hold.
  3. For every choice of the B-paths and of their names that the text allows, the descriptions of the cases of Section 5
     give the same case.
  4. For every case, the numbers of labeled bulbs and of isomorphism classes are the coefficients of its generating
     functions (the unlabeled ones with the changes of the lemma on unlabeled bulbs).
  5. The lemma on the choices of the B-paths holds for every cycle through the two poles.

usage:  python3 check_bulbs.py [N]        (default: N = 7, about five seconds; N = 8: about one minute)
"""
import sys
import time
from collections import Counter, defaultdict
from math import factorial
from multiprocessing import Pool

import series
from canonical import canonical_form
from classification import Bulb, Structure, case_of_bulb, choices, cycles_through_the_poles
from generation import abstract_bulbs
from graphs import from_masks


def satisfies_the_conditions(bulb, up, down):
    """The hypothesis of the lemma on the choices of the B-paths, for the cycle C formed by the two paths.

    Every chord of C has length at most two, and, for every chord awc of length two, w has degree two in B, and a and c
    are not consecutive on C. The central block is 2-connected; so, if two of its vertices outside C are adjacent, then
    C has a chord of length at least three. Hence the condition says that every vertex w of the central block outside C
    has degree two in B, and that its two neighbors are on C and are not consecutive on C."""
    cycle = up + down[-2:0:-1]
    position = {v: k for k, v in enumerate(cycle)}
    for w in bulb.block - set(cycle):
        if len(bulb.B[w]) != 2 or not all(a in position for a in bulb.B[w]):
            return False
        a, c = bulb.B[w]
        if (position[a] - position[c]) % len(cycle) in (1, len(cycle) - 1):
            return False
    return True


def steps(up, down):
    return {frozenset(e) for P in (up, down) for e in zip(P, P[1:])}


def check_choices(bulb, structures):
    """The lemma on the choices of the B-paths and the description of the exchanged pairs (E1), (E2)."""
    B, poles = bulb.B, set(bulb.poles)
    optimal = {frozenset(steps(*s.paths)) for s in structures}
    for up, down in cycles_through_the_poles(bulb):
        if satisfies_the_conditions(bulb, up, down):
            assert steps(up, down) in optimal, 'Lemma on the choices of the B-paths, (a)'
        else:
            assert steps(up, down) not in optimal, 'the choices of the B-paths satisfy the conditions of the lemma'
    for s in structures:
        C = set().union(*s.paths)
        for t in structures:
            D = set().union(*t.paths)
            exchange, left = {}, D - C
            for b in C - D:
                w = next(w for w in left if B[w] == B[b] and len(B[b]) == 2)      # Lemma, (b)
                left.remove(w)
                exchange[b], exchange[w] = w, b
                inner = B[b] - poles
                if inner:                                                          # (E1)
                    q, = inner
                    side = 0 if b in s.paths[0] else 1
                    i = bulb.poles.index(*(B[b] - inner))
                    assert s.door[side, i].case == 'i' and s.door[side, i].base == q, '(E1)'
                else:
                    assert bulb.is_3_bulb and any(len(P) == 3 and b in P for P in s.paths), '(E2)'
            assert not left
            image = {frozenset(exchange.get(v, v) for v in e) for e in steps(*s.paths)}
            assert image == steps(*t.paths), 'Lemma on the choices of the B-paths, (b)'


def check(nb):
    """All checks for one abstract bulb. Returns the number of its edges, the number of its automorphisms that fix the
    poles, and its case."""
    m = sum(bin(N).count('1') for N in nb) // 2
    a = canonical_form(nb, 2)[1]
    if len(nb) == 2:
        return m, a, 'trivial'
    bulb = Bulb(from_masks(nb), 0, 1)
    structures = [Structure(bulb, up, down) for up, down in choices(bulb)]
    try:
        case = case_of_bulb(bulb, structures)
        check_choices(bulb, structures)
    except AssertionError as error:
        raise AssertionError('%s: fails for the 2-graph %s' % (error, nb))
    return m, a, case


if __name__ == '__main__':
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    start = time.time()
    expected = {labeled: (series.bulbs(N, labeled), series.cases(N, labeled)) for labeled in (True, False)}
    numbers = defaultdict(Counter)                       # (labeled, case, n) -> Counter: number of edges -> number of bulbs
    with Pool() as pool:
        for n, B in abstract_bulbs(N, pool):
            for m, a, case in pool.imap_unordered(check, B, chunksize=100):
                numbers[True, case, n][m] += factorial(n) // a
                numbers[False, case, n][m] += 1
            total = {}
            for labeled in (True, False):
                total[labeled] = sum((c for (l, case, k), c in numbers.items() if (l, k) == (labeled, n)), Counter())
                assert total[labeled] == expected[labeled][0].numbers(n, labeled), 'number of bulbs'
                for case, f in expected[labeled][1].items():
                    assert numbers[labeled, case, n] == f.numbers(n, labeled), 'case %s' % case
            print('%d non-pole vertices: %6d isomorphism classes, %9d labeled abstract bulbs; %2d cases   (%.1f s)'
                  % (n, sum(total[False].values()), sum(total[True].values()),
                     len({case for (l, case, k), c in numbers.items() if k == n and c and case != 'trivial'}),
                     time.time() - start), flush=True)
    found = {case for (l, case, k), c in numbers.items() if c}
    print('non-trivial abstract bulbs: %d isomorphism classes' % sum(
        sum(c.values()) for (l, case, k), c in numbers.items() if not l and case != 'trivial'))
    print('cases with at least one of these bulbs: %d of the 68 cases of Case I, %d of the 14 cases of Case II'
          % (sum(case.startswith('I.') for case in found), sum(case.startswith('II.') for case in found)))
    print('OK: all numbers agree with the generating functions, and all statements hold')
