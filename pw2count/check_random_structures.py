"""Appendix C, last part of the paragraph "Bulbs": random structures counted in the 82 cases.

The program builds random structures for each case (random_structures.py). For each structure (B,p1,p2) it checks:

  1. The conditions of the lemma on layouts and bulbs hold for the layout that Subsection 5.6 chooses (layouts.py). So
     the structure is an abstract bulb.
  2. If there are at most 16 non-pole vertices, the test of pathwidth confirms that it is an abstract bulb.
  3. The two paths of the construction are a choice of the B-paths. For this, the program computes the B-paths from their
     definition, by dynamic programming over the cycles of the central block through the two poles (b_paths.py).
  4. The descriptions of the cases (classification.py) put the bulb into the case in which it was built, and the
     statements of Section 4 hold. The program checks this for the choice of the B-paths given by the construction and for
     three choices taken at random among all choices, each with the names of the B-paths that the descriptions allow.

In points 3 and 4, the program exchanges p1 and p2 in one half of the structures, taken at random.

usage:  python3 check_random_structures.py [number [seed [big]]]
            the given number of structures for each case (default: 100, about one second); with the word big, sequences of
            locks and branches of rooted caterpillars can be longer
        python3 check_random_structures.py all
            the 738000 structures of Appendix C: 2000 for each case with each of the seeds 1, 2, 3, and 1000 for each case
            with each of the seeds 4, 5, 6 and the word big (about one minute)
"""
import random
import sys
import time
import zlib
from multiprocessing import Pool

from b_paths import optimal_cycles
from classification import Bulb, Structure, case_of, case_of_bulb, value
from generation import is_abstract_bulb
from graphs import to_masks
from layouts import layout_of, shows_that_it_is_a_bulb
from random_structures import CASES, P1, P2, random_structure


def check(case, B, up, down, rng):
    """All checks for one structure. Returns True if it is small enough for the test of pathwidth."""
    assert all(v in B[u] for P in (up, down) for u, v in zip(P, P[1:])) and set(up) & set(down) == {P1, P2}
    bulb = Bulb(B, P1, P2)
    s = Structure(bulb, up, down)
    assert shows_that_it_is_a_bulb(B, P1, P2, layout_of(case, s)), 'layout'
    small = len(B) <= 18
    assert not small or is_abstract_bulb(to_masks(B)), 'test of pathwidth'
    assert case_of(s) == case, 'case for the names of the construction'
    if rng.random() < 0.5:
        bulb, up, down = Bulb(B, P2, P1), up[::-1], down[::-1]
    best, _, cycles = optimal_cycles(bulb, 3, rng)
    assert value(bulb, up, down) == best, 'the paths of the construction are a choice of the B-paths'
    names = [names for C in [(up, down)] + cycles for names in (C, C[::-1])]
    assert case_of_bulb(bulb, [Structure(bulb, *paths) for paths in names]) == case, 'case for the choices of the B-paths'
    return small


def run(task):
    """All structures for one case and one seed: the numbers of their non-pole vertices, and the number of small ones."""
    case, number, seed, big = task
    name = case.translate({ord('α'): 'a', ord('β'): 'b', ord('γ'): 'g'})
    rng = random.Random(seed * 1000003 + zlib.crc32(name.encode()))
    other = random.Random(seed)
    sizes, small = [], 0
    for k in range(number):
        B, up, down = random_structure(case, rng, big)
        try:
            small += check(case, B, up, down, other)
        except AssertionError as error:
            raise AssertionError('case %s, seed %d, structure %d: %s' % (case, seed, k, error))
        sizes.append(len(B) - 2)
    return case, sizes, small


if __name__ == '__main__':
    arguments = sys.argv[1:]
    if arguments == ['all']:
        runs = [(2000, seed, False) for seed in (1, 2, 3)] + [(1000, seed, True) for seed in (4, 5, 6)]
    else:
        number, seed = [int(a) for a in arguments[:2]] + [100, 1][len(arguments):]
        runs = [(number, seed, arguments[2:] == ['big'])]
    start = time.time()
    sizes, small = {case: [] for case in CASES}, dict.fromkeys(CASES, 0)
    tasks = [(case,) + r for r in runs for case in CASES]
    with Pool() as pool:
        for k, (case, new, tested) in enumerate(pool.imap_unordered(run, tasks), 1):
            sizes[case] += new
            small[case] += tested
            if k % 82 == 0:
                print('%d structures checked   (%.0f s)' % (sum(map(len, sizes.values())), time.time() - start), flush=True)
    print('\ncase                structures   non-pole vertices   test of pathwidth')
    for case in CASES:
        print('%-18s  %10d   %7d to %3d   %17d' % (case, len(sizes[case]), min(sizes[case]), max(sizes[case]), small[case]))
    print('all cases           %10d   %7d to %3d   %17d' % (sum(map(len, sizes.values())), min(map(min, sizes.values())),
                                                            max(map(max, sizes.values())), sum(small.values())))
    print('OK: every structure satisfies all conditions')
