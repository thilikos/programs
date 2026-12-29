"""Appendix B: the closed forms of B(x) and of B_u(x).

The program follows the three steps of Appendix B, at y = 1. It writes the series of the basic objects as rational functions
of x and E = e^x in the labeled case, and of x in the unlabeled case; it substitutes them in the generating functions of the
82 cases; and it adds the results and the term 1 of the trivial bulb. All computations are exact. The two sums are equal to
the closed forms that Section 7 states (data/closed_forms.txt contains the polynomials of these closed forms).

The functions B(x, e) and B_u(x) of this module evaluate the closed forms; e is the value of e^x.

usage:  python3 closed_forms.py        (about one second; needs the package sympy)
"""
import os
from fractions import Fraction
from math import factorial

import series

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')


def _read():
    result = {}
    with open(os.path.join(DATA, 'closed_forms.txt'), encoding='utf-8') as f:
        for line in f:
            if not line.startswith('#'):
                name, coefficients = line.split('\t')
                result[name] = list(map(int, coefficients.split()))
    return result


POLYNOMIALS = _read()


def evaluate(name, x):
    return sum((c * x ** k for k, c in enumerate(POLYNOMIALS[name]) if c), 0 * x)


def h(x, e):
    """The function whose smallest positive zero is rho_B."""
    return 2 * x ** 2 * e ** 3 - 4 * x * e ** 2 + 1


def h_u(x):
    """The polynomial whose smallest positive zero is rho_(B_u)."""
    return 1 - 7 * x + 9 * x ** 2 - x ** 3


def numerator_and_denominator(x, e):
    return (sum((evaluate('p%d' % k, x) * e ** k for k in range(11)), 0 * x),
            8 * (1 - x * e) ** 2 * (1 - 2 * x * e ** 2) * h(x, e))


def numerator_and_denominator_u(x):
    return evaluate('p_u', x), ((1 - x) ** 3 * (1 + x) * (1 - 2 * x) ** 2 * (1 - 2 * x ** 2) * (1 - 4 * x + x ** 2)
                                * h_u(x) * (1 - x - 3 * x ** 2 + x ** 3))


def B(x, e):
    numerator, denominator = numerator_and_denominator(x, e)
    return numerator / denominator


def B_u(x):
    numerator, denominator = numerator_and_denominator_u(x)
    return numerator / denominator


# Steps (1) to (3) of Appendix B

def rational_functions(labeled):
    """The field of rational functions, and the series of the basic objects at y = 1 as elements of this field."""
    from sympy import QQ
    from sympy.polys.fields import field
    if labeled:
        K, x, E = field('x,E', QQ)
        o = {'H': x * E, 'L': 2 * E - 1}
        for k in range(4):                                   # set_ge<k> is applied to x y^2 = x only
            o['set_ge%d' % k] = lambda f, k=k: E - sum((x ** j / factorial(j) for j in range(k)), K(0))
    else:
        K, x = field('x', QQ)
        o = {'H': x / (1 - x), 'L': (1 + x) / (1 - x)}
        for k in range(4):
            o['set_ge%d' % k] = lambda f, k=k: f ** k / (1 - f)

        def square(f):
            """The rational function f(x^2)."""
            above, below = (K.ring.from_dict({(2 * i,): c for (i,), c in p.terms()}) for p in (f.numer, f.denom))
            return K(above) / K(below)

        o['square'] = square
    o.update(x=x, y=K(1), half=K(1) / 2, labeled=labeled, seq=lambda f: 1 / (1 - f), seq_ge1=lambda f: f / (1 - f))
    return K, series.doors_and_zones(o)


def check(labeled):
    from sympy import factor
    K, o = rational_functions(labeled)
    print('the %s case:' % ('labeled' if labeled else 'unlabeled'))
    for name in 'H H1 S S1 S2 L L2 L_star P R R1 R2 Z_star D2 D0 D1_star D2_star F F1 F_plus'.split():
        print('    %-7s = %s' % (name, factor(o[name].as_expr())))
    total = sum(series.evaluate_cases(o, labeled).values(), K(1))
    numerator, denominator = (numerator_and_denominator if labeled else numerator_and_denominator_u)(*K.gens)
    assert total == numerator / denominator, 'the sum is not equal to the closed form'
    # the fraction is written in lowest terms: numerator and denominator have no common divisor of positive degree
    assert total.denom.degrees() == denominator.numer.degrees()
    print('    the sum of the 82 functions and of the term 1 is equal to the closed form')


if __name__ == '__main__':
    check(labeled=True)
    check(labeled=False)
    # the coefficients of the power series of the closed forms, for the numbers of bulbs stated in Section 7
    N = 8
    x = series.Series({(1, 0): Fraction(1)})
    for labeled, title in ((True, 'labeled abstract bulbs'), (False, 'isomorphism classes of abstract bulbs')):
        expected = series.bulbs(N, labeled)
        above, below = numerator_and_denominator(x, series.exp(x)) if labeled else numerator_and_denominator_u(x)
        c = below.c[0, 0]
        B_series = above * series.seq(1 - below * Fraction(1, c)) * Fraction(1, c)
        numbers = [B_series.total(n, labeled) for n in range(N + 1)]
        assert numbers == [expected.total(n, labeled) for n in range(N + 1)]
        print('%s with 0, ..., %d non-pole vertices, from the closed form: %s' % (title, N, ' '.join(map(str, numbers))))
    print('OK')
