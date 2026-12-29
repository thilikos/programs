"""Generating functions as truncated power series in x (vertices) and y (edges) with exact coefficients.

labeled_objects(N), unlabeled_objects(N)   the basic objects of Table 5 and of Table 6
cases(N, labeled)                          the generating functions of the 82 cases of Section 5
bulbs(N, labeled)                          B(x,y) and B_u(x,y): the sum of y and of the 82 functions

All series contain the powers of x up to x^N. In the labeled case they are exponential generating functions: the
number of labeled objects with n vertices and m edges is n! times the coefficient of x^n y^m.
"""
import os
from fractions import Fraction
from math import factorial

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')


class Series:
    """A polynomial in x and y: a dictionary that maps (i, j) to the coefficient of x^i y^j, for i <= Series.order."""
    order = 7

    def __init__(self, coefficients=()):
        self.c = {k: v for k, v in dict(coefficients).items() if v and k[0] <= Series.order}

    @staticmethod
    def _make(f):
        return f if isinstance(f, Series) else Series({(0, 0): Fraction(f)})

    def __add__(self, other):
        c = dict(self.c)
        for k, v in Series._make(other).c.items():
            c[k] = c.get(k, 0) + v
        return Series(c)

    def __neg__(self):
        return Series({k: -v for k, v in self.c.items()})

    def __sub__(self, other):
        return self + -Series._make(other)

    def __rsub__(self, other):
        return Series._make(other) - self

    def __mul__(self, other):
        c = {}
        for (i, j), u in self.c.items():
            for (k, l), v in Series._make(other).c.items():
                if i + k <= Series.order:
                    c[i + k, j + l] = c.get((i + k, j + l), 0) + u * v
        return Series(c)

    __radd__, __rmul__ = __add__, __mul__

    def __pow__(self, n):
        result = Series({(0, 0): Fraction(1)})
        for _ in range(n):
            result = result * self
        return result

    def at_powers(self, k):
        """The series f(x^k, y^k)."""
        return Series({(k * i, k * j): v for (i, j), v in self.c.items()})

    def substitute_x(self, g):
        """The series f(g, y), where g has no term without x."""
        result = Series()
        for i in range(Series.order + 1):
            result = result + Series({(0, j): v for (k, j), v in self.c.items() if k == i}) * g ** i
        return result

    def divide_by_x(self):
        """The series f/x. The highest coefficient of the result is not known, because f is truncated."""
        return Series({(i - 1, j): v for (i, j), v in self.c.items()})

    def numbers(self, n, labeled):
        """The numbers of objects with n vertices, as a dictionary: number of edges -> number of objects."""
        factor = factorial(n) if labeled else 1
        result = {j: v * factor for (i, j), v in sorted(self.c.items()) if i == n}
        assert all(v.denominator == 1 for v in result.values()), 'a number of objects is not an integer'
        return {j: int(v) for j, v in result.items()}

    def total(self, n, labeled):
        return sum(self.c.get(k, 0) for k in self.c if k[0] == n) * (factorial(n) if labeled else 1)


def seq(f):
    """1/(1-f): sequences."""
    result = power = Series({(0, 0): Fraction(1)})
    for _ in range(Series.order):
        power = power * f
        result = result + power
    return result


def exp(f):
    result = power = Series({(0, 0): Fraction(1)})
    for k in range(1, Series.order + 1):
        power = power * f * Fraction(1, k)
        result = result + power
    return result


def _operators(labeled):
    """The operators and constants that are used in the expressions of the folder data/."""

    def set_ge(k):
        def operator(f):                     # f is always x*y**2: paths of length two
            if not labeled:
                return f ** k * seq(f)       # vertices without labels: one multiset for each size
            result = exp(f)
            for i in range(k):
                result = result - f ** i * Fraction(1, factorial(i))
            return result
        return operator

    names = {'half': Fraction(1, 2), 'seq': seq, 'seq_ge1': lambda f: seq(f) - 1, 'square': lambda f: f.at_powers(2)}
    names.update({'set_ge%d' % k: set_ge(k) for k in range(4)})
    return names


def doors_and_zones(o):
    """Adds the other entries of Table 5 to the dictionary o, which contains x, y, H, L, half, seq, labeled and, in the
    unlabeled case, square. The values can be series, numbers, or formulas."""
    x, y, half, seq = o['x'], o['y'], o['half'], o['seq']
    o['H1'] = o['H'] - x
    o['S'] = y * seq(y * o['H'])
    o['S1'] = o['H'] * seq(y * o['H'])
    o['S2'] = o['S1'] - o['H']
    o['L2'] = o['L'] - y
    o['L_star'] = o['L2'] - x * y ** 2
    o['P'] = o['L'] + o['L'] * o['H'] * y * seq(y * (o['H'] + o['L'] * o['H'])) * o['L']
    o['R'] = o['H'] + o['H'] * y * seq(y * o['H']) * o['H1']
    o['R1'] = o['R'] - x
    o['R2'] = o['R'] - o['H']
    if o['labeled']:
        o['Z_star'] = o['H'] * half * (y * o['R1']) ** 2
    else:
        o['Z_star'] = o['H'] * y ** 2 * half * (o['R1'] ** 2 + o['square'](o['R1']))
    o['Z'] = o['R'] + o['Z_star']
    o['D1'] = y * o['R1']
    o['D2'] = o['L2'] * o['R']
    o['D1_star'] = y * o['R2']
    o['D2_star'] = o['L_star'] * o['R'] + x * y ** 2 * o['R2']
    o['D'] = o['D1'] + o['D2']
    o['D_star'] = o['D1_star'] + o['D2_star']
    o['D0'] = y * o['H1'] + x * y ** 2 * o['H']
    triangle = o['S'] * o['L'] * o['H']
    square = (o['S'] * o['H']) ** 2 * o['L']
    o['F'] = seq(square + triangle * 2)
    o['F1'] = seq(triangle) * (square + triangle) * o['F']
    o['F_plus'] = o['F'] - 1
    return o


def _start(N, labeled):
    Series.order = N
    x, y = Series({(1, 0): Fraction(1)}), Series({(0, 1): Fraction(1)})
    return dict(_operators(labeled), x=x, y=y, labeled=labeled)


def labeled_objects(N):
    """The exponential generating functions of Table 5."""
    o = _start(N + 1, True)                                  # one more power, because T is divided by x
    x, y, half = o['x'], o['y'], o['half']
    o['H'] = x * exp(y * x)
    o['L'] = o['set_ge1'](x * y ** 2) + y * o['set_ge0'](x * y ** 2)
    o['J'] = o['H'] + half * y * (o['H'] - x) ** 2 * seq(y * o['H']) - half * y * x ** 2
    o['T'] = x * (o['J'].substitute_x((1 + y) * x) - o['J'])
    o['W'] = x * exp(o['T'].divide_by_x())
    return doors_and_zones(o)


def unlabeled_objects(N):
    """The ordinary generating functions of Table 6, and the entries of Table 5 that are built from them."""
    o = _start(N + 1, False)
    x, y, half = o['x'], o['y'], o['half']
    o['H'] = H = x * seq(x * y)
    o['L'] = (1 + y) * seq(y ** 2 * x) - 1
    A = (H - x) * seq(y * H)
    o['J'] = H + half * y * (H - x) ** 2 * seq(y * H) + half * (y + y ** 2 * H) * A.at_powers(2)
    H_o = (1 + y) * x * seq(x * y) * seq(x * y ** 2)
    A_o = (H_o - (1 + y) * x) * seq(y * H_o)
    J_o = (H_o - x ** 2 * y ** 2 + half * y * (H_o - (1 + y) * x) ** 2 * seq(y * H_o)
           + half * (y + y ** 2 * H_o) * A_o.at_powers(2))
    o['T'] = x * (J_o - o['J'])
    t = o['T'].divide_by_x()
    exponent = Series()
    for i in range(1, Series.order + 1):
        exponent = exponent + t.at_powers(i) * Fraction(1, i)
    o['W'] = x * exp(exponent)
    return doors_and_zones(o)


def expressions(labeled=True):
    """The expressions of the generating functions of the 82 cases: a dictionary, name of the case -> expression."""
    result = {}
    for filename in ('cases.txt',) if labeled else ('cases.txt', 'cases_unlabeled.txt'):
        with open(os.path.join(DATA, filename), encoding='utf-8') as f:
            for line in f:
                if not line.startswith('#'):
                    name, expression = line.rstrip('\n').split('\t')
                    result[name] = expression
    return result


def evaluate_cases(objects, labeled=True):
    """The values of the 82 generating functions, computed with the given objects (series, numbers, or formulas)."""
    table = expressions(labeled)
    names = dict(objects, Q2=eval(table.pop('Q2'), dict(objects)))
    return {name: eval(expression, dict(names)) for name, expression in table.items()}


def cases(N, labeled=True):
    """The generating functions of the 82 cases as series, up to x^N."""
    result = evaluate_cases(labeled_objects(N) if labeled else unlabeled_objects(N), labeled)
    Series.order = N
    return {name: Series(f.c) for name, f in result.items()}


def bulbs(N, labeled=True):
    """B(x,y) or B_u(x,y): the trivial bulb and the sum of the 82 functions, up to x^N."""
    table = cases(N, labeled)
    return sum(table.values(), Series({(0, 1): Fraction(1)}))


if __name__ == '__main__':
    N = 8
    print('labeled abstract bulbs with 0, 1, ..., %d non-pole vertices:' % N)
    B = bulbs(N)
    print('  ', *(B.total(n, True) for n in range(N + 1)))
    print('isomorphism classes of abstract bulbs with 0, 1, ..., %d non-pole vertices:' % N)
    B = bulbs(N, labeled=False)
    print('  ', *(B.total(n, False) for n in range(N + 1)))
