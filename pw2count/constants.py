"""Appendix C, paragraph "Numerical values": the constants of Sections 7 and 8.

The program computes the numerical values that the paper states, prints them with more digits, and checks that they agree
with the stated values in all stated digits.

  1. Labeled case, with 40 significant digits: xi, rho_B, h'(rho_B), c_B, rho_D, and gamma = 1/rho_D.
  2. Unlabeled case, with 50 significant digits: the zeros of h_u(x) and of 1-x-3x^2+x^3, and the constants with index u.
     The sum over i in W_u(x) is stopped when its terms are smaller than 10^(-55).
  3. The means and variances of the limit laws, with 30 significant digits. The functions B(x,y) and B_u(x,y) are the sum
     of y and of the generating functions of the 82 cases. A mean and a variance are computed from the first two derivatives
     at 1 of the function rho(t) that the equation of the limit law defines. The formula of the lemma that shows that the
     variances are positive gives the same variances.
  4. The estimate phi_n(alpha) of [z^n] exp(alpha/(1-z)), for some complex numbers alpha.

usage:  python3 constants.py        (about three seconds; needs the package mpmath)
"""
from mpmath import diff, exp, findroot, mp, mpc, mpf, nstr, pi, polyroots, sqrt

import closed_forms
import series


def check(name, value, stated):
    """Prints a value, and checks that it agrees with the value stated in the paper in all stated digits."""
    print('    %-34s %-22s paper: %s' % (name, nstr(value, 15), stated))
    decimals = len(stated.split('.')[1])
    assert abs(value - mpf(stated)) <= mpf(10) ** -decimals / 2, name


# Stems: W(x,y) and W_u(x,y), and at y = 1 the expressions in the proofs of the lemmas on the singularities

def W(x, y=1):
    def J(x):
        H = x * exp(x * y)
        return H + y * (H - x) ** 2 / (2 * (1 - y * H)) - y * x ** 2 / 2
    return x * exp(J((1 + y) * x) - J(x))


def Q(x, y):
    """The series T(x,y)/x of the unlabeled apex caterpillars."""
    def A(x, y):
        H = x / (1 - x * y)
        return (H - x) / (1 - y * H)

    def A_o(x, y):
        H_o = (1 + y) * x / ((1 - x * y) * (1 - x * y ** 2))
        return (H_o - (1 + y) * x) / (1 - y * H_o)

    H, H_o = x / (1 - x * y), (1 + y) * x / ((1 - x * y) * (1 - x * y ** 2))
    J = H + y * (H - x) ** 2 / (2 * (1 - y * H)) + (y + y ** 2 * H) * A(x ** 2, y ** 2) / 2
    J_o = (H_o - x ** 2 * y ** 2 + y * (H_o - (1 + y) * x) ** 2 / (2 * (1 - y * H_o))
           + (y + y ** 2 * H_o) * A_o(x ** 2, y ** 2) / 2)
    return J_o - J


def W_u(x, y=1):
    total, i, term = 0, 1, 1
    while abs(term) >= mpf(10) ** (-mp.dps - 5):
        term = Q(x ** i, y ** i) / i
        total, i = total + term, i + 1
    return x * exp(total)


# Bulbs, with the variable y

def locks_and_links(x, y, labeled):
    """The series H and L."""
    if labeled:
        return x * exp(x * y), (1 + y) * exp(x * y ** 2) - 1
    return x / (1 - x * y), (1 + y) / (1 - x * y ** 2) - 1


def objects(x, y, labeled):
    """The values of the series of the basic objects."""
    def set_ge(k):
        if labeled:
            return lambda f: exp(f) - sum(f ** j / mp.factorial(j) for j in range(k))
        return lambda f: f ** k / (1 - f)

    o = {'x': x, 'y': y, 'half': mpf(1) / 2, 'labeled': labeled, 'square': Values.square,
         'seq': lambda f: 1 / (1 - f), 'seq_ge1': lambda f: f / (1 - f)}
    o.update(('set_ge%d' % k, set_ge(k)) for k in range(4))
    o['H'], o['L'] = locks_and_links(x, y, labeled)
    return series.doors_and_zones(o)


class Values:
    """The values of a series f(x,y) at (x,y), (x^2,y^2), and (x^4,y^4). For a series that contains a term g(x^2,y^2), the
    last value or the last two values are missing."""

    def __init__(self, *values):
        self.values = values

    def square(self):
        """The series f(x^2,y^2)."""
        return Values(*self.values[1:])


def _operator(function):
    def method(self, other):
        return Values(*map(function, self.values, other.values if isinstance(other, Values) else (other,) * 3))
    return method


Values.__add__ = Values.__radd__ = _operator(lambda a, b: a + b)
Values.__sub__ = _operator(lambda a, b: a - b)
Values.__rsub__ = _operator(lambda a, b: b - a)
Values.__mul__ = Values.__rmul__ = _operator(lambda a, b: a * b)
Values.__truediv__ = _operator(lambda a, b: a / b)
Values.__rtruediv__ = _operator(lambda a, b: b / a)
Values.__pow__ = _operator(lambda a, b: a ** b)


def B(x, y=1):
    return y + sum(series.evaluate_cases(objects(x, mpf(y), True), True).values())


def B_u(x, y=1):
    o = objects(Values(x, x ** 2, x ** 4), Values(mpf(y), mpf(y) ** 2, mpf(y) ** 4), False)
    return y + sum(f.values[0] for f in series.evaluate_cases(o, False).values())


def pieces_of_zones(x, y, labeled):
    """The series I(x,y), the sum of the series of the square and of the two triangles; F = 1/(1-I)."""
    H, L = locks_and_links(x, y, labeled)
    S = y / (1 - y * H)
    return (S * H) ** 2 * L + 2 * S * L * H


# 1 and 2: the values at y = 1

def labeled_values():
    mp.dps = 40
    print('labeled case')
    xi = findroot(lambda x: x * exp(x) - 1, 0.57)
    check('xi', xi, '0.567143')
    check('1/xi', 1 / xi, '1.76322')
    check('xi/2', xi / 2, '0.283572')

    def h(x):
        return closed_forms.h(x, exp(x))

    rho_B = findroot(h, 0.19)
    check('rho_B', rho_B, '0.192568')
    check('1/rho_B', 1 / rho_B, '5.192967')
    check("h'(rho_B)", diff(h, rho_B), '-6.3745')
    x = rho_B * (1 - mpf(10) ** -15)
    check('c_B', (1 - x / rho_B) * closed_forms.B(x, exp(x)), '0.378740')
    rho_D = findroot(lambda x: W(x) * closed_forms.B(x, exp(x)) - 1, 0.176)
    check('rho_D', rho_D, '0.175908')
    check('gamma = 1/rho_D', 1 / rho_D, '5.684787')
    assert 0 < rho_D < rho_B < xi / 2 and h(xi / 2) < 0
    return rho_B, rho_D


def unlabeled_values():
    mp.dps = 50
    print('unlabeled case')
    check('2 - sqrt(3)', 2 - sqrt(3), '0.267949')
    zeros = sorted(polyroots([-1, 9, -7, 1]))
    for zero, stated in zip(zeros, ('0.186781', '0.656363', '8.156856')):
        check('zero of h_u', zero, stated)
    for zero, stated in zip(sorted(map(abs, polyroots([1, -3, -1, 1]))), ('0.460811', '0.675131', '3.214320')):
        check('|zero of 1-x-3x^2+x^3|', zero, stated)
    rho_B = zeros[0]
    check('1/rho_(B_u)', 1 / rho_B, '5.353856')
    check("h_u'(rho_(B_u))", diff(closed_forms.h_u, rho_B), '-3.7426')
    x = rho_B * (1 - mpf(10) ** -20)
    check('c_(B_u)', (1 - x / rho_B) * closed_forms.B_u(x), '0.399247')
    rho_D = findroot(lambda x: W_u(x) * closed_forms.B_u(x) - 1, 0.17)
    check('rho_(D_u)', rho_D, '0.169952')
    check('gamma_u = 1/rho_(D_u)', 1 / rho_D, '5.884029')
    check('rho_(B_u)^2', rho_B ** 2, '0.034887')
    assert rho_B ** 2 < rho_D < rho_B < 2 - sqrt(3)
    return rho_B, rho_D


# 3: the limit laws

def limit_law(name, f, start, stated_mean, stated_variance):
    """The mean and the variance (per vertex) for the function rho(t) with f(rho(t), t) = 1. The value rho(1) must be equal
    to start, which was computed from the closed forms."""
    def rho(t):
        return findroot(lambda x: f(x, t) - 1, start)

    r, first, second = rho(1), diff(rho, 1), diff(rho, 1, 2)
    assert abs(r - start) < mpf(10) ** -25
    mean, variance = -first / r, -second / r - first / r + (first / r) ** 2
    check(name + ', mean', mean, stated_mean)
    check(name + ', variance', variance, stated_variance)

    def g(a, b):
        """The series f with x = r e^a and t = e^b: the derivatives with respect to a and b multiply the coefficient of
        x^i t^j by i and by j."""
        return f(r * exp(a), exp(b))

    theta = first / r
    formula = ((diff(g, (0, 0), (2, 0)) * theta ** 2 + 2 * diff(g, (0, 0), (1, 1)) * theta + diff(g, (0, 0), (0, 2)))
               / diff(g, (0, 0), (1, 0)))
    assert abs(formula - variance) < mpf(10) ** -8, 'formula for the variance'


def limit_laws(rho_B, rho_D, labeled):
    mp.dps = 30
    print('limit laws, %s case' % ('labeled' if labeled else 'unlabeled'))
    stems, bulbs = (W, B) if labeled else (W_u, B_u)
    stated = {True: {'edges': ('1.5116', '0.2337'), 'bulbs': ('0.0862', '0.0838'), 'non-trivial': ('0.0664', '0.0384'),
                     'edges of a bulb': ('1.5642', '0.2216')},
              False: {'edges': ('1.5079', '0.2482'), 'bulbs': ('0.0881', '0.0833'), 'non-trivial': ('0.0679', '0.0381'),
                      'edges of a bulb': ('1.5614', '0.2400')}}[labeled]
    limit_law('edges', lambda x, y: stems(x, y) * bulbs(x, y), rho_D, *stated['edges'])
    limit_law('bulbs', lambda x, v: v * stems(x) * bulbs(x), rho_D, *stated['bulbs'])
    limit_law('non-trivial bulbs', lambda x, w: stems(x) * (1 + w * (bulbs(x) - 1)), rho_D, *stated['non-trivial'])
    limit_law('edges of a bulb', lambda x, y: pieces_of_zones(x, y, labeled), rho_B, *stated['edges of a bulb'])


# 4: the estimate of [z^n] exp(alpha/(1-z))

def exponential_of_a_pole():
    """The coefficients f_n of exp(alpha/(1-z)) satisfy (n+1) f_(n+1) = (2n+alpha) f_n - (n-1) f_(n-1)."""
    mp.dps = 40
    print('sqrt(n) |f_n/phi_n(alpha) - 1|, for f_n = [z^n] exp(alpha/(1-z)):')
    for alpha in (mpf(1), mpc(1, 0.5), mpc(0.8, -0.3), mpc(-0.5, 1), mpf('0.05')):
        previous, f, values = exp(alpha), alpha * exp(alpha), []
        for n in range(1, 4001):
            if n in (10, 100, 1000, 4000):
                phi = alpha ** 0.25 * exp(alpha / 2) * exp(2 * sqrt(alpha * n)) / (2 * sqrt(pi) * mpf(n) ** 0.75)
                values.append(sqrt(n) * abs(f / phi - 1))
            previous, f = f, ((2 * n + alpha) * f - (n - 1) * previous) / (n + 1)
        print('    alpha = %-14s n = 10, 100, 1000, 4000:  %s' % (nstr(alpha, 4), '  '.join(nstr(v, 5) for v in values)))
        assert max(values) < 2


if __name__ == '__main__':
    labeled, unlabeled = labeled_values(), unlabeled_values()
    limit_laws(*labeled, labeled=True)
    limit_laws(*unlabeled, labeled=False)
    exponential_of_a_pole()
    print('OK: all values agree with the values stated in the paper')
