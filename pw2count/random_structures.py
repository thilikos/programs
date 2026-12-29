"""Random structures counted in the 82 cases of Section 5.

random_structure(case, rng, big) returns (B, up, down): a graph B with the poles P1 and P2 (see graphs.py), and the two
(p1,p2)-paths of the construction, named as in the description of the case. The builder of a case follows the figure and
the generating function of the case; if a case contains two configurations that differ by the exchange of p1 and p2, it
builds the one that the figure shows. The objects have the names of the table of the basic objects:

    H, H1            a lock, a 1-lock                     S, S1, S2     a sequence of at least 0, 1, 2 locks
    R, R1, R2        a rooted caterpillar (1-, 2-)        D, D0, D*     a door, a trivial door, a strong door
    Z, Z*            a rooted double caterpillar          L, L*         a link, a strong link
    P                a pencil                             F, F1, F+     a zone, a 1-zone, a +-zone

Sizes: a lock has at most two leaves, a link at most three paths of length two, a pencil at most three links, a zone at
most six crossing links, a sequence of locks at most four locks (eight if big is True), and a branch of a rooted
caterpillar at most three vertices that have a child (six if big is True). A vertex that receives a lock from two factors
of the generating function has at most four leaves.
"""

P1, P2 = 1, 2                                      # the poles; the other vertices are 3, 4, 5, ...

EDGE, PATH, STRONG = 'edge', 'path', 'strong'      # a lateral link: an edge, one path of length two, or a strong link


class Builder:
    def __init__(self, rng, big=False):
        self.rng, self.big = rng, big
        self.B = {P1: set(), P2: set()}

    def new(self):
        v = len(self.B) + 1
        self.B[v] = set()
        return v

    def edge(self, u, v):
        self.B[u].add(v)
        self.B[v].add(u)

    # implants on a vertex v

    def H(self, v, least=0):
        for _ in range(self.rng.randint(least, 2)):
            self.edge(v, self.new())

    def H1(self, v):
        self.H(v, 1)

    def _branch(self, v, length):
        for j in range(length):
            u = self.new()
            self.edge(v, u)
            self.H(u, 1 if j == length - 1 else 0)
            v = u

    def R(self, v):
        self.H(v)
        self._branch(v, self.rng.randint(0, 5 if self.big else 2))

    def R2(self, v):
        self.H(v)
        self._branch(v, self.rng.randint(1, 6 if self.big else 3))

    def R1(self, v):
        self.H1(v) if self.rng.random() < 0.5 else self.R2(v)

    def Z_star(self, v):
        self.H(v)
        for _ in range(2):
            self._branch(v, self.rng.randint(1, 3))

    def Z(self, v):
        self.Z_star(v) if self.rng.random() < 0.5 else self.R(v)

    # links and parts of a B-path; a part is the list of its vertices, read from a pole, without this pole

    def _size_of_link(self, strong=False):
        while True:
            edge, paths = self.rng.random() < 0.5, self.rng.randint(0, 3)
            if edge + paths > (1 if strong else 0):
                return edge, paths

    def L(self, u, v):
        """A link between u and v that contains no subpath of the B-paths."""
        edge, paths = self._size_of_link()
        if edge:
            self.edge(u, v)
        self._paths(u, v, paths)

    def _paths(self, u, v, number):
        for _ in range(number):
            w = self.new()
            self.edge(u, w)
            self.edge(w, v)

    def L_on_path(self, u, v, strong=False):
        """A link between u and v that contains the subpath of a B-path between u and v. Returns the internal vertices of
        this subpath; it has length two if the link contains a path of length two."""
        edge, paths = self._size_of_link(strong)
        if edge:
            self.edge(u, v)
        if not paths:
            return []
        x = self.new()
        self._paths(u, v, paths - 1)
        return [x]

    def S(self, least=0, most=3):
        result = []
        for _ in range(self.rng.randint(least, most + (4 if self.big else 0))):
            result.append(self.new())
            self.H(result[-1])
        return result

    def lateral(self, p, q, kind):
        """The lateral link between the pole p and the base q. Returns the internal vertices of the subpath."""
        if kind == EDGE:
            return []
        x = self.new()
        if kind == STRONG:                         # case (i): the subpath p x q and a link between p and q
            self.L(p, q)
        return [x]

    def door(self, p, kind, implant):
        q = self.new()
        implant(q)
        return self.lateral(p, q, kind) + [q]

    def D(self, p, kinds=(EDGE, STRONG, PATH)):
        kind = self.rng.choice(kinds)
        return self.door(p, kind, self.rng.choice((self.H1, self.R2)) if kind == EDGE else self.R)

    def D0(self, p):
        return self.door(p, EDGE, self.H1) if self.rng.random() < 0.5 else self.door(p, PATH, self.H)

    def D_star(self, p):
        kind = self.rng.choice((EDGE, STRONG, PATH))
        return self.door(p, kind, self.R if kind == STRONG else self.R2)

    def D2_star(self, p):
        return self.door(p, STRONG, self.R) if self.rng.random() < 0.5 else self.door(p, PATH, self.R2)

    def P(self, p, last=None):
        """The vertices of the pencil on the B-path, from q_first to q_last. The implant on q_last is not built. If last is
        given, it is the vertex q_last."""
        r, result = self.rng.randint(1, 3), []
        for h in range(r):
            if h > 0 and self.rng.randint(0, 1):   # a vertex that is not an endpoint of a link of the pencil
                result.append(self.new())
                self.H(result[-1])
            q = last if h == r - 1 and last is not None else self.new()
            result.append(q)
            if h < r - 1:
                self.H(q)
            self.L(p, q)
        return result

    def PH(self, p):
        Q = self.P(p)
        self.H(Q[-1])
        return Q

    def finish(self, up, down):
        """Adds the edges of the two paths; up and down are the lists of their internal vertices from p1 to p2."""
        up, down = [P1] + up + [P2], [P1] + down + [P2]
        for P in (up, down):
            for u, v in zip(P, P[1:]):
                self.edge(u, v)
        return self.B, up, down


# Subcase I.α.  Each function returns the internal vertices of the up-path and of the down-path, from p1 to p2.

ORDER = (EDGE, PATH, STRONG)


def I_alpha_1(b):
    if b.rng.random() < 0.4:
        return b.S(1, 4), []
    return b.S(1, 4), b.S(1, 4)


def I_alpha_2_1_a_i(b):
    d1, d2 = b.D(P1, ORDER), b.D(P2, ORDER)
    Q1, Q2 = b.PH(P1), b.PH(P2)
    return d1 + b.S() + Q1 + b.S() + Q2[::-1] + b.S() + d2[::-1], b.S()


def I_alpha_2_1_a_ii(b):
    d1, d2 = b.D(P1, ORDER), b.D(P2, ORDER)
    Q1 = b.PH(P1)
    Q2 = b.P(P2, last=Q1[-1])
    return d1 + b.S() + Q1 + Q2[-2::-1] + b.S() + d2[::-1], b.S()


def I_alpha_2_1_b(b):
    d1 = b.D(P1, ORDER)
    Q = b.PH(P1)
    summand = b.rng.choice(('SD', 'L', 'R1yL'))
    if summand == 'SD':
        d2 = b.D(P2, ORDER)
        rest = b.S() + d2[::-1]
    else:
        if summand == 'R1yL':                      # H y R1 = R2 is the implant on q_last
            b.R2(Q[-1])
        rest = b.L_on_path(Q[-1], P2)
    return d1 + b.S() + Q + rest, b.S()


def I_alpha_2_2_a(b):
    q = b.new()
    (b.Z_star if b.rng.random() < 0.5 else b.R2)(q)
    return [q], b.S()


def two_1_doors(b, u, v):
    """The implants of two 1-doors, at least one of which is strong."""
    for w, implant in zip((u, v), b.rng.choice(((b.R2, b.R2), (b.R2, b.H1), (b.H1, b.R2)))):
        implant(w)


def I_alpha_2_2_b_i(b):
    u, v = b.new(), b.new()
    two_1_doors(b, u, v)
    return [u, v], b.S()


def I_alpha_2_2_b_ii_x(b):
    q = b.new()
    b.Z(q)
    return b.L_on_path(P1, q, strong=True) + [q], b.S()


def I_alpha_2_2_b_ii_xx(b):
    x, q = b.new(), b.new()
    (b.Z_star if b.rng.random() < 0.5 else b.R2)(q)
    return [x, q], b.S()


def I_alpha_2_2_c_i_x(b):
    u, v, w = b.new(), b.new(), b.new()
    b.H(v)
    two_1_doors(b, u, w)
    return [u, v, w], b.S()


def a_1_door_and_a_2_door(b):
    """The base of a 1-door at p1, and a 2-door at p2; at least one of them is strong."""
    u = b.new()
    if b.rng.random() < 0.5:
        b.R2(u)
        return u, b.door(P2, b.rng.choice((PATH, STRONG)), b.R)
    b.H1(u)
    return u, b.D2_star(P2)


def I_alpha_2_2_c_i_xx(b):
    u, d2 = a_1_door_and_a_2_door(b)
    return [u] + d2[::-1], b.S()


def I_alpha_2_2_c_ii_x(b):
    q = b.new()
    (b.Z_star if b.rng.random() < 0.5 else b.R2)(q)
    return [b.new(), q, b.new()], b.S()


def I_alpha_2_2_c_ii_xx(b):
    q = b.new()
    b.Z(q)
    return [b.new(), q] + b.L_on_path(q, P2, strong=True), b.S()


def I_alpha_2_2_c_ii_xxx(b):
    q = b.new()
    b.Z(q)
    return b.L_on_path(P1, q, strong=True) + [q] + b.L_on_path(q, P2, strong=True), b.S()


def I_alpha_2_2_d_i(b):
    u, v = b.new(), b.new()
    two_1_doors(b, u, v)
    return [u] + b.S(2, 4) + [v], b.S()


def I_alpha_2_2_d_ii(b):
    u, d2 = a_1_door_and_a_2_door(b)
    return [u] + b.S(1, 3) + d2[::-1], b.S()


def I_alpha_2_2_d_iii(b):
    t = b.rng.random()
    if t < 0.5:
        d1, d2 = b.D2_star(P1), b.D2_star(P2)
    elif t < 0.75:
        d1, d2 = b.D2_star(P1), b.door(P2, PATH, b.H)
    else:
        d1, d2 = b.door(P1, PATH, b.H), b.D2_star(P2)
    return d1 + b.S() + d2[::-1], b.S()


def I_alpha_3_1(b):
    d1 = b.D(P1, ORDER)
    Q1 = b.PH(P1)
    up = d1 + b.S() + Q1 + b.S()
    d2 = b.D(P2, ORDER)
    Q2 = b.PH(P2)
    return up, (d2 + b.S() + Q2 + b.S())[::-1]


def I_alpha_3_2(b):
    d1 = b.D(P1, ORDER)
    Q = b.PH(P1)
    up = d1 + b.S() + Q + b.S()
    d2 = b.D_star(P2)
    return up, b.S() + d2[::-1]


def I_alpha_3_3(b):
    d1 = b.D_star(P1)
    up = d1 + b.S()
    d2 = b.D_star(P2)
    return up, b.S() + d2[::-1]


# Subcase I.β.  A structure consists of a zone and of four parts: the part of the up-path and of the down-path between p1
# and the leftmost crossing link, and the same for p2 and the rightmost crossing link. Let e be the endpoint of this
# crossing link on the path. The parts have the following names.
#
#     S, S1      a sequence of locks                        L* on e     a strong link between the pole and e
#     H1|S2      a 1-lock, or at least two locks            y  on e     an edge or a path of length two between them
#     D0, D, D*  a door and a sequence of locks             R2 on e     a link between them, and R2 on e
#     D* on e    a strong door with base e
#     D P S, D P on e (or with D0 or D* instead of D)       a door, a sequence of locks, a pencil, and either the lock on
#                                                           q_last and a sequence of locks, or q_last = e
#
# Zones: F, F1, and F+ (Table 5); 'L' is a single crossing link, and 'fan' is a zone whose crossing links have the same
# endpoint on the up-path.

SUBCASE_I_BETA = {
    # case           zone   up-path at p1    up-path at p2   down-path at p1 and at p2
    'I.β.1.1':       ('F',   'S',             'S',            'S', 'S'),
    'I.β.1.2.a':     ('F',   'D0 P S',        'S',            'S', 'S'),
    'I.β.1.2.b':     ('F',   'D0 P on e',     'S',            'S', 'S'),
    'I.β.1.3.a.i':   ('fan', 'D0 P on e',     'D0 P on e',    'S', 'S'),
    'I.β.1.3.a.ii.x': ('F',  'D0 P S',        'D0 P S',       'S', 'S'),
    'I.β.1.3.a.ii.xx': ('F', 'D0 P on e',     'D0 P S',       'S', 'S'),
    'I.β.1.3.a.ii.xxx': ('F1', 'D0 P on e',   'D0 P on e',    'S', 'S'),
    'I.β.1.3.b.i':   ('F',   'D0 P S',        'S',            'S', 'D0 P S'),
    'I.β.1.3.b.ii':  ('F',   'D0 P on e',     'S',            'S', 'D0 P S'),
    'I.β.1.3.b.iii': ('F+',  'D0 P on e',     'S',            'S', 'D0 P on e'),
    'I.β.1.3.b.iv':  ('L',   'D0 P on e',     'S',            'S', 'D0 P on e'),
    'I.β.2.1.a':     ('F',   'D*',            'S',            'S', 'S'),
    'I.β.2.1.b.i':   ('F',   'L* on e',       'S',            'S', 'S'),
    'I.β.2.1.b.ii':  ('F1',  'R2 on e',       'S',            'S', 'S'),
    'I.β.2.1.b.iii': ('fan', 'R2 on e',       'H1|S2',        'S', 'S'),
    'I.β.2.1.c':     ('F',   'D*',            'D*',           'S', 'S'),
    'I.β.2.1.d':     ('F',   'D* on e',       'D*',           'S', 'S'),
    'I.β.2.1.e.i':   ('F1',  'D* on e',       'D* on e',      'S', 'S'),
    'I.β.2.2.a.i.x': ('F',   'D* P S',        'H1|S2',        'S', 'S'),
    'I.β.2.2.a.i.xx': ('F',  'D P S',         'D*',           'S', 'S'),
    'I.β.2.2.a.ii.x': ('F',  'D* P S',        'y on e',       'S', 'S'),
    'I.β.2.2.a.ii.xx': ('F', 'D P S',         'D* on e',      'S', 'S'),
    'I.β.2.2.b.i.x': ('F',   'D* P on e',     'H1|S2',        'S', 'S'),
    'I.β.2.2.b.i.xx': ('F',  'D P on e',      'D*',           'S', 'S'),
    'I.β.2.2.b.ii.x': ('F',  'D* P on e',     'y on e',       'S', 'S'),
    'I.β.2.2.b.ii.xx': ('F', 'D P on e',      'D* on e',      'S', 'S'),
    'I.β.2.2.c.i':   ('F',   'D*',            'S',            'S', 'D0 P S'),
    'I.β.2.2.c.ii':  ('F',   'D*',            'S',            'S', 'D0 P on e'),
    'I.β.2.2.c.iii': ('F',   'D* on e',       'S',            'S', 'D0 P S'),
    'I.β.2.2.c.iv':  ('F',   'D* on e',       'S',            'S', 'D0 P on e'),
    'I.β.2.3.a.i':   ('F',   'D1 P S',        'D2 P S',       'S', 'S'),      # D1, D2: two doors, at least one of
    'I.β.2.3.a.ii':  ('F',   'D1 P on e',     'D2 P S',       'S', 'S'),      # which is strong
    'I.β.2.3.a.iii': ('F1',  'D1 P on e',     'D2 P on e',    'S', 'S'),
    'I.β.2.3.b':     ('fan', 'D1 P on e',     'D2 P on e',    'S', 'S'),
    'I.β.2.3.c.i':   ('F',   'D* P S',        'S',            'S', 'D0 P S'),
    'I.β.2.3.c.ii':  ('F',   ('D* P on e', 'D* P S'), 'S',    'S', ('D0 P S', 'D0 P on e')),     # two configurations
    'I.β.2.3.c.iii': ('F+',  'D* P on e',     'S',            'S', 'D0 P on e'),
    'I.β.2.3.c.iv':  ('L',   'D* P on e',     'S',            'S', 'D0 P on e'),
    'I.β.3.1.a':     ('F',   'D*',            'S',            'S', 'D*'),
    'I.β.3.1.b':     ('F',   'D* on e',       'S',            'S', 'D*'),
    'I.β.3.1.c':     ('F',   'D* on e',       'S',            'S', 'D* on e'),
    'I.β.3.2.a':     ('F',   'D* P S',        'S',            'S', 'D*'),
    'I.β.3.2.b':     ('F',   'D* P on e',     'S',            'S', 'D*'),
    'I.β.3.2.c':     ('F',   'D* P S',        'S',            'S', 'D* on e'),
    'I.β.3.2.d':     ('F',   'D* P on e',     'S',            'S', 'D* on e'),
    'I.β.3.3.a':     ('F',   'D* P S',        'S',            'S', 'D* P S'),
    'I.β.3.3.b':     ('F',   'D* P on e',     'S',            'S', 'D* P S'),
    'I.β.3.3.c':     ('F',   'D* P on e',     'S',            'S', 'D* P on e'),
}

PIECES = SQUARE, UP_TRIANGLE, DOWN_TRIANGLE = 'square', 'up triangle', 'down triangle'


def zone(b, kind):
    """The vertices of a zone on the up-path and on the down-path, from p1 to p2."""
    if kind == 'fan':
        u = b.new()
        b.H(u)
        return [u], fan(b, u)
    u, d = b.new(), b.new()
    b.H(u)
    b.H(d)
    U, D = [u], [d]
    b.L(u, d)
    if kind == 'L':
        pieces = ()
    elif kind == 'F1':
        pieces = ([DOWN_TRIANGLE] * b.rng.randint(0, 2) + [b.rng.choice((SQUARE, UP_TRIANGLE))]
                  + [b.rng.choice(PIECES) for _ in range(b.rng.randint(0, 2))])
    else:
        pieces = (b.rng.choice(PIECES) for _ in range(b.rng.randint(1 if kind == 'F+' else 0, 3)))
    for piece in pieces:
        if piece != DOWN_TRIANGLE:
            U += b.S(0, 2)
            U.append(b.new())
            b.H(U[-1])
        if piece != UP_TRIANGLE:
            D += b.S(0, 2)
            D.append(b.new())
            b.H(D[-1])
        b.L(U[-1], D[-1])
    return U, D


def fan(b, u):
    """One to three crossing links with the endpoint u on the up-path. Returns the vertices on the down-path."""
    D = []
    for j in range(b.rng.randint(1, 3)):
        if j > 0:
            D += b.S(0, 2)
        D.append(b.new())
        b.H(D[-1])
        b.L(u, D[-1])
    return D


def part(b, p, name, e, kind):
    """The part with the given name between the pole p and the endpoint e of a crossing link, read from p. kind is the
    lateral link of a strong door with base e."""
    if name in ('S', 'S1'):
        return b.S(len(name) - 1)
    if name == 'H1|S2':
        if b.rng.random() < 0.5:
            v = b.new()
            b.H1(v)
            return [v]
        return b.S(2, 4)
    if name == 'D* on e':
        (b.R if kind == STRONG else b.R2)(e)
        return b.lateral(p, e, kind)
    if name == 'L* on e':
        return b.lateral(p, e, STRONG)
    if name == 'y on e':
        return b.lateral(p, e, b.rng.choice((EDGE, PATH)))
    if name == 'R2 on e':
        result = b.lateral(p, e, b.rng.choice(ORDER))
        b.R2(e)
        return result
    door, *rest = name.split(' ', 1)
    result = {'D0': b.D0, 'D': b.D, 'D*': b.D_star}[door](p) + b.S(0, 2)
    if rest == ['P S']:
        result += b.PH(p) + b.S(0, 2)
    elif rest == ['P on e']:
        result += b.P(p, last=e)[:-1]
    return result


def subcase_I_beta(b, case):
    if case == 'I.β.2.1.e.ii':
        return I_beta_2_1_e_ii(b)
    kind, *names = SUBCASE_I_BETA[case]
    if isinstance(names[0], tuple):
        k = b.rng.choice((0, 1))
        names = [name[k] if isinstance(name, tuple) else name for name in names]
    if 'D1' in names[0]:
        d1, d2 = b.rng.choice((('D*', 'D'), ('D', 'D*'), ('D*', 'D*')))
        names = [name.replace('D1', d1).replace('D2', d2) for name in names]
    kinds = [b.rng.choice(ORDER) if name == 'D* on e' else None for name in names]
    U, D = zone(b, kind)
    parts = [part(b, p, name, e, k) for p, name, e, k in zip((P1, P2) * 2, names, (U[0], U[-1], D[0], D[-1]), kinds)]
    return parts[0] + U + parts[1][::-1], parts[2] + D + parts[3][::-1]


def I_beta_2_1_e_ii(b):
    """The two up-doors collide, and all crossing links end at their common base."""
    implant = b.rng.choice((b.R2, b.Z_star, b.H))
    q = b.new()
    implant(q)
    D = fan(b, q)
    kinds = (STRONG, STRONG) if implant == b.H else (b.rng.choice(ORDER), b.rng.choice(ORDER))
    left, right = b.lateral(P1, q, kinds[0]), b.lateral(P2, q, kinds[1])
    d1, d2 = b.S(), b.S()
    return left + [q] + right[::-1], d1 + D + d2[::-1]


# Case II

def horizontal_link(b, edge, paths):
    if edge:
        b.edge(P1, P2)
    b._paths(P1, P2, paths)


def II_alpha(b, case):
    number = int(case[-1])                         # cases 1, 2, 3: p1p2 is an edge; the implants on |X| vertices
    u, d = b.new(), b.new()
    for v in (u, d)[:(number - 1) % 3]:
        b.R1(v)
    horizontal_link(b, number <= 3, b.rng.randint(0 if number <= 3 else 1, 3))
    return [u], [d]


def Q2(b):
    """The down-path and the horizontal link in II.β: the four terms of the function Q2."""
    term, d = b.rng.randint(0, 3), b.new()
    if term >= 2:
        b.R1(d)
    horizontal_link(b, term in (0, 2), b.rng.randint(*((0, 3), (1, 3), (0, 2), (1, 2))[term]))
    return [d]


def strong_door_and_locks(b, p):
    """D1* S H y + D2* S, read from p."""
    if b.rng.random() < 0.5:
        return b.door(p, EDGE, b.R2) + b.S(1, 3)
    return b.D2_star(p) + b.S()


def special_case(b):
    """A path with two colliding strong doors. Returns the path and the poles at which a door stays."""
    while True:
        kinds = b.rng.choice(ORDER), b.rng.choice(ORDER)
        if kinds not in ((EDGE, EDGE), (STRONG, STRONG)):
            break
    q = b.new()
    (b.R2 if STRONG not in kinds or b.rng.random() < 0.5 else b.R)(q)
    left, right = b.lateral(P1, q, kinds[0]), b.lateral(P2, q, kinds[1])
    return left + [q] + right[::-1], [p for p, kind in zip((P1, P2), kinds) if kind == STRONG]


def path_with_a_strong_door(b, configuration):
    if configuration == 'special case':
        return special_case(b)
    path = strong_door_and_locks(b, configuration)
    return path if configuration == P1 else path[::-1], [configuration]


def DSPHS(b, p):
    """D S P H S, read from p."""
    d = b.D(p)
    Q = b.PH(p)
    return d + b.S(0, 2) + Q + b.S(0, 2)


def II_beta(b, case):
    down = Q2(b)
    if case == 'II.β.1.1':
        return b.S(2, 4), down
    if case == 'II.β.1.2':
        return path_with_a_strong_door(b, b.rng.choice((P1, P2, 'special case')))[0], down
    return DSPHS(b, P1) if b.rng.random() < 0.5 else DSPHS(b, P2)[::-1], down


def II_gamma(b, case):
    edge, paths = b.rng.random() < 0.5, b.rng.randint(0, 2)
    horizontal_link(b, edge or paths == 0, paths)
    if case == 'II.γ.1.1':
        return b.S(2, 4), b.S(2, 4)
    if case == 'II.γ.1.2':
        return path_with_a_strong_door(b, b.rng.choice((P1, P2, 'special case')))[0], b.S(2, 4)
    if case == 'II.γ.1.3':
        configurations = b.rng.choice((P1, 'special case')), b.rng.choice((P2, 'special case'))
        (up, at_up), (down, at_down) = (path_with_a_strong_door(b, c) for c in configurations)
        return None if set(at_up) & set(at_down) else (up, down)            # not both strong doors stay at one pole
    up = DSPHS(b, P1)
    if case == 'II.γ.2':
        d2 = b.D(P2)
        return up, (d2 + b.S(1 if len(d2) == 1 else 0))[::-1]
    return up, DSPHS(b, P2)[::-1]


CASES = (['I.α.1', 'I.α.2.1.a.i', 'I.α.2.1.a.ii', 'I.α.2.1.b', 'I.α.2.2.a', 'I.α.2.2.b.i', 'I.α.2.2.b.ii.x',
          'I.α.2.2.b.ii.xx', 'I.α.2.2.c.i.x', 'I.α.2.2.c.i.xx', 'I.α.2.2.c.ii.x', 'I.α.2.2.c.ii.xx', 'I.α.2.2.c.ii.xxx',
          'I.α.2.2.d.i', 'I.α.2.2.d.ii', 'I.α.2.2.d.iii', 'I.α.3.1', 'I.α.3.2', 'I.α.3.3']
         + sorted(list(SUBCASE_I_BETA) + ['I.β.2.1.e.ii'])
         + ['II.α.%d' % k for k in range(1, 7)] + ['II.β.1.1', 'II.β.1.2', 'II.β.2']
         + ['II.γ.1.1', 'II.γ.1.2', 'II.γ.1.3', 'II.γ.2', 'II.γ.3'])


def random_structure(case, rng, big=False):
    paths = None
    while paths is None:
        b = Builder(rng, big)
        if case.startswith('I.α'):
            paths = globals()[case.replace('α', 'alpha').replace('.', '_')](b)
        else:
            family = {'I.β': subcase_I_beta, 'II.α': II_alpha, 'II.β': II_beta, 'II.γ': II_gamma}
            paths = family['.'.join(case.split('.')[:2])](b, case)
    return b.finish(*paths)
