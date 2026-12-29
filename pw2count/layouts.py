"""The layouts of Subsection 5.6 for the structures counted in the cases.

layout_of(case, s) returns the layout that the text chooses for a structure counted in the given case: s is the object
Structure of classification.py for the two paths of the construction, named as in the description of the case. The
functions omega, lambda_, and theta place the blocks of the layouts Omega(X, z_X; Y, z_Y), Lambda(P, P'), and Theta(X) in
the order of the text.
"""
from classification import DOWN, LOCK, UP
from graphs import components, is_connected


class Layout:
    """A layout that is built from left to right."""

    def __init__(self, s):
        self.s, self.B, self.block = s, s.bulb.B, s.bulb.block
        self.p1, self.p2 = s.bulb.poles
        self.cycle = set(s.paths[UP]) | set(s.paths[DOWN])
        self.order, self.placed = [], set()

    def _put(self, v):
        self.order.append(v)
        self.placed.add(v)

    def place(self, *vertices):
        """Places the vertices in the given order. Right after each vertex v, the leaves adjacent to v and the middle
        vertices of chords with second endpoint v are placed."""
        for v in vertices:
            self._put(v)
            for w in self.B[v]:
                if len(self.B[w]) == 1:
                    self._put(w)
                elif w in self.block and w not in self.cycle and self.B[w] <= self.placed:
                    self._put(w)

    def _branches(self, v):
        """The paths s_1, ..., s_k of the implant on v, whose vertices have a child when the implant is rooted at v."""
        for s in self.B[v] - self.block:
            branch, previous = [], v
            while s is not None and len(self.B[s]) >= 2:
                branch.append(s)
                previous, s = s, next((w for w in self.B[s] if w != previous and len(self.B[w]) >= 2), None)
            if branch:
                yield branch

    def caterpillar_before(self, b):
        """Places one rooted caterpillar of the implant on b before b, if this implant is not a lock."""
        for branch in self._branches(b):
            self.place(*reversed(branch))
            break

    def caterpillar_after(self, b):
        """Places the remaining rooted caterpillar of the implant on b after b."""
        for branch in self._branches(b):
            if branch[0] not in self.placed:
                self.place(*branch)

    def from_p2(self, side, first, last):
        """The vertices of a B-path from first to last, in the order from p2 to p1. If last is None, up to the neighbor of
        p1; if first is None, from the neighbor of p2."""
        P = self.s.paths[side][::-1]
        start = 1 if first is None else P.index(first)
        end = len(P) - 2 if last is None else P.index(last)
        return P[start:end + 1]

    def base_first(self, side, last):
        """The blocks (Omega_1), (Lambda_1), and (Theta_1): the p2-base b of the path, preceded by a rooted caterpillar of
        the implant on b if this implant is not a lock; the internal vertices of the p2-lateral link; the vertices that
        follow b, up to last."""
        b = self.s.door[side, 1].base
        self.caterpillar_before(b)
        self.place(b, *self.from_p2(side, None, b)[:-1])
        self.place(*self.from_p2(side, b, last)[1:])

    def path_last(self, side, after):
        """The blocks (Omega_5), (Lambda_6), and (Theta_3): the vertices of the path that follow the vertex after (all
        internal vertices, if it is None), and the remaining rooted caterpillar of the implant on the p1-base."""
        self.place(*(self.from_p2(side, None, None) if after is None else self.from_p2(side, after, None)[1:]))
        self.caterpillar_after(self.s.door[side, 0].base)


def omega(s, X, z_X, Y, z_Y):
    L = Layout(s)
    L.place(L.p2)
    if z_Y != L.p2:
        L.base_first(Y, z_Y)
        L.place(*L.from_p2(X, None, z_X))
        L.place(*L.from_p2(Y, z_Y, None)[1:])
    else:
        L.base_first(X, z_X)
        L.place(*L.from_p2(Y, None, None))
    L.place(L.p1)
    L.path_last(X, z_X)
    return L.order


def lambda_(s, P, P_):
    """The layout Lambda(P, P'); the argument P_ is P'."""
    L = Layout(s)
    links = sorted(s.crossing_links, key=lambda link: (s.position[UP][link[UP]], s.position[DOWN][link[DOWN]]))
    Q, Q_ = 1 - P, 1 - P_
    L.place(L.p2)
    L.base_first(P, links[-1][P])
    L.place(*L.from_p2(Q, None, links[-1][Q]))
    for previous, link in zip(links[:0:-1], links[-2::-1]):
        for side in (UP, DOWN):
            L.place(*L.from_p2(side, previous[side], link[side])[1:])
    L.place(*L.from_p2(Q_, links[0][Q_], None)[1:])
    L.place(L.p1)
    L.path_last(P_, links[0][P_])
    return L.order


def theta(s, X):
    L = Layout(s)
    L.place(L.p2)
    L.base_first(X, None)
    L.place(L.p1)
    L.path_last(1 - X, None)
    return L.order


def layout_of(case, s):
    def z(side, i):
        """The vertex q_last of the pencil at the pole, if there is one, and otherwise the base."""
        return s.pencil[side, i][-1] if (side, i) in s.pencil else s.door[side, i].base

    def path_at(i):
        """The B-path that has a pencil or a strong door that stays at the pole, and None if there is none."""
        return next((side for side in (UP, DOWN) if s.occupied(side, i)), None)

    if case.startswith('I.α'):
        return omega(s, UP, z(UP, 0), DOWN, z(DOWN, 1) if case.startswith('I.α.3') else s.bulb.poles[1])
    if case.startswith('I.β.3'):
        return lambda_(s, DOWN, UP)
    if case.startswith('I.β'):
        return lambda_(s, path_at(1) or UP, path_at(0) or UP)
    if path_at(1) is not None:
        return theta(s, path_at(1))
    return theta(s, UP if path_at(0) == DOWN else DOWN)


def shows_that_it_is_a_bulb(B, p1, p2, order):
    """The conditions of the lemma on layouts and bulbs: B is connected, p1 and p2 are not cut vertices of B, and the
    layout is complete, starts with p2, and has at most two active vertices at each step. (That p1 and p2 belong to a
    common 2-connected block is checked when the object Bulb is made.)"""
    if not is_connected(B) or any(len(components(B, set(B) - {p})) > 1 for p in (p1, p2)):
        return False
    if order[0] != p2 or len(order) != len(B) or set(order) != set(B):
        return False
    step = {v: i for i, v in enumerate(order)}
    last = {v: max(step[w] for w in B[v]) for v in B}
    last[p1] = len(order)
    active = set()
    for i, v in enumerate(order):
        active = {u for u in active | {v} if last[u] > i}
        if len(active) > 2:
            return False
    return True
