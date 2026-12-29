"""The structure of bulbs (Section 4 of the paper) and the 82 cases of their classification (Section 5).

A bulb is given by a graph B (see graphs.py) and by its poles p1 and p2. Everything is computed from the definitions:

    Bulb(B, p1, p2)             the central block, the implants, the numbers of flaps, and the kind (2-bulb or 3-bulb)
    choices(bulb)               all choices (up, down) of the B-paths, for small bulbs
    Structure(bulb, up, down)   chords, links, lateral links, bases, pencils, and doors for one choice of the B-paths
    check_statements(s)         facts and observations of Section 4, for the structure s
    case_of(s)                  the case that contains the bulb, by the descriptions of the cases in Section 5

The two B-paths have the indices UP = 0 and DOWN = 1, and the poles p1 and p2 have the indices 0 and 1. A B-path is the
list of its vertices from p1 to p2.
"""
from collections import namedtuple

from graphs import blocks, components

UP, DOWN = 0, 1
LOCK, ROOTED_CATERPILLAR, DOUBLE_CATERPILLAR, OTHER = range(4)


def implant_type(B, F, x):
    """LOCK, ROOTED_CATERPILLAR (not a lock), DOUBLE_CATERPILLAR (strong), or OTHER, for the 1-graph (B[F], x).

    We root the tree B[F] at x. It is a lock if no child of x has a child. It is a rooted caterpillar if every vertex
    has at most one child that has a child, and a rooted double caterpillar if this holds for every vertex other than x
    and x has at most two such children."""
    if len(F) == 1:
        return LOCK
    if sum(len(B[v] & F) for v in F) != 2 * (len(F) - 1):
        return OTHER                                                # B[F] is connected and it is not a tree
    parent, order = {x: None}, [x]
    for v in order:
        for w in B[v] & F:
            if w not in parent:
                parent[w] = v
                order.append(w)
    heavy = dict.fromkeys(F, 0)                                     # number of children that have a child
    for w in order[1:]:
        if len(B[w] & F) >= 2:
            heavy[parent[w]] += 1
    if not any(heavy.values()):
        return LOCK
    if any(k >= 2 for v, k in heavy.items() if v != x) or heavy[x] > 2:
        return OTHER
    return DOUBLE_CATERPILLAR if heavy[x] == 2 else ROOTED_CATERPILLAR


def three_disjoint_paths(B, s, t):
    """True if B has three internally vertex-disjoint (s,t)-paths (three rounds of the method of augmenting paths).

    Every vertex v other than s and t is replaced by an arc from (v, 0) to (v, 1); all arcs have capacity one."""
    flow = set()

    def next_nodes(node):
        v, out = node
        if out or v == s:
            for w in B[v]:
                if (node, (w, 0)) not in flow:
                    yield w, 0
            if v != s and ((v, 0), node) in flow:
                yield v, 0
        else:
            if (node, (v, 1)) not in flow:
                yield v, 1
            for w in B[v]:
                if ((w, 1), node) in flow:
                    yield w, 1

    for _ in range(3):
        previous, queue = {(s, 1): None}, [(s, 1)]
        for node in queue:
            for new in next_nodes(node):
                if new not in previous and new[0] != s:
                    previous[new] = node
                    queue.append(new)
            if (t, 0) in previous:
                break
        else:
            return False
        node = (t, 0)
        while previous[node] is not None:
            before = previous[node]
            if (node, before) in flow:
                flow.remove((node, before))
            else:
                flow.add((before, node))
            node = before
    return True


class Bulb:
    """A non-trivial 2-graph (B, p1, p2) in which p1 and p2 belong to a common block with at least three vertices."""

    def __init__(self, B, p1, p2):
        self.B, self.poles = B, (p1, p2)
        self.block = next(Z for Z in blocks(B) if p1 in Z and p2 in Z)
        self.implant = {x: {x} for x in self.block}                 # the vertex sets of the implants
        self.flaps = dict.fromkeys(self.block, 0)                   # the numbers of x-flaps of the central block
        for K in components(B, set(B) - self.block):
            x, = set().union(*(B[v] for v in K)) & self.block
            self.implant[x] |= K
            self.flaps[x] += 1
        self.type = {x: implant_type(B, F, x) for x, F in self.implant.items()}
        self.is_3_bulb = three_disjoint_paths(B, p1, p2)


def cycles_through_the_poles(bulb):
    """The cycles of B through both poles, each given by its two (p1,p2)-paths, in one order."""
    p1, p2 = bulb.poles
    paths = []

    def extend(path, used):
        for w in bulb.B[path[-1]] & bulb.block:
            if w == p2:
                paths.append(path + [w])
            elif w not in used:
                extend(path + [w], used | {w})

    extend([p1], {p1})
    inner = [set(P[1:-1]) for P in paths]
    return [(paths[i], paths[j]) for i in range(len(paths)) for j in range(i) if not inner[i] & inner[j]]


def value(bulb, up, down):
    """The number of vertices of the cycle formed by the two paths, and its number of flaps."""
    inner = up[1:-1] + down[1:-1]
    return len(inner) + 2, sum(bulb.flaps[x] for x in inner)


def choices(bulb):
    """All choices (up, down) of the B-paths: the cycles through the poles with the maximum number of vertices and,
    subject to this, with the maximum number of flaps, each with both choices of the names."""
    cycles = cycles_through_the_poles(bulb)
    values = [value(bulb, *C) for C in cycles]
    best = max(values)
    return [names for C, k in zip(cycles, values) if k == best for names in (C, C[::-1])]


# The lateral link and the door of a B-path at a pole. case: the case ('i', 'ii', or 'iii') of the definition of the
# lateral link; base: its base; exists: the door exists; two: it is a 2-door; strong: it is a strong door;
# stays: it is a strong door that stays at its pole. If the door does not exist, then two, strong, and stays are False.
Door = namedtuple('Door', 'case base exists two strong stays')


class Structure:
    """The objects of Section 4 for one choice (up, down) of the B-paths."""

    def __init__(self, bulb, up, down):
        B, poles = bulb.B, bulb.poles
        self.bulb, self.paths = bulb, (up, down)
        self.position = [{v: k for k, v in enumerate(P)} for P in self.paths]
        cycle = set(up) | set(down)
        steps = {frozenset(e) for P in self.paths for e in zip(P, P[1:])}

        # chords: by the completeness of the description of the central block, all chords have length at most two
        chords = {frozenset((u, v)) for u in cycle for v in B[u] & cycle} - steps
        for w in bulb.block - cycle:
            assert len(B[w]) == 2 and B[w] <= cycle, 'Completeness: a vertex that is not on the B-paths has degree two'
            chords.add(frozenset(B[w]))
        self.horizontal_link = False
        self.crossing_links = set()                                 # pairs (endpoint on the up-path, on the down-path)
        links = {}                                                  # (path, pole) -> non-pole endpoints of the links
        for chord in chords:
            inner = [v for v in chord if v not in poles]
            if not inner:
                self.horizontal_link = True
            elif len(inner) == 1:
                q, = inner
                i = 0 if poles[0] in chord else 1
                links.setdefault((UP if q in self.position[UP] else DOWN, i), set()).add(q)
            else:
                u, d = inner if inner[0] in self.position[UP] else inner[::-1]
                assert u in self.position[UP] and d in self.position[DOWN], 'Fact 2: an up-chord contains a pole'
                self.crossing_links.add((u, d))
        self.links = links

        # lateral links, bases, and doors
        self.door = {}
        for side, P in enumerate(self.paths):
            if len(P) == 2:
                continue
            found = []
            for i in (0, 1):
                R = P if i == 0 else P[::-1]
                x, y = R[1], R[2]
                if len(B[x]) == 2 and y in links.get((side, i), ()):
                    found.append(('i', y))
                elif len(B[x]) >= 3 or len(P) == 3 or (len(P) == 4 and len(B[P[1]]) == len(B[P[2]]) == 2):
                    found.append(('ii', x))
                else:
                    found.append(('iii', y))
            for i, (case, q) in enumerate(found):
                exists = case != 'ii' or len(bulb.implant[q]) > 1
                strong = case == 'i' or bulb.type[q] != LOCK
                # if a door is strong and its lateral link is not of case (i), its implant has an edge; so, if the
                # two bases are equal, then both doors exist and they collide
                stays = strong and (case == 'i' or found[0][1] != found[1][1])
                self.door[side, i] = Door(case, q, exists, case != 'ii', strong, stays)

        # pencils: the links that are not part of a lateral link of case (i)
        self.pencil = {}                                            # (path, pole) -> [q_first, ..., q_last]
        for (side, i), endpoints in links.items():
            door = self.door[side, i]
            rest = [q for q in endpoints if not (door.case == 'i' and q == door.base)]
            if rest:
                self.pencil[side, i] = sorted(rest, key=lambda q: self.distance(side, i, q))

    def distance(self, side, i, v):
        """The distance between the pole with index i and the vertex v on a B-path."""
        k = self.position[side][v]
        return k if i == 0 else len(self.paths[side]) - 1 - k

    def is_locky(self, side):
        return all(self.bulb.type[v] == LOCK for v in self.paths[side][1:-1])

    def is_empty(self, side):
        """True if the B-path is empty: locky, and no other edge of the central block at its internal vertices."""
        return self.is_locky(side) and all(len(self.bulb.B[v] & self.bulb.block) == 2 for v in self.paths[side][1:-1])

    def has_strong_door(self, side):
        return any(self.door[side, i].strong for i in (0, 1) if (side, i) in self.door)

    def occupied(self, side, i):
        """True if the B-path has a pencil at the pole or a strong door that stays at the pole."""
        return (side, i) in self.pencil or ((side, i) in self.door and self.door[side, i].stays)

    def is_collisional(self, side):
        """True if the two lateral links of the B-path have a common vertex, that is, the same base."""
        return self.door[side, 0].base == self.door[side, 1].base

    def is_endpoint_of_crossing_link(self, v):
        return any(v in link for link in self.crossing_links)

    def pencil_meets_crossing_link(self, side, i):
        """True if a crossing link collides with the pencil, that is, it ends on the path from q_first to q_last."""
        first, last = (self.distance(side, i, q) for q in (self.pencil[side, i][0], self.pencil[side, i][-1]))
        return any(first <= self.distance(side, i, link[side]) <= last for link in self.crossing_links)

    def pencils_collide(self, side):
        """True if the two pencils of the B-path have a common vertex."""
        position = self.position[side]
        return position[self.pencil[side, 0][-1]] >= position[self.pencil[side, 1][-1]]

    def strong_at(self, i, j):
        """The statement of the observation on bulbs whose two B-paths have a strong door, where i is the index of the
        pole of the up-door and j the index of the other pole, the pole of the down-door."""
        return (self.door[UP, i].strong and self.door[DOWN, j].strong
                and (UP, j) not in self.pencil and (DOWN, i) not in self.pencil
                and self.door[UP, j].case != 'i' and self.door[DOWN, i].case != 'i'
                and all(self.bulb.type[v] == LOCK for v in self.paths[UP][1:-1] if v != self.door[UP, i].base)
                and all(self.bulb.type[v] == LOCK for v in self.paths[DOWN][1:-1] if v != self.door[DOWN, j].base))


def check_statements(s):
    """The facts on chords and the observations of Section 4, and the observation of Subsection 5.3."""
    bulb, door, pencil = s.bulb, s.door, s.pencil
    three = bulb.is_3_bulb
    assert three == s.horizontal_link, 'Observation: a bulb is a 3-bulb if and only if it has a horizontal chord'
    assert not (three and s.crossing_links), 'Fact 1: a 3-bulb has no crossing chord'
    for (side, i), endpoints in s.links.items():
        assert min(s.distance(side, i, q) for q in endpoints) >= 2, 'an up-link and the up-path from p_i to q'
    for side in (UP, DOWN):
        if (side, 0) in s.links and (side, 1) in s.links:
            position = s.position[side]
            assert max(map(position.get, s.links[side, 0])) <= min(map(position.get, s.links[side, 1])), 'order of chords'
    for u, d in s.crossing_links:
        for v, e in s.crossing_links:
            assert (s.position[UP][u] - s.position[UP][v]) * (s.position[DOWN][d] - s.position[DOWN][e]) >= 0, 'parallel'
    for (side, i), Q in pencil.items():
        assert all(s.distance(side, i, link[side]) >= s.distance(side, i, Q[-1]) for link in s.crossing_links), 'parallel'
        assert door[side, i].exists, 'Observation: the door exists if there is a pencil'

    bases = {D.base for D in door.values()}
    colliding = {door[side, 0].base for side in (UP, DOWN) if (side, 0) in door and s.is_collisional(side)}
    for P in s.paths:
        for x in P[1:-1]:
            assert x in bases or bulb.type[x] == LOCK, 'Observation: the implant on x is a lock if x is not a base'
            assert x in colliding or bulb.type[x] <= ROOTED_CATERPILLAR, 'Observation: rooted caterpillar'
            assert bulb.type[x] <= DOUBLE_CATERPILLAR, 'Observation: rooted double caterpillar'
            assert not three or bulb.type[x] <= ROOTED_CATERPILLAR, 'Observation: implants of 3-bulbs'

    assert len(pencil) <= 2 and len({i for side, i in pencil}) == len(pencil), 'Observation: two pencils'
    for i in (0, 1):
        assert not (s.occupied(UP, i) and s.occupied(DOWN, i)), 'Observation: pencils and strong doors at a pole'
    for side, other in ((UP, DOWN), (DOWN, UP)):
        nothing = not s.has_strong_door(other) and not any((other, i) in pencil for i in (0, 1))
        if s.occupied(side, 0) and s.occupied(side, 1):
            assert not three and nothing, 'Observation: pencils and strong doors at both poles'
        if any(bulb.type[x] == DOUBLE_CATERPILLAR for x in s.paths[side][1:-1]):
            assert nothing, 'Observation: exceptional doors'
    if s.has_strong_door(UP) and s.has_strong_door(DOWN):
        assert s.strong_at(0, 1) or s.strong_at(1, 0), 'Observation: strong doors on both B-paths'


# The cases of Section 5.  Each function returns the name of the case, or None if the text exchanges the names of the
# B-paths ("exchanging the names of the B-paths if necessary, we assume ...").

def case_of(s):
    if s.bulb.is_3_bulb:
        return case_II(s)
    return subcase_I_beta(s) if s.crossing_links else subcase_I_alpha(s)


def subcase_I_alpha(s):
    empty = [s.is_empty(UP), s.is_empty(DOWN)]
    pencils = sorted(s.pencil)
    if all(empty):
        return 'I.α.1'
    if any(empty):
        if not empty[DOWN]:
            return None                                             # the empty B-path is the down-path
        if len(pencils) == 2:
            return 'I.α.2.1.a.ii' if s.pencils_collide(UP) else 'I.α.2.1.a.i'
        if len(pencils) == 1:
            return 'I.α.2.1.b'
        return 'I.α.2.2.' + one_empty_path_and_no_pencil(s)
    if len(pencils) == 2:                                           # the p1-up-pencil and the p2-down-pencil
        return 'I.α.3.1' if pencils == [(UP, 0), (DOWN, 1)] else None
    if len(pencils) == 1:                                           # an up-pencil
        return 'I.α.3.2' if pencils[0][0] == UP else None
    return 'I.α.3.3' if s.strong_at(0, 1) else None                 # i = 1


def one_empty_path_and_no_pencil(s):
    length = len(s.paths[UP]) - 1
    doors = s.door[UP, 0], s.door[UP, 1]
    number_of_2_doors = doors[0].two + doors[1].two
    number_of_case_i = (doors[0].case == 'i') + (doors[1].case == 'i')
    assert length < 4 or doors[0].exists and doors[1].exists, 'I.α.2.2: both up-doors exist'
    if length == 2:
        return 'a'
    if length == 3:
        if not s.is_collisional(UP):
            assert number_of_2_doors == 0, 'I.α.2.2.b.i'
            return 'b.i'
        return 'b.ii.x' if number_of_case_i else 'b.ii.xx'
    if length == 4:
        if not s.is_collisional(UP):
            return {0: 'c.i.x', 1: 'c.i.xx'}[number_of_2_doors]
        assert number_of_2_doors == 2, 'I.α.2.2.c.ii'
        return {0: 'c.ii.x', 1: 'c.ii.xx', 2: 'c.ii.xxx'}[number_of_case_i]
    return {0: 'd.i', 1: 'd.ii', 2: 'd.iii'}[number_of_2_doors]


def subcase_I_beta(s):
    strong = [s.has_strong_door(UP), s.has_strong_door(DOWN)]
    pencils = sorted(s.pencil)
    if all(strong):
        return I_beta_3(s, pencils) if s.strong_at(0, 1) else None  # i = 1
    if any(strong):
        return I_beta_2(s, pencils) if strong[UP] else None         # the up-path has a strong door
    return I_beta_1(s, pencils)


def I_beta_1(s, pencils):
    """No B-path has a strong door."""
    collisions = [s.pencil_meets_crossing_link(*key) for key in pencils]
    if not pencils:
        return 'I.β.1.1'
    if len(pencils) == 1:
        if pencils[0][0] != UP:
            return None                                             # an up-pencil
        return 'I.β.1.2.b' if collisions[0] else 'I.β.1.2.a'
    if pencils == [(UP, 0), (UP, 1)]:
        if s.pencils_collide(UP):
            return 'I.β.1.3.a.i'
        return 'I.β.1.3.a.ii.' + ('x', 'xx', 'xxx')[sum(collisions)]
    if pencils == [(UP, 0), (DOWN, 1)]:
        if all(collisions):
            return 'I.β.1.3.b.iii' if len(s.crossing_links) >= 2 else 'I.β.1.3.b.iv'
        return 'I.β.1.3.b.ii' if any(collisions) else 'I.β.1.3.b.i'
    return None


def I_beta_2(s, pencils):
    """Exactly one B-path has a strong door: the up-path."""
    doors = s.door[UP, 0], s.door[UP, 1]
    if not pencils:
        if not (doors[0].strong and doors[1].strong):
            q = doors[0].base if doors[0].strong else doors[1].base
            if not s.is_endpoint_of_crossing_link(q):
                return 'I.β.2.1.a'
            if s.bulb.type[q] == LOCK:
                return 'I.β.2.1.b.i'
            return 'I.β.2.1.b.iii' if all(u == q for u, d in s.crossing_links) else 'I.β.2.1.b.ii'
        collisions = sum(s.is_endpoint_of_crossing_link(door.base) for door in doors)
        if collisions == 2:
            return 'I.β.2.1.e.ii' if s.is_collisional(UP) else 'I.β.2.1.e.i'
        return 'I.β.2.1.d' if collisions else 'I.β.2.1.c'
    if len(pencils) == 1:
        (side, i), = pencils
        collision = s.pencil_meets_crossing_link(side, i)
        other = doors[1 - i]                                        # the up-door at the other pole
        if side == DOWN:
            assert other.strong, 'I.β.2.2.c: the up-door at the pole without a pencil is strong'
            if s.is_endpoint_of_crossing_link(other.base):
                return 'I.β.2.2.c.iv' if collision else 'I.β.2.2.c.iii'
            return 'I.β.2.2.c.ii' if collision else 'I.β.2.2.c.i'
        return ('I.β.2.2.' + ('b' if collision else 'a') + ('.ii' if s.is_endpoint_of_crossing_link(other.base) else '.i')
                + ('.xx' if other.strong else '.x'))
    collisions = [s.pencil_meets_crossing_link(*key) for key in pencils]
    if pencils == [(UP, 0), (UP, 1)]:
        if s.pencils_collide(UP):
            return 'I.β.2.3.b'
        return 'I.β.2.3.a.' + ('i', 'ii', 'iii')[sum(collisions)]
    if {side for side, i in pencils} == {UP, DOWN}:
        i = next(i for side, i in pencils if side == UP)
        assert doors[i].strong, 'I.β.2.3.c: the strong door is at the pole of the up-pencil'
        if all(collisions):
            return 'I.β.2.3.c.iii' if len(s.crossing_links) >= 2 else 'I.β.2.3.c.iv'
        return 'I.β.2.3.c.ii' if any(collisions) else 'I.β.2.3.c.i'
    return None


def I_beta_3(s, pencils):
    """Both B-paths have a strong door, and the statement of the observation on strong doors holds for i = 1."""
    keys = (UP, 0), (DOWN, 1)
    at_door = [s.is_endpoint_of_crossing_link(s.door[key].base) for key in keys]
    at_pencil = [key in pencils and s.pencil_meets_crossing_link(*key) for key in keys]
    if not pencils:
        return 'I.β.3.1.' + 'abc'[sum(at_door)]
    if len(pencils) == 1:
        k = keys.index(pencils[0])                                  # the pencil is on this path, the door on the other
        return 'I.β.3.2.' + 'abcd'[at_pencil[k] + 2 * at_door[1 - k]]
    assert pencils == [(UP, 0), (DOWN, 1)], 'I.β.3.3'
    return 'I.β.3.3.' + 'abc'[sum(at_pencil)]


def case_II(s):
    """3-bulbs."""
    B, (p1, p2) = s.bulb.B, s.bulb.poles
    long = [len(P) >= 4 for P in s.paths]                           # B-paths of length at least three
    if not any(long):
        assert len(s.paths[UP]) == len(s.paths[DOWN]) == 3, 'II.α: both B-paths have length two'
        X = sum(len(B[P[1]]) > 2 for P in s.paths)
        return 'II.α.%d' % (X + (1 if p2 in B[p1] else 4))
    pencils = sorted(s.pencil)
    if not all(long):
        if not long[UP]:
            return None                                             # the long path is the up-path
        assert len(s.paths[DOWN]) == 3 and len(pencils) <= 1, 'II.β'
        if pencils:
            i = pencils[0][1]
            assert not s.door[UP, 1 - i].strong, 'II.β.2: the up-door at the pole without a pencil is not strong'
            return 'II.β.2'
        return 'II.β.1.2' if s.has_strong_door(UP) else 'II.β.1.1'
    strong = [s.has_strong_door(UP), s.has_strong_door(DOWN)]
    if not pencils:
        if strong == [False, True]:
            return None                                             # the up-path has a strong door
        return 'II.γ.1.%d' % (1 + sum(strong))
    if len(pencils) == 1:
        return 'II.γ.2' if pencils[0][0] == UP else None            # an up-pencil
    return 'II.γ.3' if pencils == [(UP, 0), (DOWN, 1)] else None    # i = 1


def case_of_bulb(bulb, structures):
    """The case that contains the bulb. The program checks the statements of Section 4 on every given structure, and
    that all structures whose names of the B-paths are allowed by the text give the same case."""
    cases = set()
    for s in structures:
        check_statements(s)
        cases.add(case_of(s))
    cases -= {None}
    assert len(cases) == 1, 'the bulb is in the cases %s' % sorted(cases)
    return cases.pop()
