"""Knots and links obtained from a knotoid. They show that knotoids are different, or that they are not rotatable.

Let e+ and e- be the two arcs that join the endpoints of a knotoid K above and below the plane. The theta curve
K u e+ u e- determines the knotoid. A flip exchanges e+ and e-.

A band with half twists that is added along one arc of the theta curve to the other two arcs gives a sequence of links.
The number p = a + bn, where |p| is the determinant of the link with n half twists and b >= 0, is called the slope here.
Equal knotoids have the same links with the same slopes.

These functions use Spherogram and SnapPy (pip install snappy). KnotPy itself does not need them.
"""
from collections import deque

import sympy as sp
from spherogram import Crossing, Link, Strand
from sympy import ZZ
from sympy.polys.matrices import DomainMatrix

import knotpy as kp


def path_between_endpoints(k):
    """Return the arcs that are crossed on a shortest path in the plane from one endpoint of the knotoid to the other.

    Each arc is a pair of endpoints ((node, position), (node, position)), the first one is in the face before the arc.
    """
    face_of = {(ep.node, ep.position): i for i, face in enumerate(k.faces) for ep in face}
    start, end = (face_of[v, 0] for v in k.nodes if k.degree(v) == 1)
    previous = {start: None}
    queue = deque([start])
    while queue:
        face = queue.popleft()
        for arc in arcs_as_pairs(k):
            for a, b in (arc, arc[::-1]):
                if face_of[a] == face and face_of[b] not in previous:
                    previous[face_of[b]] = (a, b)
                    queue.append(face_of[b])
    path = []
    while previous[end]:
        path.append(previous[end])
        end = face_of[path[-1][0]]
    return path[::-1]


def arcs_as_pairs(k):
    return [tuple((ep.node, ep.position) for ep in arc) for arc in k.arcs]


def lift(k):
    """Return the lift of a knotoid.

    This is the preimage of K in the double cover of the 3-sphere, branched over the unknot e+ u e-. The diagram has two
    copies of the diagram of K, cut along the path between the endpoints and glued together.
    """
    cut = {frozenset(arc) for arc in path_between_endpoints(k)}
    copies = {(v, sheet): Crossing() for v in k.crossings for sheet in (0, 1)}
    for arc in arcs_as_pairs(k):
        inner = [(v, position) for v, position in arc if k.degree(v) == 4]
        if len(inner) == 1:  # the arc at an endpoint of the knotoid
            v, position = inner[0]
            copies[v, 0][position] = copies[v, 1][position]
        else:
            (v, i), (w, j) = inner
            for sheet in (0, 1):
                copies[v, sheet][i] = copies[w, sheet ^ (frozenset(arc) in cut)][j]
    return Link(list(copies.values()), check_planarity=True)


# Links obtained by adding a band

def join(side1, side2):
    """Join two pairs of parallel strands. The ends of each pair are in counterclockwise order."""
    for (c, i), (d, j) in zip(side1, reversed(side2)):
        c[i] = d[j]


def twist(corners1, corners2, half_twists, crossings):
    """Continue two strands (given by their ends) by half twists. Return the new ends and add the new crossings."""
    for _ in range(abs(half_twists)):
        c = Crossing()
        crossings.append(c)
        ends = [(c, (i + (half_twists < 0)) % 4) for i in range(4)]
        join_ends(corners1, ends[0])
        join_ends(corners2, ends[1])
        corners1, corners2 = ends[3], ends[2]
    return corners1, corners2


def join_ends(end1, end2):
    end1[0][end1[1]] = end2[0][end2[1]]


def crossing_of_bands(vertical_is_under):
    """Return the 4 crossings and the 4 sides (south, east, north, west) of a crossing of two pairs of strands.

    Args:
        vertical_is_under: For the left and the right vertical strand, True if it is under the horizontal strands.
    """
    ends = {}
    for x in (0, 1):
        for y in (0, 1):
            c = Crossing()
            ends[x, y] = dict(zip("SENW" if vertical_is_under[x] else "ENWS", [(c, i) for i in range(4)]))
    for i in (0, 1):
        for (c, a), (d, b) in ((ends[i, 0]["N"], ends[i, 1]["S"]), (ends[0, i]["E"], ends[1, i]["W"])):
            c[a] = d[b]
    sides = [(ends[0, 0]["S"], ends[1, 0]["S"]), (ends[1, 0]["E"], ends[1, 1]["E"]),
             (ends[1, 1]["N"], ends[0, 1]["N"]), (ends[0, 1]["W"], ends[0, 0]["W"])]
    return [end[0] for end in (_["S"] if vertical_is_under[0] else _["E"] for _ in ends.values())], sides


def band_along_knotoid(k, half_twists):
    """Return the link obtained from e+ u e- by adding a band with half twists along the knotoid."""
    crossings, bands = [], {}
    for v in k.crossings:
        new, bands[v] = crossing_of_bands((True, True))
        crossings += new

    path = []  # e+ and e- run in parallel along the path, e+ is above and e- is below everything
    crossed = {}
    for arc in path_between_endpoints(k):
        new, sides = crossing_of_bands((False, True))
        crossings += new
        path.append(sides)
        crossed[frozenset(arc)] = (sides, arc)

    ends = {}
    for arc in arcs_as_pairs(k):
        inner = [bands[v][position] for v, position in arc if k.degree(v) == 4]
        if len(inner) == 1:
            ends[next(v for v, _ in arc if k.degree(v) == 1)] = inner[0]
        elif frozenset(arc) in crossed:
            sides, ((v, i), (w, j)) = crossed[frozenset(arc)]
            join(bands[v][i], sides[3])
            join(bands[w][j], sides[1])
        else:
            join(*inner)

    start, end = (v for v in k.nodes if k.degree(v) == 1)
    left, right = twist(*reversed(ends[start]), half_twists, crossings)
    current = right, left  # counterclockwise
    for sides in path:
        join(current, sides[0])
        current = sides[2]
    join(current, ends[end])
    link = Link(crossings, check_planarity=True)
    link.simplify("level")
    return link


def band_along_lower_arc(k, half_twists):
    """Return the link obtained from K u e+ by adding a band with half twists along e-.

    For the flipped knotoid, this is the link obtained from K u e- by adding a band along e+.
    """
    crossings = [Crossing() for _ in k.crossings]
    node = dict(zip(k.crossings, crossings))
    path, crossed = [], {}
    for arc in path_between_endpoints(k):
        # strand 0 is e+ and strands 1 and 2 are the band, they are crossed by the arc
        new = [Crossing() for _ in range(3)]
        crossings += new
        ends = [dict(zip("ENWS" if x == 0 else "SENW", [(c, i) for i in range(4)])) for x, c in enumerate(new)]
        join_ends(ends[0]["E"], ends[1]["W"])
        join_ends(ends[1]["E"], ends[2]["W"])
        path.append(ends)
        crossed[frozenset(arc)] = (ends, arc)

    open_ends = {}
    for arc in arcs_as_pairs(k):
        inner = [(node[v], position) for v, position in arc if k.degree(v) == 4]
        if len(inner) == 1:
            open_ends[next(v for v, _ in arc if k.degree(v) == 1)] = inner[0]
        elif frozenset(arc) in crossed:
            ends, ((v, i), (w, j)) = crossed[frozenset(arc)]
            join_ends((node[v], i), ends[0]["W"])
            join_ends((node[w], j), ends[2]["E"])
        else:
            join_ends(*inner)

    start, end = (v for v in k.nodes if k.degree(v) == 1)
    turn = Strand()  # e+ continues in one edge of the band, and K in the other one
    crossings.append(turn)
    strands = [(turn, 0), *twist((turn, 1), open_ends[start], half_twists, crossings)]
    for ends in path:
        for x in range(3):
            join_ends(strands[x], ends[x]["S"])
        strands = [ends[x]["N"] for x in range(3)]
    join_ends(strands[0], strands[1])
    join_ends(strands[2], open_ends[end])
    link = Link(crossings, check_planarity=True)
    link.simplify("level")
    return link


# Invariants of links

def alexander_value(link, t):
    """Return the absolute value of the Alexander polynomial at an integer t, without the factors t.

    For t = -1, this is the determinant of the link. For other t, the link must be a knot.
    """
    if link.unlinked_unknot_components:
        return 1 if link.unlinked_unknot_components == 1 and not link.crossings else 0
    code = link.PD_code()
    strand = {}  # joins the two arcs of the diagram at an overpass

    def find(x):
        while strand.setdefault(x, x) != x:
            x = strand[x]
        return x

    for _, b, _, d in code:
        strand[find(b)] = find(d)
    index = {}
    for x in (find(x) for crossing in code for x in crossing):
        index.setdefault(x, len(index))
    if len(index) > len(code):  # a component that is over all others
        return 0
    matrix = [[0] * len(code) for _ in code]
    for row, (a, b, c, _), crossing in zip(matrix, code, link.crossings):
        if crossing.sign < 0:
            a, c = c, a
        for x, value in ((b, 1 - t), (a, t), (c, -1)):
            row[index[find(x)]] += value
    size = len(code) - 1
    minor = [[ZZ(x) for x in row[:-1]] for row in matrix[:-1]]
    value = abs(int(DomainMatrix(minor, (size, size), ZZ).det()))
    while abs(t) > 1 and value and value % t == 0:
        value //= t
    return value


def isometry_signature(link):
    """Return the isometry signature of the oriented complement, or None if no hyperbolic structure is found."""
    m = link.exterior()
    for _ in range(100):
        if m.solution_type() == "all tetrahedra positively oriented":
            try:
                return m.isometry_signature(ignore_orientation=False)
            except RuntimeError:
                pass
        m.randomize()
    return None


class BandLinks:
    """The links obtained by one of the functions band_along_... from a knotoid, given by their slopes a + bn."""

    def __init__(self, function, k):
        self.function, self.k = function, k
        determinants = [alexander_value(function(k, n), -1) for n in range(-2, 3)]
        solutions = {(a, b) for a in (determinants[2], -determinants[2])
                     for b in (abs(determinants[3] - determinants[2]), determinants[3] + determinants[2])
                     if [abs(a + b * n) for n in range(-2, 3)] == determinants}
        if len(solutions) != 1:
            raise RuntimeError(f"The determinants {determinants} are not |a + bn| for unique a and b >= 0.")
        self.a, self.b = solutions.pop()

    def __getitem__(self, slope):
        return self.function(self.k, (slope - self.a) // self.b)

    def has_same_slopes(self, other):
        return self.b == other.b and (self.a - other.a) % self.b == 0

    def common_slopes(self, other, number):
        """Return slopes that both sequences have, starting with those that need the smallest number of half twists."""
        middle = (self.a + other.a) // (2 * self.b) - self.a // self.b
        candidates = [self.a + self.b * (middle + n) for n in range(-number, number + 1)]
        return sorted((p for p in candidates if p), key=lambda p: max(abs(p - self.a), abs(p - other.a)))[:number]


# Rotatability

def proof_of_non_rotatability(k):
    """Return the name of the invariant that shows that K and flip(K) are different, or None if there is none.

    All computations are exact.
    """
    if not k.crossings:
        return None
    over, under = (sp.expand(kp.jones(kp.closure(k, **{side: True}))) for side in ("over", "under"))
    if over != under:
        return "Jones polynomials of the closures"
    links, flipped = (BandLinks(band_along_lower_arc, _) for _ in (k, kp.flip(k)))
    if not links.has_same_slopes(flipped):
        return "determinants of band links"
    for slope in links.common_slopes(flipped, 6):
        if slope % 2:  # the link is a knot
            knots = links[slope], flipped[slope]
            if any(alexander_value(knots[0], t) != alexander_value(knots[1], t) for t in (2, 3)):
                return "Alexander polynomials of band links"
    return None
