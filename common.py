"""Settings and functions shared by all steps of the classification.

The steps 00, 01, ... are run in this order, without arguments. Each step reads the files of the previous steps from
DATA_DIR and writes its own files there.

Conventions:
    mirror  switches all crossings.
    flip    rotates the diagram in space by 180° (this is rot(K) in the paper).
    Knotoids are unoriented: a knotoid and its reverse are the same diagram.
None of the invariants separates K from flip(K), so K and flip(K) are kept apart up to step 05 and joined from step 06 on.
"""
import importlib
import os
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
from pathlib import Path

import sympy as sp

import knotpy as kp

# A smaller number is useful for a quick test, e.g. 5 takes about a minute.
MAX_CROSSINGS = 7

HERE = Path(__file__).resolve().parent
PLANTRI_DIR = HERE / "plantri"
DATA_DIR = HERE / "data"
RESULTS_DIR = HERE / "results"
LOG_DIR = RESULTS_DIR / "log"
DATA_DIR.mkdir(exist_ok=True)
LOG_DIR.mkdir(parents=True, exist_ok=True)

WORKERS = max(1, min(28, (os.cpu_count() or 1) - 1))

# R4 and R5 are forbidden for knotoids. This line also runs in each worker process, since the workers import this file.
kp.settings.allowed_moves = "r1,r2,r3"

INVARIANTS = ["kbsm", "affine", "arrow", "mock", "yamada"]

# Pairs that were shown to be equivalent by hand (7_181 = 7_896 in the tables from March 2026).
EQUAL_BY_HAND = [
    ("a=V(b0) b=X(a0 c0 c3 d0) c=X(b1 e0 d1 b2) d=X(b3 c2 e3 f0) e=X(c1 g0 f1 d2) f=X(d3 e2 g3 h3) "
     "g=X(e1 h2 h1 f2) h=X(i0 g2 g1 f3) i=V(h0)",
     "a=V(b0) b=X(a0 c0 d3 e3) c=X(b1 e2 f3 d0) d=X(c3 f2 g3 b2) e=X(h0 i0 c1 b3) f=X(i3 g0 d1 c2) "
     "g=X(f1 i2 i1 d2) h=V(e0) i=X(e1 g2 g1 f0)"),
]


# Invariants. They are functions of a module (not lambdas), so that they can be sent to the workers.

def kbsm(k):
    return kp.kauffman_bracket_skein_module(k, normalize=True)[0][0]


def affine(k):
    return kp.affine_index_polynomial(k)


def arrow(k):
    return kp.arrow_polynomial(k)


def mock(k):
    return kp.mock_alexander_polynomial(k)


def yamada(k):
    """Yamada polynomial of the theta curve obtained by the double closure."""
    return fast_yamada(kp.closure(k, over=True, under=True))


INVARIANT_FUNCTIONS = {"kbsm": kbsm, "affine": affine, "arrow": arrow, "mock": mock, "yamada": yamada}


def invariant_key(row):
    """Return the invariants of a row of a table, as a tuple that can be compared."""
    return tuple(sp.expand(row[name]) for name in INVARIANTS)


def mirror_invariant_key(row):
    """Return the invariants of the mirror image. The Yamada polynomial is slow, so it is obtained by A -> 1/A."""
    mirror = kp.mirror(row["diagram"], inplace=False)
    values = {name: INVARIANT_FUNCTIONS[name](mirror) for name in INVARIANTS if name != "yamada"}
    values["yamada"] = kp.yamada_mirror(row["yamada"])
    return invariant_key(values)


# Fast Yamada polynomial

def _first_occurrence(labels):
    """Rename the labels to 0, 1, 2, ... in the order in which they appear."""
    names = {}
    return tuple(names.setdefault(label, len(names)) for label in labels)


def _add_to_state(states, labels, polynomial, factor):
    """Add polynomial * factor to a state. Polynomials are dictionaries {exponent of A: coefficient}."""
    total = states.setdefault(labels, {})
    for exponent1, coefficient1 in polynomial.items():
        for exponent2, coefficient2 in factor.items():
            exponent = exponent1 + exponent2
            total[exponent] = total.get(exponent, 0) + coefficient1 * coefficient2


def fast_yamada(k):
    """Return the same polynomial as kp.yamada(k), but much faster for diagrams with many crossings.

    Each crossing is replaced by the two smoothings (factors A and 1/A) or by a vertex. The Yamada polynomial of a
    planar graph with vertices V and arcs E is the sum over all subsets F of E of (-1)^m (-A - 2 - 1/A)^b, where m is
    the number of components of the graph (V, F) and b is the number of its independent cycles.

    The sum is computed node by node. Only the arcs that connect the nodes already visited with the others matter, so a
    state is the partition of these arcs into components, and equal states are joined.
    """
    twin = {}
    for ep1, ep2 in map(tuple, k.arcs):
        twin[ep1.node, ep1.position] = (ep2.node, ep2.position)
        twin[ep2.node, ep2.position] = (ep1.node, ep1.position)

    crossings = set(k.crossings)
    remaining = sorted(k.nodes)
    open_ends = []  # endpoints at the visited nodes, their arcs are not used yet
    states = {(): {0: 1}}  # {component of each open end: polynomial}

    while remaining:
        # visit the node that leaves the smallest number of open ends
        node = min(remaining, key=lambda v: sum(1 if twin[v, i][0] in remaining else -1 for i in range(k.degree(v))))
        remaining.remove(node)
        degree = k.degree(node)
        if node in crossings:
            choices = [((0, 0, 1, 1), {1: 1}), ((0, 1, 1, 0), {-1: 1}), ((0, 0, 0, 0), {0: -1})]
        else:
            choices = [((0,) * degree, {0: -1})]

        new_states = {}
        for labels, polynomial in states.items():
            first = max(labels, default=-1) + 1
            for components, factor in choices:
                _add_to_state(new_states, labels + tuple(first + _ for _ in components), polynomial, factor)
        states = new_states
        open_ends += [(node, i) for i in range(degree)]

        # each arc with both ends at visited nodes is either left out or used
        for end in [(node, i) for i in range(degree)]:
            if end not in open_ends or twin[end] not in open_ends:
                continue
            i, j = open_ends.index(end), open_ends.index(twin[end])
            others = [_ for _ in range(len(open_ends)) if _ not in (i, j)]
            new_states = {}
            for labels, polynomial in states.items():
                left = [labels[_] for _ in others]
                _add_to_state(new_states, _first_occurrence(left), polynomial, {0: 1})
                if labels[i] == labels[j]:  # a new cycle
                    _add_to_state(new_states, _first_occurrence(left), polynomial, {1: -1, 0: -2, -1: -1})
                else:  # two components are joined
                    joined = [labels[i] if label == labels[j] else label for label in left]
                    _add_to_state(new_states, _first_occurrence(joined), polynomial, {0: -1})
            states = new_states
            open_ends = [open_ends[_] for _ in others]

    polynomial = {exponent: coefficient for exponent, coefficient in states[()].items() if coefficient}
    if not polynomial:
        return sp.Integer(0)
    lowest = min(polynomial)
    sign = -1 if lowest % 2 else 1  # not (-1) ** lowest, which is a float if lowest < 0
    a = sp.Symbol("A")
    return sp.Add(*(sign * coefficient * a ** (exponent - lowest)
                    for exponent, coefficient in polynomial.items()))


# Symmetries

def symmetric_images(k):
    """Return the canonical forms of K, flip(K), K* and flip(K*)."""
    flip = kp.flip(k)
    return {kp.canonical(_) for _ in (k, flip, kp.mirror(k), kp.mirror(flip))}


def representative(k):
    """Return the smallest of the four symmetric images, so that only one of them has to be simplified."""
    return min(symmetric_images(k))


def orbit_key(k):
    """Return the invariants of K and K* in a form that is equal for all four symmetric images."""
    return frozenset(tuple(str(sp.expand(f(_))) for f in INVARIANT_FUNCTIONS.values()) for _ in (k, kp.mirror(k)))


# Composite diagrams

def is_composite(k):
    """Return True if the diagram is a connected sum with a knot, or a concatenation of two knotoids.

    The two arcs at the endpoints are always bridges, so a concatenation has more than two bridges.
    """
    return kp.is_disjoint_union(k) or kp.is_connected_sum(k) or (len(k) > 2 and len(kp.bridges(k)) > 2)


def simplify_and_check(k, depth, flype=False):
    """Simplify a diagram and return (minimal diagram, is it composite).

    A knotoid can have several minimal diagrams, where only some of them are visibly composite. This is why all minimal
    diagrams that are found are checked, not only the one that is returned by kp.simplify.
    """
    # kp.simplify returns only one diagram, so the search behind it is used here
    simplify_module = importlib.import_module("knotpy.reidemeister.simplify")
    starting = simplify_module._starting_diagrams(k, kp.simplify_decreasing(k))
    with simplify_module._allow_flypes(flype):
        for found in simplify_module._search(starting, depth, flype, use_em=True):
            diagrams = list(found)
            fewest = min(len(_) for _ in diagrams)
            if fewest == 2:  # the trivial knotoid
                break
    minimal_diagrams = [_ for _ in diagrams if len(_) == fewest]
    composite = next((_ for _ in minimal_diagrams if is_composite(_)), None)
    return (min(minimal_diagrams), False) if composite is None else (composite, True)


# Files. kp.save_diagrams does not write a file if there are no diagrams, and an old file would stay there.

def save_diagrams(filename, diagrams):
    """Save diagrams, one per line."""
    with kp.DiagramWriter(DATA_DIR / filename) as writer:
        writer.write_diagrams(diagrams)


def save_groups(filename, groups):
    """Save groups of diagrams, one group per line."""
    with kp.DiagramSetWriter(DATA_DIR / filename) as writer:
        for group in groups:
            writer.write_diagram_set(group)


def start_new_run():
    """Move the files of an earlier run to a new folder in old, so that a new run cannot use them."""
    folder = HERE / "old" / f"run-moved-{datetime.now():%Y-%m-%d-%H%M%S}"
    if any(path.is_file() for old in (DATA_DIR, RESULTS_DIR) for path in old.rglob("*")):
        folder.mkdir(parents=True)
        for old in (DATA_DIR, RESULTS_DIR):
            old.rename(folder / old.name)
        print("The files of the earlier run were moved to", folder)
    DATA_DIR.mkdir(exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)


# Log

class StepLog:
    """Print the statistics of a step and save them at the end.

    Each step has its own file in LOG_DIR. The file RESULTS_DIR/log.txt has the logs of all steps. A log is written only
    if the step finishes, and it replaces the log of the previous run of the step.

    Example:
        with StepLog("06", "Join K and flip(K)") as log:
            log("Groups", 12)
    """

    def __init__(self, step, title):
        self.step = step
        self.lines = [f"STEP {step}: {title}"]

    def __call__(self, text, value=None):
        line = f"  {text}" if value is None else f"  {text}: {value}"
        self.lines.append(line)
        print(line, flush=True)

    def __enter__(self):
        print(self.lines[0], flush=True)
        self.start = time.time()
        return self

    def __exit__(self, error, value, traceback):
        if error is not None:
            return
        minutes, seconds = divmod(round(time.time() - self.start), 60)
        self(f"Finished {datetime.now():%Y-%m-%d %H:%M}, run time {minutes} min {seconds} s, {WORKERS} processes")
        (LOG_DIR / f"step-{self.step}.txt").write_text("\n".join(self.lines) + "\n", encoding="utf-8")
        logs = [file.read_text(encoding="utf-8") for file in sorted(LOG_DIR.glob("step-*.txt"))]
        (RESULTS_DIR / "log.txt").write_text("\n".join(logs), encoding="utf-8")


def by_crossings(diagrams):
    """Return the numbers of diagrams by the number of crossings as a string, e.g. "3: 2, 4: 8"."""
    count = Counter(k.number_of_crossings for k in diagrams)
    return ", ".join(f"{crossings}: {count[crossings]}" for crossings in sorted(count)) or "none"


def log_groups(log, before, after):
    """Log what the reduction of groups of diagrams with equal invariants did.

    Args:
        log: StepLog.
        before: Groups at the beginning of the step.
        after: The same groups at the end, also those with one diagram that is left.
    """
    def sizes(groups):
        count = Counter(len(group) for group in groups)
        return ", ".join(f"{count[size]} of size {size}" for size in sorted(count)) or "none"

    def number(groups):
        return sum(len(group) for group in groups)

    solved = [group for group in after if len(group) == 1]
    unresolved = [group for group in after if len(group) > 1]
    log("Groups before", f"{len(before)} with {number(before)} diagrams ({sizes(before)})")
    log("Diagrams removed, because they are equivalent to another one in the group", number(before) - number(after))
    log("Groups after", f"{len(after)} with {number(after)} diagrams ({sizes(after)})")
    log("Groups reduced to one diagram in this step", len(solved) - sum(len(group) == 1 for group in before))
    log("Groups with one diagram", f"{len(solved)} (by crossings {by_crossings(k for g in solved for k in g)})")
    log("Unresolved groups", f"{len(unresolved)} with {number(unresolved)} diagrams")
    log("Unresolved groups by crossings of the smallest diagram", by_crossings(min(group) for group in unresolved))


# Groups of diagrams

def _reduce_group(job):
    """Return one diagram for each class of diagrams that are found to be equivalent."""
    group, depth, flip = job
    kp.settings.allowed_moves = "r1,r2,r3,flip" if flip else "r1,r2,r3"
    classes = kp.reduce_equivalent_diagrams(group, depth=depth, flype=True)
    kp.settings.allowed_moves = "r1,r2,r3"
    return sorted(classes)


def reduce_groups(groups, depth, flip, log):
    """Reduce all groups by Reidemeister moves and flypes.

    Args:
        groups: Lists of diagrams with equal invariants.
        depth: Number of crossing-increasing steps.
        flip: If True, K and flip(K) are considered equal.
        log: StepLog for the statistics.

    Returns:
        Pair (diagrams that are alone in their group, groups that still have more diagrams).
    """
    groups = [list(group) for group in groups]
    reduced = parallel_map(_reduce_group, [(group, depth, flip) for group in groups], "Reducing groups")
    single = [group[0] for group in reduced if len(group) == 1]
    unresolved = [group for group in reduced if len(group) > 1]
    log("Moves", f"R1, R2, R3, flypes, {depth} crossing-increasing steps, K = flip(K): {'yes' if flip else 'no'}")
    log_groups(log, groups, reduced)
    return single, unresolved


def parallel_map(function, jobs, description):
    """Return [function(job) for job in jobs], computed in parallel. The order is kept."""
    jobs = list(jobs)
    with ProcessPoolExecutor(WORKERS) as executor:
        return list(kp.bar(executor.map(function, jobs), total=len(jobs), comment=description))
