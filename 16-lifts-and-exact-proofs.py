"""Tables for the paper that need the lifts of the knotoids. Needs SnapPy (pip install snappy).

1. The pairs of knotoids with the same invariants. Step 08 compares hyperbolic structures, which are computed
   numerically. Here, the pairs are separated by an exact invariant: the first homology groups of all coverings of
   degree at most MAX_DEGREE of the complement of the lift. If two knotoids have the same lift, the links obtained by
   adding a band along the knotoid are used instead (see lifts.py).
2. The lifts of all knotoids. A knotoid whose endpoints cannot be joined without crossings is prime if and only if its
   lift is prime. Hyperbolic knots, torus knots and cable knots are prime.
3. The numbers of knotoids that are determined by each invariant.

Files: results/table-pairs.tex and results/table-invariants.tex.
"""
from collections import Counter

import snappy
import spherogram

import knotpy as kp
from common import DATA_DIR, INVARIANTS, RESULTS_DIR, StepLog, invariant_key, parallel_map
from lifts import BandLinks, band_along_knotoid, isometry_signature, lift

MAX_DEGREE = 5
NUMBER_OF_SLOPES = 8

# Braids whose closures are the lifts that are not hyperbolic, for knotoids with at most 7 crossings.
NOT_HYPERBOLIC = {f"torus knot T({p},{q})": list(range(1, p)) * q
                  for p, q in [(2, 3), (2, 5), (2, 7), (2, 9), (2, 11), (2, 13), (3, 4), (3, 5), (3, 7)]}
NOT_HYPERBOLIC["(2,7)-cable of T(2,3)"] = [2, 1, 3, 2] * 3 + [1]

TITLES = {"kbsm": "Kauffman bracket polynomial", "affine": "Affine index polynomial", "arrow": "Arrow polynomial",
          "mock": "Mock Alexander polynomial", "yamada": "Yamada polynomial of the closure"}


def homology_of_covers(manifold, degree):
    """Return the first homology groups of all coverings of a degree, as a multiset. The computation is exact."""
    return Counter(tuple(cover.homology().elementary_divisors()) for cover in manifold.covers(degree))


def separating_degree(link1, link2):
    """Return the smallest degree for which the coverings of the complements have different homology, or None."""
    manifolds = link1.exterior(), link2.exterior()
    for degree in range(2, MAX_DEGREE + 1):
        first, second = (homology_of_covers(m, degree) for m in manifolds)
        if first != second:
            return degree
    return None


def separate(pair):
    """Return (volume of the lift, slope of the band link or None if the lifts are different, degree of coverings)."""
    lifts = [lift(k) for k in pair]
    volume = float(lifts[0].exterior().volume())
    degree = separating_degree(*lifts)
    if degree is not None:
        return volume, None, degree
    links1, links2 = (BandLinks(band_along_knotoid, k) for k in pair)
    if not links1.has_same_slopes(links2):
        raise RuntimeError("The slopes are different, which already separates the knotoids.")
    for slope in links1.common_slopes(links2, NUMBER_OF_SLOPES):
        degree = separating_degree(links1[slope], links2[slope])
        if degree is not None:
            return volume, slope, degree
    return volume, None, None


def triangulations(link, number=60):
    """Return the signatures of random triangulations of the complement. Equal ones prove a homeomorphism."""
    manifold, signatures = link.exterior(), set()
    for _ in range(number):
        manifold.randomize()
        signatures.add(manifold.triangulation_isosig(decorated=False))
    return signatures


def type_of_lift(k):
    """Return the type of the lift of a knotoid as a string."""
    if kp.open_end_distance(k) == 0:
        return "knot-like knotoid"
    link = lift(k)
    if isometry_signature(link) is not None:
        return "hyperbolic"
    link.simplify("global")
    signatures = triangulations(link)
    for name, braid in NOT_HYPERBOLIC.items():
        if signatures & triangulations(spherogram.Link(braid_closure=braid)):
            return name
    return "not identified"


def latex_name(name):
    crossings, index = name.split("_")
    return f"K{crossings}_{{{index}}}"


def write_table(path, columns, header, lines):
    path.write_text("\n".join([rf"\begin{{tabular}}{{@{{}}{columns}@{{}}}}", r"\toprule", " & ".join(header) + r" \\",
                               r"\midrule", *(" & ".join(map(str, line)) + r" \\" for line in lines),
                               r"\bottomrule", r"\end{tabular}"]) + "\n", encoding="utf-8")


if __name__ == "__main__":
    with StepLog("16", "Lifts, and exact proofs for knotoids with the same invariants") as log:
        log("SnapPy", snappy.__version__)
        table = kp.load_invariant_table(DATA_DIR / "13-knotoids-table.csv")
        diagrams = {name: kp.canonical(row["diagram"]) for name, row in table.items()}

        def index(name):
            return tuple(map(int, name.split("_")))

        pairs = sorted({tuple(sorted((name, other), key=index)) for name, row in table.items() if row["mutant"]
                        for other in str(row["mutant"]).split()}, key=lambda pair: index(pair[0]))
        results = parallel_map(separate, [(diagrams[a], diagrams[b]) for a, b in pairs], "Pairs")
        log("Pairs with the same invariants", len(pairs))
        log("Different lifts, exact proof", sum(s is None and d is not None for _, s, d in results))
        log("Same lift, different band links, exact proof", sum(s is not None for _, s, _ in results))
        log("Not separated", sum(degree is None for *_, degree in results))
        lines = []
        for (a, b), (volume, slope, degree) in zip(pairs, results):
            link = "lift" if slope is None else f"band link with slope {slope}"
            log(f"  {a}, {b}", f"volume of the lift {volume:.6f}, {link}, coverings of degree {degree}")
            lines.append([f"${latex_name(a)}$", f"${latex_name(b)}$", f"{volume:.6f}",
                          "lift" if slope is None else f"$L_{{{slope}}}$", "--" if degree is None else degree])
        write_table(RESULTS_DIR / "table-pairs.tex", "llccc",
                    ["$K$", "$K'$", "Volume of the lift of $K$", "Compared knots", "Degree"], lines)

        types = dict(zip(table, parallel_map(type_of_lift, diagrams.values(), "Lifts")))
        log("Types of lifts")
        for name, number in Counter(types.values()).most_common():
            names = " ".join(n for n in types if types[n] == name)
            log(f"  {name}", number if number > 20 else f"{number} ({names})")
        log("Rotatable knotoids with a hyperbolic lift",
            sum(types[name] == "hyperbolic" and row["rotatable"] == "True" for name, row in table.items()))

        keys = [invariant_key(row) for row in table.values()]
        columns = [(TITLES[name], values) for name, values in zip(INVARIANTS, zip(*keys))]
        columns.append(("All five invariants", keys))
        lines = []
        for title, values in columns:
            unique = sum(number == 1 for number in Counter(values).values())
            lines.append([title, len(set(values)), unique, len(values) - unique])
            log(title, f"{len(set(values))} values, {unique} knotoids are determined, {len(values) - unique} are not")
        write_table(RESULTS_DIR / "table-invariants.tex", "lccc", ["Invariant", "Values", "Unique", "Non-unique"], lines)
        small = [i for i, k in enumerate(diagrams.values()) if k.number_of_crossings <= 6]
        for title, values in columns:
            log(f"  Up to 6 crossings, {title}", f"{len({values[i] for i in small})} values for {len(small)} knotoids")
