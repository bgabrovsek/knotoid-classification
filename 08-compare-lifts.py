"""Show that the knotoids in the unresolved groups of step 07 are different. Needs SnapPy (pip install snappy).

Step 07 searches for moves, so it can only show that two knotoids are equal. This step shows that they are different.
It only reads the file of step 07 and writes a log, so the other steps do not depend on it.

Test 1. If two knotoids are equal up to flip, there is an orientation-preserving isometry between the complements of
their lifts (see lifts.py).

Test 2. Some knots are lifts of several knotoids. For these, the links obtained by adding a band along the knotoid are
compared. The double cover branched over such a link is a surgery on the lift.

The hyperbolic structures are computed by SnapPy numerically, they are not verified by interval arithmetic.
"""
import snappy

import knotpy as kp
from common import DATA_DIR, StepLog, parallel_map
from lifts import BandLinks, band_along_knotoid, isometry_signature, lift

NUMBER_OF_SLOPES = 12


def compare(pair):
    """Return (result, volume of the lift, explanation) for two knotoids."""
    lifts = [lift(k) for k in pair]
    volume = f"{float(lifts[0].exterior().volume()):.6f}"
    signatures = [isometry_signature(_) for _ in lifts]
    if None in signatures:
        return "not decided", volume, "a lift is not hyperbolic"
    if signatures[0] != signatures[1]:
        return "different", volume, "different lifts"
    links1, links2 = (BandLinks(band_along_knotoid, k) for k in pair)
    signatures = [(isometry_signature(links1[slope]), isometry_signature(links2[slope]))
                  for slope in links1.common_slopes(links2, NUMBER_OF_SLOPES)]
    signatures = [_ for _ in signatures if None not in _]
    equal = sum(first == second for first, second in signatures)
    explanation = f"same lift, band links agree for {equal} of {len(signatures)} slopes"
    return ("different" if equal < len(signatures) else "not decided"), volume, explanation


if __name__ == "__main__":
    with StepLog("08", "Unresolved groups, comparison of lifts by hyperbolic geometry") as log:
        groups = [list(group) for group in kp.load_diagram_sets(DATA_DIR / "7-groups-up-to-flip.txt")]
        pairs = [(a, b) for group in groups for i, a in enumerate(group) for b in group[i + 1:]]
        results = parallel_map(compare, pairs, "Comparing lifts")
        log("SnapPy", snappy.__version__)
        log("Unresolved groups", len(groups))
        log("Pairs of knotoids", len(pairs))
        log("Different, because the lifts are different", sum(r[2] == "different lifts" for r in results))
        log("Different, the lifts are equal but the band links are different",
            sum(r[0] == "different" and r[2] != "different lifts" for r in results))
        log("Not decided", sum(r[0] == "not decided" for r in results))
        for (a, b), (result, volume, explanation) in zip(pairs, results):
            log(f"  {a.name}, {b.name}", f"{result}, volume {volume}, {explanation}")
