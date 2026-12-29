"""Simplify the diagrams by Reidemeister moves and remove composite knotoids.

Only one of K, flip(K), K* and flip(K*) is simplified. The other three are added at the end.

Phases 1 - 3 are made for all diagrams. The slow phase 4 is made only for one diagram of each group with equal
invariants. The other diagrams of the group are compared with it in steps 04 - 07, so nothing is lost. If the diagram
turns out to be composite, it is removed and the next one of the group is tried.
"""
from collections import defaultdict

import knotpy as kp
from common import (
    DATA_DIR, StepLog, by_crossings, orbit_key, parallel_map, representative, save_diagrams, simplify_and_check,
    symmetric_images,
)

PHASES = [  # depth = number of crossing-increasing steps
    {"depth": 0, "flype": False},
    {"depth": 1, "flype": False},
    {"depth": 1, "flype": True},
]


def simplify_job(job):
    """Return the pair (simplified diagram up to symmetry, is it composite)."""
    k, phase = job
    simplified, composite = simplify_and_check(k, **phase)
    simplified = representative(simplified)
    simplified.attr.clear()
    return simplified, composite


def simplify_group(group):
    """Phase 4. Return the pair (diagrams of the group that are left, composite diagrams)."""
    group, composite_diagrams = sorted(group), set()
    while group:
        simplified, composite = simplify_job((group[0], {"depth": 2}))
        if not composite:
            return {simplified, *group[1:]}, composite_diagrams
        composite_diagrams.add(simplified)
        group = group[1:]
    return set(), composite_diagrams


def log_phase(log, before, results, left):
    """Log what a phase did. The results are the pairs (simplified diagram, is it composite) for the diagrams before."""
    composite = sum(is_sum for _, is_sum in results)
    fewer = sum(len(new) < len(old) for old, (new, is_sum) in zip(before, results) if not is_sum)
    log("  Diagrams before", len(before))
    log("  Diagrams removed, because the knotoid is composite", composite)
    log("  Diagrams reduced to fewer crossings", fewer)
    log("  Diagrams removed, because they became equal to another one", len(before) - composite - len(left))
    log("  Diagrams left", f"{len(left)} (by crossings {by_crossings(left)})")


if __name__ == "__main__":
    with StepLog("02", "Simplification and removal of composite knotoids") as log:
        knotoids = kp.load_diagrams(DATA_DIR / "1-knotoids.txt")
        all_composite = set()
        log("All numbers are up to flip and mirror, except the last two")

        for number, phase in enumerate(PHASES, start=1):
            log(f"Phase {number}: R1, R2, R3{', flypes' if phase['flype'] else ''}, "
                f"{phase['depth']} crossing-increasing steps")
            results = parallel_map(simplify_job, [(k, phase) for k in knotoids], f"Phase {number}")
            all_composite |= {k for k, is_sum in results if is_sum}
            left = sorted({k for k, is_sum in results if not is_sum})
            log_phase(log, knotoids, results, left)
            knotoids = left

        log("Phase 4: R1, R2, R3, 2 crossing-increasing steps, for one diagram of each group with equal invariants")
        groups = defaultdict(list)
        for k, key in zip(knotoids, parallel_map(orbit_key, knotoids, "Invariants")):
            groups[key].append(k)
        results = parallel_map(simplify_group, groups.values(), "Phase 4")
        left = sorted(set().union(*(diagrams for diagrams, _ in results)))
        composite = set().union(*(removed for _, removed in results))
        all_composite |= composite
        log("  Diagrams before", f"{len(knotoids)} in {len(groups)} groups")
        log("  Diagrams removed, because the knotoid is composite", len(composite))
        log("  Groups removed, because all their diagrams are composite", sum(not diagrams for diagrams, _ in results))
        log("  Diagrams left", f"{len(left)} (by crossings {by_crossings(left)})")
        log("Different composite diagrams in all phases", len(all_composite))

        knotoids = sorted(set().union(*(symmetric_images(k) for k in left)))
        log("Diagrams with all flips and mirrors", len(knotoids))
        log("Diagrams with all flips and mirrors by crossings", by_crossings(knotoids))
        save_diagrams("2-knotoids.txt", knotoids)
        save_diagrams("2-composite.txt", sorted(all_composite))
