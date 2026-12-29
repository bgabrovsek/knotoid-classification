"""Reduce the groups that are still unresolved up to flip, with depth 3.

This is the slowest step (the run in January 2026 took 16 hours for 69 groups, one after another).

At the end, composite knotoids are removed from the unresolved groups, because phase 4 of step 02 did not check all
diagrams.
"""
import knotpy as kp
from common import DATA_DIR, StepLog, parallel_map, reduce_groups, save_diagrams, save_groups, simplify_and_check
def is_composite_knotoid(k):
    return simplify_and_check(k, depth=2)[1]
if __name__ == "__main__":
    with StepLog("07", "Further reduction, K and flip(K) are joined") as log:
        groups = kp.load_diagram_sets(DATA_DIR / "6-groups-up-to-flip.txt")
        single, unresolved = reduce_groups(groups, depth=3, flip=True, log=log)
        diagrams = [k for group in unresolved for k in group]
        composite = {k for k, is_sum in zip(diagrams, parallel_map(is_composite_knotoid, diagrams, "Composite")) if is_sum}
        log("Composite diagrams removed from the unresolved groups", len(composite))
        unresolved = [[k for k in group if k not in composite] for group in unresolved]
        single += [group[0] for group in unresolved if len(group) == 1]
        unresolved = [group for group in unresolved if len(group) > 1]
        log("Groups that could not be resolved", len(unresolved))
        log("Diagrams in these groups (possible duplicates)", sum(len(group) for group in unresolved))
        save_diagrams("7-single-up-to-flip.txt", single)
        save_groups("7-groups-up-to-flip.txt", unresolved)
