"""Reduce the unresolved groups further, with depth 2. K and flip(K) are still not joined.

After this step, a knotoid that is alone in its group is equivalent to its flip, i.e. it is rotatable.
"""
import knotpy as kp
from common import DATA_DIR, StepLog, reduce_groups, save_diagrams, save_groups
if __name__ == "__main__":
    with StepLog("05", "Further reduction, K and flip(K) are kept apart") as log:
        groups = kp.load_diagram_sets(DATA_DIR / "4-groups.txt")
        single, unresolved = reduce_groups(groups, depth=2, flip=False, log=log)
        save_diagrams("5-single.txt", single)
        save_groups("5-groups.txt", unresolved)
