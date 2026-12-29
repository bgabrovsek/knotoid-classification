"""Put diagrams with equal invariants in groups and reduce the groups by Reidemeister moves and flypes, with depth 1.

K and flip(K) have equal invariants, so they are in the same group, but they are not joined in this step.
"""
from collections import defaultdict

import knotpy as kp
from common import DATA_DIR, StepLog, invariant_key, reduce_groups, save_diagrams, save_groups
if __name__ == "__main__":
    with StepLog("04", "Groups with equal invariants, K and flip(K) are kept apart") as log:
        groups = defaultdict(list)
        for row in kp.load_invariant_table(DATA_DIR / "3-invariants.csv").values():
            groups[invariant_key(row)].append(row["diagram"])
        single, unresolved = reduce_groups(groups.values(), depth=1, flip=False, log=log)
        save_diagrams("4-single.txt", single)
        save_groups("4-groups.txt", unresolved)
