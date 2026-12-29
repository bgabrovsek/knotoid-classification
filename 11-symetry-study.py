"""Find the mirror image of each knotoid by comparing the invariants.

The invariants of K* are compared with those of all knotoids in the table. The column "mirror" has the names that are
found. There is more than one name only if there are possible duplicates.
"""
from collections import Counter, defaultdict

import knotpy as kp
from common import DATA_DIR, StepLog, invariant_key, mirror_invariant_key, parallel_map
if __name__ == "__main__":
    with StepLog("11", "Mirror images") as log:
        table = kp.load_invariant_table(DATA_DIR / "10-knotoids.csv")
        names_by_invariants = defaultdict(list)
        for name, row in table.items():
            names_by_invariants[invariant_key(row)].append(name)
        keys = parallel_map(mirror_invariant_key, table.values(), "Mirror images")
        for (name, row), key in zip(table.items(), keys):
            if key not in names_by_invariants:
                raise RuntimeError(f"The mirror image of {name} is not in the table, so some diagrams were lost.")
            row["mirror"] = " ".join(names_by_invariants[key])
        for number, count in sorted(Counter(len(row["mirror"].split()) for row in table.values()).items()):
            log(f"Knotoids with {number} candidate{'s' if number > 1 else ''} for the mirror image", count)
        log("Knotoids with the same invariants as their mirror image",
            sum(name in row["mirror"].split() for name, row in table.items()))
        kp.save_invariant_table(DATA_DIR / "11-knotoids-with-mirrors.csv", table)
