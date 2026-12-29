"""Compute the invariants of all diagrams.

If the computation is stopped, the next run continues with the missing diagrams. After a change of the invariants, delete
the folder 3-scratch first.
"""
from collections import Counter

import sympy as sp

import knotpy as kp
from common import DATA_DIR, INVARIANTS, INVARIANT_FUNCTIONS, WORKERS, StepLog, by_crossings, invariant_key
from knotpy.tables.parallel_writer import save_invariants_parallel
if __name__ == "__main__":
    with StepLog("03", "Invariants") as log:
        knotoids = kp.load_diagrams(DATA_DIR / "2-knotoids.txt")
        # names "crossings_index", in the order of the sorted file, so they do not change between runs
        count = Counter()
        for k in knotoids:
            crossings = k.number_of_crossings
            count[crossings] += 1
            k.name = f"{crossings}_{count[crossings]}"
        log("Diagrams", len(knotoids))
        log("Diagrams by crossings", by_crossings(knotoids))
        errors = save_invariants_parallel(DATA_DIR / "3-invariants.csv", knotoids, INVARIANT_FUNCTIONS,
                                          workers=WORKERS, scratch_dir=DATA_DIR / "3-scratch")
        failed = {name: messages for name, messages in errors.items() if messages}
        if failed:
            raise RuntimeError(f"Some invariants failed: {failed}")
        table = list(kp.load_invariant_table(DATA_DIR / "3-invariants.csv").values())
        for name in INVARIANTS:
            log(f"Different values of {name}", len({sp.expand(row[name]) for row in table}))
        log("Different values of all invariants together", len({invariant_key(row) for row in table}))
