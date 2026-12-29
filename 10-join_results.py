"""Join the results of steps 04 - 07 in one table with the invariants.

Columns that are added:
    unique  True if the knotoid was alone in its group before flips were allowed, so it is equivalent to its flip.
    mutant  Names of other knotoids with the same invariants, or None.
"""
import knotpy as kp
from common import DATA_DIR, EQUAL_BY_HAND, StepLog, by_crossings
def remove_equal_by_hand(group):
    """Remove the second diagram of each pair in EQUAL_BY_HAND."""
    for first, second in EQUAL_BY_HAND:
        first, second = (kp.canonical(kp.from_knotpy_notation(_)) for _ in (first, second))
        if first in group and second in group:
            print("Removed by hand:", second)
            group = [k for k in group if k != second]
    return group
if __name__ == "__main__":
    with StepLog("10", "All knotoids up to flip") as log:
        invariants = kp.load_invariant_table(DATA_DIR / "3-invariants.csv")
        name_of = {row["diagram"]: name for name, row in invariants.items()}
        groups = [([k], True) for file in ("4-single.txt", "5-single.txt") for k in kp.load_diagrams(DATA_DIR / file)]
        groups += [([k], False) for file in ("6-single-up-to-flip.txt", "7-single-up-to-flip.txt")
                   for k in kp.load_diagrams(DATA_DIR / file)]
        groups += [(remove_equal_by_hand(group), False)
                   for group in kp.load_diagram_sets(DATA_DIR / "7-groups-up-to-flip.txt")]
        table = {}
        for group, unique in groups:
            names = [name_of[k] for k in group]
            for name in names:
                if name in table:
                    raise RuntimeError(f"The knotoid {name} is in two groups.")
                others = " ".join(other for other in names if other != name)
                table[name] = {**invariants[name], "unique": unique, "mutant": others or None}
        for text, rows in [
            ("Rotatable, K and flip(K) were joined in steps 04 and 05", [r for r in table.values() if r["unique"]]),
            ("K and flip(K) were joined only in steps 06 and 07",
             [r for r in table.values() if not r["unique"] and r["mutant"] is None]),
            ("Same invariants as another knotoid", [r for r in table.values() if r["mutant"] is not None]),
            ("Total up to flip", list(table.values())),
        ]:
            log(text, f"{len(rows)} (by crossings {by_crossings(row['diagram'] for row in rows)})")
        kp.save_invariant_table(DATA_DIR / "10-knotoids.csv", table)
