"""Decide which knotoids are rotatable, search for moves between K and its mirror image, and write the final tables.

Needs SnapPy (pip install snappy) for lifts.py.

Column "rotatable":
    True      Moves between K and flip(K) were found. This is a proof.
    False     An invariant has different values for K and flip(K), see lifts.py. This is a proof.
    unlikely  Neither moves with depth 2 nor a different invariant were found.

Column "mirror_type", for knotoids that are not chiral:
    K           K* = K
    flip        K* = flip(K), and K* = K was not found
    unresolved  no moves were found
"""
import csv
from collections import Counter

import knotpy as kp
from common import DATA_DIR, MAX_CROSSINGS, RESULTS_DIR, StepLog, by_crossings, parallel_map
from lifts import proof_of_non_rotatability


def are_equivalent(k, other):
    return len(kp.reduce_equivalent_diagrams([k, other], depth=2, flype=True)) == 1


def study(row):
    """Return (rotatable, invariant that shows that the knotoid is not rotatable, mirror_type)."""
    k = kp.canonical(row["diagram"])
    # the invariants are much faster than the search for moves, so they are used first
    proof = None if str(row["rotatable"]) == "True" else proof_of_non_rotatability(k)
    if proof is not None:
        rotatable = "False"
    elif str(row["rotatable"]) == "True" or are_equivalent(k, kp.canonical(kp.flip(k))):
        rotatable = "True"
    else:
        rotatable = "unlikely"
    mirror_type = None
    if str(row["chiral"]) != "True":
        mirror = kp.canonical(kp.mirror(k))
        if are_equivalent(k, mirror):
            mirror_type = "K"
        elif are_equivalent(k, kp.canonical(kp.flip(mirror))):
            mirror_type = "flip"
        else:
            mirror_type = "unresolved"
    return rotatable, proof, mirror_type


if __name__ == "__main__":
    with StepLog("13", "Rotatability and achirality") as log:
        table = kp.load_invariant_table(DATA_DIR / "12-knotoids-table.csv")
        proved_before = sum(str(row["rotatable"]) == "True" for row in table.values())
        results = parallel_map(study, table.values(), "Symmetries")
        for row, (rotatable, _, mirror_type) in zip(table.values(), results):
            row["rotatable"] = rotatable
            row["mirror_type"] = mirror_type
        rotatable = [row["diagram"] for row in table.values() if row["rotatable"] == "True"]
        log("Knotoids", len(table))
        log("Rotatable, known from steps 04 and 05", proved_before)
        log("Rotatable, found in this step", len(rotatable) - proved_before)
        log("Rotatable, all", f"{len(rotatable)} (by crossings {by_crossings(rotatable)})")
        not_rotatable = [row["diagram"] for row in table.values() if row["rotatable"] == "False"]
        log("Not rotatable", f"{len(not_rotatable)} (by crossings {by_crossings(not_rotatable)})")
        for proof, number in Counter(proof for _, proof, _ in results if proof).most_common():
            log(f"  shown by {proof}", number)
        log("Rotatability not decided", len(table) - len(rotatable) - len(not_rotatable))
        for value, text in [("K", "K* = K"), ("flip", "K* = flip(K), K* = K was not found"),
                            ("unresolved", "Not chiral by invariants, no moves were found")]:
            log(text, sum(row["mirror_type"] == value for row in table.values()))
        kp.save_invariant_table(DATA_DIR / "13-knotoids-table.csv", table)

        # one table for each number of crossings
        with open(DATA_DIR / "13-knotoids-table.csv", newline="", encoding="utf-8") as f:
            reader = csv.DictReader(f)
            rows, columns = list(reader), reader.fieldnames
        for crossings in range(MAX_CROSSINGS + 1):
            with open(RESULTS_DIR / f"knotoids-{crossings}.csv", "w", newline="", encoding="utf-8") as f:
                writer = csv.DictWriter(f, fieldnames=columns)
                writer.writeheader()
                writer.writerows(row for row in rows if row["name"].startswith(f"{crossings}_"))
