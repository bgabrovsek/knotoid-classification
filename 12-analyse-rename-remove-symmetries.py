"""Keep one knotoid of each mirror pair, sort the knotoids and give them the final names.

Column "chiral":
    True     The invariants of K and K* are different. This is a proof.
    False    K* has the same invariants as K and there is no other knotoid with these invariants, so K* is K or flip(K).
    unknown  K* has the same invariants as K, but so do other knotoids.
"""
from collections import defaultdict

import knotpy as kp
from common import DATA_DIR, StepLog, by_crossings


def sort_key(k):
    return k.number_of_crossings, kp.open_end_distance(k), sorted(-len(face) for face in k.faces), k


if __name__ == "__main__":
    with StepLog("12", "Final table, up to flip and mirror") as log:
        table = kp.load_invariant_table(DATA_DIR / "11-knotoids-with-mirrors.csv", evaluate=True)

        # a class is a set of knotoids with equal invariants, usually with one element
        classes = {name: frozenset([name, *(str(row["mutant"]).split() if row["mutant"] else [])])
                   for name, row in table.items()}

        kept = {}
        for name, own in classes.items():
            mirror = frozenset(table[name]["mirror"].split())
            table[name]["chiral"] = str(own != mirror) if own != mirror or len(own) == 1 else "unknown"
            # of the classes of K and K*, keep the one with the smallest diagram
            if min(table[_]["diagram"] for _ in own) <= min(table[_]["diagram"] for _ in mirror):
                kept[name] = table[name]

        names = sorted(kept, key=lambda name: sort_key(kept[name]["diagram"]))
        index = defaultdict(int)
        new_name = {}
        for name in names:
            crossings = kept[name]["diagram"].number_of_crossings
            index[crossings] += 1
            new_name[name] = f"{crossings}_{index[crossings]}"

        result = {}
        for page, name in enumerate(names, start=1):
            row = kept[name]
            k = kp.unfreeze(row["diagram"], inplace=False)
            k.name = new_name[name]
            row["diagram"] = k
            row["mutant"] = " ".join(new_name[_] for _ in str(row["mutant"]).split()) if row["mutant"] else None
            row["rotatable"] = "True" if row.pop("unique") in (True, "True") else "unknown"
            del row["mirror"]  # the mirror images are not in the final table
            row["page"] = page
            row["em"] = kp.to_condensed_em_notation(k)
            row["pd"] = kp.to_pd_notation(k)
            result[new_name[name]] = row

        log("Knotoids up to flip", len(table))
        log("Knotoids removed, because their mirror image is in the table", len(table) - len(result))
        log("Knotoids up to flip and mirror", len(result))
        log("Knotoids by crossings", by_crossings(row["diagram"] for row in result.values()))
        for value in ("True", "False", "unknown"):
            rows = [row for row in result.values() if row["chiral"] == value]
            log(f"Chiral = {value}", f"{len(rows)} (by crossings {by_crossings(row['diagram'] for row in rows)})")
        duplicates = [row for row in result.values() if row["mutant"] is not None]
        log("Same invariants as another knotoid", f"{len(duplicates)} (by crossings {by_crossings(r['diagram'] for r in duplicates)})")
        kp.save_invariant_table(DATA_DIR / "12-knotoids-table.csv", result)
        # this takes a few minutes, the relaxed layout is slower than the default one
        kp.export_pdf([row["diagram"] for row in result.values()], DATA_DIR / "knotoids.pdf", ignore_errors=True,
                      layout="relaxed")
