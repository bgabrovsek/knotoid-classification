"""Print the statistics for the paper and write the LaTeX table with the numbers of knotoids to results/table.tex."""
from collections import Counter

import knotpy as kp
from common import (
    DATA_DIR, INVARIANTS, MAX_CROSSINGS, RESULTS_DIR, StepLog, invariant_key, mirror_invariant_key, parallel_map,
)

# title, column of the table of knotoids, its values, their names
COLUMNS = [("Chiral", "chiral", ["True", "False", "unknown"], ["Yes", "No", "Unknown"]),
           ("Rotatable", "rotatable", ["True", "False", "unlikely"], ["Yes", "No", "No*"])]


def count_knotoids(rows):
    """Return the lines of the table with the numbers of knotoids, the last line has the totals."""
    def line(label, selected):
        counts = [sum(row[field] == value for row in selected) for _, field, values, _ in COLUMNS for value in values]
        return [label, len(selected), *counts, sum(row["mutant"] is not None for row in selected)]

    lines = [line(n, [row for row in rows if row["diagram"].number_of_crossings == n])
             for n in range(MAX_CROSSINGS + 1)]
    return [*lines, line("Total", rows)]


def write_latex_table(lines, path):
    """Write the table with the numbers of knotoids in LaTeX."""
    header = ["", ""] + [rf"\multicolumn{{{len(names)}}}{{c}}{{{title}}}" for title, _, _, names in COLUMNS] + [""]
    subheader = ["Crossings", "Total"] + [n for *_, names in COLUMNS for n in names] + ["Same invariants as another"]
    *body, total = [" & ".join(map(str, line)) + r" \\" for line in lines]
    latex = [rf"\begin{{tabular}}{{l{'c' * (len(subheader) - 1)}}}", r"\toprule",
             " & ".join(header) + r" \\", " & ".join(subheader) + r" \\", r"\midrule",
             *body, r"\midrule", total, r"\bottomrule", r"\end{tabular}", r"* Conjectured."]
    path.write_text("\n".join(latex) + "\n", encoding="utf-8")


def log_table(log, title, header, lines):
    """Log a table with aligned columns. The first column is aligned to the left and the others to the right."""
    widths = [max(len(str(line[i])) for line in [header, *lines]) for i in range(len(header))]

    def text(line):
        first, *others = (str(value) for value in line)
        return "   ".join([first.ljust(widths[0]), *(v.rjust(width) for v, width in zip(others, widths[1:]))])

    log("")
    log(title)
    log("-" * len(text(header)))
    log(text(header))
    log("-" * len(text(header)))
    for line in lines:
        if line[0] == "Total":
            log("-" * len(text(header)))
        log(text(line))


def log_names(log, title, names):
    """Log a list of names, 10 in each line."""
    names = list(names)
    log("")
    log(f"{title} ({len(names)})")
    for i in range(0, len(names), 10):
        log("  " + " ".join(name.ljust(6) for name in names[i:i + 10]).rstrip())


def number_of_unique(keys):
    """Return for each invariant the number of knotoids with a value that no other knotoid has."""
    return [sum(number == 1 for number in Counter(values).values()) for values in zip(*keys)]


if __name__ == "__main__":
    with StepLog("15", "Final statistics") as log:
        table = kp.load_invariant_table(DATA_DIR / "13-knotoids-table.csv")
        rows = list(table.values())
        lines = count_knotoids(rows)
        write_latex_table(lines, RESULTS_DIR / "table.tex")

        keys = [invariant_key(row) for row in rows]
        mirror_keys = parallel_map(mirror_invariant_key, rows, "Mirror images")
        unique = number_of_unique(keys)
        unique_up_to_mirror = number_of_unique([tuple(frozenset(pair) for pair in zip(*both))
                                                for both in zip(keys, mirror_keys)])

        log_table(log, "Number of knotoids",
                  ["Crossings", "Total", "Chiral", "Achiral", "Unknown", "Rotatable", "Non-rotatable", "Not decided",
                   "Same invariants"], lines)
        log_table(log, f"Knotoids with a value of the invariant that no other of the {len(rows)} knotoids has",
                  ["Invariant", "Unique", "Not unique", "Unique up to mirror", "Not unique up to mirror"],
                  [[name, a, len(rows) - a, b, len(rows) - b]
                   for name, a, b in zip(INVARIANTS, unique, unique_up_to_mirror)])
        log_names(log, "Rotatable", (name for name, row in table.items() if row["rotatable"] == "True"))
        log_names(log, "Achiral", (name for name, row in table.items() if row["chiral"] == "False"))
        log_names(log, "K* = K and rotatable", (name for name, row in table.items()
                                                if str(row["mirror_type"]) == "K" and row["rotatable"] == "True"))
        log("")
        log("LaTeX table", "results/table.tex")
