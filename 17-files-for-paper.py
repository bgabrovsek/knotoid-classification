"""Copy the pictures and tables to the folder of the paper. Run it after steps 12, 14 and 16.

The numbers in the text of main.tex are not changed.

Files in PAPER_DIR:
    knotoids.pdf          pictures, page n is the n-th knotoid
    table-pairs.tex, table-invariants.tex
    full-table.tex        the Appendix as a separate document
    table-insert.tex      the Appendix without the preamble, it can be included in main.tex
"""
import re
import shutil

from common import DATA_DIR, HERE, RESULTS_DIR, StepLog

PAPER_DIR = HERE / "Classification_of_knotoids_latex"

# the files that are needed, and the steps that write them
NEEDED = {
    DATA_DIR / "knotoids.pdf": "12",
    RESULTS_DIR / "full-table.tex": "14",
    RESULTS_DIR / "table-pairs.tex": "16",
    RESULTS_DIR / "table-invariants.tex": "16",
}

if __name__ == "__main__":
    with StepLog("17", "Files for the paper") as log:
        missing = [f"{path.name} (run step {step})" for path, step in NEEDED.items() if not path.exists()]
        if missing:
            raise SystemExit("Nothing was copied, because files are missing: " + ", ".join(missing))
        PAPER_DIR.mkdir(exist_ok=True)
        shutil.copyfile(DATA_DIR / "knotoids.pdf", PAPER_DIR / "knotoids.pdf")
        for name in ("table-pairs.tex", "table-invariants.tex"):
            shutil.copyfile(RESULTS_DIR / name, PAPER_DIR / name)

        text = (RESULTS_DIR / "full-table.tex").read_text(encoding="utf-8")
        # the path of the pictures on this computer is replaced by a path in the folder of the paper
        text = re.sub(r"(\\includegraphics\[[^]]*\])\{[^}]*knotoids\.pdf\}", r"\1{knotoids.pdf}", text)
        text = text.replace(r"\title{Classified Knotoids}", r"\title{Appendix: Table of spherical knotoids up to 7 crossings}")
        (PAPER_DIR / "full-table.tex").write_text(text, encoding="utf-8")
        body = text.split(r"\maketitle", 1)[1].rsplit(r"\end{document}", 1)[0]
        (PAPER_DIR / "table-insert.tex").write_text(body.strip() + "\n", encoding="utf-8")
        log("Knotoids in the Appendix", body.count(r"\includegraphics"))
