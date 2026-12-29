"""Draw the groups that could not be resolved."""
import knotpy as kp
from common import DATA_DIR
if __name__ == "__main__":
    groups = kp.load_diagram_sets(DATA_DIR / "7-groups-up-to-flip.txt")
    if groups:
        kp.export_pdf_groups(groups, DATA_DIR / "7-groups.pdf", ignore_errors=True, arc_width=2.0,
                             layout="relaxed")
    print("Groups:", len(groups))
