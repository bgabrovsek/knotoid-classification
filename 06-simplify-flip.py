"""Join K and flip(K) in the unresolved groups, with depth 2. From here on, knotoids are classified up to flip."""
import knotpy as kp
from common import DATA_DIR, StepLog, reduce_groups, save_diagrams, save_groups
if __name__ == "__main__":
    with StepLog("06", "K and flip(K) are joined") as log:
        groups = kp.load_diagram_sets(DATA_DIR / "5-groups.txt")
        single, unresolved = reduce_groups(groups, depth=2, flip=True, log=log)
        save_diagrams("6-single-up-to-flip.txt", single)
        save_groups("6-groups-up-to-flip.txt", unresolved)
