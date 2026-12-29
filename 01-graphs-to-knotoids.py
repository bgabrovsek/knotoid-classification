"""Replace the vertices of the graphs by crossings in all possible ways.

Of the four diagrams K, flip(K), K* and flip(K*), only one is saved. The other three are added at the end of step 02.

Graphs with a connected sum or an additional bridge are left out: if such a diagram is a minimal diagram, the knotoid is
composite, and otherwise the knotoid also has a smaller diagram.
"""
import knotpy as kp
from common import (
    DATA_DIR, MAX_CROSSINGS, StepLog, by_crossings, is_composite, parallel_map, representative, save_diagrams,
)


def is_composite_graph(g):
    return len(g) > 2 and is_composite(kp.vertices_to_crossings(g))


def graph_to_knotoids(g):
    """Return the pair (number of diagrams up to symmetry, set of diagrams after crossing-decreasing moves)."""
    knotoids = {representative(k) for k in kp.vertices_to_crossings(g, all_crossing_signs=True)}
    return len(knotoids), {representative(kp.simplify_decreasing(k)) for k in knotoids}


if __name__ == "__main__":
    with StepLog("01", "Knotoid diagrams from graphs") as log:
        all_graphs = [g for n in range(MAX_CROSSINGS + 1)
                      for g in kp.load_diagrams(DATA_DIR / f"0-graphs-{n}-crossings.txt")]
        graphs = [g for g in all_graphs if not is_composite_graph(g)]
        log("Graphs", len(all_graphs))
        log("Graphs left out, because all their diagrams are composite", len(all_graphs) - len(graphs))
        log("Graphs used", len(graphs))

        results = parallel_map(graph_to_knotoids, graphs, "Graphs to knotoids")
        knotoids = sorted(set().union(*(diagrams for _, diagrams in results)))
        log("Choices of crossings", sum(2 ** (len(g) - 2) for g in graphs))
        log("Diagrams up to flip and mirror", sum(number for number, _ in results))
        log("Diagrams after crossing-decreasing moves R1 and R2", len(knotoids))
        log("Diagrams by crossings", by_crossings(knotoids))
        save_diagrams("1-knotoids.txt", knotoids)
