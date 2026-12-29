"""Make all graphs of knotoid diagrams: two vertices of degree 1, all others of degree 4, no loops.

Input: PLANTRI_DIR/graphs{n}.txt, n = number of crossings + 2. For 7 crossings, n goes up to 9:
    ./plantri -p -c1 -m1 -a 2 > graphs2.txt
    ...
    ./plantri -p -c1 -m1 -a 9 > graphs9.txt
Here, -p gives plane graphs, -c1 connectivity at least 1, -m1 minimal degree at least 1, -a the ascii format. Without
-o, a graph and its reflection are the same, so the reflections are added in step 01.

Plantri gives graphs without parallel edges. The parallel edges are added here. Graphs with loops are not needed, since
a loop is removed by the move R1.

Up to March 2026, a new edge was always placed next to the old one. Such two edges bound an empty region, so graphs with
something between the edges were lost, e.g. the graph of the knotoid 2_1, where an endpoint lies between two parallel
edges. Now, the new edge is placed in every face in every possible way.

This step starts a new run: the files of an earlier run are moved to a new folder in old.
"""
from itertools import combinations

import knotpy as kp
from common import MAX_CROSSINGS, PLANTRI_DIR, StepLog, parallel_map, save_diagrams, start_new_run
# Number of graphs, where a graph and its reflection are the same and the graphs of links are not counted. The numbers
# were obtained by an independent method, from all Gauss words that can be drawn on the sphere.
EXPECTED = {2: 1, 3: 2, 4: 12, 5: 42, 6: 219, 7: 1077}
def can_be_completed(line):
    """Return True if the plantri graph has exactly two vertices of degree 1 and the others of degree at most 4."""
    degrees = [len(neighbors) for neighbors in line.split(maxsplit=1)[1].strip().split(",")]
    return degrees.count(1) == 2 and max(degrees) <= 4
def is_knotoid_graph(g):
    return sorted(g.degree(v) for v in g.vertices)[2:] == [4] * (len(g) - 2)
def unsensed_canonical(g):
    """Return the same graph for g and its reflection."""
    return min(kp.canonical(g), kp.canonical(kp.flip(g)))
def is_dead_end(g):
    """Return True if a vertex still needs an arc, but none of its neighbors does."""
    open_vertices = {v for v in g.vertices if g.degree(v) in (2, 3)}
    return any(all(g.twin(ep).node not in open_vertices - {v} for ep in g.endpoints[v]) for v in open_vertices)
def add_parallel_arc(g):
    """Return all graphs with one more arc between two vertices of degree 2 or 3 that are already adjacent."""
    adjacent = {frozenset(ep.node for ep in arc) for arc in g.arcs}
    result = set()
    for face in g.faces:
        for ep1, ep2 in combinations(face, 2):
            if frozenset((ep1.node, ep2.node)) not in adjacent or ep1.node == ep2.node:
                continue
            if g.degree(ep1.node) not in (2, 3) or g.degree(ep2.node) not in (2, 3):
                continue
            new = g.copy()
            # an arc inserted at the positions of two endpoints of a face goes through this face
            kp.insert_arc(new, ((ep1.node, ep1.position), (ep2.node, ep2.position)))
            if not is_dead_end(new):
                result.add(unsensed_canonical(new))
    return result
def complete(g):
    """Return all knotoid graphs that are obtained from a graph by adding parallel arcs."""
    result, level = set(), set() if is_dead_end(g) else {unsensed_canonical(g)}
    while level:
        result |= {h for h in level if is_knotoid_graph(h)}
        level = {new for h in level if not is_knotoid_graph(h) for new in add_parallel_arc(h)}
    return result
def has_one_strand(g):
    """Return True if the graph is a diagram of a knotoid, i.e. it has no closed components."""
    return kp.number_of_link_components(kp.vertices_to_crossings(g)) == 1
if __name__ == "__main__":
    start_new_run()
    with StepLog("00", "Graphs of knotoid diagrams") as log:
        total = 0
        for n in range(2, MAX_CROSSINGS + 3):
            crossings = n - 2
            with open(PLANTRI_DIR / f"graphs{n}.txt", encoding="utf-8") as f:
                lines = [line for line in f if line.strip()]
            plantri_graphs = [kp.from_plantri_notation(line) for line in lines if can_be_completed(line)]
            graphs = sorted(set().union(*parallel_map(complete, plantri_graphs, f"{crossings} crossings")))
            all_graphs = len(graphs)
            graphs = [g for g in graphs if has_one_strand(g)]
            total += len(graphs)
            log(f"{crossings} crossings", f"{len(lines)} plantri graphs, "
                f"{len(plantri_graphs)} with two vertices of degree 1 and the others of degree at most 4, "
                f"{all_graphs} graphs after parallel arcs are added, "
                f"{all_graphs - len(graphs)} of them with closed components, {len(graphs)} graphs of knotoids")
            if crossings in EXPECTED and len(graphs) != EXPECTED[crossings]:
                raise RuntimeError(f"Expected {EXPECTED[crossings]} graphs with {crossings} crossings, got {len(graphs)}.")
            save_diagrams(f"0-graphs-{crossings}-crossings.txt", graphs)
        log("Graphs of knotoids, up to reflection", total)
