# Classification of knotoids

This repository contains the classification scripts, plantri input graphs, and final tables in `results`. Intermediate `data`, local archives in `old`, and the paper's LaTeX working folders are kept outside the published repository.

Classification of prime spherical knotoids with up to 7 crossings. Run the files `00-...py` to `17-...py` in this order from the IDE; they need no arguments. The settings are at the top of `common.py`. Set `MAX_CROSSINGS = 5` there for a quick test of all steps.

| Step | What it does |
|---|---|
| 00 | plantri graphs → graphs with two vertices of degree 1 and the others of degree 4 |
| 01 | graphs → knotoid diagrams, with all choices of crossings, one of K, flip(K), K\*, flip(K\*) |
| 02 | simplification, removal of composite knotoids; at the end, flips and mirrors are added |
| 03 | invariants |
| 04, 05 | groups with equal invariants, reduced by moves, K and flip(K) are kept apart |
| 06, 07 | the same, K and flip(K) are joined |
| 08 | optional, needs SnapPy (`pip install snappy`): shows that the knotoids in the unresolved groups are different |
| 09 | pictures of the unresolved groups |
| 10 | one table, up to flip |
| 11 | mirror images |
| 12 | one knotoid of each mirror pair, final names, pictures |
| 13 | rotatability and type of achirality, `results/knotoids-*.csv`; needs SnapPy (`pip install snappy`) |
| 14 | LaTeX table of all knotoids, `results/full-table.tex` |
| 15 | statistics on the screen and in the log, LaTeX table with the numbers of knotoids, `results/table.tex` |
| 16 | needs SnapPy: exact proof that the knotoids with the same invariants are different, types of all lifts, `results/table-pairs.tex` and `results/table-invariants.tex` |
| 17 | copies the pictures and tables to `Classification_of_knotoids_latex`, the folder of the paper |

## Input

The folder `plantri` has the files `graphs{n}.txt`, where n is the number of crossings + 2:

    ./plantri -p -c1 -m1 -a 2 > graphs2.txt
    ...
    ./plantri -p -c1 -m1 -a 9 > graphs9.txt

For 7 crossings, n = 9 is needed. The file `graphs9.txt` has 580555 graphs.

## Symmetries

- mirror(K) switches all crossings, flip(K) is the rotation rot(K) from the paper.
- The table is up to mirror, flip and reversal. Reversal is built in, because the diagrams are not oriented.
- None of the five invariants of step 03 separates K from flip(K). A knotoid is `rotatable = True` only if moves were found. It is `False` only if an invariant in `lifts.py` is different for K and flip(K), for most knotoids the Jones polynomials of the over- and under-closure. `unlikely` means that it is not decided.
- `chiral = True` is a proof, because the invariants of K and its mirror image are different.

## Folders

| Folder | Content |
|---|---|
| `plantri` | input, the graphs from plantri |
| `data` | files that the steps pass to each other |
| `results` | final tables, `log.txt` with the statistics of all finished steps, and `log` with one file for each step |
| `old` | earlier scripts and results |

Step 00 starts a new run. If there are files of an earlier run, it moves `data` and `results` to a new folder in `old`. All other steps overwrite only their own files. Step 03 continues where it was stopped.

## Speed

`fast_yamada` in `common.py` gives the same polynomials as `kp.yamada` (checked on all 427 knotoids of the old table). The slow phase 4 of step 02 is made only for one diagram of each group with equal invariants. The slower scripts are in `old/scripts-2026-12-28-before-speedup`.

## Old results

- The tables from March 2026 (`knotoids-0.csv` to `knotoids-7.csv`, `knotoids.pdf`, `table.txt`) and the files of the steps are directly in `old`. Their scripts are in `old/scripts-2026-03`; the steps had other numbers there.
- `old/run-2026-12-28`: steps 00 to 05 for 7 crossings, without a log.
