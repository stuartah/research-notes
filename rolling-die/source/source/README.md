# A second route for a rolling die

## Build the paper

Run pdfLaTeX twice in the package root to resolve the references. The ten vector drawings are in fig/ and the bibliography is in main.tex. Building the paper requires neither Python nor shell escape.

    pdflatex -halt-on-error main.tex
    pdflatex -halt-on-error main.tex

## Check the proof

Use Python 3.10 or newer with assertions enabled. No third-party modules are required. From the package root run, for example

    python3 source/verify.py
    python3 source/identities.py

To compare all thirteen programs against the supplied transcripts on a Unix-like system, run

    set -eu
    tmp=$(mktemp -d)
    for name in opening tiles cycles_2012 verify frontier identities strand_check squares whole_count mesh check_mesh mesh_labels illustration
    do
        python3 "source/$name.py" > "$tmp/$name.txt"
        diff -u "data/$name.txt" "$tmp/$name.txt"
    done

Program | Coverage
--- | ---
opening.py | Verify the six-by-six paths, poses and counts in Figure 1. Write a TikZ file for the drawing in the check directory.
tiles.py | Check both visit orders on the three-by-three board, including the half-turn at visit 5. Enumerate the three traversals in Figure 2 with the short pairs fixed and test ordinary rolls from the entry orientation.
cycles_2012.py | Check both historical constructions and count horizontal runs in the two drawings by De Biasi. The program documents the readings of each source.
verify.py | Implement the finite degree check in Figure 5, trace the remaining components, verify the actual rolls, check the four-column ending and test all choices of seam edges consistent with the label exclusions. Coordinates in verify.py are (row, column). Figure 5 uses (column, row).
frontier.py | Count the local completions again with a separate row-by-row algorithm, allowing all four combinations of side guards. Compare every surviving edge with the degree check. Both programs read the same digits.
identities.py | Check the cup moves, eight-band closing operation at widths 16 through 256 in steps of eight and ten-lane table by disjoint sets. Verify the three-by-three example and enumerate the right-corner paths in the earlier three-lane join.
strand_check.py | Check the plane-to-strip construction and the resulting number of components. Includes oriented grids, a two-tour example at every choice of the cut and synthetic switch diagrams. Lanes with no local operation pass straight through. The compact graph test serializes disjoint joins.
squares.py | Check all four reflections in all four horizontal phases. Enumerate the four-core rung patterns, build the 400-by-400 squares of Proposition 3 and test three settings of all 80 switches for both paths and cycles. Trace each roll, including closure on cycles. Compare the entire pose array, line data and edge distances. The physical tests sample settings. The count in the paper follows from the five-operation identity.
whole_count.py | Independently count all connected edge sets of each 400-by-400 example. This program uses (column, row) and all six positions of the die. A reference cover supplies the degrees and an orientation for enumeration. All legal edges of the entire grid are then available. No interior ports are imposed. Strongly connected components, elimination of proper circuits and dynamic programming on endpoint pairings give the multiplicities. This is a check of the first size, not a proof for the whole family.
mesh.py | Implement the 40-lane construction of Theorem 4 including the folded mesh, fixed cases, seam batches, local switch program and bottom closure. Report the sizes of four layouts from the six-row family.
check_mesh.py | Compare the incidence of every type of site and horizontal connection against the requested matching. Test all choices on small oriented grids, turns in folded strips and an induced two-tour grid. Independently count the first six members of the lower-bound family by enumeration of directed paths.
mesh_labels.py | Generate top labels row by row. Compare all cells of both 400-by-400 examples to squares.py. Check 86 rows, including all switch cores and their separators within each 17-row operation, on each board for the first member of the six-row family.
illustration.py | Replay the fixed arcs, adjacency order, both switch settings and reserved outputs of Figure 7 against the compiled joins. Trace the eight choices in the three-block example of Figure 8, including every bridge and the return path.

In the programs A, B, C and D when used as operation codes denote the join J, its horizontal reflection, its vertical reflection and the double reflection. In identities.py these are J, x, y and z. The constant C in verify.py contains the four-column ending. All checks use undirected edge sets.

## Reproduce the area construction

In the directory containing the Python files, use

    from mesh import plan, chain
    from mesh_labels import row
    vertices, arcs = chain(1)
    n, bands = plan(vertices, arcs)
    print(n, len(bands))
    print(row(n, bands, 12, path=False)[:80])

Supply an oriented induced square grid graph of maximum degree three. A vertex is a pair (row, column). An arc is a pair (tail, head). The function plan returns a side length and all bands except the last eight. The final_bands(n) function in mesh.py produces those bands. The function row(n, bands, y, path) returns a string of n digits. Set path=True for the path frame. The input to the switch is its source vertex, independent of any solution. Choose the first outgoing arc clockwise after the incoming one for the right switch setting and the other for the left setting.

The area guarantee is asymptotic. For example the unoptimized layout of chain(1) has side 203880. Use individual rows or a stream instead of storing the entire board. The tests for arbitrary inputs compare boundary components, including unwanted circles, to a direct computation on the graph of chosen successors. Most use only the occupied block width for the last eight bands. The two-by-two test also runs the closure at the exact padded width. The Python checks supplement the proofs in the paper.

## Regenerate all ten figures

The figures use TikZ, Latin Modern and the standalone class. To regenerate their PDFs from the editable drawing sources run

    python3 source/tiles.py --tex
    for name in opening tiles lanes switch patches cap fold chain site bridge
    do
        pdflatex -halt-on-error -output-directory=fig "source/$name.tex"
    done

## Attribution

The initial plane construction, switch and ordering of the strands follow Luka Uljaj, [Spanning a fully labeled rectangle with a rolling die](https://github.com/luljaj/rolling-die-np/blob/main/paper/paper.pdf), Sections 2–9. The manuscript is marked [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The figures are redrawn and the proofs adapted to solution sets and rotation bounds. Section 4 reproduces the earlier three-lane digits for a direct comparison with the six-lane join. References 6–9 describe the earlier path, cycle and top-return results. The checks are implemented separately and require no external formalization.
