# Finding and counting routes for a rolling die

Version 1.1, 30 December 2026. The [archived programs and verification data](https://github.com/stuartah/research-notes/tree/2443fb47bf066368028dbc50449a624dca1f5998/rolling-die/source) are cited in reference [17]. Figure 2 attains two minima for ordinary rolls with full pose return. No smaller square has two cycles (Theorem 12), and no pair on a common fully labeled rectangle differs on fewer than twelve edges (Proposition 10). Appendix B describes the two exhaustive searches used for the first result. Section 6.2 proves the second without a search. Proposition 9 bounds the number of routes with fixed poses. Theorem 11 gives the area bound for the folded layout. The source implements the slab widths and the three batches per row in Appendix A. Section 6 gives the reduction for a supplied route and for any fixed number of supplied routes. The computational checks concern the constructions and finite examples. The general complexity conclusions follow from the proof.

## Build the paper

Run pdfLaTeX twice in the package root to resolve the references. The thirteen vector drawings are in fig/ and the bibliography is in main.tex. Building the paper requires neither Python nor shell escape.

    pdflatex -halt-on-error main.tex
    pdflatex -halt-on-error main.tex

## Reproduce the finite checks

Use Python 3.10 or newer with assertions enabled and no extra packages. From the package root, run

    python3 source/check_all.py

This checks all 22 transcripts and four automatically generated TikZ files in a temporary directory. The scripts require no network access or Lean installation. For a quick first pass run examples.py, check_uljaj.py and layout_check.py separately. The full check compares every cell of two 15,720 by 15,720 boards in a stream and can take several minutes. No large board is written to disk.

Program | Coverage
--- | ---
examples.py | Check the first three sizes of the path construction, the mirror convention, the six-by-six cut example, both cycles of Figure 2 and the degree-elimination proof. Regenerate cycles.tex using --tex.
check_uljaj.py | Enumerate the earlier guarded join and ten-row frame by two methods. Count paths of the full six-column board in both orders of placement.
switch_check.py | Recover all 81 core covers per phase from the colors and verify both pairings, all poses, all direction-pair counts and the 40 changed edges.
cycle_counts.py | Count ordinary cycles for both die conventions on the historical boards and Figure 2. Verify that exchanging 3 and 4 exchanges the counts. Pair open ends to count free-spin cycles on Figure 2 and all grid cycles through side ten.
multiplicity.py | Check all 704 rooted directed simple cycles of length at most ten in the square lattice. Verify the five length-ten boundaries in a 3 by 2 box and the center obstruction of Proposition 10. Regenerate perimeters.tex using --tex. Enumerate the pose graphs defined by ordinary paths on five small rectangles, checking the face lengths and the cycle rank.
boundary_check.py | Independently recover the connections using disjoint sets. Compare with the boundaries of the contracted disks for 103 settings and check nine horizontal cases, 527 closing positions and 816 dense rectangles. Compare the circle count with the successor formula for 64 settings across four layouts.
layout_check.py | Check all site program costs, all nine seam costs, the worked two-by-two step counts and the selected boundary rows.
build_board.py | Read an oriented induced grid from a JSON file, check the input, and print the dimensions, one row, or the complete board.
end_to_end.py | Derive port pairings from physical paths and six-face rolls. Compare all digits in the two boards from the worked example and test every setting of the first lower-bound graph by composition at full padded width. No exhaustive claim for arbitrary inputs.
opening.py | Verify the six-by-six paths, poses and counts in Figure 1. Write a TikZ file for the drawing in the check directory.
tiles.py | Check both visit orders on the three-by-three board, including the half-turn at visit 5. Enumerate the three traversals in Figure 3 with the short pairs fixed and test ordinary rolls from the entry orientation.
cycles_2012.py | Check both historical constructions and count horizontal runs in the two drawings by De Biasi. The program documents the readings of each source.
verify.py | Implement the finite degree check in Figure 6, trace the remaining components, verify the actual rolls, check the four-column ending and test all choices of seam edges consistent with the label exclusions. Coordinates in verify.py are (row, column). Figure 6 uses (column, row).
frontier.py | Count the local completions again with a separate row-by-row algorithm, allowing all four combinations of side guards. Compare every surviving edge with the degree check. Both programs read the same digits.
identities.py | Check the cup moves, eight-band closing operation at widths 16 through 256 in steps of eight and ten-lane table by disjoint sets. Verify the three-by-three example and enumerate the right-corner paths in the earlier three-lane join.
strand_check.py | Check the plane-to-strip construction and the resulting number of components. Includes oriented grids, a two-tour example at every choice of the cut and synthetic switch diagrams. Lanes with no local operation pass straight through. The compact graph test serializes disjoint joins.
squares.py | Check all four reflections in all four horizontal phases. Enumerate the four-core rung patterns, build the 400-by-400 squares of Proposition 8 and test three settings of all 80 switches for both paths and cycles. Trace each roll, including closure on cycles. Compare the entire pose array, line data and edge distances. The physical tests sample settings. The count in the paper follows from the five-operation identity.
whole_count.py | Independently count all connected edge sets of each 400-by-400 example. This program uses (column, row) and all six positions of the die. A reference cover supplies the degrees and an orientation for enumeration. All legal edges of the entire grid are then available. No interior ports are imposed. Strongly connected components, elimination of proper circuits and dynamic programming on endpoint pairings give the multiplicities. This is a check of the first size, not a proof for the whole family.
mesh.py | Implement the 40-lane construction of Theorem 11 including the folded mesh, fixed cases, seam batches, local switch program and bottom closure. Report the sizes of four layouts from the six-row family.
check_mesh.py | Compare the incidence of every type of site and horizontal connection against the requested matching. Test all choices on small oriented grids, turns in folded strips and an induced two-tour grid. Independently count the first six members of the lower-bound family by enumeration of directed paths.
mesh_labels.py | Generate top labels row by row. Compare all cells of both 400-by-400 examples to squares.py. Check 86 rows, including all switch cores and their separators within each 17-row operation, on each board for the first member of the six-row family.
illustration.py | Replay the fixed arcs, adjacency order, both switch settings and reserved outputs of Figure 8 against the compiled joins. Trace the eight choices in the three-block example of Figure 9, including every bridge and the return path.

In the programs A, B, C and D when used as operation codes denote the join J, its horizontal reflection, its vertical reflection and the double reflection. In identities.py these are J, x, y and z. The constant C in verify.py contains the four-column ending. All checks use undirected edge sets.

## Reproduce the area construction

From the root, the following commands use the two-by-two example, extract one path-board row and test the full-width construction.

    python3 source/build_board.py
    python3 source/build_board.py source/square.json --path --row 12
    python3 source/end_to_end.py

Use a JSON file in the format of source/square.json. Coordinates are integer pairs ordered by row and column. Each pair of neighboring vertices must carry exactly one arc and the maximum total degree must be three or less. Omit --path for cycles. The --stream option writes all labels with one newline per row. The two-by-two example alone emits over 247 MB. Larger instances may require many gigabytes. Hashes in data/end_to_end.txt cover the concatenated ASCII digits without newlines.

For the Python interface, in the directory containing the Python files, use

    from mesh import plan, chain
    from mesh_labels import row
    vertices, arcs = chain(1)
    n, bands = plan(vertices, arcs)
    print(n, len(bands))
    print(row(n, bands, 12, path=False)[:80])

Supply an oriented induced square grid graph of maximum degree three. A vertex is a pair (row, column). An arc is a pair (tail, head). The function plan returns a side length and all bands except the last eight. The final_bands(n) function in mesh.py produces those bands. The function row(n, bands, y, path) returns a string of n digits. Set path=True for the path frame. The input to the switch is its source vertex, independent of any solution. Choose the first outgoing arc clockwise after the incoming one for the right switch setting and the other for the left setting.

The explicit side bound in Theorem 11 is deliberately conservative. For example the unoptimized layout of chain(1) has side 138696. Use individual rows or a stream instead of storing the entire board. The tests on selected inputs compare boundary components, including unwanted circles, to a direct computation on the graph of chosen successors. Most use only the occupied block width for the last eight bands. The two-by-two test also runs the closure at the exact padded width. The Python checks supplement the proofs in the paper.

## Check the folded layout

For h at most w, set L to the ceiling of the square root of hw. Use at most floor(L/h) slabs, dividing the long side as evenly as a common integer width permits. This yields at most L rows and 4L columns. Each row has two horizontal batches followed by one batch for the sites. The operations use at most 52 of 80 lanes per horizontal connection and 34 of 40 lanes per site, leaving the necessary background columns even between adjacent sites. The proof bounds the three batch lengths by 378, 642 and 1924. The site maximum observed in the specific program is 1728.

The new boundary_check.py tests the outputs of mesh.py without importing check_mesh.py or relying on its tracing routine. For the geometry test only, it includes all lattice edges, even at degree four, so every cut position is exercised. For the four complete layouts it uses the first member of the six-row family, with two different choices of cut and both the default and an intentionally narrow slab width. These tests use the occupied block width. The separate end_to_end.py composes all 16 switch settings at the padded width for the default layout.

## The twelve-edge minimum

For both Figure 2 witnesses, examples.py checks the complete edge sets, the final poses, their common labels, all 138 common edges and the twelve perimeter edges in the symmetric difference. For the lower bound, multiplicity.py enumerates simple closed walks rooted at the origin, counting both directions. Among 8, 24, 112 and 560 walks of lengths 4, 6, 8 and 10, the respective counts restoring the pose are 0, 0, 16 and 40. Only the square of side two steps and the strip of size one by four steps occur as returning boundaries. The script also checks all pairs of overlapping row intervals up to reflection that span a three-by-two box and regenerates the diagram by walking each representative from its upper left. The planar matching argument in the paper excludes the strip.

## Grid cycles that restore the starting pose

The C++17 program returns.cpp counts returns without comparing labelings. The Python suite needs no compiler. From the unpacked root use

    c++ -std=c++17 -O3 source/returns.cpp -o returns
    ./returns

The expected output is

    side half_covers distinct_summaries grid_cycles pose_restored
    2 1 1 1 0
    4 6 6 6 2
    6 158 141 1072 134
    8 25140 10668 4638576 422242
    10 15645385 1023444 467260456608 39351741716

A cycle cuts into two path covers. At each grid point of the upper half, choose the rightward and downward edges making its degree two, allowing the last row to use the cut. Trace from the cut edges and reject a cover unless every cell is reached. Group the remaining covers by the matching on cut edges and the permutation of the six faces along each path, using the inverse in reverse order. A half turn gives all lower covers. Include both seam rolls on each lower path and neither on each upper path. The matching test accepts precisely one circle. Starting on a fixed seam edge, multiply rotations in traversal order. Each ordered pair of covers produces one undirected edge set. The totals before the identity test agree with OEIS A003763 and with the independent frontier calculation in cycle_counts.py.

For side ten the identity test leaves 39,351,741,716 cycles. The program returns.cpp discards the interior labels. The following programs resolve the additional question of equality of labelings.

## Reproduce Theorem 12

Use a 64-bit system with C++17 and assertions enabled. The commands below use GCC and OpenMP. From the archive root run

    g++ -O3 -std=c++17 -fopenmp source/ten.cpp -o ten
    g++ -O3 -std=c++17 -fopenmp source/audit.cpp -o audit
    export OMP_NUM_THREADS=7 OMP_DYNAMIC=FALSE
    ./ten 0
    ./audit 0
    ./audit 1
    for side in 2 4 6 8 10
    do
        ./ten "$side" && ./audit "$side" || exit 1
    done

The final two runs on side ten are the substantial ones. Run them in sequence. Allow about 6 GiB of available memory. With GCC 14.2 on Linux, seven threads and -march=native, our two side-ten runs took about 85 and 115 seconds and peaked at 3.8 and 4.3 GiB. Times and memory use will vary. Omit -fopenmp for a sequential run. No stored collection of full grids or external files is needed.

For a positive control, ten 0 restricts the covers to the halves of the two walks from Figure 2, first as drawn and then rotated clockwise. In each orientation it outputs the normalized 144 digits and two roll words and reports one match. Only after rotation do the cycles have different sets of cut edges. The two audit controls use arguments 0 and 1 respectively. These are tests on selected covers, not an enumeration of all cycles of side twelve.

For the exhaustive runs, a pair of adjacent labels at the upper left fixes the initial pose of any ordinary cycle starting east. Normalize it to (1,2,3). Read the counts under “labeled covers” in ten and “records” in audit as the number of distinct upper records of Appendix B. On side ten both report 1,919,397,439 such records for 39,351,741,716 returning cycles. A weighted sum computed with unsigned 64-bit arithmetic only groups records for comparison. Equal arrays always have equal sums, regardless of the choice of coefficients or of which bits are kept.

The first program visits cells individually and reflects the lower half. Each upper record is a cover and one feasible vector of initial poses, with the leftmost port fixed. For speed, within each path it first sums the cell coefficients by local face, then permutes the six sums to match the required pose. The default side-ten run uses outputs of std::mt19937_64 with seed 43837219 in row order. Number the bits of the unsigned sum starting with 0 at the least significant position. Bits 12–14 choose one of eight passes, bits 0–11 choose a bucket, and bits 32–63 are compared after sorting. Changing the weights can affect the first count column on page 23. The geometric and literal tests do not rely on the probability of a tie. It checks every pair with the same selected bits, applies the central square and shared-port conditions, and finds 1,603,663 pairs to extend. After matching the lower edges outside the square it traces 1,330,775 pairs of full cycles. The final count under “equal arrays” is zero. If there is a match the program prints the array and both words.

The second program uses complete row choices, signed coordinate axes, a half turn below the cut and different weights (seed 272777). It retains the list of all compatible lower groups for each upper pose vector. It omits the central square and shared-port filters, keeping the necessary change in one of the first four rows proved in Appendix B. For 23,891,632 pairs it compares sorted lists of lower sums using the same upper-left normalization. The lists represent 33,254,514,779 possible completion pairs. No lists intersect. A tie would need inspection, and the program would exit with a nonzero status. Absence of ties rules out equality without any assumption on the chance of a spurious match.

Both tests count undirected edge sets and require full pose return. Board coordinates are fixed. There are 24 initial poses and the first two digits distinguish them, giving 944,441,801,184 labelings with one cycle on side ten. The result concerns ordinary rolls only. For free spins, see cycle_counts.py.

## Regenerate all thirteen drawings

The figures use TikZ, Latin Modern and the standalone class. To regenerate their PDFs from the editable drawing sources run

    python3 source/multiplicity.py --tex
    python3 source/tiles.py --tex
    python3 source/examples.py --tex
    python3 source/opening.py
    for name in opening extend cycles tiles lanes switch patches cap fold chain site bridge perimeters
    do
        pdflatex -halt-on-error -output-directory=fig "source/$name.tex"
    done

## Attribution

The initial plane construction, switch and ordering of the strands follow Luka Uljaj, [Spanning a fully labeled rectangle with a rolling die](https://github.com/luljaj/rolling-die-np/blob/e66bec0db4b21567cfb6b5411a1b718ccc0cec54/paper/paper.pdf), Sections 2–9. The manuscript is marked [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The figures are redrawn and the proofs adapted to solution sets and rotation bounds. Section 4 reproduces the earlier three-lane digits for a direct comparison with the six-lane join. References 6–9 describe the earlier path, cycle and top-return results. The checks are implemented separately and require no external formalization.


The source notes and exact GitHub revisions for references 6–9 appear in the bibliography. For the correction to Pálvölgyi’s board see https://github.com/We-Solve/research/issues/60. The checks in this package are finite computations, separate from all cited Lean developments.

The earlier public note (v1.0) and its original scripts are at https://github.com/stuartah/research-notes/tree/6d38005267893cbf21eb07253b5b4edba9b10d0e/rolling-die. This revision also includes the small-cycle certificate, the older-template comparison, a command-line builder and expanded validation programs.

A review of an earlier draft reported the die-dependent counts and 317 free-spin cycles on Figure 2. The program here recomputes these values. It reads the digit arrays and corrected walk from the other example files and uses its own enumeration routines. The two rolls at the upper-left corner fix an ordinary cycle's initial pose. Starting there toward the east therefore counts each undirected cycle once. For free spins, the frontier stores the pairs of edges joined in the processed region. A path may join its own ends only at the last cell. We count edge sets, never spin choices. The grid count in cycle_counts.py precedes the tests for pose return and equal labelings. The top-only return example cited on page 3 comes from Cameron-Lyons, https://github.com/lefttosolve2/open-math-agents/issues/360515 (25 December 2026).
