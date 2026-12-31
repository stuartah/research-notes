# Pouzet's transversal problem for pairs and q-sets

Stuart Hadfield · 30 December 2026

This archive contains the source of the self-contained follow-on paper. It compiles from the root directory. Paper I is cited for provenance. Its source and proofs are not prerequisites. The layer diagram is included as a vector PDF. No shell escape is required.

## Build

Run pdflatex main.tex, bibtex main, then pdflatex main.tex twice. The manuscript is in main.tex. Sections 12 and 13 contain the small-degree proofs and the remaining five-set cases. References are in bib.bib.

To regenerate Figure 1, run `pdflatex -output-directory=fig source/layers.tex` from the root with TikZ and the standalone class installed. Only `fig/layers.pdf` is needed for the main build.

## Optional consistency checks

Run each command from the archive root with Python 3.10 or later and assertions enabled. The scripts for triples, links, frontier and coefficients also require SymPy. Each script prints a report for comparison with the corresponding file in data. All checks use finite examples or identities. The proofs are independent of them.

| Command | Expected output | What is checked |
|---|---|---|
| python3 source/check_examples.py | data/example_counts.txt | Exact arithmetic, covers and fractional matching certificates |
| python3 source/check_matching.py | data/matching_counts.txt | Explicit full-support examples, exhaustive small joint covers and 256 rank tests for bidegree (1,1) |
| python3 source/check_rows.py | data/row_counts.txt | Marked covers on every five-vertex unweighted graph |
| python3 source/check_triples.py | data/triple_counts.txt | The cubic example, shared blocks, deletion patterns and an example on seven points |
| python3 source/check_bounds.py | data/bound_counts.txt | Examples through degree six and the initial numerical optimization through degree 150 |
| python3 source/check_links.py | data/link_counts.txt | The table in Section 12.1, the component inequalities, the mixed products, all five-point triple coefficients and both fourteen-point exterior configurations |
| python3 source/check_stability.py | data/stability_counts.txt | Disjoint omissions, the stability recurrence and row dimensions |
| python3 source/check_frontier.py | data/frontier_counts.txt | Theorem 27 in degrees 3 through 250, the cost refinement through 140, the quintic table, five crossing coefficients and the retention budgets in the last proposition |
| python3 source/check_reductions.py | data/reduction_counts.txt | The binomial identity (9), the matching coefficients and the case reductions in Sections 12.4–12.6 and 13 |
| python3 source/check_coefficients.py | data/coefficient_counts.txt | Exact row lifts, the disconnected reduction in Theorem 27 and the four-point calculation in Proposition 32 |
| python3 source/check_block_maps.py | data/block_maps_counts.txt | Row and multiplication kernels on one and two blocks, including the tensor step in Section 12.3 |
| python3 source/check_cost_three.py | data/cost_three_counts.txt | Exact cost and row-witness tests on two ten-vertex families and sharp twelve-vertex controls |

Run `python3 source/verify.py` to execute all twelve checks and compare their output with the reference files.

The checks in check_coefficients.py use rational kernel bases on up to ten vertices and the Eisenstein integer arithmetic in check_examples.py. Theorem 27 is proved for all degrees in its range independently of Sections 10, 12 and 13 and of these tests.

Full column rank modulo 1009 implies full rational column rank in the tested matching examples. The row check uses ranks modulo 101 as lower bounds for rational ranks. The degree cutoff in each finite test does not limit the corresponding theorem.

For the block maps, the substitutions of 2 and 4 for the cube root of unity in the field of seven elements certify rank lower bounds over the Eisenstein field. Explicit kernel vectors give the matching upper bounds. In particular the ten products of a variable with the difference of the two blocks form a basis for the degree-three kernel.

The cost-three search uses integer column elimination. On ten vertices it covers 90 choices of weights constant on two classes and across the cut, plus 100 choices on two four-cliques joined through a vertex carrying one leaf. These are parameter counts. Some choices give identical or isomorphic forms. All 114 choices with cost three have a degree-six row witness, verified by multiplication. The check does not assert that six is minimal for these examples. Eight further controls use three disjoint four-cliques on twelve points. The absence of a witness in degree five rules out lower degrees there, since one can extend a term to degree five by multiplying by a disjoint monomial. These finite tests leave the conjecture open.

Run `sha256sum -c source/SHA256SUMS` to check file integrity immediately after extraction.
