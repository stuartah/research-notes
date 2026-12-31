# Pouzet’s transversal problem for pairs

Stuart Hadfield · 28 December 2026, revised 30 December 2026

## Build

From the extracted root run `pdflatex main.tex`, `bibtex main`, then `pdflatex main.tex` twice. Use pdfLaTeX with a standard TeX Live installation. The companion paper is available at https://stuarthadfield.me/research-notes/#pouzet-pairs-and-q-sets. No companion files are needed to build this note. No shell escape is needed. The paper has no figures, so fig/ is empty.

## Optional check of the linear equation on eight variables

The proof is analytic throughout. Run the following from the root with Python 3.8 or later. Only the standard library is needed.

```sh
python3 source/check_pencil.py
```

The output should match `data/pencil_counts.txt`. The script checks the dimension of the kernel of the linear equation in Lemma 5 and in the separate four-plus-four case in Lemma 6. It forms the matrix of the map from pairs of squarefree quadratics to squarefree cubics and eliminates modulo 5, 7 and 11. Projective changes of coordinates, variable permutations and nonzero scalings reduce the required lists to 675. The expected dimensions are 8, 10 and 12 for zero, one and two classes of size four. This calculation does not test the nonlinear equation, and the manuscript uses no computational assumption.

## Distinguished position in Lemma 5

Run `python3 source/check_directions.py` and compare with `data/direction_counts.txt`. This second enumeration fixes the first direction at infinity and tests all projective multisets on the remaining seven positions with each multiplicity at most three. The two left count columns indicate whether the distinguished direction has maximum multiplicity on all eight positions, including ties. The 456 lists over the field with five elements and 2,472 lists over the field with seven elements include 245 and 1,498 lists respectively in which the distinguished direction is less frequent than some other direction. This test reuses the matrix and elimination routines above.

## Exact checks of the examples

Run `python3 source/check_examples.py` and compare with `data/example_counts.txt`. The coefficients use integer arithmetic with the relation ω² = −1−ω. The program multiplies in the squarefree algebra, enumerates minimum transversals and checks the fractional matching values by finding permutations that send each vertex to a neighbor. It includes the closing example for pairs and triples. The weights on the four-vertex graph with a linear annihilator differ from those in the four-vertex square-zero example. In the latter graph the three opposite-edge products, taken one per matching, sum to zero.

These scripts use only the Python standard library. They do not search all nine-vertex graphs or establish the classification.
