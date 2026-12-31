# Finding and counting routes for a rolling die

Stuart Hadfield

Version 1.1 · 30 December 2026 · [shadfield@usra.edu](mailto:shadfield@usra.edu)

**[Read the PDF](Rolling_Die_Research_Note.pdf)** · [Download PDF](https://github.com/stuartah/research-notes/blob/main/rolling-die/Rolling_Die_Research_Note.pdf?raw=1) · [Download source](https://github.com/stuartah/research-notes/blob/main/rolling-die/Rolling_Die_Research_Note_Source.zip?raw=1) · [Browse source](source/) · [Website](https://stuarthadfield.me/research-notes/#rolling-die)

## Can the labels determine the route?

Imagine rolling a die across a square, visiting each cell once and writing down the number on top. If someone shows you one route that fits those numbers, can you find another? Can you tell whether the route you were shown is unique?

For both paths and cycles, finding another route given one is ASP-complete. Deciding whether another exists is NP-complete, testing uniqueness of the supplied route is coNP-complete and counting the other routes is #P-complete. The construction preserves solutions one for one on a square. Spins between rolls add no routes to the constructed boards.

![Two paths on identical 6 × 6 boards start at the upper left and finish in row 4, column 3. Each path has three orange edges absent from the other.](figures/rolling-die.svg)

*The two paths have the same starting cell, initial orientation and finish. Each makes 17 turns, with identical counts in every row and column. The orange edges distinguish the paths. The construction extends to every square size from six onward.*

Figure 2 gives a 12 × 12 board with exactly two cycles by ordinary rolls, returning the die to its starting orientation. They agree on the orientation at every cell. The square is as small as possible, and changing six edges for six others is the smallest possible change even on a rectangle. With unrestricted spins the board has 317 cycles.

On a 10 × 10 square all 39,351,741,716 grid cycles that restore the die’s orientation yield different labelings when started at the upper left in the same pose and followed east. Appendix B gives the exhaustive check. Can a rectangle with fewer than 144 cells admit two such cycles?

[The Open Problems Project (TOPP), Problem 68](https://topp.openproblem.net/p68) · [Original CCCG question](https://erikdemaine.org/papers/CCCG2005Open/paper.pdf#page=5) · [Uljaj’s path result](https://github.com/luljaj/rolling-die-np/blob/main/paper/paper.pdf) · [Louisville Problem 15](https://dwest.web.illinois.edu/regs/UL2010.pdf#page=20)

## Build and checks

Run the following in the [source directory](source/). The paper builds with pdfLaTeX alone.

~~~sh
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
python3 source/check_all.py
c++ -std=c++17 -O3 source/returns.cpp -o returns
./returns
g++ -std=c++17 -O3 -fopenmp source/ten.cpp -o ten
g++ -std=c++17 -O3 -fopenmp source/audit.cpp -o audit
export OMP_NUM_THREADS=7 OMP_DYNAMIC=FALSE
./ten 0
./audit 0
./audit 1
./ten 10
./audit 10
~~~

The last two commands check side ten in Theorem 12. Run them in sequence with about 6 GiB available. The arguments 0 and 1 above test the known pair in Figure 2 on restricted input.

The [source notes](source/source/README.md) explain the 22 Python checks, [expected outputs](source/data/) and thirteen editable drawings. Use Python 3.10 or later with assertions enabled. The [small examples](source/source/examples.py), [cycle counts](source/source/cycle_counts.py) and [folded layout checks](source/source/boundary_check.py) can also be run individually. The separate [C++17 computation](source/source/returns.cpp) counts cycles that restore the die’s orientation through side ten. The two labeling searches are [ten.cpp](source/source/ten.cpp) and [audit.cpp](source/source/audit.cpp).

## Provenance

This note was generated with OpenAI ChatGPT through highly interactive, author-directed development and review. AI-assisted checks are not independent peer review or formal verification. The author is responsible for the content of the note.

The [source notes](source/source/README.md#attribution) describe the use of Uljaj’s construction and the changes made here.

[Version history](CHANGELOG.md) · [All research notes](../) · [Contact](mailto:shadfield@usra.edu)
