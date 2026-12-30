# A second route for a rolling die

Stuart Hadfield

Version 1.0 · 30 December 2026 · [shadfield@usra.edu](mailto:shadfield@usra.edu)

**[Read the PDF](Rolling_Die_Research_Note.pdf)** · [Download PDF](https://github.com/stuartah/research-notes/blob/main/rolling-die/Rolling_Die_Research_Note.pdf?raw=1) · [Download source](https://github.com/stuartah/research-notes/blob/main/rolling-die/Rolling_Die_Research_Note_Source.zip?raw=1) · [Browse source](source/) · [Website](https://stuarthadfield.me/research-notes/#rolling-die)

## Overview

Roll a die across a labeled board, visiting each cell once with the number on top matching its label. Uljaj recently proved that deciding whether such a path exists on a fully labeled rectangle is NP-complete. If we are given one solution, how hard is it to decide whether there is another?

We prove that the second-solution problem is NP-complete for both paths and cycles, even on square boards. Counting solutions is #P-complete. The construction preserves solutions one for one under every rule for spins between rolls. One 400 × 400 board has exactly 2⁸⁰ solutions, all with the same die orientation at every cell and the same turn counts in each row and column.

![Two paths on identical 6 × 6 boards start at the upper left and finish in row 4, column 3. Each path has three orange edges absent from the other.](figures/rolling-die.svg)

*Two paths on the same 6 × 6 board disprove a 2010 uniqueness conjecture. Orange marks the edges that differ. Both paths make 17 turns, with identical counts in every row and column.*

[TOPP 68](https://topp.openproblem.net/p68) · [Uljaj’s path result](https://github.com/luljaj/rolling-die-np/blob/main/paper/paper.pdf) · [Louisville Problem 15](https://dwest.web.illinois.edu/regs/UL2010.pdf#page=20)

## Build and checks

Run these commands in the [source directory](source/).

~~~sh
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
~~~

The bibliography is in main.tex. The [check instructions](source/source/README.md) cover the 13 Python programs, their [expected outputs](source/data/) and regeneration of the ten vector drawings. The checks include both 6 × 6 paths and the counts on the two 400 × 400 boards. The proofs for arbitrary sizes are in the paper.

## Provenance

This note was generated with OpenAI ChatGPT through highly interactive, author-directed development and review. AI-assisted checks are not independent peer review or formal verification.

The [source notes](source/source/README.md#attribution) describe the use of Uljaj’s construction and the changes made here.

[Version history](CHANGELOG.md) · [All research notes](../) · [Contact](mailto:shadfield@usra.edu)
