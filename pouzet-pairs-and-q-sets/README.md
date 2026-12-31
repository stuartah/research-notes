# Pouzet’s transversal problem for pairs and *q*-sets

Stuart Hadfield

Version 1.1 · 30 December 2026 · [shadfield@usra.edu](mailto:shadfield@usra.edu)

**[Read the PDF](Pouzet_Pairs_and_q_Sets.pdf)** · [Download PDF](https://github.com/stuartah/research-notes/blob/main/pouzet-pairs-and-q-sets/Pouzet_Pairs_and_q_Sets.pdf?raw=1) · [Download source](https://github.com/stuartah/research-notes/blob/main/pouzet-pairs-and-q-sets/Pouzet_Pairs_and_q_Sets_Source.zip?raw=1) · [Browse source](source/) · [Website](https://stuarthadfield.me/research-notes/#pouzet-pairs-and-q-sets)

## Overview

The [note on pairs](../pouzet-pairs/) gives an example in which eleven points are needed to meet every pair and triple of nonzero weight. We show that eleven always suffice. For pairs and four-element subsets the sharp bound is sixteen. Both bounds hold over every field of characteristic zero and are attained over the complex numbers. For five-element subsets the sharp uniform bound lies between nineteen and twenty-one.

For $q\ge 3$ we improve [Cai’s upper bound](https://hexagonmath.org/2612.10949v1) from $6q+1$ to $\lfloor(24q-9)/5\rfloor$. We also prove a sharp bound of $3q+1$ when the graph of the pairs has a matching as large as a minimum vertex cover, and classify equality.

## Build and checks

From the [source directory](source/), run the following commands.

~~~sh
pdflatex main.tex
bibtex main
pdflatex main.tex
pdflatex main.tex
~~~

The [build and check instructions](source/source/README.md) cover figure regeneration and twelve optional checks. With Python 3.10 or later and SymPy installed, run the following from the same directory.

~~~sh
python3 source/verify.py
~~~

The [reference outputs](source/data/) include the finite search at cost three. The proofs are independent of these computations.

## Provenance

This paper was generated with OpenAI ChatGPT through highly interactive, author-directed development and review. AI-assisted checks are not independent peer review or formal verification.

[Version history](CHANGELOG.md) · [All research notes](../) · [Contact](mailto:shadfield@usra.edu)
