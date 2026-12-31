# Pouzet’s transversal problem for pairs

Stuart Hadfield

Version 1.1 · 28 December 2026 · Revised 30 December 2026 · [shadfield@usra.edu](mailto:shadfield@usra.edu)

**[Read the PDF](Pouzet_Pairs_Research_Note.pdf)** · [Download PDF](https://github.com/stuartah/research-notes/blob/main/pouzet-pairs/Pouzet_Pairs_Research_Note.pdf?raw=1) · [Download source](https://github.com/stuartah/research-notes/blob/main/pouzet-pairs/Pouzet_Pairs_Research_Note_Source.zip?raw=1) · [Browse source](source/) · [Hexagon 2612.10967v1](https://hexagonmath.org/2612.10967v1) · [Website](https://stuarthadfield.me/research-notes/#pouzet-pairs)

## Overview

We answer Cameron’s 2008 question about how many points suffice to meet every pair of nonzero weight in Pouzet’s problem. The sharp bound is seven for real weights and eight for complex weights.

The note determines the bound over every field. In characteristic zero, the only graph requiring eight vertices is a pair of disjoint five-cliques, up to isolated vertices. The final example shows that pairs and triples can require eleven points. The [follow-up note](../pouzet-pairs-and-q-sets/) proves that eleven always suffice and treats pairs with larger sets.

[Pouzet’s paper](https://www.numdam.org/item/10.1051/ita:2007054.pdf) · [Cameron’s 2008 question](https://webspace.maths.qmul.ac.uk/p.j.cameron/slides/beamer/ineqt.pdf#page=63) · [Archived slides, p. 63](https://web.archive.org/web/20230530021631if_/https://webspace.maths.qmul.ac.uk/p.j.cameron/slides/beamer/ineqt.pdf#page=63) · [Cai’s concurrent preprint](https://hexagonmath.org/2612.10949v1)

## Build and checks

From the [source directory](source/), run the following commands.

```sh
pdflatex main.tex
bibtex main
pdflatex main.tex
pdflatex main.tex
```

The [check instructions](source/source/README.md) describe three optional Python scripts. They check the examples and selected linear equations over finite fields. The proof is analytic. The scripts do not establish the classification.

## Provenance

This note was generated with OpenAI ChatGPT through highly interactive, author-directed development and review. AI-assisted checks are not independent peer review or formal verification.

[Version history](CHANGELOG.md) · [All research notes](../) · [Contact](mailto:shadfield@usra.edu)
