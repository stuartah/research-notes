# On the proof of optimal hardness of approximation for MaxCut

Stuart Hadfield

Version 1.1 · 17 December 2026 · [shadfield@usra.edu](mailto:shadfield@usra.edu)

**[Read the PDF](https://github.com/stuartah/research-notes/blob/main/direct-maxcut/Direct_MaxCut_Research_Note.pdf)** · [Download PDF](https://github.com/stuartah/research-notes/blob/main/direct-maxcut/Direct_MaxCut_Research_Note.pdf?raw=1) · [Download source](https://github.com/stuartah/research-notes/blob/main/direct-maxcut/Direct_MaxCut_Research_Note_Source.zip?raw=1) · [Hexagon 2612.03595v1](https://hexagonmath.org/2612.03595v1)

## Overview

The Goemans–Williamson algorithm achieves an expected approximation ratio of about 0.87857. OpenAI’s direct proof of matching hardness uses an affine 2-to-1 game and is independent of its [proof of the Unique Games Conjecture](../ugc/). This unrefereed note explains the reduction and its assumptions.

## What this note adds

Centering the cross terms simplifies the hashing estimate. A decoder that maximizes conditional Fourier mass on the right retains a success bound linear in the extraction score. The note also gives a Walsh construction for removing weights, derives the Min-UnCut consequence and applies the direct reduction to the O’Donnell–Wu approximation curve. Appendix E compares the bounds with the original proof and version 1.0.

## Original work

- [OpenAI, A Direct Proof of Optimal Max-Cut Hardness](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/A-Direct-Proof-of-Optimal-Max-Cut-Hardness-September-23-2026/paper.pdf)

The PDF gives the precise comparisons, references and proof status.

## Related reading

- [Latent Seminar’s short overview](https://lowrank.github.io/latent-seminar/OpenAI-Math/102-unique-games-approximation)
- [Current community revision](https://mathcommunity.github.io/oai-math-revised/papers/A-Direct-Proof-of-Optimal-Max-Cut-Hardness-September-23-2026/)

## Build and verify

From this note's folder, or the unpacked source archive, run:

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
```

[Build instructions and checking scripts](source/README.md) · [Revision history](CHANGELOG.md)

[All research notes](https://github.com/stuartah/research-notes) · [Website](https://stuarthadfield.me/research-notes/)

Original contributions to the manuscript are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). OpenAI material retains its Apache 2.0 terms. Attribution and upstream notices are included in the PDF and [source](source/NOTICE.txt). See the [licensing information](source/LICENSE.md).
