# On the proof of optimal hardness of approximation for MaxCut

Stuart Hadfield · USRA Research Institute for Advanced Computer Science

Version 1.0 · 10 December 2026 · [stuart.hadfield@columbia.edu](mailto:stuart.hadfield@columbia.edu)

**[Read the PDF](https://github.com/stuartah/research-notes/blob/main/direct-maxcut/Direct_MaxCut_Research_Note_v1.pdf)** · [Download PDF](https://github.com/stuartah/research-notes/blob/main/direct-maxcut/Direct_MaxCut_Research_Note_v1.pdf?raw=1) · [Download source](https://github.com/stuartah/research-notes/blob/main/direct-maxcut/Direct_MaxCut_Research_Note_v1_Source.zip?raw=1)

## Overview

OpenAI’s direct proof settles how well MaxCut can be efficiently approximated. Improving on the Goemans–Williamson algorithm’s worst-case guarantee of about 87.86% of the optimum is NP-hard. The proof is independent of the Unique Games Conjecture (UGC). This note explains the argument and simplifies a key step.

## What this note adds

Shortens the argument that recovers useful information from a very good cut. It spells out what information each part of the proof can use, making the reasoning easier to follow and check. The main result and construction are due to OpenAI.

## Original work

- [OpenAI, A Direct Proof of Optimal Max-Cut Hardness](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/A-Direct-Proof-of-Optimal-Max-Cut-Hardness-September-23-2026/paper.pdf)

The PDF gives the precise comparisons, references and proof status.

## Build and checks

From this note's folder, or the unpacked source archive, run:

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
```

[Build instructions and checking scripts](source/README.md) · [Revision history](CHANGELOG.md)

## Related reading

- [Latent Seminar’s short overview](https://lowrank.github.io/latent-seminar/OpenAI-Math/102-unique-games-approximation)
- [Current community revision](https://mathcommunity.github.io/oai-math-revised/papers/A-Direct-Proof-of-Optimal-Max-Cut-Hardness-September-23-2026/)

[All research notes](https://github.com/stuartah/research-notes) · [Website](https://stuarthadfield.me/research-notes/)

Attribution and upstream notices are included in the PDF and [source](source/NOTICE.txt). See the [licensing information](source/LICENSE.md).
