# On the latent-noise proof of the Unique Games Conjecture

Stuart Hadfield

Version 1.1 · 21 December 2026 · [shadfield@usra.edu](mailto:shadfield@usra.edu)

**[Read the PDF](https://github.com/stuartah/research-notes/blob/main/ugc/UGC_Research_Note.pdf)** · [Download PDF](https://github.com/stuartah/research-notes/blob/main/ugc/UGC_Research_Note.pdf?raw=1) · [Download source](https://github.com/stuartah/research-notes/blob/main/ugc/UGC_Research_Note_Source.zip?raw=1) · [Hexagon 2612.05593v1](https://hexagonmath.org/2612.05593v1)

## Overview

How hard is it to distinguish a game in which almost all constraints can be satisfied from one in which only a tiny fraction can be satisfied? This note follows OpenAI’s proof of the Unique Games Conjecture from its latent-noise test to the final game. The central question is how reliably linear observations detect noise hidden in the construction.

## What this note adds

- **Noise detection.** We show how many independent parity checks suffice to detect the noise with probability arbitrarily close to one. A counting argument over planes explains why a change propagating up the construction remains uniformly distributed over nonzero differences.
- **Decoding and label length.** We simplify the decoding argument by tracking what each endpoint can infer from its own message. For completeness $1-\varepsilon$ and soundness $\delta$, the construction uses $O(\varepsilon^{-6}\log^2(1/\delta))$ bits per label. This avoids repeating the final game, though the underlying parity questions still use parallel repetition.
- **From games to MaxCut.** The note constructs simple, unweighted bipartite games and derives the MaxCut hardness consequence. The [companion note](../direct-maxcut/) covers a separate proof that bypasses Unique Games.

Appendix E compares the analysis with the original proof and version 1.0. This unrefereed, AI-assisted note builds on Elboim’s decoding argument and the threshold analysis in Remark R17. The formal verification of the original reduction does not cover these variants.

Original exposition and manuscript source are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Adapted OpenAI material remains under Apache 2.0. See the [licensing details](source/LICENSE.md).

## Original work

- [OpenAI, The Unique Games Theorem](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/The-Unique-Games-Theorem-September-23-2026/paper.pdf)

## Related reading

- [Moshkovitz’s exposition](https://eccc.weizmann.ac.il/report/2026/353/)
- [Elboim’s short proof](https://github.com/lgboim/unique-games-short-proof/blob/5804efc42d4a4921baf221bd55730223b6af4ad1/papers/ugc_short_proof.pdf)
- [acprk’s Remark R17 on the detection threshold](https://github.com/acprk/openai-math-remarks/tree/5d85bdd9e13f4ba837e72f295f78a9300c9e835b/remarks/R17-latent-gadget-threshold)
- [Community revision and formal verification record](https://mathcommunity.github.io/oai-math-revised/papers/The-Unique-Games-Theorem-September-23-2026/)

## Build and verify

Run both commands in this folder or in the extracted source directory.

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
python3 source/verify.py
```

[Build guide](source/README.md) · [Checks](data/README.md) · [Revision history](CHANGELOG.md) · [Attribution](source/NOTICE.txt) · [Licensing](source/LICENSE.md)

[All research notes](https://github.com/stuartah/research-notes) · [Website](https://stuarthadfield.me/research-notes/)
