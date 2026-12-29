# On the spectral refutation of the Exponential Time Hypothesis

Stuart Hadfield

Version 1.1 · 21 December 2026 · [shadfield@usra.edu](mailto:shadfield@usra.edu)

**[Read the PDF](https://github.com/stuartah/research-notes/blob/main/eth/ETH_Research_Note.pdf)** · [Download PDF](https://github.com/stuartah/research-notes/blob/main/eth/ETH_Research_Note.pdf?raw=1) · [Download source](https://github.com/stuartah/research-notes/blob/main/eth/ETH_Research_Note_Source.zip?raw=1) · [Hexagon 2612.06182v1](https://hexagonmath.org/2612.06182v1)

## Overview

The spectral approach to counting satisfying assignments splits variables into groups. How much information must those groups exchange? This note studies how to reduce the number of polynomial evaluations, the information sent to each group and the number of variable occurrences that enter the calculation.

## What this note adds

- **Interpolation.** Joint total degree limits the evaluations needed to recover integer measurements, even with negative values and composite moduli.
- **Local information.** Counting only what a target group lacks gives simultaneous factor-two bounds on full-array ranks in the swap-orbit model.
- **Clause placement.** A spanning forest guides the placement of variables and clauses. Handling high-degree and overflow bits separately gives deterministic bounds on group sizes and array loads.

For the padded intervals and cuts in Section 5 and Appendices C and D, the note gives a matching lower bound on interpolation cost in a restricted model of shared linear queries over the rationals. The structure of SAT clause products may permit faster recovery.

OpenAI’s Appendix D gives a stronger asymptotic result at fixed density. Section 1 discusses Kominers’s two-group splitting, Subbarao’s one-subset identity and grouped implementation, and Ding’s reconstruction and iterator bounds.

## Original work

- [OpenAI, The Exponential Time Hypothesis is False](https://github.com/openai/math/tree/42907c9e999cc00d6abe7a50bfc1023250edd1b9/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026)
- [Shiva Kintali, A simplified proof of ETH is false](https://shivakintali.github.io/papers/ETH.pdf)

## Related reading

- [Anthropic’s separate proof](https://github.com/anthropics/formal-math/tree/main/eth)
- [O’Donnell’s October 30 exposition](https://www.cs.cmu.edu/~odonnell/some_eth_false_exposition.pdf)
- [Mazor–Pass’s elementary proof](https://eccc.weizmann.ac.il/report/2026/347/)
- [Dias–Lima on constants and crossover sizes](https://arxiv.org/abs/2611.00517)

Original exposition and manuscript source are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Adapted OpenAI material remains under Apache 2.0. See the [licensing details](source/LICENSE.md).

## Build and verify

Run both commands in this folder.

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
python3 source/verify.py
```

The output is main.pdf. The finite checks run separately. This is an unrefereed, AI-assisted revision. The established results are attributed in the manuscript. Priority for the variants has not been established.

[Build and review guide](source/README.md) · [Test records](data/README.md) · [Revision history](CHANGELOG.md) · [Attribution](source/NOTICE.txt) · [Licensing](source/LICENSE.md)

[All research notes](https://github.com/stuartah/research-notes) · [Website](https://stuarthadfield.me/research-notes/)
