# On the spectral refutation of the Exponential Time Hypothesis

Stuart Hadfield · USRA Research Institute for Advanced Computer Science

Version 1.0 · 10 December 2026 · [stuart.hadfield@columbia.edu](mailto:stuart.hadfield@columbia.edu)

**[Read the PDF](https://github.com/stuartah/research-notes/blob/main/eth/ETH_Research_Note_v1.pdf)** · [Download PDF](https://github.com/stuartah/research-notes/blob/main/eth/ETH_Research_Note_v1.pdf?raw=1) · [Download source](https://github.com/stuartah/research-notes/blob/main/eth/ETH_Research_Note_v1_Source.zip?raw=1)

## Overview

A focused companion to OpenAI and Kintali’s spectral argument for the claimed ETH refutation. It explains how calculations on small groups of variables combine to count solutions exactly, alongside other recently published proof routes.

## What this note adds

Combines two layers of calculation into one and explains how to keep the arithmetic exact. It makes the proof easier to check and the amount of work easier to account for. The overall speed guarantee is unchanged.

## Original work

- [OpenAI, The Exponential Time Hypothesis is False](https://github.com/openai/math/tree/42907c9e999cc00d6abe7a50bfc1023250edd1b9/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026)
- [Shiva Kintali, A simplified proof of ETH is false](https://shivakintali.github.io/papers/ETH.pdf)

The PDF gives the precise comparisons, references and proof status.

## Build and checks

From this note's folder, or the unpacked source archive, run:

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
```

[Build instructions and checking scripts](source/README.md) · [Revision history](CHANGELOG.md)

## Related reading

- [Anthropic’s separate proof](https://github.com/anthropics/formal-math/tree/main/eth)
- [O’Donnell’s AI-generated exposition](https://hexagonmath.org/2610.00572v1)
- [Mazor–Pass’s elementary proof](https://eccc.weizmann.ac.il/report/2026/347/)
- [Dias–Lima on constants and crossover sizes](https://arxiv.org/abs/2611.00517)

[All research notes](https://github.com/stuartah/research-notes) · [Website](https://stuarthadfield.me/research-notes/)

Attribution and upstream notices are included in the PDF and [source](source/NOTICE.txt). See the [licensing information](source/LICENSE.md).
