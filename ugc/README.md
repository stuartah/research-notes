# On the latent-noise proof of the Unique Games Conjecture

Stuart Hadfield · USRA Research Institute for Advanced Computer Science

Version 1.0 · 10 December 2026 · [stuart.hadfield@columbia.edu](mailto:stuart.hadfield@columbia.edu)

**[Read the PDF](https://github.com/stuartah/research-notes/blob/main/ugc/UGC_Research_Note_v1.pdf)** · [Download PDF](https://github.com/stuartah/research-notes/blob/main/ugc/UGC_Research_Note_v1.pdf?raw=1) · [Download source](https://github.com/stuartah/research-notes/blob/main/ugc/UGC_Research_Note_v1_Source.zip?raw=1)

## Overview

OpenAI’s proof resolves the Unique Games Conjecture (UGC), a longstanding major open problem about the limits of approximation algorithms. Through earlier reductions, it also implies the optimal Max-Cut hardness result described above. This note explains their proof using specially chosen noise and offers small simplifications and clarifications.

## What this note adds

Builds on Elboim’s earlier simplification, strengthens its estimate, and gives explicit numerical thresholds. It also makes clear what information each part of the proof may use. These are modest refinements of OpenAI’s original proof.

## Original work

- [OpenAI, The Unique Games Theorem](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/The-Unique-Games-Theorem-September-23-2026/paper.pdf)

The PDF gives the precise comparisons, references and proof status.

## Build and checks

From this note's folder, or the unpacked source archive, run:

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
```

[Build instructions and checking scripts](source/README.md) · [Revision history](CHANGELOG.md)

## Related reading

- [Elboim’s earlier short proof](https://doi.org/10.5281/zenodo.23265572)
- [Moshkovitz’s conceptual exposition](https://eccc.weizmann.ac.il/report/2026/353/)
- [Claude’s account prepared for Lance Fortnow](https://github.com/fortnow/AI-Papers)

[All research notes](https://github.com/stuartah/research-notes) · [Website](https://stuarthadfield.me/research-notes/)

Attribution and upstream notices are included in the PDF and [source](source/NOTICE.txt). See the [licensing information](source/LICENSE.md).
