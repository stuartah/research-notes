# On the latent-noise proof of the Unique Games Conjecture

Stuart Hadfield · USRA Research Institute for Advanced Computer Science

Version 1.1 · 15 December 2026 · [shadfield@usra.edu](mailto:shadfield@usra.edu)

This unrefereed, AI-assisted note explains OpenAI’s latent-noise proof. It gives explicit sufficient parameters for detection, derives the label length from direct soundness, and describes how to obtain simple unweighted games and the Max-Cut consequence. See Section 1 for sources and scope.

## Build

Use a standard TeX Live installation with the packages named in `main.tex`. From the note root, run the following commands.

```sh
pdflatex -halt-on-error -interaction=nonstopmode main.tex
bibtex main
pdflatex -halt-on-error -interaction=nonstopmode main.tex
pdflatex -halt-on-error -interaction=nonstopmode main.tex
pdflatex -halt-on-error -interaction=nonstopmode main.tex
```

The output is `main.pdf`. To include the optional source attachment, place an unchanged copy of `UGC-v1.1-Source.zip` alongside `main.tex` before building. No network, shell escape, external figures or Python are required for typesetting.

## Reproduce the checks

Run `python3 source/verify.py` in the original source checkout with Python 3.10 or later, standard library only and assertions enabled. This validates the SHA-256 hashes in `source/source_manifest.json` and runs the current suites in a temporary directory. The manifest excludes itself and build products. A deliberate source edit will therefore trigger a hash mismatch. Individual scripts can be run separately after editing.

The verification script compares JSON values, ignoring interpreter version metadata and allowing a small relative tolerance on floating-point values. The [data guide](../data/README.md) describes each result. Seeded sample sequences can depend on the Python release.

## Provenance

The note was generated with OpenAI ChatGPT through interactive, author-directed review. The first-page disclosure describes the limits of that review. [Source records](upstream_source.json) identify the pinned originals. The [notice](NOTICE.txt) and [upstream license](THIRD_PARTY_LICENSE_OpenAI.txt) are also embedded in the manuscript. [Reuse terms](LICENSE.md) remain unchanged. The original papers are not bundled here.
