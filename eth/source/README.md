# On the spectral refutation of the Exponential Time Hypothesis

Stuart Hadfield · USRA Research Institute for Advanced Computer Science

Version 1.1 · 15 December 2026 · [shadfield@usra.edu](mailto:shadfield@usra.edu)

Section 2 defines the shared-query model. Section 3 recovers both Boolean and integer coordinates. Section 5 compares the rates. Appendix A supplies the original spectral framework and Appendix B optimizes its range estimate. Appendices C and D analyze the rank and placement estimates. Appendix E inventories the checks.

Section 5 and Appendices C and D give the interval construction, its finite bounds and the matching order of the full-array estimate. The earlier two-term calculation is confined to fixed orbit residuals. The same order holds for the post-substitution enumeration charge with a common set of separate bits, even with unrestricted shared linear forms. For the padded interval construction, a dimension lower bound on the attainable image now allows the exposed variables to vary by node. For arbitrary polynomial rows, a gap remains. Counting algorithms may avoid these charges. OpenAI’s Appendix D is asymptotically stronger at fixed density. Kominers already gives the two-group splitting. Subbarao already gives the one-subset identity and its grouped implementation. See Section 1 for the comparison with Ding’s reconstruction and iterator bounds.

## Build

Use a standard TeX Live installation with the packages named in `main.tex`. From the note root, run the following commands.

```sh
pdflatex -halt-on-error -interaction=nonstopmode main.tex
bibtex main
pdflatex -halt-on-error -interaction=nonstopmode main.tex
pdflatex -halt-on-error -interaction=nonstopmode main.tex
pdflatex -halt-on-error -interaction=nonstopmode main.tex
```

The output is main.pdf. Place an unchanged ETH-v1.1-Source.zip next to main.tex to embed the optional source archive. No network, shell escape, external figures or Python are required for typesetting.

## Reproduce the checks

Run `python3 source/verify.py` in the original source checkout with Python 3.10 or later, standard library only and assertions enabled. This validates the SHA-256 hashes in `source/source_manifest.json` and runs the current suites in a temporary directory. The manifest excludes itself and build products. A deliberate source edit will therefore trigger a hash mismatch. Individual scripts can be run separately after editing.

The verification script compares JSON values, ignoring interpreter version metadata and allowing a small relative tolerance on floating-point values. The [data guide](../data/README.md) describes each result. Seeded sample sequences can depend on the Python release.

## Provenance

The note was generated with OpenAI ChatGPT through interactive, author-directed review. The first-page disclosure describes the limits of that review. [Source records](upstream_source.json) identify the pinned originals. The [notice](NOTICE.txt) and [upstream license](THIRD_PARTY_LICENSE_OpenAI.txt) are also embedded in the manuscript. [Reuse terms](LICENSE.md) remain unchanged. The original papers are not bundled here.
