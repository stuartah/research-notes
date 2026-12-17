# Building the Direct MaxCut research note

Version 1.1 · 17 December 2026 · Stuart Hadfield

The complete text is editable in main.tex and source/components. The bibliography is bib.bib. The sole graphical input is the vector tree diagram in fig. No manuscript PDF, recovery archive, shell escape or network access is needed to compile.

## Build

Run these commands in the folder containing main.tex using a standard TeX Live installation with Latin Modern, microtype, AMS, mathtools, booktabs, capt-of, geometry, hyperref, fancyhdr and embedfile.

    pdflatex -interaction=nonstopmode -halt-on-error main.tex
    bibtex main
    pdflatex -interaction=nonstopmode -halt-on-error main.tex
    pdflatex -interaction=nonstopmode -halt-on-error main.tex

Alternatively run `latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex`. In a hosted LaTeX editor select main.tex and pdfLaTeX. The resulting main.pdf should have 21 references. Pagination may vary with the TeX installation. Embedded files preserve the attribution and Apache license. The PDF and source download use stable, version-free filenames. Earlier links still work.

## Checks

Run `python3 -B source/checks/check.py` from the same folder, with Python 3.10 or later and assertions enabled. Only the standard library is needed. The captured output is in data/checks.txt. To regenerate the optional figure run `python3 source/generate_tree_figure.py` with Matplotlib installed. The diagram is already included.

- Sections 5–6 and Appendix A. The row checks enumerate the binary depth-two example. The hashing checks average over the sign and shift seeds for 160 fixed vector arrays, including pairs that share a sum.
- Section 8. Synthetic examples check compatible lifts, conditional maximization and clean-coordinate abort probabilities. The separate tree_decoder.py check computes Fourier masses directly from one gate with two child pairs. It enumerates all row tuples and gate tables for three odd cuts and two parallel edges, checking smoothing and the restriction bound with an empty context. It does not test the full repeated game.
- Appendix B. The folding test counts related pairs. The nested-space example checks the joint total variation and a transfer function. Exact subspace ratios test the lower bound for a range of dimensions.
- Appendix C. Small instances test conditional-expectation choices and the Walsh bound on crossing rectangles.
- Appendix D. All ternary-valued functions on two bits test the shared-correlation formula for one mixture.

These are error checks on finite cases. They do not establish the general results or independently verify the cited inputs. The version 1.1 checks were rebuilt using earlier scripts and new tests. Output from historical versions is excluded.

## Attribution

The manuscript names the established inputs and credits OpenAI for the direct proof and tree construction. The first-page disclosure describes AI assistance. See NOTICE.txt, LICENSE.md, THIRD_PARTY_LICENSE_OpenAI.txt and upstream_source.json in this directory.
