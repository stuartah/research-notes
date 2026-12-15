# On the spectral refutation of the Exponential Time Hypothesis

Stuart Hadfield · USRA Research Institute for Advanced Computer Science

Version 1.1 · 15 December 2026 · [shadfield@usra.edu](mailto:shadfield@usra.edu)

The spectral method for exact counting separates variables into groups. This note studies what information those groups need to exchange. It combines polynomial interpolation, local linear measurements and a placement of clauses that reduces the number of occurrences entering the deformation.

## Highlights of version 1.1

- Recover integer measurements by joint total degree, including negative values and composite moduli. Count a simplex of evaluations.
- Charge only information missing from a target group. Prove simultaneous factor-two bounds for full-array ranks within the swap-orbit model.
- Place variables and clauses by a spanning forest. Separate high-degree and overflow bits, with a deterministic bound on both group sizes and array loads.
- Prove a matching worst-case estimate even for formula-dependent placements, including the joint sum on active variables. State exactly which full-rank and occurrence charges remain.
- Compare fixed-budget rates and distinguish the sharper uniform result in OpenAI’s Appendix D. Identify overlapping results and announcements. Add tests for recovery, rank, placement, enumeration and tails.

Section 5 and Appendices C and D give the interval construction, its finite bounds and the matching order of the full-array estimate. The earlier two-term calculation is confined to fixed orbit residuals. The same order holds for the post-substitution enumeration charge with a common set of separate bits, even with unrestricted shared linear forms. For the padded interval construction, a dimension lower bound on the attainable image now allows the exposed variables to vary by node. For arbitrary polynomial rows, a gap remains. Counting algorithms may avoid these charges. OpenAI’s Appendix D is asymptotically stronger at fixed density. Kominers already gives the two-group splitting. Subbarao already gives the one-subset identity and its grouped implementation. See Section 1 for the comparison with Ding’s reconstruction and iterator bounds.

## Original work

- [OpenAI, The Exponential Time Hypothesis is False](https://github.com/openai/math/tree/42907c9e999cc00d6abe7a50bfc1023250edd1b9/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026)
- [Shiva Kintali, A simplified proof of ETH is false](https://shivakintali.github.io/papers/ETH.pdf)

## Related reading

- [Anthropic’s separate proof](https://github.com/anthropics/formal-math/tree/main/eth)
- [O’Donnell’s October 30 exposition](https://www.cs.cmu.edu/~odonnell/some_eth_false_exposition.pdf)
- [Mazor–Pass’s elementary proof](https://eccc.weizmann.ac.il/report/2026/347/)
- [Dias–Lima on constants and crossover sizes](https://arxiv.org/abs/2611.00517)

## Build and verify

Run both commands in this folder.

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
python3 source/verify.py
```

The output is main.pdf. Place an unchanged ETH-v1.1-Source.zip next to main.tex to embed the optional source archive. The finite checks run separately. This is an unrefereed, AI-assisted revision. The established results are attributed in the manuscript. Priority for the variants has not been established.

[Build and review guide](source/README.md) · [Test records](data/README.md) · [Revision history](CHANGELOG.md) · [Attribution](source/NOTICE.txt) · [Licensing](source/LICENSE.md)
