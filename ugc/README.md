# On the latent-noise proof of the Unique Games Conjecture

Stuart Hadfield · USRA Research Institute for Advanced Computer Science

Version 1.1 · 15 December 2026 · [shadfield@usra.edu](mailto:shadfield@usra.edu)

This unrefereed, AI-assisted note explains OpenAI’s latent-noise proof. It gives explicit sufficient parameters for detection, derives the label length from direct soundness, and describes how to obtain simple unweighted games and the Max-Cut consequence. See Section 1 for sources and scope.

## Build and verify

Run these commands from the extracted directory.

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
python3 source/verify.py
```

[Build guide](source/README.md) · [Checks](data/README.md) · [Revision history](CHANGELOG.md) · [Attribution](source/NOTICE.txt) · [Licensing](source/LICENSE.md)
