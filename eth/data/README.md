# Verification records

- `newton.json` checks 48 grouped examples with signed integer inputs and 5,250 binomial identities.
- `orbits.json` checks the cubes, principal ranks and group submatrices by exact arithmetic.
- `cluster.json` checks placements including conditional expectations, discarded cells, high degrees and repeated variables.
- `locality.json` checks two incidence configurations and finite inequalities for the joint count.
- `rates.json` records high-precision values of the exponent expressions and finite walk-tail checks.
- `check_recovery_results.json` covers multilinear and higher-power monomials, assignment-dependent families, exact Hermite recovery and the count-to-residue interface on small formulas.
- `grouped_recovery_results.json` compares 180 modular jets and 36 reconstructions against direct rational summation.
- `refinements.json` covers bounded-occurrence placements, restricted basis supports, signed recovery weights, numerical rates and a small worked spectral system. The system tests algebra outside the asymptotic tail regime.
- `sparse.json` covers 240 sparse placements, including 173 with heavy variables, and every pair of shared linear queries for the binary two-variable, degree-one example. All 11,089 transcripts balance the target bit.

The baseline rates use floating point. The refined estimates use 55-digit decimal arithmetic. The combinatorial and modular comparisons use exact arithmetic. The checks do not run a SAT solver at the asymptotic threshold.

These tests check finite instances. The general statements rest on the proofs in the manuscript. Run `python3 source/verify.py` from the note root to reproduce the current suites.

- intervals.json records exact face restrictions, a signed joint interpolation and Hermite example, residue counts and the two new exponent bounds.
- actual.json records exact checks of principal restrictions after substitution with two groups and a common set of exposed bits.
- rotation.json tests principal minors with rotating exposed variables and compares two mask optimizations.
- attain.json tests positive cut eigenvalues, degrees, occupied restrictions and joint function space dimensions over the rationals.
