# Revision history

## 1.1 — 17 December 2026

- Integrated seven explanatory notes into the main text and proofs, removed their short rules and restored full body type. The source archive now includes the Hexagon citation.
- Revised the abstract, clarified the Fourier–Walsh terminology and updated the website and source links. Simplified the heading of Appendix E. The mathematical statements and proofs are unchanged.
- Licensed original contributions to the note under CC BY 4.0. OpenAI material retains its Apache 2.0 terms. The grant excludes third-party material and scripts.
- [15 December snapshot](https://github.com/stuartah/research-notes/tree/911fa3dbf8ecf16cfd6b24d600aa5131ef5c4a0f/direct-maxcut)

## 1.1 — 15 December 2026

- Replaced the truncation argument with centered hashing and separated the influence-to-score lemma.
- Changed the right endpoint to maximize average conditional mass. The left endpoint samples at a clean coordinate.
- Expanded the affine-game derivation, including joint covering for nested subspaces, and replaced the weight-removal construction with Walsh characters.
- Added the randomized and quantum implications, Min-UnCut corollary, full approximation curve and comparison table.
- Added a notation table, proof guide and local explanations. Clarified how all Walsh characters enter the cut bound.
- Restored the complete editable manuscript from the earlier source and typeset drafts. Refreshed the finite checks, figure instructions, bibliography and attribution.

### Clarifications — 15 December 2026

- Added an exact one-gate decoder check. The current contact is [shadfield@usra.edu](mailto:shadfield@usra.edu).
- Distinguished manuscript and release dates, added the source locator for Table 2 and linked [version 1.0](https://github.com/stuartah/research-notes/tree/f342248c79890a13af80679d3ae80cac5eceeb04/direct-maxcut) and the [finite checks](source/checks/).
- Restored the attribution to OpenAI’s tree at the start of “Two simplifications” and explained the hashing table size and the scope of the sharpness example in Section 1.
- Made the influence threshold explicit and clarified the odd-part reduction in Appendix A.
- Distinguished local parameters and fixed the 3Lin error before taking disjoint copies in Appendix B.

## 1.0 — 10 December 2026

Initial living draft. Later substantive revisions may advance the version;
small edits are recorded by date.

### GitHub landing page and repository migration (10 December 2026)

- Added a note landing page with the PDF, overview, source and build links.
- Moved the maintained source to https://github.com/stuartah/research-notes/tree/main/direct-maxcut. Earlier revisions remain in the website repository history.
- The PDF and mathematical source are unchanged. Version 1.0 retained.

### Contact information update (10 December 2026)

- Added a clickable contact address to version 1.0.

### Disclosure wording update (10 December 2026)

- Removed the assistant nickname from the disclosure, retaining the OpenAI ChatGPT attribution and the remainder of the footnote.
- Cited the OpenAI proof in the abstract, ordered numerical references by first appearance, moved the dated status paragraph to the end of the Overview, and edited the prose for a more direct style with less compressed punctuation.
- Standardized author-written text to “MaxCut”; published source titles retain their original spelling.
- Changed the first-page footnote to start “This note was generated with OpenAI ChatGPT …” and removed the planned-manual-assessment sentence fragment. The limitation on AI-assisted checks remains. Version 1.0 retained.
- Retitled the note “On the proof of optimal hardness of approximation for Max-Cut” to make its topic explicit.

### Preparation changes

- Added current complementary expositions and related work, with the note's scope made explicit.
- Retained upstream notices without granting an additional license for original material.

- Topic-focused title and an Overview explaining context, significance and the proof idea.
- Concise first-page disclosure of extensive interactive AI generation and planned manual assessment.
- Explicitly modest contributions and original-source attribution; USRA affiliation, no funding acknowledgment.
- Complete technical argument and source package retained.
- Retained the tree-traversal figure and its generator.

### Source-based review corrections (before posting; version 1.0 retained)

- Corrected the Majority Is Stablest degree cutoff from log(1/eta)/log(4) to log(1/eta)/log(2).
- Removed gauge-quotient comparisons and identified 2^(s+1) as a refinement of the source restriction factor 2^(2s).
- Checked Appendix B locators against the specified versions and distinguished the published outer-game bounds.
- Added concise upstream-status wording, visible attribution, and embedded copies of the upstream license and source notice.
- Named the author's AI assistant Abaqus in the existing first-page disclosure; retained USRA affiliation and no funding acknowledgment.
