# Manuscript revision history

## 2 December 2026 — verified citation delivery

The author reported a PDF that appeared to retain only 27 references. The uploaded copy was unavailable for inspection. Auditing the existing artifacts established that the earlier 19-page, 27-reference edition and the expanded 22-page, 70-reference edition used identical output basenames. This identifies delivery ambiguity without establishing which copy the author opened.

The current manuscript already contains 70 unique actual in-text citations, matching all 70 BibTeX records, auxiliary citation keys, rendered bibliography items and resolved numeric labels. The bibliography prints [1]–[70] on pages 19–22. No additional citation, forced `nocite` entry or scientific text change was needed.

The new delivery names include `70refs_verified`. The source ZIP now contains the exact verified review PDF, a 70-row citation map and a machine-readable citation receipt. The build checks the citation chain after the final LaTeX pass, and packaging requires a current successful receipt. A controlled 27-item bibliography mismatch was correctly rejected. All manuscript typesetting inputs and scientific results are unchanged from reference-expansion commit `ffa89a0f6ff8ceb57f6a9f93bc6111c4548e1948`.

## 2 December 2026 — reference expansion to 70

The author requested at least 60 references. The bibliography now contains 70 actually cited entries: the original 27 plus 43 verified published additions. Coverage adds 15 GRN-method and representation papers, 15 biological-evidence and validation sources, and 13 evaluation/uncertainty/attribution papers. All 64 DOIs are printed; publisher URLs identify entries without DOIs. No preprint was added and no unused entry was forced into the bibliography.

Related Work now distinguishes expression and temporal inference, multimodal integration, biological evidence resolution, perturbation and enhancer endpoints, source attribution, and evaluation design. Methods gains the foundational bootstrap citation; Discussion gains references for equivalence, precision-recall interpretation and assay qualification. The new reference audit records complete metadata, source URLs, caveats and citation locations.

The manuscript compiles to 22 pages. The abstract, all 11 tables, 4 figures, 17 equations, results section and numerical estimates are preserved. No model fitting or outcome evaluation was performed, and the 133 reserved K562 test cells remain unevaluated. Author declarations remain as recorded in AUTHOR_REVIEW.md.

Previous authored IEEE commit: `a5c6e14c93de47504cf4f939cad5139524ca7f79`. Its PDF SHA256 was `f73b0ccbf98dfec13e37219676aca0c591433d41e4fb3809e54aabe8fe1aface`.


## 2 December 2026 — completed scientific draft

This revision completes the authored IEEE draft from the existing evidence. It preserves the scientific scope and all reported numerical results.

### Changes

1. Restored the five supplied authors, their established affiliation mapping and the corresponding author address. Added the author names to the PDF metadata.
2. Made the abstract's source-feature-only comparator, normalized mean-squared-error scale, 95% interval and unused 133-cell K562 test partition explicit. The abstract is 247 words.
3. Clarified that biological regulatory accuracy was distinguished from the evaluated endpoints but was not measured on real data.
4. Completed the motif-scoring description: probability-row renormalization, the `1e-6` floor, base-2 log odds, per-profile theoretical min/max scaling, and BACH2's maximum across two profiles for each observed/null sequence. Added the literal seed-protocol identifier.
5. Stated the gene-exclusion patterns and tie rule, and documented retention of RPLP1/RPLP2. Disclosed the mouse-derived RUNX1/SOX6 profiles and the recorded in-vitro sources of CUX1/HMBOX1/ATF6.
6. Distinguished the scientific snapshot from the later complete saved-data assembly. Added a commit-specific repository link and included all 32 saved-results files in the distributed source package, with a checksum manifest.
7. Added a factual public-data statement and an acknowledgment identifying the actual scope of ChatGPT assistance. Unverified funding, conflicts, individual roles, ethics determinations and co-author approval were not inferred.
8. Corrected minor prose issues and updated build/package instructions, provenance, validation and the ten-track status report.

No model was refitted, confidence interval recalculated, new biological outcome retrieved or reserved K562 test cell evaluated. The original figure PDFs, bibliography and numerical table contents remain preserved. The added motif formula brings the displayed-equation count to 17; the paper retains 4 figures, 11 tables, 2 numbered algorithm descriptions and 27 references.

The revision starts from IEEE manuscript commit `1101a7b8ed1aabd6385e26e8e902ef212a4820f2` (draft PR #54). The scientific evidence snapshot remains `4328d45ec196a1dc05d46a6e36dc8480810597cb`; the complete manuscript-data assembly remains `f03eb30bfb4c3efcbf9651613394f87624a9fb77`.

## 1 December 2026 — first IEEE journal edition

The completed review paper was converted to an unmodified IEEEtran 1.8b journal layout and expanded to 19 pages with formal methods and saved-result tables. It contained 4 figures, 11 tables, 2 algorithm descriptions, 16 displayed equations and 27 references. The author block was empty. The numerical checks and full visual review passed.

The reviewed PDF SHA256 was `a572b4fc56d081aab735a64f6ec23d5a9162ca813aa0824039e5aa80c1100709`. That version remains recoverable through the repository and document version history.

## 28 November 2026 — initial complete review manuscript

The first complete source, editable DOCX and 22-page review PDF were assembled from completed analyses at commit `f03eb30bfb4c3efcbf9651613394f87624a9fb77`. The original sources and evidence ledger remain unchanged by the IEEE revisions.
