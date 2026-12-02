# IEEE manuscript validation — 70-reference verified delivery

Validated 2 December 2026 for the authored manuscript **A Controlled Evaluation of Graph Conditioned Evidence Weighting for Gene Regulatory Network Inference**.

## Compiled document

- 22 US Letter pages in unmodified IEEEtran 1.8b journal mode, 10 pt, two columns.
- 4 vector figures, 11 tables (8 main and 3 appendix), 2 numbered algorithm descriptions and 17 displayed equations.
- 70 references actually cited in the article, 64 printed DOIs, and the unchanged 247-word abstract.
- All five authors, supplied affiliations and corresponding-author contact remain present.
- The final pdfLaTeX/BibTeX sequence resolves all citations and references, with zero overfull boxes and zero BibTeX warnings or errors.
- All fonts are embedded; no Type 3 fonts. PDF-only figures need no shell escape. The existing epstopdf shell-escape warning is harmless.

Verified PDF: `GCEV_IEEE_Manuscript_70refs_verified_2026_12_02.pdf`. PDF bytes: **478126**. SHA256: `46db0d4472589ad6d7a0605bf7919899228bcd365e1a8b7380be0d51507ee782`.

## Bibliography and claim checks

The original 27 BibTeX entry bodies are byte-preserved. The 43 additions cover 15 GRN-method/representation papers, 15 biological-evidence/validation sources and 13 evaluation/uncertainty/attribution papers. The printed bibliography contains 70 unique items. There are no duplicate keys or DOIs, missing entries, uncited records or forced `nocite` entries. No preprints were added.

Each thematic group was checked against primary publication records for authors, title, publication year, journal, volume/issue, pages or article identifier, DOI and the claim supported. All 43 added papers have an actual citation location. The [reference audit](REFERENCE_AUDIT.md) explains relevance and metadata decisions; [REFERENCE_AUDIT.json](REFERENCE_AUDIT.json) retains full records and verification URLs.

## End-to-end citation and delivery check

The current source was already complete when the apparent 27-reference mismatch was reported. Independent inspection found 70 unique actual in-text citation keys, 70 BibTeX records, 70 auxiliary citation keys, 70 rendered bibliography items and 70 resolved labels. The PDF contains exactly the printed sequence [1]–[70] and 70 corresponding named citation destinations. References begin on page 19 and end at [70] on page 22.

The [citation map](CITATION_MAP.csv) lists all 70 numbers, keys, titles, years, DOIs, actual citation section titles and bibliography pages. Its section titles omit the Markdown source's manually typed numbering, which differs from the compiled IEEE numbering in part of Methods. Every map key, reference number, DOI, year and bibliography destination page was independently checked.

The build now runs `verify_references.py` after the final LaTeX pass and writes [CITATION_CHECK.json](CITATION_CHECK.json). The verifier requires at least 60 actual citations, matching source/build key sets and consecutive labels. It rejects forced `nocite` entries and duplicate keys or labels. A controlled temporary build with 27 rendered items against 70 source citations was rejected; the real build passed. Packaging also rejects a receipt that differs from the current source and build hashes.

The earlier 19-page, 27-reference delivery and the expanded 22-page, 70-reference delivery had the same output basename. The reported uploaded PDF was unavailable, so its contents were not inspected. Distinct `70refs_verified` filenames now identify the checked edition, and the source ZIP includes the exact same verified PDF as the separate download. The scientific manuscript and bibliography are byte-identical to reference-expansion commit `ffa89a0f6ff8ceb57f6a9f93bc6111c4548e1948`.

## Preservation of scientific evidence

The reference update leaves all 11 native table environments byte-identical to the preceding authored IEEE edition at `a5c6e14c93de47504cf4f939cad5139524ca7f79`. Every six-decimal numerical occurrence is unchanged. The complete Results section, abstract, equations and four vector figure files are preserved. The 99 six-decimal values in the three curated result tables retain their previously verified source matches.

The three full-precision CSVs, 32 archived saved-results files and 94-input evidence ledger retain their pinned identities. No experiment, refit, hypothesis test or new biological validation was performed. All 133 reserved K562 test cells remain unevaluated.

## Visual review

All pages were rendered at 150 dpi and inspected individually: pages 1–7 in the GRN review, 8–14 in the biology review and 15–22 in the evaluation review. Title/byline, two-column prose, numbered equations, all tables/figures, captions and the bibliography through [70] are complete and legible. No clipping, overlap, unresolved citations or missing glyphs were found. Ordinary URL wrapping and a hyphenated subsection heading are cosmetic and legible.

The reissued PDF has identical extracted text and identical rendered pixels on all 22 pages to that reviewed 70-reference PDF. Its final page was also rendered with Poppler at 150 dpi and inspected directly; references [49]–[70] are complete and legible.

## Standalone source-package check

A fresh extraction of the complete source ZIP compiled through `sh build.sh`, including its citation guard. It started without `main.pdf` or build auxiliaries, while retaining the separately named review PDF. The new compilation produced all 70 printed references. All 22 pages have identical extracted text and identical rendered pixels at 150 dpi to the reviewed PDF. After that check, the documentation and citation-map section labels were finalized and the archive was repackaged; all typesetting inputs remained byte-identical.

The complete 32-file saved archive is verified against the manifest and immutable manuscript-data commit `f03eb30bfb4c3efcbf9651613394f87624a9fb77`. Source packaging includes both reference-audit files, the bibliography, figures, templates, build script, citation verifier, successful receipt, complete citation map, verified review PDF and review documentation. No build auxiliaries are distributed.

## Remaining author facts

Funding, competing interests, individual contributions, the applicable institutional ethics determination, prior-CIBB submission/publication status and final co-author approval remain as recorded in [AUTHOR_REVIEW.md](AUTHOR_REVIEW.md). Reference expansion does not supply these personal or institutional attestations.
