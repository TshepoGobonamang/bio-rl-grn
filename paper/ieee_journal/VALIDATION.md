# IEEE manuscript validation

Validated 1 December 2026. See `validation.json` for the exact file hashes and machine-readable results.

## Compilation and layout

- The final PDF contains **19 pages**, exceeding the requested minimum of 15 pages.
- The manuscript uses the unmodified **IEEEtran 1.8b** class with `journal,10pt,twocolumn` options and the unmodified **IEEEtran.bst 1.14** bibliography style. Page size is US Letter (612 × 792 PDF points); class-defined text width and column width are unchanged.
- Compilation used pdfLaTeX, BibTeX and two further pdfLaTeX passes. The final log has no undefined citations, undefined cross-references, LaTeX errors or overfull horizontal/vertical boxes. BibTeX reports no warnings or errors.
- A fresh extraction of the source ZIP compiled successfully using `sh build.sh`. All 19 pages have identical extracted text and identical rendered pixels at 150 dpi compared with the reviewed PDF. No pre-existing auxiliary files or compiled manuscript PDF were needed.
- All fonts are embedded, with no Type 3 fonts. The four supplied figure PDFs are the vector figures preserved from the earlier manuscript package.
- Every page was rendered at 150 dpi and inspected individually. Pages 1–6, 7–12 and 13–19 passed their final visual review. Text, table cells, captions, equations, references and figure labels are legible and unclipped.
- The manuscript has **4 figures, 11 tables (8 main and 3 appendix), 2 numbered algorithm descriptions, 16 displayed equations and 27 references**. The abstract has 238 whitespace-delimited words.
- The final build retains one nonfatal `epstopdf` message because shell escape is disabled. All included figures are PDFs; no EPS conversion is requested or required.

The local validation runtime required a temporary TeX search-path/font-map setup. Those runtime repairs are outside this source package. Explicit English hyphenation minima of 2 and 3 are set in the manuscript, and complete table/figure references are protected against line breaks. Normal TeX Live, MiKTeX or Overleaf builds use the supplied standard class, bibliography style and ordinary LaTeX packages.

## Content and numerical preservation

- The manuscript is based on the completed review package at commit `f03eb30bfb4c3efcbf9651613394f87624a9fb77`, with scientific evidence snapshot `4328d45ec196a1dc05d46a6e36dc8480810597cb`.
- The added tables cover all 8 saved K562 processing cases, 5 saved secondary synthetic contrasts and 14 saved source-utility audit rows. Their 99 displayed six-decimal values were reconciled against the saved numerical records; the full-precision CSVs are included.
- Intervals and contrasts are the original saved estimates. They were not recalculated by subtracting rounded table entries. Repeated processing cases are not counted as independent biological replications.
- All 27 citation keys and all 24 supplied DOIs are preserved. Bibliographic name parsing and publication metadata qualifications are documented in `BIBLIOGRAPHY_NOTES.md`. All 24 DOIs appear in the compiled bibliography.
- No model was refitted, experimental hypothesis retested, confidence interval replaced or reserved K562 test cell evaluated while preparing this package. The three synthetic joint primary criteria remain unsuccessful. The primary K562 contrast remains inconclusive. Independent biological validation remains blocked at source qualification.

## Review status

This is a complete scientific draft for author review. Author details, declarations, journal selection and a permanent archival release remain to be finalized, as listed in `AUTHOR_REVIEW.md`. Computational correctness and a completed manuscript do not establish biological validation or journal acceptance.
