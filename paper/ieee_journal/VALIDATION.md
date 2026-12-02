# IEEE manuscript validation

Validated 2 December 2026. See `validation.json` for the exact file hashes and machine-readable results.

## Compilation and layout

- The final PDF contains **19 pages**, exceeding the requested minimum of 15 pages.
- The manuscript uses the unmodified **IEEEtran 1.8b** class with `journal,10pt,twocolumn` options and the unmodified **IEEEtran.bst 1.14** bibliography style. Page size is US Letter (612 × 792 PDF points); class-defined text width and column width are unchanged.
- Compilation used pdfLaTeX, BibTeX and two further pdfLaTeX passes. The final log has no undefined citations, undefined cross-references, LaTeX errors or overfull horizontal/vertical boxes. BibTeX reports no warnings or errors.
- A fresh extraction of the complete source ZIP compiled using `sh build.sh`. All 19 pages have identical extracted text and identical rendered pixels at 150 dpi to the reviewed PDF. The extraction includes the complete 32-file saved-results archive and requires no pre-existing auxiliary files.
- All fonts are embedded, with no Type 3 fonts. The four supplied figure PDFs are the vector figures preserved from the earlier manuscript package.
- Every page was rendered at 150 dpi and inspected individually. Pages 1–6, 7–12 and 13–19 passed their final visual review. Text, table cells, captions, equations, references and figure labels are legible and unclipped.
- The manuscript has **4 figures, 11 tables (8 main and 3 appendix), 2 numbered algorithm descriptions, 17 displayed equations and 27 references**. The abstract has 247 whitespace-delimited words.
- The final build retains one nonfatal `epstopdf` message because shell escape is disabled. All included figures are PDFs; no EPS conversion is requested or required.

The local validation runtime required a temporary TeX search-path/font-map setup. Those runtime repairs are outside this source package. Explicit English hyphenation minima of 2 and 3 are set in the manuscript, and complete table/figure references are protected against line breaks. Normal TeX Live, MiKTeX or Overleaf builds use the supplied standard class, bibliography style and ordinary LaTeX packages.

The restored five-author byline, affiliation footnotes, public-data statement and AI-assistance acknowledgment render correctly. The final four changed pages were inspected again; all other page PNGs were byte-identical to the first reviewed render.

## Content and numerical preservation

- The completion revision starts from the IEEE edition at commit `1101a7b8ed1aabd6385e26e8e902ef212a4820f2`, retaining the complete manuscript-data assembly at `f03eb30bfb4c3efcbf9651613394f87624a9fb77`, with scientific evidence snapshot `4328d45ec196a1dc05d46a6e36dc8480810597cb`.
- The added tables cover all 8 saved K562 processing cases, 5 saved secondary synthetic contrasts and 14 saved source-utility audit rows. Their 99 displayed six-decimal values were reconciled against the saved numerical records; the full-precision CSVs are included.
- Intervals and contrasts are the original saved estimates. They were not recalculated by subtracting rounded table entries. Repeated processing cases are not counted as independent biological replications.
- All 27 citation keys and all 24 supplied DOIs are preserved. Bibliographic name parsing and publication metadata qualifications are documented in `BIBLIOGRAPHY_NOTES.md`. All 24 DOIs appear in the compiled bibliography.
- No model was refitted, experimental hypothesis retested, confidence interval replaced or reserved K562 test cell evaluated while preparing this package. The three synthetic joint primary criteria remain unsuccessful. The primary K562 contrast remains inconclusive. Independent biological validation remains blocked at source qualification.

- All eleven table environments and every six-decimal numerical value in the manuscript are unchanged from the previous IEEE edition. The bibliography and four figure PDFs are byte-identical to that edition.
- All 32 files in the complete saved-results archive were compared with their exact bytes at the pinned manuscript-data commit. Their sizes, checksums and package paths are recorded in `supplementary_data/SAVED_RESULTS_MANIFEST.json`. The package copies these results without executing an analysis.

## Review status

This is a complete authored scientific draft. The supplied author names and affiliations are restored. Factual declarations, final co-author approval, journal selection and a permanent archival release remain to be finalized, as listed in `AUTHOR_REVIEW.md`. Computational correctness and a completed manuscript do not establish biological validation or journal acceptance.
