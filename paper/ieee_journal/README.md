# IEEE Journal Manuscript Source Package

This package contains the completed scientific draft of **A Controlled Evaluation of Graph Conditioned Evidence Weighting for Gene Regulatory Network Inference**, prepared for author review on **2 December 2026**. Open and edit `main.tex` to revise the manuscript. The package builds with standard pdfLaTeX and BibTeX tools, including on Overleaf.

The validated draft uses **IEEEtran 1.8b**, journal mode, **10 pt**, **two columns** and **US Letter** paper. Its review PDF has **22 pages**, **4 figures**, **11 tables** (8 main-text and 3 appendix tables), **2 numbered algorithm descriptions**, **17 displayed equations**, **70 references** and **64 DOIs**. The abstract contains **247 words**. All 22 pages have passed visual review, and the final build has no unresolved citations, unresolved cross-references or overfull boxes. The source ZIP includes the exact verified review PDF, the four figure PDFs as inputs and the complete saved-results archive. The review PDF is also delivered separately.

The bibliography was expanded from 27 to 70 references on 2 December 2026. All 43 additions are verified published works and are cited in the text. The [reference audit](REFERENCE_AUDIT.md) documents their purpose and metadata; the [machine-readable audit](REFERENCE_AUDIT.json) records verification URLs and actual citation locations.

**Verified edition:** open `GCEV_IEEE_Manuscript_70refs_verified_2026_12_02.pdf`. Its bibliography runs from **[1] to [70] on pages 19–22**, ending at [70] on page 22. Earlier 27-reference and expanded 70-reference deliveries shared a basename; this edition uses a distinct name. [CITATION_MAP.csv](CITATION_MAP.csv) maps all 70 reference numbers to citation keys, titles, citation sections and bibliography pages. [CITATION_CHECK.json](CITATION_CHECK.json) records the successful source/build checks and exact file hashes.

## Open on Overleaf

1. From the Overleaf project dashboard, choose **New project → Upload project**. The current interface may label this option **Existing project (.zip)**.
2. Upload the supplied project ZIP. Keep `main.tex`, `references.bib`, `IEEEtran.cls` and `IEEEtran.bst` at the project root, with `figures/` alongside them.
3. In the compiler settings, set the **Main document** to `main.tex` and the **Compiler** to **pdfLaTeX**.
4. Select **Recompile**. Overleaf runs the bibliography and subsequent LaTeX passes as needed.
5. Edit `main.tex` and `references.bib`, then recompile to review the changes.

Official instructions: [uploading a project](https://docs.overleaf.com/managing-projects-and-files/uploading-a-project), [selecting a compiler](https://docs.overleaf.com/getting-started/recompiling-your-project/selecting-a-tex-live-version-and-latex-compiler), and [selecting the main document](https://docs.overleaf.com/getting-started/recompiling-your-project/selecting-the-main-document).

## Build locally

Use Python 3 and a standard TeX Live or MiKTeX installation with pdfLaTeX, BibTeX and the packages loaded by `main.tex`: `fontenc`, `inputenc`, `amsmath`, `amssymb`, `graphicx`, `booktabs`, `array`, `tabularx`, `cite`, `courier`, `xurl` and `hyperref`. The IEEE class and bibliography style are included. The citation verifier uses Python's standard library only.

From this directory, run:

```sh
sh build.sh
```

The script runs:

```sh
pdflatex -interaction=nonstopmode -halt-on-error -file-line-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error -file-line-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error -file-line-error main.tex
python3 verify_references.py --minimum 60 --output CITATION_CHECK.json
```

The result is `main.pdf`. If `latexmk` is installed, this equivalent command manages the required passes automatically:

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error -file-line-error main.tex
python3 verify_references.py --minimum 60 --output CITATION_CHECK.json
```

Verification requires at least 60 actual citations and equality between the BibTeX, in-text, auxiliary and rendered bibliography key sets. It rejects missing or duplicate entries, nonconsecutive reference labels and forced `nocite` entries. The current edition passes with 70 entries in every set. Overleaf's ordinary compilation does not run this Python check; the supplied receipt documents the delivered edition, and the local command can be rerun after edits.

## Package the completed draft

After compiling `main.pdf`, run the packager from this directory with Python 3:

```sh
python3 package_manuscript.py --out-dir /abs/path --date 2026_12_02
```

Replace `/abs/path` with the intended absolute output directory. The command creates:

- `GCEV_IEEE_Manuscript_70refs_verified_2026_12_02.pdf`
- `GCEV_IEEE_Manuscript_70refs_verified_2026_12_02.tex`
- `GCEV_IEEE_LaTeX_Source_70refs_verified_2026_12_02.zip`

The script verifies that the citation receipt matches the current source and build files, checks the citation map's keys and reference numbers, and copies the compiled document, editable sources and completed-analysis outputs. The verified reference count is included in each filename. The exact review PDF is also included inside the ZIP. The script does not compile TeX or run scientific evaluations. In a repository checkout, it reads the saved-results archive from `../data`, which is `paper/data` relative to the repository root. When `../data` is absent in an unpacked standalone ZIP, it uses `supplementary_data/saved_results` instead. After changing the references, update the citation map and run the build again before packaging.

The [saved-results manifest](supplementary_data/SAVED_RESULTS_MANIFEST.json) identifies all **32 archived files**, their byte counts, SHA256 hashes, package paths and immutable source URLs at manuscript-data commit `f03eb30bfb4c3efcbf9651613394f87624a9fb77`. Packaging verifies each saved file against this manifest and verifies the written ZIP members against their inputs. Missing or mismatched saved files stop packaging. The command prints the output paths, byte counts and SHA256 hashes for the PDF, TEX and ZIP.

## Package contents

| File or directory | Purpose |
|---|---|
| `main.tex` | Standalone, editable manuscript and normal compilation entry point |
| `references.bib` | IEEE-compatible bibliography with 70 cited reference keys |
| `figures/` | Four PDF figures used by the manuscript |
| `IEEEtran.cls`, `IEEEtran.bst` | Unmodified upstream class and bibliography style |
| `build.sh` | Standard pdfLaTeX/BibTeX build sequence followed by citation verification |
| `verify_references.py`, `CITATION_CHECK.json` | Citation verification and the delivered build's count/hash receipt |
| `CITATION_MAP.csv` | All 70 numbered references with actual citation sections and bibliography pages |
| `GCEV_IEEE_Manuscript_70refs_verified_2026_12_02.pdf` | The verified 22-page review PDF, included inside the ZIP |
| `package_manuscript.py` | Creates the dated PDF, TEX and complete source ZIP after compilation |
| `source_ieee.md`, `build_ieee.py` | Optional Markdown-to-LaTeX regeneration workflow |
| `supplementary_data/table_E1_*.csv`, `table_E2_*.csv`, `table_E3_*.csv` | Three full-precision tables from completed analyses |
| `supplementary_data/saved_results/` | All 32 saved-results files included in the distributed ZIP |
| [supplementary_data/README.md](supplementary_data/README.md) | Supplementary-data inventory and provenance |
| [SAVED_RESULTS_MANIFEST.json](supplementary_data/SAVED_RESULTS_MANIFEST.json) | Pinned identities, byte counts and SHA256 hashes for the 32-file archive |
| [AUTHOR_REVIEW.md](AUTHOR_REVIEW.md) | Restored author details, factual declarations still requiring input and submission decisions |
| [REVISION_HISTORY.md](REVISION_HISTORY.md) | Reference expansion, the 2 December completion and earlier manuscript versions |
| [VALIDATION.md](VALIDATION.md), [validation.json](validation.json) | Compilation, content and visual-review records |
| [SOURCE_PROVENANCE.json](SOURCE_PROVENANCE.json) | Source identities and evidence provenance |
| [REFERENCE_AUDIT.md](REFERENCE_AUDIT.md), [REFERENCE_AUDIT.json](REFERENCE_AUDIT.json) | Verified metadata and manuscript placements for the 43 added references |
| [BIBLIOGRAPHY_NOTES.md](BIBLIOGRAPHY_NOTES.md) | Verified author parsing and bibliography compatibility decisions |
| [UPSTREAM_NOTICE.md](UPSTREAM_NOTICE.md) | Upstream copyright, license, version and checksum information |

The three curated CSVs retain full precision for the eight K562 comparison cases, selected saved synthetic contrasts, and source-utility/weight summaries. The complete 32-file archive additionally preserves all 8,256 synthetic method rows, complete K562 summaries and contrasts, source-influence summaries, execution records and the evidence ledger. These are saved outputs of completed analyses and are not required for typesetting. The repository stores the archive once under `paper/data`; the packager places a byte-preserved copy under `supplementary_data/saved_results` in the ZIP.

## Optional regeneration from Markdown

TeX compilation uses the supplied `main.tex` directly and does not require Pandoc. The complete `build.sh` workflow also uses Python 3 for citation verification.

For a Markdown-based editing workflow, install Python 3 and Pandoc, edit `source_ieee.md`, then run:

```sh
python3 build_ieee.py
sh build.sh
```

Regeneration **replaces `main.tex`**. Incorporate any direct LaTeX changes into the regeneration workflow before running it. The conversion script does not fit models or evaluate experimental data.

## Authorship and statements

The supplied author order has been restored: **Tshepo Gobonamang, Okaile Marumo, Mavuna Sebapalo, Pendukeni Phalaagae and Dimane Mpoeleng**. The first four authors are affiliated with Botswana School of Business Sciences, Gaborone, Botswana; Dimane Mpoeleng is affiliated with Botswana International University of Science and Technology, Palapye, Botswana. The corresponding author is **Tshepo Gobonamang**, using the supplied address **tshepog@bac.ac.bw**.

The manuscript now includes a factual statement on secondary use of public biological data and an acknowledgment identifying ChatGPT assistance with code, saved-output checks, writing and document preparation. The byline is filled; final co-author approval has not been asserted. Funding, competing interests, individual contribution roles, the applicable institutional ethics determination, prior CIBB submission/publication status and final author approval still require accurate author-supplied information. See [AUTHOR_REVIEW.md](AUTHOR_REVIEW.md) for these remaining facts and submission decisions.

## Evidence scope and version provenance

No experiments were rerun to complete this draft, and the **133 reserved K562 test cells remain unevaluated**. The negative primary findings and the distinction between predictive utility, action influence and biological validation remain part of the manuscript. Completing the scientific draft does not close the independent biological-validation gates or establish publication readiness.

The three version identifiers serve different purposes:

| Version | Immutable record |
|---|---|
| Scientific evidence snapshot | [`4328d45ec196a1dc05d46a6e36dc8480810597cb`](https://github.com/TshepoGobonamang/bio-rl-grn/commit/4328d45ec196a1dc05d46a6e36dc8480810597cb) |
| Complete manuscript-data assembly, including the 32-file archive | [`f03eb30bfb4c3efcbf9651613394f87624a9fb77`](https://github.com/TshepoGobonamang/bio-rl-grn/tree/f03eb30bfb4c3efcbf9651613394f87624a9fb77/paper/data) |
| Base IEEE manuscript for this completion | [`1101a7b8ed1aabd6385e26e8e902ef212a4820f2`](https://github.com/TshepoGobonamang/bio-rl-grn/commit/1101a7b8ed1aabd6385e26e8e902ef212a4820f2) |

The [revision history](REVISION_HISTORY.md) records which editorial changes were made after the base IEEE edition. Selecting a specific journal and article category, checking its requirements and establishing the intended permanent archival release remain author decisions.

## Upstream documentation

- [IEEEtran on CTAN](https://ctan.org/pkg/ieeetran)
- [IEEE Author Center journal authoring tools and templates](https://journals.ieeeauthorcenter.ieee.org/create-your-ieee-journal-article/authoring-tools-and-templates/)
- [Overleaf project upload documentation](https://docs.overleaf.com/managing-projects-and-files/uploading-a-project)

See [UPSTREAM_NOTICE.md](UPSTREAM_NOTICE.md) for the retained upstream license and copyright notices.

