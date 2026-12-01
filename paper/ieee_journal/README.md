# IEEE Journal Manuscript Source Package

This package contains the editable IEEE journal version of **A Controlled Evaluation of Graph Conditioned Evidence Weighting for Gene Regulatory Network Inference**. Open and edit `main.tex` to revise the manuscript. The package builds with standard pdfLaTeX and BibTeX tools, including on Overleaf.

The validated draft uses **IEEEtran 1.8b**, journal mode, **10 pt**, **two columns** and **US Letter** paper. Its separate review PDF has **19 pages**, **4 figures**, **11 tables** (8 main-text and 3 appendix tables), **2 numbered algorithm descriptions**, **16 displayed equations**, **27 references** and **24 DOIs**. The abstract contains **238 words**. The source ZIP includes the four figure PDFs as inputs; the compiled manuscript PDF is delivered separately.

## Open on Overleaf

1. From the Overleaf project dashboard, choose **New project → Upload project**. The current interface may label this option **Existing project (.zip)**.
2. Upload the supplied project ZIP. Keep `main.tex`, `references.bib`, `IEEEtran.cls` and `IEEEtran.bst` at the project root, with `figures/` alongside them.
3. In the compiler settings, set the **Main document** to `main.tex` and the **Compiler** to **pdfLaTeX**.
4. Select **Recompile**. Overleaf runs the bibliography and subsequent LaTeX passes as needed.
5. Edit `main.tex` and `references.bib`, then recompile to review the changes.

Official instructions: [uploading a project](https://docs.overleaf.com/managing-projects-and-files/uploading-a-project), [selecting a compiler](https://docs.overleaf.com/getting-started/recompiling-your-project/selecting-a-tex-live-version-and-latex-compiler), and [selecting the main document](https://docs.overleaf.com/getting-started/recompiling-your-project/the-main-document).

## Build locally

Use a standard TeX Live or MiKTeX installation with pdfLaTeX, BibTeX and the packages loaded by `main.tex`: `fontenc`, `inputenc`, `amsmath`, `amssymb`, `graphicx`, `booktabs`, `array`, `tabularx`, `cite`, `courier`, `xurl` and `hyperref`. The IEEE class and bibliography style are included.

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
```

The result is `main.pdf`. If `latexmk` is installed, this equivalent command manages the required passes automatically:

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error -file-line-error main.tex
```

## Package contents

| File or directory | Purpose |
|---|---|
| `main.tex` | Standalone, editable manuscript and normal compilation entry point |
| `references.bib` | IEEE-compatible bibliography with the 27 existing citation keys |
| `figures/` | Four PDF figures used by the manuscript |
| `IEEEtran.cls`, `IEEEtran.bst` | Unmodified upstream class and bibliography style |
| `build.sh` | Standard pdfLaTeX/BibTeX build sequence |
| `source_ieee.md`, `build_ieee.py` | Optional Markdown-to-LaTeX regeneration workflow |
| `supplementary_data/` | Three full-precision CSV tables derived from completed analyses |
| [AUTHOR_REVIEW.md](AUTHOR_REVIEW.md) | Author information, declarations and submission decisions still requiring review |
| [VALIDATION.md](VALIDATION.md) | Compilation, content and visual-review record |
| [SOURCE_PROVENANCE.json](SOURCE_PROVENANCE.json) | Source identities and evidence provenance |
| [BIBLIOGRAPHY_NOTES.md](BIBLIOGRAPHY_NOTES.md) | Verified author parsing and bibliography compatibility decisions |
| [UPSTREAM_NOTICE.md](UPSTREAM_NOTICE.md) | Upstream copyright, license, version and checksum information |

The supplementary CSVs retain full precision for the eight K562 comparison cases, selected saved synthetic contrasts, and source-utility/weight summaries. They contain completed-analysis results; they are not inputs required for typesetting.

## Optional regeneration from Markdown

Normal compilation uses the supplied `main.tex` directly and does not require Python or Pandoc.

For a Markdown-based editing workflow, install Python 3 and Pandoc, edit `source_ieee.md`, then run:

```sh
python3 build_ieee.py
sh build.sh
```

Regeneration **replaces `main.tex`**. Incorporate any direct LaTeX changes into the regeneration workflow before running it. The conversion script does not fit models or evaluate experimental data.

## Evidence scope and author review

This package reformats and develops the interpretation of completed GCEV analyses. No experiments were rerun during manuscript preparation, and the **133 reserved K562 test cells remain unevaluated**. The negative primary findings and the distinction between predictive utility, action influence and biological validation remain part of the manuscript.

The `\author{}` block is intentionally empty. Authors must supply and verify their names, affiliations, contribution statements, funding, competing interests and other required declarations using [AUTHOR_REVIEW.md](AUTHOR_REVIEW.md). The intended journal's submission requirements also require author review.

The scientific evidence snapshot is [`4328d45ec196a1dc05d46a6e36dc8480810597cb`](https://github.com/TshepoGobonamang/bio-rl-grn/commit/4328d45ec196a1dc05d46a6e36dc8480810597cb). The base manuscript is [`f03eb30bfb4c3efcbf9651613394f87624a9fb77`](https://github.com/TshepoGobonamang/bio-rl-grn/commit/f03eb30bfb4c3efcbf9651613394f87624a9fb77).

## Upstream documentation

- [IEEEtran on CTAN](https://ctan.org/pkg/ieeetran)
- [IEEE Author Center journal authoring tools and templates](https://journals.ieeeauthorcenter.ieee.org/create-your-ieee-journal-article/authoring-tools-and-templates/)
- [Overleaf project upload documentation](https://docs.overleaf.com/managing-projects-and-files/uploading-a-project)

See [UPSTREAM_NOTICE.md](UPSTREAM_NOTICE.md) for the retained upstream license and copyright notices.

