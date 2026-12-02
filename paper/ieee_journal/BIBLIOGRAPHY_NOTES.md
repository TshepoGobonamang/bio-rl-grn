# IEEE bibliography verification notes

## Current edition — 2 December 2026

The current bibliography contains **70 cited references**, including **43 verified published additions**, and prints all **64 supplied DOIs**. The original 27 entry bodies are preserved byte for byte. The new records retain full author lists, verified final publication years, original article identifiers and original research DOIs. Article-title capitalization and acronyms are protected for BibTeX.

The new coverage comprises 15 GRN-method/representation papers, 15 biological-evidence/validation sources, and 13 evaluation/uncertainty/attribution papers. All entries are cited in the manuscript; no preprint or uncited count-padding entry was added. DOI-less JMLR papers retain verified publisher URLs.

See [REFERENCE_AUDIT.md](REFERENCE_AUDIT.md) for the claim-to-reference mapping and [REFERENCE_AUDIT.json](REFERENCE_AUDIT.json) for full metadata and verification URLs. Publication-year, correction-versus-original, surname, and article-number decisions are recorded there. The new LaTeX build resolves all 70 citations with zero BibTeX warnings.

## Historical record

The following audit describes the **original 27-reference edition prepared on 1 December 2026**. Its counts and file hashes are historical, retained to document the original metadata corrections. Current input hashes are in SOURCE_PROVENANCE.json and validation.json.

# Original IEEE bibliography formatting audit

Prepared 1 December 2026 for the IEEE manuscript.

## Deliverable and checks

`references.bib` preserves all **27 citation keys**, all **24 supplied DOIs**, the exact article titles, journals, volumes, issues, publication years, page ranges/article identifiers, and original URLs. No new references were added. The original manuscript bibliography sources were preserved.

Personal authors now use BibTeX's `Family, Given` form. LaTeX accent escapes, double-hyphen page ranges and protected acronyms/method names replace the incompatible literal-name/Unicode formatting. Only corporate authors remain brace-protected literals.

The bibliography was processed successfully with **BibTeX 0.99d and the project's IEEEtran.bst 1.14**, with **zero warnings or errors**. Its generated bibliography contains 27 entries and prints every supplied DOI. A field-by-field comparison against the CSL source passed; source-file hashes remained unchanged. See [VALIDATION.md](VALIDATION.md) for the packaged validation record.

## Verified name parsing

| Name | BibTeX form / printed result | Basis |
|---|---|---|
| Carmen Bravo González-Blas | `Bravo Gonz{\'a}lez-Blas, Carmen` → C. Bravo González-Blas | Current publisher citation form for SCENIC+ [1]. |
| Claudia Skok Gibbs | `Skok Gibbs, Claudia` → C. Skok Gibbs | Inferelator JATS and GLM-Prior publisher citation [2,3]. |
| Vân Anh Huynh-Thu | `Huynh-Thu, V{\^a}n Anh` → V. A. Huynh-Thu | SCENIC's publisher-deposited JATS [4]. |
| Seppe De Winter | `De Winter, Seppe` → S. De Winter | SCENIC+ publisher citation [1]. |
| Joost van den Oord | `van den Oord, Joost` → J. van den Oord | SCENIC JATS [4]. |
| Zeynep Kalender Atak | `Atak, Zeynep Kalender` → Z. K. Atak | The cited 2017 SCENIC JATS explicitly uses this split [4]. |
| Damla Ovek Baydar | `Ovek Baydar, Damla` → D. Ovek Baydar | JASPAR 2026 JATS: surname “Ovek Baydar”, given “Damla” [5]. |
| Herman de Beukelaer | `de Beukelaer, Herman` → H. de Beukelaer | JASPAR 2026 JATS; lowercase particle preserved [5]. |
| GENCODE first six authors | A. Frankish, M. Diekhans, A.-M. Ferreira, R. Johnson, I. Jungreis, J. Loveland | Full given/family fields verified in GENCODE JATS [6]. |

The 2017 SCENIC deposit splits Carmen Bravo González-Blas as surname “González-Blas” and given names “Carmen Bravo”; the current SCENIC+ publisher citation explicitly uses the compound surname “Bravo González-Blas”. The latter form is used consistently across the three cited papers. This changes abbreviation/parsing, not the credited full name.

JASPAR, ENCODE and GENCODE use their first six listed authors followed by BibTeX's unbraced `and others`. ENCODE's consortium remains the first corporate author. All other lists remain complete, including the DREAM5 Consortium.

## Corrections or qualifications relative to the previous draft

1. **Karamveer:** encoded as the mononym `Karamveer`, after primary-source verification. The BEAR-GRN publisher/PubMed/JATS record repeats “Karamveer” in both given and surname fields; the author's own lab page and an earlier ORCID-linked primary paper use the mononym [7–9]. This is a documented name normalization in the face of inconsistent metadata, not a claim that the BEAR-GRN record already uses the mononym.
2. **UCSC date:** the CSL record supplies an access date of 28 November 2026 and no publication date. The old BibTeX inferred `year = 2026`. The corrected entry is undated and prints “Accessed: Nov. 28, 2026”; it does not present the access year as a verified publication year.
3. **GENCODE literal names:** reversed strings such as “Frankish A” were converted to structured personal names. The first-six full given names, including the hyphenated Anne-Maud Ferreira, were verified.
4. **Article identifiers:** eight electronic article identifiers formerly stored as pages are retained in `eid` and printed as “Art. no.” in `note`. Genuine page ranges remain in `pages`. No identifier value changed.
5. **Genes2Reg:** no volume or article number was invented. It retains the verified DOI/year and an “Early access” note, reflecting the existing verified publisher record.

## IEEEtran compatibility details

The supplied IEEEtran.bst does **not** declare `doi` or `eid` among its recognized fields. Both are retained for reference-manager portability and duplicated in `note` for visible output with this exact style. No custom bibliography-style modifications or new control entries are required. Existing URLs are retained. The packaged `main.tex` loads `xurl` and `hyperref` for URL wrapping.

## Primary metadata consulted

1. SCENIC+ publisher citation and byline: https://www.nature.com/articles/s41592-023-01938-4.
2. Inferelator publisher JATS archived by Europe PMC: https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9048651/fullTextXML — fetched and parsed directly; article page https://pmc.ncbi.nlm.nih.gov/articles/PMC9048651/; supporting author-lab list https://greshamlab.bio.nyu.edu/publications/.
3. GLM-Prior publisher citation: https://www.nature.com/articles/s41467-026-77381-8.
4. SCENIC JATS: https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5937676/fullTextXML — fetched and parsed directly; publisher-deposited Crossmark record https://crossmark.crossref.org/dialog/?doi=10.1038/nmeth.4463.
5. JASPAR 2026 JATS: https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12807658/fullTextXML — independently fetched and parsed; article page https://pmc.ncbi.nlm.nih.gov/articles/PMC12807658/.
6. GENCODE JATS: https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6323946/fullTextXML — independently fetched and parsed; article page https://pmc.ncbi.nlm.nih.gov/articles/PMC6323946/.
7. BEAR-GRN current publisher record: https://www.nature.com/articles/s41467-026-77838-w; its JATS was also fetched and parsed from https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13683341/fullTextXML.
8. Author lab profile: https://sites.psu.edu/uzun/people/.
9. Earlier primary paper's ORCID-linked mononym record: https://pubmed.ncbi.nlm.nih.gov/39502448/. Consulted only to resolve the author name; **not added to the bibliography**.

## Source preservation

- `paper/references.bib` SHA256: `9f8b92d7ec1a6b7cffb237b2c34bed4bbe7a61b2badaa92c4c3eb9d49ebc6f12`
- `paper/references.csl.json` SHA256: `b891941f9b44726299fdcca26b3e416bf924f1143b16e879af0947ecb402bed1`
- `references.bib` SHA256: `a2f2f4f6abc22958b619a0e1efd5f8d0f4a1e2b69c54256dbd9bc527febceb69`

