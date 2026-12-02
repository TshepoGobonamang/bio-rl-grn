# Supplementary saved results

This directory accompanies **A Controlled Evaluation of Graph Conditioned Evidence Weighting for Gene Regulatory Network Inference**. It contains completed-analysis results used by the manuscript. Packaging copies their bytes; it does not rerun experiments, refit models, recompute confidence intervals or evaluate reserved data.

## Manuscript tables

| File | Content |
|---|---|
| `table_E1_k562_eight_case_results_full_precision.csv` | Eight K562 transformation-by-prior cases, including all seven methods' 64-gene and 48-additional-target means, insertion counts and the three original paired contrasts per case. |
| `table_E2_synthetic_secondary_contrasts_full_precision.csv` | Five original secondary AP contrasts from the 32-DAG mechanism and parent-feature studies. |
| `table_E3_source_utility_and_weights_full_precision.csv` | All 14 K562 source-audit rows, distinguishing observed utility, changed choices and learned weights. |

The filenames retain their preparation labels E1, E2 and E3. In the IEEE manuscript these correspond to Tables VI, IV and VII, respectively. Each CSV retains source precision, source-file identity and the relevant row or JSON-pointer provenance.

## Complete saved-result collection

The distributed LaTeX source ZIP also contains **32 unchanged files** under `supplementary_data/saved_results/`. They are byte-identical copies of the repository's complete `paper/data` tree at commit [`f03eb30bfb4c3efcbf9651613394f87624a9fb77`](https://github.com/TshepoGobonamang/bio-rl-grn/tree/f03eb30bfb4c3efcbf9651613394f87624a9fb77/paper/data).

The collection retains:

- All **8,256 saved synthetic method rows**: 2,112 from the 48-network study, 2,816 from the mechanism study and 3,328 from the parent-feature study.
- Original decisions, bootstrap contrasts, per-DAG effects, execution ledgers and archive-recovery provenance.
- Complete synthetic endpoint summaries, including precision at seven, direction accuracy and ties, prediction error and computational counters.
- All **56 K562 method-condition summaries**, **24 paired contrasts** and **42 source-representation summaries**, together with their manuscript subsets.
- The original 94-input evidence ledger and recovered-metrics manifest.

`SAVED_RESULTS_MANIFEST.json` lists exactly those 32 files. Every record gives the original repository path, its path inside the source ZIP, SHA256, byte count and an immutable source URL. The manifest is outside `saved_results/`, so it does not change the collection's file count. When this manifest was prepared, each local source was checked against its exact `git show` bytes at the pinned commit.

This full saved-data release is distinct from scientific evidence snapshot `4328d45ec196a1dc05d46a6e36dc8480810597cb`. The latter identifies the completed research state before manuscript preparation; the later pinned commit includes the recovered saved metrics and manuscript evidence ledger.

Paths recorded inside the original evidence ledger and recovered-metrics manifest remain repository paths. They are preserved unchanged for provenance. Use `SAVED_RESULTS_MANIFEST.json` to map the 32 saved files to their source-ZIP locations. Other reports and protocols named by the original ledger remain available in the pinned repository; the source ZIP does not duplicate every report named by that ledger.

## Packaging and checking integrity

From the IEEE manuscript directory, after compiling the current source, run:

```sh
sh build.sh
python3 package_manuscript.py --out-dir /absolute/path/to/deliverables --date 2026_12_02
```

The packaging script produces a dated PDF, a dated `.tex` file and a LaTeX source ZIP. The `.tex` export is an exact copy of `main.tex`; compilation uses the ZIP's bibliography, IEEE class/style and figure files. The ZIP keeps `main.tex` at its root and includes the packaging script, build instructions, current root-level Markdown documentation, three manuscript CSVs and the complete saved-result collection. The compiled manuscript PDF and temporary TeX build outputs are excluded from the ZIP; the four scientific figure PDFs are included.

In a repository checkout, the script reads the 32 files from `../data` and inserts them directly into the ZIP. It does **not** create another tracked copy under `paper/ieee_journal`. After the source ZIP is unpacked, the same script falls back to the already bundled `supplementary_data/saved_results/` directory when `../data` is absent. It verifies every saved file's length and SHA256 against the manifest before writing deliverables, then checks the written archive against the source bytes. Missing or altered saved results stop packaging.

Archive members are sorted and receive the requested date at 00:00:00, with fixed permissions and compression settings. Identical inputs and date produce a deterministic ZIP within the same Python/zlib environment. Existing deliverables with the same dated filenames are replaced only after all inputs and the staged ZIP have been validated.

## Interpretation boundaries

These files contain saved metrics and summaries, not raw expression matrices, sequencing reads, raw binding or perturbation outcomes, individual reserved-test observations, or generating reference-edge/ranking payloads. Previously saved synthetic test-NMSE metrics describe their completed experiments; packaging does not reopen the underlying test observations. All **133 reserved K562 test cells remain unevaluated**.

The three synthetic joint primary success criteria were not met. K562 intervals condition on one fitted cohort and fixed target universe, and the processing cases are repeated analyses of that cohort. Source-representation action counts are not newly evaluated predictive or biological outcomes. The original intervals and unfavorable, null and favorable secondary results are retained without changing their inferential status.
