# Author review — IEEE journal manuscript

Prepared 1 December 2026 for CIBB Recalibration / Bio-RL-GRN / GCEV.

## Reviewable manuscript

**A Controlled Evaluation of Graph Conditioned Evidence Weighting for Gene Regulatory Network Inference**

The compiled review draft is 19 pages in the standard IEEEtran journal layout. The manuscript contains the complete abstract, introduction, related work, methods, results, discussion, conclusion, data and code availability statement, appendices and references. The expanded methods formalize the executed procedure; the additional tables present saved results. They do not introduce new model fits or evaluation outcomes.

The supported contribution remains a controlled evaluation and an evidence-use diagnosis. The three synthetic joint primary criteria were not met, the primary K562 comparison does not establish incremental predictive benefit, and independent biological validation remains unresolved. Favorable secondary results retain their secondary interpretation. All 133 reserved K562 test cells remain unevaluated.

## Author decisions before submission

1. Supply author names, order, affiliations, corresponding author details and any ORCID identifiers. The current LaTeX author field is deliberately empty; it can be edited directly in `main.tex`.
2. Confirm contributions, funding, acknowledgements and competing interests. No unsupported declaration of “none” has been inserted.
3. Confirm the appropriate ethics and consent wording for secondary analysis of the cited public datasets, using the source studies and selected journal's requirements.
4. Select the IEEE journal and article category, then check its current scope, length rules and required declarations. This package uses the general IEEE journal class and does not claim acceptance or compliance with a particular journal's page limit.
5. Approve the data and code availability statement and establish the intended permanent release/archive identifier. Existing repository, accession and protocol references are preserved.
6. Review any disclosure of AI-assisted writing, coding or analysis required by the chosen journal and approve accurate wording.

The final author block and journal-specific front matter may change pagination. Retain the qualified scientific scope throughout those edits.

## Scientific scope to preserve

The evaluated method is a ridge-based one-step source-utility procedure; no trained reinforcement-learning policy or neural graph model was evaluated. The 112 disjoint synthetic realizations come from small generated networks with truth-derived priors. The K562 prediction intervals condition on one fitted cohort and a fixed candidate universe. Target-constant additive accessibility cannot change within-target regulator selection at a fixed context, but this statement is not a general limitation of accessibility-aware regulatory inference. Changed selections under multiplicative representations have not been evaluated for predictive or biological benefit.

Any additional experiments, external algorithms, biological panels or reserved-test evaluation require their own prospectively frozen design. They are not implied to be completed by this manuscript conversion.
