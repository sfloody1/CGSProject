# Original versus restored research components

The original manuscript is preserved at `archive/final-group-worktree/history/version1.tex`; actual historical code and results are in `archive/local_cleanup_2026-12-08/version1_history/version1/`, relative to the outer workspace. Its recovered manuscript is not proven committed. Code/data provenance at commit `f0d1f13a3edacb670222d91c3ce574bffdd755b0` is documented in `research/final/version1_audit.md`. Current numerical authority is `outputs/final/`, not the original paper's reported numbers.

| Original component | Before this restoration | Current disposition and reason |
|---|---|---|
| Alpha, Beta, Delta and Omicron | Eleven accessions remained in outputs and Figure 1, with little prose interpretation | Explicit divergence, content/selected retention ranges and within-accession differences restored; Table S2 and complete accession CSV retained. |
| Six divergent relatives | All retained in data; prose focused on RaTG13 and SARS-CoV-1 | Table S1 covers all six at all three saved density targets. Main text restores the cohort comparison and nonmonotonic RpYN06 observation. |
| Increasing divergence | Corrected figure retained; interpretation compressed | General conservation decline and its exceptions explained. Natural divergence is not inserted into independent-substitution survival theory. |
| Density-dependent conservation | Calibration survived, but the scientific question was nearly absent | Content and selected survival compared at three saved settings. The 0.10 group is explicitly unmatched; the pangolin exception prevents a universal monotonic claim. |
| Minimizer versus open/closed syncmers | Corrected forward primary comparison retained | Both syncmers exceed minimizer selected retention in 24 comparisons across six relatives at valid targets 0.21 and 0.18. The additional 12 comparisons at 0.10 remain unmatched and descriptive. |
| Spacing and maximum gaps | Corrected Table 1 retained | Unchanged. Current primary gap CVs are 0.513/0.373/0.655 and maxima 9/14/9 for minimizers/open/closed syncmers. The historical claim that syncmers always space less evenly is not retained. |
| Canonical versus forward orientation | Historical diagnostic preserved in audit | The historical closed k=21,s=11 maximum gaps of 33 canonical and 10 forward remain implementation-specific evidence. Current primary closed s=12 has a different nine-base bound. Results are not pooled. |
| Original robustness table | Corrected raw records existed, but display was removed | Supplementary S1a/S1b restore targets 0.18/0.10; S1c adds primary 0.21. Content/selected fractions, achieved densities, parameters and matching status are explicit. |
| Density-parameter sweep figure | Historical plot preserved locally | Not imported because orientation, span checks and frequency definitions differ. Corrected natural retention exists at selected settings, not across the full calibration grid. A new saved-point plot makes that limitation visible. |
| Matched-density conservation figure | Replaced by corrected content/selection figure | Figure 1 retained unchanged and interpreted explicitly for close variants and divergent relatives. |
| Omicron spatial map | Hardcoded historical settings and start-only checks corrected; RaTG13 panel added | Figure 2 retained with quantified regional versus genome-wide loss. Table S3 supplies denominators for all five methods. No unfinished spike statistics or clinical inference restored. |
| Short-seed specificity | Incorrect historical frequency interpretation corrected | Full-reference and selected-index frequency remain distinct. Low individual specificity does not imply failed collective recovery. |
| Group algorithms and contributions | Original implementations and provisional attribution preserved | No algorithm changes in this restoration. Human contribution confirmation remains pending. |

Preserving raw data alone does not preserve a scientific finding in the manuscript. This revision explicitly restores the close-versus-divergent comparison, density-dependent selection question, and spatial availability of surviving evidence.

## Historical spatial annotation

The original `seed_map.py` hardcodes minimizer w=10, closed s=11 and open s=16, alongside BPE. Its spike interval is 21563–25384 in one-based coordinates. The descriptive zero-based [22500,23000) bin lies within that interval, but this revision makes no gene-wide enrichment or clinical claim. The corrected map uses common primary configurations and full-span correspondence; its quantitative interpretation is by coordinate bin.

## Preservation and workflow status

Original artifacts, five scientific AI reviews and the prior editorial freeze remain preserved. The user's restoration request explicitly reopened that freeze. This is a local saved-evidence revision using research-plugin-orchestrator and ARS writing guidance. The historical native ARS round aborted at the Devil's Advocate table/parser boundary; no new native review or certification is claimed.
