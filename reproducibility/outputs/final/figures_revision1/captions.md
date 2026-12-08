## table01_configurations

Final full-reference configurations at the near-.21 budget. All methods use the forward strand. rho is selected occurrences per base; mean length and gap CV are occurrence/within-run summaries, and Max. gap is the largest gap between consecutive starts. KiB is the common compact serialized index size, not resident memory. BPE learned 950 rules from a 1024-rule request and has a separate 27.92 KiB model. Open and closed syncmers use k=21; closed selects endpoint offsets 0 and 9. Full-reference versus selected-index uniqueness is given in the source CSV and Table S1.

## figure01_natural_retention

Content survival (A) and survival with selection (B) across all 17 non-reference genomes at the final near-.21 reference-density budget. Five representative methods show BPE, the k=5 length control, k=21 minimizers and both k=21 syncmer types; intermediate k controls remain in the complete source table. Every point is an accession, with whole-seed eligibility inside paired terminal support and full-span alignment correspondence. Connecting lines aid reading and do not imply ancestry or independent biological replication. X axes are logarithmic; divergence includes internal substitutions and indels and is not simulated substitution probability.

## figure02_recovery_workload

Substitution-only source-offset recovery of 150-base fragments. A: unique correct maximum across five substitution probabilities, with Wilson 95% intervals over 1000 paired query families per condition. All eight final configurations are shown. B: at 20% substitutions, recovery versus unconditional mean feasible candidate offsets on a logarithmic x axis; horizontal intervals are family-bootstrap 95% intervals and vertical intervals are Wilson 95% intervals. Feasibility uses reference bounds, not truth; all families, including ties and failures, enter denominators. Intervals are per-estimand, not simultaneous. Candidate counts measure workload and do not establish complete mapping accuracy or runtime.

## figure03_paired_map

Selected-seed loss in Omicron PZ765866.1 and RaTG13 MN996532.2 at the final near-.21 reference-density budget. Each cell shows the fraction of eligible baseline seeds lost in a 500-base reference bin, using full-span exact correspondence and aligned terminal support. Five rows show BPE, minimizers k=21, open and closed syncmers k=21, and minimizers k=5. Upper black tracks mark substitutions; lower teal tracks mark internal indels. Terminal reference sequence without alignment support is shaded grey; bins with no eligible seeds are light grey. Coordinates are zero-based. The full paired content/selection map appears in Figure S3.
