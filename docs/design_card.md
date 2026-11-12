# Design card: tetrabin (binning-v2)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| MetaBAT2 | 0.286 | 0.286 |
| VAMB | 0.267 | 0.286 |
| SemiBin2 | 0.267 | 0.286 |
| QuickBin | 0.095 | 0.107 |
| CONCOCT | 0.308 | 0.286 |

MetaBAT2, VAMB, SemiBin2 and CONCOCT explain the largest share of this tool's components alone (0.286).

## Outside the library

RUS is 0.464: the slot-weighted share of this tool's components whose method no reference tool uses.

The reference tools score 0.429 to 0.714 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: MetaBAT2 0.429, VAMB 0.625, SemiBin2 0.438, QuickBin 0.714, CONCOCT 0.500. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.143, related_in_field 0.000, textbook 0.321, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| noise_model | `noise_model/depth_uncertainty/sampling_error_of_mean/delta_method_log` | textbook | Standard error of a mean and the delta method (standard statistics). | src/binner.cpp:642-642; src/binner.cpp:263-263 |
| noise_model | `noise_model/composition_uncertainty/length_dependent_variance/fixed_constants` | textbook | Multinomial sampling variance of k-mer frequencies falls with sequence length (standard statistics). | src/binner.cpp:638-638; src/binner.cpp:258-258 |
| distance | `distance/noise_normalised_statistic/variance_weighted_sum/additive_chi_square` | textbook | Chi-square type distance, squared differences divided by their variances (standard statistics). | src/binner.cpp:265-265; src/binner.cpp:263-263 |
| clustering_core | `clustering_core/graph_community_detection/modularity_optimisation/louvain` | published_in_field | COMEBin (Wang et al. 2024) clusters contig embeddings with Leiden (Traag et al. 2019); Louvain (Blondel et al. 2008) is the textbook method. | src/binner.cpp:750-750; src/binner.cpp:402-402 |
| refinement | `refinement/split/graph_bipartition/recursive_conductance` | textbook | Graph partitioning by conductance, spectral bisection (standard graph algorithms). | src/binner.cpp:591-591; src/binner.cpp:584-584 |

## Not measured

No unmapped items.

Slots in which the mapping found no component: auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: claude-sonnet-5-5, prompt version not recorded, 52 anchors checked against the source.
- Mapper: claude-opus-5-5, prompt version not recorded.
- Ontology: ontology_v2.yaml, version 2, sha256 5a37c13c698f.
- Reference library: binning_sota_v2 (MetaBAT2, VAMB, SemiBin2, QuickBin, CONCOCT).
- Prior-art file: prior_art_v2.yaml, version 2, status draft.
