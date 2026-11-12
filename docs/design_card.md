# Design card: stratagraph (assembly)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| metamdbg | 0.525 | 0.522 |
| metaflye | 0.320 | 0.256 |
| metaspades | 0.424 | 0.389 |
| myloasm | 0.654 | 0.711 |
| megahit | 0.599 | 0.456 |

myloasm explains the largest share of this tool's components alone (0.711).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 8 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.438.

The reference tools score 0.125 to 0.533 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: metamdbg 0.528, metaflye 0.429, metaspades 0.533, myloasm 0.398, megahit 0.125. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| read_error_handling | Long-read token chains are truncated at a hairpin turn inferred from opposite-orientation repeated tokens and anti-diagonal index sums within the same read. | No method fits literally: error_mode_avoidance is relevant, but chimeric_read_detection requires detection from overlaps of the read set and describes unrelated-sequence junctions, whereas this self-repeat test truncates an inverted continuation. |
| graph_model | Long reads become ordered homopolymer-compressed open-syncmer symbols, further hash-subsampled, and increasing-order de Bruijn graphs of symbol tuples reuse prior unitigs and observed transitions. | The sparse_de_bruijn_graph family fits, but its token-space method explicitly requires lists of minimizers, not open syncmers, and its other method requires a large-k base-space graph. The ordinary de_bruijn_graph family explicitly requires exact k-1-base overlaps. Changing only the variant to unlisted cannot repair these method-level mismatches. |
| coverage_model | Long reads are thinned using the minimum window-median syncmer multiplicity, retaining low-statistic chains and retaining higher-statistic chains by an inverse-abundance hashed probability with a length bias. | The read_set_balancing family fits, but its only method says a read is kept only if some k-mers are rare in reads seen so far. This uses whole-set multiplicities and can keep chains with high abundance throughout by probability, so neither a cutoff variant nor method/unlisted satisfies that literal requirement. |
| repeat_and_path_resolution | Short-read pair links choose a bijection between repeat flanks and replace the repeat unitig with one copy for each accepted route. | The paired_read_resolution family fits, but its methods describe edge-by-edge path extension or local assembly of mate-selected reads. This operation rewrites a repeat subgraph by flank matching and cloning; neither listed method describes it. |
| repeat_and_path_resolution | Reciprocal exclusive short-read pair links and compatible coverage nominate dead-end unitigs that are joined only after an exact terminal-overlap test. | No method covers pair-supported creation of an overlap join between disconnected graph ends. It is neither extension along existing graph edges nor local assembly, and scaffolding is explicitly inapplicable because the join adds no gap. |
| strain_and_variant_handling | The long-read correction procedure rejects peers with repeated absent solid query tokens between matched anchors before accepting insertion proposals. | No variant_separation method fits its role literally: it filters correction donors, not assembly-graph joins based on identified polymorphic SNP k-mers, and assigns no haplotype labels or phased sequences. This is a variant-compatibility aspect of the mapped overlap-consensus procedure, not a second correction component. |
| strain_and_variant_handling | Consensus recruitment ranks candidate contigs by collinear token support and prevents a read interval from being assigned to a lower-ranked candidate when its overlap with an accepted interval is excessive. | No method covers competitive donor-interval assignment for consensus. It does not phase reads at variant sites, label graph haplotypes, or reject assembly overlaps at polymorphic k-mers; limited interval overlap remains allowed and global fallback donors bypass the assignment filter. |
| consensus_and_polishing | Paths of syncmer symbols are converted to bases by recovering raw-read intervals for successive symbols and concatenating their consensus pieces, with terminal and circular-closing pieces handled separately. | The path_to_sequence family fits, but minimizer_path_base_reconstruction explicitly describes minimizer chains and joining bases from best-matching reads per chain. This instead reconstructs syncmer transitions using multi-donor consensus. Its POA consensus mechanism is mapped separately; no listed method describes the representation-to-base reconstruction role literally. |

Slots in which the mapping found no component: sequence_overlap_detection, coverage_model, scaffolding.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 799 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 cc7de9fb3df4.
- Reference library: assembly_sota_v1 (metamdbg, metaflye, metaspades, myloasm, megahit).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
