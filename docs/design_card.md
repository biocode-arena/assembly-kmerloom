# Design card: kmerloom (assembly)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| metamdbg | 0.550 | 0.611 |
| metaflye | 0.396 | 0.444 |
| metaspades | 0.440 | 0.417 |
| myloasm | 0.292 | 0.417 |
| megahit | 0.700 | 0.583 |

metamdbg explains the largest share of this tool's components alone (0.611).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 2 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.167.

The reference tools score 0.125 to 0.533 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: metamdbg 0.528, metaflye 0.429, metaspades 0.533, myloasm 0.398, megahit 0.125. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| coverage_model | Long-read graph input is thinned using the segment's batch-estimated median k-mer abundance and a global base-weighted quality rank, with deterministic randomization within quality bins and a retention fraction inversely proportional to abundance. | The read_set_balancing family fits, but its only method requires retention from k-mers that are rare in reads seen so far; this batch quality-ranked cap can retain high-abundance segments and does not use that sequential rarity rule. Thus no family/method pair fits literally; neither median_cutoff nor percentile_cutoffs describes the retention decision. |
| graph_model | Long-read joining uses an auxiliary graph of oriented unitig ends connected by read-traversal links and selected reciprocal partners. | No graph-model family/method fits a unitig-end read-link graph: its vertices are not reads or read ends linked by pairwise overlaps, and it does not glue shared segments of aligned disjointigs. Its path-resolution operation is mapped separately as long_read_repeat_bridging; that mapping does not supply a valid graph-model node. |

Slots in which the mapping found no component: sequence_overlap_detection, strain_and_variant_handling, scaffolding.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 228 anchors checked against the source.
- Mapper: gpt-6, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 cc7de9fb3df4.
- Reference library: assembly_sota_v1 (metamdbg, metaflye, metaspades, myloasm, megahit).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
