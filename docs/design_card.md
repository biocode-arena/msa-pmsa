# Design card: pmsa (msa)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| muscle | 1.000 | 1.000 |
| famsa | 0.154 | 0.167 |
| mafft | 0.457 | 0.583 |
| clustalo | 0.465 | 0.667 |
| kalign | 0.370 | 0.417 |

muscle explains the largest share of this tool's components alone (1.000).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 1 unmapped item as explained gives RUS 0.000; counting it as unexplained gives 0.143.

The reference tools score 0.083 to 0.357 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: muscle 0.083, famsa 0.321, mafft 0.333, clustalo 0.357, kalign 0.250. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| iterative_refinement | For more than two sequences, the code repeatedly chooses a random nonempty bipartition, removes all-gap columns from each subgroup, realigns the subgroup profiles using fixed posterior matrices, and replaces the current alignment unconditionally. | No family/method fits literally: sequence_set_realignment/bipartition_realignment is the nearest method and random_cut matches the partition choice, but the method requires keeping the result if the score improves, whereas the extraction explicitly reports unconditional replacement with no score comparison. Its unlisted variant cannot remove that method-level requirement. stochastic_search also requires a fitness or acceptance rule and neither listed stochastic variant describes this loop. |

Slots in which the mapping found no component: sequence_weighting, iterative_refinement, auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 250 anchors checked against the source.
- Mapper: gpt-6, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 0f6b59f18406.
- Reference library: msa_sota_v1 (muscle, famsa, mafft, clustalo, kalign).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
