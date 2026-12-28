# Structural junction review

```bash
minisv denovo structural --manifest family.json --output results/structural1 --workers 16 --rate 0.08
```

The manifest needs `reference`, `father`, `mother`, and `children`. Each member
has `sample` and an indexed `bam`; each child has `candidate_vcf` and/or
`candidate_vcfs`. All paths are explicit. These are caller inputs, not truth
coordinates. Reuse original caller VCFs to recover BND records removed by older
adapters. The full `denovo run` command also invokes this reviewer automatically.
No TRGT, parental assemblies, or C3 cache is required by the standalone command.
Structural review reads indexed BAMs directly; caller RNAMES are not required.
When reusing an INS/DEL C3 cache, also provide the original caller VCFs in
`candidate_vcfs` to recover structural records absent from the cache. INV and
DUP use the larger of 50 bp and `minimum_variant_length`. A BND describes an
adjacency rather than a length and does not use this cut-off.

Set `structural_exclude_bed` to a BED mask on the same reference (for example
`data/chm13v2.cen-mask.bed`). Nonautosomal events are excluded. For intrachromosomal
events, overlap of the breakpoint span with this BED excludes the event; for
interchromosomal events, each endpoint is checked. Without an explicit mask,
autosomal centromeric intervals are not excluded automatically.

## Models and evidence

* INV: both reference-relative inversion junctions must be reproduced.
* DUP: test the tandem-duplication junction. A symbolic DUP does not identify
  the destination of a dispersed copy; copy-number and destination evidence
  remain unresolved.
* BND: parse all four bracket orientations using zero-based interbase positions.
  Canonical endpoint pairs deduplicate exact reciprocal records. Mate links must
  resolve within the same source and geometry. Caller IDs survive preparation.
  Inserted sequence or complex BND anchors are explicitly unresolved.

Each junction joins 200 reference bases from each retained side. The reviewer
extracts complete available primary/supplementary read sequences near endpoints,
requires 20 <= MAPQ < 255, excludes secondary/duplicate/QC-failed records, and
counts query names once per junction. Missing sequences, ambiguous orientations
and multiple names for a single PacBio molecule prevent promotion.
It compares both sequence orientations using
semi-global edit distance. Alternative-specific evidence requires edit rate
<=0.08 (configurable) and at least 10 edits of advantage over both reference
contexts. Child evidence needs at least 3 molecules and both sequence orientations.
Both parental reference contexts need at least 10 specific molecules per parent;
any parental alternative support is a conflict. Low-discrimination junctions,
imprecise breakpoints, and exact junctions shared by siblings retain explicit flags.

The current model is experimental: junction support alone does not establish
parental haplotype callability or an independently validated de novo mutation.
Default `audit` mode assigns REVIEW_REQUIRED to an eligible structural candidate.
Only explicit `strict_v1` permits HIGH_CONFIDENCE_CANDIDATE. In either mode,
conflicts or missing evidence yield INSUFFICIENT_OR_CONFLICTING_EVIDENCE.
This policy does not change INS/DEL tiers.

## Outputs and reproducibility

`structural_input_records.jsonl` (standalone) or `structural_pending.jsonl`
(full pipeline) preserves input records. `structural_reviewed.jsonl` contains
junction models and molecule names for each family member. `structural_unresolved.jsonl`
retains unsupported and out-of-scope records (the standalone command also
records excluded FILTER values; the integrated workflow selects PASS or .).
Exact canonical junction
geometry is deduplicated; nearby breakpoint representations are not fuzzy-merged.

Balanced events use `delta: null`; BND also has `length: null`. Use `junctions`
for both chromosomes, positions and retained sides rather than interpreting
`start/end` as a single genomic interval. `variant_class` identifies structural
events; it does not represent independent de novo confirmation. TSV exports
include JSON-encoded `junctions`, `parent_topology` and `structural_eligible`.

`summary.json`, `status.json` and `provenance.json` record counts and run inputs.
Output directories must be new. Synthetic tests cover orientations, paired BND
identity, inherited events, missing parent coverage, incomplete inversion support,
region masks, parser boundaries, gzip, and integrated INS/DEL nonregression.

## Optional strict structural candidate policy

Set `structural_confidence_policy` to `strict_v1` in the manifest to enable the
new high-confidence candidate gates. The default `audit` mode reports eligibility
without promoting structural events. Neither mode yields a calibrated posterior
probability or independent experimental confirmation.

All existing conflict flags remain blocking. In addition:

* Each child junction needs at least 3 sequence-specific molecules with consistent
  primary/SA split topology and both physical sequence orientations. Each aligned
  segment needs 20 <= MAPQ < 255 and at least 100 aligned bases (M, = or X).
  At least one segment must come from the BAM, not just an SA entry.
  Endpoint differences and
  read-coordinate junction gaps are each bounded by 50 bp; segment orientations
  must face the same physical junction and full read lengths must agree.
  In forward read coordinates, both split edges must be within 50 bp of
  the same best sequence match midpoint and agree with its orientation.
* At each parental endpoint, a continuously reference-aligned 400 bp context must
  have at least 3 reference-specific molecules for each HP=1 and HP=2 within one
  nonnegative integer PS block. Missing HP/PS or partial phase coverage is
  unresolved, not negative. Adjacent M, = and X operations count as one
  continuous alignment; an insertion, deletion or reference skip inside the
  context interrupts it. This gate applies only to structural candidates.
* BND mate links must be reciprocal within the same source and geometry. This
  establishes a novel adjacency candidate, not an entire balanced translocation.
* Tandem DUP additionally needs a >=1 kb interval. Five internal 200 bp windows
  and six flanking 200 bp windows measure MAPQ>=30 primary aligned-base depth.
  All windows need >=10x, and within each window group max/min depth must be <=1.6.
  The median internal/flanking ratio must be 1.25–1.8 in the child and 0.8–1.2
  in each parent. Smaller or dispersed duplications remain unresolved.

These versioned thresholds are conservative candidate heuristics, not calibrated
copy-number likelihoods. `structural_confidence` retains split-read names,
parental HP/PS evidence and dosage windows. Existing parent target support,
imprecise breakpoints, sibling sharing and non-discriminating sequence never
become high confidence merely because the added checks pass. Independent real
positive controls and sensitivity/false-positive calibration remain necessary.

## Structural review v1 workflow contract

The checks include candidate normalization and scope audit, child junction
sequence review, child split topology, parental target topology, parental phased
callability, type-specific dosage/mate checks, sibling conflict review, and final
classification. These gates are cumulative; a later pass never clears an earlier
conflict. No truth-guided rescue or automatic investigation of unresolved loci
is performed by this workflow.

Parental target topology is now part of both `denovo run` and `denovo structural`.
`parent_topology_reviewed.jsonl` and each event's
`structural_confidence.parent_topology` preserve read names, matching segments,
orientation, query gaps and whether support originates from SA tags or actual
BAM records. Summary files count these classifications:

| Classification | Meaning and action |
|---|---|
| PARENT_STRUCTURAL_JUNCTIONS_SUPPORTED | One parent supports every required junction with at least three molecules and both sequence directions; block de novo promotion. |
| LIMITED_OR_PARTIAL_PARENT_TOPOLOGY | Some topology exists but molecule count, directions or junction completeness are insufficient; unresolved and blocking. |
| PARENT_SEQUENCE_ONLY_UNRESOLVED | Target sequence support has no matching split topology; unresolved and blocking, not parental absence. |
| NO_PARENT_TARGET_SEQUENCE_OBSERVED | No target sequence was observed; parental depth and phased callability gates still apply. |
| INCOMPLETE_PARENT_TOPOLOGY_REVIEW | Required junction evidence is missing; unresolved and blocking. |

The first three categories refine the existing PARENT_TARGET_JUNCTION conflict;
they do not remove it. Shared parental junctions establish adjacency evidence,
not complete inversion phasing, duplication dosage inheritance, or a fully
resolved balanced translocation. Sibling conflicts also invalidate strict
eligibility even when only one junction is shared. The default is `audit`;
`strict_v1` is opt-in.
