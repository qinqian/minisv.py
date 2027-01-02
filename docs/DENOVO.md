# Family de novo SV and indel workflow

Run one family per manifest, including all siblings in the same run. The
workflow uses prepared caller, assembly and trio sequencing data. For the
allele models, read thresholds and promotion rules, see
[Evidence and interpretation](DENOVO_FEATURES.md#evidence-and-interpretation).

For reads-only TR genotyping see [Native TR input](#native-tr-input).

```bash
minisv denovo init --father dad --mother mom --child kid --child sib -o family.json
# Replace template paths with the input paths; remove unused optional inputs.
minisv denovo check -m family.json
minisv denovo run -m family.json -o results/run1 --workers 16 --error-rate 0.08
minisv denovo export -i results/run1/all_reviewed.jsonl -o results/run1/events.tsv
```

## Native TR input

Install the [optional consensus wheel](../native_tr/README.md) for native
genotyping. The default TRGT workflow has no dependency on this wheel.
For each child, prepare a plain candidate VCF from the same reference and
indexed trio BAMs used for family review. Use the final phase-tagged BAMs
when available. The upstream TR path does not read parental assemblies.
Existing C3 and parental review inputs still apply downstream.

Start with a family manifest containing the reference, father, mother and
children with their sample and BAM fields. For each native child add
`"native_vcf": "kid.native.vcf"`, using that child's own output path.
Remove `candidate_vcf`, `local_directory`, `trgt_signal` and the family
`trgt_directory`. Use `candidate_vcfs` for additional non-TR caller files.
Keep any precomputed `c3_vcf` and its matching original structural inputs.
If you have no precomputed C3, supply the ordinary parent alignment or
assembly inputs described below.

For a native family you can enable `"supplemental_review": true` in the final
manifest. This is off by default. Supply a native VCF for every child, set
`minimum_variant_length` to 30, and run with error rate 0.08 and both strict
policies. Include all siblings in the family manifest.

* An otherwise unresolved 50–50,000 bp reference insertion with only a
  parental coverage flag can pass after two additional window geometries
  independently satisfy the same reviewer. The windows can share reads.
  Each parent needs at least ten distinct spanning molecules and two
  distinguishable paths supported by disjoint sets of at least three
  molecules each. The insertion, junction checks and other vetoes stay fixed.
* For a high-confidence local allele, each flank must identify the same
  unique transmission against every competing path. Each comparison needs
  two or more linked SNPs at least 50 bp apart on each side, with both
  strands represented. The other child allele must match its parent exactly.
  A length change must pass raw-read and family review again. A direction
  conflict, a shared sibling allele or inconclusive evidence keeps the
  original calls. There is no promotion of rejected local calls.

Changed records carry `supplemental_review.rule`, `original_records` and
either the passing windows or the selected path and marker positions.
Use the outer record for counts. The original discovery files keep the
initial IDs and lengths. A length correction can cross the 50 bp boundary.

Supply a BED file of callable, non-complex autosomal TR intervals. Use
unique zero-based, half-open intervals with an upstream anchor, matching
the FASTA and BAM contigs. The first three columns are required. The
caller does not generate an exclusion mask. The current implementation
fetches indexed BAM windows per locus. The preparation command scans
only the supplied intervals, requires an unused .vcf path and publishes
after validation. The family command processes all children together.

```sh
minisv denovo prepare-native -m family.json --child kid --catalog callable.bed -o kid.native.vcf
minisv denovo check -m family.json
minisv denovo run -m family.json -o run-native --workers 4 --error-rate 0.08
minisv denovo export -i run-native/all_reviewed.jsonl -o run-native/events.tsv
```

Candidate nomination starts at 30 bp. Family review defaults to 50 bp.
Set `minimum_variant_length` to 30 explicitly to include 30–49 bp indels.
The VCF is an internal, sites-only candidate format. POS is the first
catalog base in one-based coordinates. END is POS for INS and the catalog
end for DEL. TRID retains the full zero-based interval. SVLEN is the
signed child minus parental length for a candidate hypothesis. Origin is
unresolved. TR_ROUTE distinguishes adaptive and supplemental discovery.
RNAMES contains separately percent-encoded supporting molecule names.
The reader checks the generated schema, ordered trio identifiers, reference
URI, contig lengths, REF, signed length, support and encoding. Preserve
the generated header and identifiers. Regenerate older experimental
files that lack the discovery route or trio binding.

Native input always recomputes local models and uses full BAM evidence.
It does not use TRGT-trimmed read diagnostics or an old native cache.
The consensus model and transmission tests use the same family review
and tier thresholds. Check the native backend and input digests in
`provenance.json`. Use outputs only after status reaches COMPLETE.

## Optional: reuse parental phase tags

If a parent has an untagged alignment and a separately phased BAM of **the
same reads from the same sample and reference**, prepare a new family manifest
before running discovery. This command copies existing HP/PS observations
without inferring haplotypes. For example, use the refined BAM produced by LongcallD
with `--refine-aln`. Supply only the parent(s) that need tags.

```bash
minisv denovo prepare-phase -m family.json -o prepared \
    --father-phased dad.refined.bam --mother-phased mom.refined.bam
minisv denovo check -m prepared/family.json
minisv denovo run -m prepared/family.json -o results/phased --workers 16
```

Use a new output directory, absolute input paths or the same working directory
throughout, and candidate inputs plus an indexed TRGT directory. A cache-only
manifest cannot be used. The new manifest keeps supplied C3 calls and drops
local caches so both windows are evaluated on the new BAMs. For
a paired comparison, use `--recompute-local` on the original run as well.

Both BAMs must declare the parent in their read groups and agree on contig
names, order and lengths (and reference checksums when present in both).
Each alignment must have one valid `RG:Z` tag or belong to a single-group
BAM if the tag is missing. A donor must carry exactly one integer HP (1 or 2)
and one nonnegative integer PS. Multiple primary donors for a molecule
leave it untagged.

The two primary alignments must match in read name, read group, sequence,
strand and reference span, with MAPQ 20–254 on both. The refined CIGAR may
differ. Hard clips, internal soft clips, skipped reference segments,
out-of-bounds spans, missing names and duplicate or QC-failed records
are ineligible. The output keeps the original alignments.

Preparation stops if a selected original BAM already contains HP or PS,
if a usable donor has multiple original primary records, or if no tags
transfer for a selected parent. A second original primary still counts
at low MAPQ or under a CCS/subread alias of the same PacBio molecule.
All selected parents must finish before the new directory is published. See
`phase.json` for per-parent counts. Allow temporary disk space for a
molecule index and the new indexed BAMs.

The default workflow and confidence thresholds are unchanged. Transferred tags
are not independent evidence of parental absence. Unresolved-origin promotion
still requires two distinct compatible molecules per parental haplotype in
each window within a common phase set for each parent.

## Inputs

Use absolute paths, or run all commands from the same working directory.
Supply an indexed reference FASTA and distinct indexed HiFi BAMs for both
parents and every child. Sample names must agree with BAM read groups when
present. The default minimum length is 50 bp. Set
`minimum_variant_length` to 30 to include 30–49 bp indels. Use the same
threshold for any precomputed C3 data.

- **Candidate inputs:** per child, supply `candidate_vcf` or
  `candidate_vcfs` (biallelic INS/DEL with SVTYPE, SVLEN and RNAMES; DEL may use END)
  and/or a TRGT-denovo `trgt_signal` TSV. Catalog loci require
  `trgt_directory` with indexed `SAMPLE.sorted.vcf.gz` and
  `SAMPLE.spanning.sorted.bam` files. Keep the catalog bounds in TRID
  (e.g. `chr1_300_400_demo`) or supply the catalog interval in POS and END.
- **C3:** supply four `parent_assemblies` FASTAs in paternal then maternal
  haplotype order and minimap2 2.31 with `--ds` support. Alternatively use
  a per-child `parent_paf` with its optional matching `parent_gsv`, or a
  filtered `c3_vcf` to skip alignment and filtering. A C3 pass alone is
  not a high-confidence call.
- **Local replay:** set each child's `local_directory` to a nonempty
  directory of F03 JSON files with the original trio BAM paths. Pair this
  with `c3_vcf` for replay without caller inputs. Use
  `--recompute-local` with candidate inputs and TRGT files if inputs changed.
  A new run with no catalog loci can still review reference-relative events.
- **Insertion review:** provide `parent_haplotype_alignments` with F0,
  F1, M0 and M1 entries. Each needs an indexed haplotype `fasta` and its
  assembly-to-reference `paf` with cs tags. Missing projections cannot
  establish parental absence. HP/PS tags are not required for ordinary
  review. F05 requires the marker and sequence evidence described in
  [the feature guide](DENOVO_FEATURES.md).

For INV, DUP and BND, see [structural junction review](STRUCTURAL.md).
Both fresh inputs and callers supplied alongside cached C3 records are
screened for these events. Use `minisv denovo structural` for a standalone run.

## Review and output

F03 reviews parental allele changes and checks siblings before assigning
tiers. Its unresolved-origin route reopens TRGT data at 0.08 and applies
only to eligible autosomal SVs. F04 reviews reference-relative deletions
and insertions; F05 uses linked family evidence for eligible short repeat
insertions at 0.08. Local links express compatibility, not identity.
Different deletion intervals remain distinct. Parent-relative length
changes are not reference-relative VCF alleles.

The workflow counts concrete reference insertions once per child, contig,
VCF position and complete REF/ALT pair (ignoring DNA letter case). It
does not merge shifted breakpoints or different equal-length sequences.
Each C3 representation is reviewed before combining its source IDs.
Concordant results retain all `c3_event_ids` and `c3_record_ids` without
adding read counts. Conflicts retain the per-source `representation_reviews`,
carry `C3_REPRESENTATION_CONFLICT` and cannot be high confidence.
The original C3 evidence and `c3_representations` remain available;
`c3_only_reviewed`, tier files and export count the combined results.
Re-run the family workflow for older results; export alone does not
recompute evidence or reconcile duplicate records.

Use a new output directory. Check `status.json` for `COMPLETE` before
consuming results. `discovery/` contains the complete local and C3 evidence,
including records outside INS/DEL review. `all_reviewed.jsonl` is partitioned
into `high_confidence_candidates.jsonl`, `review_required.jsonl` and
`insufficient_or_conflicting.jsonl`. Coordinates are zero-based, half-open;
insertions use a boundary. `origin_review.jsonl` and `repeat_review.jsonl`
preserve the evidence for special review routes. `summary.json` counts
reviewed records, not benchmark loci. `provenance.json` records the manifest
and module hashes.

## Optional site view

For one completed family run, group high-confidence INS and DEL records
for display. Use the same indexed FASTA as the review and a new output path.

```bash
python -m minisv.trio_site_report results/run1/all_reviewed.jsonl ref.fa sites.jsonl --dataset run1
```

The command leaves the original tiers, support counts and exports unchanged.
Each eligible input appears once in `source_records`. The output contains
the same sensitive sequences and read names as the input.

Records must agree on family, child, contig, exact start and direction.
A pair needs at least three shared independent child molecules. Local calls
must share a TR interval, child model, sequence and molecule set. Reference
insertions need matching 200 bp flanks and equal molecule sets within that
branch. A cross-branch link needs more than half of the smaller set in common.
For pairs involving a reference insertion, the edit distance on a common
reference span must be at most 8% of the smaller change. Reference deletions
stay separate. If a connected group lacks even one pairwise link, all its
members stay separate with `AMBIGUOUS_LINK`.

Only local alternatives can span both 30–49 bp and 50–50,000 bp bands.
`representative_by_band` gives one record ID per band in stable order
(basis, absolute length, event ID). Records outside those bands stay separate.
A representative selects a display row only. Inspect `source_records` for
all alternatives and use `origin_ambiguous` and `length_ambiguous` for local
uncertainty. Site IDs depend on the dataset label and group membership.

## Synthetic indexed example

From a source checkout with the package installed:

```bash
python -m tests.test_trio_pipeline demo
minisv denovo run -m demo/manifest.json -o demo-result --workers 1
python -m pytest -q tests/test_trio_pipeline.py tests/test_denovo_cli.py tests/test_trio_prepare_io.py tests/test_minimum_variant_length.py
```

The example emits one 50 bp parent-relative insertion. The integration
tests also realign synthetic reads with minimap2 at 30, 50 and 60 bp.

### Independent evidence in family review

These checks also run with the optional assembly checks disabled.

* One alignment supplies at most one unambiguous HP/PS pair. A duplicated
  tag cannot supply a missing haplotype. The two-molecule threshold per
  parental haplotype in both windows still applies to unresolved-origin
  promotion only.
* C3 expects biallelic indels with a single nonzero integer `SVLEN` and
  distinct INFO keys. It excludes MAPQ 255 and competing spanning primary
  alignments of the same PacBio molecule, even when a CCS/subread alias is
  missing from the caller list or below the quality cutoff. Internal soft
  clips, hard clips and alignments extending past the contig cannot vote.
* In local and C3-only review, `NONINDEPENDENT_MOLECULES` prevents aliases
  from establishing independent depth. Child support in the local tier
  check must include both strands and agree with the distinct molecule
  names. A missing parental sequence or duplicate primary in the short
  junction check leaves an unresolved observation.

### Optional C3 deletion check

Set `"c3_equivalence": true` in the family manifest. The default is false.
For fresh C3, provide `parent_haplotype_alignments` for F0, F1, M0 and M1.
Use indexed FASTAs and primary PAF alignments to the same reference with
a single `cs:Z` tag. When generating alignments, list the same FASTAs in
`parent_assemblies` in that order. The child-to-parent GSV must identify
the parental contig and give the homologous sequence and query offsets.

For ordinary autosomal reference deletions of at least 30 bp, both
breakpoint representations must produce the same sequence on the
reference and the projected parental contig. The projection must agree
at both outer anchors and at both ends of the ambiguous interval.
Verification needs at least three independent child molecules, both
strands and 200 bp anchors. The configured minimum count still applies.
A prior pass that depends on unresolved long homology can be held.
Inspect `route`, `original_matches` and `sequence_check` in
`locus_C3.audit.tsv`. The VCF preserves the original caller fields.

A supplied `c3_vcf` skips generation and cannot recover missing calls.
The final deletion reviewer still checks equivalent parental junctions
when this option is on. Before assigning high confidence it checks the
50 bp and 200 bp windows at alternative cuts. Matches are vetoes only.
See `parent_placement_check` for `equivalent_matches` and the zero-based
cut coordinates. An equivalent range that reaches the edge of the
200 bp template remains unresolved. Passing C3 alone cannot grant high
confidence.

### Optional parent-path check for reference insertions

Only ordinary autosomal reference insertions of at least 50 bp held
solely for unresolved parental paths at rate 0.08 are eligible. Linked
or overlapping local events block a retry. This check is independent of
`c3_equivalence`. Omit `multipath_catalog` to leave it disabled.

From a source checkout with MiniSV installed and a C++17 compiler, build
a catalog on the same uncompressed FASTA used for review. Supply one or
more candidate VCFs or previous `c3_audit.json` files.

```sh
c++ -O3 -std=c++17 scripts/count_anchors.cpp -o count-anchors
python scripts/build_anchors.py --counter ./count-anchors ref.fa anchors.json calls.vcf.gz
```

Set `multipath_catalog` to the absolute path of the new JSON file. The
counter scans both orientations of the entire reference for candidate
31-mers. Rebuild after changing the FASTA, its index or the set of sites.
Use a new output path. The review checks the FASTA path, size, modification
time and SHA-256 digests of the FASTA, FAI and counts. Older experimental
catalogs without these digests must be rebuilt. Use trusted inputs.

For an ambiguous parent the 1 kb core on each side must agree across
paths. Two different 6 kb flanking paths need separate sequence markers
and support in one phase set. Each haplotype needs three molecules and
both orientations, with at least ten across the pair. Marker offsets
must agree within 2% of the distance from the cut. The original insertion
review runs again on the selected PAF rows. A shared sibling insertion,
a matching parental junction at any equivalent cut or an inconclusive
junction check prevents promotion. Three independent child molecules
in both orientations must span both exact junctions on one background
within a single C3 record. See `path_resolution` for the previous
decision, phase evidence, selected source and matching molecule names.
