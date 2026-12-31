# Family de novo SV and indel workflow

Run one family per manifest, including all siblings in the same run. The
workflow uses prepared caller, assembly and trio sequencing data. For the
allele models, read thresholds and promotion rules, see
[Evidence and interpretation](DENOVO_FEATURES.md#evidence-and-interpretation).

```bash
minisv denovo init --father dad --mother mom --child kid --child sib -o family.json
# Replace template paths with the input paths; remove unused optional inputs.
minisv denovo check -m family.json
minisv denovo run -m family.json -o results/run1 --workers 16 --error-rate 0.08
minisv denovo export -i results/run1/all_reviewed.jsonl -o results/run1/events.tsv
```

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

## Synthetic indexed example

From a source checkout with the package installed:

```bash
python -m tests.test_trio_pipeline demo
minisv denovo run -m demo/manifest.json -o demo-result --workers 1
python -m pytest -q tests/test_trio_pipeline.py tests/test_denovo_cli.py tests/test_trio_prepare_io.py tests/test_minimum_variant_length.py
```

The example emits one 50 bp parent-relative insertion. The integration
tests also realign synthetic reads with minimap2 at 30, 50 and 60 bp.
