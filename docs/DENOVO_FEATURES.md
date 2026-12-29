# De novo feature review

TRGT candidate generation and read-local evidence form one feature. F01 and
F02 below name the two stages of the same review. Both expose Python APIs.

## F01: TRGT parental-allele candidate hypotheses

Modules: `trio_alleles.py`, `trio_prepare.py`.

`prepare_candidates(child, config, output)` accepts caller VCF paths in
`candidate_vcf` or `candidate_vcfs`. PASS records must be biallelic and have
one integer `SVLEN` and a comma-delimited `RNAMES` list. When supplied,
`SUPPORT` must equal the number of unique molecule names. Unsupported PASS
records raise an error containing the input path and record ID before results
are published. Input/output aliases, including hard links, are rejected.

TRGT input uses `trgt_signal`, `sample`, and `config.trgt_directory` containing
`<sample>.spanning.sorted.bam` and its index. The TSV requires `chrom`, `start`,
`end`, `trid`, `denovo_status`, `index`, `child_AL`, `father_AL`, `mother_AL`,
and `allele_origin`. Catalog intervals are zero-based and half-open. The child
`index` matches the zero-based BAM `AL` tag; resolved `F:1`/`M:1` parent indices
are one-based. `?` retains both parents' hypotheses. `F:?` and `M:?` retain the
respective parent's hypotheses with unresolved origin.

`minimum_variant_length` is inclusive and defaults to 50 bp.
`minimum_candidate_reads` defaults to two unique molecules. These are candidate
entry thresholds; downstream evidence review assigns confidence.

Generated TRGT records use symbolic INS/DEL alleles and `REF=N` for an unknown
reference anchor. `SVLEN` is child allele length minus parental allele length.
Each `RNAMES` element and `TRID` is percent-encoded and marked with
`MINISV_INFO_ENCODING=percent`. Consumers split the RNAMES list before decoding
each name. Unmarked input retains its literal strings, including percent signs.
The merged VCF preserves ALT/contig declarations and is coordinate-sorted.

## F02: Read-local C3 evidence and complete molecule extraction

Modules: `trio_locus.py`, `trio_io.py`.

`extract_candidate_reads` retrieves complete named molecules from the child
BAM. It scans for missing names if indexed retrieval is incomplete.
`filter_locus` projects each candidate onto the read using its CIGAR and
checks the query offsets of differences reported against parental assemblies.
By default, three distinct molecules must support the candidate locally.
Missing projections or alignments can leave evidence unresolved. A locus
pass alone does not confirm a de novo mutation.

## Reproduce the indexed example

From the repository root on Linux with Python 3.12 in a fresh environment,
run the following commands. Choose a new output directory for each run.

```bash
python -m pip install . pytest==8.3.5
python -m pytest tests/test_trgt_hypotheses.py tests/test_trio_*.py -q
python -m tests.test_trio_candidate_locus trio-example
python -m tests.test_trio_candidate_locus replay --inputs trio-example/inputs
```

The first example command generates the same synthetic fixture used in pytest.
The second reads the existing inputs. You can also unpack the Actions artifact
`trio-example` into `trio-example/` and run only the replay command.

| Example file | What to check |
| --- | --- |
| `inputs/signal.tsv` | F:1 gives 172 − 100 = +72 bp despite a mean read difference of 49 bp. |
| `inputs/kid.spanning.sorted.bam` and index | Indexed TR/AL selection excludes the other allele. |
| `inputs/caller.vcf` | A second insertion uses the same names and length at a different position. |
| `inputs/kid.bam` and index | Three complete 972-base molecules span both positions. |
| `inputs/parent.gsv.gz` | Simulated parental alignment differences at query offsets 250–322. |
| `expected/all_candidates.vcf` | Both candidates enter at the default 50 bp threshold. |
| `expected/locus.tsv` | Three local matches at the repeat and zero at the off-site control. |
| `expected/passed.vcf` | Only the F:1 candidate remains. |
| `inputs/boundaries/` | Indexed fixture from the original candidate preparation test. |
| `expected/min-30/` | Both +30 and −30 bp hypotheses and the 60 bp caller record remain. |
| `expected/min-31/` and `expected/min-50/` | Only the 60 bp caller record remains. |

This fixture supplies GSV evidence directly. It tests the candidate and
locus APIs without running assembly, alignment or biological validation.
Compare the parsed records because paths and compression headers may vary.
Separate tests in `test_trio_candidate_inputs.py` exercise ±30 bp thresholds
and a 60 bp caller record. The default SV cutoff remains 50 bp.

### Output integrity

Candidate and locus writers check aliases, including BAM indexes, and stage
results before replacing individual files. Parsing or extraction errors leave
prior results intact. Multiple renames do not form a crash-safe transaction.
Split `matching_read_names` on commas before percent-decoding each name once.
Duplicate and QC-failed alignments cannot supply locus support.

## F03 | Local trio alleles and full-read review

Use this Python API on a supplied set of diploid tandem-repeat loci. A positive
delta means the child sequence is longer than the candidate parental allele.
The inferred parental assignment can be ambiguous. Transmission scores do
not establish phase. The result is a candidate tier, not a confirmed mutation.

### Reproduce the synthetic trio

Run these commands from the repository root on Linux with Python 3.12 in a
fresh virtual environment. Use new output directories.

```bash
python -m pip install . pytest==8.3.5
python -m pytest tests/test_trio_local.py tests/test_trio_finalize.py tests/test_trio_review.py tests/test_trio_parent_genotypes.py -q
python -m tests.test_trio_review local-example
python -m tests.test_trio_review replay --inputs local-example/inputs
diff -u local-example/expected/review.json replay/review.json
```

The Actions artifact `local-trio-example` contains the indexed inputs and
expected review. Unpack it under `local-example/` to run just the last two
commands. The artificial child has one 150 bp allele and one 100 bp allele.
The best reconstruction pairs the longer allele with a 100 bp paternal
allele. Exactly three child molecules (two forward, one reverse) support
the +50 bp change. Each parent has 12 spanning molecules and zero target
matches. No HP or PS tags are required. The expected tier is
`HIGH_CONFIDENCE_CANDIDATE`.

### Input contract

| Input | Required content |
| --- | --- |
| Locus TSV | Header with child, father, mother, chrom, start, end, trid. Use three distinct sample identifiers. |
| TRGT directory | For each sample S, indexed S.sorted.vcf.gz and S.spanning.sorted.bam. |
| TRGT record | One PASS or unfiltered TRID at the supplied zero-based half-open interval. VCF POS equals start because REF includes a left anchor. The child requires complete, consistent diploid GT and AL. Parental requirements are described below. |
| BAM manifest TSV | Header with sample and bam. Use one distinct full-read BAM per sample and its index. Relative paths use the working directory. Verify sample identity externally when read groups lack SM. |
| Reference | Indexed FASTA in the same coordinate system as the VCF and BAM files. |

### Run on one family

```python
from pathlib import Path
from minisv.trio_local import run_loci
from minisv.trio_review import assign_tiers, review_cache

run_loci("trgt", "loci.tsv", "local", bam_manifest="bams.tsv")
events = []
for path in sorted(Path("local").glob("*.json")):
    events.extend(review_cache(path, "ref.fa", rate=0.08, minimum=50))
reviewed = assign_tiers(events)
```

`run_loci` writes one JSON cache per child and TRID. Preserve the full BAMs
at their recorded paths and regenerate caches when inputs change. Omitting
the BAM manifest yields a diagnostic comparison only. Trimmed forward TRGT
reads with TR and FL tags are summarized separately from the raw BAMs.
The local and sweep writers require fresh destination directories.

### Evidence and interpretation

1. Compare child and parental sequences by global edit distance. Retain all
   tied minimum-cost transmissions and group by child sequence and signed
   length delta within a sample and locus. Equal-length heterozygotes keep
   both sequences. The minimum absolute delta is inclusive.
2. Project full reads with MAPQ 20–254 and 50 bp of additional span.
   Exclude secondary, supplementary, duplicate, QC-failed and hard-clipped
   alignments. Repeated eligible primary names are ambiguous. The child
   model must be a closest match at the selected error rate and beat all
   parental models by at least 10 edits on at least three child molecules.
   Require at least ten spanning molecules in each parent and no parental
   target match. A tie for the closest target still counts in a parent.
3. Recompute support with 200 bp of reference on each side. Count edits
   across the extended sequence and normalize by the projected read length
   minus the reference flanks (minimum denominator one). Require both child
   strands, adequate parental depth and at least three discriminating reads
   per distinct parental allele. When a parent has two distinct sequences,
   require a five-edit advantage over the alternative.
4. Assign tiers together across siblings. Single-strand evidence or an exact
   sibling match triggers review. Unresolved origin normally triggers review,
   with the narrowly defined exception below. Inadequate parental
   coverage, failed local rules, unresolved flanks, parental target support
   or unvalidated ploidy block high confidence. The high-confidence tier
   is restricted to human autosomes.

### Novel allele with unresolved parental origin

At rate 0.08 a parent-relative autosomal INS or DEL of at least 50 bp
can pass when only the originating parent is unknown. No short indel or
reference-relative event uses this path. Keep the indexed TRGT files
available at the cache's source directory, or supply `trgt_directory` to
`review` or `review_cache`. If the TRGT inputs cannot be read or validated,
the case stays under review. Re-run the local analysis if the inputs changed.

The reviewer reloads diploid models, enumerates all tied best transmissions,
and rechecks the indexed BAMs. Each explanation must change exactly one
allele from the same precursor to the same target by the same signed delta.
The unchanged allele must match exactly; no parental allele may be the target.
For each other transmission that changes only the target and leaves the
second child allele identical, check the signed length even when the edit
cost is higher. Every called parental sequence must already pass the
discriminating-read check. A different sign or magnitude keeps the candidate
under review (`COMPETING_SIGNED_DELTA`); retain the observed child evidence.

Only for unresolved-origin promotion, require **at least two distinct
compatible molecules per haplotype** (HP1 and HP2) for each parent in
each window. For a given parent, the same nonnegative integer PS must
meet this threshold in the core and extended windows. The parents may
have different PS values. Do not pool counts across phase sets or windows.
Each window still needs both strands across the parent's reads. Compatibility
uses that parent's models at 8%, discounting the added 400 bp in the extended
denominator. Untagged reads cannot fill a missing copy. Insufficient phase
depth alone keeps the event in `REVIEW_REQUIRED` with the counts preserved
in `origin_review.parent_phase`. Missing sequence, ambiguous primary
molecules or repeated PacBio molecule IDs also block promotion.
At least three target molecules on both strands
combined must support both windows and represent at least 20% of the
extended child depth; require three separate reads favoring the other allele.

Call `assign_tiers` on the entire family after review. Pass additional local
records (including non-passing siblings) via `sibling_events` with the same
family IDs. Only then can a candidate carry the evidence route
`LOCAL_NOVEL_ALLELE_ORIGIN_UNRESOLVED`. The event keeps `origin_ambiguous`,
`original_strict_tier`, `original_strict_flags` and an `origin_review` audit
with status, reasons, shared names, depth, other-allele support,
`single_change_deltas` and per-window `parent_phase` counts by PS and HP.
Re-run review before tiering older saved audits. This is
not a parental assignment. Run the indexed regressions with
`python -m pytest tests/test_trio_origin_review.py -q`.

For a separate threshold sweep, call `minisv.trio_finalize.run(manifest, output)`
with a JSON manifest such as
`{"samples":[{"sample":"kid","local_directory":"local"}]}`. Each directory
must contain only that child's caches. Defaults are 5%, 6% and 8% with
16 workers. The optional `c3_audit` path supplies JSON representations
with sample, chrom, type, positive length, overlapping_local_loci, event_id,
record_ids and records containing names. Compatibility requires the same
sample, locus, chromosome and type, a length ratio of at least 0.5 and at
least two shared child-specific names across the rates. This annotation
never promotes an event. The sweep's `RULE_PASS` files precede flank review.

### Incomplete parental genotypes

Both parents need two called GT copies, consistent AL lengths and all
corresponding sequence models to pass local review. A homozygous call
such as `1/1:100,100` has two copies but one distinct sequence for read
counting. Depth on the observed copy of `1/.:100` cannot exclude inheritance
from the missing copy. Only observed alleles enter diagnostic comparisons.

Such events carry `INCOMPLETE_PARENT_GENOTYPE` and the affected roles
(`F`, `M`) in `incomplete_parents`. They remain in `all_local_events.jsonl`
as `REVIEW` and require review even with strong read support. Other conflicts
may further lower the tier. Without any possible transmission the sweep
records a locus warning in `provenance.json` instead of inventing an event.
Regenerate caches lacking parental GT or indexed allele records before
interpreting high-confidence calls.

Run `python -m pytest tests/test_trio_parent_genotypes.py -q` to compare
the indexed +60 bp example against its complete homozygous control.

## F04 | Reference-relative deletion and insertion review

Use these Python functions on C3 records that have already passed read-local
filtering. Supply one family at a time. They return dictionaries and open
indexed inputs for reading. They do not generate caller records or run the
end-to-end pipeline.

### Inputs and API

Each record has a child `sample`, `chrom`, zero-based VCF anchor `pos0`,
`type`, positive absolute `length`, `basis="REFERENCE"`, `event_id` and
`record_ids`. Use `compatible_local_event_ids` for links from the F03 sweep.
Pass the original `ref` and `alt` strings. A symbolic `<DEL>` may use a
single anchor or N. A concrete DEL retains the left anchor. A concrete
INS extends REF with the inserted sequence. Symbolic INS cannot pass.

```python
from minisv.trio_c3_only import group_calls, review_deletion
from minisv.trio_insertion import review_insertion

bams = {"C": "child.bam", "F": "father.bam", "M": "mother.bam"}
haps = {k: {"fasta": f"{k}.fa", "paf": f"{k}.paf"}
        for k in ("F0", "F1", "M0", "M1")}

def review_records(records, minimum=50):
    records = list(records)
    for group in group_calls(records, minimum=minimum).values():
        yield review_deletion((group, "ref.fa", bams, 0.08, "family"))
    for row in records:
        if (row["type"] == "INS" and row["basis"] == "REFERENCE"
                and row["length"] >= minimum):
            yield review_insertion((row, "ref.fa", bams, haps, 0.08, "family"))
```

The dispatch cutoff is inclusive. Use 50 bp for SVs or 30 bp to include
30–49 bp indels. The low-level review functions accept events from 30 bp.
Supply three distinct indexed BAMs, an indexed reference FASTA and, for
insertions, four indexed parental haplotype FASTAs with assembly-to-reference
PAFs containing minimap2 `cs:Z:` tags. Verify parental roles and assembly
provenance externally. BAM sample tags, when present, must identify distinct
samples and agree with the child ID. A missing index is an input error.

### Evidence and limitations

* DEL grouping combines only the same child, chromosome and exact deleted
  reference interval. Each allele must pass the FASTA check before scoring.
  Nearby intervals (both breakpoints within 20 bp and length ratio at least
  0.8) produce separate jobs. Pass each group returned by `group_calls`
  intact to `review_deletion`. To separate competing deletions, at least
  three child reads across both strands must favor the proposed template
  by ten edits over every neighbor in the same reference window. Otherwise
  retain both representations for review with `POSSIBLE_C3_DUPLICATE`.
  An F03 association sets `POSSIBLE_LOCAL_DUPLICATE` on the linked interval
  and preserves its IDs. A shared read or a similar length cannot establish
  identity between reference-relative and parent-relative calls.
* DEL parental review reports spanning and informative depth separately.
  The primary comparison uses 200 bp on each side. A second comparison
  projects each full-window parental read with 50 bp per side to
  isolate the junction from nearby variation. It uses the same error limit
  and can only block confidence. See `breakpoint_target_names` for additional
  matches. Each parent needs ten informative molecules and at least three
  reference-specific reads. Unresolved reads cannot fill the depth minimum.
  Even one unresolved read favoring the deletion by ten edits triggers
  review. A parental target match takes precedence as conflicting evidence.
* For DEL, count reference-specific molecules with integer HP 1 or 2 and a
  nonnegative integer PS separately by parent and phase set. A block with
  at least three such molecules is usable for this check. If usable blocks
  exist, at least one must cover both homologs. Otherwise the event carries
  `PARENT_HAPLOTYPE_COVERAGE_UNRESOLVED` and requires review. Never pool
  HP numbers across blocks. Unphased reads still undergo the read-based
  checks. Neither depth nor the presence of tags proves a parental genotype.
* INS requires one unambiguous spanning projection per parental haplotype.
  Reusing a single source contig cannot establish two paths. Identical
  sequences from distinct paths count once per parent. Require three
  discriminating reads per distinct sequence with a five-edit advantage
  over the other haplotype when distinct. Try 200, 500, 1000, 2000, 3000,
  4000 and 5000 bp per side in order for parental readability. Stop at the
  first window with at least ten spanning reads per parent and sufficient
  support for every distinct path in that same window. Do not pool reads
  across windows. The primary target test uses 200 bp per side.
  Linked insertions carry `POSSIBLE_LOCAL_DUPLICATE` for reconciliation.
* For INS and DEL, fetch an independent junction window with 50 bp on
  each side. Only molecules absent from the full window can add a short
  match. A match sets `SHORT_JUNCTION_PARENT_SUPPORT` without adding depth
  or phase support. A full-window target retains the original conflict rule.
* A different CIGAR placement of the same gap type, between half and twice
  the candidate length, proposes a comparison, not a match. Project child
  and parent reads over both placements with up to 50 extra bases per side,
  trimming the two sides independently. Both child and parent must favor
  ALT over REF by ten edits. The parent must also favor the child sequence
  over REF by ten edits, within the error limit. This prevents a different
  shared variant from explaining the match. `SHIFTED_PARENT_SUPPORT` blocks
  high confidence. A plausible shift without a conclusive comparison sets
  `PLACEMENT_CHECK_INCONCLUSIVE`. Neither can establish parental reference
  depth for DEL. This check does not resolve arbitrary split alignments.
* `parent_placement_check` reports each parent separately: `SKIPPED` on
  early exit, `INCONCLUSIVE` for insufficient evidence, `MATCH` for support,
  or `NEGATIVE` for no match among the tested molecules. After testing,
  inspect `full_names`, `short_names`, `shifted_names` and `unresolved_names`.
  No match is not proof of parental absence. Readability fallback must
  preserve all placement flags; it cannot resolve a skipped check.
* Both paths require concrete reference flanks, MAPQ 20–254, at least three
  distinct child molecules across both strands with a ten-edit advantage,
  and ten spanning molecules per parent. A parental target match within the
  error limit, including a tie, blocks high confidence. The error fraction
  uses edits divided by projected read length. Candidate confidence applies
  only to human autosomes. A candidate still needs biological validation.

Run the indexed synthetic regressions from the repository root with

```bash
python -m pytest tests/test_trio_c3_only.py tests/test_trio_insertion.py -q
```

## F05 | Repeat-aware parental readability review

Use the combined entry point with an F04 insertion job and all F03 discovery
records for the family on that chromosome, including siblings. This runs
F04 on the indexed inputs. Only linked repeat candidates in scope receive
phase analysis. Phase markers alone cannot change a tier.

```python
from minisv.trio_repeat_review import review_f05

job = (row, "ref.fa", bams, haps, 0.08, "family")
result = review_f05(job, local_events)
review = result.get("repeat_review")
```

Use the original F03/F04 links in `row["compatible_local_event_ids"]`.
The rescue route covers 30–49 bp autosomal reference-relative
insertions with both the local duplicate and unresolved coverage flags,
at error rate 0.08. A successful review sets `tier` to
`HIGH_CONFIDENCE_CANDIDATE` and `evidence_route` to `REPEAT_AWARE_RESCUE`.
The result retains `original_strict_tier`, `original_strict_flags` and
the F04 placement evidence. Resolved flags no longer appear in the active
`audit_flags` list. The `repeat_review` record includes the decision,
reason, linked event, supporting molecules and unresolved parental reads.
Count the matched local and reference representations once. A held review
keeps the F04 tier and flags. Missing review evidence cannot establish
parental absence.

* Check the BAMs, indexes, error limit and four projected assembly paths
  against the current F04 inputs. Use unique primary alignments with MAPQ
  20–254. Each parent needs at least ten spanning molecules, two HP groups
  in one PS block and a directly linked distinct SNP (Q20 or better,
  at least three observations and 90% agreement per group). HP labels
  alone cannot establish coverage. Unphased samples retain the F04 tier.
* Require one matching local allele, complete parental genotypes and
  identical child support sets. Keep the IDs of **all** matching expanded
  parental paths, including ties. Compare the F03 child allele to the
  child consensus over the intersection of the catalog and 200 bp flanks,
  including the insertion. Require exact sequence identity, consistent
  projection and at least one shared parental path. A reference-only
  match does not establish a parental background. The audit reports
  `local_backgrounds`, `consensus_backgrounds`, `common_backgrounds`
  and `shared_bases`. Path labels are not a parent-of-origin call.
  Validate the 8% F03 discovery counts against the molecule lists,
  including at least ten spanning reads per parent. Check any local
  re-review and the recorded minimum length for consistency. When
  caller records are supplied, verify the catalog link and at least
  two distinct shared child molecules per source record at this rate.
  Do not pool singletons from separate callers. A stale link cannot
  substitute for these checks. Minimal synthetic jobs supply the
  local names and link directly, without full discovery metadata.
* If the original child support is a proper subset of F03 support, check
  the leftmost sequence-equivalent reference boundary once. Rotate the
  inserted bases with the shift. Reject an open shift range, a change
  on any parental path, lost molecules or a change in parental placement
  evidence. The canonical set must equal F03 support. Both windows must
  independently pass consensus, child votes and all parental checks
  on a common background. Keep the input event, placement evidence,
  original count and normalized audit. Never union molecules or choose
  the placement with the most votes.
* Before rescue, independently check **both parents** even if the child
  support sets already agree. On the reference and each assembly path,
  enumerate boundaries that preserve the entire expanded sequence. Use
  each expanded path only at its valid boundaries. An open range or an
  unresolved projection of the extended window blocks rescue.
  At each boundary compare the actual parental sequence with expanded
  and unexpanded templates using both 200 and 50 bp flanks independently.
  A match requires edit distance to ALT at most 8% of read segment length
  and no greater than the best unexpanded distance (parental paths for
  full windows; parental paths and reference for short windows).
  A CIGAR gap alone is insufficient. A read with 49 bp on one side at
  input can still span both 50 bp flanks after an equivalent rotation.
  In the V3 audit, `junction_start` and `junction_end` bound the tested
  zero-based, half-open range of insertion boundaries. Each entry in
  `parent_junction_matches` gives role, read name, boundary (`start`),
  flank size and ALT distance. Multiple witnesses from one read never
  increase depth. Any match retains the F04 tier, flags and original
  placement evidence. A missing list means the scan did not complete.
  The separate `parent_junction_unresolved` list records the first
  witness per parent, name and reason for missing or unreadable sequence,
  ambiguous primary alignments, or a non-matching window without a
  10-edit advantage for the unexpanded path. These also block rescue
  but are not evidence of inheritance. Filtered records do not vote.
* Compare each read with unexpanded and expanded paths between unique
  41 and 61 bp anchors outside all equivalent placements. Require agreement
  across both anchor sizes and a 200 bp flank comparison for
  supporting votes. Check parental 50 bp junctions independently.
* Require at least five marker-linked unexpanded votes per parental HP,
  at least two per strand and at least 80% of the linked group. Retain
  unresolved names. For matching strand consensus sequences, test all
  combinations of observed ambiguous columns (at most six columns and
  256 combinations). The original per-column threshold is unchanged.
* When testing neighboring differences, use the same outer flanks in both
  paths and retain the original expanded path as a competitor.
  A shifted match needs a complete interval covering the proposed placements
  and evidence for the unexpanded allele on the same molecule. Full and
  short junction matches remain blocking. Unresolved molecules do not count
  as reference votes. Exactly offsetting changes may produce the same
  observed sequence as an unexpanded allele.

The local anchoring and paired-template comparison ideas are shared with
merosSV v0.3.0. This module reviews previously identified candidates; it
does not perform regional assembly, discover new variants or reassign reads
between chromosomes.

```bash
python -m pytest tests/test_trio_phase_review.py tests/test_trio_repeat_review.py tests/test_trio_f05_*.py -q
```

For the opt-in 30 bp replay, 93-record input manifest, indexed simulation
generator and HG002 development panel, see the
[F05 reproduction notes](../examples/f05/README.md). Report 30–49 bp
indels separately from SVs of at least 50 bp.
