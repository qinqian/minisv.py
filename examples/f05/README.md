# F05 reproducibility notes

## Indexed synthetic review

Run from a checkout with Python 3.12. Use a new output filename.

```bash
python -m pip install . pytest
python -m pytest -q tests/test_trio_f05_background.py tests/test_trio_f05_parental_junction.py
python examples/f05/simulate.py trials.tsv --workers 8
```

The generator creates temporary FASTA, PAF and indexed BAM inputs and
supplies the linked F03 record directly. It runs F04 and F05, not discovery.
Indices 0–39 use seed 504002 + index for 23 scenarios and 680371 + index
for 12 more. Each index sets insertion size (30 + index modulo 20), source
parent and strand. The 1,400 rows are correlated challenges, not independent
families. Expect 320 rescues. Each row includes two ways to group trials:

* `reporting_group` preserves the historical scenario labels. These give
  0/640 rescued in `carrier`, 0/320 in `low_info`, 240/320 in `unexpanded`,
  40/80 in `shorter` and 40/40 in `cancellation`. The last group has the
  same observable sequence and CIGAR as an unexpanded allele.
* `target_length_insertion=1` means at least one parental alignment has
  a CIGAR insertion of length d at boundary A or A + d (A = 800, zero-based).
  Count each trial once. This is a simulation descriptor, not a test of
  sequence identity. **0/680** such trials were rescued. The original
  classification incorrectly included 40 `near_gap` trials in `unexpanded`:
  they contain both an insertion of d − 5 bases at A − 38 and a d-base
  insertion at A. Moving them to the target-length group leaves 240/280
  rescues in the remaining unexpanded controls. No inputs were changed.

Reproduce the split directly from the TSV:

```python
import csv
from collections import Counter

with open("trials.tsv") as fh:
    rows = list(csv.DictReader(fh, delimiter="\t"))
observed = [r for r in rows if r["target_length_insertion"] == "1"]
print(Counter(r["reporting_group"] for r in observed))  # carrier: 640, unexpanded: 40
print(Counter(r["case"] for r in observed if r["reporting_group"] != "carrier"))
print(sum(r["decision"] == "RESCUED" for r in observed), len(observed))  # 0 680
```

## Opt-in indel workflow

The default 50 bp entry point omits this example. Generate fresh evidence
at 30 bp throughout; lowering only the final threshold cannot restore
discarded input. For additional TRGT hypotheses use
`build_candidates(..., minimum=30, indexed=True)`. Start from 30 bp
caller VCFs with per-record molecule names, including a concrete REF/ALT
insertion. Align the candidate reads to the four parental assemblies.
Use the same BAM and assembly files for all stages.

```python
import gzip
from minisv.cli import EvalOpt, opt
from minisv.read_parser import load_reads
from minisv.filtercaller import othercaller_filterasm
from minisv.trio_locus import filter_locus
from minisv.trio_finalize import run
from minisv.trio_repeat_review import review_f05

# Distinct paths in a fresh work directory. paf is the read-to-assembly PAF.
opts = opt(cen={}, min_mapq=0, min_mapq_end=0, min_len=30,
           min_frac=0.7, max_cnt_10k=5)
with gzip.open("parents.gsv.gz", "xt") as target:
    load_reads(paf, opts, target)
ev = EvalOpt(min_len=30, min_count=3, read_len_ratio=0.6,
             min_len_ratio=0.6, print_all=True)
ev.max_diff_len = 50
with open("legacy.vcf", "x") as target:
    othercaller_filterasm(vcf, ev, vcf, "parents.gsv.gz", "legacy.stat", "", target)
filter_locus("legacy.vcf", bams["C"], "parents.gsv.gz", "locus.vcf",
             "locus.tsv", min_count=3, paf=paf)

# After building the local caches and C3 audit described below:
run(manifest, "discovery", rates=(0.08,), minimum=30)
job = (row, reference, bams, haplotypes, 0.08, family_id)
result = review_f05(job, local_events)
```

The snippet shows API calls; supply the paths and records from your driver.
Keep the original 0-based, half-open TRGT bounds and TRID in
`compare_locus` and `full_read_evidence` for each role. Do not replace them
with insertion coordinates or the 200 bp window. The F03 manifest lists
`samples` (sample and local_directory) and the `c3_audit` JSON file.
For a single cache use `process_locus((sample, path, [0.08], 30))`.
The C3 audit must retain overlapping_local_loci, record_ids and records
with molecule names. Preserve `compatible_local_event_ids` from the
discovery output, which uses `related` to associate compatible records.
Rebuild evidence and links after changing an allele. Pass the reference
insertion row and **all** F03 events from the same family and chromosome,
including siblings. The explicit review call is required. A link alone
does not demonstrate sequence identity.

## Frozen replay inputs

[replay93.tsv](replay93.tsv) lists all 43 NA and 50 HG002 reference-relative
insertions in the saved discovery outputs, before F05 eligibility checks.
[inputs.tsv](inputs.tsv) identifies the input files by family and role.
It includes byte counts, SHA-256 for the indexes and non-BAM files, and
the two F03 discovery files per family. The BAMs themselves are identified
by sample, filename, byte count and corresponding index (a dash denotes an omitted BAM digest); they are not
included. These are manifests, not a distribution of reads or assemblies.
Use the original files to reproduce the real-data run. Replaying these
records does not rerun candidate discovery.

Read `unified_candidates.jsonl` in file order, select INS with
basis REFERENCE, and take all rows with matching chrom from that family's
`all_local_events.jsonl` in file order. The two per-row digests use
`sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode())`
on the call dictionary and the ordered local list respectively. Each
job uses C/F/M BAMs, F0/F1/M0/M1 FASTA/PAF pairs, and family ID
`father + "__" + mother`. The manifest's pos0 is the zero-based VCF
anchor base. Compare the stored strict tier with `review_insertion(job)`,
then run `review_f05(job, local_events)`. NA denotes no targeted review
in the decision column. Only one record changes tier.

## HG002 development examples

These six illustrative loci were selected from figures in
[Jasmine](https://doi.org/10.1038/s41592-022-01753-3) and checked against
[denovo.merged.vcf.gz](http://data.schatz-lab.org/jasmine/HG002Trio/DeNovoDetection/denovo.merged.vcf.gz).
They are **not** a claim about membership in a published six-call benchmark.
The chr18 example (Supplementary Fig. 13b) was used in development.
The assembly reference was CHM13v2.0; we used the UCSC hg38ToHs1 chain,
TRGT 5.1.0-ec66463 and the platinumTRs v1.0 CHM13 catalog in inputs.tsv.

| Figure | GRCh38 VCF POS (1-based) | Source ID | CHM13 evaluation interval [start,end) | Change | Strict → F05 |
|---|---|---|---|---|---|
| 4c | chr17:53340465 | 0_0_76593 | chr17:54215665–54215772 | DEL107 | hit → hit |
| 4d | chr14:23280711 | 0_0_65870 | chr14:17481682–17481683 | INS537 | hit → hit |
| S12a | chr3:85552367 | 0_0_17147 | chr3:85624366–85624367 | INS64 | hit → hit |
| S12b | chr5:97089276 | 0_0_29185 | chr5:97590038–97590039 | INS43 | hit → hit |
| S13a | chr8:125785998 | 0_0_44310 | chr8:126913492–126913493 | INS43 | hit → hit |
| S13b | chr18:62805217 | 0_0_79958 | chr18:63008019–63008020 | INS34 | miss → hit |

GRCh38 chr18:62805216 is the zero-based anchor (VCF POS 62805217).
The saved CHM13 call has pos0 63008018, insertion boundary 63008019
and catalog interval [63007567,63008216). The shared sequence spans
431 bases including the insertion, because the catalog ends three bases
before the right window edge. The synthetic full-overlap test spans 434.

Count a locus at most once by maximum one-to-one matching within sample,
chromosome, type and size band, with interval gap ≤100 bp and
min(length)/max(length) ≥0.5. Treat insertion points as one-base
intervals. Deduplicate by sample, chromosome, bounds, type, signed
delta, comparison basis and child sequence. Match same-basis candidates
first. Report same-basis matches independently.

* SVs ≥50 bp: 3/3 → 3/3 compatible; 1/3 same basis. The chr14 and chr3
  matches are parent-relative +327 and +55 versus reference-relative
  +537 and +64.
* Indels 30–49 bp: 2/3 → 3/3 compatible and same basis. The historical
  pooled count of 5/6 → 6/6 was a development check, not independent recall.

The separate chr18 parental remap challenge held 62/63 single-unit
spikes and rescued 63/63 unmodified remaps. The remaining spike offsets
a pre-existing net loss of 34 bp; it is not evidence for actual inheritance.
