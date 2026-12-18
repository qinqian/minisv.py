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
