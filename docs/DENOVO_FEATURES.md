# De novo feature review

Additive features based on upstream history. Each dependent branch adds one reviewable module group.

## F01: TRGT parental-allele candidate hypotheses

Branch: `feature/01-trgt-candidates`. Depends on `main`.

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

F01 has independent API and indexed-BAM integration tests. Review and land F01
with its first downstream consumer F02 as a coordinated sequence; F02 depends
on this candidate and molecule-encoding contract.
