# Changelog

## Unreleased

- Structural review in `minisv denovo run` and `minisv denovo structural` defaults to `audit`: eligible INV, DUP and BND events remain under review. Set `structural_confidence_policy` to `strict_v1` in the family manifest to opt into high-confidence candidate classification. The HG002 replay supports the handling of conflicting parental evidence; it does not establish sensitivity to true de novo inversions, duplications or breakends. See [structural junction review](docs/STRUCTURAL.md).

- `minisv genvcf` now places `POS` on the base preceding a CIGAR-derived symbolic deletion (`<DEL>`). For these calls, the zero-based, half-open BED interval of the deleted bases is `[POS, END)` in regenerated VCFs. In affected 0.1.3 output, use `[POS - 1, END)`. To update an existing callset, rerun `minisv genvcf` on the original `.msv` and rebuild the VCF index. [Issue #4](https://github.com/qinqian/minisv.py/issues/4)
- `genvcf` orders records tied at an input coordinate by their exported VCF positions, including ties at a breakend's remote mate. This keeps previously position-sorted output indexable by Tabix after the anchor correction and preserves variant IDs and reciprocal `MATEID` links.
