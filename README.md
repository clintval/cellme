![Banner for cellme](https://raw.githubusercontent.com/clintval/cellme/main/.github/img/cellme_banner.svg)

---

[![PyPI version](https://img.shields.io/pypi/v/cellme)](https://pypi.org/project/cellme/)
[![CI](https://github.com/clintval/cellme/actions/workflows/python_package.yml/badge.svg?branch=main)](https://github.com/clintval/cellme/actions/workflows/python_package.yml?query=branch%3Amain)
[![Python Versions](https://img.shields.io/badge/python-3.12_|_3.13_|_3.14-blue)](https://github.com/clintval/cellme)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![MyPy Checked](http://www.mypy-lang.org/static/mypy_badge.svg)](http://mypy-lang.org/)
[![uv](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/uv/main/assets/badge/v0.json)](https://github.com/astral-sh/uv)
[![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)](https://docs.astral.sh/ruff/)

Convert a human cell line identifier into a truth-track VCF of its known mutations and copy number.

## Introduction

cellme builds a truth/known VCF for a cell line by resolving a name such as `MOLT-4` to a sample in a mutation source, reading that sample's somatic mutations, and writing them as a sorted VCF.
Choose the mutation source with `--source`:

| Source                  | Mutations                                                                                                           | Native build    |
| ----------------------- | ------------------------------------------------------------------------------------------------------------------- | --------------- |
| `depmap_24q4` (default) | The [DepMap](https://depmap.org/) Public 24Q4 model-level somatic mutation calls, downloaded from [figshare](https://doi.org/10.25452/figshare.plus.27993248.v1). | hg38 (GRCh38)   |
| `ccle_2019`             | The [Cancer Cell Line Encyclopedia](https://sites.broadinstitute.org/ccle/) study `ccle_broad_2019`, fetched from the [cBioPortal](https://www.cbioportal.org/) REST API. | hg19 (GRCh37)   |

Coordinates are lifted to the requested `--build` (hg38 by default) when it differs from the source's native build.

DepMap's newer calls recover longer insertions and deletions that the 2019 CCLE study misses, such as the homozygous FLT3 internal tandem duplication in MV4-11.
The DepMap source also writes the cell line's copy-number alterations as `<DEL>`, `<DUP>`, and `<CNV>` records in the same VCF.
On first use, the DepMap release files (about 375 MB) are downloaded, checked against their pinned MD5 checksums, and cached under `$XDG_CACHE_HOME/cellme/depmap` (`~/.cache/cellme/depmap` by default).
DepMap data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), so cellme records the release DOI in a `##cellme_sourceCitation` header line.

## Installation

Install the release from PyPI with `pip`:

```console
pip install cellme
```

## Usage

Write an hg38 truth track for the cell line MV4-11 to a file:

```console
cellme "MV4-11" --build hg38 --reference /ref/hg38.fa --output MV4-11.hg38.vcf.gz
```

Write an hg19 truth track for the cell line MOLT-4 from the 2019 CCLE study instead:

```console
cellme "MOLT-4" --source ccle_2019 --build hg19 --reference /ref/hg19.fa --output MOLT-4.hg19.vcf.gz
```

> [!IMPORTANT]
> Always pass `--reference` with a FASTA for the build you target, as shown above.
> It ensures the correct anchor bases are set for insertions and deletions and checks every REF allele.
> Without it, an indel keeps the anchor base its source reported when no liftover was needed (`ANCHOR=source`), and otherwise falls back to a placeholder `N` (`ANCHOR=placeholder`), as every copy-number record does.

The build keys are `hg38` and `hg19` (the Ensembl names `GRCh38` and `GRCh37` are accepted as aliases).
Queries are matched case-insensitively, ignoring punctuation, so `MV4-11`, `MV-4-11`, and `mv411` all resolve to the same cell line.
The DepMap source also accepts a DepMap model ID (`ACH-000045`), a Cellosaurus RRID (`CVCL_0064`), or a full CCLE name such as `MV411_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE`.

## Copy Number

With the `depmap_24q4` source, each copy-number alteration is a record with a symbolic allele that covers the bases after `POS` through `END`, next to the mutations it covers.
MV4-11 has two copies of one chromosome 13 haplotype and none of the other, which is why its FLT3 internal tandem duplication is homozygous:

```console
❯ bcftools query --regions chr13:28003274-28100592 --format '%POS %END %ID %SVTYPE CN=%CN MINOR_CN=%MINOR_CN LOH=%LOH\n' MV4-11.hg38.vcf.gz
20188647 34678995 . CNV CN=2 MINOR_CN=0 LOH=1
28034117 28034117 FLT3:D600_L601insHVDFREYEYD . CN=. MINOR_CN=. LOH=.
```

Gains and losses are called against the cell line's own baseline, its ploidy rounded to a whole copy, and not against two copies.
The ploidy and each segment are rounded to two decimals, as they are written, and then to a whole copy with halves rounded up, so 2.5 copies is 3.
A segment at three copies is therefore a loss in the tetraploid line MOLT-4 and a gain in a diploid line.
A line whose ploidy rounds above two, such as KU812 at 2.59, has its two-copy segments written as `<DEL>`, so compare the records with `CN_BASELINE` and not with the reference.

| ALT     | Segment                                                              |
| ------- | -------------------------------------------------------------------- |
| `<DEL>` | Fewer copies than the baseline.                                      |
| `<DUP>` | More copies than the baseline.                                       |
| `<CNV>` | The baseline copy number with loss of heterozygosity.                |

A segment at the baseline copy number that keeps both parental haplotypes is not written.
The segments are DepMap's absolute copy-number calls, made with [PureCN](https://github.com/lima1/PureCN) from whole-genome or whole-exome sequencing, so their boundaries are approximate and every record is flagged `IMPRECISE`.
The profile, ploidy, and baseline are recorded in the `##cellme_copyNumberProfile`, `##cellme_ploidy`, and `##cellme_copyNumberBaseline` header lines.
DepMap publishes copy number for the autosomes alone, so a track has no copy-number records on chromosomes X and Y.

When a segment is lifted to another build, the whole segment follows the UCSC chain alignment between the builds, not just its two ends.
Each stretch of it that aligns in order, on either strand and with no unaligned gap over 100 kb, is a candidate record.
Target bases that several segments lift onto go to the first of them when they share a whole copy number and loss-of-heterozygosity status, and to none of them otherwise, since they then have no single copy number.
A part shorter than 100 kb and shorter than 5% of its segment's aligned bases is left out, and each part that remains becomes its own record.
A segment with nothing left is dropped with a warning, which mostly happens next to centromeres and on the short arms of acrocentric chromosomes.
A copy-number segment that fails to lift never aborts the run, even with `--raise-on-liftover-fails`.
DepMap publishes no absolute copy number for some cell lines; cellme then logs a warning and writes the mutations alone.
To drop the copy-number records and keep only the mutations, filter the track with bcftools:

```bash
bcftools view -i 'INFO/SVTYPE="."' MV4-11.hg38.vcf.gz
```

## Known-Variant Check

After writing the records, cellme compares them with the driver mutations that [Cellosaurus](https://www.cellosaurus.org/) curates from the literature for the cell line.
A warning is logged for every curated mutation without a matching call, and when Cellosaurus flags the line as misidentified or contaminated:

```console
❯ cellme MV4-11 --source ccle_2019
[WARNING]: Cellosaurus reports FLT3 Internal tandem duplication (FLT3-ITD) in MV411 (CVCL_0064), but cBioPortal CCLE ccle_broad_2019 has no matching call
```

A curated mutation matches a record in the same gene on the same first residue, so `p.Lys267Argfs*9` matches `K267Rfs*9`; one without a protein change, such as an internal tandem duplication, matches any record in its gene.
Curated variants that cellme does not check, such as gene fusions and gene deletions, are summarized in one informational line.
The check never fails a run: it is skipped with a warning when Cellosaurus cannot be reached and the entry is not cached.
Pass `--skip-cellosaurus-check` to turn it off.

## Caching and Offline Use

cellme caches everything it downloads under `$XDG_CACHE_HOME/cellme` (`~/.cache/cellme` when the variable is unset), so a cell line built once can be rebuilt offline.

| Source        | Cached                                                     | Refreshed                                                       |
| ------------- | ---------------------------------------------------------- | --------------------------------------------------------------- |
| `ccle_2019`   | The study's sample list and each queried cell line's calls | When cBioPortal reports a new import date for the study          |
| `depmap_24q4` | The release's model, mutation, and copy-number tables      | Never, since each release is pinned by its file checksums        |
| Cellosaurus   | Each checked cell line's entry                             | When a new Cellosaurus release is out, checked at most once a day |

On every `ccle_2019` run cellme asks cBioPortal for the study's import date, a request of a few hundred bytes, and clears that study's cache if the date has changed.
When cBioPortal cannot be reached, cellme logs a warning and uses the cache as is.
Liftover chain files are cached separately by the [liftover](https://github.com/jeremymcrae/liftover) package.

## VCF INFO Fields

Every record is annotated with compact, self-describing INFO fields.

| Key              | Type    | Description                                                                 |
| ---------------- | ------- | --------------------------------------------------------------------------- |
| `GENE`           | String  | HUGO gene symbol.                                                           |
| `PROTEIN_CHANGE` | String  | Protein-level change in short form (HGVS p.-like), e.g. `R306*`.             |
| `VARIANT_CLASS`  | String  | Variant classification (MAF-style), e.g. `Missense_Mutation`.               |
| `VARIANT_TYPE`   | String  | Sequence alteration type: `SNP`, `DNP`, `TNP`, `ONP`, `INS`, or `DEL`.       |
| `CELL_LINE`      | String  | Cell line resolved from the query.                                          |
| `SAMPLE_ID`      | String  | Source identifier for the cell line: a CCLE sample ID or a DepMap model ID. |
| `ENTREZ`         | Integer | NCBI Entrez gene identifier.                                                |
| `REFSEQ`         | String  | RefSeq mRNA accession for the annotated transcript.                        |
| `PROTEIN_POS`    | String  | Affected protein position or range, 1-based.                                |
| `SOURCE`         | String  | Source database and release, e.g. `DepMap Public 24Q4`.                     |
| `ORIGINAL_BUILD` | String  | Genome build of the source coordinates before any liftover.                 |
| `ORIGINAL_LOCUS` | String  | Original locus before liftover in UCSC position format: `chr17:7577022` for a mutation, or the whole source segment for a copy-number record. |
| `LIFTED`         | Flag    | Coordinate was lifted from `ORIGINAL_BUILD` to the output reference build.   |
| `ANCHOR`         | String  | Provenance of the anchor base of an indel or copy-number record: `reference`, `source`, or `placeholder`. |

Copy-number records carry these fields in place of the gene and protein fields.

| Key           | Type    | Description                                                                          |
| ------------- | ------- | ------------------------------------------------------------------------------------ |
| `END`         | Integer | End position of the copy-number segment.                                             |
| `SVTYPE`      | String  | Copy-number alteration against `CN_BASELINE`: `DEL`, `DUP`, or `CNV`.                |
| `IMPRECISE`   | Flag    | Segment boundaries are approximate.                                                  |
| `CN`          | Integer | Total copy number of the segment as a whole copy.                                    |
| `ABSOLUTE_CN` | Float   | Absolute total copy number of the segment.                                           |
| `MINOR_CN`    | Float   | Absolute copy number of the less abundant parental haplotype of the segment.         |
| `LOH`         | Flag    | Segment has lost heterozygosity.                                                     |
| `CN_BASELINE` | Integer | Copy number `DEL` and `DUP` are called against: the ploidy rounded to a whole copy.  |
| `PLOIDY`      | Float   | Ploidy of the cell line from its copy-number caller, or its mean copy number.        |

For DepMap, `VARIANT_CLASS` is derived from the VEP consequence the same way DepMap's own MAF export classifies it.

The `ID` column is set to a stable `gene:proteinChange` token where one is available, for example `TP53:R306*`, and falls back to `gene:chrom:pos` otherwise.

## Development and Testing

See the [contributing guide](./CONTRIBUTING.md) for more information.
