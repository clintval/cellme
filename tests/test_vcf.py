import logging
from collections.abc import Callable
from pathlib import Path
from typing import Any

import pysam
import pytest

from cellme.builds import ContigStyle
from cellme.builds import GenomeBuild
from cellme.cbioportal import Mutation
from cellme.chain import LiftedInterval
from cellme.chain import LiftInterval
from cellme.copy_number import CopyNumberEvent
from cellme.copy_number import CopyNumberProfile
from cellme.copy_number import CopyNumberSegment
from cellme.vcf import COPY_NUMBER_INFO_FIELDS
from cellme.vcf import INFO_FIELDS
from cellme.vcf import LiftedCoordinate
from cellme.vcf import LiftoverError
from cellme.vcf import ReferenceLookup
from cellme.vcf import ReferenceMismatchError
from cellme.vcf import TrackContext
from cellme.vcf import VcfRecord
from cellme.vcf import _percent_encode_info_value
from cellme.vcf import build_copy_number_record
from cellme.vcf import build_copy_number_records
from cellme.vcf import build_header
from cellme.vcf import build_record
from cellme.vcf import build_records
from cellme.vcf import make_anchor_base
from cellme.vcf import make_reference_lookup
from cellme.vcf import sort_records
from cellme.vcf import validate_reference_allele
from cellme.vcf import write_vcf

CONTEXT = TrackContext(
    cell_line="MOLT4",
    sample_id="MOLT4_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE",
    source="cBioPortal CCLE ccle_broad_2019",
    source_build=GenomeBuild.hg19,
    target_build=GenomeBuild.hg38,
)

SAME_BUILD_CONTEXT = TrackContext(
    cell_line="MOLT4",
    sample_id="MOLT4_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE",
    source="cBioPortal CCLE ccle_broad_2019",
    source_build=GenomeBuild.hg19,
    target_build=GenomeBuild.hg19,
)


def make_mutation(**overrides: Any) -> Mutation:
    defaults: dict[str, Any] = {
        "gene": "TP53",
        "entrez_gene_id": 7157,
        "chromosome": "17",
        "start_position": 7577022,
        "end_position": 7577022,
        "reference_allele": "G",
        "variant_allele": "A",
        "protein_change": "R306*",
        "variant_class": "Nonsense_Mutation",
        "variant_type": "SNP",
        "ncbi_build": "GRCh37",
        "refseq_mrna_id": "NM_001126112.2",
        "protein_pos_start": 306,
        "protein_pos_end": 306,
    }
    defaults.update(overrides)
    return Mutation(**defaults)


def add_offset(_chromosome: str, position: int) -> LiftedCoordinate:
    return LiftedCoordinate(position=position + 100000, negative_strand=False)


def minus_lifter(mirror: int) -> Callable[[str, int], LiftedCoordinate]:
    """
    Return a minus-strand lifter mapping source position ``p`` to ``mirror - p``.

    A minus-strand chain block reverses coordinates, so consecutive source
    positions map to consecutive decreasing target positions. Choosing ``mirror``
    as ``source_position + target_position`` places a chosen source at a chosen
    target while preserving that reversal for its neighbors.
    """

    def lift(_chromosome: str, position: int) -> LiftedCoordinate:
        return LiftedCoordinate(position=mirror - position, negative_strand=True)

    return lift


def never_lifts(_chromosome: str, _position: int) -> None:
    return None


def anchor_is_c(_chromosome: str, _position: int) -> str:
    return "C"


def test_substitution_carries_alleles_through_and_flags_lift() -> None:
    record = build_record(make_mutation(), CONTEXT, lift_position=add_offset, anchor_base=None)
    assert record is not None
    assert record.contig == "17"
    assert record.position == 7677022
    assert record.reference_allele == "G"
    assert record.alternate_allele == "A"
    assert record.identifier == "TP53:R306*"
    assert record.info["LIFTED"] is True
    assert record.info["ORIGINAL_BUILD"] == "GRCh37"
    assert "ANCHOR" not in record.info


def test_same_build_does_not_lift_or_flag() -> None:
    record = build_record(make_mutation(), SAME_BUILD_CONTEXT, lift_position=None, anchor_base=None)
    assert record is not None
    assert record.position == 7577022
    assert "LIFTED" not in record.info


def test_deletion_left_anchors_with_placeholder() -> None:
    mutation = make_mutation(
        gene="PTEN",
        chromosome="10",
        start_position=89717770,
        end_position=89717770,
        reference_allele="A",
        variant_allele="-",
        protein_change="K267Rfs*9",
        variant_class="Frame_Shift_Del",
        variant_type="DEL",
        protein_pos_start=265,
        protein_pos_end=267,
    )
    record = build_record(mutation, CONTEXT, lift_position=add_offset, anchor_base=None)
    assert record is not None
    assert record.position == 89717769 + 100000
    assert record.reference_allele == "NA"
    assert record.alternate_allele == "N"
    assert record.info["ANCHOR"] == "placeholder"
    assert record.info["PROTEIN_POS"] == "265-267"


def test_deletion_uses_reference_anchor_base() -> None:
    mutation = make_mutation(
        reference_allele="A",
        variant_allele="-",
        variant_class="Frame_Shift_Del",
        variant_type="DEL",
    )
    record = build_record(mutation, CONTEXT, lift_position=add_offset, anchor_base=anchor_is_c)
    assert record is not None
    assert record.reference_allele == "CA"
    assert record.alternate_allele == "C"
    assert record.info["ANCHOR"] == "reference"


def test_insertion_left_anchors_with_placeholder() -> None:
    mutation = make_mutation(
        reference_allele="-",
        variant_allele="T",
        variant_class="Frame_Shift_Ins",
        variant_type="INS",
    )
    record = build_record(mutation, CONTEXT, lift_position=add_offset, anchor_base=None)
    assert record is not None
    assert record.reference_allele == "N"
    assert record.alternate_allele == "NT"
    assert record.info["ANCHOR"] == "placeholder"


def test_unlifted_indels_use_the_source_anchor_base_without_a_reference() -> None:
    deletion = make_mutation(reference_allele="CCCG", variant_allele="-", anchor_base="A")
    insertion = make_mutation(reference_allele="-", variant_allele="GA", anchor_base="t")
    for mutation, ref, alt in ((deletion, "ACCCG", "A"), (insertion, "T", "TGA")):
        record = build_record(mutation, SAME_BUILD_CONTEXT, lift_position=None, anchor_base=None)
        assert record is not None
        assert (record.reference_allele, record.alternate_allele) == (ref, alt)
        assert record.info["ANCHOR"] == "source"


def test_reference_anchor_base_wins_over_the_source_anchor_base() -> None:
    mutation = make_mutation(reference_allele="CCCG", variant_allele="-", anchor_base="A")
    record = build_record(mutation, SAME_BUILD_CONTEXT, lift_position=None, anchor_base=anchor_is_c)
    assert record is not None
    assert record.reference_allele == "CCCCG"
    assert record.info["ANCHOR"] == "reference"


def test_lifted_indels_ignore_the_source_anchor_base() -> None:
    mutation = make_mutation(reference_allele="CCCG", variant_allele="-", anchor_base="A")
    record = build_record(mutation, CONTEXT, lift_position=add_offset, anchor_base=None)
    assert record is not None
    assert record.reference_allele == "NCCCG"
    assert record.info["ANCHOR"] == "placeholder"


def test_minus_strand_substitution_lifts_and_reverse_complements() -> None:
    # AVPR1B R364C: hg19 chr1:206230957 C>T lifts to hg38 chr1:206110374 G>A (CrossMap oracle).
    mutation = make_mutation(
        gene="AVPR1B",
        chromosome="1",
        start_position=206230957,
        end_position=206230957,
        reference_allele="C",
        variant_allele="T",
        protein_change="R364C",
        variant_class="Missense_Mutation",
        variant_type="SNP",
    )
    mirror = 206230957 + 206110374
    record = build_record(mutation, CONTEXT, lift_position=minus_lifter(mirror), anchor_base=None)
    assert record is not None
    assert record.position == 206110374
    assert record.reference_allele == "G"
    assert record.alternate_allele == "A"
    assert record.info["LIFTED"] is True


def test_minus_strand_substitution_passes_reference_validation() -> None:
    # The reverse-complemented REF (G) must match the hg38 base at the lifted position.
    mutation = make_mutation(
        gene="AVPR1B",
        chromosome="1",
        start_position=206230957,
        end_position=206230957,
        reference_allele="C",
        variant_allele="T",
        protein_change="R364C",
        variant_type="SNP",
    )
    mirror = 206230957 + 206110374
    record = build_record(mutation, CONTEXT, lift_position=minus_lifter(mirror), anchor_base=None)
    assert record is not None
    reference_lookup = make_fake_lookup("G", 206110374)
    validate_reference_allele(record, mutation, CONTEXT, reference_lookup)


def test_minus_strand_deletion_left_anchors_and_reverse_complements() -> None:
    # Deleting hg19 chr1:206230957 (C) lands at hg38 chr1:206110373 with REF=CG, ALT=C,
    # matching the hg38 reference bases CG at chr1:206110373-206110374.
    mutation = make_mutation(
        gene="AVPR1B",
        chromosome="1",
        start_position=206230957,
        end_position=206230957,
        reference_allele="C",
        variant_allele="-",
        variant_class="Frame_Shift_Del",
        variant_type="DEL",
    )
    mirror = 206230957 + 206110374

    def anchor_is_reference_c(_chromosome: str, _position: int) -> str:
        return "C"

    record = build_record(
        mutation, CONTEXT, lift_position=minus_lifter(mirror), anchor_base=anchor_is_reference_c
    )
    assert record is not None
    assert record.position == 206110373
    assert record.reference_allele == "CG"
    assert record.alternate_allele == "C"
    assert record.info["ANCHOR"] == "reference"
    reference_lookup = make_fake_lookup("CG", 206110373)
    validate_reference_allele(record, mutation, CONTEXT, reference_lookup)


def test_minus_strand_insertion_left_anchors_and_reverse_complements() -> None:
    # RBP3 insertion of G between hg19 chr10:48390168-48390169 lands at hg38 chr10:47349193
    # with REF=G, ALT=GC (revcomp of the inserted G), matching the hg38 base G there.
    mutation = make_mutation(
        gene="RBP3",
        chromosome="10",
        start_position=48390168,
        end_position=48390169,
        reference_allele="-",
        variant_allele="G",
        variant_class="Frame_Shift_Ins",
        variant_type="INS",
    )
    mirror = 48390168 + 47349194

    def anchor_is_reference_g(_chromosome: str, _position: int) -> str:
        return "G"

    record = build_record(
        mutation, CONTEXT, lift_position=minus_lifter(mirror), anchor_base=anchor_is_reference_g
    )
    assert record is not None
    assert record.position == 47349193
    assert record.reference_allele == "G"
    assert record.alternate_allele == "GC"
    assert record.info["ANCHOR"] == "reference"
    reference_lookup = make_fake_lookup("G", 47349193)
    validate_reference_allele(record, mutation, CONTEXT, reference_lookup)


def test_unliftable_mutation_raises_and_names_the_variant() -> None:
    with pytest.raises(LiftoverError) as excinfo:
        build_record(make_mutation(), CONTEXT, lift_position=never_lifts, anchor_base=None)
    message = str(excinfo.value)
    assert "TP53 R306*" in message
    assert "chr17:7577022" in message
    assert "GRCh37" in message
    assert "GRCh38" in message


def test_identifier_falls_back_to_locus_without_protein_change() -> None:
    record = build_record(
        make_mutation(protein_change=None),
        SAME_BUILD_CONTEXT,
        lift_position=None,
        anchor_base=None,
    )
    assert record is not None
    assert record.identifier == "TP53:17:7577022"


def test_build_records_sorts_and_counts_drops() -> None:
    mutations = [
        make_mutation(chromosome="17", start_position=7577022),
        make_mutation(chromosome="1", start_position=1000),
        make_mutation(chromosome="unmappable", start_position=5),
    ]

    def lift(chromosome: str, position: int) -> LiftedCoordinate | None:
        if chromosome == "unmappable":
            return None
        return LiftedCoordinate(position=position, negative_strand=False)

    records, dropped = build_records(mutations, CONTEXT, lift_position=lift, anchor_base=None)
    assert dropped == 1
    assert [record.contig for record in records] == ["1", "17"]


@pytest.mark.parametrize("reverse", [False, True])
def test_sort_records_breaks_position_ties_by_alleles(reverse: bool) -> None:
    records = [
        VcfRecord("1", 100, None, "A", "T", {}),
        VcfRecord("1", 100, None, "A", "C", {}),
        VcfRecord("1", 100, None, "AG", "A", {}),
        VcfRecord("1", 50, None, "G", "A", {}),
    ]
    ordered = sort_records(reversed(records) if reverse else records, GenomeBuild.hg38)
    assert [(r.position, r.reference_allele, r.alternate_allele) for r in ordered] == [
        (50, "G", "A"),
        (100, "A", "C"),
        (100, "A", "T"),
        (100, "AG", "A"),
    ]


def test_lifted_record_carries_original_locus_in_ucsc_format() -> None:
    record = build_record(make_mutation(), CONTEXT, lift_position=add_offset, anchor_base=None)
    assert record is not None
    assert record.info["ORIGINAL_LOCUS"] == "chr17:7577022"


def test_passthrough_record_has_no_original_locus() -> None:
    record = build_record(make_mutation(), SAME_BUILD_CONTEXT, lift_position=None, anchor_base=None)
    assert record is not None
    assert "ORIGINAL_LOCUS" not in record.info


def test_multi_base_variant_original_locus_is_a_range() -> None:
    mutation = make_mutation(
        reference_allele="AT",
        variant_allele="-",
        start_position=100,
        end_position=101,
        variant_class="Frame_Shift_Del",
        variant_type="DEL",
    )
    record = build_record(mutation, CONTEXT, lift_position=add_offset, anchor_base=None)
    assert record is not None
    assert record.info["ORIGINAL_LOCUS"] == "chr17:100-101"


def test_build_records_drops_unknown_contigs() -> None:
    mutations = [
        make_mutation(chromosome="17"),
        make_mutation(chromosome="GL000209"),
    ]
    records, dropped = build_records(
        mutations, SAME_BUILD_CONTEXT, lift_position=None, anchor_base=None
    )
    assert dropped == 1
    assert [record.contig for record in records] == ["17"]


def test_build_records_drops_liftover_failure_by_default(
    caplog: pytest.LogCaptureFixture,
) -> None:
    mutations = [make_mutation()]
    with caplog.at_level(logging.WARNING, logger="cellme"):
        records, dropped = build_records(
            mutations,
            CONTEXT,
            lift_position=never_lifts,
            anchor_base=None,
        )
    assert records == []
    assert dropped == 1
    assert "TP53 R306*" in caplog.text


def test_build_records_raises_on_liftover_failure_with_flag() -> None:
    mutations = [make_mutation(chromosome="1", start_position=1000)]
    with pytest.raises(LiftoverError):
        build_records(
            mutations,
            CONTEXT,
            lift_position=never_lifts,
            anchor_base=None,
            raise_on_liftover_fails=True,
        )


def make_fake_lookup(sequence: str, start: int) -> ReferenceLookup:
    """Return a reference lookup where `sequence` begins at 1-based `start` on any contig."""

    def lookup(_chromosome: str, span_start: int, span_end: int) -> str:
        return sequence[span_start - start : span_end - start + 1]

    return lookup


def test_validate_reference_allele_accepts_matching_snv() -> None:
    record = build_record(make_mutation(), CONTEXT, lift_position=add_offset, anchor_base=None)
    assert record is not None
    reference_lookup = make_fake_lookup("G", record.position)
    validate_reference_allele(record, make_mutation(), CONTEXT, reference_lookup)


def test_validate_reference_allele_raises_on_mismatched_snv() -> None:
    record = build_record(make_mutation(), CONTEXT, lift_position=add_offset, anchor_base=None)
    assert record is not None
    reference_lookup = make_fake_lookup("C", record.position)
    with pytest.raises(ReferenceMismatchError) as excinfo:
        validate_reference_allele(record, make_mutation(), CONTEXT, reference_lookup)
    message = str(excinfo.value)
    assert "TP53 R306*" in message
    assert "'G'" in message
    assert "'C'" in message
    assert "GRCh38" in message


def test_validate_reference_allele_accepts_matching_deletion() -> None:
    mutation = make_mutation(
        reference_allele="A",
        variant_allele="-",
        variant_class="Frame_Shift_Del",
        variant_type="DEL",
    )
    record = build_record(mutation, CONTEXT, lift_position=add_offset, anchor_base=anchor_is_c)
    assert record is not None
    assert record.reference_allele == "CA"
    reference_lookup = make_fake_lookup("CA", record.position)
    validate_reference_allele(record, mutation, CONTEXT, reference_lookup)


def test_validate_reference_allele_raises_on_mismatched_deletion() -> None:
    mutation = make_mutation(
        reference_allele="A",
        variant_allele="-",
        variant_class="Frame_Shift_Del",
        variant_type="DEL",
    )
    record = build_record(mutation, CONTEXT, lift_position=add_offset, anchor_base=anchor_is_c)
    assert record is not None
    reference_lookup = make_fake_lookup("CT", record.position)
    with pytest.raises(ReferenceMismatchError) as excinfo:
        validate_reference_allele(record, mutation, CONTEXT, reference_lookup)
    assert "'CA'" in str(excinfo.value)
    assert "'CT'" in str(excinfo.value)


def test_build_records_raises_on_reference_mismatch_by_default() -> None:
    mutations = [make_mutation(start_position=7577022, end_position=7577022)]
    reference_lookup = make_fake_lookup("C", 7677022)
    with pytest.raises(ReferenceMismatchError):
        build_records(
            mutations,
            CONTEXT,
            lift_position=add_offset,
            anchor_base=None,
            reference_lookup=reference_lookup,
        )


def test_build_records_skips_reference_mismatch_with_flag(
    caplog: pytest.LogCaptureFixture,
) -> None:
    mutations = [make_mutation(start_position=7577022, end_position=7577022)]
    reference_lookup = make_fake_lookup("C", 7677022)
    with caplog.at_level(logging.WARNING, logger="cellme"):
        records, dropped = build_records(
            mutations,
            CONTEXT,
            lift_position=add_offset,
            anchor_base=None,
            reference_lookup=reference_lookup,
            skip_ref_mismatch=True,
        )
    assert records == []
    assert dropped == 1
    assert "TP53 R306*" in caplog.text


def test_build_records_happy_path_with_matching_reference_is_unchanged() -> None:
    mutations = [make_mutation(start_position=7577022, end_position=7577022)]
    reference_lookup = make_fake_lookup("G", 7677022)
    records, dropped = build_records(
        mutations,
        CONTEXT,
        lift_position=add_offset,
        anchor_base=None,
        reference_lookup=reference_lookup,
    )
    assert dropped == 0
    assert [record.reference_allele for record in records] == ["G"]


def test_make_reference_lookup_reads_span_from_fasta(tmp_path: Path) -> None:
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">17\nACGTACGTACGT\n")
    pysam.faidx(str(fasta))
    reference_lookup = make_reference_lookup(fasta)
    assert reference_lookup is not None
    assert reference_lookup("17", 1, 4) == "ACGT"
    assert reference_lookup("17", 5, 5) == "A"
    assert reference_lookup("unplaced", 1, 4) == ""
    anchor_base = make_anchor_base(reference_lookup)
    assert anchor_base is not None
    assert anchor_base("17", 3) == "G"


def test_make_reference_lookup_matches_chr_prefixed_contigs(tmp_path: Path) -> None:
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chr17\nACGTACGTACGT\n")
    pysam.faidx(str(fasta))
    reference_lookup = make_reference_lookup(fasta)
    assert reference_lookup is not None
    assert reference_lookup("17", 1, 4) == "ACGT"


def test_make_reference_lookup_matches_ucsc_mitochondrion(tmp_path: Path) -> None:
    # The internal contig is "MT"; a UCSC reference names the mitochondrion "chrM".
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chrM\nGATCGATCGATC\n")
    pysam.faidx(str(fasta))
    reference_lookup = make_reference_lookup(fasta)
    assert reference_lookup is not None
    assert reference_lookup("MT", 1, 4) == "GATC"
    anchor_base = make_anchor_base(reference_lookup)
    assert anchor_base is not None
    assert anchor_base("MT", 2) == "A"


def test_make_reference_lookup_matches_ensembl_mitochondrion(tmp_path: Path) -> None:
    # An Ensembl reference names the mitochondrion "MT"; it must still resolve.
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">MT\nGATCGATCGATC\n")
    pysam.faidx(str(fasta))
    reference_lookup = make_reference_lookup(fasta)
    assert reference_lookup is not None
    assert reference_lookup("MT", 1, 4) == "GATC"


def test_make_reference_lookup_is_none_without_reference() -> None:
    assert make_reference_lookup(None) is None
    assert make_anchor_base(None) is None


def test_header_declares_reference_contigs_and_full_info_schema() -> None:
    header_text = str(build_header(CONTEXT, "0.1.0"))
    assert "##reference=GRCh38" in header_text
    assert "##source=cellme 0.1.0" in header_text
    assert "##contig=<ID=chr17,length=83257441>" in header_text
    for field in INFO_FIELDS:
        assert f"##INFO=<ID={field.key}," in header_text
    assert "##ALT=" not in header_text
    for field in COPY_NUMBER_INFO_FIELDS:
        assert f"##INFO=<ID={field.key}," not in header_text


def test_header_records_the_source_and_its_citation() -> None:
    context = TrackContext(
        cell_line="MV4-11",
        sample_id="ACH-000045",
        source="DepMap Public 24Q4",
        source_build=GenomeBuild.hg38,
        target_build=GenomeBuild.hg38,
        citation="doi:10.0/x (CC BY 4.0)",
    )
    header_text = str(build_header(context, "0.1.0"))
    assert "##cellme_sourceStudy=DepMap Public 24Q4" in header_text
    assert "##cellme_sourceCitation=doi:10.0/x (CC BY 4.0)" in header_text
    assert "##cellme_sourceCitation" not in str(build_header(CONTEXT, "0.1.0"))


def test_header_contigs_are_chr_prefixed_by_default() -> None:
    header_text = str(build_header(CONTEXT, "0.1.0"))
    for index in range(1, 23):
        assert f"##contig=<ID=chr{index}," in header_text
    assert "##contig=<ID=chrX," in header_text
    assert "##contig=<ID=chrY," in header_text
    # The mitochondrion is emitted as UCSC chrM at its rCRS length, never chrMT.
    assert "##contig=<ID=chrM,length=16569>" in header_text
    assert "chrMT" not in header_text
    # No unprefixed primary contig leaks into the default (UCSC) header.
    assert "##contig=<ID=1," not in header_text


def test_ensembl_contig_style_header_is_unprefixed() -> None:
    header_text = str(build_header(CONTEXT, "0.1.0", contig_style=ContigStyle.ensembl))
    assert "##contig=<ID=17,length=83257441>" in header_text
    assert "##contig=<ID=MT,length=16569>" in header_text
    assert "##contig=<ID=chr17," not in header_text
    assert "chrM" not in header_text


def _write_primary_fasta(tmp_path: Path, *, style: str = "ucsc") -> Path:
    """Write a minimal FASTA with all 25 primary contigs plus one extra."""
    prefix = "chr" if style == "ucsc" else ""
    mt = "chrM" if style == "ucsc" else "MT"
    lines = []
    for i in list(range(1, 23)) + ["X", "Y"]:
        lines.append(f">{prefix}{i}\nACGT\n")
    lines.append(f">{mt}\nACGT\n")
    lines.append(">chrExtra\nGGCC\n")
    fasta_path = tmp_path / "ref.fa"
    fasta_path.write_text("".join(lines))
    pysam.faidx(str(fasta_path))
    return fasta_path


def test_header_uses_reference_sequence_dictionary_when_provided(tmp_path: Path) -> None:
    fasta_path = _write_primary_fasta(tmp_path)
    header_text = str(build_header(CONTEXT, "0.1.0", reference=fasta_path))
    contig_lines = [line for line in header_text.splitlines() if line.startswith("##contig")]
    assert contig_lines[0] == "##contig=<ID=chr1,length=4>"
    assert contig_lines[16] == "##contig=<ID=chr17,length=4>"
    assert contig_lines[24] == "##contig=<ID=chrM,length=4>"
    assert contig_lines[25] == "##contig=<ID=chrExtra,length=4>"
    assert len(contig_lines) == 26
    assert "##reference=ref.fa" in header_text


def test_header_emits_reference_checksum_from_sibling_md5(tmp_path: Path) -> None:
    fasta_path = _write_primary_fasta(tmp_path)
    (tmp_path / "ref.fa.md5").write_text("abc123def456  ref.fa\n")
    header_text = str(build_header(CONTEXT, "0.1.0", reference=fasta_path))
    assert "##reference_checksum=abc123def456" in header_text


def test_header_omits_reference_checksum_when_no_sibling(tmp_path: Path) -> None:
    fasta_path = _write_primary_fasta(tmp_path)
    header_text = str(build_header(CONTEXT, "0.1.0", reference=fasta_path))
    assert "##reference_checksum" not in header_text


def test_header_reference_raises_when_fewer_than_25_contigs(tmp_path: Path) -> None:
    fasta_path = tmp_path / "ref.fa"
    fasta_path.write_text(">chr1\nACGT\n>chrExtra\nGG\n")
    pysam.faidx(str(fasta_path))
    from cellme.vcf import ReferenceContigError

    with pytest.raises(ReferenceContigError, match="has 2 contigs"):
        build_header(CONTEXT, "0.1.0", reference=fasta_path)


def test_header_reference_raises_when_non_primary_in_first_25(tmp_path: Path) -> None:
    lines = [">chrExtra\nACGT\n"]
    for i in list(range(1, 23)) + ["X", "Y"]:
        lines.append(f">chr{i}\nACGT\n")
    lines.append(">chrM\nACGT\n")
    fasta_path = tmp_path / "ref.fa"
    fasta_path.write_text("".join(lines))
    pysam.faidx(str(fasta_path))
    from cellme.vcf import ReferenceContigError

    with pytest.raises(ReferenceContigError, match="Expected primary-assembly contig"):
        build_header(CONTEXT, "0.1.0", reference=fasta_path)


def test_header_reference_raises_on_misordered_primary_contigs(tmp_path: Path) -> None:
    lines = []
    for i in [2, 1] + list(range(3, 23)) + ["X", "Y"]:
        lines.append(f">chr{i}\nACGT\n")
    lines.append(">chrM\nACGT\n")
    fasta_path = tmp_path / "ref.fa"
    fasta_path.write_text("".join(lines))
    pysam.faidx(str(fasta_path))
    from cellme.vcf import ReferenceContigError

    with pytest.raises(ReferenceContigError, match="Expected primary-assembly contig"):
        build_header(CONTEXT, "0.1.0", reference=fasta_path)


def test_written_record_chrom_is_chr_prefixed_by_default(tmp_path: Path) -> None:
    records, _dropped = build_records(
        [make_mutation()], SAME_BUILD_CONTEXT, lift_position=None, anchor_base=None
    )
    header = build_header(SAME_BUILD_CONTEXT, "0.1.0")
    output = tmp_path / "molt4.vcf"
    write_vcf(records, header, output)
    with pysam.VariantFile(str(output)) as vcf:
        assert [record.contig for record in vcf] == ["chr17"]


def test_written_mitochondrial_record_chrom_is_chr_m_not_chr_mt(tmp_path: Path) -> None:
    mutation = make_mutation(
        gene="MT-ND1",
        chromosome="MT",
        start_position=10,
        end_position=10,
        reference_allele="G",
        variant_allele="A",
    )
    records, dropped = build_records(
        [mutation], SAME_BUILD_CONTEXT, lift_position=None, anchor_base=None
    )
    assert dropped == 0
    header = build_header(SAME_BUILD_CONTEXT, "0.1.0")
    output = tmp_path / "mt.vcf"
    write_vcf(records, header, output)
    with pysam.VariantFile(str(output)) as vcf:
        assert [record.contig for record in vcf] == ["chrM"]


def test_ensembl_contig_style_writes_unprefixed_record(tmp_path: Path) -> None:
    records, _dropped = build_records(
        [make_mutation()], SAME_BUILD_CONTEXT, lift_position=None, anchor_base=None
    )
    header = build_header(SAME_BUILD_CONTEXT, "0.1.0", contig_style=ContigStyle.ensembl)
    output = tmp_path / "molt4.ensembl.vcf"
    write_vcf(records, header, output, contig_style=ContigStyle.ensembl)
    with pysam.VariantFile(str(output)) as vcf:
        assert [record.contig for record in vcf] == ["17"]


def lift_in_place(_chromosome: str, position: int) -> LiftedCoordinate:
    return LiftedCoordinate(position=position, negative_strand=False)


def test_lifted_record_validates_against_chr_named_reference(tmp_path: Path) -> None:
    # A lifted record keeps its contig internally in Ensembl (unprefixed) form, so
    # it still resolves against a reference whose contigs carry the UCSC chr prefix.
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chr17\nACGTACGTACGT\n")
    pysam.faidx(str(fasta))
    reference_lookup = make_reference_lookup(fasta)
    assert reference_lookup is not None
    mutation = make_mutation(
        start_position=3, end_position=3, reference_allele="G", variant_allele="A"
    )
    record = build_record(mutation, CONTEXT, lift_position=lift_in_place, anchor_base=None)
    assert record is not None
    assert record.contig == "17"
    assert record.info["LIFTED"] is True
    validate_reference_allele(record, mutation, CONTEXT, reference_lookup)


def _one_record_and_header() -> tuple[list[VcfRecord], "pysam.VariantHeader"]:
    records, _dropped = build_records(
        [make_mutation()], SAME_BUILD_CONTEXT, lift_position=None, anchor_base=None
    )
    return records, build_header(SAME_BUILD_CONTEXT, "0.1.0")


def test_write_vcf_plain_path_is_uncompressed_and_unindexed(tmp_path: Path) -> None:
    records, header = _one_record_and_header()
    output = tmp_path / "molt4.vcf"

    write_vcf(records, header, output)

    assert output.read_bytes()[:2] != b"\x1f\x8b"  # not gzip-compressed
    assert not (tmp_path / "molt4.vcf.tbi").exists()
    with pysam.VariantFile(str(output)) as vcf:
        assert [record.info["GENE"] for record in vcf] == ["TP53"]


def test_write_vcf_gz_path_is_bgzipped_and_tabix_indexed(tmp_path: Path) -> None:
    records, header = _one_record_and_header()
    output = tmp_path / "molt4.vcf.gz"

    write_vcf(records, header, output)

    # BGZF is gzip with the extra-field flag (FLG.FEXTRA) set: magic 1f 8b 08 04.
    assert output.read_bytes()[:4] == b"\x1f\x8b\x08\x04"
    assert (tmp_path / "molt4.vcf.gz.tbi").exists()
    with pysam.VariantFile(str(output)) as vcf:
        assert [record.info["GENE"] for record in vcf] == ["TP53"]


def test_percent_encode_info_value_encodes_spaces() -> None:
    assert (
        _percent_encode_info_value("cBioPortal CCLE ccle_broad_2019")
        == "cBioPortal%20CCLE%20ccle_broad_2019"
    )


def test_percent_encode_info_value_encodes_reserved_characters() -> None:
    assert _percent_encode_info_value("a;b=c%d,e") == "a%3Bb%3Dc%25d%2Ce"


def test_percent_encode_info_value_passes_through_non_strings() -> None:
    assert _percent_encode_info_value(42) == 42
    assert _percent_encode_info_value(True) is True


def test_written_vcf_has_no_whitespace_in_info(tmp_path: Path) -> None:
    records, header = _one_record_and_header()
    output = tmp_path / "test.vcf"

    write_vcf(records, header, output)

    for line in output.read_text().splitlines():
        if line.startswith("#"):
            continue
        info_field = line.split("\t")[7]
        assert " " not in info_field, f"whitespace found in INFO: {info_field}"


LOSS = CopyNumberSegment("17", 443423, 10309479, 3.0, 1.0, False)
NEUTRAL = CopyNumberSegment("17", 10390201, 20865761, 4.0, 2.0, False)
NEUTRAL_LOH = CopyNumberSegment("9", 15174766, 32450162, 4.0, 0.0, True)
GAIN = CopyNumberSegment("17", 40416626, 78439467, 5.0, None, False)
TETRAPLOID = CopyNumberProfile("PR-JIWarm", 4.2399, (GAIN, NEUTRAL, LOSS, NEUTRAL_LOH))


def test_copy_number_record_is_a_symbolic_allele_anchored_before_the_segment() -> None:
    record = build_copy_number_record(
        LOSS,
        CopyNumberEvent.DEL,
        TETRAPLOID,
        SAME_BUILD_CONTEXT,
        anchor_base=None,
    )
    assert (record.contig, record.position, record.end) == ("17", 443422, 10309479)
    assert (record.reference_allele, record.alternate_allele) == ("N", "<DEL>")
    assert record.info == {
        "SVTYPE": "DEL",
        "IMPRECISE": True,
        "CN": 3,
        "ABSOLUTE_CN": 3.0,
        "MINOR_CN": 1.0,
        "CN_BASELINE": 4,
        "PLOIDY": 4.24,
        "CELL_LINE": "MOLT4",
        "SAMPLE_ID": "MOLT4_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE",
        "SOURCE": "cBioPortal CCLE ccle_broad_2019",
        "ORIGINAL_BUILD": "GRCh37",
        "ANCHOR": "placeholder",
    }


def test_copy_number_record_reads_its_anchor_from_the_reference_and_flags_loh() -> None:
    record = build_copy_number_record(
        NEUTRAL_LOH,
        CopyNumberEvent.CNV,
        TETRAPLOID,
        SAME_BUILD_CONTEXT,
        anchor_base=lambda _chromosome, _position: "C",
    )
    assert (record.reference_allele, record.alternate_allele) == ("C", "<CNV>")
    assert record.info["ANCHOR"] == "reference"
    assert record.info["LOH"] is True
    assert record.info["MINOR_CN"] == 0.0


def test_copy_number_record_takes_its_lifted_span_and_keeps_the_source_locus() -> None:
    record = build_copy_number_record(
        GAIN,
        CopyNumberEvent.DUP,
        TETRAPLOID,
        CONTEXT,
        anchor_base=None,
        lifted_span=(40516626, 78539467),
    )
    assert (record.position, record.end) == (40516625, 78539467)
    assert record.info["ORIGINAL_LOCUS"] == "chr17:40416626-78439467"
    assert record.info["LIFTED"] is True
    assert "MINOR_CN" not in record.info


def test_copy_number_records_keep_only_alterations_in_contig_order() -> None:
    records, dropped = build_copy_number_records(
        TETRAPLOID, SAME_BUILD_CONTEXT, lift_interval=None, anchor_base=None
    )
    assert dropped == 0
    assert [(record.contig, record.alternate_allele) for record in records] == [
        ("9", "<CNV>"),
        ("17", "<DEL>"),
        ("17", "<DUP>"),
    ]


def lift_by_start(spans: dict[int, list[tuple[int, int]]]) -> LiftInterval:
    """Return an interval lifter that maps each segment, by its start, to fixed target spans."""

    def lift(_contig: str, start: int, _end: int) -> LiftedInterval:
        lifted = spans.get(start, [])
        return LiftedInterval(lifted, sum(end - first + 1 for first, end in lifted))

    return lift


def test_copy_number_records_write_one_record_per_lifted_span() -> None:
    lift = lift_by_start({GAIN.start: [(40516626, 50000000), (50300001, 78539467)]})
    profile = CopyNumberProfile("PR-JIWarm", 4.2399, (GAIN,))
    records, dropped = build_copy_number_records(
        profile, CONTEXT, lift_interval=lift, anchor_base=None
    )
    assert dropped == 0
    assert [(record.position, record.end) for record in records] == [
        (40516625, 50000000),
        (50300000, 78539467),
    ]
    assert {record.info["ORIGINAL_LOCUS"] for record in records} == {"chr17:40416626-78439467"}


def test_copy_number_records_leave_out_target_bases_two_segments_lift_onto() -> None:
    lift = lift_by_start({
        GAIN.start: [(40000001, 80000000)],
        NEUTRAL.start: [(50000001, 50100000)],
        LOSS.start: [(100001, 10000000), (79000001, 81000000)],
        NEUTRAL_LOH.start: [(15000001, 32000000)],
    })
    records, dropped = build_copy_number_records(
        TETRAPLOID, CONTEXT, lift_interval=lift, anchor_base=None
    )
    assert dropped == 0
    assert [(r.contig, r.alternate_allele, r.position, r.end) for r in records] == [
        ("9", "<CNV>", 15000000, 32000000),
        ("17", "<DEL>", 100000, 10000000),
        ("17", "<DUP>", 40000000, 50000000),
        ("17", "<DUP>", 50100000, 79000000),
        ("17", "<DEL>", 80000000, 81000000),
    ]


SECOND_GAIN = CopyNumberSegment("17", 79000001, 80000000, 5.2, None, False)


def test_copy_number_records_give_shared_bases_to_the_first_segment_with_the_same_call(
    caplog: pytest.LogCaptureFixture,
) -> None:
    lift = lift_by_start({
        GAIN.start: [(1, 1_000_000)],
        SECOND_GAIN.start: [(500_001, 1_500_000)],
        LOSS.start: [(900_001, 2_000_000)],
    })
    profile = CopyNumberProfile("PR-JIWarm", 4.2399, (GAIN, SECOND_GAIN, LOSS))
    with caplog.at_level(logging.WARNING, logger="cellme"):
        records, dropped = build_copy_number_records(
            profile, CONTEXT, lift_interval=lift, anchor_base=None
        )
    assert [(r.alternate_allele, r.position, r.end) for r in records] == [
        ("<DUP>", 1, 900_000),
        ("<DEL>", 1_500_000, 2_000_000),
    ]
    assert dropped == 0
    assert caplog.text == ""


def test_copy_number_records_drop_a_part_left_too_small_by_shared_bases(
    caplog: pytest.LogCaptureFixture,
) -> None:
    lift = lift_by_start({
        GAIN.start: [(40_000_001, 80_000_000)],
        NEUTRAL.start: [(40_000_011, 80_000_000)],
    })
    profile = CopyNumberProfile("PR-JIWarm", 4.2399, (GAIN, NEUTRAL))
    with caplog.at_level(logging.WARNING, logger="cellme"):
        records, dropped = build_copy_number_records(
            profile, CONTEXT, lift_interval=lift, anchor_base=None
        )
    assert (records, dropped) == ([], 1)
    assert "chr17:40416626-78439467" in caplog.text


def test_copy_number_record_starts_at_the_first_base_of_a_contig() -> None:
    segment = CopyNumberSegment("17", 1, 500000, 3.0, 1.0, False)
    record = build_copy_number_record(
        segment, CopyNumberEvent.DEL, TETRAPLOID, SAME_BUILD_CONTEXT, anchor_base=None
    )
    assert (record.position, record.end) == (1, 500000)


def test_copy_number_record_rounds_its_whole_copies_from_the_written_copy_number() -> None:
    segment = CopyNumberSegment("17", 1001, 2000, 10.498, None, False)
    record = build_copy_number_record(
        segment, CopyNumberEvent.DUP, TETRAPLOID, SAME_BUILD_CONTEXT, anchor_base=None
    )
    assert (record.info["ABSOLUTE_CN"], record.info["CN"]) == (10.5, 11)


def test_copy_number_records_keep_spans_that_only_touch() -> None:
    lift = lift_by_start({LOSS.start: [(1001, 2000)], GAIN.start: [(2001, 3000)]})
    profile = CopyNumberProfile("PR-JIWarm", 4.2399, (LOSS, GAIN))
    records, _ = build_copy_number_records(profile, CONTEXT, lift_interval=lift, anchor_base=None)
    assert [(record.position, record.end) for record in records] == [(1000, 2000), (2000, 3000)]


def test_copy_number_records_drop_a_segment_off_the_target_build(
    caplog: pytest.LogCaptureFixture,
) -> None:
    unplaced = CopyNumberSegment("GL000192.1", 1, 500000, 1.0, 0.0, True)
    profile = CopyNumberProfile("PR-JIWarm", 4.2399, (unplaced, GAIN))
    with caplog.at_level(logging.WARNING, logger="cellme"):
        records, dropped = build_copy_number_records(
            profile, SAME_BUILD_CONTEXT, lift_interval=None, anchor_base=None
        )
    assert ([record.contig for record in records], dropped) == (["17"], 1)
    assert "chrGL000192.1:1-500000" in caplog.text


def test_copy_number_records_drop_a_segment_that_does_not_lift(
    caplog: pytest.LogCaptureFixture,
) -> None:
    lift = lift_by_start({NEUTRAL_LOH.start: [(15274766, 32550162)]})
    with caplog.at_level(logging.WARNING, logger="cellme"):
        records, dropped = build_copy_number_records(
            TETRAPLOID, CONTEXT, lift_interval=lift, anchor_base=None
        )
    assert ([record.contig for record in records], dropped) == (["9"], 2)
    assert "chr17:443423-10309479" in caplog.text


def test_header_declares_the_copy_number_alleles_and_profile() -> None:
    header_text = str(build_header(SAME_BUILD_CONTEXT, "0.1.0", copy_number=TETRAPLOID))
    for allele in ("DEL", "DUP", "CNV"):
        assert f"##ALT=<ID={allele}," in header_text
    assert "##cellme_copyNumberProfile=PR-JIWarm" in header_text
    assert "##cellme_ploidy=4.24" in header_text
    assert "##cellme_copyNumberBaseline=4" in header_text
    for field in COPY_NUMBER_INFO_FIELDS:
        assert f"##INFO=<ID={field.key}," in header_text
    assert "cellme_ploidy" not in str(build_header(SAME_BUILD_CONTEXT, "0.1.0"))


def test_written_copy_number_record_spans_to_its_end(tmp_path: Path) -> None:
    records, _ = build_copy_number_records(
        TETRAPLOID, SAME_BUILD_CONTEXT, lift_interval=None, anchor_base=None
    )
    output = tmp_path / "out.vcf.gz"
    header = build_header(SAME_BUILD_CONTEXT, "0.1.0", copy_number=TETRAPLOID)
    write_vcf(records, header, output)
    with pysam.VariantFile(str(output)) as vcf:
        (loss,) = list(vcf.fetch("chr17", 7_661_778, 7_687_550))
    assert (loss.pos, loss.stop, loss.alts) == (443422, 10309479, ("<DEL>",))
    assert (loss.info["SVTYPE"], loss.info["CN"], loss.info["MINOR_CN"]) == ("DEL", 3, 1.0)
    assert loss.info["ABSOLUTE_CN"] == 3.0
    assert loss.info["IMPRECISE"] is True
