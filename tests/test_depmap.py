import csv
import hashlib
from collections.abc import Iterator
from dataclasses import replace
from pathlib import Path
from typing import Any

import pytest
import requests

from cellme.cbioportal import AmbiguousCellLineError
from cellme.cbioportal import CellLineNotFoundError
from cellme.depmap import DepMapModel
from cellme.depmap import DepMapRelease
from cellme.depmap import FigshareFile
from cellme.depmap import MutationRow
from cellme.depmap import NoMutationCallsError
from cellme.depmap import ReleaseTableError
from cellme.depmap import cache_directory
from cellme.depmap import fetch_release_file
from cellme.depmap import mutation_from_row
from cellme.depmap import read_copy_number
from cellme.depmap import read_models
from cellme.depmap import read_mutations
from cellme.depmap import resolve_model
from cellme.sources import SourceUnavailableError

MV411 = DepMapModel(
    model_id="ACH-000045",
    cell_line_name="MV4-11",
    stripped_cell_line_name="MV411",
    ccle_name="MV411_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE",
    rrid="CVCL_0064",
    lineage="Myeloid",
)

MOLM13 = DepMapModel(
    model_id="ACH-000362",
    cell_line_name="MOLM-13",
    stripped_cell_line_name="MOLM13",
    ccle_name="MOLM13_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE",
    rrid="CVCL_2119",
    lineage="Myeloid",
)

FLT3_ITD_ROW = MutationRow(
    chromosome="chr13",
    position=28034117,
    reference="A",
    alternate="AGATCATATTCATATTCTCTGAAATCAACGT",
    consequence=("inframe_insertion",),
    protein_change="p.D600_L601insHVDFREYEYD",
    gene="FLT3",
    entrez_gene_id=2322,
    mane_select="NM_004119.3",
    model_id="ACH-000045",
)

FLT3_ITD_CSV_ROW = {
    "Chrom": "chr13",
    "Pos": "28034117",
    "Ref": "A",
    "Alt": "AGATCATATTCATATTCTCTGAAATCAACGT",
    "VariantType": "insertion",
    "VariantInfo": "inframe_insertion",
    "ProteinChange": "p.D600_L601insHVDFREYEYD",
    "HugoSymbol": "FLT3",
    "EntrezGeneID": "2322",
    "VepManeSelect": "NM_004119.3",
    "ModelID": "ACH-000045",
}


def _row(**overrides: Any) -> MutationRow:
    return replace(FLT3_ITD_ROW, **overrides)


def test_mutation_from_row_splits_the_anchor_off_an_insertion() -> None:
    mutation = mutation_from_row(FLT3_ITD_ROW)
    assert mutation.chromosome == "13"
    assert (mutation.start_position, mutation.end_position) == (28034117, 28034118)
    assert mutation.reference_allele == "-"
    assert mutation.variant_allele == "GATCATATTCATATTCTCTGAAATCAACGT"
    assert mutation.anchor_base == "A"
    assert mutation.variant_type == "INS"
    assert mutation.variant_class == "In_Frame_Ins"
    assert mutation.protein_change == "D600_L601insHVDFREYEYD"
    assert (mutation.protein_pos_start, mutation.protein_pos_end) == (600, 601)
    assert mutation.entrez_gene_id == 2322
    assert mutation.refseq_mrna_id == "NM_004119.3"
    assert mutation.ncbi_build == "GRCh38"


def test_mutation_from_row_splits_the_anchor_off_a_deletion() -> None:
    mutation = mutation_from_row(
        _row(
            position=935889,
            reference="ACCCG",
            alternate="A",
            consequence=("frameshift_variant",),
            protein_change="p.A322VfsTer56",
        )
    )
    assert (mutation.start_position, mutation.end_position) == (935890, 935893)
    assert (mutation.reference_allele, mutation.variant_allele) == ("CCCG", "-")
    assert mutation.anchor_base == "A"
    assert mutation.variant_type == "DEL"
    assert mutation.variant_class == "Frame_Shift_Del"
    assert mutation.protein_change == "A322Vfs*56"
    assert (mutation.protein_pos_start, mutation.protein_pos_end) == (322, 322)


@pytest.mark.parametrize(
    "ref, alt, variant_type",
    [("G", "A", "SNP"), ("GC", "AA", "DNP"), ("GCA", "AAT", "TNP"), ("GCAT", "AATC", "ONP")],
)
def test_mutation_from_row_keeps_substitutions_whole(ref: str, alt: str, variant_type: str) -> None:
    mutation = mutation_from_row(
        _row(reference=ref, alternate=alt, consequence=("missense_variant",))
    )
    assert (mutation.start_position, mutation.end_position) == (28034117, 28034116 + len(ref))
    assert (mutation.reference_allele, mutation.variant_allele) == (ref, alt)
    assert mutation.anchor_base is None
    assert mutation.variant_type == variant_type
    assert mutation.variant_class == "Missense_Mutation"


@pytest.mark.parametrize(
    "consequence, ref, alt, expected",
    [
        (("stop_gained", "frameshift_variant"), "G", "T", "Nonsense_Mutation"),
        (("frameshift_variant", "splice_region_variant"), "G", "GA", "Frame_Shift_Ins"),
        (("protein_altering_variant",), "GACG", "G", "In_Frame_Del"),
        (("protein_altering_variant",), "GA", "G", "Frame_Shift_Del"),
        (("protein_altering_variant",), "GA", "TC", "Missense_Mutation"),
        (("coding_sequence_variant",), "GA", "G", "Missense_Mutation"),
        (("splice_donor_variant", "intron_variant"), "G", "A", "Splice_Site"),
        (("upstream_gene_variant",), "G", "A", "5'Flank"),
        (("mature_miRNA_variant",), "G", "A", "mature_miRNA_variant"),
        ((), "G", "A", ""),
    ],
)
def test_mutation_from_row_maps_vep_consequences_to_maf_classes(
    consequence: tuple[str, ...], ref: str, alt: str, expected: str
) -> None:
    row = _row(reference=ref, alternate=alt, consequence=consequence)
    assert mutation_from_row(row).variant_class == expected


def test_mutation_from_row_handles_missing_annotations_and_the_mitochondrion() -> None:
    mutation = mutation_from_row(
        _row(
            chromosome="chrM",
            reference="G",
            alternate="A",
            protein_change=None,
            entrez_gene_id=None,
            mane_select=None,
        )
    )
    assert mutation.chromosome == "MT"
    assert mutation.protein_change is None
    assert (mutation.protein_pos_start, mutation.protein_pos_end) == (None, None)
    assert mutation.entrez_gene_id is None
    assert mutation.refseq_mrna_id is None


@pytest.mark.parametrize(
    "query", ["MV4-11", "mv411", "MV-4-11", "ACH-000045", "CVCL_0064", MV411.ccle_name]
)
def test_resolve_model_matches_every_identifier(query: str) -> None:
    assert resolve_model(query, [MOLM13, MV411]) == MV411


def test_resolve_model_rejects_an_ambiguous_name() -> None:
    twin = DepMapModel("ACH-999999", "MV4-11", "MV411", None, None, None)
    with pytest.raises(AmbiguousCellLineError, match="ACH-000045 .*ACH-999999"):
        resolve_model("MV4-11", [MV411, twin])


def test_resolve_model_suggests_close_names() -> None:
    with pytest.raises(CellLineNotFoundError, match="Did you mean: MOLM-13"):
        resolve_model("MOLM-31", [MOLM13, MV411])


def test_resolve_model_reports_no_close_names() -> None:
    with pytest.raises(CellLineNotFoundError, match="No close matches"):
        resolve_model("JURKAT", [MOLM13, MV411])


def _write_csv(path: Path, rows: list[dict[str, str]]) -> Path:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return path


def test_read_models_parses_identifiers(tmp_path: Path) -> None:
    path = _write_csv(
        tmp_path / "Model.csv",
        [
            {
                "ModelID": "ACH-000045",
                "CellLineName": "MV4-11",
                "StrippedCellLineName": "MV411",
                "CCLEName": "MV411_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE",
                "RRID": "CVCL_0064",
                "OncotreeLineage": "Myeloid",
                "Sex": "Male",
            },
            {
                "ModelID": "ACH-003000",
                "CellLineName": "NEW-1",
                "StrippedCellLineName": "NEW1",
                "CCLEName": "",
                "RRID": "",
                "OncotreeLineage": "",
                "Sex": "",
            },
        ],
    )
    assert read_models(path) == [
        MV411,
        DepMapModel("ACH-003000", "NEW-1", "NEW1", None, None, None),
    ]


def test_read_models_strips_padded_identifiers(tmp_path: Path) -> None:
    path = _write_csv(
        tmp_path / "Model.csv",
        [
            {
                "ModelID": "ACH-002648",
                "CellLineName": "CX-03",
                "StrippedCellLineName": "CX03",
                "CCLEName": " ",
                "RRID": " CVCL_RQ40",
                "OncotreeLineage": "Bowel",
            }
        ],
    )
    assert read_models(path) == [
        DepMapModel("ACH-002648", "CX-03", "CX03", None, "CVCL_RQ40", "Bowel")
    ]


def test_read_models_matches_columns_by_name_in_any_order(tmp_path: Path) -> None:
    row = {
        "OncotreeLineage": "Myeloid",
        "RRID": "CVCL_0064",
        "CCLEName": "MV411_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE",
        "StrippedCellLineName": "MV411",
        "CellLineName": "MV4-11",
        "ModelID": "ACH-000045",
    }
    assert read_models(_write_csv(tmp_path / "Model.csv", [row])) == [MV411]


def test_read_models_treats_no_row_as_a_comment(tmp_path: Path) -> None:
    row = {
        "ModelID": "#ACH-9",
        "CellLineName": "HASH-9",
        "StrippedCellLineName": "HASH9",
        "CCLEName": "",
        "RRID": "",
        "OncotreeLineage": "",
    }
    models = read_models(_write_csv(tmp_path / "Model.csv", [row]))
    assert [model.model_id for model in models] == ["#ACH-9"]


def test_read_models_rejects_a_table_missing_a_column(tmp_path: Path) -> None:
    row = {"ModelID": "ACH-000045", "CellLineName": "MV4-11", "StrippedCellLineName": "MV411"}
    missing = r"Missing from header: \['CCLEName', 'RRID', 'OncotreeLineage'\]"
    with pytest.raises(ReleaseTableError, match=missing):
        read_models(_write_csv(tmp_path / "Model.csv", [row]))


def test_read_models_rejects_a_short_row(tmp_path: Path) -> None:
    path = tmp_path / "Model.csv"
    path.write_text(
        "ModelID,CellLineName,StrippedCellLineName,CCLEName,RRID,OncotreeLineage\n"
        "ACH-000045,MV4-11,MV411\n"
    )
    with pytest.raises(ReleaseTableError, match="line 2"):
        read_models(path)


def test_read_models_skips_a_byte_order_mark_and_reads_a_quoted_comma(tmp_path: Path) -> None:
    row = {
        "ModelID": "ACH-000040",
        "CellLineName": "G-292, clone A141B1",
        "StrippedCellLineName": "G292CLONEA141B1",
        "CCLEName": "",
        "RRID": "CVCL_2909",
        "OncotreeLineage": "Bone",
    }
    path = tmp_path / "Model.csv"
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(row))
        writer.writeheader()
        writer.writerow(row)
    (model,) = read_models(path)
    assert (model.model_id, model.cell_line_name) == ("ACH-000040", "G-292, clone A141B1")


def test_read_mutations_keeps_only_the_model(tmp_path: Path) -> None:
    path = _write_csv(
        tmp_path / "OmicsSomaticMutations.csv",
        [FLT3_ITD_CSV_ROW, {**FLT3_ITD_CSV_ROW, "ModelID": "ACH-000362", "HugoSymbol": "NRAS"}],
    )
    assert read_mutations(path, MV411) == [mutation_from_row(FLT3_ITD_ROW)]


def test_read_mutations_reads_empty_cells_as_missing(tmp_path: Path) -> None:
    row = {**FLT3_ITD_CSV_ROW, "ProteinChange": "", "EntrezGeneID": "", "VepManeSelect": ""}
    path = _write_csv(tmp_path / "OmicsSomaticMutations.csv", [row])
    (mutation,) = read_mutations(path, MV411)
    assert mutation.protein_change is None
    assert mutation.entrez_gene_id is None
    assert mutation.refseq_mrna_id is None


def test_read_mutations_reads_an_entrez_gene_id_written_as_a_float(tmp_path: Path) -> None:
    path = _write_csv(
        tmp_path / "OmicsSomaticMutations.csv", [{**FLT3_ITD_CSV_ROW, "EntrezGeneID": "2322.0"}]
    )
    (mutation,) = read_mutations(path, MV411)
    assert mutation.entrez_gene_id == 2322


def test_read_mutations_reads_padded_and_blank_cells(tmp_path: Path) -> None:
    row = {
        **FLT3_ITD_CSV_ROW,
        "ProteinChange": "  p.D600_L601insHVDFREYEYD ",
        "EntrezGeneID": "  ",
        "VepManeSelect": "   ",
    }
    path = _write_csv(tmp_path / "OmicsSomaticMutations.csv", [row])
    (mutation,) = read_mutations(path, MV411)
    assert mutation.protein_change == "D600_L601insHVDFREYEYD"
    assert mutation.entrez_gene_id is None
    assert mutation.refseq_mrna_id is None


def test_read_mutations_reads_the_consequence_terms_in_order(tmp_path: Path) -> None:
    row = {**FLT3_ITD_CSV_ROW, "VariantInfo": "stop_gained&frameshift_variant", "Alt": "T"}
    path = _write_csv(tmp_path / "OmicsSomaticMutations.csv", [row])
    (mutation,) = read_mutations(path, MV411)
    assert mutation.variant_class == "Nonsense_Mutation"


def test_read_mutations_rejects_a_fractional_entrez_gene_id(tmp_path: Path) -> None:
    row = {**FLT3_ITD_CSV_ROW, "EntrezGeneID": "2322.7"}
    path = _write_csv(tmp_path / "OmicsSomaticMutations.csv", [row])
    with pytest.raises(ReleaseTableError, match="field 'entrez_gene_id' of type int"):
        read_mutations(path, MV411)


def test_read_mutations_rejects_a_malformed_cell_in_another_models_row(tmp_path: Path) -> None:
    other = {**FLT3_ITD_CSV_ROW, "ModelID": "ACH-000362", "Pos": "not-a-position"}
    path = _write_csv(tmp_path / "OmicsSomaticMutations.csv", [FLT3_ITD_CSV_ROW, other])
    with pytest.raises(ReleaseTableError, match=r"field 'position' .* in column 'Pos' on line 3"):
        read_mutations(path, MV411)


def test_read_mutations_rejects_a_model_without_calls(tmp_path: Path) -> None:
    path = _write_csv(tmp_path / "OmicsSomaticMutations.csv", [FLT3_ITD_CSV_ROW])
    with pytest.raises(NoMutationCallsError, match="ACH-000362 \\(MOLM-13\\)"):
        read_mutations(path, MOLM13)


def test_cache_directory_honors_xdg_cache_home(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path))
    assert cache_directory() == tmp_path / "cellme" / "depmap"


class _FakeStream:
    """A minimal stand-in for a streamed requests Response."""

    def __init__(self, payload: bytes) -> None:
        self._payload = payload

    def __enter__(self) -> "_FakeStream":
        return self

    def __exit__(self, *_args: object) -> None:
        return None

    def raise_for_status(self) -> None:
        """Pretend the request succeeded."""

    def iter_content(self, chunk_size: int) -> Iterator[bytes]:
        """Yield the payload in chunks."""
        for start in range(0, len(self._payload), chunk_size):
            yield self._payload[start : start + chunk_size]


class _FakeSession:
    """Count downloads and serve one payload for every URL."""

    def __init__(self, payload: bytes) -> None:
        self.payload = payload
        self.urls: list[str] = []

    def get(self, url: str, **_kwargs: object) -> _FakeStream:
        """Record the URL and return the payload as a stream."""
        self.urls.append(url)
        return _FakeStream(self.payload)


def _release(payload: bytes) -> DepMapRelease:
    file = FigshareFile("Model.csv", 1, hashlib.md5(payload).hexdigest())
    return DepMapRelease(name="99Q9", doi="10.0/x", models=file, mutations=file)


def test_fetch_release_file_downloads_once_then_reuses_the_cache(tmp_path: Path) -> None:
    payload = b"ModelID\nACH-000045\n"
    release = _release(payload)
    session = _FakeSession(payload)
    first = fetch_release_file(release, release.models, session=session, directory=tmp_path)  # type: ignore[arg-type]
    second = fetch_release_file(release, release.models, session=session, directory=tmp_path)  # type: ignore[arg-type]
    assert first == second == tmp_path / "99q9" / "Model.csv"
    assert first.read_bytes() == payload
    assert session.urls == ["https://ndownloader.figshare.com/files/1"]


def test_fetch_release_file_discards_a_corrupt_download(tmp_path: Path) -> None:
    release = _release(b"expected")
    session = _FakeSession(b"corrupted")
    with pytest.raises(ValueError, match="Checksum mismatch"):
        fetch_release_file(release, release.models, session=session, directory=tmp_path)  # type: ignore[arg-type]
    assert list((tmp_path / "99q9").iterdir()) == []


class _OfflineSession:
    """Fail every request as if the network were down."""

    def get(self, _url: str, **_kwargs: object) -> None:
        """Raise a connection error."""
        raise requests.ConnectionError("offline")


def test_fetch_release_file_reports_offline_without_a_cached_copy(tmp_path: Path) -> None:
    release = _release(b"payload")
    with pytest.raises(SourceUnavailableError, match="not cached yet"):
        fetch_release_file(release, release.models, session=_OfflineSession(), directory=tmp_path)  # type: ignore[arg-type]


def _segment_row(profile: str, total: str, minor: str = "2.0", loh: str = "") -> dict[str, str]:
    return {
        "ProfileID": profile,
        "Chromosome": "17",
        "Start": "1001",
        "End": "2000",
        "SegmentAbsoluteCN": total,
        "MinorAlleleAbsoluteCN": minor,
        "LoHStatus": loh,
        "NumProbes": "40",
    }


def _copy_number_tables(
    tmp_path: Path, segments: list[dict[str, str]], ploidy: str = "4.24"
) -> dict[str, Path]:
    """Write a release's copy-number tables for MV4-11 with a default exome and a second genome."""
    profiles = [
        {"ProfileID": "PR-exome", "ModelID": MV411.model_id, "Datatype": "wes", "Stranded": ""},
        {"ProfileID": "PR-genome", "ModelID": MV411.model_id, "Datatype": "wgs", "Stranded": ""},
        {"ProfileID": "PR-rna", "ModelID": MV411.model_id, "Datatype": "rna", "Stranded": "yes"},
        {"ProfileID": "PR-other", "ModelID": MOLM13.model_id, "Datatype": "wgs", "Stranded": ""},
    ]
    defaults = [{"ModelID": MV411.model_id, "ProfileID": "PR-exome", "ProfileType": "dna"}]
    signatures = [
        {"": "PR-exome", "Ploidy": ploidy, "MSIScore": "0.1"},
        {"": "PR-genome", "Ploidy": "2.1", "MSIScore": "0.2"},
    ]
    return {
        "profiles": _write_csv(tmp_path / "profiles.csv", profiles),
        "defaults": _write_csv(tmp_path / "defaults.csv", defaults),
        "segments": _write_csv(tmp_path / "segments.csv", segments),
        "signatures": _write_csv(tmp_path / "signatures.csv", signatures),
    }


def test_read_copy_number_reads_the_default_profile(tmp_path: Path) -> None:
    tables = _copy_number_tables(
        tmp_path,
        [
            _segment_row("PR-exome", "3.0", "0.0", "LOH"),
            _segment_row("PR-exome", "", ""),
            _segment_row("PR-genome", "2.0"),
            _segment_row("PR-other", "9.0"),
        ],
    )
    profile = read_copy_number(**tables, model=MV411)
    assert profile is not None
    assert (profile.profile_id, profile.ploidy) == ("PR-exome", 4.24)
    (segment,) = profile.segments
    assert (segment.chromosome, segment.start, segment.end) == ("17", 1001, 2000)
    assert (segment.total_copies, segment.minor_copies) == (3.0, 0.0)
    assert segment.loss_of_heterozygosity


def test_read_copy_number_falls_back_to_a_profile_with_segments(tmp_path: Path) -> None:
    tables = _copy_number_tables(tmp_path, [_segment_row("PR-genome", "2.0", "")])
    profile = read_copy_number(**tables, model=MV411)
    assert profile is not None
    assert (profile.profile_id, profile.ploidy) == ("PR-genome", 2.1)
    assert profile.segments[0].minor_copies is None


def test_read_copy_number_derives_a_missing_ploidy_from_the_segments(tmp_path: Path) -> None:
    tables = _copy_number_tables(tmp_path, [_segment_row("PR-exome", "3.0")], ploidy="")
    profile = read_copy_number(**tables, model=MV411)
    assert profile is not None
    assert profile.ploidy == 3.0


def test_read_copy_number_is_none_without_segments(tmp_path: Path) -> None:
    tables = _copy_number_tables(tmp_path, [_segment_row("PR-other", "9.0")])
    assert read_copy_number(**tables, model=MV411) is None


@pytest.mark.parametrize(
    "status, loh",
    [
        ("", False),
        ("LOH", True),
        ("COPY-NEUTRAL LOH", True),
        ("WHOLE ARM LOH", True),
        ("WHOLE ARM COPY-NEUTRAL LOH", True),
    ],
)
def test_read_copy_number_reads_every_loh_status(tmp_path: Path, status: str, loh: bool) -> None:
    tables = _copy_number_tables(tmp_path, [_segment_row("PR-exome", "3.0", "0.0", status)])
    profile = read_copy_number(**tables, model=MV411)
    assert profile is not None
    assert profile.segments[0].loss_of_heterozygosity is loh


def test_read_copy_number_rejects_an_unknown_loh_status(tmp_path: Path) -> None:
    tables = _copy_number_tables(tmp_path, [_segment_row("PR-exome", "3.0", "0.0", "loh")])
    with pytest.raises(ReleaseTableError, match="field 'loh_status'"):
        read_copy_number(**tables, model=MV411)


def test_read_copy_number_rejects_a_malformed_cell_in_another_profiles_segment(
    tmp_path: Path,
) -> None:
    segments = [_segment_row("PR-exome", "3.0"), _segment_row("PR-other", "many")]
    tables = _copy_number_tables(tmp_path, segments)
    with pytest.raises(ReleaseTableError, match=r"field 'total_copies' .* on line 3"):
        read_copy_number(**tables, model=MV411)


def test_read_copy_number_rejects_a_segment_table_missing_a_column(tmp_path: Path) -> None:
    segment = {k: v for k, v in _segment_row("PR-exome", "3.0").items() if k != "LoHStatus"}
    tables = _copy_number_tables(tmp_path, [segment])
    with pytest.raises(ReleaseTableError, match=r"Missing from header: \['LoHStatus'\]"):
        read_copy_number(**tables, model=MV411)
