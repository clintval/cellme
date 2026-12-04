import csv
import hashlib
from collections.abc import Iterator
from pathlib import Path

import pytest
import requests

from cellme.cbioportal import AmbiguousCellLineError
from cellme.cbioportal import CellLineNotFoundError
from cellme.depmap import DepMapModel
from cellme.depmap import DepMapRelease
from cellme.depmap import FigshareFile
from cellme.depmap import NoMutationCallsError
from cellme.depmap import cache_directory
from cellme.depmap import fetch_release_file
from cellme.depmap import mutation_from_row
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

FLT3_ITD_ROW = {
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


def _row(**overrides: str) -> dict[str, str]:
    return {**FLT3_ITD_ROW, **overrides}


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
            Pos="935889",
            Ref="ACCCG",
            Alt="A",
            VariantInfo="frameshift_variant",
            ProteinChange="p.A322VfsTer56",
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
    mutation = mutation_from_row(_row(Ref=ref, Alt=alt, VariantInfo="missense_variant"))
    assert (mutation.start_position, mutation.end_position) == (28034117, 28034116 + len(ref))
    assert (mutation.reference_allele, mutation.variant_allele) == (ref, alt)
    assert mutation.anchor_base is None
    assert mutation.variant_type == variant_type
    assert mutation.variant_class == "Missense_Mutation"


@pytest.mark.parametrize(
    "consequence, ref, alt, expected",
    [
        ("stop_gained&frameshift_variant", "G", "T", "Nonsense_Mutation"),
        ("frameshift_variant&splice_region_variant", "G", "GA", "Frame_Shift_Ins"),
        ("protein_altering_variant", "GACG", "G", "In_Frame_Del"),
        ("protein_altering_variant", "GA", "G", "Frame_Shift_Del"),
        ("protein_altering_variant", "GA", "TC", "Missense_Mutation"),
        ("coding_sequence_variant", "GA", "G", "Missense_Mutation"),
        ("splice_donor_variant&intron_variant", "G", "A", "Splice_Site"),
        ("upstream_gene_variant", "G", "A", "5'Flank"),
        ("mature_miRNA_variant", "G", "A", "mature_miRNA_variant"),
    ],
)
def test_mutation_from_row_maps_vep_consequences_to_maf_classes(
    consequence: str, ref: str, alt: str, expected: str
) -> None:
    assert mutation_from_row(_row(Ref=ref, Alt=alt, VariantInfo=consequence)).variant_class == (
        expected
    )


def test_mutation_from_row_handles_missing_annotations_and_the_mitochondrion() -> None:
    mutation = mutation_from_row(
        _row(Chrom="chrM", Ref="G", Alt="A", ProteinChange="", EntrezGeneID="", VepManeSelect="")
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
            },
            {
                "ModelID": "ACH-003000",
                "CellLineName": "NEW-1",
                "StrippedCellLineName": "NEW1",
                "CCLEName": "",
                "RRID": "",
                "OncotreeLineage": "",
            },
        ],
    )
    assert read_models(path) == [
        MV411,
        DepMapModel("ACH-003000", "NEW-1", "NEW1", None, None, None),
    ]


def test_read_mutations_keeps_only_the_model(tmp_path: Path) -> None:
    path = _write_csv(
        tmp_path / "OmicsSomaticMutations.csv",
        [FLT3_ITD_ROW, _row(ModelID="ACH-000362", HugoSymbol="NRAS")],
    )
    assert [mutation.gene for mutation in read_mutations(path, MV411)] == ["FLT3"]


def test_read_mutations_rejects_a_model_without_calls(tmp_path: Path) -> None:
    path = _write_csv(tmp_path / "OmicsSomaticMutations.csv", [FLT3_ITD_ROW])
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
