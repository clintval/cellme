import logging
from datetime import date
from pathlib import Path
from typing import Any

import pytest
import requests

from cellme.cellosaurus import CellosaurusClient
from cellme.cellosaurus import CellosaurusUnavailableError
from cellme.cellosaurus import KnownVariant
from cellme.cellosaurus import _parse_entry
from cellme.cellosaurus import check_known_variants
from cellme.cellosaurus import is_called
from cellme.cellosaurus import protein_changes_match
from cellme.vcf import InfoValue
from cellme.vcf import VcfRecord


def _variation(kind: str, genes: list[str], description: str, **extra: str) -> dict[str, Any]:
    return {
        "variation-type": kind,
        "mutation-description": description,
        "xref-list": [{"database": "HGNC", "label": gene} for gene in genes]
        + [{"database": "ClinVar", "accession": "VCV000016270"}],
        **extra,
    }


def _payload(rrid: str = "CVCL_0064", *variations: dict[str, Any], **line: Any) -> dict[str, Any]:
    return {
        "Cellosaurus": {
            "cell-line-list": [
                {
                    "accession-list": [{"type": "primary", "value": rrid}],
                    "name-list": [
                        {"type": "synonym", "value": "MV411"},
                        {"type": "identifier", "value": "MV4-11"},
                    ],
                    "sequence-variation-list": list(variations),
                    **line,
                }
            ]
        }
    }


ITD = _variation(
    "Mutation",
    ["FLT3"],
    "Internal tandem duplication (FLT3-ITD)",
    **{"mutation-type": "Unexplicit", "zygosity-type": "Unspecified"},
)
FUSION = _variation("Gene fusion", ["AFF1", "KMT2A"], "KMT2A-AFF1, MLL-AFF1, ALL-1/AF4")
PTEN = _variation(
    "Mutation",
    ["PTEN"],
    "p.Lys267Argfs*9 (c.800delA) (p.Leu265fs, c.795delA)",
    **{"mutation-type": "Simple", "zygosity-type": "Homozygous"},
)
TP53_WILD_TYPE = _variation("Mutation", ["TP53"], "-", **{"mutation-type": "None_reported"})


def _record(gene: str, protein_change: str | None = None) -> VcfRecord:
    info: dict[str, InfoValue] = {"GENE": gene}
    if protein_change is not None:
        info["PROTEIN_CHANGE"] = protein_change
    return VcfRecord("13", 1, None, "A", "AT", info)


def _known(description: str, gene: str = "PTEN") -> KnownVariant:
    return KnownVariant("Mutation", "Simple", (gene,), description, None)


@pytest.mark.parametrize(
    "description, changes",
    [
        ("p.Lys267Argfs*9 (c.800delA) (p.Leu265fs, c.795delA)", ("K267Rfs*9", "L265fs")),
        ("p.Gln214Ter (c.640C>T)", ("Q214*",)),
        ("p.(Gly12Cys)", ("G12C",)),
        ("p.Asp600_Leu601insHisVal", ("D600_L601insHV",)),
        ("Internal tandem duplication (FLT3-ITD)", ()),
        ("c.1234+1G>A", ()),
    ],
)
def test_known_variant_protein_changes(description: str, changes: tuple[str, ...]) -> None:
    assert _known(description).protein_changes == changes


@pytest.mark.parametrize(
    "curated, called, expected",
    [
        ("G12C", "G12C", True),
        ("G12C", "G12D", False),
        ("R306*", "R306*", True),
        ("K267Rfs*9", "K267Rfs*9", True),
        ("D74fs*21", "D74Gfs*21", True),
        ("D74fs*21", "D74G", False),
        ("S45del", "S45del", True),
        ("S45del", "S46del", False),
        ("D600_L601insHV", "D600_L601insHVDFREYEYD", True),
        ("Q214*", "", False),
        ("?", "Q214*", False),
    ],
)
def test_protein_changes_match(curated: str, called: str, expected: bool) -> None:
    assert protein_changes_match(curated, called) is expected


def test_parse_entry_reads_names_variants_and_problems() -> None:
    problem = {"category": "Problematic cell line", "value": "Contaminated. HeLa derivative."}
    other = {"category": "Population", "value": "Caucasian"}
    entry = _parse_entry(_payload("CVCL_0064", FUSION, ITD, **{"comment-list": [problem, other]}))
    assert (entry.rrid, entry.name) == ("CVCL_0064", "MV4-11")
    assert entry.problems == ("Contaminated. HeLa derivative.",)
    assert [variant.genes for variant in entry.variants] == [("AFF1", "KMT2A"), ("FLT3",)]
    assert entry.variants[1].mutation_type == "Unexplicit"
    assert entry.variants[1].zygosity == "Unspecified"


def test_is_called_matches_on_gene_and_protein_change() -> None:
    variant = _known("p.Lys267Argfs*9 (c.800delA)")
    assert is_called(variant, [_record("PTEN", "K267Rfs*9")])
    assert not is_called(variant, [_record("PTEN", "L265fs")])
    assert not is_called(variant, [_record("PTEN")])
    assert not is_called(variant, [_record("TP53", "K267Rfs*9")])


def test_is_called_distinguishes_substitutions_at_one_residue() -> None:
    variant = _known("p.Gly12Cys (c.34G>T)", gene="KRAS")
    assert is_called(variant, [_record("KRAS", "G12C")])
    assert not is_called(variant, [_record("KRAS", "G12D")])


def test_is_called_accepts_an_alternative_description() -> None:
    variant = _known("p.Leu450Ter (c.1349delT) (p.Leu450fs) (c.1344delT)", gene="PPM1D")
    assert is_called(variant, [_record("PPM1D", "L450Ffs*2")])


def test_is_called_matches_any_record_in_the_gene_without_a_protein_change() -> None:
    variant = _known("Internal tandem duplication (FLT3-ITD)", gene="FLT3")
    assert is_called(variant, [_record("FLT3")])
    assert not is_called(variant, [_record("NPM1")])


def test_check_known_variants_warns_on_missing_calls_and_problems(
    caplog: pytest.LogCaptureFixture,
) -> None:
    problem = {"category": "Problematic cell line", "value": "Misidentified."}
    entry = _parse_entry(
        _payload("CVCL_0064", FUSION, ITD, PTEN, TP53_WILD_TYPE, **{"comment-list": [problem]})
    )
    with caplog.at_level(logging.INFO, logger="cellme"):
        missing = check_known_variants(
            entry, [_record("PTEN", "K267Rfs*9")], cell_line="MV4-11", source="DepMap"
        )
    assert [variant.genes for variant in missing] == [("FLT3",)]
    warnings = [r.getMessage() for r in caplog.records if r.levelno == logging.WARNING]
    assert warnings == [
        "Cellosaurus flags 'MV4-11' ('CVCL_0064') as problematic: Misidentified.",
        "Cellosaurus reports 'FLT3 Internal tandem duplication (FLT3-ITD)' in 'MV4-11' "
        "('CVCL_0064'), but 'DepMap' has no matching call",
    ]
    assert "KMT2A-AFF1, MLL-AFF1, ALL-1/AF4 (gene fusion)" in caplog.text
    assert (
        "reports 2 mutations for 'MV4-11' ('CVCL_0064'); 1 of 2 (50.0%) has a matching call"
        in caplog.text
    )


def test_check_known_variants_summarizes_a_line_without_mutations(
    caplog: pytest.LogCaptureFixture,
) -> None:
    entry = _parse_entry(_payload("CVCL_0064", FUSION, TP53_WILD_TYPE))
    with caplog.at_level(logging.INFO, logger="cellme"):
        assert check_known_variants(entry, [], cell_line="MV4-11", source="DepMap") == []
    assert "Cellosaurus reports no mutations for 'MV4-11' ('CVCL_0064')" in caplog.text


class _FakeResponse:
    def __init__(self, payload: Any) -> None:
        self._payload = payload

    def raise_for_status(self) -> None:
        """Pretend the request succeeded."""

    def json(self) -> Any:
        """Return the canned payload."""
        return self._payload


class _FakeCellosaurus:
    """Serve canned Cellosaurus responses, or fail as if offline."""

    def __init__(self, version: str = "57.0") -> None:
        self.version = version
        self.offline = False
        self.paths: list[str] = []
        self.search_hits: list[dict[str, Any]] = []

    def get(self, url: str, **_kwargs: object) -> _FakeResponse:
        """Answer the release, entry, and search endpoints."""
        path = url.removeprefix("https://api.cellosaurus.org/")
        self.paths.append(path)
        if self.offline:
            raise requests.ConnectionError("offline")
        if path == "release-info":
            return _FakeResponse({
                "Cellosaurus": {"header": {"release": {"version": self.version}}}
            })
        if path.startswith("search/"):
            return _FakeResponse({"Cellosaurus": {"cell-line-list": self.search_hits}})
        return _FakeResponse(_payload(path.removeprefix("cell-line/"), ITD))


def _client(fake: _FakeCellosaurus, directory: Path, day: int = 4) -> CellosaurusClient:
    return CellosaurusClient(session=fake, directory=directory, today=date(2026, 12, day))  # type: ignore[arg-type]


def test_client_checks_the_release_once_a_day_and_caches_entries(tmp_path: Path) -> None:
    fake = _FakeCellosaurus()
    for _ in range(2):
        assert _client(fake, tmp_path).entry("CVCL_0064").variants[0].genes == ("FLT3",)
    assert fake.paths == ["release-info", "cell-line/CVCL_0064"]


def test_client_refetches_entries_after_a_new_release(tmp_path: Path) -> None:
    fake = _FakeCellosaurus()
    _client(fake, tmp_path).entry("CVCL_0064")
    fake.version = "58.0"
    fake.paths.clear()
    _client(fake, tmp_path, day=5).entry("CVCL_0064")
    assert fake.paths == ["release-info", "cell-line/CVCL_0064"]


def test_client_serves_the_cache_offline(tmp_path: Path) -> None:
    fake = _FakeCellosaurus()
    _client(fake, tmp_path).entry("CVCL_0064")
    fake.offline = True
    client = _client(fake, tmp_path, day=5)
    assert client.online is False
    assert client.release == "57.0"
    assert client.entry("CVCL_0064").rrid == "CVCL_0064"
    with pytest.raises(CellosaurusUnavailableError):
        client.entry("CVCL_0013")


def test_find_rrid_requires_one_exact_name_match(tmp_path: Path) -> None:
    fake = _FakeCellosaurus()

    def hit(rrid: str, *names: str) -> dict[str, Any]:
        return {
            "accession-list": [{"type": "primary", "value": rrid}],
            "name-list": [{"type": "synonym", "value": name} for name in names],
        }

    fake.search_hits = [hit("CVCL_5J16", "MOLT-4-luc2"), hit("CVCL_0013", "MOLT-4", "MOLT4")]
    assert _client(fake, tmp_path).find_rrid("MOLT4") == "CVCL_0013"
    fake.search_hits.append(hit("CVCL_TWIN", "Molt 4"))
    assert _client(fake, tmp_path / "other").find_rrid("MOLT4") is None
    fake.search_hits = []
    assert _client(fake, tmp_path / "empty").find_rrid("NOPE") is None
