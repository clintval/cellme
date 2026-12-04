import logging
from pathlib import Path

import pytest
import requests
from pytest import MonkeyPatch

from cellme.builds import GenomeBuild
from cellme.cellosaurus import CellosaurusEntry
from cellme.cellosaurus import CellosaurusUnavailableError
from cellme.depmap import DepMapModel
from cellme.sources import SourceUnavailableError
from cellme.tools import truth_track
from cellme.vcf import TrackContext

CONTEXT = TrackContext(
    cell_line="MOLT4",
    sample_id="MOLT4_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE",
    source="cBioPortal CCLE ccle_broad_2019",
    source_build=GenomeBuild.hg19,
    target_build=GenomeBuild.hg38,
)


class _FakeClient:
    """Stand in for the Cellosaurus client, failing on demand."""

    error: Exception | None = None
    found: str | None = "CVCL_0013"

    def __init__(self, **_kwargs: object) -> None:
        if _FakeClient.error is not None:
            raise _FakeClient.error

    def find_rrid(self, _name: str) -> str | None:
        """Return the configured search result."""
        return _FakeClient.found

    def entry(self, rrid: str) -> CellosaurusEntry:
        """Return an empty entry for the accession."""
        return CellosaurusEntry(rrid=rrid, name="MOLT-4", problems=(), variants=())


@pytest.fixture
def checked(monkeypatch: MonkeyPatch) -> list[str]:
    """Replace the Cellosaurus client and record the entries that get checked."""
    _FakeClient.error = None
    _FakeClient.found = "CVCL_0013"
    seen: list[str] = []
    monkeypatch.setattr(truth_track, "CellosaurusClient", _FakeClient)
    monkeypatch.setattr(
        truth_track, "check_known_variants", lambda entry, *_a, **_k: seen.append(entry.rrid)
    )
    return seen


def test_check_cellosaurus_uses_the_given_rrid(checked: list[str]) -> None:
    truth_track._check_cellosaurus([], CONTEXT, "CVCL_0064", requests.Session())
    assert checked == ["CVCL_0064"]


def test_check_cellosaurus_falls_back_to_a_name_search(checked: list[str]) -> None:
    truth_track._check_cellosaurus([], CONTEXT, None, requests.Session())
    assert checked == ["CVCL_0013"]


def test_check_cellosaurus_skips_a_line_it_cannot_find(
    checked: list[str], caplog: pytest.LogCaptureFixture
) -> None:
    _FakeClient.found = None
    with caplog.at_level(logging.INFO, logger="cellme"):
        truth_track._check_cellosaurus([], CONTEXT, None, requests.Session())
    assert checked == []
    assert "no single entry for 'MOLT4'" in caplog.text


@pytest.mark.parametrize(
    "error", [requests.ConnectionError("offline"), CellosaurusUnavailableError("not cached")]
)
def test_check_cellosaurus_never_fails_the_run(
    checked: list[str], caplog: pytest.LogCaptureFixture, error: Exception
) -> None:
    _FakeClient.error = error
    truth_track._check_cellosaurus([], CONTEXT, "CVCL_0013", requests.Session())
    assert checked == []
    assert "Skipping the Cellosaurus check" in caplog.text


def test_ccle_rrid_maps_the_sample_through_the_depmap_models(monkeypatch: MonkeyPatch) -> None:
    models = [
        DepMapModel("ACH-000045", "MV4-11", "MV411", "MV411_X", "CVCL_0064", None),
        DepMapModel("ACH-001127", "MOLT-4", "MOLT4", CONTEXT.sample_id, "CVCL_0013", None),
    ]
    monkeypatch.setattr(truth_track, "fetch_release_file", lambda *_a, **_k: Path())
    monkeypatch.setattr(truth_track, "read_models", lambda _path: models)
    assert truth_track._ccle_rrid(CONTEXT.sample_id, requests.Session()) == "CVCL_0013"
    assert truth_track._ccle_rrid("UNKNOWN_X", requests.Session()) is None


def test_ccle_rrid_is_none_when_the_models_are_unavailable(monkeypatch: MonkeyPatch) -> None:
    def offline(*_args: object, **_kwargs: object) -> Path:
        raise SourceUnavailableError("offline")

    monkeypatch.setattr(truth_track, "fetch_release_file", offline)
    assert truth_track._ccle_rrid(CONTEXT.sample_id, requests.Session()) is None
