import gzip
from pathlib import Path

import pytest

from cellme.builds import GenomeBuild
from cellme.chain import LiftedInterval
from cellme.chain import chain_path
from cellme.chain import is_fragment
from cellme.chain import lift_interval
from cellme.chain import make_interval_lifter
from cellme.chain import read_chains

COLLINEAR = """\
chain 100 chr1 2000000 + 1000 5000 chr1 2100000 + 1100 5200 1
1000 500 600
2500

"""

SPLIT = """\
chain 100 chr1 2000000 + 0 420000 chr1 2000000 + 0 420000 1
20000 200000 200000
200000

"""

MINUS = """\
chain 100 chr2 2000000 + 0 1000 chr2 10000000 - 100 1100 1
1000

"""

GAP_AT_LIMIT = """\
chain 100 chr1 2000000 + 0 500000 chr1 2000000 + 0 500000 1
200000 100000 100000
200000

"""

TARGET_GAP_OVER_LIMIT = """\
chain 100 chr1 2000000 + 0 400010 chr1 2000000 + 0 550000 1
200000 10 150000
200000

"""

MITOCHONDRION = """\
chain 100 chrM 16569 + 0 16569 chrM 16571 + 0 16569 1
16569

"""

MOSTLY_ELSEWHERE = """\
chain 100 chr3 2000000 + 0 1000000 chr5 2000000 + 0 1000000 1
1000000

chain 50 chr3 2000000 + 1000000 1040000 chr3 2000000 + 1000000 1040000 2
40000

"""

NESTED = """\
chain 100 chr8 9000000 + 0 600000 chr8 9000000 + 0 600000 1
300000 50000 50000
250000

chain 50 chr8 9000000 + 300000 350000 chr8 9000000 + 300000 350000 2
50000

"""

LARGE_RUN = """\
chain 100 chr6 9000000 + 0 5000000 chr5 9000000 + 0 5000000 1
5000000

chain 50 chr6 9000000 + 5000000 5150000 chr6 9000000 + 6000000 6150000 2
150000

"""

SMALL_RUN = """\
chain 100 chr4 2000000 + 0 200000 chr4 2000000 + 0 200000 1
200000

chain 50 chr4 2000000 + 200000 220000 chr4 2000000 + 1000000 1020000 2
20000

"""


def write_chain(directory: Path, text: str, *, compressed: bool = False) -> Path:
    path = directory / ("test.over.chain.gz" if compressed else "test.over.chain")
    if compressed:
        with gzip.open(path, "wt") as handle:
            handle.write(text)
    else:
        path.write_text(text)
    return path


def test_read_chains_keys_by_unprefixed_source_contig_and_walks_the_blocks(
    tmp_path: Path,
) -> None:
    (chain,) = read_chains(write_chain(tmp_path, COLLINEAR, compressed=True))["1"]
    assert (chain.target_contig, chain.negative_strand) == ("1", False)
    assert (chain.source_start, chain.source_end) == (1000, 5000)
    assert chain.source_starts == (1000, 2500)
    assert chain.target_starts == (1100, 2700)
    assert chain.sizes == (1000, 2500)


def test_read_chains_keys_the_mitochondrion_as_mt(tmp_path: Path) -> None:
    (chain,) = read_chains(write_chain(tmp_path, MITOCHONDRION))["MT"]
    assert chain.target_contig == "MT"


@pytest.mark.parametrize(
    ("bases", "aligned", "expected"),
    [
        (99_999, 10_000_000, True),
        (100_000, 10_000_000, False),
        (499, 10_000, True),
        (500, 10_000, False),
    ],
)
def test_is_fragment_needs_both_too_few_bases_and_too_small_a_share(
    bases: int, aligned: int, expected: bool
) -> None:
    assert is_fragment(bases, aligned) is expected


def test_lift_interval_bridges_a_small_gap_into_one_span(tmp_path: Path) -> None:
    chains = read_chains(write_chain(tmp_path, COLLINEAR))
    assert lift_interval(chains, "1", 1501, 4000) == LiftedInterval([(1601, 4200)], 2000)


def test_lift_interval_starts_a_span_at_the_first_aligned_base_after_a_gap(
    tmp_path: Path,
) -> None:
    chains = read_chains(write_chain(tmp_path, COLLINEAR))
    assert lift_interval(chains, "1", 2101, 4000).spans == [(2701, 4200)]


def test_lift_interval_merges_a_nested_chain_into_the_span_around_it(tmp_path: Path) -> None:
    chains = read_chains(write_chain(tmp_path, NESTED))
    assert lift_interval(chains, "8", 1, 600000).spans == [(1, 600000)]


def test_lift_interval_splits_a_run_at_a_gap_over_the_limit(tmp_path: Path) -> None:
    chains = read_chains(write_chain(tmp_path, SPLIT))
    assert lift_interval(chains, "1", 1, 420000).spans == [(1, 20000), (220001, 420000)]


def test_lift_interval_bridges_a_gap_of_exactly_the_limit(tmp_path: Path) -> None:
    chains = read_chains(write_chain(tmp_path, GAP_AT_LIMIT))
    assert lift_interval(chains, "1", 1, 500000).spans == [(1, 500000)]


def test_lift_interval_splits_a_run_at_a_gap_over_the_limit_on_the_target_alone(
    tmp_path: Path,
) -> None:
    chains = read_chains(write_chain(tmp_path, TARGET_GAP_OVER_LIMIT))
    assert lift_interval(chains, "1", 1, 400010).spans == [(1, 200000), (350001, 550000)]


def test_lift_interval_reports_a_minus_strand_span_on_the_plus_strand(tmp_path: Path) -> None:
    chains = read_chains(write_chain(tmp_path, MINUS))
    assert lift_interval(chains, "2", 1, 1000).spans == [(9998901, 9999900)]


def test_lift_interval_reverses_a_part_of_a_minus_strand_block(tmp_path: Path) -> None:
    chains = read_chains(write_chain(tmp_path, MINUS))
    assert lift_interval(chains, "2", 101, 200).spans == [(9999701, 9999800)]


def test_lift_interval_drops_a_small_run_when_most_bases_align_to_another_contig(
    tmp_path: Path,
) -> None:
    chains = read_chains(write_chain(tmp_path, MOSTLY_ELSEWHERE))
    assert lift_interval(chains, "3", 1, 1040000) == LiftedInterval([], 1040000)


def test_lift_interval_keeps_a_run_over_the_fragment_size_whatever_its_share(
    tmp_path: Path,
) -> None:
    chains = read_chains(write_chain(tmp_path, LARGE_RUN))
    assert lift_interval(chains, "6", 1, 5150000).spans == [(6000001, 6150000)]


def test_lift_interval_keeps_a_small_run_with_a_large_enough_share(tmp_path: Path) -> None:
    chains = read_chains(write_chain(tmp_path, SMALL_RUN))
    assert lift_interval(chains, "4", 1, 220000).spans == [(1, 200000), (1000001, 1020000)]


def test_lift_interval_returns_nothing_outside_every_chain(tmp_path: Path) -> None:
    chains = read_chains(write_chain(tmp_path, COLLINEAR))
    assert lift_interval(chains, "1", 10000, 20000) == LiftedInterval([], 0)
    assert lift_interval(chains, "7", 1, 1000) == LiftedInterval([], 0)


def test_make_interval_lifter_is_none_for_matching_builds() -> None:
    assert make_interval_lifter(GenomeBuild.hg38, GenomeBuild.hg38) is None


def test_make_interval_lifter_lifts_through_the_chain_file_between_builds(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    path = write_chain(tmp_path, COLLINEAR, compressed=True)
    monkeypatch.setattr("cellme.chain.chain_path", lambda *_args: path)
    lifter = make_interval_lifter(GenomeBuild.hg38, GenomeBuild.hg19)
    assert lifter is not None
    assert lifter("1", 1501, 4000) == LiftedInterval([(1601, 4200)], 2000)


def test_chain_path_finds_a_nonempty_file_in_the_liftover_cache_then_the_legacy_directory(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.setattr("cellme.chain.get_lifter", lambda *_args: None)
    monkeypatch.setattr("cellme.chain.default_cache_dir", lambda: str(tmp_path / "cache"))
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    with pytest.raises(FileNotFoundError, match="hg38ToHg19"):
        chain_path(GenomeBuild.hg38, GenomeBuild.hg19)
    legacy = tmp_path / "home" / ".liftover" / "hg38ToHg19.over.chain.gz"
    legacy.parent.mkdir(parents=True)
    legacy.write_bytes(b"chain")
    assert chain_path(GenomeBuild.hg38, GenomeBuild.hg19) == legacy
    cached = tmp_path / "cache" / "hg38ToHg19.over.chain.gz"
    cached.parent.mkdir(parents=True)
    cached.touch()
    assert chain_path(GenomeBuild.hg38, GenomeBuild.hg19) == legacy
    cached.write_bytes(b"chain")
    assert chain_path(GenomeBuild.hg38, GenomeBuild.hg19) == cached
