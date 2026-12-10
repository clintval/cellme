"""Lifting of genomic intervals between genome builds through a UCSC chain file."""

import bisect
import gzip
from collections.abc import Callable
from dataclasses import dataclass
from functools import partial
from pathlib import Path
from typing import NamedTuple

from liftover import default_cache_dir
from liftover import get_lifter

from cellme.builds import GenomeBuild


class LiftedInterval(NamedTuple):
    """The target spans a source interval lifts to, and how much of it aligns anywhere."""

    spans: list[tuple[int, int]]
    """The 1-based inclusive target spans on the same contig, merged and in increasing order."""

    aligned: int
    """The bases of the interval that align to the target build, on any contig."""


LiftInterval = Callable[[str, int, int], LiftedInterval]
"""A callable lifting a source (contig, 1-based start, 1-based end) onto the target build."""

MAX_GAP: int = 100_000
"""The largest unaligned gap, in bases on either build, that one lifted span bridges."""

FRAGMENT_SHARE: float = 0.05
"""A run holding less than this share of an interval's aligned bases may be a fragment."""

FRAGMENT_BASES: int = 100_000
"""A run holding fewer aligned bases than this, and too small a share, is a fragment."""


def is_fragment(bases: int, aligned: int) -> bool:
    """
    Return whether a part of an interval is too small to keep.

    Args:
        bases: The bases of the part.
        aligned: The bases of the whole interval that align to the target build.

    Returns:
        True when the part has fewer than :data:`FRAGMENT_BASES` bases and less
        than :data:`FRAGMENT_SHARE` of the interval's aligned bases.
    """
    return bases < min(FRAGMENT_BASES, FRAGMENT_SHARE * aligned)


def _contig(name: str) -> str:
    """Return a chain file's contig name in cellme's internal style: unprefixed, ``MT``."""
    contig = name.removeprefix("chr")
    return "MT" if contig == "M" else contig


@dataclass(frozen=True)
class Chain:
    """
    One chain of gapless aligned blocks from a source contig onto a target contig.

    Coordinates are 0-based and half-open. On a minus-strand chain the target
    coordinates count from the end of the target contig, as in the chain format.
    """

    target_contig: str
    """The target contig name in cellme's internal style."""

    target_size: int
    """The length of the target contig."""

    negative_strand: bool
    """True when the source aligns to the minus strand of the target."""

    source_start: int
    """The first source position the chain covers."""

    source_end: int
    """The source position just past the last one the chain covers."""

    source_starts: tuple[int, ...]
    """The source start of each aligned block, in increasing order."""

    target_starts: tuple[int, ...]
    """The target start of each aligned block, in increasing order."""

    sizes: tuple[int, ...]
    """The length of each aligned block."""


def read_chains(path: Path) -> dict[str, list[Chain]]:
    """
    Read a UCSC chain file, which may be gzipped.

    Args:
        path: The chain file, with the source build as its reference (``t``) side.

    Returns:
        The chains keyed by source contig name in cellme's internal style.
    """
    chains: dict[str, list[Chain]] = {}
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        lines = iter(handle)
        for line in lines:
            header = line.split()
            if not header or header[0] != "chain":
                continue
            source, target = int(header[5]), int(header[10])
            source_starts: list[int] = []
            target_starts: list[int] = []
            sizes: list[int] = []
            for block in lines:
                fields = block.split()
                if not fields:
                    break
                size = int(fields[0])
                source_starts.append(source)
                target_starts.append(target)
                sizes.append(size)
                if len(fields) < 3:
                    break
                source += size + int(fields[1])
                target += size + int(fields[2])
            chain = Chain(
                target_contig=_contig(header[7]),
                target_size=int(header[8]),
                negative_strand=header[9] == "-",
                source_start=int(header[5]),
                source_end=int(header[6]),
                source_starts=tuple(source_starts),
                target_starts=tuple(target_starts),
                sizes=tuple(sizes),
            )
            chains.setdefault(_contig(header[2]), []).append(chain)
    return chains


def _merge(spans: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """Merge 1-based inclusive spans that overlap or touch, in increasing order."""
    merged: list[tuple[int, int]] = []
    for start, end in sorted(spans):
        if merged and start <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def lift_interval(
    chains: dict[str, list[Chain]], contig: str, start: int, end: int
) -> LiftedInterval:
    """
    Lift a source interval onto the target build through its chain alignment.

    Within each chain onto the same contig, the aligned blocks inside the
    interval form runs that break wherever the unaligned gap between blocks
    exceeds :data:`MAX_GAP` on either build. Each run becomes a span from its
    first to its last aligned target base, on either strand. A run that
    :func:`is_fragment` finds too small, against the interval's aligned bases on
    every contig, is left out.

    Args:
        chains: The chains keyed by source contig, from :func:`read_chains`.
        contig: The source contig name in cellme's internal style.
        start: The 1-based first position of the interval.
        end: The 1-based last position of the interval.

    Returns:
        The interval's target spans on the same contig, with no spans when no
        part of it lifts, and its aligned bases.
    """
    low, high = start - 1, end
    runs: list[tuple[int, int, int]] = []
    aligned = 0
    for chain in chains.get(contig, ()):
        if chain.source_end <= low or chain.source_start >= high:
            continue
        same_contig = chain.target_contig == contig
        run: list[int] | None = None
        index = max(bisect.bisect_right(chain.source_starts, low) - 1, 0)
        while index < len(chain.sizes) and chain.source_starts[index] < high:
            block_source = chain.source_starts[index]
            block_target = chain.target_starts[index]
            block_low = max(block_source, low)
            block_high = min(block_source + chain.sizes[index], high)
            index += 1
            if block_high <= block_low:
                continue
            aligned += block_high - block_low
            if not same_contig:
                continue
            target_low = block_target + block_low - block_source
            target_high = target_low + block_high - block_low
            if run and block_low - run[1] <= MAX_GAP and target_low - run[3] <= MAX_GAP:
                run[1], run[3], run[4] = block_high, target_high, run[4] + block_high - block_low
            else:
                if run:
                    runs.append(_target_span(chain, run))
                run = [block_low, block_high, target_low, target_high, block_high - block_low]
        if run:
            runs.append(_target_span(chain, run))
    kept = [(first, last) for first, last, bases in runs if not is_fragment(bases, aligned)]
    return LiftedInterval(_merge(kept), aligned)


def _target_span(chain: Chain, run: list[int]) -> tuple[int, int, int]:
    """Return a run's 1-based inclusive span on the target's plus strand and its aligned bases."""
    target_low, target_high = run[2], run[3]
    if chain.negative_strand:
        target_low, target_high = chain.target_size - target_high, chain.target_size - target_low
    return target_low + 1, target_high, run[4]


def chain_path(source: GenomeBuild, target: GenomeBuild) -> Path:
    """
    Return the UCSC chain file between two builds, downloading it when it is not cached.

    The file is the one the liftover package caches for point lifting, so it is
    downloaded at most once for both.

    Args:
        source: The build to lift from.
        target: The build to lift onto.

    Returns:
        The path to the gzipped chain file.

    Raises:
        FileNotFoundError: When the chain file is not where the liftover package caches it.
    """
    get_lifter(source.ucsc_name, target.ucsc_name)
    name = f"{source.ucsc_name}To{target.ucsc_name[:1].upper()}{target.ucsc_name[1:]}.over.chain.gz"
    for directory in (Path(default_cache_dir()), Path.home() / ".liftover"):
        path = directory / name
        if path.is_file() and path.stat().st_size > 0:
            return path
    raise FileNotFoundError(f"No cached liftover chain file named {name!r}")


def make_interval_lifter(source: GenomeBuild, target: GenomeBuild) -> LiftInterval | None:
    """
    Create an interval lifter between two builds, or None when they match.

    Args:
        source: The build the source intervals are on.
        target: The build to lift intervals onto.

    Returns:
        A callable lifting a source interval to its target spans, or None when
        ``source`` and ``target`` are equal.
    """
    if source == target:
        return None
    return partial(lift_interval, read_chains(chain_path(source, target)))
