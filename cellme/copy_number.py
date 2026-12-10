"""The copy-number profile of a cell line: its segments, ploidy, and copy-number baseline."""

import math
from dataclasses import dataclass
from enum import StrEnum

COPY_NUMBER_DECIMALS: int = 2
"""The decimal places an absolute copy number or ploidy is written with."""


def whole_copies(copies: float) -> int:
    """
    Round an absolute copy number to the nearest whole copy, rounding halves up.

    The copy number is first rounded to :data:`COPY_NUMBER_DECIMALS` places, as it
    is written, so a written 3.50 is always 4 whole copies.

    Args:
        copies: The absolute copy number.

    Returns:
        The whole copy number, so that 2.5 copies becomes 3 and 3.5 copies becomes 4.
    """
    return math.floor(round(copies, COPY_NUMBER_DECIMALS) + 0.5)


class CopyNumberEvent(StrEnum):
    """
    The kind of copy-number alteration a segment carries against the cell line's baseline.

    A segment with fewer copies than the baseline is a ``DEL`` and one with more
    is a ``DUP``. A segment at the baseline copy number that has lost
    heterozygosity, where one parental haplotype was lost and the other gained,
    is a ``CNV``.
    """

    DEL = "DEL"
    DUP = "DUP"
    CNV = "CNV"


@dataclass(frozen=True)
class CopyNumberSegment:
    """A genomic segment of constant absolute copy number on the source build."""

    chromosome: str
    """The contig name without a ``chr`` prefix."""

    start: int
    """The 1-based first position of the segment."""

    end: int
    """The 1-based last position of the segment."""

    total_copies: float
    """The absolute total copy number, which is fractional for a subclonal segment."""

    minor_copies: float | None
    """The absolute copy number of the less abundant parental haplotype, when known."""

    loss_of_heterozygosity: bool
    """True when the segment has lost one parental haplotype."""

    def event(self, baseline: int) -> CopyNumberEvent | None:
        """
        Classify the segment against a baseline copy number.

        Args:
            baseline: The cell line's baseline copy number.

        Returns:
            The alteration the segment carries, or None for a segment at the
            baseline that keeps both parental haplotypes.
        """
        copies = whole_copies(self.total_copies)
        if copies < baseline:
            return CopyNumberEvent.DEL
        if copies > baseline:
            return CopyNumberEvent.DUP
        return CopyNumberEvent.CNV if self.loss_of_heterozygosity else None


@dataclass(frozen=True)
class CopyNumberProfile:
    """The absolute copy-number segments of one sequencing profile of a cell line."""

    profile_id: str
    """The source identifier of the sequencing profile the segments were called from."""

    ploidy: float
    """The ploidy of the cell line from its copy-number caller, or its mean copy number."""

    segments: tuple[CopyNumberSegment, ...]

    @property
    def baseline(self) -> int:
        """The copy number gains and losses are called against: the ploidy as a whole copy."""
        return whole_copies(self.ploidy)

    def alterations(self) -> list[tuple[CopyNumberSegment, CopyNumberEvent]]:
        """
        Return every segment that departs from the baseline, with its alteration.

        Returns:
            The altered segments in profile order, leaving out each segment at
            the baseline copy number that keeps both parental haplotypes.
        """
        altered = []
        for segment in self.segments:
            event = segment.event(self.baseline)
            if event is not None:
                altered.append((segment, event))
        return altered


def mean_copies(segments: tuple[CopyNumberSegment, ...]) -> float:
    """
    Return the length-weighted mean total copy number of some segments.

    Args:
        segments: The segments to average, which must not be empty.

    Returns:
        The mean absolute copy number across the bases the segments cover.
    """
    covered = sum(segment.end - segment.start + 1 for segment in segments)
    copies = sum((segment.end - segment.start + 1) * segment.total_copies for segment in segments)
    return copies / covered
