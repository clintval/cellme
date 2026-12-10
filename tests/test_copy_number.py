import pytest

from cellme.copy_number import CopyNumberEvent
from cellme.copy_number import CopyNumberProfile
from cellme.copy_number import CopyNumberSegment
from cellme.copy_number import mean_copies
from cellme.copy_number import whole_copies


def _segment(
    total: float, minor: float | None = 1.0, *, loh: bool = False, start: int = 1, end: int = 100
) -> CopyNumberSegment:
    return CopyNumberSegment("17", start, end, total, minor, loh)


@pytest.mark.parametrize(
    ("total", "loh", "expected"),
    [
        (3.0, False, CopyNumberEvent.DEL),
        (0.03, True, CopyNumberEvent.DEL),
        (6.0, False, CopyNumberEvent.DUP),
        (4.4, True, CopyNumberEvent.CNV),
        (4.0, False, None),
        (3.6, False, None),
    ],
)
def test_event_classifies_a_segment_against_the_baseline(
    total: float, loh: bool, expected: CopyNumberEvent | None
) -> None:
    assert _segment(total, loh=loh).event(baseline=4) is expected


@pytest.mark.parametrize(
    ("copies", "expected"), [(2.49, 2), (2.5, 3), (3.5, 4), (0.4, 0), (4.0, 4), (10.498, 11)]
)
def test_whole_copies_rounds_halves_up_at_the_written_precision(
    copies: float, expected: int
) -> None:
    assert whole_copies(copies) == expected


def test_profile_calls_alterations_against_its_rounded_ploidy() -> None:
    loss, neutral, gain = _segment(3.0), _segment(4.0), _segment(5.0)
    profile = CopyNumberProfile("PR-1", 4.24, (loss, neutral, gain))
    assert profile.baseline == 4
    assert profile.alterations() == [(loss, CopyNumberEvent.DEL), (gain, CopyNumberEvent.DUP)]


@pytest.mark.parametrize(("ploidy", "expected"), [(2.5, 3), (3.5, 4), (3.49, 3), (3.49695, 4)])
def test_profile_rounds_a_half_ploidy_up_whether_odd_or_even(ploidy: float, expected: int) -> None:
    assert CopyNumberProfile("PR-1", ploidy, ()).baseline == expected


def test_mean_copies_weights_each_segment_by_its_length() -> None:
    segments = (_segment(2.0, start=1, end=300), _segment(6.0, start=301, end=400))
    assert mean_copies(segments) == pytest.approx(3.0)
