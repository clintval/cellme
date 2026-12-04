"""Cross-check a truth track against the variants Cellosaurus curates for its cell line."""

import logging
import re
from collections.abc import Callable
from collections.abc import Iterable
from dataclasses import dataclass
from datetime import date
from pathlib import Path
from typing import Any

import requests

from cellme.cache import cache_root
from cellme.cache import read_json
from cellme.cache import write_json
from cellme.cbioportal import normalize_cell_line
from cellme.vcf import VcfRecord

logger = logging.getLogger("cellme")

CELLOSAURUS_API: str = "https://api.cellosaurus.org"
"""Base URL of the Cellosaurus REST API."""

_REQUEST_TIMEOUT: float = 10.0
"""Seconds to wait on a Cellosaurus request before skipping the check."""

_ENTRY_FIELDS: str = "ac,id,sy,var,problematic"
"""The entry fields the check needs: names, sequence variations, and problem notes."""

_SEARCH_ROWS: int = 50
"""How many search hits to scan for an exact name match."""

_AMINO_ACIDS: dict[str, str] = {
    "Ala": "A",
    "Arg": "R",
    "Asn": "N",
    "Asp": "D",
    "Cys": "C",
    "Gln": "Q",
    "Glu": "E",
    "Gly": "G",
    "His": "H",
    "Ile": "I",
    "Leu": "L",
    "Lys": "K",
    "Met": "M",
    "Phe": "F",
    "Pro": "P",
    "Ser": "S",
    "Thr": "T",
    "Trp": "W",
    "Tyr": "Y",
    "Val": "V",
    "Sec": "U",
    "Ter": "*",
}
"""One-letter codes of the three-letter amino acid names Cellosaurus writes."""

_THREE_LETTER: re.Pattern[str] = re.compile("|".join(_AMINO_ACIDS))
"""Any three-letter amino acid name, for rewriting a change in one-letter form."""

_SUBSTITUTION: re.Pattern[str] = re.compile(r"[A-Z*]\d+[A-Z*]")
"""A single residue changed to another, e.g. ``G12C`` or ``R306*``."""


def _short_form(change: str) -> str:
    """Rewrite a three-letter protein change in one-letter form, e.g. ``Lys267Argfs*9``."""
    return _THREE_LETTER.sub(lambda match: _AMINO_ACIDS[match.group(0)], change)


def _residue(change: str) -> str | None:
    """Return the first affected residue of a one-letter protein change, e.g. ``K267``."""
    match = re.match(r"[A-Z*]\d+", change)
    return match.group(0) if match else None


def protein_changes_match(curated: str, called: str) -> bool:
    """
    Decide whether a called protein change confirms a curated one.

    Both changes are in one-letter form and must start on the same residue. A
    substitution must then match exactly, so ``G12C`` is not confirmed by
    ``G12D``. A frameshift must be called as a frameshift, so ``D74fs*21`` is
    confirmed by ``D74Gfs*21`` whatever the two sources wrote after ``fs``. Any
    other change, such as a deletion or an insertion, needs only the residue.

    Args:
        curated: The curated change, e.g. ``K267Rfs*9``.
        called: The called change from a record's PROTEIN_CHANGE.

    Returns:
        True when the called change confirms the curated one.
    """
    if _residue(curated) is None or _residue(curated) != _residue(called):
        return False
    if _SUBSTITUTION.fullmatch(curated):
        return called == curated
    if "fs" in curated:
        return "fs" in called
    return True


class CellosaurusUnavailableError(RuntimeError):
    """Raised when Cellosaurus cannot be reached and the entry needed is not cached."""


@dataclass(frozen=True)
class KnownVariant:
    """One sequence variation Cellosaurus curates for a cell line."""

    variation_type: str
    """The Cellosaurus variation type, e.g. ``Mutation`` or ``Gene fusion``."""
    mutation_type: str | None
    """The mutation type of a ``Mutation``, e.g. ``Simple`` or ``Unexplicit``."""
    genes: tuple[str, ...]
    description: str
    zygosity: str | None

    @property
    def representable(self) -> bool:
        """Whether a VCF of small variants could hold this variation at all."""
        return self.variation_type == "Mutation"

    @property
    def protein_changes(self) -> tuple[str, ...]:
        """
        Every protein change the description gives, in one-letter form.

        Cellosaurus may list alternative descriptions in parentheses, as in
        ``p.Leu450Ter (c.1349delT) (p.Leu450fs)``, and a call matching any of
        them confirms the variant.
        """
        return tuple(
            _short_form(change) for change in re.findall(r"p\.\(?([^\s,()]+)", self.description)
        )

    @property
    def label(self) -> str:
        """A short human-readable label, e.g. ``NRAS p.Gly12Cys (c.34G>T)``."""
        genes = "-".join(self.genes) if self.variation_type != "Mutation" else " ".join(self.genes)
        if self.variation_type == "Mutation":
            return f"{genes} {self.description}".strip()
        return f"{self.description or genes} ({self.variation_type.lower()})"


@dataclass(frozen=True)
class CellosaurusEntry:
    """The parts of a Cellosaurus cell line entry the check needs."""

    rrid: str
    name: str
    problems: tuple[str, ...]
    variants: tuple[KnownVariant, ...]


def _parse_entry(payload: dict[str, Any]) -> CellosaurusEntry:
    """
    Parse one cell line from a Cellosaurus JSON response.

    Args:
        payload: The decoded JSON response of the cell line endpoint.

    Returns:
        The parsed entry.
    """
    line = payload["Cellosaurus"]["cell-line-list"][0]
    rrid = next(a["value"] for a in line["accession-list"] if a["type"] == "primary")
    name = next(n["value"] for n in line.get("name-list", []) if n["type"] == "identifier")
    problems = tuple(
        comment["value"]
        for comment in line.get("comment-list", [])
        if comment.get("category") == "Problematic cell line"
    )
    variants = tuple(
        KnownVariant(
            variation_type=variation.get("variation-type", ""),
            mutation_type=variation.get("mutation-type"),
            genes=tuple(
                xref["label"]
                for xref in variation.get("xref-list", [])
                if xref.get("database") == "HGNC"
            ),
            description=variation.get("mutation-description", ""),
            zygosity=variation.get("zygosity-type"),
        )
        for variation in line.get("sequence-variation-list", [])
    )
    return CellosaurusEntry(rrid=rrid, name=name, problems=problems, variants=variants)


class CellosaurusClient:
    """
    A Cellosaurus client that caches entries locally and refreshes them per release.

    The current Cellosaurus release is looked up at most once a day. A cached
    entry from an older release is fetched again; when Cellosaurus cannot be
    reached, cached entries are served whatever their release.
    """

    def __init__(
        self,
        *,
        session: requests.Session | None = None,
        directory: Path | None = None,
        base_url: str = CELLOSAURUS_API,
        today: date | None = None,
    ) -> None:
        """
        Open the cache and learn the current Cellosaurus release when reachable.

        Args:
            session: An optional requests session to reuse a connection.
            directory: The cache root, defaulting to ``cellosaurus`` under
                :func:`cellme.cache.cache_root`.
            base_url: The base URL of the Cellosaurus API.
            today: The date the release check is recorded under, for testing.
        """
        self.http = session or requests
        self.root = directory or cache_root() / "cellosaurus"
        self.base_url = base_url
        self.release, self.online = self._release((today or date.today()).isoformat())

    def _get(self, path: str, **params: str | int) -> Any:
        """Fetch and decode one JSON document from the API."""
        response = self.http.get(
            f"{self.base_url}/{path}", params={"format": "json", **params}, timeout=_REQUEST_TIMEOUT
        )
        response.raise_for_status()
        return response.json()

    def _release(self, today: str) -> tuple[str | None, bool]:
        """Return the current release and whether Cellosaurus answered, checking once a day."""
        cached = read_json(self.root / "release.json")
        if cached is not None and cached["checked"] == today:
            return str(cached["version"]), True
        try:
            payload = self._get("release-info")
        except requests.RequestException:
            return (str(cached["version"]) if cached else None), False
        version = str(payload["Cellosaurus"]["header"]["release"]["version"])
        write_json(self.root / "release.json", {"version": version, "checked": today})
        return version, True

    def _cached(self, path: Path, fetch: Callable[[], Any]) -> Any:
        """Serve a cached document from the current release, fetching it when stale or absent."""
        cached = read_json(path)
        if cached is not None and (not self.online or cached["release"] == self.release):
            return cached["data"]
        if self.online:
            try:
                data = fetch()
            except requests.RequestException:
                if cached is not None:
                    return cached["data"]
                raise
            write_json(path, {"release": self.release, "data": data})
            return data
        raise CellosaurusUnavailableError(
            f"Cellosaurus is unreachable and {path.name} is not cached"
        )

    def entry(self, rrid: str) -> CellosaurusEntry:
        """
        Return the Cellosaurus entry of a cell line.

        Args:
            rrid: The Cellosaurus accession, e.g. ``CVCL_0064``.

        Returns:
            The parsed entry.
        """
        payload = self._cached(
            self.root / "entries" / f"{rrid}.json",
            lambda: self._get(f"cell-line/{rrid}", fields=_ENTRY_FIELDS),
        )
        return _parse_entry(payload)

    def find_rrid(self, name: str) -> str | None:
        """
        Find the Cellosaurus accession of the one cell line named exactly ``name``.

        A search hit counts only when its identifier or a synonym equals the name
        once both are normalized, so derived lines such as ``MOLT-4-luc2`` do not
        match ``MOLT4``.

        Args:
            name: A cell line name, e.g. the leading token of a CCLE sample id.

        Returns:
            The accession, or None when no line or more than one line matches.
        """
        key = normalize_cell_line(name)
        hits = self._cached(
            self.root / "names" / f"{key}.json",
            lambda: self._get("search/cell-line", q=name, fields="ac,id,sy", rows=_SEARCH_ROWS),
        )
        matches = {
            next(a["value"] for a in line["accession-list"] if a["type"] == "primary")
            for line in hits["Cellosaurus"].get("cell-line-list", [])
            if any(normalize_cell_line(n["value"]) == key for n in line.get("name-list", []))
        }
        return matches.pop() if len(matches) == 1 else None


def is_called(variant: KnownVariant, records: Iterable[VcfRecord]) -> bool:
    """
    Decide whether a truth track holds a call for a curated variant.

    A variant with protein changes matches a record in the same gene whose
    PROTEIN_CHANGE confirms one of them, as :func:`protein_changes_match`
    decides. A variant without one, such as an unexplicit internal tandem
    duplication, matches any record in its gene.

    Args:
        variant: The curated variant, which must be representable.
        records: The truth track's records.

    Returns:
        True when a matching record exists.
    """
    curated = variant.protein_changes
    for record in records:
        if record.info.get("GENE") not in variant.genes:
            continue
        if not curated:
            return True
        called = record.info.get("PROTEIN_CHANGE")
        if isinstance(called, str) and any(protein_changes_match(c, called) for c in curated):
            return True
    return False


def check_known_variants(
    entry: CellosaurusEntry, records: list[VcfRecord], *, cell_line: str, source: str
) -> list[KnownVariant]:
    """
    Log how a truth track compares with the variants Cellosaurus curates for its cell line.

    A warning is logged for every curated mutation the track has no call for,
    and for every note that flags the line as misidentified or contaminated.
    Variants a VCF of small variants cannot hold, such as gene fusions, are
    summarized in one informational line, and statements that a gene has no
    reported mutation are ignored.

    Args:
        entry: The cell line's Cellosaurus entry.
        records: The truth track's records.
        cell_line: The cell line name used in messages.
        source: The mutation source name used in messages.

    Returns:
        The curated mutations the track has no call for.
    """
    for problem in entry.problems:
        logger.warning(
            f"Cellosaurus flags {cell_line!r} ({entry.rrid!r}) as problematic: {problem}"
        )
    mutations = [
        variant
        for variant in entry.variants
        if variant.representable and variant.mutation_type != "None_reported" and variant.genes
    ]
    missing = [variant for variant in mutations if not is_called(variant, records)]
    for variant in missing:
        logger.warning(
            f"Cellosaurus reports {variant.label!r} in {cell_line!r} ({entry.rrid!r}), "
            f"but {source!r} has no matching call"
        )
    unrepresentable = [variant for variant in entry.variants if not variant.representable]
    if unrepresentable:
        labels = ", ".join(repr(variant.label) for variant in unrepresentable)
        logger.info(f"Cellosaurus also reports variants a VCF of small variants omits: {labels}")
    if not mutations:
        logger.info(f"Cellosaurus reports no mutations for {cell_line!r} ({entry.rrid!r})")
        return missing
    called = len(mutations) - len(missing)
    noun = "mutation" if len(mutations) == 1 else "mutations"
    verb = "has" if called == 1 else "have"
    logger.info(
        f"Cellosaurus reports {len(mutations)} {noun} for {cell_line!r} ({entry.rrid!r}); "
        f"{called} of {len(mutations)} ({called / len(mutations):.1%}) {verb} a matching call"
    )
    return missing
