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
    def residue(self) -> str | None:
        """The first affected residue in short form, e.g. ``K267``, if a protein change is given."""
        match = re.search(r"p\.\(?([A-Z][a-z]{2})(\d+)", self.description)
        if match is None or match.group(1) not in _AMINO_ACIDS:
            return None
        return f"{_AMINO_ACIDS[match.group(1)]}{match.group(2)}"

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


def _record_residue(record: VcfRecord) -> str | None:
    """Return a record's first affected residue in short form, e.g. ``K267``."""
    change = record.info.get("PROTEIN_CHANGE")
    match = re.match(r"([A-Z*])(\d+)", change) if isinstance(change, str) else None
    return f"{match.group(1)}{match.group(2)}" if match else None


def is_called(variant: KnownVariant, records: Iterable[VcfRecord]) -> bool:
    """
    Decide whether a truth track holds a call for a curated variant.

    A variant with a protein change matches a record in the same gene on the
    same first residue, so ``p.Lys267Argfs*9`` matches ``K267Rfs*9`` even when
    the two sources describe the frameshift differently. A variant without one,
    such as an unexplicit internal tandem duplication, matches any record in
    its gene.

    Args:
        variant: The curated variant, which must be representable.
        records: The truth track's records.

    Returns:
        True when a matching record exists.
    """
    residue = variant.residue
    for record in records:
        if record.info.get("GENE") not in variant.genes:
            continue
        if residue is None or _record_residue(record) == residue:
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
        logger.warning(f"Cellosaurus flags {cell_line} ({entry.rrid}) as problematic: {problem}")
    mutations = [
        variant
        for variant in entry.variants
        if variant.representable and variant.mutation_type != "None_reported" and variant.genes
    ]
    missing = [variant for variant in mutations if not is_called(variant, records)]
    for variant in missing:
        logger.warning(
            f"Cellosaurus reports {variant.label} in {cell_line} ({entry.rrid}), "
            f"but {source} has no matching call"
        )
    unrepresentable = [variant for variant in entry.variants if not variant.representable]
    if unrepresentable:
        labels = "; ".join(variant.label for variant in unrepresentable)
        logger.info(f"Cellosaurus also reports variants a VCF of small variants omits: {labels}")
    logger.info(
        f"Cellosaurus reports {len(mutations)} mutations for {cell_line} ({entry.rrid}); "
        f"{len(mutations) - len(missing)} have a matching call"
    )
    return missing
