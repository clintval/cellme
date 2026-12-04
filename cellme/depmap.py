"""Reader for DepMap Public releases of cell line models and their somatic mutation calls."""

import csv
import hashlib
import logging
import re
from dataclasses import dataclass
from pathlib import Path

import requests
from rapidfuzz import fuzz
from rapidfuzz import process

from cellme.cache import cache_root
from cellme.cbioportal import AmbiguousCellLineError
from cellme.cbioportal import CellLineError
from cellme.cbioportal import CellLineNotFoundError
from cellme.cbioportal import Mutation
from cellme.cbioportal import normalize_cell_line
from cellme.sources import SourceUnavailableError

logger = logging.getLogger("cellme")

_REQUEST_TIMEOUT: float = 60.0
"""Seconds to wait on a stalled figshare connection before giving up."""

_CHUNK_SIZE: int = 1 << 20
"""Bytes to read at a time while streaming a release file to disk."""

_SUGGESTION_LIMIT: int = 5
"""How many close cell-line names to offer when a query does not resolve."""

_SUGGESTION_SCORE_CUTOFF: float = 70.0
"""The minimum rapidfuzz similarity, out of 100, for a name to be suggested."""

_DASH: str = "-"
"""The MAF sentinel for the absent allele of an insertion or deletion."""

_SUBSTITUTION_TYPES: dict[int, str] = {1: "SNP", 2: "DNP", 3: "TNP"}
"""MAF variant types for a substitution of each length; longer ones are ONP."""

_VEP_TO_MAF: dict[str, str] = {
    "missense_variant": "Missense_Mutation",
    "stop_gained": "Nonsense_Mutation",
    "stop_lost": "Nonstop_Mutation",
    "start_lost": "Translation_Start_Site",
    "splice_acceptor_variant": "Splice_Site",
    "splice_donor_variant": "Splice_Site",
    "splice_region_variant": "Splice_Region",
    "synonymous_variant": "Silent",
    "5_prime_UTR_variant": "5'UTR",
    "3_prime_UTR_variant": "3'UTR",
    "upstream_gene_variant": "5'Flank",
    "downstream_gene_variant": "3'Flank",
    "intron_variant": "Intron",
    "non_coding_transcript_exon_variant": "RNA",
    "inframe_deletion": "In_Frame_Del",
    "inframe_insertion": "In_Frame_Ins",
    "coding_sequence_variant": "Missense_Mutation",
}
"""MAF variant classifications for VEP consequence terms that do not depend on the alleles."""

_LENGTH_DEPENDENT_TERMS: frozenset[str] = frozenset({
    "frameshift_variant",
    "protein_altering_variant",
})
"""VEP consequence terms whose MAF classification depends on the indel length."""


class NoMutationCallsError(CellLineError):
    """Raised when a resolved DepMap model has no somatic mutation calls in the release."""


@dataclass(frozen=True)
class FigshareFile:
    """One file of a DepMap release on figshare, pinned by its file id and MD5 checksum."""

    name: str
    file_id: int
    md5: str

    @property
    def url(self) -> str:
        """The direct download URL of the file."""
        return f"https://ndownloader.figshare.com/files/{self.file_id}"


@dataclass(frozen=True)
class DepMapRelease:
    """A DepMap Public release and the two files cellme reads from it."""

    name: str
    doi: str
    models: FigshareFile
    mutations: FigshareFile

    @property
    def label(self) -> str:
        """The human-readable release name, e.g. ``DepMap Public 24Q4``."""
        return f"DepMap Public {self.name}"

    @property
    def citation(self) -> str:
        """The DOI and license of the release, for attribution in the VCF header."""
        return f"doi:{self.doi} (CC BY 4.0)"


DEPMAP_24Q4: DepMapRelease = DepMapRelease(
    name="24Q4",
    doi="10.25452/figshare.plus.27993248.v1",
    models=FigshareFile("Model.csv", 51065297, "675210d17675f3517b0ce39a3c274f16"),
    mutations=FigshareFile(
        "OmicsSomaticMutations.csv", 51065732, "7bdba347a1602fe96d5654a74d6e52f1"
    ),
)
"""DepMap Public 24Q4, the newest release mirrored on figshare."""


@dataclass(frozen=True)
class DepMapModel:
    """A DepMap cell line model and the identifiers a query may match it by."""

    model_id: str
    cell_line_name: str
    stripped_cell_line_name: str
    ccle_name: str | None
    rrid: str | None
    lineage: str | None

    @property
    def keys(self) -> frozenset[str]:
        """The normalized identifiers that resolve to this model."""
        names = (
            self.model_id,
            self.cell_line_name,
            self.stripped_cell_line_name,
            self.ccle_name,
            self.rrid,
        )
        return frozenset(normalize_cell_line(name) for name in names if name)


def cache_directory() -> Path:
    """
    Return the directory DepMap release files are cached in.

    Returns:
        The ``depmap`` directory under :func:`cellme.cache.cache_root`.
    """
    return cache_root() / "depmap"


def fetch_release_file(
    release: DepMapRelease,
    file: FigshareFile,
    *,
    session: requests.Session | None = None,
    directory: Path | None = None,
) -> Path:
    """
    Return the local path of a release file, downloading and verifying it when absent.

    The file is streamed to a partial file, checked against its pinned MD5, and
    only then renamed into place, so an interrupted or corrupt download is never
    mistaken for a cached copy.

    Args:
        release: The release the file belongs to.
        file: The file to fetch.
        session: An optional requests session to reuse a connection.
        directory: The cache root, defaulting to :func:`cache_directory`.

    Returns:
        The path of the verified local copy.

    Raises:
        SourceUnavailableError: When figshare cannot be reached and the file is
            not cached.
        ValueError: When the downloaded bytes do not match the pinned MD5.
    """
    destination = (directory or cache_directory()) / release.name.lower() / file.name
    if destination.is_file():
        return destination
    destination.parent.mkdir(parents=True, exist_ok=True)
    partial = destination.with_name(destination.name + ".part")
    logger.info(f"Downloading {release.label!r} {file.name!r} to {destination}")
    http = session or requests
    digest = hashlib.md5()
    try:
        with http.get(file.url, stream=True, timeout=_REQUEST_TIMEOUT) as response:
            response.raise_for_status()
            with partial.open("wb") as handle:
                for chunk in response.iter_content(chunk_size=_CHUNK_SIZE):
                    digest.update(chunk)
                    handle.write(chunk)
    except (requests.ConnectionError, requests.Timeout) as error:
        partial.unlink(missing_ok=True)
        raise SourceUnavailableError(
            f"Cannot download {release.label} {file.name} and it is not cached yet: {error}"
        ) from error
    if digest.hexdigest() != file.md5:
        partial.unlink()
        raise ValueError(
            f"Checksum mismatch for {release.label} {file.name}: "
            f"expected MD5 {file.md5} but downloaded {digest.hexdigest()}."
        )
    partial.replace(destination)
    return destination


def _optional(value: str | None) -> str | None:
    """Return a stripped CSV field, or None when it is empty."""
    if value is None:
        return None
    text = value.strip()
    return text or None


def read_models(path: Path) -> list[DepMapModel]:
    """
    Read every cell line model from a DepMap ``Model.csv``.

    Args:
        path: The path to the release's ``Model.csv``.

    Returns:
        The models in file order.
    """
    with path.open(newline="") as handle:
        return [
            DepMapModel(
                model_id=row["ModelID"],
                cell_line_name=row["CellLineName"],
                stripped_cell_line_name=row["StrippedCellLineName"],
                ccle_name=_optional(row.get("CCLEName")),
                rrid=_optional(row.get("RRID")),
                lineage=_optional(row.get("OncotreeLineage")),
            )
            for row in csv.DictReader(handle)
        ]


def resolve_model(query: str, models: list[DepMapModel]) -> DepMapModel:
    """
    Resolve a cell line query to a single DepMap model.

    The query is compared on its normalized alphanumeric form against each
    model's DepMap id (``ACH-000045``), cell line name (``MV4-11``), stripped
    name (``MV411``), CCLE name, and Cellosaurus RRID (``CVCL_0064``).

    Args:
        query: The cell line identifier supplied by the user.
        models: Every model in the release.

    Returns:
        The single matching model.

    Raises:
        CellLineNotFoundError: If no model matches the query.
        AmbiguousCellLineError: If more than one model matches the query.
    """
    wanted = normalize_cell_line(query)
    matches = [model for model in models if wanted in model.keys]
    if len(matches) == 1:
        return matches[0]
    if matches:
        described = ", ".join(
            f"{model.model_id} ({model.cell_line_name}, {model.lineage or 'unknown lineage'})"
            for model in matches
        )
        raise AmbiguousCellLineError(
            f"Query {query!r} matched multiple DepMap models: {described}. "
            "Pass a DepMap model id to choose one."
        )
    names = [model.cell_line_name for model in models]
    suggestions = process.extract(
        wanted,
        [normalize_cell_line(name) for name in names],
        scorer=fuzz.ratio,
        limit=_SUGGESTION_LIMIT,
        score_cutoff=_SUGGESTION_SCORE_CUTOFF,
    )
    if suggestions:
        hint = "Did you mean: " + ", ".join(names[i] for _n, _s, i in suggestions) + "?"
    else:
        hint = "No close matches."
    raise CellLineNotFoundError(f"no DepMap cell line matched {query!r}. {hint}")


def _short_protein_change(protein_change: str | None) -> str | None:
    """
    Render a DepMap HGVS protein change in the CCLE short form.

    Args:
        protein_change: A change such as ``p.A322VfsTer56``, or None.

    Returns:
        The change without its ``p.`` prefix and with ``Ter`` written ``*``, such
        as ``A322Vfs*56``, or None when there is no change.
    """
    if not protein_change:
        return None
    return protein_change.removeprefix("p.").replace("Ter", "*")


def _protein_positions(protein_change: str | None) -> tuple[int | None, int | None]:
    """
    Parse the first and last affected residue from a short-form protein change.

    Args:
        protein_change: A short-form change such as ``D600_L601insHVDFREYEYD``.

    Returns:
        The start and end residues, the end equal to the start for one residue,
        or a pair of None when the change does not open with a residue position.
    """
    if protein_change is None:
        return None, None
    match = re.match(r"[A-Z*](\d+)(?:_[A-Z*](\d+))?", protein_change)
    if match is None:
        return None, None
    start = int(match.group(1))
    end = int(match.group(2)) if match.group(2) else start
    return start, end


def _variant_class(consequence: str, reference: str, alternate: str) -> str:
    """
    Map a VEP consequence to a MAF variant classification.

    The most severe term, which VEP lists first, decides the classification.
    Frameshift and other protein-altering terms are split into the insertion or
    deletion form, and in-frame or frameshift form, from the allele lengths.

    Args:
        consequence: The ``&``-joined VEP consequence terms of the variant.
        reference: The VCF-style reference allele.
        alternate: The VCF-style alternate allele.

    Returns:
        The MAF variant classification, or the leading VEP term itself when it
        has no MAF equivalent.
    """
    term = consequence.split("&", 1)[0]
    if term in _VEP_TO_MAF:
        return _VEP_TO_MAF[term]
    if term not in _LENGTH_DEPENDENT_TERMS:
        return term
    change = len(alternate) - len(reference)
    if change == 0:
        return "Missense_Mutation"
    kind = "Ins" if change > 0 else "Del"
    if change % 3 == 0 and term != "frameshift_variant":
        return f"In_Frame_{kind}"
    return f"Frame_Shift_{kind}"


def mutation_from_row(row: dict[str, str]) -> Mutation:
    """
    Convert one DepMap mutation row into a MAF-style Mutation.

    DepMap writes VCF-style alleles in which an insertion or deletion carries a
    shared left anchor base. The anchor is split off into
    :attr:`Mutation.anchor_base` and the indel is re-encoded with the MAF dash
    convention, so it flows through the same record builder as a cBioPortal call.

    Args:
        row: One row of ``OmicsSomaticMutations.csv`` keyed by column name.

    Returns:
        The parsed Mutation on GRCh38.
    """
    chromosome = row["Chrom"].removeprefix("chr")
    chromosome = "MT" if chromosome == "M" else chromosome
    position = int(row["Pos"])
    reference = row["Ref"].upper()
    alternate = row["Alt"].upper()
    is_indel = len(reference) != len(alternate) and reference[0] == alternate[0]
    anchor: str | None = None
    if is_indel and len(alternate) == 1:
        anchor = reference[0]
        start, end = position + 1, position + len(reference) - 1
        maf_reference, maf_alternate, variant_type = reference[1:], _DASH, "DEL"
    elif is_indel and len(reference) == 1:
        anchor = reference[0]
        start, end = position, position + 1
        maf_reference, maf_alternate, variant_type = _DASH, alternate[1:], "INS"
    else:
        start, end = position, position + len(reference) - 1
        maf_reference, maf_alternate = reference, alternate
        variant_type = _SUBSTITUTION_TYPES.get(len(reference), "ONP")
        if len(reference) != len(alternate):
            variant_type = "ONP"
    protein_change = _short_protein_change(_optional(row.get("ProteinChange")))
    protein_start, protein_end = _protein_positions(protein_change)
    entrez = _optional(row.get("EntrezGeneID"))
    return Mutation(
        gene=row.get("HugoSymbol") or "",
        entrez_gene_id=int(float(entrez)) if entrez else None,
        chromosome=chromosome,
        start_position=start,
        end_position=end,
        reference_allele=maf_reference,
        variant_allele=maf_alternate,
        protein_change=protein_change,
        variant_class=_variant_class(row.get("VariantInfo") or "", reference, alternate),
        variant_type=variant_type,
        ncbi_build="GRCh38",
        refseq_mrna_id=_optional(row.get("VepManeSelect")),
        protein_pos_start=protein_start,
        protein_pos_end=protein_end,
        anchor_base=anchor,
    )


def read_mutations(path: Path, model: DepMapModel) -> list[Mutation]:
    """
    Read every somatic mutation call for one model from a release's mutation table.

    Only rows whose ``ModelID`` matches are decoded, so a scan of the full table
    stays cheap.

    Args:
        path: The path to the release's ``OmicsSomaticMutations.csv``.
        model: The model to read calls for.

    Returns:
        The model's mutations in file order.

    Raises:
        NoMutationCallsError: When the model has no calls in the table, which
            means it was not sequenced for this release.
    """
    with path.open(newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        model_column = header.index("ModelID")
        mutations = [
            mutation_from_row(dict(zip(header, row, strict=True)))
            for row in reader
            if row[model_column] == model.model_id
        ]
    if not mutations:
        raise NoMutationCallsError(
            f"DepMap model {model.model_id} ({model.cell_line_name}) has no somatic "
            "mutation calls in this release."
        )
    return mutations
