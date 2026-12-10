"""Reader for DepMap Public releases of cell line models, mutation calls, and copy number."""

import hashlib
import logging
import re
from collections.abc import Iterator
from collections.abc import Mapping
from contextlib import contextmanager
from dataclasses import dataclass
from enum import StrEnum
from pathlib import Path
from typing import Annotated
from typing import ClassVar
from typing import TextIO
from typing import Unpack

import requests
from rapidfuzz import fuzz
from rapidfuzz import process
from typeline import Codecs
from typeline import CsvReader
from typeline import ExtraColumns
from typeline import FieldCodec
from typeline import FixedRecordType
from typeline import ReaderOptions
from typeline import RecordType
from typeline.codecs import delimited

from cellme.cache import cache_root
from cellme.cbioportal import AmbiguousCellLineError
from cellme.cbioportal import CellLineError
from cellme.cbioportal import CellLineNotFoundError
from cellme.cbioportal import Mutation
from cellme.cbioportal import normalize_cell_line
from cellme.copy_number import CopyNumberProfile
from cellme.copy_number import CopyNumberSegment
from cellme.copy_number import mean_copies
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
class CopyNumberFiles:
    """The files of a DepMap release that together give a model's absolute copy number."""

    profiles: FigshareFile
    """The table of sequencing profiles, which maps each profile to its model and data type."""

    default_profiles: FigshareFile
    """The table that gives the profile DepMap prefers for each model."""

    segments: FigshareFile
    """The table of absolute copy-number segments per profile."""

    signatures: FigshareFile
    """The table of genomic signatures per profile, which holds the ploidy."""


@dataclass(frozen=True)
class DepMapRelease:
    """A DepMap Public release and the files cellme reads from it."""

    name: str
    doi: str
    models: FigshareFile
    mutations: FigshareFile
    copy_number: CopyNumberFiles | None = None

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
    copy_number=CopyNumberFiles(
        profiles=FigshareFile("OmicsProfiles.csv", 51065723, "7195088a5fc41eddb3f896c6e984a992"),
        default_profiles=FigshareFile(
            "OmicsDefaultModelProfiles.csv", 51065339, "4d342a03701c0a4c0742fedb56c1de40"
        ),
        segments=FigshareFile(
            "OmicsAbsoluteCNSegmentsProfile.csv", 51065321, "e5d3a4425a3ce6d77c42ca75cd13b71b"
        ),
        signatures=FigshareFile(
            "OmicsSignaturesProfile.csv", 51065729, "94f8afe88b5a896126b4f122d836bb44"
        ),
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


Trimmed = Annotated[str, "trimmed"]
"""Text that a release may pad with spaces, read without them, and as None when only spaces."""

WholeNumber = Annotated[int, "whole number"]
"""An integer that a release may write with a trailing ``.0``."""

ConsequenceTerms = Annotated[tuple[str, ...], "consequence terms"]
"""The ``&``-joined VEP consequence terms of a variant, most severe first."""


def _trimmed(text: str) -> str | None:
    """Read padded text without its padding, or None when it is only padding."""
    return text.strip() or None


def _whole_number(text: str) -> int | None:
    """Read an integer that may carry a trailing ``.0``, or None from a blank cell."""
    if not text.strip():
        return None
    number = float(text)
    if not number.is_integer():
        raise ValueError(f"Expected a whole number, not {text!r}!")
    return int(number)


_CODECS: Codecs = {
    Trimmed: FieldCodec(from_text=_trimmed, into_text=lambda text: text or ""),
    WholeNumber: FieldCodec(from_text=_whole_number, into_text=str),
    ConsequenceTerms: delimited(str, sep="&", container=tuple),
}
"""How the fields of a DepMap row that need more than a plain cast are read."""


class _DepMapReader(CsvReader[RecordType]):
    """
    A reader of one table of a DepMap release.

    Each row is decoded as it is read, so a malformed cell raises a ``ValueError``
    that gives its line and field. No line is a comment, since a release has none.
    """

    columns: ClassVar[Mapping[str, str]] = {}
    """The column each field of the row type is read from, by field name."""

    def __init__(self, handle: TextIO, /, **options: Unpack[ReaderOptions]) -> None:
        defaults: ReaderOptions = {
            "rename": self.columns,
            "codecs": _CODECS,
            "comment_prefixes": (),
        }
        super().__init__(handle, **(defaults | options))


class ReleaseTableError(ValueError):
    """Raised when a cached DepMap release table has a missing column or a malformed cell."""


@contextmanager
def _release_table_errors() -> Iterator[None]:
    """
    Raise a :class:`ReleaseTableError` in place of a ``ValueError`` from reading a table.

    Raises:
        ReleaseTableError: When a column is missing or a row has a malformed cell.
    """
    try:
        yield
    except ValueError as error:
        raise ReleaseTableError(
            f"Cannot read a cached DepMap table: {error} Delete the file to download it again."
        ) from error


@dataclass(frozen=True)
class _ModelRow:
    """The columns of one ``Model.csv`` row that identify a cell line model."""

    model_id: str
    cell_line_name: str
    stripped_cell_line_name: str
    ccle_name: Trimmed | None
    rrid: Trimmed | None
    lineage: Trimmed | None
    extra: ExtraColumns = ()


class _ModelReader(_DepMapReader[_ModelRow], FixedRecordType):
    """A reader of a release's ``Model.csv``."""

    columns: ClassVar[Mapping[str, str]] = {
        "model_id": "ModelID",
        "cell_line_name": "CellLineName",
        "stripped_cell_line_name": "StrippedCellLineName",
        "ccle_name": "CCLEName",
        "rrid": "RRID",
        "lineage": "OncotreeLineage",
    }


def read_models(path: Path) -> list[DepMapModel]:
    """
    Read every cell line model from a DepMap ``Model.csv``.

    Args:
        path: The path to the release's ``Model.csv``.

    Returns:
        The models in file order.

    Raises:
        ReleaseTableError: When a column is missing or a cell is malformed in any row.
    """
    with _release_table_errors(), _ModelReader.from_path(path) as reader:
        return [
            DepMapModel(
                model_id=row.model_id,
                cell_line_name=row.cell_line_name,
                stripped_cell_line_name=row.stripped_cell_line_name,
                ccle_name=row.ccle_name,
                rrid=row.rrid,
                lineage=row.lineage,
            )
            for row in reader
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


def _variant_class(consequence: ConsequenceTerms, reference: str, alternate: str) -> str:
    """
    Map a VEP consequence to a MAF variant classification.

    The most severe term, which VEP lists first, decides the classification.
    Frameshift and other protein-altering terms are split into the insertion or
    deletion form, and in-frame or frameshift form, from the allele lengths.

    Args:
        consequence: The VEP consequence terms of the variant, most severe first.
        reference: The VCF-style reference allele.
        alternate: The VCF-style alternate allele.

    Returns:
        The MAF variant classification, or the leading VEP term itself when it
        has no MAF equivalent.
    """
    term = consequence[0] if consequence else ""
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


@dataclass(frozen=True)
class MutationRow:
    """The columns of one ``OmicsSomaticMutations.csv`` row that describe a mutation call."""

    chromosome: str
    position: int
    reference: str
    alternate: str
    consequence: ConsequenceTerms
    protein_change: Trimmed | None
    gene: str
    entrez_gene_id: WholeNumber | None
    mane_select: Trimmed | None
    model_id: str
    extra: ExtraColumns = ()


class _MutationReader(_DepMapReader[MutationRow], FixedRecordType):
    """A reader of a release's ``OmicsSomaticMutations.csv``."""

    columns: ClassVar[Mapping[str, str]] = {
        "chromosome": "Chrom",
        "position": "Pos",
        "reference": "Ref",
        "alternate": "Alt",
        "consequence": "VariantInfo",
        "protein_change": "ProteinChange",
        "gene": "HugoSymbol",
        "entrez_gene_id": "EntrezGeneID",
        "mane_select": "VepManeSelect",
        "model_id": "ModelID",
    }


def mutation_from_row(row: MutationRow) -> Mutation:
    """
    Convert one DepMap mutation row into a MAF-style Mutation.

    DepMap writes VCF-style alleles in which an insertion or deletion carries a
    shared left anchor base. The anchor is split off into
    :attr:`Mutation.anchor_base` and the indel is re-encoded with the MAF dash
    convention, so it flows through the same record builder as a cBioPortal call.

    Args:
        row: One row of ``OmicsSomaticMutations.csv``.

    Returns:
        The parsed Mutation on GRCh38.
    """
    chromosome = row.chromosome.removeprefix("chr")
    chromosome = "MT" if chromosome == "M" else chromosome
    position = row.position
    reference = row.reference.upper()
    alternate = row.alternate.upper()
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
    protein_change = _short_protein_change(row.protein_change)
    protein_start, protein_end = _protein_positions(protein_change)
    return Mutation(
        gene=row.gene,
        entrez_gene_id=row.entrez_gene_id,
        chromosome=chromosome,
        start_position=start,
        end_position=end,
        reference_allele=maf_reference,
        variant_allele=maf_alternate,
        protein_change=protein_change,
        variant_class=_variant_class(row.consequence, reference, alternate),
        variant_type=variant_type,
        ncbi_build="GRCh38",
        refseq_mrna_id=row.mane_select,
        protein_pos_start=protein_start,
        protein_pos_end=protein_end,
        anchor_base=anchor,
    )


def read_mutations(path: Path, model: DepMapModel) -> list[Mutation]:
    """
    Read every somatic mutation call for one model from a release's mutation table.

    Args:
        path: The path to the release's ``OmicsSomaticMutations.csv``.
        model: The model to read calls for.

    Returns:
        The model's mutations in file order.

    Raises:
        NoMutationCallsError: When the model has no calls in the table, which
            means it was not sequenced for this release.
        ReleaseTableError: When a column is missing or a cell is malformed in
            any row, not only in the model's rows.
    """
    with _release_table_errors(), _MutationReader.from_path(path) as reader:
        mutations = [mutation_from_row(row) for row in reader if row.model_id == model.model_id]
    if not mutations:
        raise NoMutationCallsError(
            f"DepMap model {model.model_id} ({model.cell_line_name}) has no somatic "
            "mutation calls in this release."
        )
    return mutations


_DNA_DATATYPES: tuple[str, ...] = ("wgs", "wes")
"""The profile data types copy number is called from, most trusted first."""


@dataclass(frozen=True)
class _ProfileRow:
    """The columns of one ``OmicsProfiles.csv`` row that tie a profile to its model."""

    profile_id: str
    model_id: str
    datatype: str
    extra: ExtraColumns = ()


class _ProfileReader(_DepMapReader[_ProfileRow], FixedRecordType):
    """A reader of a release's ``OmicsProfiles.csv``."""

    columns: ClassVar[Mapping[str, str]] = {
        "profile_id": "ProfileID",
        "model_id": "ModelID",
        "datatype": "Datatype",
    }


@dataclass(frozen=True)
class _DefaultProfileRow:
    """The columns of one ``OmicsDefaultModelProfiles.csv`` row that give a default profile."""

    model_id: str
    profile_id: str
    extra: ExtraColumns = ()


class _DefaultProfileReader(_DepMapReader[_DefaultProfileRow], FixedRecordType):
    """A reader of a release's ``OmicsDefaultModelProfiles.csv``."""

    columns: ClassVar[Mapping[str, str]] = {"model_id": "ModelID", "profile_id": "ProfileID"}


def _dna_profiles(profiles: Path, defaults: Path, model: DepMapModel) -> list[str]:
    """
    List a model's DNA sequencing profiles, most preferred first.

    The profile DepMap lists as the model's default comes first, then whole-genome
    before whole-exome profiles, then profile identifier order.

    Args:
        profiles: The path to the release's ``OmicsProfiles.csv``.
        defaults: The path to the release's ``OmicsDefaultModelProfiles.csv``.
        model: The model to list profiles for.

    Returns:
        The identifiers of the model's DNA profiles in preference order.
    """
    with _release_table_errors(), _DefaultProfileReader.from_path(defaults) as reader:
        preferred = {row.profile_id for row in reader if row.model_id == model.model_id}
    with _release_table_errors(), _ProfileReader.from_path(profiles) as reader:
        datatypes = {
            row.profile_id: row.datatype
            for row in reader
            if row.model_id == model.model_id and row.datatype in _DNA_DATATYPES
        }
    return sorted(
        datatypes,
        key=lambda profile: (
            profile not in preferred,
            _DNA_DATATYPES.index(datatypes[profile]),
            profile,
        ),
    )


class _LohStatus(StrEnum):
    """The loss-of-heterozygosity status a release gives a copy-number segment."""

    NONE = ""
    LOH = "LOH"
    COPY_NEUTRAL_LOH = "COPY-NEUTRAL LOH"
    WHOLE_ARM_LOH = "WHOLE ARM LOH"
    WHOLE_ARM_COPY_NEUTRAL_LOH = "WHOLE ARM COPY-NEUTRAL LOH"


@dataclass(frozen=True)
class _SegmentRow:
    """One row of ``OmicsAbsoluteCNSegmentsProfile.csv``, a segment of one profile."""

    profile_id: str
    chromosome: str
    start: int
    end: int
    total_copies: float | None
    minor_copies: float | None
    loh_status: _LohStatus
    extra: ExtraColumns = ()


class _SegmentReader(_DepMapReader[_SegmentRow], FixedRecordType):
    """A reader of a release's ``OmicsAbsoluteCNSegmentsProfile.csv``."""

    columns: ClassVar[Mapping[str, str]] = {
        "profile_id": "ProfileID",
        "chromosome": "Chromosome",
        "start": "Start",
        "end": "End",
        "total_copies": "SegmentAbsoluteCN",
        "minor_copies": "MinorAlleleAbsoluteCN",
        "loh_status": "LoHStatus",
    }


def _segment_from_row(row: _SegmentRow) -> CopyNumberSegment | None:
    """Convert one absolute copy-number segment row, or None when it has no copy number."""
    if row.total_copies is None:
        return None
    return CopyNumberSegment(
        chromosome=row.chromosome.removeprefix("chr"),
        start=row.start,
        end=row.end,
        total_copies=row.total_copies,
        minor_copies=row.minor_copies,
        loss_of_heterozygosity=row.loh_status is not _LohStatus.NONE,
    )


@dataclass(frozen=True)
class _SignatureRow:
    """The columns of one ``OmicsSignaturesProfile.csv`` row that give a profile's ploidy."""

    profile_id: str
    ploidy: float | None
    extra: ExtraColumns = ()


class _SignatureReader(_DepMapReader[_SignatureRow], FixedRecordType):
    """A reader of a release's ``OmicsSignaturesProfile.csv``, whose profile column has no name."""

    columns: ClassVar[Mapping[str, str]] = {"profile_id": "", "ploidy": "Ploidy"}


def _read_ploidy(signatures: Path, profile_id: str) -> float | None:
    """Read a profile's ploidy from a release's ``OmicsSignaturesProfile.csv``, when it has one."""
    with _release_table_errors(), _SignatureReader.from_path(signatures) as reader:
        return next((row.ploidy for row in reader if row.profile_id == profile_id), None)


def read_copy_number(
    *,
    profiles: Path,
    defaults: Path,
    segments: Path,
    signatures: Path,
    model: DepMapModel,
) -> CopyNumberProfile | None:
    """
    Read the absolute copy-number profile of one model from a release's tables.

    A model may have several DNA sequencing profiles, and DepMap publishes
    absolute copy number only for those its caller could fit. The most preferred
    profile that has segments is read: the model's default profile, then a
    whole-genome before a whole-exome profile. The ploidy comes from the profile's
    genomic signatures, falling back to the length-weighted mean copy number of
    its segments.

    Args:
        profiles: The path to the release's ``OmicsProfiles.csv``.
        defaults: The path to the release's ``OmicsDefaultModelProfiles.csv``.
        segments: The path to the release's ``OmicsAbsoluteCNSegmentsProfile.csv``.
        signatures: The path to the release's ``OmicsSignaturesProfile.csv``.
        model: The model to read copy number for.

    Returns:
        The model's copy-number profile, or None when the release has no absolute
        copy number for any of the model's profiles.

    Raises:
        ReleaseTableError: When a column is missing or a row read has a malformed
            cell, which need not be one of the model's rows.
    """
    candidates = _dna_profiles(profiles, defaults, model)
    by_profile: dict[str, list[CopyNumberSegment]] = {}
    with _release_table_errors(), _SegmentReader.from_path(segments) as reader:
        for row in reader:
            if row.profile_id in candidates:
                segment = _segment_from_row(row)
                if segment is not None:
                    by_profile.setdefault(row.profile_id, []).append(segment)
    profile_id = next((profile for profile in candidates if profile in by_profile), None)
    if profile_id is None:
        return None
    found = tuple(by_profile[profile_id])
    ploidy = _read_ploidy(signatures, profile_id)
    return CopyNumberProfile(
        profile_id=profile_id,
        ploidy=mean_copies(found) if ploidy is None else ploidy,
        segments=found,
    )
