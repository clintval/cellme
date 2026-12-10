"""Conversion of cell line mutations and copy number into a sorted, well-described VCF."""

import logging
from collections.abc import Callable
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path
from typing import ClassVar
from typing import NamedTuple

import pysam
from liftover import get_lifter

from cellme.builds import ContigStyle
from cellme.builds import GenomeBuild
from cellme.builds import contig_order
from cellme.builds import contigs_for
from cellme.builds import styled_contig
from cellme.cbioportal import Mutation
from cellme.chain import LiftedInterval
from cellme.chain import LiftInterval
from cellme.chain import is_fragment
from cellme.copy_number import COPY_NUMBER_DECIMALS
from cellme.copy_number import CopyNumberEvent
from cellme.copy_number import CopyNumberProfile
from cellme.copy_number import CopyNumberSegment
from cellme.copy_number import whole_copies

logger = logging.getLogger("cellme")


@dataclass(frozen=True)
class LiftedCoordinate:
    """A coordinate lifted to the target build, with the strand of its chain block."""

    position: int
    """The 1-based position on the target build."""

    negative_strand: bool
    """True when the source maps to the minus strand, so alleles must be reoriented."""


LiftPosition = Callable[[str, int], LiftedCoordinate | None]
"""A callable mapping a source (contig, 1-based position) to a lifted coordinate."""

AnchorBase = Callable[[str, int], str]
"""A callable returning the single reference base at a (contig, 1-based position)."""

_COMPLEMENTS: dict[str, str] = {
    "A": "T",
    "C": "G",
    "G": "C",
    "T": "A",
    "U": "A",
    "M": "K",
    "K": "M",
    "R": "Y",
    "Y": "R",
    "W": "W",
    "S": "S",
    "B": "V",
    "V": "B",
    "H": "D",
    "D": "H",
    "N": "N",
    "a": "t",
    "c": "g",
    "g": "c",
    "t": "a",
    "u": "a",
    "m": "k",
    "k": "m",
    "r": "y",
    "y": "r",
    "w": "w",
    "s": "s",
    "b": "v",
    "v": "b",
    "h": "d",
    "d": "h",
    "n": "n",
}
"""Complement of every IUPAC nucleotide code, in both cases, including the N placeholder."""

_INVALID_BASES: str = "".join(c for c in (chr(o) for o in range(256)) if c not in _COMPLEMENTS)
"""Every byte that is not an IUPAC nucleotide code, dropped during complementing."""

_COMPLEMENTS_TABLE: dict[int, int | None] = str.maketrans(
    "".join(_COMPLEMENTS.keys()), "".join(_COMPLEMENTS.values()), _INVALID_BASES
)
"""Translation table mapping each base to its complement for fast reverse-complementing."""


def _reverse_complement(bases: str) -> str:
    """
    Return the reverse complement of a DNA sequence over the IUPAC alphabet.

    Alleles lifted across a minus-strand chain block are read on the opposite
    strand, so both their order and their bases must be flipped to sit on the
    target build's forward strand. Degenerate IUPAC codes are complemented too.

    Args:
        bases: A DNA sequence over the IUPAC nucleotide codes.

    Returns:
        The reverse complement of the sequence.

    Raises:
        KeyError: When the sequence contains a character that is not an IUPAC
            nucleotide code, which would otherwise be silently dropped.
    """
    reverse_complemented = bases.translate(_COMPLEMENTS_TABLE)[::-1]
    if len(reverse_complemented) != len(bases):
        bad_bases = "".join({base for base in bases if base not in _COMPLEMENTS})
        raise KeyError(f"Invalid bases found: {bad_bases}")
    return reverse_complemented


ReferenceLookup = Callable[[str, int, int], str]
"""A callable returning the reference bases over a 1-based, inclusive ``[start, end]`` span."""

_DASH: str = "-"
"""The MAF sentinel for the absent allele of an insertion or deletion."""

InfoValue = str | int | float | bool
"""The value types cellme writes into a VCF INFO field."""


def _percent_encode_info_value(value: InfoValue) -> InfoValue:
    """
    Percent-encode a VCF INFO field value per the VCF 4.3 specification.

    Spaces, semicolons, equals signs, percent signs, and other reserved
    characters are replaced with their percent-encoded equivalents so the
    emitted INFO field is spec-compliant.

    Args:
        value: The INFO field value to encode.

    Returns:
        The value with reserved characters percent-encoded, or the original
        value unchanged for non-string types.
    """
    if not isinstance(value, str):
        return value
    encoded: list[str] = []
    for char in value:
        if char in _INFO_RESERVED:
            encoded.append(f"%{ord(char):02X}")
        else:
            encoded.append(char)
    return "".join(encoded)


_INFO_RESERVED: frozenset[str] = frozenset(" \t\n\r;=%,")
"""Characters that must be percent-encoded in VCF INFO string values."""


class TruthTrackError(Exception):
    """
    Base class for failures raised while building truth-track VCF records.

    A subclass may record the command-line flag that downgrades the failure from
    a raised error to a dropped-and-warned record, so the command line can point
    the user at the matching opt-out. It is left empty when dropping is already
    the default and no such opt-out flag exists.
    """

    opt_out_flag: ClassVar[str] = ""
    """The command-line flag that turns this error into a dropped, warned record."""


class LiftoverError(TruthTrackError):
    """
    Raised when a mutation's coordinate cannot be lifted to the target build.

    Liftover failures are lenient by default and only surface as a raised error
    when the run opts into strict liftover with ``--raise-on-liftover-fails``, so
    there is no opt-out flag to advertise.
    """


class ReferenceMismatchError(TruthTrackError):
    """Raised when a record's REF allele disagrees with the target reference."""

    opt_out_flag: ClassVar[str] = "--skip-ref-mismatch"


def _describe(mutation: Mutation) -> str:
    """
    Render a short, human-readable label for a mutation for use in messages.

    Args:
        mutation: The source mutation.

    Returns:
        A ``gene proteinChange`` label when both are known, the gene alone when
        only it is known, otherwise the literal ``variant``.
    """
    if mutation.gene and mutation.protein_change:
        return f"{mutation.gene} {mutation.protein_change}"
    if mutation.gene:
        return mutation.gene
    return "variant"


@dataclass(frozen=True)
class InfoField:
    """A single INFO field definition used for both the header and records."""

    key: str
    number: str
    type: str
    description: str


INFO_FIELDS: tuple[InfoField, ...] = (
    InfoField("GENE", "1", "String", "HUGO gene symbol"),
    InfoField(
        "PROTEIN_CHANGE",
        "1",
        "String",
        "Protein-level change in short form (HGVS p.-like), e.g. R306*",
    ),
    InfoField(
        "VARIANT_CLASS",
        "1",
        "String",
        "Variant classification (MAF-style), e.g. Missense_Mutation",
    ),
    InfoField(
        "VARIANT_TYPE",
        "1",
        "String",
        "Sequence alteration type: SNP, DNP, TNP, ONP, INS, or DEL",
    ),
    InfoField("CELL_LINE", "1", "String", "Cell line resolved from the query"),
    InfoField(
        "SAMPLE_ID",
        "1",
        "String",
        "Source identifier for the cell line: a CCLE sample id or a DepMap model id",
    ),
    InfoField("ENTREZ", "1", "Integer", "NCBI Entrez gene identifier"),
    InfoField("REFSEQ", "1", "String", "RefSeq mRNA accession for the annotated transcript"),
    InfoField("PROTEIN_POS", "1", "String", "Affected protein position or range, 1-based"),
    InfoField(
        "SOURCE",
        "1",
        "String",
        "Source database and release, e.g. cBioPortal CCLE ccle_broad_2019 or DepMap Public 24Q4",
    ),
    InfoField(
        "ORIGINAL_BUILD",
        "1",
        "String",
        "Genome build of the source coordinates before any liftover",
    ),
    InfoField(
        "ORIGINAL_LOCUS",
        "1",
        "String",
        "Original locus before liftover on ORIGINAL_BUILD in UCSC position format: chrom:pos "
        "for a mutation, or chrom:start-end of the whole source segment for a copy-number record",
    ),
    InfoField(
        "LIFTED",
        "0",
        "Flag",
        "Coordinate was lifted from ORIGINAL_BUILD to the output reference build",
    ),
    InfoField(
        "ANCHOR",
        "1",
        "String",
        "Provenance of the anchor base of an indel or copy-number record: reference "
        "(from --reference), source (reported by the mutation source), or placeholder (N)",
    ),
)
"""The INFO schema of every truth track, in header order."""

COPY_NUMBER_INFO_FIELDS: tuple[InfoField, ...] = (
    InfoField("END", "1", "Integer", "End position of the copy-number segment"),
    InfoField(
        "SVTYPE",
        "1",
        "String",
        "Copy-number alteration against CN_BASELINE: DEL for fewer copies, DUP for more, "
        "or CNV for the baseline copy number with loss of heterozygosity",
    ),
    InfoField("IMPRECISE", "0", "Flag", "Segment boundaries are approximate"),
    InfoField("CN", "1", "Integer", "Total copy number of the segment as a whole copy"),
    InfoField("ABSOLUTE_CN", "1", "Float", "Absolute total copy number of the segment"),
    InfoField(
        "MINOR_CN",
        "1",
        "Float",
        "Absolute copy number of the less abundant parental haplotype of the segment",
    ),
    InfoField("LOH", "0", "Flag", "Segment has lost heterozygosity"),
    InfoField(
        "CN_BASELINE",
        "1",
        "Integer",
        "Copy number DEL and DUP are called against: the cell line ploidy rounded to a whole "
        "copy, with halves rounded up",
    ),
    InfoField(
        "PLOIDY",
        "1",
        "Float",
        "Ploidy of the cell line from its copy-number caller, or its mean copy number when the "
        "caller publishes none",
    ),
)
"""The INFO schema a truth track with copy-number records adds, in header order."""


@dataclass(frozen=True)
class TrackContext:
    """The per-run context shared by every record in a truth-track VCF."""

    cell_line: str
    sample_id: str
    source: str
    """The source database and release, e.g. ``cBioPortal CCLE ccle_broad_2019``."""
    source_build: GenomeBuild
    target_build: GenomeBuild
    citation: str | None = None
    """The DOI and license of the source release, when it asks for attribution."""


@dataclass(frozen=True)
class VcfRecord:
    """A single VCF record with its 1-based position and resolved alleles."""

    contig: str
    position: int
    identifier: str | None
    reference_allele: str
    alternate_allele: str
    info: dict[str, InfoValue]
    end: int | None = None
    """The 1-based last position of a symbolic allele, or None to end at the REF allele."""


def _identifier(mutation: Mutation) -> str | None:
    """
    Build a stable, meaningful VCF identifier for a mutation.

    Args:
        mutation: The source mutation.

    Returns:
        A ``gene:proteinChange`` token when available, a ``gene:chrom:pos`` token
        when only the gene is known, otherwise None.
    """
    if mutation.gene and mutation.protein_change:
        return f"{mutation.gene}:{mutation.protein_change}"
    if mutation.gene:
        return f"{mutation.gene}:{mutation.chromosome}:{mutation.start_position}"
    return None


def _format_protein_position(mutation: Mutation) -> str | None:
    """
    Format the affected protein position or range for the PROTEIN_POS field.

    Args:
        mutation: The source mutation.

    Returns:
        A single position, a hyphenated range, or None when unknown.
    """
    start = mutation.protein_pos_start
    end = mutation.protein_pos_end
    if start is None:
        return None
    if end is None or end == start:
        return str(start)
    return f"{start}-{end}"


def _original_locus(mutation: Mutation) -> str:
    """
    Format the pre-liftover locus in UCSC position syntax.

    Source contigs are held without a ``chr`` prefix, so one is added. A variant
    spanning a single base is rendered as ``chrom:pos``; a wider variant is
    rendered as the range ``chrom:start-end`` using the original coordinates.

    Args:
        mutation: The source mutation, on the source build.

    Returns:
        The UCSC-style locus string, for example ``chr17:7577022``.
    """
    if mutation.start_position == mutation.end_position:
        return f"chr{mutation.chromosome}:{mutation.start_position}"
    return f"chr{mutation.chromosome}:{mutation.start_position}-{mutation.end_position}"


def _build_info(
    mutation: Mutation,
    context: TrackContext,
    *,
    lifted: bool,
    anchor_source: str | None,
) -> dict[str, InfoValue]:
    """
    Assemble the INFO mapping for one record from its mutation and context.

    Args:
        mutation: The source mutation.
        context: The shared per-run context.
        lifted: Whether the coordinate was lifted to the target build.
        anchor_source: The indel anchor provenance, or None for substitutions.

    Returns:
        A mapping of INFO keys to values, omitting fields with no value.
    """
    info: dict[str, InfoValue] = {}
    if mutation.gene:
        info["GENE"] = mutation.gene
    if mutation.protein_change:
        info["PROTEIN_CHANGE"] = mutation.protein_change
    if mutation.variant_class:
        info["VARIANT_CLASS"] = mutation.variant_class
    if mutation.variant_type:
        info["VARIANT_TYPE"] = mutation.variant_type
    info["CELL_LINE"] = context.cell_line
    info["SAMPLE_ID"] = context.sample_id
    if mutation.entrez_gene_id is not None:
        info["ENTREZ"] = mutation.entrez_gene_id
    if mutation.refseq_mrna_id:
        info["REFSEQ"] = mutation.refseq_mrna_id
    protein_position = _format_protein_position(mutation)
    if protein_position is not None:
        info["PROTEIN_POS"] = protein_position
    info["SOURCE"] = context.source
    info["ORIGINAL_BUILD"] = context.source_build.grch_name
    if lifted:
        info["ORIGINAL_LOCUS"] = _original_locus(mutation)
        info["LIFTED"] = True
    if anchor_source is not None:
        info["ANCHOR"] = anchor_source
    return info


def _lift(
    lift_position: LiftPosition | None,
    mutation: Mutation,
    context: TrackContext,
    position: int,
) -> LiftedCoordinate:
    """
    Lift one source position to the target build, or raise :class:`LiftoverError`.

    Args:
        lift_position: The lifter, or None when the source and target builds match.
        mutation: The source mutation, used only to describe a failure.
        context: The shared per-run context, used to name the builds in a failure.
        position: The 1-based source position to lift.

    Returns:
        The lifted coordinate. When no lifter is supplied the position passes
        through unchanged on the forward strand.

    Raises:
        LiftoverError: When the position cannot be mapped to the target build.
    """
    if lift_position is None:
        return LiftedCoordinate(position=position, negative_strand=False)
    lifted = lift_position(mutation.chromosome, position)
    if lifted is None:
        raise LiftoverError(
            f"Could not lift {_describe(mutation)} at {_original_locus(mutation)} "
            f"from {context.source_build.grch_name} to {context.target_build.grch_name}."
        )
    return lifted


def _resolve_anchor(
    anchor_base: AnchorBase | None,
    mutation: Mutation,
    position: int,
    *,
    lifted: bool,
) -> tuple[str, str]:
    """
    Resolve the indel anchor base and its provenance at a target position.

    The target reference wins when one is supplied. Otherwise the anchor the
    source reported is used, but only when no liftover happened, since a lifted
    indel's left neighbor on the target build may be a different base.

    Args:
        anchor_base: A callable returning the target reference base, or None.
        mutation: The source mutation, which may carry its own anchor base.
        position: The 1-based anchor position on the target build.
        lifted: Whether the coordinate was lifted to the target build.

    Returns:
        A tuple of the anchor base and its provenance: ``reference`` when read
        from the target FASTA, ``source`` when reported by the mutation source,
        or ``placeholder`` when it falls back to ``N``.
    """
    if anchor_base is not None:
        return anchor_base(mutation.chromosome, position), "reference"
    if mutation.anchor_base and not lifted:
        return mutation.anchor_base.upper(), "source"
    return "N", "placeholder"


def _lift_span(
    lift_position: LiftPosition | None,
    mutation: Mutation,
    context: TrackContext,
) -> tuple[int, int, bool]:
    """
    Lift both ends of a variant's source span onto the target build.

    Args:
        lift_position: The lifter, or None when the source and target builds match.
        mutation: The source mutation whose start and end positions are lifted.
        context: The shared per-run context, used to name the builds in a failure.

    Returns:
        A tuple of the lower and upper 1-based target positions and whether the
        span sits on the minus strand.

    Raises:
        LiftoverError: When either end fails to lift or the two ends disagree on
            strand, which means the span straddles a chain break.
    """
    start = _lift(lift_position, mutation, context, mutation.start_position)
    end = _lift(lift_position, mutation, context, mutation.end_position)
    if start.negative_strand != end.negative_strand:
        raise LiftoverError(
            f"Could not lift {_describe(mutation)} at {_original_locus(mutation)} "
            f"from {context.source_build.grch_name} to {context.target_build.grch_name}: "
            f"the variant straddles a strand boundary between builds."
        )
    low, high = sorted((start.position, end.position))
    return low, high, start.negative_strand


def build_record(
    mutation: Mutation,
    context: TrackContext,
    *,
    lift_position: LiftPosition | None,
    anchor_base: AnchorBase | None,
) -> VcfRecord | None:
    """
    Convert one source mutation into a VCF record on the target build.

    Coordinates are lifted with strand awareness: a source that maps to a
    minus-strand chain block is placed at the lifted position of its left-most
    base on the target build, and its alleles are reverse-complemented so the
    emitted REF sits on the target build's forward strand. Insertions and
    deletions are left-anchored, so a deletion carries the reference base to the
    left of the deleted sequence and an insertion the base preceding the insertion
    point; the anchor base is read from the target reference when one is supplied,
    and otherwise taken from the source when it reports one and no liftover is needed.

    Args:
        mutation: The source mutation to convert.
        context: The shared per-run context.
        lift_position: A callable that lifts a source position to the target
            build, or None when the source and target builds are the same.
        anchor_base: A callable returning the target reference base for indel
            anchoring, or None to use a placeholder ``N`` anchor.

    Returns:
        The converted record, or None when the mutation is malformed.

    Raises:
        LiftoverError: When ``lift_position`` cannot map the coordinate to the
            target build. The message names the variant and its source locus.
    """
    is_deletion = mutation.variant_allele == _DASH
    is_insertion = mutation.reference_allele == _DASH
    if is_deletion and is_insertion:
        return None

    reference_allele = mutation.reference_allele.upper()
    variant_allele = mutation.variant_allele.upper()

    lifted = lift_position is not None
    anchor_source: str | None = None
    if is_deletion:
        low, _high, negative = _lift_span(lift_position, mutation, context)
        position = low - 1
        if position < 1:
            return None
        deleted = _reverse_complement(reference_allele) if negative else reference_allele
        anchor, anchor_source = _resolve_anchor(anchor_base, mutation, position, lifted=lifted)
        reference_allele = anchor + deleted
        variant_allele = anchor
    elif is_insertion:
        coordinate = _lift(lift_position, mutation, context, mutation.start_position)
        position = coordinate.position - 1 if coordinate.negative_strand else coordinate.position
        if position < 1:
            return None
        inserted = (
            _reverse_complement(variant_allele) if coordinate.negative_strand else variant_allele
        )
        anchor, anchor_source = _resolve_anchor(anchor_base, mutation, position, lifted=lifted)
        reference_allele = anchor
        variant_allele = anchor + inserted
    else:
        if not reference_allele or not variant_allele:
            return None
        low, _high, negative = _lift_span(lift_position, mutation, context)
        position = low
        if negative:
            reference_allele = _reverse_complement(reference_allele)
            variant_allele = _reverse_complement(variant_allele)

    info = _build_info(mutation, context, lifted=lifted, anchor_source=anchor_source)
    return VcfRecord(
        contig=mutation.chromosome,
        position=position,
        identifier=_identifier(mutation),
        reference_allele=reference_allele,
        alternate_allele=variant_allele,
        info=info,
    )


def validate_reference_allele(
    record: VcfRecord,
    mutation: Mutation,
    context: TrackContext,
    reference_lookup: ReferenceLookup,
) -> None:
    """
    Check that a record's REF allele matches the target reference sequence.

    The reference bases spanning the record's REF allele are read from the target
    FASTA and compared to the emitted REF. A single-base REF (a substitution or an
    insertion anchor) checks one base; a multi-base REF (a deletion's anchor base
    plus its deleted bases) checks the whole span.

    Args:
        record: The built record, already positioned on the target build.
        mutation: The source mutation, used only to describe a mismatch.
        context: The shared per-run context, used to name the target build.
        reference_lookup: A callable returning the target reference bases over a
            1-based, inclusive span.

    Raises:
        ReferenceMismatchError: When the REF allele disagrees with the reference.
            The message names the variant, the expected REF, and the actual bases.
    """
    expected = record.reference_allele
    end = record.position + len(expected) - 1
    actual = reference_lookup(record.contig, record.position, end)
    if actual != expected:
        raise ReferenceMismatchError(
            f"REF allele for {_describe(mutation)} at {record.contig}:{record.position} "
            f"on {context.target_build.grch_name} does not match the reference: "
            f"expected REF {expected!r} but the reference has {actual!r}."
        )


def build_records(
    mutations: Iterable[Mutation],
    context: TrackContext,
    *,
    lift_position: LiftPosition | None,
    anchor_base: AnchorBase | None,
    reference_lookup: ReferenceLookup | None = None,
    raise_on_liftover_fails: bool = False,
    skip_ref_mismatch: bool = False,
) -> tuple[list[VcfRecord], int]:
    """
    Convert many mutations, sorted into the target build's contig order.

    Liftover failures are lenient by default: a mutation that cannot be lifted to
    the target build is dropped with a warning, so a truth track still builds from
    the coordinates that do lift. Reference-base mismatches are strict by default:
    an emitted record whose REF disagrees with the supplied reference raises rather
    than being silently dropped, since a mismatch signals a miscalled record. Each
    default has an opt-in that flips it.

    Args:
        mutations: The source mutations.
        context: The shared per-run context.
        lift_position: A callable that lifts a source position to the target
            build, or None when the source and target builds are the same.
        anchor_base: A callable returning the target reference base for indel
            anchoring, or None to use a placeholder ``N`` anchor.
        reference_lookup: A callable returning target reference bases over a span,
            used to validate each record's REF allele, or None to skip that check.
        raise_on_liftover_fails: Raise :class:`LiftoverError` on a liftover failure
            instead of dropping the mutation with a warning.
        skip_ref_mismatch: Drop and warn on a reference-base mismatch instead of
            raising :class:`ReferenceMismatchError`.

    Returns:
        A tuple of the sorted records and the count of mutations that were
        dropped because they were malformed, sit on a contig that is not part of
        the target build, could not be lifted, or failed reference validation.

    Raises:
        LiftoverError: When a coordinate cannot be lifted and
            ``raise_on_liftover_fails`` is True.
        ReferenceMismatchError: When a record's REF disagrees with the reference
            and ``skip_ref_mismatch`` is False.
    """
    order = contig_order(context.target_build)
    records: list[VcfRecord] = []
    dropped = 0
    for mutation in mutations:
        try:
            record = build_record(
                mutation, context, lift_position=lift_position, anchor_base=anchor_base
            )
        except LiftoverError as error:
            if raise_on_liftover_fails:
                raise
            logger.warning(f"Dropping mutation: {error}")
            dropped += 1
            continue
        if record is None or record.contig not in order:
            dropped += 1
            continue
        if reference_lookup is not None:
            try:
                validate_reference_allele(record, mutation, context, reference_lookup)
            except ReferenceMismatchError as error:
                if not skip_ref_mismatch:
                    raise
                logger.warning(f"Dropping mutation: {error}")
                dropped += 1
                continue
        records.append(record)
    return sort_records(records, context.target_build), dropped


def _segment_locus(segment: CopyNumberSegment) -> str:
    """Format a copy-number segment's source span in UCSC position syntax."""
    return f"chr{segment.chromosome}:{segment.start}-{segment.end}"


def build_copy_number_record(
    segment: CopyNumberSegment,
    event: CopyNumberEvent,
    profile: CopyNumberProfile,
    context: TrackContext,
    *,
    anchor_base: AnchorBase | None,
    lifted_span: tuple[int, int] | None = None,
) -> VcfRecord:
    """
    Convert one altered copy-number segment into a symbolic-allele VCF record.

    The record follows the VCF convention for symbolic structural alleles: POS is
    the base before the segment, or its first base when it starts the contig,
    REF is the reference base there, ALT is ``<DEL>``, ``<DUP>`` or ``<CNV>``,
    and END is the last base of the segment.

    Args:
        segment: The source segment.
        event: The alteration the segment carries against the profile's baseline.
        profile: The copy-number profile the segment belongs to.
        context: The shared per-run context.
        anchor_base: A callable returning the target reference base at POS, or
            None to write a placeholder ``N``.
        lifted_span: The 1-based first and last positions of the segment, or of
            one part of it, on the target build when it was lifted there, or
            None when the source and target builds match.

    Returns:
        The record, with its contig in the unprefixed internal style.
    """
    start, end = lifted_span or (segment.start, segment.end)
    position = max(start - 1, 1)
    info: dict[str, InfoValue] = {"SVTYPE": str(event), "IMPRECISE": True}
    info["CN"] = whole_copies(segment.total_copies)
    info["ABSOLUTE_CN"] = round(segment.total_copies, COPY_NUMBER_DECIMALS)
    if segment.minor_copies is not None:
        info["MINOR_CN"] = round(segment.minor_copies, COPY_NUMBER_DECIMALS)
    if segment.loss_of_heterozygosity:
        info["LOH"] = True
    info["CN_BASELINE"] = profile.baseline
    info["PLOIDY"] = round(profile.ploidy, COPY_NUMBER_DECIMALS)
    info["CELL_LINE"] = context.cell_line
    info["SAMPLE_ID"] = context.sample_id
    info["SOURCE"] = context.source
    info["ORIGINAL_BUILD"] = context.source_build.grch_name
    if lifted_span is not None:
        info["ORIGINAL_LOCUS"] = _segment_locus(segment)
        info["LIFTED"] = True
    if anchor_base is not None:
        reference_allele, info["ANCHOR"] = anchor_base(segment.chromosome, position), "reference"
    else:
        reference_allele, info["ANCHOR"] = "N", "placeholder"
    return VcfRecord(
        contig=segment.chromosome,
        position=position,
        identifier=None,
        reference_allele=reference_allele,
        alternate_allele=f"<{event}>",
        info=info,
        end=end,
    )


class _Claim(NamedTuple):
    """The target spans a segment keeps, and whether it gave bases to a segment with its call."""

    spans: list[tuple[int, int]]
    ceded: bool


def _claim_target_bases(profile: CopyNumberProfile, lifted: list[LiftedInterval]) -> list[_Claim]:
    """
    Give each target base that segments lift onto to at most one of them.

    A base that one segment lifts onto is its own. A base that several segments
    lift onto goes to the first of them in the profile when they share a whole
    copy number and loss-of-heterozygosity status, and to none of them when they
    disagree, since it then has no single copy number. A part left smaller than
    :func:`~cellme.chain.is_fragment` allows is dropped.

    Args:
        profile: The cell line's copy-number profile.
        lifted: The lift of each segment, in the profile's segment order.

    Returns:
        The claim of each segment, in the profile's segment order: its 1-based
        inclusive target spans, and whether it gave any bases to an earlier
        segment with the same call.
    """
    calls = [
        (whole_copies(segment.total_copies), segment.loss_of_heterozygosity)
        for segment in profile.segments
    ]
    boundaries: dict[str, list[tuple[int, int, int]]] = {}
    for index, (segment, lift) in enumerate(zip(profile.segments, lifted, strict=True)):
        for start, end in lift.spans:
            contig = boundaries.setdefault(segment.chromosome, [])
            contig.extend([(start, 1, index), (end + 1, -1, index)])
    parts: list[list[tuple[int, int]]] = [[] for _ in profile.segments]
    ceded: set[int] = set()
    for events in boundaries.values():
        active: set[int] = set()
        previous = 0
        for position, step, index in sorted(events):
            if active and position > previous and len({calls[i] for i in active}) == 1:
                owner = min(active)
                ceded.update(active - {owner})
                if parts[owner] and parts[owner][-1][1] + 1 == previous:
                    parts[owner][-1] = (parts[owner][-1][0], position - 1)
                else:
                    parts[owner].append((previous, position - 1))
            if step > 0:
                active.add(index)
            else:
                active.discard(index)
            previous = position
    return [
        _Claim([(a, b) for a, b in spans if not is_fragment(b - a + 1, lift.aligned)], i in ceded)
        for i, (spans, lift) in enumerate(zip(parts, lifted, strict=True))
    ]


def build_copy_number_records(
    profile: CopyNumberProfile,
    context: TrackContext,
    *,
    lift_interval: LiftInterval | None,
    anchor_base: AnchorBase | None,
) -> tuple[list[VcfRecord], int]:
    """
    Convert a profile's altered segments, sorted into the target build's contig order.

    Only a segment that departs from the profile's baseline becomes a record: one
    with more or fewer copies, or one at the baseline copy number that has lost
    heterozygosity. A lifted segment becomes one record for each target span it
    keeps. A segment that keeps none is dropped with a warning, unless it gave
    its bases to an earlier segment with the same call, whose record covers them. Liftover of
    copy number never aborts the run, since segments next to centromeres often
    have no counterpart on the other build.

    Args:
        profile: The cell line's copy-number profile.
        context: The shared per-run context.
        lift_interval: The interval lifter, or None when the source and target
            builds match.
        anchor_base: A callable returning the target reference base, or None to
            write a placeholder ``N`` as each record's REF.

    Returns:
        A tuple of the sorted records and the count of altered segments that were
        dropped because they keep no target span or sit on a contig that is not
        part of the target build.
    """
    order = contig_order(context.target_build)
    claimed: list[_Claim] | None = None
    if lift_interval is not None:
        lifted = [lift_interval(s.chromosome, s.start, s.end) for s in profile.segments]
        claimed = _claim_target_bases(profile, lifted)
    records: list[VcfRecord] = []
    dropped = 0
    for index, segment in enumerate(profile.segments):
        event = segment.event(profile.baseline)
        if event is None:
            continue
        if segment.chromosome not in order:
            logger.warning(
                f"Dropping copy-number segment at {_segment_locus(segment)}: "
                f"its contig is not part of {context.target_build.grch_name}."
            )
            dropped += 1
            continue
        spans: list[tuple[int, int] | None] = [None] if claimed is None else [*claimed[index].spans]
        if not spans and claimed is not None and claimed[index].ceded:
            continue
        if not spans:
            logger.warning(
                f"Dropping copy-number segment at {_segment_locus(segment)}: no part of it "
                f"lifts from {context.source_build.grch_name} to "
                f"{context.target_build.grch_name} that is not a fragment or shared with a "
                "segment of another copy number."
            )
            dropped += 1
            continue
        records.extend(
            build_copy_number_record(
                segment, event, profile, context, anchor_base=anchor_base, lifted_span=span
            )
            for span in spans
        )
    return sort_records(records, context.target_build), dropped


def sort_records(records: Iterable[VcfRecord], build: GenomeBuild) -> list[VcfRecord]:
    """
    Sort records into a build's contig order, then by position, REF and ALT.

    Args:
        records: The records to sort, each with its contig in the internal style.
        build: The genome build whose contig order applies.

    Returns:
        The records in VCF order.
    """
    order = contig_order(build)
    return sorted(
        records,
        key=lambda record: (
            order[record.contig],
            record.position,
            record.reference_allele,
            record.alternate_allele,
        ),
    )


_PRIMARY_ASSEMBLY_NAMES: tuple[str, ...] = tuple(
    name for name, _length in contigs_for(GenomeBuild.hg38)
)
"""The 25 primary-assembly contig names in karyotype order (Ensembl style)."""


class ReferenceContigError(ValueError):
    """Raised when a reference FASTA's primary-assembly contigs are missing or misordered."""


def _validate_reference_contigs(fasta: "pysam.FastaFile") -> dict[str, str]:
    """
    Validate that a reference FASTA's first 25 contigs are the primary assembly.

    The first 25 contigs must match the 25 primary-assembly chromosomes
    (1-22, X, Y, MT) in karyotype order, each under a recognized alias.

    Args:
        fasta: An open pysam FASTA file.

    Returns:
        A mapping from internal Ensembl names to the FASTA's contig names.

    Raises:
        ReferenceContigError: When the FASTA has fewer than 25 contigs, or when
            any of the first 25 do not match the expected primary-assembly
            contig in karyotype order.
    """
    fasta_contigs = list(fasta.references)
    n_primary = len(_PRIMARY_ASSEMBLY_NAMES)
    if len(fasta_contigs) < n_primary:
        raise ReferenceContigError(
            f"Reference FASTA has {len(fasta_contigs)} contigs, "
            f"but {n_primary} primary-assembly contigs are required."
        )

    mapping: dict[str, str] = {}
    for i, expected_name in enumerate(_PRIMARY_ASSEMBLY_NAMES):
        actual_name = fasta_contigs[i]
        aliases = _reference_contig_aliases(expected_name)
        if actual_name not in aliases:
            raise ReferenceContigError(
                f"Expected primary-assembly contig {expected_name!r} at position {i} "
                f"(aliases: {', '.join(aliases)}), but found {actual_name!r}."
            )
        mapping[expected_name] = actual_name

    return mapping


def make_reference_contig_map(reference: Path) -> dict[str, str]:
    """
    Map internal Ensembl contig names to matching names in a reference FASTA.

    All 25 primary-assembly contigs must be present and in karyotype order.

    Args:
        reference: Path to an indexed reference FASTA.

    Returns:
        A mapping from internal names (``1``..``22``, ``X``, ``Y``, ``MT``) to
        the contig name the FASTA uses for that chromosome.

    Raises:
        ReferenceContigError: When a primary-assembly contig is missing or
            misordered.
    """
    fasta = pysam.FastaFile(str(reference))
    mapping = _validate_reference_contigs(fasta)
    fasta.close()
    return mapping


_CHECKSUM_SUFFIXES: tuple[str, ...] = (".md5", ".sha256")
"""Sibling checksum file suffixes to look for next to the reference FASTA."""


def _read_sibling_checksum(reference: Path) -> str | None:
    """
    Read a sibling checksum file for the reference FASTA, if one exists.

    Looks for ``<reference>.md5`` and ``<reference>.sha256`` (in that order).
    The first line of the file is read and the first whitespace-delimited token
    is returned as the checksum value (handles both bare-hash and
    ``hash  filename`` formats).

    Args:
        reference: Path to the reference FASTA.

    Returns:
        The checksum string, or None if no sibling checksum file exists.
    """
    for suffix in _CHECKSUM_SUFFIXES:
        checksum_path = reference.parent / (reference.name + suffix)
        if checksum_path.is_file():
            first_line = checksum_path.read_text().splitlines()[0].strip()
            if first_line:
                return first_line.split()[0]
    return None


_ALT_DESCRIPTIONS: dict[CopyNumberEvent, str] = {
    CopyNumberEvent.DEL: "Segment with fewer copies than the cell line's baseline copy number",
    CopyNumberEvent.DUP: "Segment with more copies than the cell line's baseline copy number",
    CopyNumberEvent.CNV: "Segment at the baseline copy number with loss of heterozygosity",
}
"""The symbolic ALT alleles of copy-number records and their header descriptions."""


def _schema_lines(copy_number: CopyNumberProfile | None) -> list[str]:
    """Return a track's ALT and INFO lines, with those of copy-number records when it has them."""
    alleles = _ALT_DESCRIPTIONS if copy_number is not None else {}
    fields = (*INFO_FIELDS, *(COPY_NUMBER_INFO_FIELDS if copy_number is not None else ()))
    return [
        *(f'##ALT=<ID={event},Description="{text}">' for event, text in alleles.items()),
        *(
            f"##INFO=<ID={field.key},Number={field.number},"
            f'Type={field.type},Description="{field.description}">'
            for field in fields
        ),
    ]


def build_header(
    context: TrackContext,
    version: str,
    *,
    contig_style: ContigStyle = ContigStyle.ucsc,
    reference: Path | None = None,
    copy_number: CopyNumberProfile | None = None,
) -> "pysam.VariantHeader":
    """
    Build a VCF header for the target build with the full INFO schema.

    When a reference FASTA is supplied, its sequence dictionary provides the
    ``##contig`` lines, emitted in FASTA order. The first 25 contigs must be
    the primary-assembly chromosomes (1-22, X, Y, MT) in karyotype order,
    matched by alias; a mismatch raises :class:`ReferenceContigError`.

    If a sibling checksum file exists (``<reference>.md5`` or
    ``<reference>.sha256``), a ``##reference_checksum`` header line is emitted.

    Without a reference, cellme's built-in contig tables are used.

    Args:
        context: The shared per-run context.
        version: The cellme version string, written to the ``source`` line.
        contig_style: The naming convention for the ``##contig`` lines. UCSC
            chr-prefixed names are the default; ``ensembl`` writes the unprefixed
            names. This must match the style passed to :func:`write_vcf`, so that
            each record's CHROM names a contig declared in the header. Ignored
            when ``reference`` is supplied, since the FASTA's own contig names
            are used verbatim.
        reference: Path to the target-build reference FASTA. When supplied, its
            ``.fai`` index is read and its contig names and lengths are emitted
            as the ``##contig`` lines, and the ``##reference`` meta-line records
            the FASTA path.
        copy_number: The cell line's copy-number profile, whose identifier,
            ploidy and baseline are recorded as meta-lines next to the ALT and
            INFO lines of copy-number records, or None when the track holds no
            copy-number records.

    Returns:
        A pysam variant header populated with meta, contig, and INFO lines.

    Raises:
        ReferenceContigError: When ``reference`` is supplied but its primary
            contigs are missing or not in karyotype order.
    """
    header = pysam.VariantHeader()
    header.add_line(f"##source=cellme {version}")
    if reference is not None:
        header.add_line(f"##reference={reference.name}")
        checksum = _read_sibling_checksum(reference)
        if checksum is not None:
            header.add_line(f"##reference_checksum={checksum}")
    else:
        header.add_line(f"##reference={context.target_build.grch_name}")
    header.add_line(f"##cellme_cellLine={context.cell_line}")
    header.add_line(f"##cellme_sampleId={context.sample_id}")
    header.add_line(f"##cellme_sourceStudy={context.source}")
    if context.citation is not None:
        header.add_line(f"##cellme_sourceCitation={context.citation}")
    header.add_line(f"##cellme_sourceBuild={context.source_build.grch_name}")
    if copy_number is not None:
        header.add_line(f"##cellme_copyNumberProfile={copy_number.profile_id}")
        header.add_line(f"##cellme_ploidy={copy_number.ploidy:.{COPY_NUMBER_DECIMALS}f}")
        header.add_line(f"##cellme_copyNumberBaseline={copy_number.baseline}")
    if reference is not None:
        fasta = pysam.FastaFile(str(reference))
        _validate_reference_contigs(fasta)
        for name, length in zip(fasta.references, fasta.lengths, strict=True):
            header.add_line(f"##contig=<ID={name},length={length}>")
        fasta.close()
    else:
        for name, length in contigs_for(context.target_build):
            header.add_line(f"##contig=<ID={styled_contig(name, contig_style)},length={length}>")
    for line in _schema_lines(copy_number):
        header.add_line(line)
    return header


def _to_pysam_record(
    header: "pysam.VariantHeader",
    record: VcfRecord,
    contig_style: ContigStyle,
    contig_map: dict[str, str] | None = None,
) -> "pysam.VariantRecord":
    """
    Materialize a VcfRecord as a pysam record bound to a header.

    The record's contig is held internally in Ensembl style and is rendered into
    ``contig_style`` here, so the CHROM written names the same contig the header
    declared under that style. When a ``contig_map`` is supplied (from a
    reference FASTA), it is used instead so the emitted CHROM matches the
    reference's sequence dictionary.

    Args:
        header: The header the record will be written under.
        record: The record to materialize.
        contig_style: The naming convention for the emitted CHROM. It must match
            the style the header was built with. Ignored when ``contig_map`` is
            supplied.
        contig_map: A mapping from internal Ensembl contig names to the names
            used in the reference FASTA, or None to use ``contig_style``.

    Returns:
        A pysam variant record ready to be written.
    """
    if contig_map is not None:
        chrom = contig_map.get(record.contig, styled_contig(record.contig, contig_style))
    else:
        chrom = styled_contig(record.contig, contig_style)
    start = record.position - 1
    stop = start + len(record.reference_allele) if record.end is None else record.end
    return header.new_record(
        contig=chrom,
        start=start,
        stop=stop,
        alleles=(record.reference_allele, record.alternate_allele),
        id=record.identifier,
        info={k: _percent_encode_info_value(v) for k, v in record.info.items()},
    )


def write_vcf(
    records: Iterable[VcfRecord],
    header: "pysam.VariantHeader",
    output: Path | None,
    *,
    contig_style: ContigStyle = ContigStyle.ucsc,
    contig_map: dict[str, str] | None = None,
) -> None:
    """
    Write records to a VCF at a path, or to standard output when no path given.

    When the output path ends in ``.gz`` the VCF is block-gzip (BGZF) compressed
    and a tabix ``.tbi`` index is written alongside it, so the result can be used
    directly as a random-access truth track. A plain path is written uncompressed
    and unindexed, as is standard output.

    Args:
        records: The records to write, already in sorted order.
        header: The header to write them under.
        output: The destination path, or None to write to standard output.
        contig_style: The naming convention for each record's CHROM. It must match
            the style ``header`` was built with; both default to UCSC. Ignored
            when ``contig_map`` is supplied.
        contig_map: A mapping from internal Ensembl contig names to the names
            used in the reference FASTA, or None to use ``contig_style``.
    """
    if output is None:
        _write_records(
            "-", header, records, compressed=False, contig_style=contig_style, contig_map=contig_map
        )
        return
    destination = str(output)
    compressed = destination.endswith(".gz")
    _write_records(
        destination,
        header,
        records,
        compressed=compressed,
        contig_style=contig_style,
        contig_map=contig_map,
    )
    if compressed:
        pysam.tabix_index(destination, preset="vcf", force=True)


def _write_records(
    destination: str,
    header: "pysam.VariantHeader",
    records: Iterable[VcfRecord],
    *,
    compressed: bool,
    contig_style: ContigStyle,
    contig_map: dict[str, str] | None = None,
) -> None:
    """
    Write records to a destination, BGZF-compressed when ``compressed`` is set.

    Args:
        destination: The pysam destination, a path or ``-`` for standard output.
        header: The header to write the records under.
        records: The records to write, already in sorted order.
        compressed: Whether to write a block-gzip compressed VCF.
        contig_style: The naming convention for each record's CHROM, matching the
            header. Ignored when ``contig_map`` is supplied.
        contig_map: A mapping from internal Ensembl contig names to the names
            used in the reference FASTA, or None to use ``contig_style``.
    """
    mode = "wz" if compressed else "w"
    with pysam.VariantFile(destination, mode, header=header) as out:
        for record in records:
            out.write(_to_pysam_record(header, record, contig_style, contig_map=contig_map))


def make_lifter(source: GenomeBuild, target: GenomeBuild) -> LiftPosition | None:
    """
    Create a position lifter between two builds, or None when they match.

    The lifter works in 1-based coordinates and reports the strand of each match,
    so the caller can reverse-complement alleles that map to a minus-strand chain
    block. The returned callable returns None for a coordinate that fails to lift
    or that lifts to a different contig (including an alt contig), so only
    confidently mapped positions carry through; the caller decides how a None is
    handled.

    Args:
        source: The build the source coordinates are on.
        target: The build to lift coordinates onto.

    Returns:
        A lifter callable, or None when ``source`` and ``target`` are equal.
    """
    if source == target:
        return None
    lifter = get_lifter(source.ucsc_name, target.ucsc_name, one_based=True)

    def lift(chromosome: str, position: int) -> LiftedCoordinate | None:
        result = lifter.query(chromosome, position)
        if not result:
            return None
        lifted_chromosome, lifted_position, strand = result[0]
        if lifted_chromosome.removeprefix("chr") != chromosome.removeprefix("chr"):
            return None
        return LiftedCoordinate(position=int(lifted_position), negative_strand=strand == "-")

    return lift


_MITOCHONDRION_REFERENCE_ALIASES: tuple[str, ...] = ("MT", "chrMT", "chrM")
"""FASTA contig names the mitochondrion may be stored under: Ensembl ``MT`` or UCSC ``chrM``."""


def _reference_contig_aliases(chromosome: str) -> tuple[str, ...]:
    """
    Return the FASTA contig names an internal contig may be stored under.

    Internal contigs use Ensembl primary names, so a reference may spell a contig
    bare (``17``) or chr-prefixed (``chr17``); both are tried. The mitochondrion
    is the exception: cellme's internal ``MT`` is written ``MT`` in an Ensembl
    reference but ``chrM`` in a UCSC reference, so both are tried for it. On hg38,
    UCSC ``chrM`` is the rCRS sequence cellme uses; on hg19, UCSC ``chrM`` is the
    older NC_001807 sequence, so validating an hg19 mitochondrial variant against
    a UCSC reference can legitimately surface a mismatch there.

    Args:
        chromosome: An internal primary-assembly contig name in Ensembl style.

    Returns:
        The candidate FASTA contig names to try, in order.
    """
    if chromosome == "MT":
        return _MITOCHONDRION_REFERENCE_ALIASES
    return (chromosome, f"chr{chromosome}")


def make_reference_lookup(reference: Path | None) -> ReferenceLookup | None:
    """
    Open a reference FASTA and return a lookup over 1-based, inclusive spans.

    The FASTA is matched by contig name with and without a ``chr`` prefix, so a
    reference using either naming convention works. The mitochondrion is matched
    under both its Ensembl name ``MT`` and its UCSC name ``chrM``. A contig absent
    from the FASTA, or a span past its end, yields an empty string.

    Args:
        reference: The path to a FASTA for the target build, or None.

    Returns:
        A callable returning the uppercased reference bases over a span, or None
        when no reference was supplied.
    """
    if reference is None:
        return None
    fasta = pysam.FastaFile(str(reference))
    contigs = set(fasta.references)

    def lookup(chromosome: str, start: int, end: int) -> str:
        for name in _reference_contig_aliases(chromosome):
            if name in contigs:
                return fasta.fetch(name, start - 1, end).upper()
        return ""

    return lookup


def make_anchor_base(reference_lookup: ReferenceLookup | None) -> AnchorBase | None:
    """
    Adapt a reference lookup into the anchor base lookup of indels and copy-number records.

    Args:
        reference_lookup: A span lookup from :func:`make_reference_lookup`, or None.

    Returns:
        A callable returning the reference base at a 1-based position, falling
        back to a placeholder ``N`` when the base is unavailable, or None when no
        reference lookup was supplied.
    """
    if reference_lookup is None:
        return None

    def anchor(chromosome: str, position: int) -> str:
        base = reference_lookup(chromosome, position, position)
        return base if base else "N"

    return anchor
