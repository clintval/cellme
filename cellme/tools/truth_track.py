"""The cellme command: resolve a cell line and write its truth-track VCF."""

import logging
from pathlib import Path

import requests

from cellme import __version__
from cellme.builds import ContigStyle
from cellme.builds import GenomeBuild
from cellme.cbioportal import DEFAULT_STUDY
from cellme.cbioportal import Mutation
from cellme.cbioportal import StudyCache
from cellme.cbioportal import cell_line_name
from cellme.cbioportal import resolve_sample
from cellme.cellosaurus import CellosaurusClient
from cellme.cellosaurus import CellosaurusUnavailableError
from cellme.cellosaurus import check_known_variants
from cellme.chain import make_interval_lifter
from cellme.copy_number import CopyNumberProfile
from cellme.depmap import DEPMAP_24Q4
from cellme.depmap import DepMapModel
from cellme.depmap import DepMapRelease
from cellme.depmap import fetch_release_file
from cellme.depmap import read_copy_number
from cellme.depmap import read_models
from cellme.depmap import read_mutations
from cellme.depmap import resolve_model
from cellme.sources import Source
from cellme.sources import SourceOptionError
from cellme.sources import SourceUnavailableError
from cellme.vcf import TrackContext
from cellme.vcf import VcfRecord
from cellme.vcf import build_copy_number_records
from cellme.vcf import build_header
from cellme.vcf import build_records
from cellme.vcf import make_anchor_base
from cellme.vcf import make_lifter
from cellme.vcf import make_reference_contig_map
from cellme.vcf import make_reference_lookup
from cellme.vcf import sort_records
from cellme.vcf import write_vcf

logger = logging.getLogger("cellme")

_DEPMAP_RELEASES: dict[Source, DepMapRelease] = {Source.depmap_24q4: DEPMAP_24Q4}
"""The DepMap release behind each DepMap source."""


def _load_cbioportal(
    query: str, study: str, build: GenomeBuild, session: requests.Session
) -> tuple[TrackContext, list[Mutation], str | None]:
    """Resolve a query to a CCLE sample on cBioPortal and read its mutations through the cache."""
    cache = StudyCache(study, session=session)
    sample_id = resolve_sample(query, cache.sample_ids())
    logger.info(f"Resolved {query!r} to CCLE sample {sample_id!r}")
    mutations = cache.mutations(sample_id)
    context = TrackContext(
        cell_line=cell_line_name(sample_id),
        sample_id=sample_id,
        source=f"cBioPortal CCLE {study}",
        source_build=Source.ccle_2019.genome_build,
        target_build=build,
    )
    return context, mutations, _ccle_rrid(sample_id, session)


def _ccle_rrid(sample_id: str, session: requests.Session) -> str | None:
    """Look up a CCLE sample's Cellosaurus accession in the small DepMap model table."""
    try:
        path = fetch_release_file(DEPMAP_24Q4, DEPMAP_24Q4.models, session=session)
    except (SourceUnavailableError, ValueError) as error:
        logger.info(f"Cannot map {sample_id!r} to Cellosaurus through DepMap: {error}")
        return None
    return next((model.rrid for model in read_models(path) if model.ccle_name == sample_id), None)


def _load_copy_number(
    release: DepMapRelease, model: DepMapModel, session: requests.Session
) -> CopyNumberProfile | None:
    """Read a DepMap model's copy-number profile from the cached release, when it has one."""
    files = release.copy_number
    if files is None:
        logger.warning(
            f"{release.label} has no copy-number files pinned; writing no copy-number records"
        )
        return None
    profile = read_copy_number(
        profiles=fetch_release_file(release, files.profiles, session=session),
        defaults=fetch_release_file(release, files.default_profiles, session=session),
        segments=fetch_release_file(release, files.segments, session=session),
        signatures=fetch_release_file(release, files.signatures, session=session),
        model=model,
    )
    if profile is None:
        logger.warning(
            f"{release.label} has no absolute copy number for {model.cell_line_name!r}; "
            "writing no copy-number records"
        )
        return None
    logger.info(
        f"Read {len(profile.segments)} copy-number segments from profile "
        f"{profile.profile_id!r} at ploidy {profile.ploidy:.2f}"
    )
    return profile


def _load_depmap(
    query: str, source: Source, build: GenomeBuild, session: requests.Session
) -> tuple[TrackContext, list[Mutation], str | None, CopyNumberProfile | None]:
    """Resolve a query to a DepMap model and read its calls from the cached release."""
    release = _DEPMAP_RELEASES[source]
    models = read_models(fetch_release_file(release, release.models, session=session))
    model = resolve_model(query, models)
    logger.info(f"Resolved {query!r} to DepMap model {model.model_id!r} ({model.cell_line_name!r})")
    table = fetch_release_file(release, release.mutations, session=session)
    mutations = read_mutations(table, model)
    context = TrackContext(
        cell_line=model.cell_line_name,
        sample_id=model.model_id,
        source=release.label,
        source_build=source.genome_build,
        target_build=build,
        citation=release.citation,
    )
    return context, mutations, model.rrid, _load_copy_number(release, model, session)


def _check_cellosaurus(
    records: list[VcfRecord], context: TrackContext, rrid: str | None, session: requests.Session
) -> None:
    """Warn about curated Cellosaurus variants the track lacks, never failing the run."""
    try:
        client = CellosaurusClient(session=session)
        rrid = rrid or client.find_rrid(context.cell_line)
        if rrid is None:
            logger.info(
                f"Skipping the Cellosaurus check: no single entry for {context.cell_line!r}"
            )
            return
        entry = client.entry(rrid)
    except (requests.RequestException, CellosaurusUnavailableError, KeyError, ValueError) as error:
        logger.warning(f"Skipping the Cellosaurus check: {error}")
        return
    check_known_variants(entry, records, cell_line=context.cell_line, source=context.source)


def truth_track(
    query: str,
    *,
    source: Source = Source.depmap_24q4,
    build: GenomeBuild = GenomeBuild.hg38,
    contig_style: ContigStyle = ContigStyle.ucsc,
    reference: Path | None = None,
    output: Path | None = None,
    study: str | None = None,
    raise_on_liftover_fails: bool = False,
    skip_ref_mismatch: bool = False,
    skip_cellosaurus_check: bool = False,
) -> None:
    """
    Write a truth-track VCF of a human cell line's known mutations and copy number.

    The query is resolved to a cell line in the chosen mutation source, its
    somatic mutations are read, and each is written as a VCF record on the
    requested genome build. With the default ``depmap_24q4`` source the mutations
    come from the DepMap Public 24Q4 release on hg38 (GRCh38), whose release files
    (about 375 MB) are downloaded on first use and cached under
    ``$XDG_CACHE_HOME/cellme/depmap`` (``~/.cache/cellme/depmap`` by default).
    With ``ccle_2019`` they come from the Cancer Cell Line Encyclopedia study
    ``ccle_broad_2019`` on cBioPortal, on hg19 (GRCh37). DepMap's newer calls
    recover longer indels, such as FLT3 internal tandem duplications, that the
    2019 study misses.

    Every source is cached under ``$XDG_CACHE_HOME/cellme``, so a cell line that
    was built once can be rebuilt offline. The cBioPortal cache is cleared
    whenever cBioPortal reports that the study was re-imported.

    The ``depmap_24q4`` source also writes the cell line's copy-number
    alterations, from DepMap's absolute copy-number segments, as symbolic-allele
    records in the same VCF. Gains and losses are called against the cell line's
    own baseline, its ploidy rounded to a whole copy, so a segment at three
    copies is a loss in a tetraploid line. A segment with fewer copies than the
    baseline is written as ``<DEL>``, one with more as ``<DUP>``, and one at the
    baseline that has lost heterozygosity as ``<CNV>``. A segment at the baseline
    that keeps both parental haplotypes is not written. Each record carries its
    whole copy number in ``CN``, its absolute copy number in ``ABSOLUTE_CN``, the
    minor haplotype's copies in ``MINOR_CN``, and the ``LOH`` flag. DepMap
    publishes copy number for the autosomes alone, so a track has no copy-number
    records on chromosomes X and Y. When a segment is lifted to another build, it
    follows the chain alignment between the builds, and each part of it that
    aligns in order becomes its own record. To keep the mutations alone, filter
    the track with ``bcftools view -i 'INFO/SVTYPE="."'``. The ``ccle_2019``
    source has no copy-number segments.

    After the records are built they are compared with the variants Cellosaurus
    curates from the literature for the cell line. A warning is logged for every
    curated mutation without a matching call, such as an internal tandem
    duplication the source missed, and when Cellosaurus flags the line as
    misidentified or contaminated. The check only warns and is skipped when
    Cellosaurus cannot be reached and the entry is not cached; pass
    ``--skip-cellosaurus-check`` to turn it off.

    When the target build differs from the source build every coordinate is
    lifted with a UCSC chain file, reverse-complementing the alleles of any
    variant that maps to a minus-strand chain block. When the output path ends in
    ``.gz`` the VCF is BGZF compressed and a tabix ``.tbi`` index is written
    alongside it.

    The contig header lines and every record's CHROM use UCSC chr-prefixed names
    by default (chr1 through chr22, chrX, chrY, and chrM for the mitochondrion),
    matching the ``hg38`` / ``hg19`` build keys and their UCSC references. Pass
    ``--contig-style ensembl`` for the unprefixed Ensembl names (1 through 22, X,
    Y, and MT) instead.

    Liftover failures are lenient by default: a mutation or copy-number segment
    that cannot be lifted to the target build is dropped with a warning, so the
    truth track still builds from the records that do lift. Pass
    ``--raise-on-liftover-fails`` to abort the run on the first mutation that
    fails to lift instead. Copy-number segments that fail to lift are always
    dropped with a warning, since segments next to centromeres often have no
    counterpart on the other build. Reference
    validation is strict by default: when ``reference`` is supplied, every emitted
    record's REF allele is checked against the reference sequence and a mismatch
    aborts the run, since a mismatch signals a miscalled record. Pass
    ``--skip-ref-mismatch`` to drop such records with a warning instead.

    Args:
        query: Cell line identifier, e.g. MOLT-4, MOLT4, or a full CCLE sample id.
            The DepMap sources also accept a DepMap model id (ACH-000045) or a
            Cellosaurus RRID (CVCL_0064).
        source: Mutation source: depmap_24q4 for the DepMap Public 24Q4 release
            (the default), or ccle_2019 for the 2019 CCLE study on cBioPortal.
        build: Target genome build for the emitted VCF: hg38 or hg19 (the aliases
            GRCh38 and GRCh37 are also accepted).
        contig_style: Naming convention for the emitted contig header lines and
            CHROM column: ucsc for chr-prefixed names (the default) or ensembl for
            the unprefixed names.
        reference: Reference FASTA for the target build. It is used to place
            spec-compliant anchor bases on insertions, deletions and copy-number
            records and, when supplied, to validate that each mutation's REF
            allele matches the reference. Without it, indel anchors come from the
            source when it reports them on the target build and are marked
            ANCHOR=source, and otherwise use a placeholder N marked
            ANCHOR=placeholder, as every copy-number record does; no REF
            validation is performed.
        output: Output VCF path. Writes to standard output when omitted.
        study: cBioPortal study identifier to query in place of ccle_broad_2019.
            Only valid with the ccle_2019 source.
        raise_on_liftover_fails: Abort the run on a mutation that cannot be
            lifted to the target build instead of dropping it with a warning.
        skip_ref_mismatch: Drop and warn on a record whose REF allele does not
            match the reference instead of aborting the run. Has no effect unless
            ``reference`` is supplied.
        skip_cellosaurus_check: Do not compare the records with the variants
            Cellosaurus curates for the cell line.
    """
    if study is not None and source is not Source.ccle_2019:
        raise SourceOptionError(f"--study only applies to --source {Source.ccle_2019}.")
    with requests.Session() as session:
        session.headers["User-Agent"] = f"cellme/{__version__}"
        profile: CopyNumberProfile | None = None
        if source is Source.ccle_2019:
            context, mutations, rrid = _load_cbioportal(
                query, study or DEFAULT_STUDY, build, session
            )
        else:
            context, mutations, rrid, profile = _load_depmap(query, source, build, session)
    logger.info(f"Fetched {len(mutations)} mutations for {context.sample_id!r}")

    lift_position = make_lifter(context.source_build, build)
    reference_lookup = make_reference_lookup(reference)
    anchor_base = make_anchor_base(reference_lookup)
    records, dropped = build_records(
        mutations,
        context,
        lift_position=lift_position,
        anchor_base=anchor_base,
        reference_lookup=reference_lookup,
        raise_on_liftover_fails=raise_on_liftover_fails,
        skip_ref_mismatch=skip_ref_mismatch,
    )
    if dropped:
        logger.warning(
            f"Dropped {dropped} of {len(mutations)} mutations while building {str(build)!r}"
        )
    if not skip_cellosaurus_check:
        with requests.Session() as session:
            session.headers["User-Agent"] = f"cellme/{__version__}"
            _check_cellosaurus(records, context, rrid, session)
    if profile is not None:
        segments, unplaced = build_copy_number_records(
            profile,
            context,
            lift_interval=make_interval_lifter(context.source_build, build),
            anchor_base=anchor_base,
        )
        if unplaced:
            logger.warning(
                f"Dropped {unplaced} of {len(profile.alterations())} altered copy-number "
                f"segments while building {str(build)!r}"
            )
        logger.info(
            f"Built {len(segments)} copy-number records against a baseline of "
            f"{profile.baseline} copies"
        )
        records = sort_records([*records, *segments], build)
    contig_map = make_reference_contig_map(reference) if reference is not None else None
    header = build_header(
        context, __version__, contig_style=contig_style, reference=reference, copy_number=profile
    )
    write_vcf(records, header, output, contig_style=contig_style, contig_map=contig_map)
    logger.info(f"Wrote {len(records)} records for {context.cell_line!r} on {str(build)!r}")
