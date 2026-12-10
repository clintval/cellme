import logging
from inspect import isfunction
from pathlib import Path
from typing import Callable

import pysam
import pytest
from defopt import signature
from pysam import bcftools
from pytest import CaptureFixture
from pytest import MonkeyPatch

from cellme import __version__
from cellme import main
from cellme.cbioportal import Mutation
from cellme.chain import LiftedInterval
from cellme.copy_number import CopyNumberProfile
from cellme.copy_number import CopyNumberSegment
from cellme.depmap import DepMapModel
from cellme.vcf import LiftedCoordinate

SAMPLE_ID = "MOLT4_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE"


def _snv_on_contig_17(reference_allele: str) -> Mutation:
    """Build a single hg19 SNV on contig 17 at position 5, for CLI reference checks."""
    return Mutation(
        gene="TP53",
        entrez_gene_id=7157,
        chromosome="17",
        start_position=5,
        end_position=5,
        reference_allele=reference_allele,
        variant_allele="T",
        protein_change="R306*",
        variant_class="Nonsense_Mutation",
        variant_type="SNP",
        ncbi_build="GRCh37",
        refseq_mrna_id="NM_001126112.2",
        protein_pos_start=306,
        protein_pos_end=306,
    )


def _write_reference(tmp_path: Path) -> Path:
    """Write and index a tiny FASTA with all 25 primary contigs in karyotype order."""
    lines = []
    for i in list(range(1, 23)) + ["X", "Y"]:
        seq = "ACGTACGTACGT" if str(i) == "17" else "ACGT"
        lines.append(f">{i}\n{seq}\n")
    lines.append(">MT\nACGT\n")
    fasta = tmp_path / "ref.fa"
    fasta.write_text("".join(lines))
    pysam.faidx(str(fasta))
    return fasta


def _patch_cbioportal(monkeypatch: MonkeyPatch, mutation: Mutation) -> None:
    """Stub the cBioPortal study cache so the CLI runs offline against one sample and mutation."""

    class _FakeStudyCache:
        def __init__(self, *_args: object, **_kwargs: object) -> None:
            pass

        def sample_ids(self) -> list[str]:
            return [SAMPLE_ID]

        def mutations(self, _sample_id: str) -> list[Mutation]:
            return [mutation]

    monkeypatch.setattr("cellme.tools.truth_track.StudyCache", _FakeStudyCache)


@pytest.fixture(autouse=True)
def cellosaurus_checks(monkeypatch: MonkeyPatch) -> list[str | None]:
    """Keep CLI tests offline by recording Cellosaurus checks instead of running them."""
    checks: list[str | None] = []
    monkeypatch.setattr(
        "cellme.tools.truth_track._check_cellosaurus",
        lambda _records, _context, rrid, _session: checks.append(rrid),
    )
    monkeypatch.setattr("cellme.tools.truth_track._ccle_rrid", lambda *_a: "CVCL_0013")
    return checks


@pytest.mark.parametrize("tool", main._tools)
def test_tools_are_defined(tool: Callable[..., None]) -> None:
    """Test that all command line tools passed to defopt are defined functions."""
    assert isfunction(tool)


@pytest.mark.parametrize("tool", main._tools)
def test_tools_have_valid_docstrings(tool: Callable[..., None]) -> None:
    """Test that all command line tools have a valid defopt docstring."""
    try:
        signature(tool)
    except TypeError:
        raise AssertionError(f"defopt could not parse docstring for {tool.__name__}") from None


def test_cli_version_flag_prints_version_and_exits(
    monkeypatch: MonkeyPatch, capsys: CaptureFixture[str]
) -> None:
    """`cellme --version` should print the package version and exit cleanly."""
    monkeypatch.setattr("sys.argv", ["cellme", "--version"])
    with pytest.raises(SystemExit) as exc_info:
        main.run()
    assert exc_info.value.code == 0
    assert capsys.readouterr().out.strip() == __version__


def test_cli_help_lists_the_validation_flags(
    monkeypatch: MonkeyPatch, capsys: CaptureFixture[str]
) -> None:
    """`cellme --help` should advertise the liftover and reference validation flags."""
    monkeypatch.setattr("sys.argv", ["cellme", "--help"])
    with pytest.raises(SystemExit):
        main.run()
    help_text = capsys.readouterr().out
    assert "--raise-on-liftover-fails" in help_text
    assert "--skip-ref-mismatch" in help_text


def test_cli_help_lists_the_contig_style_flag(
    monkeypatch: MonkeyPatch, capsys: CaptureFixture[str]
) -> None:
    """`cellme --help` should advertise the contig-style opt-out and its choices."""
    monkeypatch.setattr("sys.argv", ["cellme", "--help"])
    with pytest.raises(SystemExit):
        main.run()
    help_text = capsys.readouterr().out
    assert "--contig-style" in help_text
    assert "{ucsc,ensembl}" in help_text


def test_cli_writes_chr_prefixed_contigs_by_default(
    monkeypatch: MonkeyPatch, tmp_path: Path
) -> None:
    """Without --contig-style the emitted CHROM is UCSC chr-prefixed."""
    reference = _write_reference(tmp_path)
    _patch_cbioportal(monkeypatch, _snv_on_contig_17("A"))
    output = tmp_path / "out.vcf"
    monkeypatch.setattr(
        "sys.argv",
        [
            "cellme",
            "MOLT4",
            "--source",
            "ccle_2019",
            "--build",
            "hg19",
            "--reference",
            str(reference),
            "--output",
            str(output),
        ],
    )
    main.run()
    with pysam.VariantFile(str(output)) as vcf:
        assert [record.contig for record in vcf] == ["17"]
        assert "##contig=<ID=17," in str(vcf.header)


def test_cli_ensembl_contig_style_writes_unprefixed_contigs(
    monkeypatch: MonkeyPatch, tmp_path: Path
) -> None:
    """--contig-style ensembl opts back into the unprefixed Ensembl names."""
    reference = _write_reference(tmp_path)
    _patch_cbioportal(monkeypatch, _snv_on_contig_17("A"))
    output = tmp_path / "out.vcf"
    monkeypatch.setattr(
        "sys.argv",
        [
            "cellme",
            "MOLT4",
            "--source",
            "ccle_2019",
            "--build",
            "hg19",
            "--reference",
            str(reference),
            "--output",
            str(output),
            "--contig-style",
            "ensembl",
        ],
    )
    main.run()
    with pysam.VariantFile(str(output)) as vcf:
        assert [record.contig for record in vcf] == ["17"]
        assert "##contig=<ID=17," in str(vcf.header)


def test_cli_aborts_on_reference_mismatch_by_default(
    monkeypatch: MonkeyPatch, capsys: CaptureFixture[str], tmp_path: Path
) -> None:
    """With --reference, a REF that disagrees with the FASTA should abort with a hint."""
    reference = _write_reference(tmp_path)
    _patch_cbioportal(monkeypatch, _snv_on_contig_17("G"))
    output = tmp_path / "out.vcf"
    monkeypatch.setattr(
        "sys.argv",
        [
            "cellme",
            "MOLT4",
            "--source",
            "ccle_2019",
            "--build",
            "hg19",
            "--reference",
            str(reference),
            "--output",
            str(output),
        ],
    )
    with pytest.raises(SystemExit) as exc_info:
        main.run()
    assert exc_info.value.code == 1
    stderr = capsys.readouterr().err
    assert "does not match the reference" in stderr
    assert "--skip-ref-mismatch" in stderr
    assert not output.exists()


def test_cli_skips_reference_mismatch_with_flag(monkeypatch: MonkeyPatch, tmp_path: Path) -> None:
    """With --skip-ref-mismatch the run completes, dropping the mismatched record."""
    reference = _write_reference(tmp_path)
    _patch_cbioportal(monkeypatch, _snv_on_contig_17("G"))
    output = tmp_path / "out.vcf"
    monkeypatch.setattr(
        "sys.argv",
        [
            "cellme",
            "MOLT4",
            "--source",
            "ccle_2019",
            "--build",
            "hg19",
            "--reference",
            str(reference),
            "--output",
            str(output),
            "--skip-ref-mismatch",
        ],
    )
    main.run()
    with pysam.VariantFile(str(output)) as vcf:
        assert list(vcf) == []


def test_cli_writes_records_when_reference_matches(
    monkeypatch: MonkeyPatch, tmp_path: Path
) -> None:
    """A REF matching the FASTA passes validation and is written to the VCF."""
    reference = _write_reference(tmp_path)
    _patch_cbioportal(monkeypatch, _snv_on_contig_17("A"))
    output = tmp_path / "out.vcf"
    monkeypatch.setattr(
        "sys.argv",
        [
            "cellme",
            "MOLT4",
            "--source",
            "ccle_2019",
            "--build",
            "hg19",
            "--reference",
            str(reference),
            "--output",
            str(output),
        ],
    )
    main.run()
    with pysam.VariantFile(str(output)) as vcf:
        assert [record.info["GENE"] for record in vcf] == ["TP53"]


def _patch_depmap(
    monkeypatch: MonkeyPatch, mutation: Mutation, profile: CopyNumberProfile | None = None
) -> None:
    """Stub the DepMap release so the CLI runs offline against one model and its calls."""
    model = DepMapModel("ACH-000045", "MV4-11", "MV411", None, "CVCL_0064", "Myeloid")
    monkeypatch.setattr("cellme.tools.truth_track.fetch_release_file", lambda *_a, **_k: Path())
    monkeypatch.setattr("cellme.tools.truth_track.read_models", lambda _path: [model])
    monkeypatch.setattr("cellme.tools.truth_track.read_mutations", lambda *_a: [mutation])
    monkeypatch.setattr("cellme.tools.truth_track.read_copy_number", lambda **_k: profile)


def test_cli_help_lists_the_source_flag(
    monkeypatch: MonkeyPatch, capsys: CaptureFixture[str]
) -> None:
    """`cellme --help` should advertise the source flag and its choices."""
    monkeypatch.setattr("sys.argv", ["cellme", "--help"])
    with pytest.raises(SystemExit):
        main.run()
    assert "{ccle_2019,depmap_24q4}" in capsys.readouterr().out


def test_cli_depmap_source_writes_native_hg38_records(
    monkeypatch: MonkeyPatch, tmp_path: Path
) -> None:
    """With --source depmap_24q4 the GRCh38 calls are written unlifted with the source anchor."""
    insertion = Mutation(
        gene="FLT3",
        entrez_gene_id=2322,
        chromosome="13",
        start_position=28034117,
        end_position=28034118,
        reference_allele="-",
        variant_allele="GAT",
        protein_change="D600_L601insX",
        variant_class="In_Frame_Ins",
        variant_type="INS",
        ncbi_build="GRCh38",
        refseq_mrna_id=None,
        protein_pos_start=600,
        protein_pos_end=601,
        anchor_base="A",
    )
    _patch_depmap(monkeypatch, insertion)
    output = tmp_path / "out.vcf"
    monkeypatch.setattr(
        "sys.argv", ["cellme", "MV4-11", "--source", "depmap_24q4", "--output", str(output)]
    )
    main.run()
    with pysam.VariantFile(str(output)) as vcf:
        assert "##cellme_sourceStudy=DepMap Public 24Q4" in str(vcf.header)
        (record,) = list(vcf)
    assert (record.contig, record.pos, record.ref, record.alts) == (
        "chr13",
        28034117,
        "A",
        ("AGAT",),
    )
    assert record.info["SAMPLE_ID"] == "ACH-000045"
    assert record.info["ANCHOR"] == "source"
    assert "LIFTED" not in record.info


def test_cli_rejects_study_with_a_depmap_source(
    monkeypatch: MonkeyPatch, capsys: CaptureFixture[str]
) -> None:
    """--study is a cBioPortal option, so pairing it with DepMap should fail fast."""
    monkeypatch.setattr(
        "sys.argv", ["cellme", "MV4-11", "--source", "depmap_24q4", "--study", "other"]
    )
    with pytest.raises(SystemExit) as exc_info:
        main.run()
    assert exc_info.value.code == 1
    assert "--study only applies to --source ccle_2019" in capsys.readouterr().err


def test_cli_reports_a_malformed_release_table_without_a_traceback(
    monkeypatch: MonkeyPatch, tmp_path: Path, capsys: CaptureFixture[str]
) -> None:
    """A cached table with a missing column ends the run with a message, not a traceback."""
    table = tmp_path / "Model.csv"
    table.write_text("ModelID,CellLineName\nACH-000045,MV4-11\n")
    monkeypatch.setattr("cellme.tools.truth_track.fetch_release_file", lambda *_a, **_k: table)
    monkeypatch.setattr("sys.argv", ["cellme", "MV4-11", "--output", str(tmp_path / "out.vcf")])
    with pytest.raises(SystemExit) as exc_info:
        main.run()
    assert exc_info.value.code == 1
    assert "Delete the file to download it again." in capsys.readouterr().err


def test_cli_defaults_to_the_depmap_source(monkeypatch: MonkeyPatch, tmp_path: Path) -> None:
    """Without --source the DepMap release is read rather than cBioPortal."""
    _patch_depmap(monkeypatch, _snv_on_contig_17("A"))
    output = tmp_path / "out.vcf"
    monkeypatch.setattr("sys.argv", ["cellme", "MV4-11", "--output", str(output)])
    main.run()
    with pysam.VariantFile(str(output)) as vcf:
        assert "##cellme_sourceStudy=DepMap Public 24Q4" in str(vcf.header)


@pytest.mark.parametrize("is_terminal", [True, False])
def test_setup_logging_uses_rich_only_on_a_terminal(
    monkeypatch: MonkeyPatch, is_terminal: bool
) -> None:
    """A terminal gets rich records; redirected standard error keeps plain one-line records."""
    from rich.logging import RichHandler

    monkeypatch.setattr("sys.stderr.isatty", lambda: is_terminal)
    main.setup_logging()
    (handler,) = logging.getLogger().handlers
    assert isinstance(handler, RichHandler) is is_terminal
    if not is_terminal:
        assert handler.formatter is not None
        assert handler.formatter._fmt == main._PLAIN_FORMAT


def test_cli_help_uses_the_rich_formatter(
    monkeypatch: MonkeyPatch, capsys: CaptureFixture[str]
) -> None:
    """`cellme --help` is rendered by rich-argparse, which titles its sections."""
    monkeypatch.setattr("sys.argv", ["cellme", "--help"])
    with pytest.raises(SystemExit):
        main.run()
    assert capsys.readouterr().out.startswith("Usage:")


def test_cli_runs_the_cellosaurus_check_with_the_model_rrid(
    monkeypatch: MonkeyPatch, tmp_path: Path, cellosaurus_checks: list[str | None]
) -> None:
    """The DepMap model's RRID is handed to the Cellosaurus check by default."""
    _patch_depmap(monkeypatch, _snv_on_contig_17("A"))
    monkeypatch.setattr("sys.argv", ["cellme", "MV4-11", "--output", str(tmp_path / "out.vcf")])
    main.run()
    assert cellosaurus_checks == ["CVCL_0064"]


def test_cli_skips_the_cellosaurus_check_with_flag(
    monkeypatch: MonkeyPatch, tmp_path: Path, cellosaurus_checks: list[str | None]
) -> None:
    """--skip-cellosaurus-check turns the cross-check off."""
    _patch_depmap(monkeypatch, _snv_on_contig_17("A"))
    output = tmp_path / "out.vcf"
    monkeypatch.setattr(
        "sys.argv", ["cellme", "MV4-11", "--output", str(output), "--skip-cellosaurus-check"]
    )
    main.run()
    assert cellosaurus_checks == []
    assert output.exists()


def _flt3_itd() -> Mutation:
    return Mutation(
        gene="FLT3",
        entrez_gene_id=2322,
        chromosome="13",
        start_position=28034117,
        end_position=28034118,
        reference_allele="-",
        variant_allele="GAT",
        protein_change="D600_L601insX",
        variant_class="In_Frame_Ins",
        variant_type="INS",
        ncbi_build="GRCh38",
        refseq_mrna_id=None,
        protein_pos_start=600,
        protein_pos_end=601,
        anchor_base="A",
    )


_TRISOMY_8 = CopyNumberProfile(
    "PR-mv411",
    2.1,
    (
        CopyNumberSegment("8", 200001, 145000000, 3.0, 1.0, False),
        CopyNumberSegment("13", 18000001, 114000000, 2.0, 1.0, False),
    ),
)


def test_cli_writes_copy_number_alterations_next_to_the_mutations(
    monkeypatch: MonkeyPatch, tmp_path: Path
) -> None:
    """A DepMap source writes each altered segment as a symbolic record in contig order."""
    _patch_depmap(monkeypatch, _flt3_itd(), _TRISOMY_8)
    output = tmp_path / "out.vcf"
    monkeypatch.setattr("sys.argv", ["cellme", "MV4-11", "--output", str(output)])
    main.run()
    with pysam.VariantFile(str(output)) as vcf:
        assert "##cellme_copyNumberBaseline=2" in str(vcf.header)
        gain, insertion = list(vcf)
    assert (gain.contig, gain.pos, gain.stop, gain.alts) == ("chr8", 200000, 145000000, ("<DUP>",))
    assert (gain.info["CN"], gain.info["CN_BASELINE"]) == (3, 2)
    assert insertion.info["GENE"] == "FLT3"


def test_cli_lifts_copy_number_to_hg19_and_never_aborts_on_a_segment(
    monkeypatch: MonkeyPatch, tmp_path: Path
) -> None:
    """Strict liftover aborts on a mutation alone; a segment that does not lift is dropped."""
    _patch_depmap(monkeypatch, _flt3_itd(), _TRISOMY_8)
    monkeypatch.setattr(
        "cellme.tools.truth_track.make_lifter",
        lambda *_a: lambda _contig, position: LiftedCoordinate(position - 100, False),
    )
    monkeypatch.setattr(
        "cellme.tools.truth_track.make_interval_lifter",
        lambda *_a: (
            lambda contig, start, end: LiftedInterval(
                [(start - 100, end - 100)] if contig == "8" else [], end - start + 1
            )
        ),
    )
    output = tmp_path / "out.vcf"
    monkeypatch.setattr(
        "sys.argv",
        [
            "cellme",
            "MV4-11",
            "--build",
            "hg19",
            "--raise-on-liftover-fails",
            "--output",
            str(output),
        ],
    )
    main.run()
    with pysam.VariantFile(str(output)) as vcf:
        gain, insertion = list(vcf)
    assert (gain.contig, gain.pos, gain.stop) == ("chr8", 199900, 144999900)
    assert gain.info["ORIGINAL_LOCUS"] == "chr8:200001-145000000"
    assert gain.info["LIFTED"] is True
    assert insertion.info["GENE"] == "FLT3"


def test_cli_track_filters_down_to_the_mutations_with_bcftools(
    monkeypatch: MonkeyPatch, tmp_path: Path
) -> None:
    """The README's bcftools filter keeps the mutations and drops every copy-number record."""
    _patch_depmap(monkeypatch, _flt3_itd(), _TRISOMY_8)
    output = tmp_path / "out.vcf.gz"
    monkeypatch.setattr("sys.argv", ["cellme", "MV4-11", "--output", str(output)])
    main.run()
    kept = str(bcftools.view("-H", "-i", 'INFO/SVTYPE="."', str(output)))
    assert [line.split("\t")[2] for line in kept.splitlines()] == ["FLT3:D600_L601insX"]
