"""The sources of mutations, and copy number, that cellme can build a truth track from."""

from enum import StrEnum

from cellme.builds import GenomeBuild


class SourceOptionError(ValueError):
    """Raised when a command-line option does not apply to the selected source."""


class SourceUnavailableError(RuntimeError):
    """Raised when a source cannot be reached and the data needed is not cached."""


class Source(StrEnum):
    """
    A somatic mutation source for a cell line truth track.

    The default, ``depmap_24q4``, is the DepMap Public 24Q4 release of
    model-level somatic mutation calls and absolute copy-number segments on
    GRCh38, downloaded once from its figshare mirror and cached locally. The
    ``ccle_2019`` source is the 2019 Cancer Cell Line Encyclopedia study
    ``ccle_broad_2019``, fetched per cell line from the cBioPortal REST API on
    GRCh37. DepMap's newer calls recover longer indels that the 2019 study
    misses, such as the FLT3 internal tandem duplication in MV4-11.
    """

    ccle_2019 = "ccle_2019"
    depmap_24q4 = "depmap_24q4"

    @property
    def genome_build(self) -> GenomeBuild:
        """The genome build the source reports its coordinates against."""
        return {Source.ccle_2019: GenomeBuild.hg19, Source.depmap_24q4: GenomeBuild.hg38}[self]
