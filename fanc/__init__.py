"""

FAN-C
=====

Provides
    1. Classes for working with Hi-C data
    2. Classes for working with tabular data

"""
import logging
import os

# show only warnings for numexpr
logging.getLogger("numexpr").setLevel(logging.WARNING)

from genomic_regions import GenomicRegion
from .architecture.domains import InsulationScore, InsulationScores, DirectionalityIndex, \
    DirectionalityIndexes, Boundaries
from .architecture.compartments import ABCompartmentMatrix
from .architecture.comparisons import FoldChangeMatrix, DifferenceMatrix, DifferenceRegions, \
    FoldChangeRegions, DifferenceScores, FoldChangeScores
from .architecture.aggregate import AggregateMatrix, aggregate_boundaries, aggregate_loops
from .config import config
from .general import FileBased
from .map import *
from .hic import Hic
from .matrix import Edge, RegionMatrix
from .pairs import ReadPairs
from .peaks import RaoPeakInfo, RaoPeakCaller, RaoPeakFilter
from .regions import Genome, Chromosome
from .registry import class_id_dict
from .tools.load import load


def _get_version():
    """
    The FAN-C version, which is defined only in pyproject.toml.

    A source checkout (run from the working copy, or installed in editable
    mode) reads it from its pyproject.toml, so a version bump shows without
    reinstalling. Otherwise it comes from the installed package metadata.
    """
    pyproject = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                             'pyproject.toml')
    try:
        import tomllib  # Python >= 3.11
        with open(pyproject, 'rb') as f:
            project = tomllib.load(f).get('project', {})
        if project.get('name') == 'fanc':
            return project['version']
    except (ImportError, OSError, ValueError, KeyError):
        pass

    from importlib.metadata import version, PackageNotFoundError
    try:
        return version('fanc')
    except PackageNotFoundError:
        return 'unknown'


__version__ = _get_version()

# configure logging
logger = logging.getLogger(__name__)
logger.addHandler(logging.NullHandler())

example_data = dict(
    hic="test/data/test_network/rao2014.chr11_77400000_78600000.hic",
    chip_bigwig="test/data/test_plotting/CTCF_ChIP_FE_chr11_77-80Mb_mouse_embryo_fibroblasts.bigwig",
    chip_bedgraph="test/data/test_plotting/CTCF_ChIP_FE_chr11_77-80Mb_mouse_embryo_fibroblasts.bedgraph.gz",
    chip_peak_bed="test/data/test_plotting/CTCF_ChIP_FE_chr11_77-80Mb_mouse_embryo_fibroblasts.peaks.bed.gz",
    gene_gtf="test/data/test_plotting/genes_mm10_chr11_77-80Mb.gtf.gz",
)
_basepath = os.path.abspath(os.path.dirname(__file__))
example_data = {k: os.path.join(_basepath, v) for k, v in example_data.items()}
