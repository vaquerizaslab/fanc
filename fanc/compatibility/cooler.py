"""
Cooler (.cool, .mcool) support.

Cooler files are read with :mod:`hictkpy` (see
:class:`~fanc.compatibility.hictk.HictkHic`); writing Cooler files
(:func:`~to_cooler`) uses the :mod:`cooler` package.
"""
import logging
import os
import tempfile
from functools import cmp_to_key

import numpy as np
import pandas

from ..tools.sambam import natural_cmp
from .hictk import HictkHic, is_hictk_file

logger = logging.getLogger(__name__)


def is_cooler(file_name):
    """
    Check if file_name is a Cooler file.

    :param file_name: Path to a .cool or .mcool file, a Cooler URI
                      (<file>::<group>) or FAN-C '@' notation
                      (<file>@<resolution>)
    :return: bool
    """
    return is_hictk_file(file_name, kinds=('cool', 'mcool'))


def _is_balanced(hic):
    """False for matrices without balancing (normalisation 'NONE' or all biases 1)."""
    normalisation = getattr(hic, 'normalisation', None)
    if isinstance(normalisation, str) and normalisation.upper() == 'NONE':
        return False
    bias = np.asarray(hic.bias_vector(), dtype=float)
    valid = np.array([getattr(r, 'valid', True) for r in hic.regions(lazy=True)], dtype=bool)
    return not (np.all(bias == 1) and np.all(valid))


def _has_fractional_counts(hic, chromosomes):
    for chri in range(len(chromosomes)):
        for chrj in range(chri, len(chromosomes)):
            for edge in hic.edges((chromosomes[chri], chromosomes[chrj]), norm=False,
                                  lazy=True, check_valid=False):
                if not float(edge.weight).is_integer():
                    return True
    return False


def to_cooler(hic, path, balance=True, multires=True,
              resolutions=None, n_zooms=10, threads=1,
              chunksize=100000, max_resolution=5000000,
              natural_order=True, chromosomes=None, count_type=None,
              **kwargs):
    """
    Export Hi-C data as Cooler file. https://github.com/open2c/cooler/

    All raw contacts that have not been filtered are exported, including
    those of regions without a valid balancing weight (unmappable regions).

    Single resolution files:
    The raw (unnormalised) matrix is stored. If ``balance`` is True and the
    input matrix is balanced, its bias vector is stored in the "weight"
    column of the bin table, with NaN for invalid regions (the Cooler
    convention for masked bins). Unbalanced matrices are stored without
    weight column. Cooler always calculates the balanced matrix on-the-fly
    from the raw matrix and the bias vector.

    Multi-resolution files (default):
    The matrix is stored at its own resolution and aggregated to the coarser
    resolutions. If ``balance`` is True, every resolution is balanced with
    :func:`cooler.balance_cooler` (iterative correction).

    :param hic: Hi-C file in any compatible (RegionMatrixContainer) format
    :param path: Output path for cooler file
    :param balance: Include bias vector in cooler output (single res) or perform
                    iterative correction (multi res)
    :param multires: Generate a multi-resolution cooler file
    :param resolutions: Resolutions in bp (int) for multi-resolution cooler output
    :param n_zooms: Number of resolutions (base resolution times powers of 2)
                    if resolutions is not given
    :param threads: Number of processes used to aggregate resolutions
    :param chunksize: Number of pixels processed at a time in cooler
    :param max_resolution: Resolutions must be smaller than this if
                           resolutions is not given
    :param natural_order: Sort chromosomes in natural order (chr1, chr2, ...,
                          chr10) instead of the order in the matrix. Ignored
                          if chromosomes is given.
    :param chromosomes: Only export these chromosomes, in this order
    :param count_type: Data type of the "count" column: 'int' or 'float'.
                       Default: 'int' if all raw counts are integers,
                       otherwise 'float'.
    :param kwargs: Additional arguments passed to :func:`cooler.balance_cooler`
    """
    try:
        import cooler
        import h5py
    except ImportError:
        raise ImportError("Writing Cooler files requires the cooler package. "
                          "Install it with 'pip install cooler'.")

    base_resolution = hic.bin_size

    tmp_files = []
    try:
        if multires:
            if resolutions is None:
                resolutions = [base_resolution * 2 ** i for i in range(n_zooms)
                               if base_resolution * 2 ** i < max_resolution]
            else:
                for r in resolutions:
                    if r % base_resolution != 0:
                        raise ValueError("Resolution {} must be a multiple of "
                                         "base resolution {}!".format(r, base_resolution))
            # the base resolution is always written (and balanced)
            resolutions = sorted(set(int(r) for r in resolutions) | {base_resolution})

            # temporary single resolution file next to the output
            fd, single_path = tempfile.mkstemp(suffix='.cool', prefix='tmp_fanc_',
                                               dir=os.path.dirname(os.path.abspath(path)))
            os.close(fd)
            os.remove(single_path)
            tmp_files.append(single_path)
            multi_path = path
        else:
            single_path = path
            multi_path = None

        natural_key = cmp_to_key(natural_cmp)
        if chromosomes is None:
            chromosomes = hic.chromosomes()
            if natural_order:
                chromosomes = sorted(chromosomes, key=lambda x: natural_key(x.encode('utf-8')))

        if count_type is None:
            count_type = 'float' if _has_fractional_counts(hic, chromosomes) else 'int'
        if count_type not in ('int', 'float'):
            raise ValueError("count_type must be 'int' or 'float', not {}".format(count_type))
        count_dtype = np.float64 if count_type == 'float' else np.int64

        logger.info("Loading genomic regions")
        ix_converter = dict()
        regions = []
        region_order = []
        new_region_index = 0
        for chromosome in chromosomes:
            for region in hic.regions(chromosome, lazy=True):
                regions.append((region.chromosome,
                                region.start - 1,
                                region.end))
                ix_converter[region.ix] = new_region_index
                region_order.append(region.ix)
                new_region_index += 1
        region_df = pandas.DataFrame(regions, columns=['chrom', 'start', 'end'])

        def pixel_iter():
            for chri in range(len(chromosomes)):
                chromosome1 = chromosomes[chri]
                for chrj in range(chri, len(chromosomes)):
                    chromosome2 = chromosomes[chrj]

                    logger.info("{} - {}".format(chromosome1, chromosome2))

                    def chromosome_pixel_iter():
                        # raw contacts of all regions: validity is stored in the weights
                        for edge in hic.edges((chromosome1, chromosome2), norm=False,
                                              lazy=True, check_valid=False):
                            source, sink = ix_converter[edge.source], ix_converter[edge.sink]
                            if sink < source:
                                source, sink = sink, source
                            yield source, sink, edge.weight

                    pixels = np.fromiter(chromosome_pixel_iter(),
                                         dtype=[("bin1_id", np.int64),
                                                ("bin2_id", np.int64),
                                                ("count", np.float64)])
                    pixels = np.sort(pixels, order=("bin1_id", "bin2_id"))
                    if len(pixels) > 0:
                        df = pandas.DataFrame(pixels)
                        df['count'] = df['count'].astype(count_dtype)
                        yield df

        logger.info("Writing cooler")
        cooler.create_cooler(cool_uri=single_path, bins=region_df, pixels=pixel_iter(),
                             dtypes={'count': count_dtype}, ordered=False)

        cool_path, group_path = cooler.util.parse_cooler_uri(single_path)

        if not multires:
            if balance and _is_balanced(hic):
                logger.info("Writing bias vector from FAN-C matrix")
                order = np.array(region_order, dtype=np.int64)
                bias = np.asarray(hic.bias_vector(), dtype=float)[order]
                valid = np.array([getattr(r, 'valid', True) for r in hic.regions(lazy=True)],
                                 dtype=bool)[order]
                # Cooler marks bins without balancing weight with NaN
                bias[~valid | (bias == 0) | ~np.isfinite(bias)] = np.nan

                # Copied this section from
                # https://github.com/mirnylab/cooler/blob/356a89f6a62e2565f42ff13ec103352f20d251be/cooler/cli/balance.py#L195
                with h5py.File(cool_path, 'r+') as h5:
                    grp = h5[group_path]
                    # add the bias column to the file
                    h5opts = dict(compression='gzip', compression_opts=6)
                    grp['bins'].create_dataset("weight", data=bias, **h5opts)
            elif balance:
                logger.info("Matrix is not balanced, not writing a weight column")
            return CoolerHic(single_path)
        else:
            cooler.zoomify_cooler(single_path, multi_path, resolutions, chunksize, nproc=threads)
            if balance:
                logger.info("Balancing zoom resolutions...")
                for resolution in resolutions:
                    uri = multi_path + "::resolutions/" + str(resolution)
                    cool_path, group_path = cooler.util.parse_cooler_uri(uri)
                    cool = cooler.Cooler(uri)
                    bias, stats = cooler.balance_cooler(cool, chunksize=chunksize, **kwargs)
                    with h5py.File(cool_path, 'r+') as h5:
                        grp = h5[group_path]
                        # add the bias column to the file
                        h5opts = dict(compression='gzip', compression_opts=6)
                        grp['bins'].create_dataset("weight", data=bias, **h5opts)
                        grp['bins']['weight'].attrs.update(stats)
            return CoolerHic(multi_path + '::resolutions/{}'.format(base_resolution))
    finally:
        for tmp_file in tmp_files:
            if os.path.exists(tmp_file):
                os.remove(tmp_file)


class CoolerHic(HictkHic):
    """
    Read-only access to Cooler files (.cool, .mcool) through :mod:`hictkpy`.

    Implements the :class:`~fanc.matrix.RegionMatrixContainer` interface, so
    Cooler files can be used wherever FAN-C expects a Hi-C matrix.

    By default, edge weights are normalised with the balancing weights in the
    "weight" column of the bin table, if present. Choose another
    normalisation with the ``norm`` argument or the '@' notation, e.g.
    ``matrix.mcool@100kb@KR``, or 'NONE' for raw counts.

    .. code ::

        hic = CoolerHic("matrix.mcool@1mb")
        hic = CoolerHic("matrix.mcool::/resolutions/1000000")
        hic = CoolerHic("matrix.mcool", resolution=1000000, norm="NONE")
    """
    _kinds = ('cool', 'mcool')

    def __init__(self, file_name, resolution=None, mode='r', tmpdir=None, norm=None):
        HictkHic.__init__(self, file_name, resolution=resolution, mode=mode,
                          tmpdir=tmpdir, norm=norm)

    def _default_normalisation(self):
        # unbalanced Cooler files are common: use raw counts without warning
        return 'weight' if self._file.has_normalization('weight') else 'NONE'
