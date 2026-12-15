"""
Juicer (.hic) support.

Juicer files are read with :mod:`hictkpy` (see
:class:`~fanc.compatibility.hictk.HictkHic`). Writing Juicer files from
FAN-C read pairs (:func:`~to_juicer`) uses juicer_tools.
"""
import gzip
import logging
import os
import shutil
import subprocess
import tempfile

import numpy as np
from deprecated import deprecated

from ..config import config
from ..hic import Hic
from ..pairs import ReadPairs
from ..tools.general import RareUpdateProgressBar
from .hictk import HictkHic, is_hictk_file

logger = logging.getLogger(__name__)


def is_juicer(file_name):
    """
    Check if file_name is a Juicer .hic file.

    :param file_name: Path to a .hic file, or FAN-C '@' notation
                      (<file>@<resolution>[@<normalisation>])
    :return: bool
    """
    return is_hictk_file(file_name, kinds=('hic',))


@deprecated(reason="Outdated API - use matrix copying instead! (fanc hic "
                   "--deepcopy on the cmd line or matrix.copy()) in the API")
def convert_juicer_to_hic(juicer_file, genome_file=None, resolution=None, juicer_tools_jar_path=None,
                          norm='NONE', output_file=None, inter_chromosomal=True,
                          chromosomes=None):
    """
    Convert a Juicer .hic file to a FAN-C :class:`~fanc.Hic` object.

    The .hic file is read with hictkpy (see :class:`~JuicerHic`); juicer_tools
    and Java are not needed. The raw contacts are copied, and the
    normalisation ``norm`` (e.g. 'KR', 'VC', 'SCALE') is stored as the bias
    vector of the new object, with regions lacking a normalisation weight
    marked invalid. 'NONE' copies the raw matrix without biases.

    :param juicer_file: Path to the .hic file
    :param genome_file: Unused (the regions are read from the .hic file).
                        Kept for backwards compatibility.
    :param resolution: Resolution in base pairs
    :param juicer_tools_jar_path: Unused, kept for backwards compatibility
    :param norm: Normalisation stored as bias vector
    :param output_file: Path to the output file (default: in memory)
    :param inter_chromosomal: If False, do not copy inter-chromosomal contacts
    :param chromosomes: Only copy these chromosomes, in this order
    :return: :class:`~fanc.Hic`
    """
    with JuicerHic(juicer_file, resolution=resolution, norm=norm) as juicer:
        if chromosomes is None:
            chromosomes = juicer.chromosomes()
        else:
            missing = [c for c in chromosomes if c not in juicer.chromosome_bins]
            if len(missing) > 0:
                raise ValueError("Chromosomes {} not found in {} (available: {})".format(
                    ", ".join(missing), juicer_file, ", ".join(juicer.chromosomes())))

        order = []
        for chromosome in chromosomes:
            start, end = juicer.chromosome_bins[chromosome]
            order.extend(range(start, end))
        ix_converter = {ix: i for i, ix in enumerate(order)}
        order = np.array(order, dtype=np.int64)

        hic = Hic(file_name=output_file, mode='w')
        try:
            hic.add_regions([juicer.regions[int(ix)] for ix in order], preserve_attributes=False)

            logger.info("Copying contacts from {}".format(juicer_file))
            for i in range(len(chromosomes)):
                for j in range(i, len(chromosomes)):
                    if i != j and not inter_chromosomal:
                        continue
                    for edge in juicer.edges((chromosomes[i], chromosomes[j]), lazy=True,
                                             norm=False, check_valid=False):
                        source, sink = ix_converter[edge.source], ix_converter[edge.sink]
                        if sink < source:
                            source, sink = sink, source
                        hic.add_edge_simple(source, sink, weight=edge.weight)
            hic.flush(update_mappability=False)

            hic.region_data('valid', juicer.mappable()[order])
            if juicer.normalisation != 'NONE':
                hic.bias_vector(juicer.bias_vector()[order])
            hic.flush(update_mappability=False)
        except BaseException:
            hic.close()
            raise
    return hic


def to_juicer(pairs, juicer_file, juicer_tools_jar_path=None,
              resolutions=None, fragment_map=False, tmp=False,
              verbose=False, gzip_intermediates=True):
    """
    Convert FAN-C read pairs to a Juicer .hic file with juicer_tools pre.

    The read pairs are written in Juicer's short format
    (``<str1> <chr1> <pos1> <frag1> <str2> <chr2> <pos2> <frag2>``) to a
    temporary file, which is passed to ``juicer_tools pre`` together with a
    chromosome sizes file.

    :param pairs: :class:`~fanc.ReadPairs` or list of :class:`~fanc.ReadPairs`
                  (with identical regions)
    :param juicer_file: Path to the output .hic file
    :param juicer_tools_jar_path: Path to the juicer_tools .jar file. Default:
                                  juicer_tools_jar_path in fanc.conf
    :param resolutions: Resolutions in bp (default: juicer_tools defaults)
    :param fragment_map: If True, also write fragment resolutions using a
                         restriction site file built from the regions
    :param tmp: If True, juicer_tools uses the temporary working directory
                for its own temporary files (``pre -t``)
    :param verbose: Run juicer_tools in verbose mode
    :param gzip_intermediates: Gzip the temporary pairs file
    :return: :class:`~JuicerHic`
    """
    if juicer_tools_jar_path is None:
        juicer_tools_jar_path = config.juicer_tools_jar_path
    if juicer_tools_jar_path is None:
        raise ValueError("You must provide the juicer tools jar path or set it in fanc.conf!")

    # check that juicer tools can be executed
    if not os.path.exists(juicer_tools_jar_path):
        raise ValueError("{} does not exist or is unreadable".format(juicer_tools_jar_path))

    help_command = ['java', '-jar', juicer_tools_jar_path, '-h']
    logger.debug("Testing juicer: {}".format(" ".join(help_command)))
    res = subprocess.call(help_command)
    if res != 0:
        raise RuntimeError("juicer had nonzero exit status ({})! It looks like your .jar "
                           "path is wrong or Java is not installed correctly.".format(res))

    if isinstance(pairs, ReadPairs):
        pairs = [pairs]

    chromosomes = pairs[0].chromosomes()

    workdir = tempfile.mkdtemp()
    try:
        chrom_sizes_file = os.path.join(workdir, 'genome.chrom.sizes')
        logger.info("Writing chromosome sizes")
        with open(chrom_sizes_file, 'w') as f:
            for chromosome, size in pairs[0].chromosome_lengths.items():
                f.write("{}\t{}\n".format(chromosome, size))

        re_file = None
        if fragment_map:
            # restriction site file: positions of the sites (fragment ends) per chromosome
            re_file = os.path.join(workdir, 're_sites.txt')
            logger.info("Making restriction map")
            with open(re_file, 'w') as f:
                for chromosome in chromosomes:
                    re_sites = [str(region.end) for region in pairs[0].regions(chromosome, lazy=True)]
                    f.write("{} {}\n".format(chromosome, " ".join(re_sites)))

        logger.info("Writing pairs")
        chromosome_pairs = []
        for chri, chromosome1 in enumerate(chromosomes):
            for chrj in range(chri, len(chromosomes)):
                chromosome_pairs.append((chromosome1, chromosomes[chrj]))

        reads_file = os.path.join(workdir, 'reads.txt.gz' if gzip_intermediates else 'reads.txt')
        if gzip_intermediates:
            out = gzip.open(reads_file, 'wb', compresslevel=1)
        else:
            out = open(reads_file, 'wb')
        try:
            # Juicer fragment numbers count from the first fragment of each chromosome
            fragment_offsets = [{c: start for c, (start, _) in p.chromosome_bins.items()} for p in pairs]

            def read_fields(read, offsets):
                chromosome = read.fragment.chromosome
                return (1 if read.strand == -1 else 0, chromosome, read.position,
                        read.fragment.ix - offsets[chromosome])

            with RareUpdateProgressBar(max_value=len(chromosome_pairs), prefix='Pairs') as pb:
                for pair_ix, chromosome_pair in enumerate(chromosome_pairs):
                    for p, offsets in zip(pairs, fragment_offsets):
                        for pair in p.pairs(chromosome_pair, lazy=True):
                            left = read_fields(pair.left, offsets)
                            right = read_fields(pair.right, offsets)
                            if left[1] > right[1]:
                                left, right = right, left
                            out.write("{} {} {} {} {} {} {} {}\n".format(*(left + right)).encode('utf-8'))
                    pb.update(pair_ix)
        finally:
            out.close()

        pre_command = ['java', '-jar', juicer_tools_jar_path, 'pre']
        if re_file is not None:
            pre_command += ['-f', re_file]
        if resolutions is not None:
            pre_command += ['-r', ",".join([str(r) for r in resolutions])]
        if tmp:
            pre_command += ['-t', workdir]
        if verbose:
            pre_command.append('-v')
        pre_command += [reads_file, juicer_file, chrom_sizes_file]

        logger.info("Making Juicer file: {}".format(" ".join(pre_command)))
        res = subprocess.call(pre_command)
        if res != 0:
            raise RuntimeError("juicer pre had nonzero exit status ({})!".format(res))
    finally:
        shutil.rmtree(workdir, ignore_errors=True)
    return JuicerHic(juicer_file)


class JuicerHic(HictkHic):
    """
    Read-only access to Juicer .hic files through :mod:`hictkpy`.

    Implements the :class:`~fanc.matrix.RegionMatrixContainer` interface, so
    Juicer files can be used wherever FAN-C expects a Hi-C matrix.

    Choose the resolution and normalisation with the ``resolution`` and
    ``norm`` arguments or the '@' notation, e.g. ``matrix.hic@100kb@VC``.
    Without a resolution, the coarsest resolution in the file is used.
    The default normalisation is KR for .hic files up to version 8, and
    SCALE for later versions. Use 'NONE' for raw counts.

    .. code ::

        hic = JuicerHic("matrix.hic@1mb")
        hic = JuicerHic("matrix.hic", resolution=1000000, norm="VC")
    """
    _kinds = ('hic',)

    def __init__(self, hic_file, resolution=None, mode='r', tmpdir=None, norm=None):
        HictkHic.__init__(self, hic_file, resolution=resolution, mode=mode,
                          tmpdir=tmpdir, norm=norm)

    @property
    def version(self):
        """.hic format version."""
        return int(self._file.attributes()['format-version'])

    def _default_normalisation(self):
        return 'KR' if self.version < 9 else 'SCALE'

    def resolutions(self):
        """
        Resolutions available in this file.

        :return: tuple (list of base pair resolutions, list of fragment
                 resolutions). Fragment resolutions are not supported and
                 always empty.
        """
        import hictkpy
        resolutions = [int(r) for r in hictkpy.MultiResFile(self._path).resolutions()]
        return sorted(resolutions), []

    @property
    def juicer_attributes(self):
        """File attributes (metadata) as reported by hictkpy."""
        return self._file.attributes()
