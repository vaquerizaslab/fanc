"""
Juicer (.hic) support.

Juicer files are read with :mod:`hictkpy` (see
:class:`~fanc.compatibility.hictk.HictkHic`). Writing Juicer files from
FAN-C read pairs (:func:`~to_juicer`) uses juicer_tools.
"""
import gzip
import io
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
from ..regions import Genome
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
def convert_juicer_to_hic(juicer_file, genome_file, resolution, juicer_tools_jar_path=None,
                          norm='NONE', output_file=None, inter_chromosomal=True,
                          chromosomes=None):
    if juicer_tools_jar_path is None:
        juicer_tools_jar_path = config.juicer_tools_jar_path
    if juicer_tools_jar_path is None:
        raise ValueError("Just must provide the juicer tools jar path or set it in fanc.conf!")

    hic = Hic(file_name=output_file, mode='w')

    # regions
    logger.info("Building genome {}".format(genome_file))
    genome = Genome.from_string(genome_file)
    regions = genome.get_regions(resolution, chromosomes=chromosomes)
    hic.add_regions(regions)
    genome.close()
    regions.close()

    if chromosomes is None:
        chromosomes = hic.chromosomes()
    chromosome_bins = hic.chromosome_bins

    logger.info("Extracting edges from hic file")
    nan_counter = 0
    for i in range(len(chromosomes)):
        chromosome1 = chromosomes[i]
        offset1 = chromosome_bins[chromosome1][0]

        for j in range(i, len(chromosomes)):
            if i != j and not inter_chromosomal:
                continue
            chromosome2 = chromosomes[j]
            offset2 = chromosome_bins[chromosome2][0]

            logger.info("{} -- {}".format(chromosome1, chromosome2))

            juicer_command = ['java', '-jar', juicer_tools_jar_path,
                              'dump', 'observed', norm, juicer_file,
                              chromosome1, chromosome2, 'BP', str(resolution)]

            juicer_process = subprocess.Popen(juicer_command, stdout=subprocess.PIPE)

            for line in juicer_process.stdout:
                fields = line.rstrip().split()

                try:
                    start, end, weight = int(fields[0]), int(fields[1]), float(fields[2])
                except ValueError:
                    continue

                start_ix = int(start / resolution) + offset1
                end_ix = int(end / resolution) + offset2
                if start_ix > end_ix:
                    start_ix, end_ix = end_ix, start_ix

                if not np.isfinite(weight):
                    nan_counter += 1
                    continue

                hic.add_edge([start_ix, end_ix, weight], check_nodes_exist=False)

    hic.flush()

    if nan_counter > 0:
        logger.warning("{} contacts could not be imported, "
                       "because they had non-finite values.".format(nan_counter))

    return hic


def to_juicer(pairs, juicer_file, juicer_tools_jar_path=None,
              resolutions=None, fragment_map=False, tmp=False,
              verbose=False, gzip_intermediates=True):
    tmpdir = None if not tmp else tempfile.mkdtemp()
    try:
        if juicer_tools_jar_path is None:
            juicer_tools_jar_path = config.juicer_tools_jar_path
        if juicer_tools_jar_path is None:
            raise ValueError("Just must provide the juicer tools jar path or set it in fanc.conf!")

        # check that juicer tools can be executed
        if not os.path.exists(juicer_tools_jar_path):
            raise ValueError("{} does not exist or is unreadable".format(juicer_tools_jar_path))

        help_command = ['java', '-jar', juicer_tools_jar_path, '-h']
        logger.debug("Testing juicer: {}".format(" ".join(help_command)))
        res = subprocess.call(help_command)
        if res != 0:
            raise RuntimeError("juicer had nonzero exit status ({})! "
                               "It looks like your .jar path is either wrong ".format(res))

        if isinstance(pairs, ReadPairs):
            pairs = [pairs]

        chromosomes = pairs[0].chromosomes()

        with tempfile.NamedTemporaryFile(suffix='.chrom.sizes', mode='w', delete=False) as chrom_sizes_file:
            logger.info("Writing chromosome sizes")
            for chromosome, size in pairs[0].chromosome_lengths.items():
                chrom_sizes_file.write("{}\t{}\n".format(chromosome, size))
            chrom_sizes_file.flush()

            # make restriction site file
            with tempfile.NamedTemporaryFile(prefix="re_sites_", suffix='.txt', mode='w', dir=tmpdir) as re_file:
                logger.info("Making restriction map")
                for chromosome in chromosomes:
                    re_sites = []
                    for region in pairs[0].regions(chromosome, lazy=True):
                        re_sites.append(str(region.end))
                    re_file.write("{} {}\n".format(chromosome, " ".join(re_sites)))
                re_file.flush()

                logger.info("Writing pairs")
                chromosome_pairs = []
                for chri, chromosome1 in enumerate(chromosomes):
                    for chrj in range(chri, len(chromosomes)):
                        chromosome2 = chromosomes[chrj]
                        chromosome_pairs.append((chromosome1, chromosome2))
                
                suffix = '.txt.gz' if gzip_intermediates else '.txt'
                with tempfile.NamedTemporaryFile(prefix='reads_', suffix=suffix, dir=tmpdir, mode='wb') as f:
                    f.flush()
                    if gzip_intermediates:
                        fgz = gzip.GzipFile(mode='wb', fileobj=f)
                    else:
                        fgz = io.BufferedWriter(f)

                    with RareUpdateProgressBar(max_value=len(chromosome_pairs), prefix='Pairs') as pb:
                        for pair_ix, chromosome_pair in enumerate(chromosome_pairs):
                            for p in pairs:
                                for pair in p.pairs(chromosome_pair, lazy=True):
                                    if pair.left.fragment.chromosome <= pair.right.fragment.chromosome:
                                        fgz.write("{} {} {} {} {} {} {} {}\n".format(
                                            1 if pair.left.strand == -1 else 0,
                                            pair.left.fragment.chromosome,
                                            pair.left.position,
                                            pair.left.fragment.ix,
                                            1 if pair.right.strand == -1 else 0,
                                            pair.right.fragment.chromosome,
                                            pair.right.position,
                                            pair.right.fragment.ix
                                        ).encode('utf-8'))
                                    else:
                                        fgz.write("{} {} {} {} {} {} {} {}\n".format(
                                            1 if pair.right.strand == -1 else 0,
                                            pair.right.fragment.chromosome,
                                            pair.right.position,
                                            pair.right.fragment.ix,
                                            1 if pair.left.strand == -1 else 0,
                                            pair.left.fragment.chromosome,
                                            pair.left.position,
                                            pair.left.fragment.ix
                                        ).encode('utf-8'))
                            pb.update(pair_ix)
                            
                    if gzip_intermediates:
                        fgz.close()
                    f.flush()

                    pre_command = ['java', '-jar', juicer_tools_jar_path, 'pre']
                    if fragment_map:
                        pre_command += ['-f', re_file.name]
                    if resolutions is not None:
                        pre_command += ['-r', ",".join([str(r) for r in resolutions])]
                    if tmp:
                        pre_command += ['-t', tmpdir]
                    if verbose:
                        pre_command.append('-v')
                    pre_command += [f.name, juicer_file, chrom_sizes_file.name]

                    logger.info("Making Juicer file: {}".format(" ".join(pre_command)))
                    res = subprocess.call(pre_command)
                    if res != 0:
                        raise RuntimeError("juicer pre had nonzero exit status ({})!".format(res))
        return JuicerHic(juicer_file)
    finally:
        if tmpdir is not None:
            shutil.rmtree(tmpdir)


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
