import json
import os

import tables

import genomic_regions as gr
from .helpers import vector_enrichment_profile
from ..matrix import RegionMatrixTable
import numpy as np
from ..tools.general import RareUpdateProgressBar
from ..config import config
from ..regions import Genome
from future.utils import string_types
try:
    from Bio.SeqUtils import gc_fraction as _gc_fraction

    def _gc(sequence):
        return _gc_fraction(sequence)
except ImportError:  # BioPython < 1.80
    from Bio.SeqUtils import GC as _gc_percent

    def _gc(sequence):
        return _gc_percent(sequence) / 100.
import warnings
import logging

logger = logging.getLogger(__name__)


def calculate_gc_content(sequence):
    """
    GC content of a sequence as a fraction (0-1).

    Ambiguous bases (N) are ignored. Returns NaN for a sequence
    without any unambiguous base, such as an assembly gap.
    """
    if len(sequence) - sequence.upper().count('N') == 0:
        return np.nan
    return _gc(sequence)


def _genome_chromosome(chromosome, genome_chromosomes):
    """
    Name of a matrix chromosome in the genome, allowing for a missing
    or additional "chr" prefix. None if the chromosome is not found.
    """
    if chromosome in genome_chromosomes:
        return chromosome
    if chromosome.startswith('chr') and chromosome[3:] in genome_chromosomes:
        return chromosome[3:]
    if 'chr{}'.format(chromosome) in genome_chromosomes:
        return 'chr{}'.format(chromosome)
    return None


def gc_content_vector(regions, genome, exclude_chromosomes=()):
    """
    GC content of every region in a region-based object.

    :param regions: A region-based object, such as a
                    :class:`~fanc.architecture.compartments.ABCompartmentMatrix`
    :param genome: A :class:`~fanc.regions.Genome` object or a genome string
                   (see :func:`~fanc.regions.Genome.from_string`). Genomes opened
                   from a string are closed again.
    :param exclude_chromosomes: Chromosomes to skip (GC content NaN)
    :return: :class:`~numpy.ndarray` with the GC content of each region (NaN for
             excluded or missing chromosomes and for regions without sequence),
             list of chromosomes not found in the genome
    """
    close_genome = False
    if isinstance(genome, string_types):
        genome = Genome.from_string(genome, mode='r')
        close_genome = True

    try:
        genome_chromosomes = set(genome.chromosomes())
        gc_content = np.full(len(regions.regions), np.nan)
        missing = []
        for chromosome in regions.chromosomes():
            if chromosome in exclude_chromosomes:
                continue
            genome_chromosome = _genome_chromosome(chromosome, genome_chromosomes)
            if genome_chromosome is None:
                missing.append(chromosome)
                continue
            if genome_chromosome != chromosome:
                logger.warning("Chromosome {} not found in genome, but found {} - "
                               "assuming these are the same.".format(chromosome, genome_chromosome))
            sequence = genome[genome_chromosome].sequence
            for region in regions.regions(chromosome, lazy=True):
                gc_content[region.ix] = calculate_gc_content(sequence[region.start - 1:region.end])
    finally:
        if close_genome:
            genome.close()

    return gc_content, missing


# memory used by the intermediate matrices of one block of rows in
# pairwise_correlation_rows (bytes)
CORRELATION_BLOCK_BYTES = 256 * 1024 ** 2


def pairwise_correlation_rows(x, block_rows=None):
    """
    Pearson correlation between all rows of a matrix, where each pair
    of rows only uses the columns in which both rows have a finite value.

    Computed in blocks of rows to bound memory: the full correlation
    matrix is never held at once.

    :param x: 2D array; NaN marks values to ignore
    :param block_rows: number of rows per block. Default: as many as fit
                       into :data:`CORRELATION_BLOCK_BYTES`
    :return: iterator over (first row index, block of correlation rows)
    """
    x = np.asarray(x, dtype=float)
    n = x.shape[0]
    if block_rows is None:
        block_rows = max(1, int(CORRELATION_BLOCK_BYTES // (6 * 8 * max(1, x.shape[0]))))

    present = np.isfinite(x)
    v = present.astype(float)
    x0 = np.where(present, x, 0.)
    x0_squared = x0 * x0

    for start in range(0, n, block_rows):
        rows = slice(start, min(n, start + block_rows))
        with np.errstate(divide='ignore', invalid='ignore'):
            count = v[rows] @ v.T
            sum_x = x0[rows] @ v.T
            sum_y = v[rows] @ x0.T
            cov = x0[rows] @ x0.T - sum_x * sum_y / count
            var_x = x0_squared[rows] @ v.T - sum_x ** 2 / count
            var_y = v[rows] @ x0_squared.T - sum_y ** 2 / count
            corr = cov / np.sqrt(var_x * var_y)
        # rows/pairs with fewer than two shared values or no variance
        corr[(count < 2) | ~(var_x > 0) | ~(var_y > 0)] = np.nan
        yield start, np.clip(corr, -1, 1)


def _compartment_label(value):
    if not np.isfinite(value):
        return ''
    return 'A' if value >= 0 else 'B'


class ABCompartmentMatrix(RegionMatrixTable):
    """
    Class representing O/E correlation matrix used to derive AB compartments.

    You can generate an :class:`~ABCompartmentMatrix` from a Hic object
    using the :func:`~ABCompartmentMatrix.from_hic` class method.

    .. code::

        hic = fanc.load("path/to/file.hic")
        ab = ABCompartmentMatrix.from_hic(hic)

    The :code:`ab` object can then be used to calculate compartmentalisation
    eigenvectors and A/B compartment assignments:

    .. code::

        ev = ab.eigenvector()
        domains = ab.domains()

    For more robust A and B calls, you can use a genome file (FASTA) to
    orient the eigenvector so that regions with higher GC content on average
    get assigned positive EV values:

    .. code::

        ev = ab.eigenvector(genome="path/to/genome.fa")
        domains = ab.domains(genome="path/to/genome.fa")

    Regions without a correlation profile (unmappable regions, excluded
    chromosomes) get NaN eigenvector values and are not assigned to
    a compartment.

    Finally, you can calculate an AB compertment enrichment profile using

    .. code::

        profile, ev_cutoffs = ab.enrichment_profile(hic)

        # or with genome to orient the EV
        profile, ev_cutoffs = ab.enrichment_profile(hic, genome="path/to/genome.fa")

    """

    _classid = 'ABCOMPARTMENTMATRIX'

    def __init__(self, file_name=None, mode='r', tmpdir=None):
        RegionMatrixTable.__init__(self, file_name=file_name, mode=mode, tmpdir=tmpdir,
                                   additional_region_fields={
                                       'name': tables.StringCol(1, pos=0),
                                       'score': tables.Float64Col(pos=1),
                                   })
        if 'per_chromosome' not in self.meta:
            self.meta['per_chromosome'] = True
        if 'oe_per_chromosome' not in self.meta:
            self.meta['oe_per_chromosome'] = True
        if 'has_ev' not in self.meta:
            self.meta['has_ev'] = False
        if 'eigenvector' not in self.meta:
            self.meta['eigenvector'] = 0
        if 'gc' not in self.meta:
            self.meta['gc'] = False

    @classmethod
    def from_hic(cls, hic, file_name=None, tmpdir=None,
                 per_chromosome=True, oe_per_chromosome=None,
                 exclude_chromosomes=None):
        """
        Generate an AB compartment matrix from a Hi-C object.

        Each entry is the Pearson correlation between the O/E profiles
        of two regions. Only mappable regions enter the correlation, and
        each pair of regions only uses the pixels in which both have
        contacts: a pixel without contacts carries almost no information
        where few contacts are expected, and would otherwise dominate the
        correlation of sparse regions. Regions without a correlation
        profile get no entries.

        :param hic: Hi-C object (FAN-C, Juicer, Cooler)
        :param file_name: Path to output file. If not specified, creates file in memory.
        :param tmpdir: Optional. Work in temporary directory until file is closed.
        :param per_chromosome: If ``True`` (default) calculate compartment profile
                               on a per-chromosome basis (recommended). Otherwise calculates
                               profile on the whole matrix - make sure your normalisation
                               is suitable for this (i.e. whole matrix!)
        :param oe_per_chromosome: Use the expected value vector matching each chromosome.
                                  Defaults to the value of ``per_chromosome``.
                                  Do not modify this unless you know what you are doing.
        :param exclude_chromosomes: Exclude these chromosomes from compartment calculations.
        :return: :class:`~fanc.architecture.compartments.ABCompartmentMatrix` object
        """
        if oe_per_chromosome is None:
            oe_per_chromosome = bool(per_chromosome)
        exclude_chromosomes = set() if exclude_chromosomes is None else set(exclude_chromosomes)

        ab_matrix = cls(file_name=file_name, mode='w', tmpdir=tmpdir)
        ab_matrix.add_regions(hic.regions, preserve_attributes=False)
        ab_matrix.meta.per_chromosome = per_chromosome
        ab_matrix.meta.oe_per_chromosome = oe_per_chromosome

        mappable = np.array(hic.mappable(), dtype=bool)
        if per_chromosome:
            chromosomes = [c for c in hic.chromosomes() if c not in exclude_chromosomes]
            with RareUpdateProgressBar(max_value=len(chromosomes), silent=config.hide_progressbars,
                                       prefix="AB") as pb:
                for chr_ix, chromosome in enumerate(chromosomes):
                    logger.debug("Chromosome {}".format(chromosome))
                    m = hic.matrix((chromosome, chromosome), oe=True, oe_per_chromosome=oe_per_chromosome)
                    ab_matrix._add_correlations(m, mappable)
                    pb.update(chr_ix)
        else:
            valid = mappable.copy()
            cb = hic.chromosome_bins
            for chromosome in exclude_chromosomes:
                if chromosome in cb:
                    start, end = cb[chromosome]
                    valid[start:end] = False
            m = hic.matrix(oe=True, oe_per_chromosome=oe_per_chromosome)
            ab_matrix._add_correlations(m, valid)

        ab_matrix.flush()
        ab_matrix.region_data('valid', mappable)

        return ab_matrix

    def _add_correlations(self, m, valid):
        """
        Add the correlations between the rows of a square O/E matrix
        as edges, using only rows and columns of valid regions.
        """
        ix = np.array([r.ix for r in m.row_regions], dtype=int)
        use = valid[ix]
        if use.sum() < 2:
            return
        data = np.array(m.data, dtype=float)[np.ix_(use, use)]
        # pixels without contacts (O/E 0) are ignored
        data[data == 0] = np.nan

        used_ix = ix[use]
        for start, corr in pairwise_correlation_rows(data):
            rows, cols = np.nonzero(np.triu(np.ones(corr.shape, dtype=bool), k=start))
            weights = corr[rows, cols]
            finite = np.isfinite(weights)
            self.add_edges(zip(used_ix[start + rows[finite]].tolist(), used_ix[cols[finite]].tolist(),
                               weights[finite].tolist()), flush=False)

    def _block_eigenvector(self, m, valid, eigenvector, name, ev):
        """
        Write eigenvector ``eigenvector`` (0: largest eigenvalue) of a square
        correlation matrix into ``ev``, using only valid regions that have
        a correlation profile.
        """
        ix = np.array([r.ix for r in m.row_regions], dtype=int)
        data = np.array(m.data, dtype=float)
        diagonal = np.diag(data)
        use = valid[ix] & np.isfinite(diagonal) & (diagonal != 0)

        n = int(use.sum())
        if n <= eigenvector:
            warning_text = 'Cannot extract EV {} from chromosome {}, ' \
                           'because it is too small. ' \
                           'Setting EV values on this chromosome ' \
                           'to NaN.'.format(eigenvector, name)
            warnings.warn(warning_text)
            logger.warning(warning_text)
            return

        sub = data[np.ix_(use, use)]
        sub[~np.isfinite(sub)] = 0
        w, v = np.linalg.eigh(sub)
        order = np.argsort(w)[::-1]
        ev[ix[use]] = v[:, order[eigenvector]]

    def _ev_cache_key(self, per_chromosome, eigenvector, genome, exclude_chromosomes):
        """
        Parameters identifying a stored eigenvector, as a string.
        None if the eigenvector cannot be cached (genome given as object).
        """
        if genome is None:
            genome_key = None
        elif isinstance(genome, string_types):
            genome_key = os.path.abspath(os.path.expanduser(genome))
        else:
            return None
        return json.dumps({'per_chromosome': bool(per_chromosome),
                           'eigenvector': int(eigenvector),
                           'genome': genome_key,
                           'exclude_chromosomes': sorted(exclude_chromosomes)},
                          sort_keys=True)

    def eigenvector(self, sub_region=None, genome=None, eigenvector=0,
                    per_chromosome=None, oe_per_chromosome=None,
                    exclude_chromosomes=None, force=False):
        """
        Calculate the eigenvector (EV) of this AB matrix.

        Regions without a correlation profile (unmappable regions,
        excluded chromosomes, chromosomes with too few regions) get
        NaN values.

        :param sub_region: Optional region string to only output the EV of
                           that region.
        :param genome: A :class:`~fanc.regions.Genome` object or path to a
                       FASTA file. Used to orient EV value signs so that the "A"
                       compartment corresponds to the regions with higher
                       GC content. It is recommended to make use of this,
                       as otherwise the sign of the EV is arbitrary and
                       will not allow for between-sample comparisons.
        :param eigenvector: Index of the eigenvector to calculate. This
                            parameter is 0-based! Eigenvectors are sorted
                            by decreasing eigenvalue. Always try "0" first,
                            and if that EV does not seem to reflect A/B
                            compartments, try increasing that value.
        :param per_chromosome: Calculate the eigenvector on a per-chromosome
                               basis. Defaults to the ``per_chromosome``
                               setting used to build the matrix. If your matrix
                               is whole-genome normalised and you know what
                               you are doing, set this to ``False`` to calculate
                               the EV on the whole matrix.
        :param oe_per_chromosome: Ignored. The O/E transformation happens in
                                  :func:`~ABCompartmentMatrix.from_hic`; the parameter
                                  is kept for backwards compatibility.
        :param exclude_chromosomes: List of chromosome names to exclude from the EV
                                    calculation (their EV values are NaN). Can
                                    sometimes be useful if certain
                                    chromosomes do not produce reasonable compartment
                                    profiles.
        :param force: Force EV recalculation, even if the EV has already been previously
                      calculated with the same parameters and is stored in the object.
        :return: :class:`~numpy.array` of eigenvector values
        """
        if per_chromosome is None:
            per_chromosome = self.meta.per_chromosome

        if exclude_chromosomes is None:
            exclude_chromosomes = set()
        else:
            exclude_chromosomes = set(exclude_chromosomes)

        logger.debug("Excluding chromosomes: {}".format(exclude_chromosomes))

        cache_key = self._ev_cache_key(per_chromosome, eigenvector, genome, exclude_chromosomes)
        if (not force and cache_key is not None and self.meta.has_ev and
                'ev_parameters' in self.meta and self.meta['ev_parameters'] == cache_key):
            logger.info("Returning pre-calculated eigenvector!")
            ev = np.array(list(self.region_data('score')), dtype=float)
        else:
            ev = self._calculate_eigenvector(genome, eigenvector, per_chromosome,
                                             exclude_chromosomes)
            try:
                self.region_data('score', ev)
                self.region_data('name', [_compartment_label(v) for v in ev])
                self.meta.has_ev = True
                self.meta.eigenvector = eigenvector
                self.meta.gc = genome is not None
                self.meta['ev_parameters'] = cache_key if cache_key is not None else ''
            except OSError:
                logger.warning("Cannot save eigenvector to ABCompartmentMatrix since the file "
                               "is opened in read-only mode.")

        if sub_region is None:
            return ev

        regions = list(self.regions(sub_region))
        return ev[regions[0].ix:regions[-1].ix + 1]

    def _calculate_eigenvector(self, genome, eigenvector, per_chromosome, exclude_chromosomes):
        ev = np.full(len(self.regions), np.nan)
        valid = np.array(self.mappable(), dtype=bool)
        cb = self.chromosome_bins
        for chromosome in exclude_chromosomes:
            if chromosome in cb:
                start, end = cb[chromosome]
                valid[start:end] = False

        if per_chromosome:
            for chromosome in self.chromosomes():
                if chromosome in exclude_chromosomes:
                    continue
                m = self.matrix((chromosome, chromosome), mask=False)
                self._block_eigenvector(m, valid, eigenvector, chromosome, ev)
        else:
            m = self.matrix(mask=False)
            self._block_eigenvector(m, valid, eigenvector, 'genome', ev)

        if genome is not None:
            logger.info("Using GC content to orient eigenvector...")
            gc_content, missing = gc_content_vector(self, genome,
                                                    exclude_chromosomes=exclude_chromosomes)
            if len(missing) > 0:
                warning_text = "Several chromosomes could not be found in the provided genome: " \
                               "{chromosomes}. GC eigenvector orientation has not been run for " \
                               "these chromosomes! Please ensure that this is what you intended!" \
                               "".format(chromosomes=", ".join(missing))
                warnings.warn(warning_text)
                logger.warning(warning_text)

            # use gc content to orient AB domain vector per chromosome,
            # considering only regions with an EV value and a sequence
            for chromosome, (start, end) in cb.items():
                ev_sub = ev[start:end]
                gc_sub = gc_content[start:end]
                finite = np.isfinite(ev_sub) & np.isfinite(gc_sub)
                a = finite & (ev_sub >= 0)
                b = finite & (ev_sub < 0)
                if not a.any() or not b.any():
                    continue
                gc_a = np.mean(gc_sub[a])
                gc_b = np.mean(gc_sub[b])

                logger.debug("Chromosome {} GC content A: {}, B: {}".format(
                    chromosome, gc_a, gc_b
                ))

                if gc_a < gc_b:  # AB compartments are reversed!
                    logger.debug("Reversing EV for chromosome {}".format(chromosome))
                    ev[start:end] = -1 * ev_sub

        return ev

    def domains(self, *args, **kwargs):
        """
        Get the AB domain regions of the compartment matrix.

        This returns a :class:`~genomic_regions.RegionWrapper` object, where you can
        iterate over the domains using

        .. code::

            for region in domains.regions:
                print(region.name)  # A or B

        Domains are runs of regions with the same EV sign on the same
        chromosome. Regions with NaN EV values (no correlation profile)
        are not part of any domain.

        :param args: Positional arguments for
                     :func:`~fanc.architecture.compartments.ABCompartmentMatrix.eigenvector`.
                     The first one (``sub_region``) restricts domains to that region.
        :param kwargs: Keyword arguments for
                      :func:`~fanc.architecture.compartments.ABCompartmentMatrix.eigenvector`
        :return: A :class:`~genomic_regions.RegionWrapper` object
        """
        args = list(args)
        sub_region = args.pop(0) if len(args) > 0 else None
        if sub_region is None:
            sub_region = kwargs.pop('sub_region', None)
        else:
            kwargs.pop('sub_region', None)
        region = kwargs.pop('region', None)
        if sub_region is None:
            sub_region = region

        ev = self.eigenvector(None, *args, **kwargs)

        domains = []
        current_domain = None
        current_ev_scores = []
        last_ix = None

        def _close():
            if current_domain is not None:
                current_domain.score = float(np.mean(current_ev_scores))
                domains.append(current_domain)

        for region in self.regions(sub_region):
            value = ev[region.ix]
            label = _compartment_label(value)
            if label == '':
                _close()
                current_domain = None
                continue

            if (current_domain is not None and current_domain.chromosome == region.chromosome and
                    current_domain.name == label and last_ix == region.ix - 1):
                current_domain.end = region.end
                current_ev_scores.append(value)
            else:
                _close()
                current_domain = gr.GenomicRegion(chromosome=region.chromosome,
                                                  start=region.start, end=region.end,
                                                  name=label)
                current_ev_scores = [value]
            last_ix = region.ix
        _close()

        return gr.RegionWrapper(domains)

    def enrichment_profile(self, hic, percentiles=(20.0, 40.0, 60.0, 80.0, 100.0),
                           only_gc=False, symmetric_at=None,
                           exclude_chromosomes=(),
                           intra_chromosomal=True, inter_chromosomal=False,
                           eigenvector=None, collapse_identical_breakpoints=False,
                           *args, **kwargs):
        """
        Generate a compartment enrichment profile for the compartment matrix.

        This returns a :class:`~numpy.ndarray` with the enrichment profile matrix,
        and a list of cutoffs used to bin regions according to the eigenvector (EV)
        values. These cutoffs are determined by the ``percentiles argument``.

        The returned objects can be used to generate a saddle plot, for example using
        :func:`~fanc.plotting.saddle_plot`

        :param hic: A Hi-C matrix
        :param percentiles: The percentiles at which to split the EV, and bin genomic
                            regions accordingly into ranges of EV values.
        :param only_gc: If True, use only the region's GC content, and not the EV,
                        to calculate the enrichment profile.
        :param symmetric_at: If set to a float, splits the genomic regions into two
                             groups with EV below and above this value. Percentiles
                             are then calculated on each group separately, and it is
                             ensured that the ``symmetric_at`` breakpoint is in the
                             centre of the enrichment profile. Note that this doubles
                             the number of bins, and that the number of regions to the
                             left and right of the breakpoint are likely not the same.
        :param exclude_chromosomes: List of chromosome names to exclude from the
                                    profile calculation.
        :param intra_chromosomal: If ``True`` (default), include intra-chromosomal contacts
                                  in the calculation. An integer is a minimum distance
                                  (in base pairs) of intra-chromosomal contacts.
        :param inter_chromosomal: If ``True``, include inter-chromosomal contacts
                                  in the calculation. This is disabled by defaults, due to
                                  the way matrices are typically normalised (per-chromosome)
        :param eigenvector: Optional. A custom eigenvector of the same length as genomic
                            regions in the Hi-C matrix. This will skip the eigenvector
                            calculation and just use the values in this vector instead.
                            In principle, you could even use this to supply a completely
                            different type of data, such as expression values, for the
                            enrichment analysis.
        :param collapse_identical_breakpoints: (experimental) If ``True``, will merge
                                               all breakpoints with the same values
                                               (such as multiple bins with EV=0) into
                                               one. This can make the saddle plot look
                                               cleaner.
        :param args: Positional arguments for
                     :func:`~fanc.architecture.compartments.ABCompartmentMatrix.eigenvector`
        :param kwargs: Keyword arguments for
                     :func:`~fanc.architecture.compartments.ABCompartmentMatrix.eigenvector`
        :return: a :class:`~numpy.ndarray` with the enrichment profile matrix, a list of cutoffs
        """

        if eigenvector is not None:
            ev = np.array(eigenvector, dtype=float)
            if not len(ev) == len(hic.regions):
                raise ValueError("Eigenvector must have same number of "
                                 "entries ({}) as regions in genome ({})!"
                                 .format(len(ev), len(hic.regions)))
        else:
            logger.info("Generating profile...")
            if only_gc:
                genome = kwargs.get('genome', None)
                if genome is None:
                    raise ValueError("genome cannot be 'None' when using GC content "
                                     "for compartment analysis.")
                logger.info("Calculating GC content...")
                ev, missing = gc_content_vector(self, genome, exclude_chromosomes=exclude_chromosomes)
                if len(missing) > 0:
                    warning_text = "Several chromosomes could not be found in the provided genome: " \
                                   "{}. Their regions are not part of the GC enrichment profile." \
                                   "".format(", ".join(missing))
                    warnings.warn(warning_text)
                    logger.warning(warning_text)
            else:
                ev = self.eigenvector(exclude_chromosomes=exclude_chromosomes, *args, **kwargs)

        per_chromosome = kwargs.get('per_chromosome', None)
        if per_chromosome is None:
            per_chromosome = self.meta.per_chromosome

        mappable = self.mappable()
        return vector_enrichment_profile(hic, ev, mappable=mappable,
                                         per_chromosome=per_chromosome,
                                         percentiles=percentiles, symmetric_at=symmetric_at,
                                         exclude_chromosomes=exclude_chromosomes,
                                         intra_chromosomal=intra_chromosomal,
                                         inter_chromosomal=inter_chromosomal,
                                         collapse_identical_breakpoints=collapse_identical_breakpoints)
