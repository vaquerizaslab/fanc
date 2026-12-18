from genomic_regions import GenomicRegion, RegionBased
from .maxima_callers import MaximaCallerDelta
from .helpers import RegionScoreMatrix
from ..regions import RegionsTable
from ..tools.matrix import apply_sliding_func, trim_stats
from ..tools.files import write_bed, write_bigwig, write_gff
from ..tools.matrix import nangmean
import numpy as np
import tables
import itertools
import warnings
import logging


logger = logging.getLogger(__name__)


class RegionScoreTable(RegionsTable):

    _classid = 'REGIONSCORETABLE'

    def __init__(*args, **kwargs):
        # copy, so the caller's dict is not modified
        additional_fields = dict(kwargs.get('additional_fields', None) or {})
        additional_fields['score'] = tables.Float32Col(pos=0)
        kwargs['additional_fields'] = additional_fields

        RegionsTable.__init__(*args, **kwargs)

    def scores(self):
        """
        Return scores as list.

        :return: list of float
        """
        return list(self.region_data('score'))


class RegionMultiScoreTable(RegionsTable):

    _classid = 'REGIONMULTISCORETABLE'

    def __init__(self, score_fields=None, *args, **kwargs):
        if score_fields is not None:
            # copy, so the caller's dict is not modified
            additional_fields = dict(kwargs.get('additional_fields', None) or {})
            for i, score_field in enumerate(score_fields):
                additional_fields[score_field] = tables.Float32Col(pos=i)
            kwargs['additional_fields'] = additional_fields

        RegionsTable.__init__(self, *args, **kwargs)


class RegionScoreParameterTable(RegionMultiScoreTable):

    _classid = 'REGIONSCOREPARAMETERTABLE'

    def __init__(self, parameter_values=None, parameter_prefix='score_', *args, **kwargs):
        if parameter_values is None:
            RegionMultiScoreTable.__init__(self, None, *args, **kwargs)
            try:
                prefix = self.meta.parameter_prefix
                parameters = self.meta.parameter_values
            except (AttributeError, KeyError):
                # new object without parameters (or a file written without them)
                prefix, parameters = parameter_prefix, []
                if self.file.mode != 'r':
                    self.meta['parameter_values'] = parameters
                    self.meta['parameter_prefix'] = prefix
            self._parameter_prefix = prefix.decode('utf-8') if isinstance(prefix, bytes) else prefix
            self._parameters = list(parameters)
            self._score_fields = self._score_field_converter()
        else:
            self._parameter_prefix = parameter_prefix
            self._parameters = parameter_values
            self._score_fields = self._score_field_converter(parameter_values)
            RegionMultiScoreTable.__init__(self, self._score_fields, *args, **kwargs)
            self.meta['parameter_values'] = parameter_values
            self.meta['parameter_prefix'] = parameter_prefix

    def _score_field_converter(self, parameters=None):
        if parameters is None:
            parameters = self._parameters
        return [self._parameter_prefix + str(v) for v in parameters]

    def scores(self, parameter, scores=None):
        """
        Return scores for a specific parameter size as list.

        :param parameter: Parameter scores were calculated for, such as window size
        :param scores: If provided, set scores for this parameter to the ones in this list.
        :return: list of scores
        """
        score_field = self._score_field_converter([parameter])[0]
        return list(self.region_data(score_field, scores))

    def score_regions(self, parameter, **kwargs):
        """
        Construct a new object with regions that have a ``score`` attribute
        which corresponds to scores calculated with this parameter.
        :param parameter: Use scores calculated with this parameter (e.g. window size)
        :param kwargs: Keyword arguments passed to :class:`~fanc.regions.RegionsTable`
        :return: :class:`~fanc.architecture.domains.RegionScoreTable`
        """
        score_field = self._score_field_converter([parameter])[0]
        regions = []
        for region in self.regions:
            r = GenomicRegion(chromosome=region.chromosome,
                              start=region.start, end=region.end,
                              strand=region.strand, score=getattr(region, score_field))
            regions.append(r)
        scores = RegionScoreTable(**kwargs)
        scores.add_regions(regions)
        return scores

    def score_matrix(self, region=None, parameters=None):
        scores = []
        regions = list(self.regions(region))
        columns = self._score_field_converter(parameters)
        for r in regions:
            row = [getattr(r, name) for name in columns]
            scores.append(row)
        return RegionScoreMatrix(np.array(scores), row_regions=regions, columns=columns)

    def _to_file(self, file_name, parameter, subset=None, _write_function=write_bed):
        score_field = self._score_field_converter([parameter])[0]

        regions = []
        for region in self.regions(subset):
            score = getattr(region, score_field)
            r = GenomicRegion(chromosome=region.chromosome,
                              start=region.start, end=region.end,
                              score=score)
            regions.append(r)
        _write_function(file_name, regions)
        return file_name

    def to_bed(self, file_name, parameter, subset=None):
        """
        Write scores to BED file.

        :param file_name: Path to output file
        :param parameter: Parameter the scores were calculated for, such as window size
        :param subset: A :class:`~genomic_regions.GenomicRegion` or region string specifying a
                       region range to be written to file, e.g. "chr19:1-1mb"
        """
        return self._to_file(file_name, parameter, subset=subset, _write_function=write_bed)

    def to_gff(self, file_name, parameter, subset=None):
        """
        Write scores to GFF file.

        :param file_name: Path to output file
        :param parameter: Parameter the scores were calculated for, such as window size
        :param subset: A :class:`~genomic_regions.GenomicRegion` or region string specifying a
                       region range to be written to file, e.g. "chr19:1-1mb"
        """
        return self._to_file(file_name, parameter, subset=subset, _write_function=write_gff)

    def to_bigwig(self, file_name, parameter, subset=None):
        """
        Write scores to BigWig file.

        :param file_name: Path to output file
        :param parameter: Parameter the scores were calculated for, such as window size
        :param subset: A :class:`~genomic_regions.GenomicRegion` or region string specifying a
                       region range to be written to file, e.g. "chr19:1-1mb"
        """
        return self._to_file(file_name, parameter, subset=subset, _write_function=write_bigwig)


class InsulationScore(RegionScoreTable):

    _classid = 'INSULATIONSCORE'

    def __init__(*args, **kwargs):
        RegionScoreTable.__init__(*args, **kwargs)

    @classmethod
    def from_hic(cls, hic, window_size_in_bp,
                 file_name=None, tmpdir=None,
                 *args, **kwargs):

        insulation_scores = InsulationScores.from_hic(hic, window_size_in_bp, *args, **kwargs)
        try:
            insulation_score_regions = cls(file_name=file_name, mode='w', tmpdir=tmpdir)
            insulation_score_regions.add_regions(hic.regions, preserve_attributes=False)
            insulation_score_regions.region_data('score', insulation_scores.scores(window_size_in_bp))
        finally:
            insulation_scores.close()

        return insulation_score_regions

    def boundaries(self, *args, **kwargs):
        return Boundaries.from_insulation_score(self, *args, **kwargs)


class InsulationScores(RegionScoreParameterTable):

    _classid = 'INSULATIONSCORES'

    def __init__(*args, **kwargs):
        # args: (self, parameter_values, parameter_prefix, ...)
        if len(args) < 3:
            kwargs.setdefault('parameter_prefix', 'insulation_')
        RegionScoreParameterTable.__init__(*args, **kwargs)

    @property
    def window_sizes(self):
        """
        Get a list of window sizes in this object.

        :return: list of window sizes (int)
        """
        return self._parameters

    @classmethod
    def from_hic(cls, hic, window_sizes, window_offset=0,
                 file_name=None, tmpdir=None, impute_missing=False,
                 na_threshold=0.5, normalise=True, normalisation_window=None,
                 trim_mean_proportion=0.0, geometric_mean=False,
                 subtract_mean=False, log=True):
        """
        Calculate insulation scores with multiple window sizes.

        Insulation scores provide a great way to quantify the level of
        interactions the cross each genomic region. It is calculated by summing up
        (normalised) contacts in a square next to the diagonal for each genomic
        region. Therefore, low scores correspond to highly insulated regions with
        few interactions spanning them.

        :param hic: A Hi-C object
        :param window_sizes: A window size or list of window sizes used for the
                             sliding window
        :param window_offset: An offset of the sliding window in bins from the
                              diagonal
        :param file_name: Path to file where insulation scores are saved
        :param tmpdir: Optional. If ``True``, will work with file in temporary
                       directory until it is closed
        :param impute_missing: Will replace missing / masked values in matrix
                               with their expected value prior to insulation
                               score calculation
        :param na_threshold: Fraction of missing values that is tolerated
                             in a sliding window before the score is set to NaN
        :param normalise: Normalise insulation score by dividing by chromosome mean
                          or mean of a sliding window if ``normalisation_window``
                          is set.
        :param normalisation_window: If ``None`` (default), normalisation is performed
                                     by dividing insulation scores by the chromosome mean.
                                     You can set this to a number of bins to perform a more
                                     local normalisation using average values in a window of
                                     that size
        :param trim_mean_proportion: If > 0 will use a trimmed mean for normalisation
                                     trimming this fraction of scores before calculating the
                                     mean. Use this if you expect outliers in insulation
                                     scores
        :param geometric_mean: Use a geometric mean instead of arithmetic. If using
                               log-transformed, and if you intend to subtract scores
                               from different samples for comparison, this is
                               recommended
        :param subtract_mean: For normalisation, subtract mean instead of dividing by it.
                              Intended for matrices that are already log-transformed, and
                              therefore cannot be combined with ``log=True``.
        :param log: Log2-transform insulation scores after calculation. In the default
                    parameters, this makes scores roughly symmetrical around 0.
        :return: :class:`~fanc.architecture.domains.InsulationScores`
        """
        if isinstance(window_sizes, int):
            window_sizes = [window_sizes]
        window_sizes = sorted(window_sizes)

        if normalise and subtract_mean and log:
            raise ValueError("Cannot log2-transform insulation scores after subtracting the "
                             "mean: scores below the mean would become NaN. Mean subtraction "
                             "is intended for log-transformed matrices, use log=False.")
        if window_offset < 0:
            raise ValueError("window_offset must be 0 or larger, got {}".format(window_offset))

        bin_window_sizes = [int(hic.distance_to_bins(w) / 2) for w in window_sizes]
        for window_size, bin_window_size in zip(window_sizes, bin_window_sizes):
            if bin_window_size < 1:
                raise ValueError("Insulation window size {} is too small: it must span at least "
                                 "two bins ({} bp)".format(window_size, 2 * hic.bin_size))

        insulation_scores = cls(parameter_prefix='insulation_',
                                parameter_values=window_sizes,
                                file_name=file_name, mode='w',
                                tmpdir=tmpdir)
        insulation_scores.add_regions(hic.regions, preserve_attributes=False)

        if geometric_mean:
            def avg_stat(a):
                # zero scores have no logarithm; leave them out of the mean
                a = np.asarray(a)
                return nangmean(a[a > 0])
        else:
            avg_stat = np.nanmean

        chromosome_bins = hic.chromosome_bins
        window_offset += 1

        mappable = hic.mappable()

        if impute_missing:
            intra_expected, intra_expected_chromosome, _ = hic.expected_values()
        else:
            intra_expected, intra_expected_chromosome = None, None

        ii_list = [[] for _ in bin_window_sizes]
        chromosomes = hic.chromosomes()
        for chr_ix, chromosome in enumerate(chromosomes):
            logger.info("{} ({}/{})".format(chromosome, chr_ix + 1, len(chromosomes)))
            chromosome_start, chromosome_stop = chromosome_bins[chromosome]
            values_by_chromosome = [[0 for _ in range(chromosome_start, chromosome_stop)] for _ in bin_window_sizes]

            # add each edge weight to every insulation window that contains it
            for edge in hic.edges((chromosome, chromosome), lazy=True):
                i = edge.source - chromosome_start + window_offset
                j = edge.sink - chromosome_start - window_offset

                for w_ix, bin_window_size in enumerate(bin_window_sizes):
                    start = max(i, j - bin_window_size + 1)
                    stop = min(j + 1, i + bin_window_size)
                    for ii_bin in range(start, stop):
                        weight = getattr(edge, hic._default_score_field)
                        values_by_chromosome[w_ix][ii_bin] += weight

            # add imputed values, if requested
            if impute_missing:
                expected = intra_expected_chromosome[chromosome]
                unmappable = [ix for ix in range(chromosome_start, chromosome_stop)
                              if not mappable[ix]]

                for w_ix, bin_window_size in enumerate(bin_window_sizes):
                    # distance between the first row and the last column of a window
                    max_distance = 2 * bin_window_size + 2 * window_offset - 2
                    # pixels already imputed for this window size (both bins unmappable)
                    covered = set()
                    for ix in unmappable:
                        for other in range(max(chromosome_start, ix - max_distance),
                                           min(chromosome_stop, ix + max_distance + 1)):
                            source, sink = (other, ix) if other < ix else (ix, other)
                            if (source, sink) in covered:
                                continue
                            covered.add((source, sink))
                            weight = expected[sink - source]
                            i = source - chromosome_start + window_offset
                            j = sink - chromosome_start - window_offset

                            start = max(i, j - bin_window_size + 1)
                            stop = min(j + 1, i + bin_window_size)
                            for ii_bin in range(start, stop):
                                values_by_chromosome[w_ix][ii_bin] += weight

                for w_ix, bin_window_size in enumerate(bin_window_sizes):
                    for k in range(len(values_by_chromosome[w_ix])):
                        if (k - window_offset < bin_window_size - 1
                                or k + window_offset > len(values_by_chromosome[w_ix]) - bin_window_size):
                            values_by_chromosome[w_ix][k] = np.nan
                        else:
                            values_by_chromosome[w_ix][k] /= bin_window_size ** 2
            # count unmappable bins in every window
            else:
                unmappable_horizontal = [[0 for _ in range(chromosome_start, chromosome_stop)] for _ in bin_window_sizes]
                unmappable_vertical = [[0 for _ in range(chromosome_start, chromosome_stop)] for _ in bin_window_sizes]

                for ix in range(chromosome_start, chromosome_stop):
                    if not mappable[ix]:
                        for w_ix, bin_window_size in enumerate(bin_window_sizes):
                            # horizontal
                            start_bin = ix - chromosome_start + window_offset
                            for ii_bin in range(start_bin, start_bin + bin_window_size):
                                if 0 <= ii_bin < len(unmappable_horizontal[w_ix]):
                                    unmappable_horizontal[w_ix][ii_bin] += 1
                            # vertical
                            start_bin = ix - chromosome_start - window_offset
                            for ii_bin in range(start_bin - bin_window_size + 1, start_bin + 1):
                                if 0 <= ii_bin < len(unmappable_vertical[w_ix]):
                                    unmappable_vertical[w_ix][ii_bin] += 1

                for w_ix, bin_window_size in enumerate(bin_window_sizes):
                    for k in range(len(values_by_chromosome[w_ix])):
                        na_vertical = unmappable_vertical[w_ix][k] * bin_window_size
                        na_horizontal = unmappable_horizontal[w_ix][k] * bin_window_size
                        na_overlap = unmappable_horizontal[w_ix][k] * unmappable_vertical[w_ix][k]
                        na_total = na_vertical + na_horizontal - na_overlap

                        # take into account nan values when adding zeros
                        if ((na_total > (bin_window_size ** 2 * na_threshold))
                                or k - window_offset < bin_window_size - 1
                                or k + window_offset > len(values_by_chromosome[w_ix]) - bin_window_size):
                            values_by_chromosome[w_ix][k] = np.nan
                        else:
                            values_by_chromosome[w_ix][k] /= (bin_window_size ** 2 - na_total)

            for w_ix, bin_window_size in enumerate(bin_window_sizes):
                ii_by_chromosome = values_by_chromosome[w_ix]

                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", category=RuntimeWarning)

                    ii_by_chromosome = np.array(ii_by_chromosome, dtype=float)

                    if normalise:
                        logger.debug("Normalising insulation score")
                        
                        if normalisation_window is not None:
                            logger.debug("Sliding window average")
                            mean_ins = apply_sliding_func(ii_by_chromosome, normalisation_window,
                                                          func=lambda x: trim_stats(x[np.isfinite(x)],
                                                                                    trim_mean_proportion,
                                                                                    stat=avg_stat))
                        else:
                            logger.debug("Whole chromosome mean")
                            mean_ins = trim_stats(ii_by_chromosome[np.isfinite(ii_by_chromosome)],
                                                  trim_mean_proportion, stat=avg_stat)
                        
                        if not subtract_mean:
                            logger.debug("Dividing by mean {}".format(mean_ins))
                            ii_by_chromosome = ii_by_chromosome / mean_ins
                        else:
                            logger.debug("Subtracting mean {}".format(mean_ins))
                            ii_by_chromosome = ii_by_chromosome - mean_ins
                    ii_list[w_ix].append(ii_by_chromosome)
        
        for w_ix, window_size in enumerate(window_sizes):
            ins_matrix = np.array(list(itertools.chain.from_iterable(ii_list[w_ix])))

            if log:
                logger.debug("Log-transforming insulation score")
                ins_matrix = np.log2(ins_matrix)

            insulation_scores.scores(window_size, ins_matrix)

        return insulation_scores


class DirectionalityIndex(RegionScoreTable):

    _classid = 'DIRECTIONALITYINDEX'

    def __init__(*args, **kwargs):
        RegionScoreTable.__init__(*args, **kwargs)

    @classmethod
    def from_hic(cls, hic, window_size=2000000,
                 file_name=None, tmpdir=None, *args, **kwargs):
        directionality_indexes = DirectionalityIndexes.from_hic(hic, window_size, *args, **kwargs)
        try:
            directionality_index_regions = cls(file_name=file_name, mode='w', tmpdir=tmpdir)
            directionality_index_regions.add_regions(hic.regions, preserve_attributes=False)
            directionality_index_regions.region_data('score', directionality_indexes.scores(window_size))
        finally:
            directionality_indexes.close()

        return directionality_index_regions


class DirectionalityIndexes(RegionScoreParameterTable):

    _classid = 'DIRECTIONALITYINDEXES'

    def __init__(*args, **kwargs):
        # args: (self, parameter_values, parameter_prefix, ...)
        if len(args) < 3:
            kwargs.setdefault('parameter_prefix', 'directionality_')
        RegionScoreParameterTable.__init__(*args, **kwargs)

    @property
    def window_sizes(self):
        """
        Get a list of window sizes in this object.

        :return: list of window sizes (int)
        """
        return self._parameters

    @classmethod
    def from_hic(cls, hic, window_sizes, weight_field=None,
                 file_name=None, tmpdir=None, **kwargs):
        """
        Compute the directionality index for multiple window sizes.

        For each bin, contacts with up to w bins upstream (A) and downstream (B)
        are summed, where w is half the window size in bins. Near a chromosome
        end, both sides are shortened to the distance d from that end, so that
        A and B are always summed over windows of equal size. Each sum is
        corrected for unmappable bins in its window (bins i-d..i-1 and
        i+1..i+d). The index is NaN for unmappable bins and where fewer than
        w/2 bins of either window are mappable.

        :param hic: A compatible Hi-C object
        :param window_sizes: A list of window sizes
        :param weight_field: Internal. Key of the weight attribute for an edge in this object.
        :param file_name: Path to output file. If not provided, will work in memory.
        :param tmpdir: Optional. If ``True``, will work in temporary directory until
                       file is closed.
        :param kwargs: Keyword arguments passed on to :class:`~fanc.matrix.RegionMatrixTable.edges`
        :return: :class:`~fanc.architecture.domains.DirectionalityIndexes`
        """
        if isinstance(window_sizes, int):
            window_sizes = [window_sizes]
        window_sizes = list(window_sizes)
        bin_window_sizes = [int(hic.distance_to_bins(w) / 2) for w in window_sizes]
        for window_size, bin_window_size in zip(window_sizes, bin_window_sizes):
            if bin_window_size < 1:
                raise ValueError("Directionality window size {} is too small: it must span at "
                                 "least two bins ({} bp)".format(window_size, 2 * hic.bin_size))

        directionality_indexes = cls(parameter_prefix='directionality_',
                                     parameter_values=list(window_sizes),
                                     file_name=file_name, mode='w',
                                     tmpdir=tmpdir)
        directionality_indexes.add_regions(hic.regions, preserve_attributes=False)

        weight_field = hic._default_score_field if weight_field is None else weight_field

        n_bins = len(hic.regions)

        # distance of each bin to the nearest end of its chromosome, in bins
        boundary_dist = np.zeros(n_bins, dtype=int)
        for chromosome, (start, stop) in hic.chromosome_bins.items():
            ix = np.arange(start, stop)
            boundary_dist[start:stop] = np.minimum(ix - start, stop - 1 - ix)

        left_sums = [np.zeros(n_bins) for _ in window_sizes]
        right_sums = [np.zeros(n_bins) for _ in window_sizes]
        kwargs['inter_chromosomal'] = False
        kwargs['lazy'] = True
        for edge in hic.edges(**kwargs):
            source = edge.source
            sink = edge.sink
            if source == sink:
                continue
            weight = getattr(edge, weight_field)
            distance = sink - source

            for w_ix, bin_window_size in enumerate(bin_window_sizes):
                if distance <= bin_window_size:
                    if distance <= boundary_dist[sink]:
                        left_sums[w_ix][sink] += weight
                    if distance <= boundary_dist[source]:
                        right_sums[w_ix][source] += weight

        mappable = np.asarray(hic.mappable(), dtype=bool)
        # cumulative[k] = number of mappable bins before bin k
        cumulative = np.concatenate([[0], np.cumsum(mappable)])
        ix = np.arange(n_bins)

        for w_ix, (window_size, bin_window_size) in enumerate(zip(window_sizes, bin_window_sizes)):
            d = np.minimum(bin_window_size, boundary_dist)
            lm = cumulative[ix] - cumulative[ix - d]  # bins i-d .. i-1
            rm = cumulative[ix + d + 1] - cumulative[ix + 1]  # bins i+1 .. i+d
            valid = mappable & (lm >= bin_window_size / 2) & (rm >= bin_window_size / 2)

            with np.errstate(divide='ignore', invalid='ignore'):
                # correct for unmappable bins in each window
                a = left_sums[w_ix] * d / lm
                b = right_sums[w_ix] * d / rm
                e = (a + b) / 2
                di = np.sign(b - a) * ((a - e) ** 2 / e + (b - e) ** 2 / e)
            di[(e == 0) | (a == b)] = 0.
            di[~valid] = np.nan

            directionality_indexes.scores(window_size, di)

        return directionality_indexes


class Boundaries(RegionScoreTable):

    _classid = 'BOUNDARIES'

    def __init__(*args, **kwargs):
        RegionScoreTable.__init__(*args, **kwargs)

    @classmethod
    def from_insulation_score(cls, insulation_score, window_size=None,
                              min_score=None,
                              delta_window=3, log=False,
                              sub_bin_precision=False, call_maxima=False,
                              score_field='score',
                              **kwargs):
        """
        Call insulation boundaries based on minima in an insulation vector of this object.

        Boundaries are called separately for each chromosome.

        :param insulation_score: :class:`~fanc.architecture.domains.InsulationScores` or
                                 :class:`~fanc.architecture.domains.InsulationScore` object,
                                 or any other region-based object or iterable of regions
        :param window_size: Window size in base pairs. Only necessary for
                            :class:`~fanc.architecture.domains.InsulationScores` objects
        :param min_score: Minimum difference between minimum and the closest maximum
                          in the insulation vector for a region to be considered a
                          boundary. Boundaries without a score (no maximum on one side)
                          are dropped when this is set.
        :param delta_window: Window size in bins to control smoothing of the delta function
                             used to calculate the derivative of the insulation index.
                             Calculation takes into account d bins upstream and d
                             bins downstream for a total window size of 2*d + 1 bins.
        :param log: Log2-transform insulation index before boundary calls
        :param sub_bin_precision: Call boundaries with sub bin precision, by taking
                                  into account the precise zero transition of the delta vector.
        :param call_maxima: Call maxima instead of minima as boundaries
        :param score_field: Region attribute holding the insulation score (not used
                            for :class:`~fanc.architecture.domains.InsulationScores`)
        :param kwargs: Keyword arguments passed to the new
                       :class:`~fanc.architecture.domains.Boundaries` object
        :return: :class:`~fanc.architecture.domains.Boundaries`
        """
        if isinstance(insulation_score, InsulationScores):
            logger.debug("Found multiple insulation scores, extracting window size {}".format(window_size))
            if window_size is None:
                raise ValueError("Must provide window size!")
            field = insulation_score._score_field_converter([window_size])[0]
            index = list(insulation_score.region_data(field))
            regions = list(insulation_score.regions)
        else:
            if isinstance(insulation_score, RegionBased):
                logger.debug("Found RegionBased object, extracting regions and scores")
                regions = list(insulation_score.regions)
            else:
                logger.debug("Assuming region iterator")
                # materialise first: the iterator may only be consumed once
                regions = list(insulation_score)
            index = [getattr(r, score_field) for r in regions]

        index = np.array(index, dtype=float)
        if log:
            index = np.log2(index)

        # call boundaries per chromosome (runs of consecutive regions)
        chromosome_ranges = []
        for i, region in enumerate(regions):
            if i == 0 or region.chromosome != regions[i - 1].chromosome:
                chromosome_ranges.append([i, i + 1])
            else:
                chromosome_ranges[-1][1] = i + 1

        boundaries = []
        for start, stop in chromosome_ranges:
            peaks = MaximaCallerDelta(index[start:stop], window_size=delta_window,
                                      sub_bin_precision=sub_bin_precision)
            if call_maxima:
                minima, scores = peaks.get_maxima()
            else:
                minima, scores = peaks.get_minima()

            for ix, score in zip(minima, scores):
                if min_score is not None and not score >= min_score:
                    continue
                if sub_bin_precision:
                    region = regions[start + int(ix)]
                    # ix is a position in bin coordinates (bin centres at integers):
                    # move the region by the fractional part of a bin
                    fraction = ix % 1
                    shift = int(round(fraction * (region.end - region.start + 1)))
                    b = GenomicRegion(chromosome=region.chromosome,
                                      start=region.start + shift,
                                      end=region.end + shift,
                                      score=score)
                else:
                    region = regions[start + ix]
                    b = GenomicRegion(chromosome=region.chromosome,
                                      start=region.start,
                                      end=region.end,
                                      score=score)
                boundaries.append(b)

        boundary_regions = cls(**kwargs)
        boundary_regions.add_regions(boundaries)
        logger.info("Found {} boundaries".format(len(boundaries)))
        return boundary_regions
