from __future__ import division

import math
import tables
import logging
import operator
from collections import defaultdict
from genomic_regions import GenomicRegion, as_region
from future.utils import string_types

from ..tools.general import RareUpdateProgressBar
from ..regions import RegionsTable
from ..matrix import RegionMatrixTable, RegionMatrix, RegionPairsContainer, _is_index
from .domains import RegionScoreParameterTable

import numpy as np
from sklearn.decomposition import PCA

logger = logging.getLogger(__name__)


def _check_regions_identical(matrices):
    """
    Raise a :class:`ValueError` if the matrices do not have identical regions.
    """
    if not RegionPairsContainer.regions_identical(list(matrices)):
        raise ValueError("Matrices do not have identical regions (chromosomes, "
                         "bin sizes or region coordinates differ). They must be "
                         "binned identically to be compared!")


def _invalid_region_indices(matrices):
    """
    Indices of regions that are unmappable (``valid`` is False) in any matrix.
    """
    invalid = set()
    for matrix in matrices:
        for region in matrix.regions(lazy=True):
            if not getattr(region, 'valid', True):
                invalid.add(region.ix)
    return invalid


def _fold_change(value1, value2):
    """
    Fold change value1 / value2 with float semantics: x/0 is +/-inf, 0/0 is NaN.
    """
    value1, value2 = float(value1), float(value2)
    if value2 == 0:
        if value1 == 0 or value1 != value1:
            return np.nan
        return np.inf if value1 > 0 else -np.inf
    return value1 / value2


def _log2(value):
    """
    log2 with float semantics: log2(0) is -inf, log2 of a negative number is NaN.
    """
    value = float(value)
    if value > 0:
        return math.log2(value)
    if value == 0:
        return -np.inf
    return np.nan


def _edge_collection(*hics, region=None, scale=True,
                     filters=None, **kwargs):
    """
    Get all weights from the same edge across different Hi-C matrices.

    Pixels with no contacts in a matrix get the weight 0 for that matrix.
    Pixels involving a region that is unmappable in any matrix are not
    collected. Filters are applied to the weights before scaling, so they
    see the weights of each matrix as they are stored (after normalisation,
    O/E conversion, ... as requested by ``kwargs``).

    :param hics: Hic/matrix objects or list of Hic/Matrix objects
    :param region: Optional region subset (e.g. a single chromosome)
    :param scale: True if Hic matrices should be scaled to the
                  number of valid pairs of the first matrix
    :param filters: list of :class:`~EdgeCollectionFilter`
    :return: dict of lists
    """
    inter_chromosomal = kwargs.pop("inter_chromosomal", False)

    if len(hics) == 1 and isinstance(hics[0], (list, tuple)):
        hics = hics[0]
    hics = list(hics)

    if filters is None:
        filters = []

    _check_regions_identical(hics)
    invalid = _invalid_region_indices(hics)

    scaling_factors = [1.0] * len(hics)
    if scale:
        if kwargs.get('oe', False):
            logger.warning('Not computing scaling factors due to O/E conversion.')
        else:
            reference_hic = hics[0]
            for i, hic in enumerate(hics[1:], start=1):
                scaling_factors[i] = reference_hic.scaling_factor(hic, norm=kwargs.get('norm', True))

    if isinstance(region, GenomicRegion) or isinstance(region, string_types) or region is None:
        regions = [region]
    else:
        regions = region

    region_pairs = []
    for i in range(len(regions)):
        region1 = as_region(regions[i]) if regions[i] is not None else None
        if region1 is None:
            region_pairs.append(None)
            continue

        for j in range(i, len(regions)):
            region2 = as_region(regions[j]) if regions[j] is not None else None
            if not inter_chromosomal and region1.chromosome != region2.chromosome:
                continue
            region_pairs.append((region1, region2))

    edges = defaultdict(list)
    with RareUpdateProgressBar(max_value=len(hics) * len(region_pairs),
                               prefix='Edge collection') as pb:
        for i, hic in enumerate(hics):
            logger.debug("Adding Hic {} ({}) to edge collection".format(i, region))

            for k, region_pair in enumerate(region_pairs):
                for edge in hic.edges(region_pair, lazy=True,
                                      inter_chromosomal=inter_chromosomal, **kwargs):
                    source, sink = edge.source, edge.sink
                    if source in invalid or sink in invalid:
                        continue

                    weight_list = edges[(source, sink)]
                    while len(weight_list) < i:
                        weight_list.append(0)

                    # overlapping regions can return the same edge more than once
                    if len(weight_list) <= i:
                        weight_list.append(edge.weight)

                pb.update(i * len(region_pairs) + k + 1)

    total = len(hics)
    for _, weights in edges.items():
        while len(weights) < total:
            weights.append(0)

    before_filtering = len(edges)
    if len(filters) > 0:
        for key in list(edges.keys()):
            weights = edges[key]
            for f in filters:
                if not f.valid(key[0], key[1], weights):
                    del edges[key]
                    break
    after_filtering = len(edges)

    logger.info("Valid edges: {}/{}".format(after_filtering, before_filtering))

    if any(s != 1.0 for s in scaling_factors):
        for weights in edges.values():
            for i, s in enumerate(scaling_factors):
                weights[i] = weights[i] * s

    return edges


class EdgeCollectionFilter(object):
    """
    Filter for edges in an edge collection.

    :func:`~EdgeCollectionFilter.valid` receives the weights of each
    matrix before scaling to sequencing depth.
    """
    def __init__(self):
        pass

    def valid(self, source, sink, weights):
        raise NotImplementedError("Subclasses of EdgeCollectionFilter must implement "
                                  "'valid'!")


class ObservedExpectedFilter(EdgeCollectionFilter):
    """
    Keep edges where at least ``min_valid_edges`` matrices have an
    observed/expected ratio larger than ``fold_change_cutoff``.

    O/E is computed with the expected values of each matrix.
    """
    def __init__(self, hics, fold_change_cutoff=1.0, min_valid_edges=1,
                 oe_per_chromosome=True, norm=True):
        EdgeCollectionFilter.__init__(self)

        self._cutoff = fold_change_cutoff
        self._min_valid = min_valid_edges
        self._oe_per_chromosome = oe_per_chromosome

        self._intra_expected = {}
        self._inter_expected = {}
        self._intra_expected_chromosome = {}
        for i, hic in enumerate(hics):
            intra_expected, intra_expected_chromosome, inter_expected = hic.expected_values(norm=norm)
            self._intra_expected[i] = intra_expected
            self._inter_expected[i] = inter_expected
            self._intra_expected_chromosome[i] = intra_expected_chromosome

        self._chromosome_dict = {}
        for region in hics[0].regions:
            self._chromosome_dict[region.ix] = region.chromosome

    def valid(self, source, sink, weights):
        source_chromosome = self._chromosome_dict[source]
        sink_chromosome = self._chromosome_dict[sink]

        count_valid = 0
        for i, weight in enumerate(weights):
            if source_chromosome == sink_chromosome:
                d = abs(sink - source)
                if self._oe_per_chromosome:
                    e = self._intra_expected_chromosome[i][source_chromosome][d]
                else:
                    e = self._intra_expected[i][d]
            else:
                e = self._inter_expected[i]

            fc = _fold_change(weight, e)
            if np.isfinite(fc) and fc > self._cutoff:
                count_valid += 1

        return count_valid >= self._min_valid


class NonzeroFilter(EdgeCollectionFilter):
    def __init__(self):
        EdgeCollectionFilter.__init__(self)

    def valid(self, source, sink, weights):
        if 0 in weights:
            return False
        return True


class AbsoluteWeightFilter(EdgeCollectionFilter):
    """
    Keep edges where at least ``min_above_cutoff`` weights are at least
    ``cutoff``.

    :param cutoff: A single cutoff for all matrices, or a list with
                   one cutoff per matrix
    """
    def __init__(self, cutoff, min_above_cutoff=1):
        EdgeCollectionFilter.__init__(self)

        self.cutoff = cutoff
        self._min_valid = min_above_cutoff

    def valid(self, source, sink, weights):
        if isinstance(self.cutoff, (list, tuple, np.ndarray)):
            cutoffs = self.cutoff
        else:
            cutoffs = [self.cutoff] * len(weights)

        counter = 0
        for weight, cutoff in zip(weights, cutoffs):
            if weight >= cutoff:
                counter += 1

        if counter < self._min_valid:
            return False
        return True


class MinMaxDistanceFilter(EdgeCollectionFilter):
    """
    Keep intra-chromosomal edges whose regions are between ``min_distance``
    and ``max_distance`` apart (in base pairs, converted to bins).

    Inter-chromosomal edges have an infinite distance: they pass a
    minimum distance, but not a maximum distance.
    """
    def __init__(self, hics, min_distance=None, max_distance=None):
        self.bin_size = None
        for hic in hics:
            if self.bin_size is None:
                self.bin_size = hic.bin_size
            else:
                if self.bin_size != hic.bin_size:
                    raise ValueError("Hic objects must have same bin size! "
                                     "({}/{})".format(self.bin_size, hic.bin_size))
        EdgeCollectionFilter.__init__(self)
        self.min_distance = np.round(min_distance/self.bin_size) if min_distance is not None else None
        self.max_distance = np.round(max_distance/self.bin_size) if max_distance is not None else None
        self._chromosomes = [region.chromosome for region in hics[0].regions(lazy=True)]

    def valid(self, source, sink, weights):
        if self._chromosomes[source] != self._chromosomes[sink]:
            return self.max_distance is None

        d = abs(sink - source)
        if self.min_distance is not None and d < self.min_distance:
            return False
        if self.max_distance is not None and d > self.max_distance:
            return False
        return True


class ComparisonMatrix(RegionMatrixTable):
    """
    Base class for matrices comparing two matrices pixel by pixel.

    Pixels that have no comparison value are NaN and masked in
    :func:`~ComparisonMatrix.matrix`. Pixels that are not stored in the
    object get the default value of the comparison, which
    :func:`~ComparisonMatrix.from_matrices` sets to the comparison of
    two pixels without contacts (e.g. 0 for a difference, NaN for a
    fold change, NaN when zeros are ignored).
    """

    _classid = 'COMPARISONMATRIX'

    def __init__(self, *args, **kwargs):
        RegionMatrixTable.__init__(self, *args, **kwargs)
        try:
            self._default_value = float(self.meta['default_value'])
        except (KeyError, AttributeError, TypeError):
            # files written without a default value: missing pixels are 0
            pass

    def compare(self, weight1, weight2):
        """
        Compare two edge weights.

        :param weight1: float
        :param weight2: float
        :return: float
        """
        raise NotImplementedError("Subclasses of ComparisonMatrix must implement "
                                  "'compare'")

    def matrix(self, key=None, log=False, default_value=None, mask=True, log_base=2,
               *args, **kwargs):
        """
        Assemble a :class:`~fanc.matrix.RegionMatrix` from comparison values.

        Works like :func:`~fanc.matrix.RegionMatrixContainer.matrix`, but
        pixels without a comparison value (NaN) are masked unless ``mask``
        is ``False``.
        """
        m = RegionMatrixTable.matrix(self, key, log=log, default_value=default_value,
                                     mask=mask, log_base=log_base, *args, **kwargs)
        if mask and isinstance(m, np.ma.MaskedArray):
            nan = np.isnan(np.ma.getdata(m))
            if nan.any():
                m.mask = np.ma.getmaskarray(m) | nan
        return m

    def _comparison_value(self, w1, w2, ignore_zeros, ignore_infinite, log_matrix, log_cmp):
        """
        Compare two weights; NaN if the pixel is to be ignored.
        """
        if ignore_zeros and (w1 == 0 or w2 == 0):
            return np.nan
        if log_matrix:
            w1, w2 = _log2(w1), _log2(w2)
        weight = self.compare(w1, w2)
        if log_cmp:
            weight = _log2(weight)
        if ignore_infinite and not math.isfinite(weight):
            return np.nan
        return weight

    @classmethod
    def from_matrices(cls, matrix1, matrix2, file_name=None, tmpdir=None, mode='w',
                      log_cmp=False, ignore_infinite=True, ignore_zeros=False,
                      scale=True, log_matrix=False, **kwargs):
        """
        Create a comparison matrix from two compatible matrix objects.

        The resulting object can be treated like any other matrix in
        FAN-C, offering the same convenience functions for regions and
        edges.

        Both matrices must have identical regions. Pixels involving a region
        that is unmappable in either matrix are not compared, and the region
        is marked unmappable in the comparison matrix.

        Pixels without a comparison value (ignored zeros, ignored infinite
        values) are NaN and masked in :func:`~ComparisonMatrix.matrix`.
        Pixels without contacts in both matrices are not stored. They read
        as the comparison of two zero pixels: 0 for a difference, NaN
        (masked) for a fold change, and NaN (masked) whenever
        ``ignore_zeros`` is set.

        :param matrix1: First matrix object, such as a Hi-C matrix
        :param matrix2: Second matrix object, such as a Hi-C matrix
        :param file_name: Path to the comparison output file
        :param tmpdir: Optional. If ``True``, will work in temporary
                       directory until file is closed
        :param mode: Write mode of the output file. Only change this if you
                     know what you are doing - setting this to 'a' could lead
                     to unexpected consequences!
        :param log_cmp: If ``True``, log2-transform the comparison matrix
                        value after the comparison has been performed. Useful,
                        for example, for fold-change matrices
        :param ignore_infinite: If ``True``, pixels where the comparison is
                                not finite (inf, NaN) have no value in the
                                comparison matrix
        :param ignore_zeros: If ``True``, will only compare edge weights when
                             both are non-zero.
        :param scale: Scale ``matrix2`` to the sequencing depth (sum of all
                      edge weights) of ``matrix1`` before the comparison.
                      You can set this to ``False`` if you know the type of
                      normalisation you performed already takes care of this.
                      Not done for O/E comparisons (``oe=True``).
        :param log_matrix: If ``True``, log2-transform both matrices before
                           the comparison.
        :param kwargs: Keyword arguments passed to
                       :func:`~fanc.matrix.RegionPairsContainer.edges`
        :return: :class:`~fanc.architecture.comparisons.ComparisonMatrix`
        """
        # 'log' is the keyword fanc compare used for log_matrix
        log_matrix = kwargs.pop('log', False) or log_matrix
        kwargs['lazy'] = True
        oe = kwargs.get('oe', False)

        _check_regions_identical([matrix1, matrix2])
        invalid = _invalid_region_indices([matrix1, matrix2])

        comparison_matrix = cls(file_name=file_name, mode=mode, tmpdir=tmpdir)
        comparison_matrix.add_regions(matrix1.regions, preserve_attributes=False)

        sf = 1.0
        if scale:
            if oe:
                logger.warning('Not computing scaling factor due to O/E conversion.')
            else:
                sf = matrix1.scaling_factor(matrix2, norm=kwargs.get('norm', True))

        # comparisons of infinite values (e.g. -inf - -inf after log_matrix) give NaN
        with np.errstate(divide='ignore', invalid='ignore'):
            return cls._compare_matrices(comparison_matrix, matrix1, matrix2, sf, invalid,
                                         ignore_zeros, ignore_infinite, log_matrix, log_cmp,
                                         **kwargs)

    @staticmethod
    def _compare_matrices(comparison_matrix, matrix1, matrix2, sf, invalid, ignore_zeros,
                          ignore_infinite, log_matrix, log_cmp, **kwargs):
        oe = kwargs.get('oe', False)
        # value of pixels without contacts in both matrices (O/E of no contacts is 0)
        default1 = 0.0 if oe else matrix1._default_value
        default2 = 0.0 if oe else matrix2._default_value * sf
        default_value = comparison_matrix._comparison_value(default1, default2,
                                                            ignore_zeros, ignore_infinite,
                                                            log_matrix, log_cmp)
        if not np.isfinite(default_value):
            default_value = np.nan
        comparison_matrix._default_value = float(default_value)
        comparison_matrix.meta['default_value'] = float(default_value)
        store_nan = not np.isnan(default_value)

        def add(key, w1, w2):
            if key[0] in invalid or key[1] in invalid:
                return
            weight = comparison_matrix._comparison_value(w1, w2, ignore_zeros, ignore_infinite,
                                                         log_matrix, log_cmp)
            # a NaN pixel reads as NaN anyway if that is the default
            if weight != weight and not store_nan:
                return
            comparison_matrix.add_edge_simple(key[0], key[1], weight=weight)

        chromosomes = matrix1.chromosomes()
        n_chromosome_pairs = int(np.round(len(chromosomes)**2/2 + len(chromosomes)/2))
        current_chromosome_pair = 0
        with RareUpdateProgressBar(max_value=n_chromosome_pairs, prefix='Compare') as pb:
            for chr_i in range(len(chromosomes)):
                chromosome1 = chromosomes[chr_i]
                for chr_j in range(chr_i, len(chromosomes)):
                    chromosome2 = chromosomes[chr_j]

                    edges1 = dict()
                    for edge in matrix1.edges((chromosome1, chromosome2), **kwargs):
                        edges1[(edge.source, edge.sink)] = edge.weight

                    edges2 = dict()
                    for edge in matrix2.edges((chromosome1, chromosome2), **kwargs):
                        edges2[(edge.source, edge.sink)] = edge.weight * sf

                    for key, w1 in edges1.items():
                        add(key, w1, edges2.get(key, default2))

                    for key, w2 in edges2.items():
                        if key not in edges1:
                            add(key, default1, w2)

                    current_chromosome_pair += 1
                    pb.update(current_chromosome_pair)

        comparison_matrix.flush()
        # flushing derives mappability from the stored edges; use that of the inputs
        comparison_matrix.region_data('valid', [i not in invalid
                                                for i in range(len(comparison_matrix.regions))])
        return comparison_matrix


class FoldChangeMatrix(ComparisonMatrix):

    _classid = 'FOLDCHANGEMATRIX'

    def __init__(self, *args, **kwargs):
        ComparisonMatrix.__init__(self, *args, **kwargs)

    def compare(self, weight1, weight2):
        return _fold_change(weight1, weight2)


class DifferenceMatrix(ComparisonMatrix):

    _classid = 'DIFFERENCEMATRIX'

    def __init__(self, *args, **kwargs):
        ComparisonMatrix.__init__(self, *args, **kwargs)

    def compare(self, weight1, weight2):
        return weight1 - weight2


def _region_key(region):
    return region.chromosome, region.start, region.end


def _match_regions(regions1, regions2):
    """
    Pair up two lists of regions by coordinates.

    :return: list of (region1, region2) in the order of regions1
    :raises ValueError: if the region sets differ
    """
    lookup = {_region_key(r): r for r in regions2}
    pairs = []
    missing = []
    for region in regions1:
        try:
            pairs.append((region, lookup[_region_key(region)]))
        except KeyError:
            missing.append(region)

    if len(missing) > 0 or len(lookup) != len(regions1):
        raise ValueError("The two objects do not have the same regions ({} regions in the first, "
                         "{} in the second, {} regions of the first missing in the second, e.g. "
                         "{}).".format(len(regions1), len(lookup), len(missing),
                                       ", ".join("{}:{}-{}".format(*_region_key(r))
                                                 for r in missing[:3]) or '-'))
    return pairs


class ComparisonScores(RegionScoreParameterTable):

    _classid = 'COMPARISONSCORES'

    def __init__(self, *args, **kwargs):
        RegionScoreParameterTable.__init__(self, *args, **kwargs)

    @property
    def window_sizes(self):
        """
        Parameters (e.g. window sizes) of the compared scores.

        :return: list
        """
        return self._parameters

    def compare(self, score1, score2):
        """
        Compare two scores.

        :param score1: float
        :param score2: float
        :return: float
        """
        raise NotImplementedError("Subclasses of ComparisonScores must implement "
                                  "'compare'")

    @classmethod
    def from_scores(cls, scores1, scores2, attributes=None, file_name=None, tmpdir=None,
                    log=False, field_prefix='cmp_', **kwargs):
        """
        Compare parameter-based scores in a :class:`~fanc.architecture.domains.RegionScoreParameterTable`.

        Both objects must have the same regions.

        :param scores1: First :class:`~fanc.architecture.domains.RegionScoreParameterTable`
        :param scores2: Second :class:`~fanc.architecture.domains.RegionScoreParameterTable`
        :param attributes: If ``None``, will do all possible comparisons. Provide a list of
                           parameter values (e.g. window sizes [1000000, 2000000] for insulation
                           scores) for specific comparisons.
        :param file_name: Optional path to an output file
        :param tmpdir: Optional. If ``True``, will work in temporary
                       directory until file is closed
        :param log: log2-transform values after comparison
        :param field_prefix: Prefix of the output field
        :param kwargs: Keyword arguments passed on to :func:`~genomic_regions.RegionBased.regions`
                       of both objects, e.g. a region subset
        :return: :class:`~fanc.architecture.comparisons.ComparisonScores`
        """
        kwargs.pop('lazy', None)
        kwargs.pop('mode', None)

        # all matching parameters
        if attributes is None:
            attributes = []
            attributes1 = scores1._score_fields
            for a, p in zip(scores2._score_fields, scores2._parameters):
                if a in attributes1:
                    attributes.append(p)

        region_pairs = _match_regions(list(scores1.regions(**kwargs)),
                                      list(scores2.regions(**kwargs)))

        comparison_scores = cls(parameter_values=attributes, parameter_prefix=field_prefix,
                                file_name=file_name, mode='w', tmpdir=tmpdir)
        comparison_scores.add_regions([GenomicRegion(chromosome=r.chromosome, start=r.start,
                                                     end=r.end, strand=r.strand)
                                       for r, _ in region_pairs], preserve_attributes=False)

        for attribute in attributes:
            field = scores1._score_field_converter([attribute])[0]
            cmp_scores = []
            for r1, r2 in region_pairs:
                v1 = getattr(r1, field)
                v2 = getattr(r2, field)
                v_cmp = comparison_scores.compare(v1, v2)
                if log:
                    v_cmp = _log2(v_cmp)
                cmp_scores.append(v_cmp)
            comparison_scores.scores(attribute, cmp_scores)

        return comparison_scores


class FoldChangeScores(ComparisonScores):

    _classid = 'FOLDCHANGESCORES'

    def __init__(self, *args, **kwargs):
        ComparisonScores.__init__(self, *args, **kwargs)

    def compare(self, score1, score2):
        return _fold_change(score1, score2)


class DifferenceScores(ComparisonScores):

    _classid = 'DIFFERENCESCORES'

    def __init__(self, *args, **kwargs):
        ComparisonScores.__init__(self, *args, **kwargs)

    def compare(self, score1, score2):
        return score1 - score2


class ComparisonRegions(RegionsTable):

    _classid = 'COMPARISONREGIONS'

    def __init__(self, *args, **kwargs):
        RegionsTable.__init__(self, *args, **kwargs)

    def compare(self, score1, score2):
        """
        Compare two region scores.

        :param score1: float
        :param score2: float
        :return: float
        """
        raise NotImplementedError("Subclasses of ComparisonRegions must implement "
                                  "'compare'")

    @classmethod
    def from_regions(cls, region_based1, region_based2, attribute='score',
                     file_name=None, tmpdir=None, log=False, score_field=None,
                     **kwargs):
        """
        Compare genomic tracks with region-associated scores.

        All scores are assumed to be floats. Regions are matched by their
        coordinates; both objects must have the same regions, but they can
        be in a different order. The output has the regions (and order) of
        ``region_based1``.

        :param region_based1: First :class:`~genomic_regions.RegionBased` object
        :param region_based2: Second :class:`~genomic_regions.RegionBased` object
        :param attribute: Name of the attribute to be compared. Typically "score"
        :param file_name: Optional path to an output file
        :param tmpdir: Optional. If ``True``, will work in temporary
                       directory until file is closed
        :param log: If ``True``, will log2-transform values after comparison
        :param score_field: Name of the attribute comparison scores will be saved to.
                            Will use ``attribute`` if not provided.
        :param kwargs: Keyword arguments passed on to :func:`~genomic_regions.RegionBased.regions`
                       of both objects, e.g. a region subset
        :return: :class:`~fanc.architecture.comparisons.ComparisonRegions`
        """
        kwargs.pop('lazy', None)
        kwargs.pop('mode', None)

        if score_field is None:
            score_field = attribute

        logger.debug("Using scores from '{}' field, writing to '{}' field".format(attribute, score_field))

        region_pairs = _match_regions(list(region_based1.regions(**kwargs)),
                                      list(region_based2.regions(**kwargs)))

        scores = [(getattr(region1, attribute), getattr(region2, attribute))
                  for region1, region2 in region_pairs]

        comparison_regions = cls(file_name=file_name, mode='w', tmpdir=tmpdir,
                                 additional_fields={score_field: tables.Float64Col()})
        comparison_regions.add_regions([GenomicRegion(chromosome=r.chromosome, start=r.start,
                                                      end=r.end, strand=r.strand)
                                        for r, _ in region_pairs], preserve_attributes=False)

        values = []
        for v1, v2 in scores:
            v = comparison_regions.compare(v1, v2)
            if log:
                v = _log2(v)
            values.append(v)
        comparison_regions.region_data(score_field, values)
        return comparison_regions


class FoldChangeRegions(ComparisonRegions):

    _classid = 'FOLDCHANGEREGIONS'

    def __init__(self, *args, **kwargs):
        ComparisonRegions.__init__(self, *args, **kwargs)

    def compare(self, score1, score2):
        return _fold_change(score1, score2)


class DifferenceRegions(ComparisonRegions):

    _classid = 'DIFFERENCEREGIONS'

    def __init__(self, *args, **kwargs):
        ComparisonRegions.__init__(self, *args, **kwargs)

    def compare(self, score1, score2):
        return score1 - score2


class SplitMatrix(object):
    def __init__(self, matrix_top, matrix_bottom, scaling_factor=1.):
        self.matrix_top = matrix_top
        self.matrix_bottom = matrix_bottom
        self.scaling_factor = scaling_factor

    def matrix(self, key=None, log=False, default_value=None, mask=True, log_base=2,
               *args, **kwargs):
        """
        Return a :class:`~HicMatrix` where values above the diagonal
        are from this object and values below the diagonal are from
        another :class:`~Hic` object.

        "Above the diagonal" refers to the diagonal of the complete
        Hic object, not the diagonal of the returned matrix. The diagonal
        itself is taken from the top matrix. Masks (unmappable regions)
        are taken from the matrix each pixel comes from.

        The bottom matrix is multiplied by the scaling factor (in log
        space, its log is added). O/E matrices are not scaled.

        :param key: A matrix selector. Use tuple to select row and
                    columns
        :param kwargs: Keyword arguments passed to both matrices
                       :func:`~fanc.matrix.RegionMatrixContainer.matrix`
                       functions.
        :return: :class:`~RegionMatrix`
        """
        matrix_kwargs = dict(log=log, default_value=default_value, mask=mask,
                             log_base=log_base)
        matrix_kwargs.update(kwargs)

        # integer keys: build the 2D matrix from regions, then reduce like matrix()
        row_int = col_int = False
        if _is_index(key):
            key = (key, None)
        if isinstance(key, tuple) and len(key) == 2:
            row_int, col_int = _is_index(key[0]), _is_index(key[1])
            if row_int or col_int:
                row_regions, col_regions = self.matrix_top._key_to_regions(key)
                row_regions = [row_regions] if isinstance(row_regions, GenomicRegion) \
                    else list(row_regions)
                col_regions = [col_regions] if isinstance(col_regions, GenomicRegion) \
                    else list(col_regions)
                key = (row_regions, col_regions)

        m_top = self.matrix_top.matrix(key, *args, **matrix_kwargs)
        m_bottom = self.matrix_bottom.matrix(key, *args, **matrix_kwargs)

        bottom_data = np.array(np.ma.getdata(m_bottom), dtype=float)
        if self.scaling_factor != 1. and not kwargs.get('oe', False):
            if log:
                bottom_data = bottom_data + np.log(self.scaling_factor) / np.log(log_base)
            else:
                bottom_data = bottom_data * self.scaling_factor

        row_ix = np.array([r.ix for r in m_top.row_regions], dtype=int)
        col_ix = np.array([r.ix for r in m_top.col_regions], dtype=int)
        upper = row_ix[:, None] <= col_ix[None, :]

        data = np.where(upper, np.ma.getdata(m_top), bottom_data)
        m = RegionMatrix(data, row_regions=m_top.row_regions, col_regions=m_top.col_regions,
                         mask=False)
        m._do_mask = mask
        m.mask = np.where(upper, np.ma.getmaskarray(m_top), np.ma.getmaskarray(m_bottom))

        if row_int and col_int:
            return m.data[0, 0]
        elif row_int:
            return m[0, :]
        elif col_int:
            return m[:, 0]
        return m


class EdgeCollectionSelector(object):
    def __init__(self):
        pass

    def filter_edge_collection(self, edge_collection, sample_size, *args, **kwargs):
        raise NotImplementedError("Subclasses of EdgeCollectionSelector must implement "
                                  "filter_edge_collection!")


class LargestVarianceSelector(EdgeCollectionSelector):
    def __init__(self):
        EdgeCollectionSelector.__init__(self)

    def filter_edge_collection(self, edge_collection, sample_size, *args, **kwargs):
        if sample_size is None:
            sample_size = len(edge_collection)

        variances = dict()
        for key, weights in edge_collection.items():
            v = np.nanvar(weights)
            if np.isfinite(v):
                variances[key] = v

        variances_sorted = sorted(variances.items(), key=operator.itemgetter(1), reverse=True)

        for i in range(min(len(variances_sorted), sample_size)):
            source, sink = variances_sorted[i][0]
            weights = edge_collection[(source, sink)]
            yield source, sink, weights


class PassthroughSelector(EdgeCollectionSelector):
    def __init__(self):
        EdgeCollectionSelector.__init__(self)

    def filter_edge_collection(self, edge_collection, sample_size, *args, **kwargs):
        if sample_size is None:
            sample_size = len(edge_collection)

        for i, (key, weights) in enumerate(edge_collection.items()):
            if i >= sample_size:
                break
            yield key[0], key[1], weights


class LargestFoldChangeSelector(EdgeCollectionSelector):
    """
    Select edges with the largest fold change (max / min) across samples.

    Without a pseudocount, edges with a zero in any sample have an
    infinite fold change and are not selected. With a pseudocount,
    the fold change is (max + pseudocount) / (min + pseudocount).
    """
    def __init__(self, pseudocount=None):
        EdgeCollectionSelector.__init__(self)
        self.pseudocount = pseudocount

    def filter_edge_collection(self, edge_collection, sample_size=None, *args, **kwargs):
        if sample_size is None:
            sample_size = len(edge_collection)

        pseudocount = self.pseudocount if self.pseudocount is not None else 0.

        max_fold_changes = dict()
        for key, weights in edge_collection.items():
            min_weight = np.nanmin(weights)
            max_weight = np.nanmax(weights)

            fc = _fold_change(max_weight + pseudocount, min_weight + pseudocount)
            if np.isfinite(fc):
                max_fold_changes[key] = fc

        fc_sorted = sorted(max_fold_changes.items(), key=operator.itemgetter(1), reverse=True)

        for i in range(min(len(fc_sorted), sample_size)):
            source, sink = fc_sorted[i][0]
            weights = edge_collection[(source, sink)]
            yield source, sink, weights


def hic_pca(*hics, sample_size=None, region=None, strategy='variance', scale=True, log=False,
            ignore_zeros=False, oe_enrichment=None, min_distance=None, max_distance=None,
            background_ligation=False, min_libraries_above_background=1,
            background_enrichment=1.0, pseudocount=None,
            **kwargs):
    """
    Run a PCA analysis on a set of Hi-C matrices.

    Note: this is not a compartment analysis. Use :class:`~ABCompartmentMatrix` for
    that purpose.

    Pixels involving a region that is unmappable in any matrix are not used.

    :param hics: Two or more Hi-C objects (or a single list of Hi-C objects)
    :param sample_size: Optional. Set an upper limit on the number of edges sampled
                        for this analysis. If not specified, will use all applicable
                        edges. Used in conjunction with ``strategy`` to determine
                        which edges to prioritise
    :param region: Optionally specify a region string (or a list of region strings)
                   to limit the PCA to that region.
    :param strategy: Sort order of edges. Used in conjunction with ``sample_size``.
                     One of "variance" (default), "fold-change", or "passthrough".
                     variance: edges sorted by variance of contact strength
                     across samples; fold-change: edges sorted by size of fold-change
                     of contact strength across samples (see ``pseudocount``);
                     passthrough: unsorted, edges appear in order they are stored
                     in the object
    :param scale: If ``True`` (default), the matrix values are scaled to the sequencing
                  depth of the first matrix before running PCA. If you are using the
                  default normalisation, matrix entries correspond to contact probabilities
                  and the margins are equal to 1 and there is no need for scaling, so you
                  can set this to ``False`` in order to save computational time.
                  O/E matrices (``oe=True``) are not scaled.
    :param log: Log-transform contact strength prior to PCA. Without ``pseudocount``,
                pixels with zero contacts in any sample are not used (as with
                ``ignore_zeros``); with ``pseudocount``, log(contacts + pseudocount)
                is used.
    :param ignore_zeros: Only use contacts that are non-zero in all samples
    :param oe_enrichment: Only use pixels where at least
                          ``min_libraries_above_background`` samples have an O/E
                          larger than this value (used with every ``strategy``).
    :param min_distance: regions must be at least this far apart (in base pairs) to be
                         used for PCA
    :param max_distance: regions must be at most this far apart (in base pairs) to be
                         used for PCA
    :param background_ligation: Use the average inter-chromosomal contact strength as
                                background ligation signal and only use pixels where at
                                least ``min_libraries_above_background`` samples have
                                a signal of at least ``background_enrichment`` times
                                their background
    :param min_libraries_above_background: Minimum number of libraries/samples that
                                           must have an O/E above background ligation
                                           signal (or above ``oe_enrichment``) for each
                                           pixel.
    :param background_enrichment: Fold enrichment over the background ligation signal
                                  used with ``background_ligation``. Default: 1
    :param pseudocount: Optional pseudocount for the "fold-change" ``strategy`` (edges
                        with a zero in any sample are only ranked with a pseudocount)
                        and for ``log``.
    :param kwargs: Keyword arguments passed to :func:`~fanc.matrix.RegionMatrixTable.edges`
    :return: sklearn PCA object, PCA result
    """
    if len(hics) == 1 and isinstance(hics[0], (list, tuple)):
        hics = hics[0]
    hics = list(hics)

    strategies = {
        'variance': LargestVarianceSelector(),
        'fold-change': LargestFoldChangeSelector(pseudocount=pseudocount),
        'passthrough': PassthroughSelector(),
        None: PassthroughSelector(),
    }

    try:
        selector = strategies[strategy]
    except KeyError:
        raise ValueError("Unknown strategy '{}', must be one of 'variance', "
                         "'fold-change' or 'passthrough'".format(strategy))

    norm = kwargs.get('norm', True)

    if log and pseudocount is None and not ignore_zeros:
        logger.info("Ignoring pixels with zero contacts in any sample for "
                    "log-transformation (set a pseudocount to keep them)")
        ignore_zeros = True

    filters = []
    if ignore_zeros:
        filters.append(NonzeroFilter())
    if oe_enrichment is not None:
        filters.append(ObservedExpectedFilter(hics,
                                              fold_change_cutoff=oe_enrichment,
                                              min_valid_edges=min_libraries_above_background,
                                              norm=norm))
    if min_distance is not None or max_distance is not None:
        filters.append(MinMaxDistanceFilter(hics, min_distance=min_distance, max_distance=max_distance))
    if background_ligation:
        cutoffs = []
        for hic in hics:
            _, _, inter_expected = hic.expected_values(norm=norm)
            cutoffs.append(inter_expected * background_enrichment)
        filters.append(AbsoluteWeightFilter(cutoff=cutoffs,
                                            min_above_cutoff=min_libraries_above_background))

    edge_collection = _edge_collection(*hics, region=region, scale=scale,
                                       filters=filters, **kwargs)

    pca_edges = selector.filter_edge_collection(edge_collection, sample_size)

    values = []
    for source, sink, weights in pca_edges:
        values.append(weights)

    if len(values) == 0:
        raise ValueError("No pixels left for PCA after filtering!")

    y = np.array(values, dtype=float)
    if log:
        y = np.log(y + (pseudocount if pseudocount is not None else 0.))

    pca = PCA()
    pca_res = pca.fit_transform(y.T)
    logger.info("Variance explained: %s" % str(pca.explained_variance_ratio_))

    return pca, pca_res
