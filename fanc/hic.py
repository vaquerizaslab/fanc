from .config import config
from .regions import Chromosome, Genome, RegionsTable, all_regions
from .matrix import RegionMatrixTable, RegionMatrixContainer, RegionPairsTable, LazyEdge
from abc import abstractmethod, ABCMeta
from future.utils import with_metaclass
from .tools.general import RareUpdateProgressBar
from .tools.matrix import restore_sparse_rows, remove_sparse_rows
from .general import MaskFilter
from collections import defaultdict
import numpy as np
from scipy.sparse import csr_matrix, issparse
import random
import tables
import warnings
import logging

logger = logging.getLogger(__name__)


def _split_weight(weight, n):
    """
    Split a contact weight into n parts.

    Integer weights are split into integers (as evenly as possible, with the
    remainder assigned to random parts), other weights into n equal parts.
    """
    if float(weight).is_integer():
        quotient, remainder = divmod(int(weight), n)
        parts = [quotient + 1] * remainder + [quotient] * (n - remainder)
        random.shuffle(parts)
        return parts
    return [weight / n] * n


def _edge_overlap_split_rao(original_edge, overlap_map):
    """
    Resolve the distribution of contacts when binning using
    Rao and Rowley et al. 2014 approach.
    """
    original_source = original_edge[0]
    original_sink = original_edge[1]
    original_weight = original_edge[2]

    new_source_nodes = overlap_map[original_source]
    new_sink_nodes = overlap_map[original_sink]

    if len(new_source_nodes) == 0:
        return []
    elif len(new_source_nodes) == 1:
        new_source_nodes = [new_source_nodes[0][0]]
    else:
        new_source_nodes = [new_source_nodes[0][0], new_source_nodes[-1][0]]

    if len(new_sink_nodes) == 0:
        return []
    elif len(new_sink_nodes) == 1:
        new_sink_nodes = [new_sink_nodes[0][0]]
    else:
        new_sink_nodes = [new_sink_nodes[0][0], new_sink_nodes[-1][0]]

    edges = {}
    for new_source in new_source_nodes:
        for new_sink in new_sink_nodes:
            if new_source <= new_sink:
                edges[(new_source, new_sink)] = 0
            else:
                edges[(new_sink, new_source)] = 0

    weights = _split_weight(original_weight, len(edges))
    return [[key_pair[0], key_pair[1], weights[i]] for i, key_pair in enumerate(edges)]


def _get_overlap_map(old_regions, new_regions):
    # 1. organize regions in self by chromosome
    new_region_map = defaultdict(list)
    for i, new_region in enumerate(new_regions):
        new_region_map[new_region.chromosome].append([new_region.start, new_region.end, i])

    # 2. iterate over regions in hic to find overlap
    def _get_overlap(new_region, old_region):
        new_region_length = new_region[1] - new_region[0] + 1
        overlap = min(old_region[1], new_region[1]) - max(old_region[0], new_region[0]) + 1
        return max(0, overlap / new_region_length)

    # old and new regions are sorted by position within each chromosome:
    # current_ix is the first new region that does not end before the
    # current old region, the overlapping new regions follow from there
    old_to_new = {}
    current_chromosome = None
    current_ix = 0
    for i, old_region in enumerate(old_regions):
        old_to_new[i] = []
        if current_chromosome != old_region.chromosome:
            current_ix = 0
            current_chromosome = old_region.chromosome

        new_chromosome_regions = new_region_map.get(current_chromosome)
        if new_chromosome_regions is None:
            continue

        while current_ix < len(new_chromosome_regions) and \
                new_chromosome_regions[current_ix][1] < old_region.start:
            current_ix += 1

        ix = current_ix
        while ix < len(new_chromosome_regions) and new_chromosome_regions[ix][0] <= old_region.end:
            new_region = new_chromosome_regions[ix]
            overlap = _get_overlap(new_region, [old_region.start, old_region.end, i])
            if overlap > 0:
                old_to_new[i].append([new_region[2], overlap])
            ix += 1

    return old_to_new


def _chromosome_codes(chromosomes):
    """
    Integer codes for the chromosome names of a sequence of regions.

    :param chromosomes: array of chromosome names (str or bytes), one per region
    :return: tuple (codes, names, contiguous): codes is an int64 array with
             one code per region, numbered by first appearance; names lists
             the (str) chromosome name of each code; contiguous is True if
             the regions of every chromosome are consecutive
    """
    chromosomes = np.asarray(chromosomes)
    n = len(chromosomes)
    if n == 0:
        return np.zeros(0, dtype=np.int64), [], True

    run_starts = np.concatenate([[0], np.flatnonzero(chromosomes[1:] != chromosomes[:-1]) + 1])
    code_of = {}
    run_codes = []
    for name in chromosomes[run_starts]:
        if isinstance(name, bytes):
            name = name.decode()
        run_codes.append(code_of.setdefault(str(name), len(code_of)))
    run_lengths = np.diff(np.append(run_starts, n))
    codes = np.repeat(np.array(run_codes, dtype=np.int64), run_lengths)
    return codes, list(code_of), len(run_codes) == len(code_of)


def _region_arrays(regions_object):
    """
    Chromosome codes, starts and ends of all regions of an object.

    Regions in a FAN-C file are read column by column; other region
    containers are iterated.

    :return: tuple (codes, names, contiguous, starts, ends), see
             :func:`~_chromosome_codes`
    """
    table = getattr(regions_object, '_regions', None)
    if isinstance(regions_object, RegionsTable) and isinstance(table, tables.Table):
        regions_object._flush_regions()
        chromosomes = table.col('chromosome')
        starts = table.col('start')
        ends = table.col('end')
    else:
        chromosomes, starts, ends = [], [], []
        for region in regions_object.regions(lazy=True):
            chromosomes.append(region.chromosome)
            starts.append(region.start)
            ends.append(region.end)
        chromosomes = np.array(chromosomes, dtype=object)
    codes, names, contiguous = _chromosome_codes(chromosomes)
    return (codes, names, contiguous,
            np.asarray(starts, dtype=np.int64), np.asarray(ends, dtype=np.int64))


def _overlap_ranges(old_regions, new_regions):
    """
    First and last new region overlapping each old region.

    Vectorised equivalent of :func:`~_get_overlap_map` (followed by keeping
    only the first and last overlapping region, as
    :func:`~_edge_overlap_split_rao` does). The new regions of each
    chromosome must be sorted and must not overlap each other, and the old
    regions of each chromosome must be sorted by start. Otherwise the
    result of :func:`~_get_overlap_map` depends on the region order, and
    this function returns None so that it can be used instead.

    :param old_regions: output of :func:`~_region_arrays` for the old regions
    :param new_regions: output of :func:`~_region_arrays` for the new regions
    :return: tuple of int64 arrays (first, last) with one entry per old
             region (-1 if it overlaps no new region), or None
    """
    old_codes, old_names, _, old_starts, old_ends = old_regions
    new_codes, new_names, _, new_starts, new_ends = new_regions

    first = np.full(len(old_starts), -1, dtype=np.int64)
    last = np.full(len(old_starts), -1, dtype=np.int64)
    if np.any(old_ends < old_starts) or np.any(new_ends < new_starts):
        return None

    old_code_by_name = {name: code for code, name in enumerate(old_names)}
    for new_code, name in enumerate(new_names):
        new_ix = np.flatnonzero(new_codes == new_code)
        ns, ne = new_starts[new_ix], new_ends[new_ix]
        if np.any(ns[1:] <= ne[:-1]):
            return None

        old_code = old_code_by_name.get(name)
        if old_code is None:
            continue
        old_ix = np.flatnonzero(old_codes == old_code)
        o_starts, o_ends = old_starts[old_ix], old_ends[old_ix]
        if np.any(o_starts[1:] < o_starts[:-1]):
            return None

        # first new region ending at or after the old start,
        # last new region starting at or before the old end
        f = np.searchsorted(ne, o_starts, side='left')
        l = np.searchsorted(ns, o_ends, side='right') - 1
        overlapping = f <= l
        first[old_ix[overlapping]] = new_ix[f[overlapping]]
        last[old_ix[overlapping]] = new_ix[l[overlapping]]
    return first, last


def _remainder_priorities(shape, rng):
    """
    Random priorities that decide which parts of a split integer weight
    receive the remainder (see :func:`~_rao_split_arrays`).
    """
    return rng.random(shape)


def _rao_split_arrays(sources, sinks, weights, first, last, rng):
    """
    Vectorised equivalent of :func:`~_edge_overlap_split_rao` for many edges.

    Each edge is mapped to the first and last new region overlapping its
    source and sink. If this gives more than one new region pair, the
    weight is split between the pairs like :func:`~_split_weight` does:
    integer weights into integers that differ by at most one (the
    remainder goes to randomly chosen pairs), other weights into equal parts.
    Parts with zero weight are dropped.

    :param sources: old source region indices
    :param sinks: old sink region indices
    :param weights: edge weights
    :param first: first new region overlapping each old region (-1 for none),
                  see :func:`~_overlap_ranges`
    :param last: last new region overlapping each old region
    :param rng: :class:`numpy.random.Generator` for the remainder assignment
    :return: tuple of arrays (new sources, new sinks, weights) with
             new source <= new sink; pairs are not summed
    """
    sources = np.asarray(sources, dtype=np.int64)
    sinks = np.asarray(sinks, dtype=np.int64)
    weights = np.asarray(weights, dtype=np.float64)

    s0, t0 = first[sources], first[sinks]
    mapped = (s0 >= 0) & (t0 >= 0)
    if not mapped.all():
        sources, sinks, weights = sources[mapped], sinks[mapped], weights[mapped]
        s0, t0 = s0[mapped], t0[mapped]
    s1, t1 = last[sources], last[sinks]

    # candidate pairs in the order _edge_overlap_split_rao creates them
    a = np.stack([s0, s0, s1, s1])
    b = np.stack([t0, t1, t0, t1])
    lo, hi = np.minimum(a, b), np.maximum(a, b)
    source_split, sink_split = s1 != s0, t1 != t0
    keep = np.stack([np.ones_like(source_split), sink_split,
                     source_split, source_split & sink_split])
    # a pair already created earlier does not count again
    for k in range(1, 4):
        for m in range(k):
            keep[k] &= ~(keep[m] & (lo[k] == lo[m]) & (hi[k] == hi[m]))
    n = keep.sum(axis=0)

    with np.errstate(invalid='ignore'):
        # NaN and infinite weights are split into equal parts, like other non-integers
        integer = np.isfinite(weights) & (np.floor(weights) == weights)
        quotient = np.where(integer, np.floor_divide(weights, n), weights / n)
        remainder = np.where(integer, weights - quotient * n, 0)
    parts = np.repeat(quotient[np.newaxis, :], 4, axis=0)

    with_remainder = np.flatnonzero(remainder > 0)
    if len(with_remainder) > 0:
        # the remainder goes to the `remainder` kept pairs with the lowest priority
        priorities = _remainder_priorities((4, len(with_remainder)), rng)
        k_keep = keep[:, with_remainder]
        rank = np.zeros((4, len(with_remainder)), dtype=np.int64)
        for k in range(4):
            for m in range(4):
                if m == k:
                    continue
                before = (priorities[m] < priorities[k]) | ((priorities[m] == priorities[k]) & (m < k))
                rank[k] += k_keep[m] & before
        parts[:, with_remainder] += k_keep & (rank < remainder[with_remainder])

    keep &= parts != 0
    return lo[keep], hi[keep], parts[keep]


def _sum_pairs(sources, sinks, weights, n_regions):
    """
    Sum the weights of identical (source, sink) pairs.

    :return: tuple (keys, sums) with keys = source * n_regions + sink, sorted
    """
    keys = sources * np.int64(n_regions) + sinks
    keys, inverse = np.unique(keys, return_inverse=True)
    return keys, np.bincount(inverse.ravel(), weights=weights, minlength=len(keys))


class Hic(RegionMatrixTable):
    """
    Central class for working with Hi-C data.

    This class adds functions for matrix binning and filtering to
    the base class :class:`~RegionMatrixTable`.
    """

    _classid = 'HIC'

    def __init__(self, file_name=None, mode='a', tmpdir=None,
                 partition_strategy='auto',
                 additional_region_fields=None, additional_edge_fields=None,
                 _table_name_regions='regions', _table_name_edges='edges',
                 _edge_buffer_size=config.edge_buffer_size):
        RegionMatrixTable.__init__(self, file_name=file_name,
                                   mode=mode, tmpdir=tmpdir,
                                   additional_region_fields=additional_region_fields,
                                   additional_edge_fields=additional_edge_fields,
                                   partition_strategy=partition_strategy,
                                   _table_name_regions=_table_name_regions,
                                   _table_name_edges=_table_name_edges,
                                   _edge_buffer_size=_edge_buffer_size)

    def load_from_hic(self, hic, threads=1, chromosomes=None,
                      _edges_by_overlap_method=_edge_overlap_split_rao):
        """
        Load data from another :class:`~Hic` object.

        If this object has no associated regions, the regions and
        contacts of the provided object will simply be copied.

        If regions are already present, the contacts of the provided
        matrix will be binned into the regions of this object using the
        overlap method provided.

        :param hic: Another :class:`~Hic` object
        :param threads: Not used: binning runs in a single process (kept for
                        compatibility)
        :param chromosomes: Only bin contacts between these chromosomes.
                            By default, contacts of all chromosomes with regions
                            in this object are binned.
        :param _edges_by_overlap_method: A function that maps reads from
                                         one genomic region to others using
                                         a supplied overlap map. By default
                                         it uses the Rao et al. (2014) method.
                                         See :func:`~_edge_overlap_split_rao`
        """
        # if we do not have any nodes in this Hi-C object...
        if len(self.regions) == 0:
            # copy regions (with their biases) and raw contacts
            self.add_regions(hic.regions, preserve_attributes=True)
            self.add_edges(hic.edges(lazy=True, norm=False, check_valid=False))

        # if already have nodes in this HiC object...
        else:
            logger.info("Binning Hi-C contacts")
            if chromosomes is None:
                chromosomes = hic.chromosomes()

            ranges = None
            if _edges_by_overlap_method is _edge_overlap_split_rao:
                old_regions = _region_arrays(hic)
                ranges = _overlap_ranges(old_regions, _region_arrays(self))

            if ranges is None:
                logger.info("Binning edge by edge (custom overlap method or unsorted regions)")
                overlap_map = _get_overlap_map(hic.regions(lazy=False), self.regions(lazy=False))
                self._bin_in_process(hic, overlap_map, chromosomes, _edges_by_overlap_method)
            elif isinstance(hic, RegionPairsTable):
                self._bin_edge_tables(hic, ranges, old_regions)
            else:
                self._bin_chromosome_pairs(hic, ranges, chromosomes)

            logger.debug("Final flush")
            self.flush()

    def _bin_in_process(self, hic, overlap_map, chromosomes, _edges_by_overlap_method):
        """
        Bin the contacts of hic edge by edge with an overlap map.

        Reference implementation, used for custom overlap methods and for
        regions that are not sorted (see :func:`~_overlap_ranges`).
        """
        weight_field = getattr(hic, '_default_score_field', None) or 'weight'
        edge_counter = 0
        with RareUpdateProgressBar(max_value=len(hic.edges), silent=config.hide_progressbars,
                                   prefix="Binning") as pb:
            for i in range(len(chromosomes)):
                for j in range(i, len(chromosomes)):
                    logger.debug("Chromosomes: {}-{}".format(chromosomes[i], chromosomes[j]))
                    edges = defaultdict(int)
                    for edge in hic.edges_dict((chromosomes[i], chromosomes[j]), lazy=True,
                                               norm=False, check_valid=False):
                        old_source, old_sink = edge['source'], edge['sink']
                        try:
                            old_weight = edge[weight_field]
                        except KeyError:
                            old_weight = edge['weight']

                        for new_source, new_sink, new_weight in _edges_by_overlap_method(
                                [old_source, old_sink, old_weight], overlap_map):
                            if new_weight != 0:
                                edges[(new_source, new_sink)] += new_weight

                        edge_counter += 1
                        pb.update(edge_counter)
                    logger.debug("Adding edges {}/{} ({})".format(i, j, len(edges)))
                    for (source, sink), weight in edges.items():
                        self.add_edge_simple(source, sink, weight=weight)

    def _add_summed_pairs(self, keys, sums):
        """
        Add binned contacts given as keys (source * number of regions + sink)
        and summed weights.
        """
        if len(keys) == 0:
            return
        n_regions = np.int64(len(self.regions))
        self._add_edge_arrays(keys // n_regions, keys % n_regions, sums)

    def _bin_edge_tables(self, hic, ranges, old_regions):
        """
        Bin the contacts of a FAN-C matrix, reading whole edge tables.

        Contacts are binned with :func:`~_rao_split_arrays` and summed
        separately for each chromosome band: all contacts whose first region
        (in the order of the old regions) is on the same chromosome. The
        edge tables are read in the order of their first region, so a band
        is complete, summed and written as soon as the tables of its
        chromosome have been read.
        """
        first, last = ranges
        old_codes, old_names, contiguous, _, _ = old_regions
        n_new = len(self.regions)
        rng = np.random.default_rng()

        weight_field = getattr(hic, '_default_score_field', None) or 'weight'

        # band (old chromosome code) of each new region
        new_codes, new_names, _, _, _ = _region_arrays(self)
        old_code_by_name = {name: code for code, name in enumerate(old_names)}
        new_band = np.array([old_code_by_name.get(name, -1) for name in new_names],
                            dtype=np.int64)[new_codes]

        # last partition holding regions of each chromosome
        breaks = hic._partition_breaks if hic._partition_breaks is not None else []
        breaks = np.asarray(breaks, dtype=np.int64)
        if contiguous and len(old_codes) > 0:
            band_last_ix = np.append(np.flatnonzero(np.diff(old_codes)), len(old_codes) - 1)
            band_last_partition = np.searchsorted(breaks, band_last_ix, side='right')
        else:
            # chromosomes are not consecutive: sum all contacts at the end
            band_last_partition = np.full(len(old_names), len(breaks), dtype=np.int64)

        # skip edge tables without regions that are binned
        mapped_cumsum = np.concatenate([[0], np.cumsum(first >= 0)])

        def partition_mapped(partition_ix):
            start, end = hic._partition_region_range(partition_ix)
            return mapped_cumsum[end] - mapped_cumsum[start] > 0

        pending = defaultdict(list)

        def write_bands(before_partition=None):
            for band in sorted(pending):
                if before_partition is not None and band_last_partition[band] >= before_partition:
                    continue
                parts = pending.pop(band)
                keys = np.concatenate([p[0] for p in parts])
                sums = np.concatenate([p[1] for p in parts])
                if len(parts) > 1:
                    keys, inverse = np.unique(keys, return_inverse=True)
                    sums = np.bincount(inverse.ravel(), weights=sums, minlength=len(keys))
                self._add_summed_pairs(keys, sums)

        n_partitions = len(breaks) + 1
        with RareUpdateProgressBar(max_value=n_partitions * (n_partitions + 1) // 2,
                                   silent=config.hide_progressbars, prefix="Binning") as pb:
            # tables are opened one at a time: a FAN-C file can have thousands
            for (i, j), edge_table in hic._iter_edge_tables():
                write_bands(before_partition=i)
                pb.update(i * n_partitions - i * (i - 1) // 2 + j - i)
                if not partition_mapped(i) or not partition_mapped(j):
                    continue

                rows = edge_table.read()
                mask_field = getattr(edge_table, '_mask_field', None)
                if mask_field in rows.dtype.names:
                    rows = rows[rows[mask_field] == 0]
                if len(rows) == 0:
                    continue
                field = weight_field if weight_field in rows.dtype.names else 'weight'

                sources, sinks, weights = _rao_split_arrays(rows['source'], rows['sink'], rows[field],
                                                            first, last, rng)
                bands = np.minimum(new_band[sources], new_band[sinks])
                for band in np.unique(bands):
                    in_band = bands == band
                    pending[band].append(_sum_pairs(sources[in_band], sinks[in_band],
                                                    weights[in_band], n_new))
            write_bands()

    def _bin_chromosome_pairs(self, hic, ranges, chromosomes):
        """
        Bin the contacts of a matrix that is not a FAN-C file (e.g. Cooler),
        one chromosome pair at a time.
        """
        first, last = ranges
        n_new = len(self.regions)
        rng = np.random.default_rng()
        weight_field = getattr(hic, '_default_score_field', None) or 'weight'

        for i in range(len(chromosomes)):
            for j in range(i, len(chromosomes)):
                logger.debug("Chromosomes: {}-{}".format(chromosomes[i], chromosomes[j]))
                sources, sinks, weights = [], [], []
                for edge in hic.edges_dict((chromosomes[i], chromosomes[j]), lazy=True,
                                           norm=False, check_valid=False):
                    sources.append(edge['source'])
                    sinks.append(edge['sink'])
                    try:
                        weights.append(edge[weight_field])
                    except KeyError:
                        weights.append(edge['weight'])
                if len(sources) == 0:
                    continue
                sources, sinks, weights = _rao_split_arrays(sources, sinks, weights, first, last, rng)
                self._add_summed_pairs(*_sum_pairs(sources, sinks, weights, n_new))

    def bin(self, bin_size, threads=1, chromosomes=None, *args, **kwargs):
        """
        Map edges in this object to equidistant bins.

        :param bin_size: Bin size in base pairs
        :param threads: Not used: binning runs in a single process (kept for
                        compatibility)
        :return: :class:`~Hic` object
        """
        # find chromosome lengths
        logger.info("Constructing binned genome...")
        if chromosomes is None:
            chromosomes = self.chromosomes()

        chromosome_list = []
        for chromosome in chromosomes:
            chromosome_list.append(Chromosome(name=chromosome, length=self.chromosome_lengths[chromosome]))

        genome = Genome(chromosomes=chromosome_list)
        regions = genome.get_regions(bin_size)
        genome.close()

        logger.info("Binning edges...")
        if 'mode' not in kwargs:
            kwargs['mode'] = 'w'
        # binned legacy matrices are stored in the current format
        cls = Hic if isinstance(self, LegacyHic) else self.__class__
        hic = cls(*args, **kwargs)
        hic.add_regions(all_regions(regions), preserve_attributes=False)
        regions.close()
        hic.load_from_hic(self, threads=threads, chromosomes=chromosomes)

        return hic

    def bias_vector(self, vector=None):
        """
        Get or set the vector of region biases in this object.

        This internally sets the "bias" attribute of each region in the
        object.

        :param vector: a numpy array with bias values
        :return: a numpy array with bias values
        """
        if vector is not None:
            self.region_data('bias', vector)

        biases = np.array(list(self.region_data('bias')))
        return biases

    def filter_diagonal(self, distance=0, queue=False):
        """
        Convenience function that applies a :class:`~DiagonalFilter`.

        :param distance: Distance from the diagonal up to which matrix entries
                         will be filtered/removed. The default, 0, filters only the
                         diagonal itself.
        :param queue: If True, filter will be queued and can be executed
                      along with other queued filters using
                      run_queued_filters
        """
        mask = self.add_mask_description('diagonal',
                                         'Mask the diagonal of the Hic matrix (up to distance %d)' % distance)
        diagonal_filter = DiagonalFilter(self, distance=distance, mask=mask)
        self.filter(diagonal_filter, queue)

    def filter_low_coverage_regions(self, rel_cutoff=None, cutoff=None, queue=False):
        """
        Convenience function that applies a :class:`~LowCoverageFilter`.

        The cutoff can be provided in two ways:
        1. As an absolute threshold. Regions with contact count below this
        absolute threshold are filtered
        2. As a fraction relative to the median contact count of all regions.

        If both is supplied, whichever threshold is lower will be selected.

        If no parameter is supplied, rel_cutoff will be chosen as 0.1.

        :param rel_cutoff: A cutoff as a fraction (0-1) of the median contact count of all
                           regions.
        :param cutoff: A cutoff in absolute contact counts (can be float) below
                       which regions are considered "low coverage"
        :param queue: If True, filter will be queued and can be executed
                      along with other queued filters using
                      run_queued_filters
        """
        if cutoff is None and rel_cutoff is None:
            rel_cutoff = 0.1

        mask = self.add_mask_description('low_coverage',
                                         'Mask low coverage regions in the Hic matrix '
                                         '(absolute cutoff {:.4}, relative '
                                         'cutoff {:.1%})'.format(float(cutoff) if cutoff else 0.,
                                                                float(rel_cutoff) if rel_cutoff else 0.))

        low_coverage_filter = LowCoverageFilter(self, rel_cutoff=rel_cutoff, cutoff=cutoff, mask=mask)
        self.filter(low_coverage_filter, queue)

    def filter_statistics(self):
        stats = self.mask_statistics(self._edges)
        return stats

    def normalise(self, method='KR', **kwargs):
        if method.lower() == 'kr':
            bias_vector = kr_balancing(self, **kwargs)
        elif method.lower() == 'ice':
            bias_vector = ice_balancing(self, **kwargs)
        elif method.lower() == 'vc' or method.lower() == 'vanilla':
            bias_vector = vanilla_coverage_norm(self, **kwargs)
        elif method.lower() in {'sqrt_vc', 'sqrt-vc', 'sqrt_vanilla', 'sqrt-vanilla',
                                'vc_sqrt', 'vc-sqrt', 'vanilla-sqrt', 'vanilla_sqrt'}:
            bias_vector = sqrt_vanilla_coverage_norm(self, **kwargs)
        else:
            raise ValueError("Unknown normalisation method: {}".format(method))
        return bias_vector


class LegacyHic(Hic):

    _classid = 'ACCESSOPTIMISEDHIC'

    def __init__(self, file_name=None, mode='a', tmpdir=None,
                 partition_strategy='chromosome',
                 additional_region_fields=None, additional_edge_fields=None,
                 _table_name_regions='nodes', _table_name_edges='edges',
                 _edge_buffer_size=config.edge_buffer_size):
        RegionMatrixTable.__init__(self, file_name=file_name,
                                   mode=mode, tmpdir=tmpdir,
                                   additional_region_fields=additional_region_fields,
                                   additional_edge_fields=additional_edge_fields,
                                   partition_strategy=partition_strategy,
                                   _table_name_regions=_table_name_regions,
                                   _table_name_edges=_table_name_edges,
                                   _edge_buffer_size=_edge_buffer_size)
        self._expected_value_cache = {}

    def expected_values(self, selected_chromosome=None, norm=True,
                        force=False, *args, **kwargs):
        if force or norm not in self._expected_value_cache:
            self._expected_value_cache[norm] = RegionMatrixContainer.expected_values(self, norm=norm,
                                                                                     force=force)
        intra_expected, chromosome_intra_expected, inter_expected = self._expected_value_cache[norm]

        if selected_chromosome is not None:
            return chromosome_intra_expected[selected_chromosome]

        return intra_expected, chromosome_intra_expected, inter_expected

    def marginals(self, key=None, masked=True, *args, **kwargs):
        """
        Get the marginals vector of this Hic matrix.

        Like :func:`~RegionMatrixContainer.marginals`, but masks regions
        without contacts rather than regions marked as unmappable.

        :param key: Matrix selector, see :func:`~RegionMatrixContainer.matrix`
        :param masked: Use a numpy masked array to mask entries
                       of regions without contacts
        :param kwargs: Keyword arguments passed to :func:`~RegionPairsContainer.edges`
        """
        marginals = RegionMatrixContainer.marginals(self, key, False, *args, **kwargs)
        if masked:
            marginals = np.ma.masked_where(marginals == 0, marginals)
        return marginals

    def mappable(self, region=None):
        return np.asarray(self.marginals(key=region, masked=False) > 0)

    def bias_vector(self):
        try:
            node_annot = self.file.get_node('/', 'node_annot')
        except tables.NoSuchNodeError:
            return np.repeat(1., len(self.regions))

        bias = [row['bias'] for row in node_annot.iterrows()]
        if len(bias) == len(self.regions):
            return np.array(bias)
        else:
            return np.repeat(1., len(self.regions))


class HicEdgeFilter(with_metaclass(ABCMeta, MaskFilter)):
    """
    Abstract class that provides filtering functionality for the
    edges/contacts in a :class:`~Hic` object.

    Extends MaskFilter and overrides valid(self, row) to make
    :class:`~HicEdge` filtering more "natural".

    To create custom filters for the :class:`~Hic` object, extend this
    class and override the valid_edge(self, edge) method.
    valid_edge should return False for a specific :class:`~HicEdge` object
    if the object is supposed to be filtered/masked and True
    otherwise. See :class:`~DiagonalFilter` for an example.

    Pass a custom filter to the :func:`~Hic.filter` method in :class:`~Hic`
    to apply it.
    """

    def __init__(self, hic=None, mask=None):
        """
        Initialize HicEdgeFilter.

        :param mask: The Mask object that should be used to mask
                     filtered :class:`~HicEdge` objects. If None the default
                     Mask will be used.
        """
        super(HicEdgeFilter, self).__init__(mask)
        self._lazy_edge = LazyEdge(None)
        self._hic = hic

    @abstractmethod
    def valid_edge(self, edge):
        """
        Determine if a :class:`~HicEdge` object is valid or should
        be filtered.

        When implementing custom HicEdgeFilter this method must be
        overridden. It should return False for :class:`~HicEdge` objects that
        are to be fitered and True otherwise.

        Internally, the :class:`~Hic` object will iterate over all HicEdge
        instances to determine their validity on an individual
        basis.

        :param edge: A :class:`~HicEdge` object
        :return: True if :class:`~HicEdge` is valid, False otherwise
        """
        pass

    def set_hic_object(self, hic_object):
        """
        Set the :class:`~Hic` instance to be filtered by this
        HicEdgeFilter.

        Used internally by :class:`~Hic` instance.

        :param hic_object: :class:`~Hic` object
        """
        self._hic = hic_object

    def valid(self, row):
        """
        Map valid_edge to MaskFilter.valid(self, row).

        :param row: A pytables Table row.
        :return: The boolean value returned by valid_edge.
        """
        if self._hic is not None:
            edge = self._hic._row_to_edge(row, lazy_edge=self._lazy_edge)
        else:
            self._lazy_edge._row = row
            edge = self._lazy_edge
        return self.valid_edge(edge)


class DiagonalFilter(HicEdgeFilter):
    """
    Filter contacts in the diagonal of a :class:`~Hic` matrix.
    """
    def __init__(self, hic, distance=0, mask=None):
        """
        Initialize filter with chosen parameters.

        :param distance: Distance from the diagonal up to which
                         contacts will be filtered
        :param mask: Optional Mask object describing the mask
                     that is applied to filtered edges.
        """
        HicEdgeFilter.__init__(self, mask=mask)
        self._region_chromosome_ixs = None
        self.set_hic_object(hic)
        self.distance = distance

    def set_hic_object(self, hic_object):
        HicEdgeFilter.set_hic_object(self, hic_object)
        # region index -> chromosome index, so inter-chromosomal edges
        # between adjacent region indices are never treated as diagonal
        chromosome_ixs = {}
        self._region_chromosome_ixs = np.array([
            chromosome_ixs.setdefault(region.chromosome, len(chromosome_ixs))
            for region in hic_object.regions(lazy=True)
        ], dtype=np.int64)

    def valid_edge(self, edge):
        """
        Check if an edge is on (or near) the diagonal of the :class:`~Hic` matrix.
        """
        if self._region_chromosome_ixs[edge.source] != self._region_chromosome_ixs[edge.sink]:
            return True
        if abs(edge.source-edge.sink) <= self.distance:
            return False
        return True


class LowCoverageFilter(HicEdgeFilter):
    """
    Filter a :class:`~HicEdge` if it connects a region that
    does not have a contact count larger than a specified
    cutoff.

    If the cutoff is not provided, it is automatically
    chosen at 10% of the median contact count of all regions.
    """
    def __init__(self, hic_object, cutoff=None, rel_cutoff=None, mask=None):
        """
        Initialize filter with these settings.

        The cutoff can be provided in two ways:
        1. As an absolute threshold. Regions with contact count below this
        absolute threshold are filtered
        2. As a fraction relative to the median contact count of all regions.

        If both is supplied, whichever threshold is lower will be selected.

        :param hic_object: The :class:`~Hic` object that this
                           filter will be called on. Needed for
                           contact count calculation.
        :param rel_cutoff: A cutoff as a fraction (0-1) of the median contact count of all
                           regions. If cutoff and rel_cutoff are None, will be set to 10%
        :param cutoff: A cutoff in absolute contact counts (can be float) below
                       which regions are considered "low coverage"
        :param mask: Optional Mask object describing the mask
                     that is applied to filtered edges.
        """
        HicEdgeFilter.__init__(self, mask=mask)
        self.set_hic_object(hic_object)

        # raw coverage, independent of region flags (e.g. from an earlier balancing)
        self._marginals = hic_object.marginals(norm=False, masked=False, check_valid=False)
        if cutoff is None and rel_cutoff is None:
            rel_cutoff = 0.1
            logger.info("Using default 10 percent relative coverage as cutoff")

        if cutoff is not None and rel_cutoff is not None:
            cutoff = min(cutoff, self.calculate_cutoffs(rel_cutoff)[0])
        elif rel_cutoff is not None:
            cutoff = self.calculate_cutoffs(rel_cutoff)[0]
        logger.info("Final absolute cutoff threshold is {:.4}".format(float(cutoff)))

        self._regions_to_mask = set()
        for i, contacts in enumerate(self._marginals):
            if contacts < cutoff:
                self._regions_to_mask.add(i)
        logger.info("Selected a total of {} ({:.1%}) regions to be masked".format(
            len(self._regions_to_mask), len(self._regions_to_mask)/len(hic_object.regions)))

    def calculate_cutoffs(self, fraction_threshold=0.05):
        lower = np.nanmedian(self._marginals[self._marginals > 0])*fraction_threshold
        upper = np.nanmedian(self._marginals[self._marginals > 0])+lower
        return lower, upper

    def valid_edge(self, edge):
        """
        Check if an edge falls into a low-coverage region.
        """
        if edge.source in self._regions_to_mask:
            return False
        if edge.sink in self._regions_to_mask:
            return False
        return True


def ice_balancing(hic, tolerance=1e-2, max_iterations=500, whole_matrix=True,
                  inter_chromosomal=True, intra_chromosomal=True, restore_coverage=False,
                  sqrt=True):
    """
    Apply ICE balancing to Hi-C matrices.

    Iteratively calculates and divides by the matrix margins.

    :param hic: Hi-C object
    :param tolerance: Error tolerance (marginal error)
    :param max_iterations: Maximum number of iterations to perform
                           to achieve error tolerance
    :param whole_matrix: Correct the whole matrix at once.
                         Default is to correct each chromosome individually.
    :param inter_chromosomal: Include inter-chromosomal contacts in balancing (only whole matrix)
    :param intra_chromosomal: Include intra-chromosomal contacts in balancing (only whole matrix)
    :param restore_coverage: Restore the matrix to its original coverage after balancing,
                             i.e. the sum of contacts in the matrix after balancing remains
                             (roughly) the same
    :return: bias vector
    """
    logger.info("Starting ICE matrix balancing")

    # Stored region flags (e.g. from an earlier balancing) are not used:
    # all unmasked raw contacts take part, and regions without contacts get bias 0.
    if not whole_matrix:
        bias_vectors = []
        for chromosome in hic.chromosomes():
            logger.debug("Chromosome {}".format(chromosome))
            region_converter = dict()
            for i, region in enumerate(hic.regions(chromosome)):
                region_converter[region.ix] = i

            edges = []
            for e in hic.edges_dict((chromosome, chromosome), lazy=True, norm=False):
                source, sink, weight = e['source'], e['sink'], e['weight']
                edges.append([region_converter[source], region_converter[sink], weight])

            bias_vector = _ice_bias_vector(edges, len(region_converter), tolerance=tolerance,
                                           max_iterations=max_iterations, sqrt=sqrt,
                                           restore_coverage=restore_coverage)
            if bias_vector is None:
                warnings.warn("Chromosome {} has no valid edges, skipping normalisation!".format(chromosome))
                bias_vector = np.ones(len(region_converter))
            bias_vectors.append(bias_vector)
        logger.info("Done.")
        logger.info("Adding bias vector...")
        bias_vector = np.concatenate(bias_vectors)

        logger.info("Done.")
    else:
        logger.info("Collecting edges")
        edges = []
        for e in hic.edges(norm=False, lazy=True, check_valid=False,
                           intra_chromosomal=intra_chromosomal,
                           inter_chromosomal=inter_chromosomal):
            edges.append([e.source, e.sink, e.weight])

        logger.info("Starting iterations")
        bias_vector = _ice_bias_vector(edges, len(hic.regions), tolerance=tolerance,
                                       max_iterations=max_iterations, sqrt=sqrt,
                                       restore_coverage=restore_coverage)
        if bias_vector is None:
            warnings.warn("Matrix has no valid edges, skipping normalisation!")
            bias_vector = np.ones(len(hic.regions))

    with np.errstate(divide='ignore'):
        bias_vector = 1/bias_vector
    bias_vector[~np.isfinite(bias_vector)] = 0

    hic.region_data('bias', bias_vector)
    return bias_vector


def _ice_bias_vector(edges, n, tolerance=1e-2, max_iterations=500, sqrt=True,
                     restore_coverage=False):
    """
    Iterative correction of a list of [source, sink, weight] edges with
    region indices 0..n-1.

    :param sqrt: If True, divide by the square root of the marginals in each
                 iteration (ICE), otherwise by the marginals scaled to the mean
                 marginal (vanilla coverage)
    :return: the product of the correction factors per region (the inverse of
             the bias), or None if the edges have no non-zero weight
    """
    edges = [list(edge) for edge in edges]
    marginals = np.zeros(n, dtype='float64')
    for source, sink, weight in edges:
        marginals[source] += weight
        if source != sink:
            marginals[sink] += weight

    total_weight = np.sum(marginals)
    n_regions = np.count_nonzero(marginals)
    if n_regions == 0:
        return None

    bias_vector = np.ones(n, dtype='float64')
    marginal_error = tolerance + 1
    current_iteration = 0
    while marginal_error > tolerance and current_iteration < max_iterations:
        m = np.zeros(n, dtype='float64')
        for source, sink, weight in edges:
            m[source] += weight
            if source != sink:
                m[sink] += weight

        marginal_error = _marginal_error(m)

        if sqrt:
            factors = np.sqrt(m)
        else:
            # multiply with constant factor so marginals are 1
            factors = m * np.sqrt(np.sum(m) / n_regions) / np.mean(m[m != 0])

        bias_vector *= factors

        for edge in edges:
            source, sink = edge[0], edge[1]
            if factors[source] == 0 or factors[sink] == 0:
                edge[2] = 0
            else:
                edge[2] = edge[2] / factors[source] / factors[sink]

        current_iteration += 1
        logger.debug("Iteration: %d, error: %lf" % (current_iteration, marginal_error))

    if restore_coverage:
        # the corrected matrix has n_regions rows summing to 1
        bias_vector = bias_vector / np.sqrt(total_weight / n_regions)

    return bias_vector


def _marginal_error(marginals, percentile=99.9):
    marginals = marginals[marginals != 0]
    error = np.percentile(np.abs(marginals - marginals.mean()), percentile)
    return error / marginals.mean()


def vanilla_coverage_norm(*args, **kwargs):
    """
    Apply vanilla coverage normalisation to Hi-C matrices.

    Identical to ice_balancing with max_iterations set to 1 and sqrt to False.

    :param args: see ice_balancing
    :param kwargs: ice_balancing
    :return: bias vector (numpy)
    """
    kwargs['max_iterations'] = 1
    kwargs['sqrt'] = False
    return ice_balancing(*args, **kwargs)


def sqrt_vanilla_coverage_norm(*args, **kwargs):
    """
    Apply vanilla coverage normalisation to Hi-C matrices with sqrt bias vectors.

    Identical to ice_balancing with max_iterations set to 1.

    :param args: see ice_balancing
    :param kwargs: ice_balancing
    :return: bias vector (numpy)
    """
    kwargs['max_iterations'] = 1
    return ice_balancing(*args, **kwargs)


def _kr_edge_source(hic):
    """
    What :func:`~_sparse_contact_matrix` needs to read the contacts of hic
    from its edge tables.

    :return: tuple (codes, names, weight_field), see :func:`~_region_arrays`,
             or None if hic is not a FAN-C matrix with partitioned edge tables
             and chromosomes in consecutive regions
    """
    if not isinstance(hic, RegionMatrixTable) or getattr(hic, '_partition_breaks', None) is None:
        return None
    codes, names, contiguous, _, _ = _region_arrays(hic)
    if not contiguous:
        return None
    weight_field = getattr(hic, '_default_score_field', None) or 'weight'
    return codes, names, weight_field


def _sparse_contact_matrix(hic, start, end, weight_field, codes=None,
                           intra_chromosomal=True, inter_chromosomal=True):
    """
    Raw contacts of the regions start..end-1 as a symmetric sparse matrix.

    Holds the same values as the dense matrix
    :code:`hic.matrix(key, norm=False, mask=False, check_valid=False)` for
    those regions: the stored weights of all unmasked edges, in both
    triangles. Read from the edge tables of the partitions of the regions.

    :param codes: chromosome code of every region (see :func:`~_region_arrays`),
                  needed only to drop intra- or inter-chromosomal contacts
    :return: :class:`scipy.sparse.csr_matrix` (end - start square), or None
             if an edge table has no numeric weight column
    """
    n = end - start
    rows, cols, data = [], [], []
    if n > 0:
        first, last = hic._get_partition_ix(start), hic._get_partition_ix(end - 1)
        for source_partition in range(first, last + 1):
            for sink_partition in range(source_partition, last + 1):
                try:
                    edge_table = hic._edge_table(source_partition, sink_partition, create_if_missing=False)
                except ValueError:
                    continue
                if weight_field not in edge_table.colnames or \
                        not np.issubdtype(edge_table.coldtypes[weight_field], np.number):
                    return None
                unmasked = edge_table.col(edge_table._mask_field) == 0
                sources = edge_table.col('source')[unmasked].astype(np.int64)
                sinks = edge_table.col('sink')[unmasked].astype(np.int64)
                weights = edge_table.col(weight_field)[unmasked].astype(np.float64)

                keep = (start <= sources) & (sources < end) & (start <= sinks) & (sinks < end)
                if not (intra_chromosomal and inter_chromosomal):
                    same_chromosome = codes[sources] == codes[sinks]
                    if not intra_chromosomal:
                        keep &= ~same_chromosome
                    if not inter_chromosomal:
                        keep &= same_chromosome
                sources, sinks, weights = sources[keep] - start, sinks[keep] - start, weights[keep]

                off_diagonal = sources != sinks
                rows += [sources, sinks[off_diagonal]]
                cols += [sinks, sources[off_diagonal]]
                data += [weights, weights[off_diagonal]]

    if rows:
        rows, cols, data = np.concatenate(rows), np.concatenate(cols), np.concatenate(data)
    else:
        rows = cols = np.zeros(0, dtype=np.int64)
        data = np.zeros(0, dtype=np.float64)
    return csr_matrix((data, (rows, cols)), shape=(n, n))


def kr_balancing(hic, whole_matrix=True, intra_chromosomal=True, inter_chromosomal=True,
                 restore_coverage=False):
    """
    Knight-Ruiz matrix balancing.

    For FAN-C matrices, the contacts are read from the edge tables into a
    sparse matrix (per chromosome, or of the whole genome), so memory and
    time scale with the number of contacts. Other matrices are balanced as
    dense numpy arrays.

    :return: bias vector (numpy), also stored as the 'bias' region field
    """
    # Stored region flags (e.g. from an earlier balancing) are not used:
    # all unmasked raw contacts take part, and sparse rows are removed by correct_matrix.
    source = _kr_edge_source(hic)
    if source is not None:
        codes, names, weight_field = source
        chromosome_ranges = {}
        for code, name in enumerate(names):
            ixs = np.flatnonzero(codes == code)
            chromosome_ranges[name] = (int(ixs[0]), int(ixs[-1]) + 1)
        n = len(codes)

    def sparse_matrix(start, end, **kwargs):
        if source is None:
            return None
        return _sparse_contact_matrix(hic, start, end, weight_field, codes=codes, **kwargs)

    if not whole_matrix:
        bias_vectors = []
        for chromosome in hic.chromosomes():
            m = None
            if source is not None and chromosome in chromosome_ranges:
                m = sparse_matrix(*chromosome_ranges[chromosome])
            if m is None:
                m = np.array(hic.matrix((chromosome, chromosome), norm=False, mask=False, check_valid=False))
            bias_vectors.append(_kr_bias_vector(m, restore_coverage=restore_coverage))
        bias_vector = np.concatenate(bias_vectors)
    else:
        logger.debug("Fetching whole genome matrix")
        m = sparse_matrix(0, n, intra_chromosomal=intra_chromosomal,
                          inter_chromosomal=inter_chromosomal) if source is not None else None
        if m is None:
            m = np.array(hic.matrix(norm=False, mask=False, check_valid=False))
            cb = hic.chromosome_bins
            if not intra_chromosomal:
                for chromosome, bins in cb.items():
                    m[bins[0]:bins[1], bins[0]:bins[1]] = 0
            if not inter_chromosomal:
                for chromosome, bins in cb.items():
                    m[0:bins[0], bins[0]:bins[1]] = 0
                    m[bins[1]:, bins[0]:bins[1]] = 0

        bias_vector = _kr_bias_vector(m, restore_coverage=restore_coverage)

    hic.region_data('bias', bias_vector)
    return bias_vector


def _remove_sparse_rows(m, cutoff=None):
    """
    :func:`~fanc.tools.matrix.remove_sparse_rows` for dense and
    :mod:`scipy.sparse` matrices.
    """
    if not issparse(m):
        return remove_sparse_rows(m, cutoff=cutoff)

    s = np.asarray(m.sum(axis=0)).ravel()
    if cutoff is None:
        cutoff = min(s)
    idxs = np.where(s <= cutoff)[0]
    keep = np.ones(m.shape[0], dtype=bool)
    keep[idxs] = False
    m = m.tocsr()
    return m[keep][:, keep], idxs


def _kr_reduced(m, max_attempts=50):
    """
    Remove zero rows from m, then sparsest rows until KR balancing converges.

    :param m: square dense or :mod:`scipy.sparse` matrix
    :return: tuple (reduced matrix, bias vector of the reduced matrix,
             list of the index arrays removed in each round)
    """
    # remove zero-sum rows
    removed_rows = []
    m_nonzero, ixs = _remove_sparse_rows(m, cutoff=0)
    removed_rows.append(ixs)

    has_errors = True
    iterations = 0
    x = None
    while has_errors:
        has_errors = False

        try:
            x = get_bias_vector(m_nonzero)
        except ValueError as e:
            logger.debug("Matrix balancing failed (this can happen!), \
                          removing sparsest rows to try again. Error: \
                          %s" % str(e))
            m_nonzero, ixs = _remove_sparse_rows(m_nonzero)
            removed_rows.append(ixs)
            has_errors = True

        iterations += 1
        if iterations > max_attempts:
            raise RuntimeError("Exceeded maximum attempts (%d)" % max_attempts)

    return m_nonzero, x, removed_rows


def _kr_bias_vector(m, max_attempts=50, restore_coverage=False):
    """
    KR bias vector of a dense or :mod:`scipy.sparse` matrix; the same as the
    bias vector of :func:`~correct_matrix`, without the corrected matrix.
    """
    m_nonzero, x, removed_rows = _kr_reduced(m, max_attempts=max_attempts)
    if restore_coverage:
        x = x*np.sqrt(m_nonzero.sum()/m_nonzero.shape[0])
    return restore_sparse_rows(x, removed_rows)


def correct_matrix(m, max_attempts=50, restore_coverage=False):
    m_nonzero, x, removed_rows = _kr_reduced(m, max_attempts=max_attempts)

    if restore_coverage:
        x = x*np.sqrt(np.sum(m_nonzero)/m_nonzero.shape[0])

    logger.debug("Applying bias vector")
    m_nonzero = x*m_nonzero*x[:, np.newaxis]

    logger.debug(removed_rows)
    logger.debug("Restoring {} sets ({} total) sparse rows.".format(
        len(removed_rows), sum(len(x) for x in removed_rows)))
    # restore zero rows
    m_nonzero = restore_sparse_rows(m_nonzero, removed_rows)
    x = restore_sparse_rows(x, removed_rows)

    return m_nonzero, x


def get_bias_vector(A, x0=None, tol=1e-06, delta=0.1, Delta=3, fl=0, high_precision=False, outer_limit=300):
    logger.debug("Starting matrix balancing")

    with warnings.catch_warnings():
        warnings.filterwarnings('error')

        try:
            # basic variables
            # n=size_(A,1)
            if issparse(A):
                # only matrix-vector products are needed: keep it sparse
                A = A.tocsr()
                if high_precision and hasattr(np, 'float128'):
                    A = A.astype(np.float128)
            elif not isinstance(A, np.ndarray):
                try:
                    if high_precision:
                        A = np.array(A, dtype=np.float128)
                    else:
                        A = np.array(A)
                except AttributeError:
                    A = np.array(A)
            n = A.shape[0]
            # e=ones_(n,1)
            try:
                if high_precision:
                    e = np.ones(n, dtype=np.float128)
                else:
                    e = np.ones(n)
            except AttributeError:
                e = np.ones(n)

            if x0 is None:
                try:
                    if high_precision:
                        x0 = np.ones(n, np.float128)
                    else:
                        x0 = np.ones(n)
                except AttributeError:
                    x0 = np.ones(n)
            else:
                try:
                    if high_precision:
                        x0 = np.array(x0, np.float128)
                    else:
                        x0 = np.array(x0)
                except AttributeError:
                    x0 = np.array(x0)
            res = np.array([])
            g = 0.9
            etamax = 0.1
            eta = etamax
            stop_tol = tol * 0.5
            x = x0.copy()
            rt = tol ** 2
            # v=x.dot((A * x))
            v = x*A.dot(x)
            rk = 1 - v
            # rho_km1=rk.T * rk
            rho_km1 = rk.T.dot(rk)
            rout = rho_km1
            rho_km2 = rho_km1
            rold = rout
            MVP = 0
            i = 0

            n_iterations_outer = 0
            while rout > rt:
                n_iterations_outer += 1

                if n_iterations_outer > outer_limit:
                    raise ValueError("Number of iterations has exceeded the limit (%d)." % outer_limit)

                i += 1
                k = 0
                y = e.copy()
                innertol = max(eta ** 2 * rout, rt)
                n_iterations_inner = 0
                while rho_km1 > innertol:
                    n_iterations_inner += 1

                    k += 1
                    if k == 1:
                        try:
                            Z = rk / v
                        except Warning:
                            raise ValueError("v=0; Remove zero or sparse rows")
                        p = Z.copy()
                        rho_km1 = rk.T.dot(Z)
                    else:
                        beta = rho_km1 / rho_km2
                        p = Z + beta * p
                    # w = x.*(A*(x.*p)) + v.*p;
                    w = x*A.dot(x*p) + v*p
                    alpha = rho_km1 / p.T.dot(w)
                    ap = alpha * p
                    ynew = y + ap
                    if min(ynew) <= delta:
                        if delta == 0:
                            break
                        ind = np.where(ap < 0)[0]
                        # gamma = min((delta  - y(ind))./ap(ind));
                        gamma = min((delta-y[ind])/ap[ind])
                        y = y + gamma * ap
                        break
                    if max(ynew) >= Delta:
                        ind = np.where(ynew > Delta)[0]
                        gamma = min((Delta-y[ind])/ap[ind])
                        y = y + gamma * ap
                        break
                    y = ynew.copy()
                    rk = rk - alpha * w
                    rho_km2 = rho_km1.copy()
                    Z = rk / v
                    rho_km1 = rk.T.dot(Z)

                try:
                    x = x*y
                except Warning:
                    raise ValueError("Value in x or y too small to represent numerically. Try removing sparse rows")

                v = x*A.dot(x)
                rk = 1 - v
                rho_km1 = rk.T.dot(rk)
                rout = rho_km1.copy()
                MVP = MVP + k + 1
                rat = rout / rold
                rold = rout.copy()
                res_norm = np.sqrt(rout)
                eta_o = eta
                eta = g * rat
                if g * eta_o ** 2 > 0.1:
                    eta = max(eta, g * eta_o ** 2)
                eta = max(min(eta, etamax), stop_tol / res_norm)
                if fl == 1:
                    res = np.append(res, res_norm)

            logger.debug("Matrix-vector products = %d\n" % MVP)
            logger.debug("Outer iterations: %d" % n_iterations_outer)
        except Warning as e:
            logger.error(str(e))
            raise ValueError("Generic catch all warnings")

    return x
