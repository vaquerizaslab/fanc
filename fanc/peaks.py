from __future__ import division
import os
import multiprocessing as mp
from .config import config
from abc import abstractmethod, ABCMeta
import numpy as np
from scipy.stats import poisson
from collections import defaultdict, OrderedDict
import tables as t
from genomic_regions import GenomicRegion
from .matrix import RegionMatrixTable, Edge, LazyEdge
from .regions import all_regions
from .general import MaskFilter
import msgpack
import msgpack_numpy
import math
import pandas as pd
from .tools.general import RareUpdateProgressBar
import warnings
from future.utils import with_metaclass
import logging
logger = logging.getLogger(__name__)


msgpack_numpy.patch()

_NEIGHBOURHOODS = ('ll', 'h', 'v', 'd')

# rows read and written at once when assigning FDRs
_FDR_CHUNK_SIZE = 1000000

_gridmap_module = None


def _load_gridmap():
    """
    Import gridmap on demand. It is only needed to submit peak calling jobs
    to a grid engine cluster, and importing it changes environment
    variables of the current process.

    :return: the gridmap module, or None if it cannot be imported
    """
    global _gridmap_module
    if _gridmap_module is None:
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                os.environ["CREATE_PLOTS"] = "0"  # prevent gridmap from overriding the matplotlib backend
                gridmap_logger = logging.getLogger('gridmap.conf')
                gridmap_logger.disabled = True  # shut gridmap up about not having drmaa available
                import gridmap
                gridmap_logger.disabled = False

            # prepare environment for better success rate
            os.environ.setdefault('MAX_TIME_BETWEEN_HEARTBEATS', '600')
            os.environ.setdefault('SEND_ERROR_MAIL', '0')
            os.environ.setdefault('MAX_IDLE_HEARTBEATS', '20')
            os.environ.setdefault('IDLE_THRESHOLD', '0.5')
            _gridmap_module = gridmap
        except ImportError:
            _gridmap_module = False
    return _gridmap_module or None


class PeakInfo(RegionMatrixTable):
    """
    General-purpose class for recording peaks in Hic (and similar) data.

    A peak has the following information:
    source, sink: coordinates of the highest peak pixel in the Hi-C matrix
    weight: (normalised) value of the highest peak pixel
    uncorrected: observed (raw) value of the highest peak pixel
    expected_local: donut expected value of the highest peak pixel
    oe: weight / expected_local (NaN if the expected value is 0)
    p_value: donut FDR of the highest peak pixel
    q_value_sum: sum of the four neighbourhood FDRs of the highest peak pixel
    x, y: coordinates of the peak centroid, if it is larger than one pixel
    radius: radius of the peak, expressed in bins (can be converted to base pairs)
    merged_pixels: number of pixels merged into this peak
    """

    _classid = 'PEAKINFO'

    def __init__(self, file_name=None, mode='a', tmpdir=None,
                 _table_name_regions='regions', _table_name_peaks='edges'):
        """
        Initialize a PeakInfo object.

        :param file_name: If None, will create a working file in memory. If path to an
                          existing peak info file, will load its information. If path
                          to a non-existent file will create the file.
        :param mode: File mode, use 'a' for append, 'r' for read, and 'w' for write
        :param _table_name_regions: Internal, controls name of the region PyTables table
        :param _table_name_peaks: Internal, controls name of the peak PyTables table
        """
        additional_fields = {
            'weight': t.Float32Col(pos=2),
            'uncorrected': t.Int32Col(pos=3),
            'expected_local': t.Float32Col(pos=4),
            'oe': t.Float32Col(pos=5),
            'p_value': t.Float32Col(pos=6),
            'q_value_sum': t.Float32Col(pos=7),
            'x': t.Float32Col(pos=8),
            'y': t.Float32Col(pos=9),
            'radius': t.Float32Col(pos=10),
            'merged_pixels': t.Int32Col(pos=11),
        }

        RegionMatrixTable.__init__(self, file_name, mode=mode, tmpdir=tmpdir,
                                   additional_edge_fields=additional_fields,
                                   _table_name_regions=_table_name_regions,
                                   _table_name_edges=_table_name_peaks)

        self.peak_table = self._edges

    def _row_to_edge(self, row, lazy_edge=None, distances_in_bp=False, region_lookup=None, **kwargs):
        if distances_in_bp:
            bin_size = self.bin_size
        else:
            bin_size = 1

        if lazy_edge is None:
            source = row["source"]
            sink = row["sink"]
            d = dict()
            for field in self.field_names:
                if field != 'source' and field != 'sink':
                    value = row[field]
                    value = value.decode() if isinstance(value, bytes) else value
                    if field in ('x', 'y', 'radius'):
                        d[field] = value * bin_size
                    else:
                        d[field] = value

            if region_lookup is not None:
                source_node = region_lookup[source]
                sink_node = region_lookup[sink]
            else:
                source_node = self.regions[source]
                sink_node = self.regions[sink]
            return Peak(source_node, sink_node, **d)

        lazy_edge._row = row
        return lazy_edge

    def peaks(self, distances_in_bp=False, lazy=False):
        return self.edges(lazy=lazy, distances_in_bp=distances_in_bp)

    def _lazy_peak(self, lazy, lazy_edge, distances_in_bp=False):
        """
        Lazy peak object to use for iteration: the one supplied, or a new
        :class:`~LazyPeak` that reports x, y, and radius in base pairs if requested.
        """
        if not lazy:
            return None
        if lazy_edge is not None:
            return lazy_edge
        return LazyPeak(None, self._regions, bin_size=self.bin_size if distances_in_bp else 1)

    def _edges_subset(self, key=None, row_regions=None, col_regions=None,
                      lazy=False, lazy_edge=None, *args, **kwargs):
        lazy_edge = self._lazy_peak(lazy, lazy_edge, kwargs.get('distances_in_bp', False))
        return RegionMatrixTable._edges_subset(self, key=key, row_regions=row_regions,
                                               col_regions=col_regions, lazy=lazy,
                                               lazy_edge=lazy_edge, *args, **kwargs)

    def _edges_iter(self, lazy=False, lazy_edge=None, *args, **kwargs):
        lazy_edge = self._lazy_peak(lazy, lazy_edge, kwargs.get('distances_in_bp', False))
        return RegionMatrixTable._edges_iter(self, lazy=lazy,
                                             lazy_edge=lazy_edge,
                                             *args, **kwargs)

    def __iter__(self):
        return self.peaks()

    def filter_rao(self, queue=False):
        """
        Convenience function that applies a :class:`~RaoMergedPeakFilter`.

        :param queue: If True, filter will be queued and can be executed
                      along with other queued filters using
                      run_queued_filters
        """
        mask = self.add_mask_description('rao', 'Mask singlet peaks with a q-value sum > .02')
        rao_filter = RaoMergedPeakFilter(mask=mask)
        self.filter(rao_filter, queue)

    def to_bedpe(self, file_name, anchor_radius=True, score_field='q_value_sum', name_field=None):
        regions = list(self.regions)
        with open(file_name, 'w') as f:
            for peak in self.peaks(lazy=True, distances_in_bp=True):
                r1 = regions[peak.source]
                r2 = regions[peak.sink]
                if score_field is not None:
                    score = getattr(peak, score_field)
                else:
                    score = '.'
                if name_field is not None:
                    name = getattr(peak, name_field)
                else:
                    name = '.'

                if anchor_radius:
                    r = peak.radius
                    start1 = r1.start - r
                    end1 = r1.end + r
                    start2 = r2.start - r
                    end2 = r2.end + r
                else:
                    start1 = r1.start
                    end1 = r1.end
                    start2 = r2.start
                    end2 = r2.end

                # FAN-C regions are 1-based, BEDPE is 0-based
                f.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(
                    r1.chromosome, max(0, int(start1) - 1), int(end1),
                    r2.chromosome, max(0, int(start2) - 1), int(end2),
                    name, score
                ))


class RaoPeakInfo(RegionMatrixTable):
    """
    Information about peaks called by :class:`~RaoPeakCaller`.

    A peak has the following information:

    source, sink: coordinates of the highest peak pixel in the Hi-C matrix
    weight: normalised value of the pixel
    uncorrected: observed (raw) value of the pixel
    w: neighbourhood width used for the expected values
    p: peak width
    ll_sum: raw contacts in the lower-left neighbourhood
    e_ll: expected value of the peak given its lower-left neighborhood
    e_h: expected value of the peak given its horizontal neighborhood
    e_v: expected value of the peak given its vertical neighborhood
    e_d: expected value of the peak given its surrounding (donut) neighborhood
    oe_ll, oe_h, oe_v, oe_d: weight / expected value (NaN if the expected value is 0)
    mappability_ll, ...: mappable fraction of each neighbourhood
    e_ll_chunk: "lambda-chunk" this peak falls into given its 'll' neighborhood
    e_h_chunk: "lambda-chunk" this peak falls into given its 'h' neighborhood
    e_v_chunk: "lambda-chunk" this peak falls into given its 'v' neighborhood
    e_d_chunk: "lambda-chunk" this peak falls into given its 'd' neighborhood
    fdr_ll: FDR of the peak given its lower-left neighborhood
    fdr_h: FDR of the peak given its horizontal neighborhood
    fdr_v: FDR of the peak given its vertical neighborhood
    fdr_d: FDR of the peak given its surrounding (donut) neighborhood

    For more information about neighborhoods and peak information,
    see :class:`~RaoPeakCaller`.
    """

    _classid = 'RAOPEAKINFO'

    def __init__(self, file_name=None, mode='a', tmpdir=None,
                 _table_name_regions='regions', _table_name_peaks='edges'):
        """
        Initialize a RaoPeakInfo object.

        :param file_name: If None, will create a working file in memory. If path to an
                          existing peak info file, will load its information. If path
                          to a non-existent file will create the file.
        :param mode: File mode, use 'a' for append, 'r' for read, and 'w' for write
        :param _table_name_regions: Internal, controls name of the region PyTables table
        :param _table_name_peaks: Internal, controls name of the peak PyTables table
        """

        additional_fields = {
            'source': t.Int32Col(pos=0),
            'sink': t.Int32Col(pos=1),
            'weight': t.Float32Col(pos=2),
            'uncorrected': t.Int32Col(pos=3),
            'w': t.Int32Col(pos=4),
            'p': t.Int32Col(pos=5),
            'e_ll': t.Float32Col(pos=6, dflt=1.0),
            'e_h': t.Float32Col(pos=7, dflt=1.0),
            'e_v': t.Float32Col(pos=8, dflt=1.0),
            'e_d': t.Float32Col(pos=9, dflt=1.0),
            'oe_ll': t.Float32Col(pos=10, dflt=1.0),
            'oe_h': t.Float32Col(pos=11, dflt=1.0),
            'oe_v': t.Float32Col(pos=12, dflt=1.0),
            'oe_d': t.Float32Col(pos=13, dflt=1.0),
            'mappability_ll': t.Float32Col(pos=14, dflt=1.0),
            'mappability_h': t.Float32Col(pos=15, dflt=1.0),
            'mappability_v': t.Float32Col(pos=16, dflt=1.0),
            'mappability_d': t.Float32Col(pos=17, dflt=1.0),
            'fdr_ll': t.Float32Col(pos=18, dflt=1.0),
            'fdr_h': t.Float32Col(pos=19, dflt=1.0),
            'fdr_v': t.Float32Col(pos=20, dflt=1.0),
            'fdr_d': t.Float32Col(pos=21, dflt=1.0),
            'e_ll_chunk': t.Int32Col(pos=22, dflt=1),
            'e_h_chunk': t.Int32Col(pos=23, dflt=1),
            'e_v_chunk': t.Int32Col(pos=24, dflt=1),
            'e_d_chunk': t.Int32Col(pos=25, dflt=1),
            'll_sum': t.Int32Col(pos=26, dflt=0),
        }

        RegionMatrixTable.__init__(self, file_name, mode=mode, tmpdir=tmpdir,
                                   additional_edge_fields=additional_fields,
                                   _table_name_regions=_table_name_regions,
                                   _table_name_edges=_table_name_peaks)

        self.peak_table = self._edges

    def peaks(self, lazy=False, auto_update=True, **kwargs):
        return self.edges(lazy=lazy, auto_update=auto_update, **kwargs)

    def peaks_sorted(self, sortby, reverse=False, **kwargs):
        """
        Peaks sorted by a field.

        :param sortby: Name of the field to sort by, e.g. 'fdr_d'
        :param reverse: Sort in descending order
        :param kwargs: Passed to :func:`~RaoPeakInfo.peaks`. Sorted peaks
                       are always returned as (non-lazy) :class:`~Peak` objects.
        :return: list of peaks
        """
        kwargs['lazy'] = False
        return sorted(self.peaks(**kwargs), key=lambda peak: getattr(peak, sortby), reverse=reverse)

    def __iter__(self):
        return self.peaks()

    def filter_fdr(self, fdr_cutoff, queue=False):
        """
        Convenience function that applies a :class:`~FdrPeakFilter`.

        :param fdr_cutoff: The false-discovery rate of every neighborhood enrichment
                           must be lower or equal to this threshold
        :param queue: If True, filter will be queued and can be executed
                      along with other queued filters using
                      run_queued_filters
        """
        mask = self.add_mask_description('fdr', 'Mask peaks with an FDR higher than %e' % fdr_cutoff)
        fdr_filter = FdrPeakFilter(fdr_cutoff=fdr_cutoff, mask=mask)
        self.filter(fdr_filter, queue)

    def filter_observed(self, cutoff, queue=False):
        """
        Convenience function that applies a :class:`~ObservedPeakFilter`.

        :param cutoff: Minimum observed value
        :param queue: If True, filter will be queued and can be executed
                      along with other queued filters using
                      run_queued_filters
        """
        mask = self.add_mask_description('observed', 'Mask peaks with an observed value lower than %e' % cutoff)
        observed_filter = ObservedPeakFilter(cutoff=cutoff, mask=mask)
        self.filter(observed_filter, queue)

    def filter_mappability(self, cutoff, queue=False):
        """
        Convenience function that applies a :class:`~MappabilityPeakFilter`.

        :param cutoff: Minimum mappability (fraction of 1)
        :param queue: If True, filter will be queued and can be executed
                      along with other queued filters using
                      run_queued_filters
        """
        mask = self.add_mask_description('mappability',
                                         'Mask peaks with a mappability lower than %e' % cutoff)
        mappability_filter = MappabilityPeakFilter(mappability_cutoff=cutoff, mask=mask)
        self.filter(mappability_filter, queue)

    def filter_enrichment(self, enrichment_ll_cutoff=1.0, enrichment_h_cutoff=1.0,
                          enrichment_v_cutoff=1.0, enrichment_d_cutoff=1.0, queue=False):
        """
        Convenience function that applies a :class:`~EnrichmentPeakFilter`.

        :param queue: If True, filter will be queued and can be executed
                      along with other queued filters using
                      run_queued_filters
        """
        mask = self.add_mask_description('o/e', 'Mask peaks with a low observed/expected ratio')
        enrichment_filter = EnrichmentPeakFilter(enrichment_ll_cutoff=enrichment_ll_cutoff,
                                                 enrichment_h_cutoff=enrichment_h_cutoff,
                                                 enrichment_v_cutoff=enrichment_v_cutoff,
                                                 enrichment_d_cutoff=enrichment_d_cutoff,
                                                 mask=mask)
        self.filter(enrichment_filter, queue)

    def filter_rao(self, queue=False):
        """
        Convenience function that applies all filters Rao et al. (2014) do.

        :param queue: If True, filter will be queued and can be executed
                      along with other queued filters using
                      run_queued_filters
        """
        mask = self.add_mask_description('rao', 'Mask peaks that do not pass the RaoPeakFilter')
        rao_filter = RaoPeakFilter(mask=mask)
        self.filter(rao_filter, queue)

    @staticmethod
    def _euclidian_distance(x1, y1, x2, y2):
        """
        Determine the 2D euclidian distance between two points.
        """
        return math.sqrt((x1-x2)**2+(y1-y2)**2)

    @staticmethod
    def _centroid_and_radius(peak_list):
        """
        Determine the centroid coordinates and radius of list of peaks.
        """
        x = 0
        y = 0
        for peak in peak_list:
            x += peak.source
            y += peak.sink

        if len(peak_list) > 0:
            x /= len(peak_list)
            y /= len(peak_list)

        radius = 0
        for peak in peak_list:
            distance = RaoPeakInfo._euclidian_distance(x, y, peak.source, peak.sink)
            if distance > radius:
                radius = distance
        return x, y, radius

    @staticmethod
    def _merge_pixels(sources, sinks, max_distance):
        """
        Group pixels into peaks.

        Pixels must be sorted by priority (highest weight first). The
        highest remaining pixel seeds a peak, which repeatedly takes up
        the remaining pixel closest to its centroid while that pixel is
        within max_distance + radius of the centroid. Ties are resolved
        by priority.

        :param sources: array of pixel row indices (bins)
        :param sinks: array of pixel column indices (bins)
        :param max_distance: maximum distance in bins
        :return: list of index arrays, one per peak; the first index is the seed
        """
        sources = np.asarray(sources, dtype=float)
        sinks = np.asarray(sinks, dtype=float)
        remaining = np.ones(len(sources), dtype=bool)
        groups = []
        for seed in range(len(sources)):
            if not remaining[seed]:
                continue
            remaining[seed] = False
            members = [seed]
            x, y, radius = sources[seed], sinks[seed], 0.
            candidates = np.nonzero(remaining)[0]
            while len(candidates) > 0:
                distances = np.hypot(sources[candidates] - x, sinks[candidates] - y)
                closest = np.argmin(distances)
                if distances[closest] > max_distance + radius:
                    break
                members.append(candidates[closest])
                remaining[candidates[closest]] = False
                candidates = np.delete(candidates, closest)
                x = sources[members].mean()
                y = sinks[members].mean()
                radius = np.hypot(sources[members] - x, sinks[members] - y).max()
            groups.append(np.array(members))
        return groups

    def merged_peaks(self, file_name=None, euclidian_distance=20000):
        """
        Merge spatially proximal peaks.

        Starting from the highest remaining pixel, a peak takes up the
        closest remaining pixel as long as it is within euclidian_distance
        plus the peak's radius of the peak's centroid. The merged peak
        reports the values of its highest pixel, the centroid (x, y), the
        radius and the number of merged pixels.

        :param file_name: Optional file to save merged peak info to.
        :param euclidian_distance: Maximal distance in base pairs to still
                                   consider two peaks to be the same
        :return: :class:`~PeakInfo`
        """
        merged_peaks = PeakInfo(file_name=file_name, mode='w')
        merged_peaks.add_regions(all_regions(self), preserve_attributes=False)

        bin_size = self.bin_size
        max_distance = euclidian_distance / bin_size

        merged_peak_counter = 0
        chromosome_names = self.chromosomes()
        for i, chromosome_name1 in enumerate(chromosome_names):
            for j in range(i, len(chromosome_names)):
                chromosome_name2 = chromosome_names[j]

                pixels = list(self.edge_subset((chromosome_name1, chromosome_name2), lazy=False))
                if len(pixels) == 0:
                    continue

                logger.info("Merging peaks in %s/%s" % (chromosome_name1, chromosome_name2))
                pixels.sort(key=lambda peak: (-peak.weight, peak.source, peak.sink))
                sources = np.array([peak.source for peak in pixels])
                sinks = np.array([peak.sink for peak in pixels])

                for members in RaoPeakInfo._merge_pixels(sources, sinks, max_distance):
                    hp = pixels[members[0]]
                    x = sources[members].mean()
                    y = sinks[members].mean()
                    radius = float(np.hypot(sources[members] - x, sinks[members] - y).max())
                    q_value_sum = hp.fdr_ll + hp.fdr_d + hp.fdr_h + hp.fdr_v
                    oe = float('nan') if hp.e_d == 0 else hp.weight / hp.e_d
                    merged_peak = Peak(source=hp.source, sink=hp.sink, weight=hp.weight,
                                       uncorrected=hp.uncorrected, expected_local=hp.e_d,
                                       p_value=hp.fdr_d, q_value_sum=q_value_sum, x=x, y=y,
                                       radius=radius, oe=oe, merged_pixels=len(members))
                    merged_peaks.add_edge(merged_peak)
                    merged_peak_counter += 1

        logger.info("Total merged peaks: {}".format(merged_peak_counter))
        merged_peaks.flush()
        return merged_peaks

    def parameter_tool(self, *region_pairs, **kwargs):
        from .plotting.hic_plotter import PeakParameterPlot
        import matplotlib.pyplot as plt
        parameters_plot = PeakParameterPlot(self, **kwargs)
        parameters_plot.plot(*region_pairs)
        plt.show()

        return parameters_plot.observed_cutoff, \
               parameters_plot.oe_cutoffs, \
               parameters_plot.fdr_cutoffs, \
               parameters_plot.mappability_cutoffs


class Peak(Edge):
    """
    Container for a Peak/enriched contact in a Hi-C matrix.
    """
    def __init__(self, source, sink, *args, **kwargs):
        object.__setattr__(self, 'e_ll', None)
        object.__setattr__(self, 'e_h', None)
        object.__setattr__(self, 'e_d', None)
        object.__setattr__(self, 'e_v', None)
        super(Peak, self).__init__(source, sink, *args, **kwargs)


class LazyPeak(LazyEdge):
    """
    Container for a Peak/enriched contact in a Hi-C matrix.

    This class implements :class:`~LazyPeak`, which provides lazy
    loading of attributes from a PyTables table row.
    """
    def __init__(self, row, nodes_table, bin_size=1):
        LazyEdge.__init__(self, row, nodes_table)
        self._bin_size = bin_size

    def __getattr__(self, item):
        res = LazyEdge.__getattr__(self, item)
        if item in ('x', 'y', 'radius'):
            return self._bin_size * res
        return res


class PeakFilter(with_metaclass(ABCMeta, MaskFilter)):
    """
    Abstract class that provides filtering functionality for the
    peaks in a :class:`~RaoPeakInfo` object.

    Extends MaskFilter and overrides valid(self, row) to make
    :class:`~RaoPeakInfo` filtering more "natural".

    To create custom filters for the :class:`~RaoPeakInfo` object, extend this
    class and override the valid_peak(self, peak) method.
    valid_peak should return False for a specific :class:`~Edge` object
    if the object is supposed to be filtered/masked and True
    otherwise. See :class:`~ObservedPeakFilter` for an example.

    Pass a custom filter to the :func:`~RaoPeakInfo.filter` method
    to apply it.
    """

    def __init__(self, mask=None):
        """
        Initialize PeakFilter.

        :param mask: The Mask object that should be used to mask
                     filtered peaks. If None the default
                     Mask will be used.
        """
        super(PeakFilter, self).__init__(mask)

    @abstractmethod
    def valid_peak(self, peak):
        """
        Determine if a peak is valid or should be filtered.

        When implementing custom PeakFilter this method must be
        overridden. It should return False for peaks that
        are to be fitered and True otherwise.

        :param peak: A peak (:class:`~Edge`-like) object
        :return: True if the peak is valid, False otherwise
        """
        pass

    def valid(self, row):
        """
        Map valid_peak to MaskFilter.valid(self, row).

        :param row: A pytables Table row.
        :return: The boolean value returned by valid_edge.
        """
        peak = LazyEdge(row)
        return self.valid_peak(peak)


def _enrichment_passes(peak, neighbourhood, cutoff):
    """
    True if the peak is enriched at least cutoff-fold over a neighbourhood.

    A neighbourhood with an expected value of 0 has no defined enrichment
    (O/E NaN), and never passes a cutoff.
    """
    if getattr(peak, 'e_' + neighbourhood) == 0:
        return False
    return getattr(peak, 'oe_' + neighbourhood) >= cutoff


class ObservedPeakFilter(PeakFilter):
    """
    Filter for peaks with an observed (uncorrected) value below a cutoff.
    """
    def __init__(self, cutoff=1, mask=None):
        """
        Initialize filter object.

        :param mask: A :class:`~fanc.data.general.Mask` object.
        :param cutoff: Minimum observed value to consider peak
        """
        super(ObservedPeakFilter, self).__init__(mask=mask)
        self.cutoff = cutoff

    def valid_peak(self, peak):
        """
        Evaluate whether a peak passes the observed value cutoff set in __init__
        :param peak: An :class:`~fanc.data.genomic.Edge` object
        :return: True if the peak's observed value is at least the cutoff, False otherwise
        """
        if peak.uncorrected < self.cutoff:
            return False
        return True


class DistancePeakFilter(PeakFilter):
    """
    Filter for peaks where regions are closer than this cutoff in bins.
    """
    def __init__(self, cutoff=1, mask=None):
        """
        Initialize filter object.

        :param mask: A :class:`~fanc.data.general.Mask` object.
        :param cutoff: Minimum distance in bins between the two regions of a peak
        """
        super(DistancePeakFilter, self).__init__(mask=mask)
        self.cutoff = cutoff

    def valid_peak(self, peak):
        """
        Evaluate whether a peak passes the distance cutoff set in __init__
        :param peak: An :class:`~fanc.data.genomic.Edge` object
        :return: True if the peak regions are at least cutoff bins apart, False otherwise
        """
        if abs(peak.source - peak.sink) < self.cutoff:
            return False
        return True


class FdrPeakFilter(PeakFilter):
    """
    Filter for peaks that do not pass a certain FDR cutoff.
    """
    def __init__(self, mask=None, fdr_cutoff=None,
                 fdr_ll_cutoff=None, fdr_v_cutoff=None,
                 fdr_h_cutoff=None, fdr_d_cutoff=None):
        """
        Initialize filter object.

        :param mask: A :class:`~fanc.data.general.Mask` object.
        :param fdr_cutoff: Global FDR cutoff. Is overridden by the
                           neighborhood-specific cutoffs
        :param fdr_ll_cutoff: FDR cutoff for the lower-left neighborhood
        :param fdr_v_cutoff: FDR cutoff for the vertical neighborhood
        :param fdr_h_cutoff: FDR cutoff for the horizontal neighborhood
        :param fdr_d_cutoff: FDR cutoff for the donut neighborhood
        """
        super(FdrPeakFilter, self).__init__(mask=mask)
        self.fdr_ll_cutoff = fdr_cutoff
        self.fdr_h_cutoff = fdr_cutoff
        self.fdr_v_cutoff = fdr_cutoff
        self.fdr_d_cutoff = fdr_cutoff
        if fdr_ll_cutoff is not None:
            self.fdr_ll_cutoff = fdr_ll_cutoff
        if fdr_h_cutoff is not None:
            self.fdr_h_cutoff = fdr_h_cutoff
        if fdr_v_cutoff is not None:
            self.fdr_v_cutoff = fdr_v_cutoff
        if fdr_d_cutoff is not None:
            self.fdr_d_cutoff = fdr_d_cutoff

    def valid_peak(self, peak):
        """
        Evaluate whether a peak passes FDR cutoffs set in __init__
        :param peak: An :class:`~fanc.data.genomic.Edge` object
        :return: True if peak passes interal FDR cutoffs, False otherwise
        """
        if self.fdr_ll_cutoff is not None and peak.fdr_ll > self.fdr_ll_cutoff:
            return False
        if self.fdr_h_cutoff is not None and peak.fdr_h > self.fdr_h_cutoff:
            return False
        if self.fdr_v_cutoff is not None and peak.fdr_v > self.fdr_v_cutoff:
            return False
        if self.fdr_d_cutoff is not None and peak.fdr_d > self.fdr_d_cutoff:
            return False
        return True


class MappabilityPeakFilter(PeakFilter):
    """
    Filter for peaks with a neighbourhood mappability below a cutoff.
    """
    def __init__(self, mask=None, mappability_cutoff=None,
                 mappability_ll_cutoff=None, mappability_v_cutoff=None,
                 mappability_h_cutoff=None, mappability_d_cutoff=None):
        """
        Initialize filter object.

        :param mask: A :class:`~fanc.data.general.Mask` object.
        :param mappability_cutoff: Global mappability cutoff. Is overridden by the
                                   neighborhood-specific cutoffs
        :param mappability_ll_cutoff: Mappability cutoff for the lower-left neighborhood
        :param mappability_v_cutoff: Mappability cutoff for the vertical neighborhood
        :param mappability_h_cutoff: Mappability cutoff for the horizontal neighborhood
        :param mappability_d_cutoff: Mappability cutoff for the donut neighborhood
        """
        super(MappabilityPeakFilter, self).__init__(mask=mask)
        self.mappability_ll_cutoff = mappability_cutoff
        self.mappability_h_cutoff = mappability_cutoff
        self.mappability_v_cutoff = mappability_cutoff
        self.mappability_d_cutoff = mappability_cutoff
        if mappability_ll_cutoff is not None:
            self.mappability_ll_cutoff = mappability_ll_cutoff
        if mappability_h_cutoff is not None:
            self.mappability_h_cutoff = mappability_h_cutoff
        if mappability_v_cutoff is not None:
            self.mappability_v_cutoff = mappability_v_cutoff
        if mappability_d_cutoff is not None:
            self.mappability_d_cutoff = mappability_d_cutoff

    def valid_peak(self, peak):
        """
        Evaluate whether a peak passes mappability cutoffs set in __init__
        :param peak: An :class:`~fanc.data.genomic.Edge` object
        :return: True if peak passes the mappability cutoffs, False otherwise
        """
        if self.mappability_ll_cutoff is not None and peak.mappability_ll < self.mappability_ll_cutoff:
            return False
        if self.mappability_h_cutoff is not None and peak.mappability_h < self.mappability_h_cutoff:
            return False
        if self.mappability_v_cutoff is not None and peak.mappability_v < self.mappability_v_cutoff:
            return False
        if self.mappability_d_cutoff is not None and peak.mappability_d < self.mappability_d_cutoff:
            return False
        return True


class EnrichmentPeakFilter(PeakFilter):
    """
    Filter peaks that do not have a sufficiently strong observed/expected ratio.

    A neighbourhood with an expected value of 0 (O/E NaN) fails its
    cutoff; neighbourhoods without a cutoff are not checked.
    """
    def __init__(self, enrichment_cutoff=None,
                 enrichment_ll_cutoff=None, enrichment_h_cutoff=None,
                 enrichment_v_cutoff=None, enrichment_d_cutoff=None,
                 mask=None):
        """
        Initialize filter object.

        :param enrichment_cutoff: Global minimum O/E. Is overridden by
                                  the neighbourhood-specific cutoffs
        :param enrichment_ll_cutoff: Minimum observed/e_ll ratio
        :param enrichment_h_cutoff: Minimum observed/e_h ratio
        :param enrichment_v_cutoff: Minimum observed/e_v ratio
        :param enrichment_d_cutoff: Minimum observed/e_d ratio
        :param mask: A :class:`~fanc.data.general.Mask` object.
        """
        super(EnrichmentPeakFilter, self).__init__(mask=mask)
        self.enrichment_ll_cutoff = enrichment_cutoff
        self.enrichment_h_cutoff = enrichment_cutoff
        self.enrichment_v_cutoff = enrichment_cutoff
        self.enrichment_d_cutoff = enrichment_cutoff
        if enrichment_ll_cutoff is not None:
            self.enrichment_ll_cutoff = enrichment_ll_cutoff
        if enrichment_h_cutoff is not None:
            self.enrichment_h_cutoff = enrichment_h_cutoff
        if enrichment_v_cutoff is not None:
            self.enrichment_v_cutoff = enrichment_v_cutoff
        if enrichment_d_cutoff is not None:
            self.enrichment_d_cutoff = enrichment_d_cutoff

    def valid_peak(self, peak):
        for neighbourhood in _NEIGHBOURHOODS:
            cutoff = getattr(self, 'enrichment_{}_cutoff'.format(neighbourhood))
            if cutoff is not None and not _enrichment_passes(peak, neighbourhood, cutoff):
                return False
        return True


class RaoPeakFilter(PeakFilter):
    """
    Filter peaks exactly the same way that Rao et al. (2014) do.

    It only retains peaks that

    1. are at least 2-fold enriched over either the donut or lower-left neighborhood
    2. are at least 1.5-fold enriched over the horizontal and vertical neighborhoods
    3. are at least 1.75-fold enriched over both the donut and lower-left neighborhood
    4. have an FDR <= 0.1 in every neighborhood

    A neighbourhood with an expected value of 0 has no defined enrichment
    and fails 1-3.
    """
    def __init__(self, mask=None):
        PeakFilter.__init__(self, mask=mask)

    def valid_peak(self, peak):
        # 1.
        if not (_enrichment_passes(peak, 'd', 2.0) or _enrichment_passes(peak, 'll', 2.0)):
            return False

        # 2.
        if not (_enrichment_passes(peak, 'h', 1.5) and _enrichment_passes(peak, 'v', 1.5)):
            return False

        # 3.
        if not (_enrichment_passes(peak, 'd', 1.75) and _enrichment_passes(peak, 'll', 1.75)):
            return False

        # 4.
        for neighbourhood in _NEIGHBOURHOODS:
            if not getattr(peak, 'fdr_' + neighbourhood) <= .1:
                return False

        return True


class RaoMergedPeakFilter(PeakFilter):
    """
    Filter merged peaks exactly the same way that Rao et al. (2014) do.

    It removes peaks that are singlets and have a q-value sum >.02.
    """
    def __init__(self, cutoff=.02, mask=None):
        PeakFilter.__init__(self, mask=mask)
        self.cutoff = cutoff

    def valid_peak(self, peak):
        if peak.radius == 0 and peak.q_value_sum > self.cutoff:
            return False

        return True


class FdrSumFilter(PeakFilter):
    """
    Remove peaks that have a q-value sum > cutoff.
    """
    def __init__(self, cutoff=1.0, mask=None):
        PeakFilter.__init__(self, mask=mask)
        self.cutoff = cutoff

    def valid_peak(self, peak):
        if peak.q_value_sum > self.cutoff:
            return False

        return True


def _append_pixels(peak_info, columns):
    """
    Append pixels to the edge tables of a peak object in bulk.

    :param peak_info: :class:`~RaoPeakInfo`
    :param columns: dict of equal-length arrays, keyed by edge table column name
    """
    sources = np.asarray(columns['source'])
    if len(sources) == 0:
        return
    if peak_info._regions_dirty:
        peak_info._flush_regions()
    if not peak_info._edges_dirty:
        peak_info._edges_dirty = True
        peak_info._disable_edge_indexes()

    breaks = np.asarray(peak_info._partition_breaks)
    source_partitions = np.searchsorted(breaks, sources, side='right')
    sink_partitions = np.searchsorted(breaks, np.asarray(columns['sink']), side='right')
    for source_partition, sink_partition in set(zip(source_partitions.tolist(), sink_partitions.tolist())):
        selected = (source_partitions == source_partition) & (sink_partitions == sink_partition)
        edge_table = peak_info._edge_table(source_partition, sink_partition, create_index=False)
        rows = np.zeros(int(selected.sum()), dtype=edge_table.dtype)
        for name in edge_table.colnames:
            if name in columns:
                rows[name] = np.asarray(columns[name])[selected]
            else:
                rows[name] = edge_table.coldflts[name]
        edge_table.append(rows)
        edge_table.flush(update_index=False)


class _LocalJob(object):
    """
    Job with the interface of a gridmap Job, for local processing without gridmap.
    """
    def __init__(self, function, args):
        self.function = function
        self.args = args
        self.ret = None

    def execute(self):
        self.ret = self.function(*self.args)


def _execute_job(job):
    job.execute()
    return job.ret


def _process_jobs_locally(jobs, n_processes, pool=None):
    """
    Run jobs locally, like gridmap's local mode, but in spawned
    worker processes: gridmap uses fork, which can deadlock once hictkpy
    (Cooler/Juicer input) has been imported.

    :param pool: optional (spawn) process pool to reuse
    :return: list of job results
    """
    if pool is not None:
        return pool.map(_execute_job, jobs)
    if n_processes <= 1:
        return [_execute_job(job) for job in jobs]
    with mp.get_context('spawn').Pool(n_processes) as pool:
        return pool.map(_execute_job, jobs)


class RaoPeakCaller(object):
    """
    Class that calls peaks the same way Rao et al. (2014) propose.

    Every pixel in a Hi-C matrix is evaluated based on its local
    "neighborhood", i.e. the pixel's observed value is compared
    to the expected value calculated from all pixels in its close
    surroundings.

    If a pixel is significantly enriched with respect to all
    investigated neighborhoods, it is assumed to be a "peak".

    Four neighborhood types are calculated:

    - "donut": Pixels surrounding the investigated pixel in a
      certain distance range
    - "lower-left" Pixels to the "lower-left" of a given pixel
    - "horizontal": Pixels left and right of a given pixel
    - "vertical": Pixels above and below a given pixel

    While the first neighborhood type most generally calculates
    enrichment of local background, the other types of
    neighborhoods serve mostly to exclude false-positive results
    from non-peak structures, such as TAD boundaries.

    The :class:`~RaoPeakCaller` is initialized with the peak
    calling parameters and run using :func:`~RaoPeakCaller.call_peaks`.

    FDRs are calculated per "lambda chunk" (pixels with similar expected
    values) with the Benjamini-Hochberg procedure, as in Rao et al. 2014.
    Only intra-chromosomal peaks are called.
    """

    def __init__(self, p=None, w_init=None, min_locus_dist=None, max_w=20, min_ll_reads=16,
                 process_inter=False, correct_inter='fdr', n_processes=4,
                 slice_size=2000, min_mappable_fraction=0.7, cluster=False,
                 max_locus_dist=None):
        """
        Initialize RaoPeakCaller with peak calling parameters.

        :param p: (int) "padding" of pixels around invesitgated peak
        :param w_init: initial width of the area around a pixel to investigate
        :param min_locus_dist: Pixels are only tested if the two loci are at
                               least p + min_locus_dist bins apart
                               (default min_locus_dist: p, i.e. 2p bins)
        :param max_w: Maximal width after extending investigated area around peak
        :param min_ll_reads: Threshold for the number of reads in the lower-left
                             neighborhood of a pixel to consider it as a peak
        :param process_inter: Inter-chromosomal peak calling is not supported,
                              :func:`~RaoPeakCaller.call_peaks` raises an
                              error if this is True
        :param correct_inter: Unused
        :param n_processes: Number of processes to use for peak calling.
        :param slice_size: length of the matrix square investigated by each process.
        :param min_mappable_fraction: Minimum mappable fraction of every
                                      neighbourhood of a tested pixel
        :param cluster: If True, attempts to call peaks using an SGE cluster. If False,
                        will use multiprocessing.
        :param max_locus_dist: Maximum distance in bins between the two loci
                               of a tested pixel. None (default): no limit.
                               Limiting the distance saves a lot of time on
                               large chromosomes.
        """
        self.p = p
        self.w_init = w_init
        if p is not None and w_init is not None:
            if not w_init > p:
                raise ValueError("w_init ({}) must be strictly greater than p ({})!".format(w_init, p))
        if w_init is not None and w_init > max_w:
            raise ValueError("w_init ({}) must not be larger than max_w ({})!".format(w_init, max_w))

        self.min_locus_dist = min_locus_dist
        self.max_locus_dist = max_locus_dist
        self.max_w = max_w
        self.min_ll_reads = min_ll_reads
        self.process_inter = process_inter
        self.correct_inter = correct_inter
        self.n_processes = n_processes
        self.slice_size = slice_size
        self.min_mappable_fraction = min_mappable_fraction
        self.cluster = cluster
        if self.cluster is True:
            if _load_gridmap() is None:
                logger.warning("Cannot use the cluster because gridmap could not be imported.")
                self.cluster = False
        self._pool = None

        super(RaoPeakCaller, self).__init__()

    @staticmethod
    def _sum(m):
        """
        Sum of a (masked) matrix slice; 0 if the slice is empty or fully masked.
        """
        s = np.ma.sum(m)
        return 0 if s is np.ma.masked else s

    @staticmethod
    def enrichment(m, e, i, j, neighborhood_method, w=1, p=0):
        dividend = neighborhood_method(m, i, j, w, p)
        divisor = neighborhood_method(e, i, j, w, p)
        with np.errstate(divide='ignore', invalid='ignore'):
            return float(np.float64(dividend) / np.float64(divisor) * e[i, j])

    @staticmethod
    def e_ll_sum(m, i, j, w=1, p=0):
        """
        Sum of pixels in the lower-left neighborhood of a pixel.
        """
        i_max, j_max = m.shape
        _sum = RaoPeakCaller._sum
        sum1 = _sum(m[max(0, i + 1):min(i + w + 1, i_max), max(0, j - w):min(j_max, j)])
        sum2 = _sum(m[max(0, i + 1):min(i_max, i + p + 1), max(0, j - p):min(j_max, j)])
        return sum1 - sum2

    # sum of reads in lower-left neighborhood
    ll_sum = e_ll_sum

    @staticmethod
    def e_h_sum(m, i, j, w=1, p=0):
        i_max, j_max = m.shape
        _sum = RaoPeakCaller._sum
        sum1 = _sum(m[max(0, i - 1):min(i_max, i + 2), max(0, j - w):min(j_max, j + w + 1)])
        sum2 = _sum(m[max(0, i - 1):min(i_max, i + 2), max(0, j - p):min(j_max, j + p + 1)])
        return sum1 - sum2

    @staticmethod
    def e_v_sum(m, i, j, w=1, p=0):
        i_max, j_max = m.shape
        _sum = RaoPeakCaller._sum
        sum1 = _sum(m[max(0, i - w):min(i_max, i + w + 1), max(0, j - 1):min(j_max, j + 2)])
        sum2 = _sum(m[max(0, i - p):min(i_max, i + p + 1), max(0, j - 1):min(j_max, j + 2)])
        return sum1 - sum2

    @staticmethod
    def e_d_sum(m, i, j, w=1, p=0):
        i_max, j_max = m.shape
        _sum = RaoPeakCaller._sum
        sum1 = _sum(m[max(0, i - w):min(i_max, i + w + 1), max(0, j - w):min(j_max, j + w + 1)])
        sum2 = _sum(m[max(0, i - p):min(i_max, i + p + 1), max(0, j - p):min(j_max, j + p + 1)])
        sum3 = _sum(m[max(0, i - w):max(0, i - p), j])
        sum4 = _sum(m[max(0, i + p + 1):min(i_max, i + w + 1), j])
        sum5 = _sum(m[i, max(0, j - w):max(0, j - p)])
        sum6 = _sum(m[i, max(0, j + p + 1):min(j_max, j + w + 1)])
        return sum1 - sum2 - sum3 - sum4 - sum5 - sum6

    # lower-left neighborhood
    @staticmethod
    def e_ll(m, i, j, e, w=1, p=0):
        """
        Compute the expected value of a pixel given its lower-left neighborhood.
        """
        return RaoPeakCaller.enrichment(m, e, i, j, RaoPeakCaller.e_ll_sum, w=w, p=p)

    # horizontal neighborhood
    @staticmethod
    def e_h(m, i, j, e, w=1, p=0):
        """
        Compute the expected value of a pixel given its horizontal neighborhood.
        """
        return RaoPeakCaller.enrichment(m, e, i, j, RaoPeakCaller.e_h_sum, w=w, p=p)

    # vertical neighborhood
    @staticmethod
    def e_v(m, i, j, e, w=1, p=0):
        """
        Compute the expected value of a pixel given its vertical neighborhood.
        """
        return RaoPeakCaller.enrichment(m, e, i, j, RaoPeakCaller.e_v_sum, w=w, p=p)

    # donut neighborhood
    @staticmethod
    def e_d(m, i, j, e, w=1, p=0):
        """
        Compute the expected value of a pixel given its "donut" neighborhood.
        """
        return RaoPeakCaller.enrichment(m, e, i, j, RaoPeakCaller.e_d_sum, w=w, p=p)

    @staticmethod
    def find_chunk(value, chunk_func=lambda x: 3*np.log2(x)):
        """
        Find the lambda chunk for a given expected value.

        Chunk k >= 1 contains values in [2^((k-1)/3), 2^(k/3)), chunk 0
        values below 1.
        """
        if value is None or np.isnan(value):
            return None
        if value < 1:
            return 0
        v = chunk_func(value)
        if not np.isfinite(v):
            return None
        return max(0, int(v) + 1)

    def _make_job(self, function, args):
        if self.cluster:
            return _load_gridmap().Job(function, args)
        return _LocalJob(function, args)

    def _drmaa_present(self):
        if not self.cluster:
            return False
        return getattr(_load_gridmap().job, 'DRMAA_PRESENT', False)

    def _process_jobs(self, jobs, peaks, observed_chunk_distribution):
        """
        Process the output from :func:`~process_matrix_segment_intra` and save in peak table.
        """
        if not self._drmaa_present():
            job_outputs = _process_jobs_locally(jobs, self.n_processes, pool=self._pool)
        else:
            job_kwargs = {}
            if config.gridmap_tmpdir is not None:
                job_kwargs['temp_dir'] = config.gridmap_tmpdir
            job_outputs = _load_gridmap().process_jobs(jobs, max_processes=self.n_processes,
                                                       local=False, **job_kwargs)

        for compressed_results in job_outputs:
            pixels = {key: np.asarray(value) for key, value in
                      msgpack.loads(compressed_results, strict_map_key=False).items()}
            if len(pixels['source']) == 0:
                continue

            # update observed distribution (zero-weight pixels included)
            observed = pixels['uncorrected'].astype(np.int64)
            for e_type in _NEIGHBOURHOODS:
                chunks = pixels['e_{}_chunk'.format(e_type)].astype(np.int64)
                pairs, counts = np.unique(np.stack([chunks, observed]), axis=1, return_counts=True)
                distribution = observed_chunk_distribution[e_type]
                for (chunk, o), count in zip(pairs.T.tolist(), counts.tolist()):
                    distribution[chunk][o] += count

            nonzero = pixels['weight'] != 0
            pixels = {key: value[nonzero] for key, value in pixels.items()}
            with np.errstate(divide='ignore', invalid='ignore'):
                for e_type in _NEIGHBOURHOODS:
                    e = pixels['e_' + e_type]
                    pixels['oe_' + e_type] = np.where(e == 0, np.nan, pixels['weight'] / e)
            _append_pixels(peaks, pixels)

    @staticmethod
    def _get_fdr_cutoffs(observed_chunk_distribution, e_func=lambda x: 2**(x/3)):
        """
        Benjamini-Hochberg FDR (q-value) for every observed value in each lambda chunk.

        The p-value of a pixel with observed value o in chunk k is
        P(X >= o) for X ~ Poisson(e_func(k)), the largest expected value
        in the chunk. Pixels with observed value o have the p-value ranks
        up to #(pixels with observed >= o), so their q-value is the
        minimum over o' <= o (larger or equal p-values) of
        p(o') * N / #(pixels with observed >= o'), N being the number
        of pixels in the chunk.

        :return: dict {neighbourhood: {chunk: {observed: FDR}}}
        """
        fdr_cutoffs = dict()
        for e_type in observed_chunk_distribution:  # ll, h, v, d
            fdr_cutoffs[e_type] = dict()
            for chunk, distribution in observed_chunk_distribution[e_type].items():
                observed = np.array(sorted(distribution.keys()), dtype=np.int64)
                counts = np.array([distribution[o] for o in observed], dtype=float)
                n_total = counts.sum()
                n_greater_equal = np.cumsum(counts[::-1])[::-1]
                p_values = poisson(e_func(chunk)).sf(observed - 1)
                q_values = np.minimum(1., p_values * n_total / n_greater_equal)
                q_values = np.minimum.accumulate(q_values)
                fdr_cutoffs[e_type][chunk] = {int(o): float(q) for o, q in zip(observed, q_values)}
        return fdr_cutoffs

    @staticmethod
    def _assign_fdrs(peaks, fdr_cutoffs):
        """
        Write the FDR of every pixel, read column-wise from the peak tables.
        """
        for _, edge_table in peaks._iter_edge_tables():
            for start in range(0, edge_table.nrows, _FDR_CHUNK_SIZE):
                stop = min(edge_table.nrows, start + _FDR_CHUNK_SIZE)
                observed = edge_table.read(start, stop, field='uncorrected').tolist()
                for e_type in _NEIGHBOURHOODS:
                    chunks = edge_table.read(start, stop, field='e_{}_chunk'.format(e_type)).tolist()
                    lookup = fdr_cutoffs.get(e_type, dict())
                    fdrs = np.fromiter((lookup.get(c, {}).get(o, 1.) for c, o in zip(chunks, observed)),
                                       dtype=float, count=len(observed))
                    edge_table.modify_column(start, stop, column=fdrs, colname='fdr_{}'.format(e_type))
            edge_table.flush()

    @staticmethod
    def segment_matrix_intra(n, chunk_size, w_max, max_distance=None):
        """
        Segments of the upper triangle of an n x n matrix.

        :param n: number of bins
        :param chunk_size: number of bins inspected per segment in each dimension
        :param w_max: padding around the inspected bins
        :param max_distance: skip segments whose pixels are all further apart than this
        :return: iterator over (i_range, i_inspect, j_range, j_inspect)
        """
        for i in range(0, n, chunk_size):
            i_start = max(0, i - w_max)
            i_end = min(i + chunk_size + w_max, n)
            i_range = (i_start, i_end)
            i_inspect = (i, min(i + chunk_size, n))
            for j in range(i, n, chunk_size):
                if max_distance is not None and j - (i_inspect[1] - 1) > max_distance:
                    break
                j_start = max(0, j - w_max)
                j_end = min(j + chunk_size + w_max, n)
                j_range = (j_start, j_end)
                j_inspect = (j, min(j + chunk_size, n))
                yield i_range, i_inspect, j_range, j_inspect

    @staticmethod
    def _segment_matrix(hic, chromosome, regions, i_range, j_range):
        """
        Normalised matrix of a segment, unmappable/missing pixels as 0.
        """
        row_region = GenomicRegion(chromosome=chromosome, start=regions[i_range[0]].start,
                                   end=regions[i_range[1] - 1].end)
        col_region = GenomicRegion(chromosome=chromosome, start=regions[j_range[0]].start,
                                   end=regions[j_range[1] - 1].end)
        m = hic.matrix((row_region, col_region))
        shape = (i_range[1] - i_range[0], j_range[1] - j_range[0])
        if m.shape != shape:
            raise ValueError("Matrix segment {}/{} has shape {}, expected {}".format(
                row_region, col_region, m.shape, shape))
        m = np.ma.filled(m.astype(float), 0.)
        m[~np.isfinite(m)] = 0.
        return np.ascontiguousarray(m)

    def _find_peaks_intra_chromosome(self, hic, chromosome, e, c, peak_info, mappable, ix_offset,
                                     observed_chunk_distribution, w, p, min_locus_dist, max_w):
        """
        Calculate peak information for all pixels of an intra-chromosomal
        matrix, loading and processing it in segments.
        """
        regions = list(hic.regions(chromosome))
        e = np.asarray(e, dtype=float)
        batch_size = self.n_processes if self.cluster else max(1, 2 * self.n_processes)

        jobs = []
        for i_range, i_inspect, j_range, j_inspect in \
                RaoPeakCaller.segment_matrix_intra(len(regions), self.slice_size, max_w,
                                                   self.max_locus_dist):
            ms = RaoPeakCaller._segment_matrix(hic, chromosome, regions, i_range, j_range)
            max_distance = max(j_range[1] - 1 - i_range[0], i_range[1] - 1 - j_range[0])

            args = [ms, e[:max_distance + 1], ix_offset,
                    i_range, i_inspect, mappable[i_range[0]:i_range[1]], c[i_range[0]:i_range[1]],
                    j_range, j_inspect, mappable[j_range[0]:j_range[1]], c[j_range[0]:j_range[1]],
                    w, p, min_locus_dist, self.min_ll_reads, self.min_mappable_fraction,
                    max_w, self.max_locus_dist]

            jobs.append(self._make_job(process_matrix_segment_intra, [msgpack.dumps(args)]))

            # process intermediate segments if maximum number of jobs reached
            if len(jobs) >= batch_size:
                self._process_jobs(jobs, peak_info, observed_chunk_distribution)
                jobs = []

        if len(jobs) > 0:
            self._process_jobs(jobs, peak_info, observed_chunk_distribution)

    def _peak_parameters(self, bin_size):
        """
        Peak width p, initial neighbourhood width w, minimum locus distance
        and maximum width, estimated from the bin size if not set.
        """
        p = self.p
        w_init = self.w_init
        max_w = self.max_w

        # empirically choose p and w_init
        # if not already chosen
        if p is None or w_init is None:
            if bin_size >= 25000:
                p = 1 if p is None else p
                w_init_estimate = 3
            else:
                p = int(24999/bin_size) if p is None else p
                w_init_estimate = int(25000/bin_size + 0.5) + 2
            if w_init is None:
                w_init = w_init_estimate
                if w_init > max_w:
                    logger.info("Increasing max_w to the estimated w_init ({})".format(w_init))
                    max_w = w_init
        if not w_init > p:
            raise ValueError("w_init ({}) must be strictly greater than p ({})! "
                             "Set w_init explicitly.".format(w_init, p))

        min_locus_dist = p if self.min_locus_dist is None else self.min_locus_dist
        return p, w_init, min_locus_dist, max_w

    def call_peaks(self, hic, chromosome_pairs=None, file_name=None, intra_expected=None, inter_expected=None):
        """
        Call peaks in Hi-C matrix.

        This method will determine each pixel's likelihood to
        be a "true" peak. Every pixel with a non-zero count is reported
        if its two loci are at least p + min_locus_dist bins apart (and
        at most max_locus_dist), its lower-left neighbourhood reaches
        min_ll_reads within max_w, and all neighbourhoods are at least
        min_mappable_fraction mappable. Use filters to select peaks.

        The peak calling behavior can be influenced by modifying
        the object attributes set when initializing :class:`~RaoPeakCaller`.

        :param hic: A :class:`~fanc.data.genomic.Hic` object
        :param chromosome_pairs: If None, all chromosomes will be
                                 investigated for peaks. Otherwise
                                 specify a list of chromosome name
                                 tuples (e.g. [('chr1', 'chr1'),
                                 ('chr2', 'chr2'), ...]). Inter-chromosomal
                                 pairs are ignored.
        :param file_name: An optional filename that backs the returned
                          :class:`~RaoPeakInfo` object
        :param intra_expected: A dict of the form
                               <chromosome>:<list of expected values> to override
                               expected value calculation
        :param inter_expected: Unused
        :return: :class:`~RaoPeakInfo` object
        """
        if self.process_inter:
            raise RuntimeError("Inter-chromosomal peak calling not currently supported!")

        p, w_init, min_locus_dist, max_w = self._peak_parameters(hic.bin_size)
        logger.info("Initial parameter values: p=%d, w=%d" % (p, w_init))

        peaks = RaoPeakInfo(file_name, mode='w')
        try:
            peaks.add_regions(hic.regions, preserve_attributes=False)

            # expected values
            if intra_expected is None:
                logger.info("Calculating intra-chromosomal expected values...")
                _, intra_expected, _ = hic.expected_values()
                logger.info("Done.")

            # mappability
            mappable = hic.mappable()

            logger.info("Obtaining bias vector...")
            c = hic.bias_vector()
            logger.info("Done.")

            # lambda chunks container
            observed_chunk_distribution = dict()
            for e_type in _NEIGHBOURHOODS:
                observed_chunk_distribution[e_type] = defaultdict(lambda: defaultdict(int))

            # start processing chromosome pairs
            if chromosome_pairs is None:
                chromosome_pairs = [(chromosome, chromosome) for chromosome in hic.chromosomes()]

            chromosome_bins = hic.chromosome_bins
            if self.n_processes > 1 and not self._drmaa_present():
                self._pool = mp.get_context('spawn').Pool(self.n_processes)
            try:
                for chromosome1, chromosome2 in chromosome_pairs:
                    if chromosome1 != chromosome2:
                        continue
                    logger.info("Processing %s-%s" % (chromosome1, chromosome2))

                    start1, end1 = chromosome_bins[chromosome1]
                    self._find_peaks_intra_chromosome(hic, chromosome1, intra_expected[chromosome1],
                                                      c[start1:end1], peaks, mappable[start1:end1], start1,
                                                      observed_chunk_distribution, w_init, p,
                                                      min_locus_dist, max_w)
            finally:
                if self._pool is not None:
                    self._pool.close()
                    self._pool.join()
                    self._pool = None
            peaks.flush()

            # calculate fdrs
            logger.info("Finding FDR cutoffs...")
            fdr_cutoffs = RaoPeakCaller._get_fdr_cutoffs(observed_chunk_distribution)
            RaoPeakCaller._assign_fdrs(peaks, fdr_cutoffs)
            peaks.flush()

        except BaseException:
            peaks.close()
            raise

        return peaks


class _PrefixSums(object):
    """
    Rectangle sums of a matrix from its 2D prefix sums, for arrays of
    (half-open) row and column bounds, clipped to the matrix.
    """
    def __init__(self, m, dtype):
        rows, cols = m.shape
        self._s = np.zeros((rows + 1, cols + 1), dtype=dtype)
        np.cumsum(np.cumsum(m, axis=0, dtype=dtype), axis=1, out=self._s[1:, 1:])
        self._rows = rows
        self._cols = cols

    def _clip(self, r0, r1, c0, c1):
        r0 = np.clip(r0, 0, self._rows)
        r1 = np.maximum(np.clip(r1, 0, self._rows), r0)
        c0 = np.clip(c0, 0, self._cols)
        c1 = np.maximum(np.clip(c1, 0, self._cols), c0)
        return r0, r1, c0, c1

    def rectangle(self, r0, r1, c0, c1):
        r0, r1, c0, c1 = self._clip(r0, r1, c0, c1)
        s = self._s
        return s[r1, c1] - s[r0, c1] - s[r1, c0] + s[r0, c0]

    def area(self, r0, r1, c0, c1):
        r0, r1, c0, c1 = self._clip(r0, r1, c0, c1)
        return (r1 - r0) * (c1 - c0)


def _neighbourhood(rectangle, kind, i, j, w, p):
    """
    Combine rectangle sums (or areas) to the sum over a neighbourhood
    of pixels (i, j), with (arrays of) widths w and peak width p.
    """
    if kind == 'll':
        return rectangle(i + 1, i + w + 1, j - w, j) - rectangle(i + 1, i + p + 1, j - p, j)
    if kind == 'h':
        return rectangle(i - 1, i + 2, j - w, j + w + 1) - rectangle(i - 1, i + 2, j - p, j + p + 1)
    if kind == 'v':
        return rectangle(i - w, i + w + 1, j - 1, j + 2) - rectangle(i - p, i + p + 1, j - 1, j + 2)
    if kind == 'd':
        return (rectangle(i - w, i + w + 1, j - w, j + w + 1) -
                rectangle(i - p, i + p + 1, j - p, j + p + 1) -
                rectangle(i - w, i - p, j, j + 1) -
                rectangle(i + p + 1, i + w + 1, j, j + 1) -
                rectangle(i, i + 1, j - w, j - p) -
                rectangle(i, i + 1, j + p + 1, j + w + 1))
    raise ValueError("Unknown neighbourhood {}".format(kind))


def _lambda_chunks(values):
    """
    Vectorised :func:`~RaoPeakCaller.find_chunk` for finite values.
    """
    chunks = np.zeros(len(values), dtype=np.int64)
    large = values >= 1
    chunks[large] = np.floor(3 * np.log2(values[large])).astype(np.int64) + 1
    return chunks


def _segment_pixels(m, e, ix_offset, i_range, i_inspect, mappable_i, c_i,
                    j_range, j_inspect, mappable_j, c_j,
                    w, p, min_locus_dist, min_ll_reads, min_mappable, max_w, max_locus_dist=None):
    """
    Peak information for all inspected pixels of a matrix segment.

    :return: dict of arrays with the :class:`~RaoPeakInfo` columns source,
             sink, weight, w, p, uncorrected, ll_sum, e_<n>, e_<n>_chunk and
             mappability_<n> for each neighbourhood n (ll, h, v, d)
    """
    m = np.asarray(m, dtype=float)
    e = np.asarray(e, dtype=float)
    mappable_i = np.asarray(mappable_i, dtype=bool)
    mappable_j = np.asarray(mappable_j, dtype=bool)
    c_i = np.asarray(c_i, dtype=float)
    c_j = np.asarray(c_j, dtype=float)

    row_ixs = np.arange(i_range[0], i_range[1])
    col_ixs = np.arange(j_range[0], j_range[1])

    # unmappable rows and columns count as 0 and are not mappable
    valid = mappable_i[:, None] & mappable_j[None, :]
    with np.errstate(divide='ignore', invalid='ignore'):
        uncorrected = np.rint(m / c_i[:, None] / c_j[None, :])
    observed = np.where(valid, m, 0.)
    expected = np.where(valid, e[np.abs(col_ixs[None, :] - row_ixs[:, None])], 0.)
    raw = np.where(valid & np.isfinite(uncorrected), uncorrected, 0.).astype(np.int64)

    observed_sums = _PrefixSums(observed, np.float64)
    expected_sums = _PrefixSums(expected, np.float64)
    raw_sums = _PrefixSums(raw, np.int64)
    valid_sums = _PrefixSums(valid.astype(np.int64), np.int64)

    # candidate pixels
    o_i, o_j = np.meshgrid(np.arange(i_inspect[0], i_inspect[1]),
                           np.arange(j_inspect[0], j_inspect[1]), indexing='ij')
    o_i = o_i.ravel()
    o_j = o_j.ravel()
    distance = o_j - o_i
    selected = distance >= p + min_locus_dist
    if max_locus_dist is not None:
        selected &= distance <= max_locus_dist
    o_i = o_i[selected]
    o_j = o_j[selected]
    i = o_i - i_range[0]
    j = o_j - j_range[0]
    selected = valid[i, j]
    i, j, o_i, o_j = i[selected], j[selected], o_i[selected], o_j[selected]

    # smallest width with at least min_ll_reads raw contacts in the lower-left
    w_corr = np.full(len(i), -1, dtype=np.int64)
    ll_sum = np.zeros(len(i), dtype=np.int64)
    todo = np.arange(len(i))
    for width in range(w, max_w + 1):
        if len(todo) == 0:
            break
        sums = _neighbourhood(raw_sums.rectangle, 'll', i[todo], j[todo], width, p)
        done = sums >= min_ll_reads
        w_corr[todo[done]] = width
        ll_sum[todo[done]] = sums[done]
        todo = todo[~done]
    selected = w_corr >= 0
    i, j, o_i, o_j = i[selected], j[selected], o_i[selected], o_j[selected]
    w_corr, ll_sum = w_corr[selected], ll_sum[selected]

    # mappability and expected values with the widened neighbourhoods
    mappability = dict()
    expected_values = dict()
    keep = np.ones(len(i), dtype=bool)
    pixel_expected = expected[i, j]
    cf = c_i[i] * c_j[j]
    chunks = dict()
    with np.errstate(divide='ignore', invalid='ignore'):
        for kind in _NEIGHBOURHOODS:
            area = _neighbourhood(valid_sums.area, kind, i, j, w_corr, p)
            n_valid = _neighbourhood(valid_sums.rectangle, kind, i, j, w_corr, p)
            mappability[kind] = n_valid / area
            keep &= ~(mappability[kind] < min_mappable)

            o_sum = _neighbourhood(observed_sums.rectangle, kind, i, j, w_corr, p)
            e_sum = _neighbourhood(expected_sums.rectangle, kind, i, j, w_corr, p)
            expected_values[kind] = o_sum / e_sum * pixel_expected
            # chunks from float32 values (as stored), so that rounding
            # differences between segmentations do not move values that lie
            # on a chunk boundary (e.g. exactly 8) to the neighbouring chunk
            raw_expected = (expected_values[kind] / cf).astype(np.float32).astype(np.float64)
            keep &= np.isfinite(raw_expected)
            chunks[kind] = _lambda_chunks(np.where(np.isfinite(raw_expected), raw_expected, 0.))

    columns = {
        'source': o_i + ix_offset,
        'sink': o_j + ix_offset,
        'weight': observed[i, j],
        'w': w_corr,
        'p': np.full(len(i), p, dtype=np.int64),
        'uncorrected': raw[i, j],
        'll_sum': ll_sum,
    }
    for kind in _NEIGHBOURHOODS:
        columns['e_' + kind] = expected_values[kind]
        columns['e_{}_chunk'.format(kind)] = chunks[kind]
        columns['mappability_' + kind] = mappability[kind]
    return {key: np.ascontiguousarray(np.asarray(value)[keep]) for key, value in columns.items()}


def process_matrix_segment_intra(data):
    """
    Peak information for the pixels of a matrix segment.

    :param data: msgpack-encoded list of arguments of :func:`~_segment_pixels`
    :return: msgpack-encoded dict of result columns
    """
    args = msgpack.loads(data, strict_map_key=False)
    return msgpack.dumps(_segment_pixels(*args))


def overlap_peaks(peaks, max_distance=6000):
    """
    Calculate overlap between different peak calls.

    Useful for comparing peak calls across different samples
    or conditions.

    :param dict peaks: Peaks to overlap. Dictionary of
                       :class:`fanc.data.network.PeakInfo`,
                       keys are dataset names.
    :param int max_distance: Maximum distance between peaks for overlap
    :return: DataFrame of overlap statistics and dictionary
             containing overlapping peaks. Keys are sets
             of dataset names.
    :rtype: (pandas.DataFrame, fanc.data.network.PeakInfo)
    """
    # Algorithm from https://github.com/theaidenlab/juicebox/
    # blob/cb5999cb1e8e430dd29d4114fb208aca4b8d35ac/src/juicebox/
    # tools/utils/juicer/hiccups/HiCCUPSUtils.java#L235

    def key_func(p):
        try:
            return p[1].weight
        except AttributeError:
            return 1

    def hypotenuse(x, y):
        return math.sqrt(x*x + y*y)

    def mean(data):
        # https://stackoverflow.com/a/31062966
        n = 0
        mean = 0.0
        for x in data:
            n += 1
            mean += (x - mean)/n
        return mean

    summarize_attrs = [
        (mean, "weight"),
        (mean, "oe"),
        (mean, "uncorrected"),
        (mean, "expected_local"),
        (sum, "p_value"),
        (sum, "q_value_sum"),
    ]

    region_lists = [[(r.chromosome, r.start, r.end) for r in p.regions()] for p in peaks.values()]
    if not all(regions == region_lists[0] for regions in region_lists[1:]):
        raise ValueError("All peak calls must have the same regions.")

    peaks1 = next(iter(peaks.values()))
    bin_size = peaks1.bin_size
    max_distance = max_distance/bin_size
    logger.info("Fetching and sorting peaks...")

    all_peaks = list(sorted(((s, p) for s, pgen in peaks.items() for p in pgen),
                            key=key_func, reverse=True))

    logger.info("Done.")
    logger.info("Finding overlaps...")
    out_peaks = defaultdict(list)
    total_n = len(all_peaks)

    with RareUpdateProgressBar(max_value=total_n, silent=config.hide_progressbars,
                               prefix="Overlap") as pb:
        while len(all_peaks) > 0:
            cur_p = all_peaks.pop(0)
            cur_p_list = [cur_p]
            cur_x = cur_p[1].x
            cur_y = cur_p[1].y
            cluster_radius = max_distance
            for p in all_peaks:
                if hypotenuse(cur_x - p[1].x, cur_y - p[1].y) <= cluster_radius:
                    cur_p_list.append(p)
                    cur_x = mean(_p.x for _s, _p in cur_p_list)
                    cur_y = mean(_p.y for _s, _p in cur_p_list)
                    r = max(hypotenuse(cur_x - _p.x, cur_y - _p.y) for _s, _p in cur_p_list)
                    cluster_radius = max_distance + r

            summed_attrs = {}
            for sum_func, attr in summarize_attrs:
                summed_attrs[attr] = sum_func(getattr(p, attr) for s, p in cur_p_list)

            cons_p = Peak(
                x=cur_x,
                y=cur_y,
                radius=r if len(cur_p_list) > 1 else 0.,
                source=math.floor(min(cur_x, cur_y)),
                sink=math.floor(max(cur_x, cur_y)),
                **summed_attrs
            )
            out_peaks[frozenset(s for s, p in cur_p_list)].append(cons_p)
            for p in cur_p_list[1:]:
                all_peaks.remove(p)
            pb.update(total_n - len(all_peaks))
    logger.info("Done.")
    logger.info("Gathering overlapped peaks.")
    out_dict = {}
    out_stats = []
    for sample_set, p_list in out_peaks.items():
        pi = PeakInfo()
        pi.add_regions(peaks1.regions(), preserve_attributes=False)
        pi.add_edges(p_list)
        out_dict[sample_set] = pi
        stat = OrderedDict((s, s in sample_set) for s in peaks.keys())
        stat["n"] = len(p_list)
        out_stats.append(stat)
    logger.info("Done.")

    return pd.DataFrame(out_stats), out_dict
