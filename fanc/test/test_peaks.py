from __future__ import division
import fanc
from fanc.peaks import RaoPeakCaller, RaoPeakInfo
from fanc.hic import Hic
from fanc.matrix import RegionMatrix
from genomic_regions import GenomicRegion
from fanc.tools.general import pairwise
import numpy as np
import math
import pickle
import os.path


class TestRaoPeakCaller:
    def setup_method(self,  method):
        l = [
            [0, 1, 2, 3, 4, 5, 6],
            [0, 1, 2, 3, 4, 5, 6],
            [0, 1, 2, 3, 4, 5, 6],
            [0, 1, 2, 9, 4, 5, 6],
            [0, 1, 2, 3, 4, 5, 6],
            [0, 1, 2, 3, 4, 5, 6],
            [0, 1, 2, 3, 4, 5, 6]
        ]

        regions = [GenomicRegion(start=1, end=1000, chromosome='chr1', ix=0),
                   GenomicRegion(start=1001, end=2000, chromosome='chr1', ix=1),
                   GenomicRegion(start=2001, end=3000, chromosome='chr1', ix=2),
                   GenomicRegion(start=3001, end=4000, chromosome='chr1', ix=3),
                   GenomicRegion(start=4001, end=5000, chromosome='chr1', ix=4),
                   GenomicRegion(start=5001, end=6000, chromosome='chr1', ix=5),
                   GenomicRegion(start=6001, end=7000, chromosome='chr1', ix=6)]
        self.regions_dict = {i: region for i, region in enumerate(regions)}
        self.m = RegionMatrix(np.array(l), col_regions=regions, row_regions=regions)
        self.e = np.ones(self.m.shape)

    def test_ll_sum(self):
        # change p
        #assert RaoPeakCaller.ll_sum(self.m, 3, 3, w=3, p=0) == 9
        assert RaoPeakCaller.ll_sum(self.m, 3, 3, w=3, p=1) == 7
        assert RaoPeakCaller.ll_sum(self.m, 3, 3, w=3, p=2) == 3
        assert RaoPeakCaller.ll_sum(self.m, 3, 3, w=3, p=3) == 0
        # change w
        assert RaoPeakCaller.ll_sum(self.m, 3, 3, w=4, p=1) == 7
        assert RaoPeakCaller.ll_sum(self.m, 3, 3, w=2, p=1) == 4
        assert RaoPeakCaller.ll_sum(self.m, 3, 3, w=1, p=1) == 0
        # change p and w
        #assert RaoPeakCaller.ll_sum(self.m, 3, 3, w=1, p=0) == 2

        # edge case
        assert RaoPeakCaller.ll_sum(self.m, 2, 2, w=3, p=1) == 2

    def test_e_ll(self):
        #assert RaoPeakCaller.e_ll(self.m, 3, 3, self.e, w=3, p=0) == 1
        assert RaoPeakCaller.e_ll(self.m, 3, 3, self.e, w=3, p=1) == 7/8
        assert RaoPeakCaller.e_ll(self.m, 3, 3, self.e, w=3, p=2) == 3/5
        assert np.isnan(RaoPeakCaller.e_ll(self.m, 3, 3, self.e, w=3, p=3))

        # change w
        assert RaoPeakCaller.e_ll(self.m, 3, 3, self.e, w=2, p=1) == 4/3
        assert np.isnan(RaoPeakCaller.e_ll(self.m, 3, 3, self.e, w=1, p=1))
        # change p and w
        #assert RaoPeakCaller.e_ll(self.m, 3, 3, self.e, w=1, p=0) == 2

        # edge case
        assert RaoPeakCaller.e_ll(self.m, 2, 2, self.e, w=3, p=1) == 2/5

    def test_e_h(self):
        #assert RaoPeakCaller.e_h(self.m, 3, 3, self.e, w=3, p=0) == (9+45)/(9+9)
        assert RaoPeakCaller.e_h(self.m, 3, 3, self.e, w=3, p=1) == (3+33)/(6+6)
        assert RaoPeakCaller.e_h(self.m, 3, 3, self.e, w=3, p=2) == (0+18)/(3+3)
        assert np.isnan(RaoPeakCaller.e_h(self.m, 3, 3, self.e, w=3, p=3))

        # change w
        assert RaoPeakCaller.e_h(self.m, 3, 3, self.e, w=2, p=1) == (3+15)/6
        assert np.isnan(RaoPeakCaller.e_h(self.m, 3, 3, self.e, w=1, p=1))
        # change p and w
        #assert RaoPeakCaller.e_h(self.m, 3, 3, self.e, w=1, p=0) == (6+12)/6

    def test_e_v(self):
        #assert RaoPeakCaller.e_v(self.m, 3, 3, self.e, w=3, p=0) == (27+27)/(9+9)
        assert RaoPeakCaller.e_v(self.m, 3, 3, self.e, w=3, p=1) == (18+18)/(6+6)
        assert RaoPeakCaller.e_v(self.m, 3, 3, self.e, w=3, p=2) == (9+9)/(3+3)
        assert np.isnan(RaoPeakCaller.e_v(self.m, 3, 3, self.e, w=3, p=3))

        # change w
        assert RaoPeakCaller.e_v(self.m, 3, 3, self.e, w=2, p=1) == (18+18)/12
        assert np.isnan(RaoPeakCaller.e_v(self.m, 3, 3, self.e, w=1, p=1))
        # change p and w
        #assert RaoPeakCaller.e_v(self.m, 3, 3, self.e, w=1, p=0) == (9+9)/6

    def test_e_d(self):
        #assert RaoPeakCaller.e_d(self.m, 3, 3, self.e, w=3, p=0) == (9+9+45+45)/(9*4)
        assert RaoPeakCaller.e_d(self.m, 3, 3, self.e, w=3, p=1) == (7+7+41+41)/(8*4)
        assert RaoPeakCaller.e_d(self.m, 3, 3, self.e, w=3, p=2) == (3+3+27+27)/(5*4)
        assert np.isnan(RaoPeakCaller.e_d(self.m, 3, 3, self.e, w=3, p=3))

        # change w
        assert RaoPeakCaller.e_d(self.m, 3, 3, self.e, w=2, p=1) == (4+4+14+14)/(3*4)
        assert np.isnan(RaoPeakCaller.e_d(self.m, 3, 3, self.e, w=1, p=1))
        # change p and w
        #assert RaoPeakCaller.e_d(self.m, 3, 3, self.e, w=1, p=0) == (2+2+4+4)/4

    def test_find_chunk(self):
        assert RaoPeakCaller.find_chunk(None) is None
        assert RaoPeakCaller.find_chunk(0) == 0
        assert RaoPeakCaller.find_chunk(1) == 1
        assert RaoPeakCaller.find_chunk(1.001) == 1
        assert RaoPeakCaller.find_chunk(1.5) == 2
        assert RaoPeakCaller.find_chunk(1.7) == 3
        assert RaoPeakCaller.find_chunk(30) == 15
        assert RaoPeakCaller.find_chunk(1024) == 31

    def test_call_peaks(self):
        dir = os.path.dirname(os.path.realpath(__file__))
        hic_10kb = fanc.load(dir + "/test_peaks/rao2014.chr11_77400000_78600000.hic", mode='r')

        peak_caller = RaoPeakCaller()
        peaks = peak_caller.call_peaks(hic_10kb)

        assert len(peaks.edges) == 6525

        valid_peaks = []

        has_43_57 = False
        for peak in peaks.edges:
            if peak.fdr_ll < 0.1 and peak.fdr_v < 0.1 and peak.fdr_h < 0.1 and peak.fdr_d < 0.1:
                valid_peaks.append(peak)
            if peak.source == 43 and peak.sink == 57:
                has_43_57 = True

        assert len(valid_peaks) == 134
        assert has_43_57
        hic_10kb.close()
        peaks.close()

    def test_merge_peaks(self):
        directory = os.path.dirname(os.path.realpath(__file__))
        peaks = RaoPeakInfo(directory + "/test_peaks/rao2014.chr11_77400000_78600000.peaks_filtered", mode='r')

        merged_peaks = peaks.merged_peaks()
        assert len(merged_peaks) < len(peaks)
        assert len(merged_peaks) == 24
        peaks.close()
        merged_peaks.close()


class TestOverlapPeaks:
    def setup_method(self, method):
        peaks = [
            [(10, 12), (1, 4), (15, 8)],
            [(11, 12), (5, 8), (15.2, 7.8)],
            [(10.5, 11.8), (5.5, 8.1)],
        ]
        regions = [GenomicRegion('chr1', a + 1, b, ix=i)
                   for i, (a, b) in enumerate(pairwise(np.arange(0, 10001, 100)))]

        self.peaks = {}
        for i in range(3):
            p = fanc.peaks.PeakInfo()
            p.add_regions(regions)
            edges = [fanc.peaks.Peak(x=x, y=y, source=math.floor(x), sink=math.floor(y), weight=1)
                     for x, y in (tuple(sorted(xy)) for xy in peaks[i])]
            p.add_edges(edges)
            p.flush()
            self.peaks[i] = p

    def teardown_method(self, method):
        for p in self.peaks.values():
            p.close()

    def test_overlap(self):
        stats, merged = fanc.peaks.overlap_peaks(self.peaks, max_distance=100)

        expected = {
            (0, 1, 2): 1,
            (0,): 1,
            (1, 2): 1,
            (0, 1): 1,
        }
        assert all(len(merged[frozenset(x)]) == n for x, n in expected.items())
        assert all(stats["n"] == 1)

        for p in merged.values():
            p.close()


class TestPeakInfoLazy:
    """
    PeakInfo.peaks(lazy=True) must return lazy peaks (previously the lazy
    peak object was silently discarded) with the same values as non-lazy
    peaks, including when distances are converted to base pairs.
    """
    def setup_method(self, method):
        from fanc.peaks import PeakInfo
        from fanc.matrix import Edge
        self.peaks = PeakInfo()
        self.peaks.add_regions([GenomicRegion(chromosome='chr1', start=i * 1000 + 1, end=(i + 1) * 1000)
                                for i in range(10)], preserve_attributes=False)
        self.peaks.add_edge(Edge(source=1, sink=5, weight=3.0, x=1.5, y=5.5, radius=2.0))
        self.peaks.add_edge(Edge(source=2, sink=8, weight=4.0, x=2.0, y=8.0, radius=0.5))
        self.peaks.flush()

    def teardown_method(self, method):
        self.peaks.close()

    @staticmethod
    def _values(peaks):
        return [(p.source, p.sink, p.x, p.y, p.radius) for p in peaks]

    def test_lazy_peaks_are_lazy(self):
        from fanc.peaks import LazyPeak
        assert all(isinstance(p, LazyPeak) for p in self.peaks.peaks(lazy=True))

    def test_lazy_matches_non_lazy(self):
        for distances_in_bp in (False, True):
            lazy = self._values(self.peaks.peaks(lazy=True, distances_in_bp=distances_in_bp))
            non_lazy = self._values(self.peaks.peaks(lazy=False, distances_in_bp=distances_in_bp))
            assert lazy == non_lazy

    def test_distances_in_bp(self):
        values = self._values(self.peaks.peaks(lazy=True, distances_in_bp=True))
        assert values == [(1, 5, 1500, 5500, 2000), (2, 8, 2000, 8000, 500)]

    def test_to_bedpe_uses_bp_radius(self, tmpdir):
        bedpe = os.path.join(str(tmpdir), 'peaks.bedpe')
        self.peaks.to_bedpe(bedpe)
        with open(bedpe) as f:
            first = f.readline().split('\t')
            second = f.readline().split('\t')
        # region 1 is chr1:1001-2000, widened by the radius of 2 bins (2000bp);
        # BEDPE starts are 0-based and cannot be negative (DOM-20)
        assert first[:3] == ['chr1', '0', str(2000 + 2000)]
        # region 2 is chr1:2001-3000, widened by 500bp: 0-based start 1500
        assert second[:3] == ['chr1', str(2001 - 500 - 1), str(3000 + 500)]


class TestRaoPeakInfoFilterMasks:
    def setup_method(self, method):
        from fanc.matrix import Edge
        self.peaks = RaoPeakInfo()
        self.peaks.add_regions([GenomicRegion(chromosome='chr1', start=i * 1000 + 1, end=(i + 1) * 1000)
                                for i in range(6)])
        # (observed, fdr): fails observed only, fails fdr only, passes both, fails both
        values = [(1, .01), (5, .2), (8, .01), (2, .3)]
        self.peaks.add_edges([Edge(source=0, sink=i + 2, weight=1, uncorrected=observed,
                                   fdr_ll=fdr, fdr_h=fdr, fdr_v=fdr, fdr_d=fdr)
                              for i, (observed, fdr) in enumerate(values)])

    def teardown_method(self, method):
        self.peaks.close()

    def test_observed_and_fdr_masks_are_separate(self):
        # filter_observed registered its mask under the name 'fdr', merging
        # its counts with the FDR filter
        self.peaks.filter_fdr(0.1, queue=True)
        self.peaks.filter_observed(4, queue=True)
        self.peaks.run_queued_filters()

        assert self.peaks.get_mask('observed').ix != self.peaks.get_mask('fdr').ix
        assert dict(self.peaks.mask_statistics(self.peaks._edges)) == {
            'valid': 1, 'fdr': 2, 'observed': 2}
        assert [(p.source, p.sink) for p in self.peaks.edges()] == [(0, 4)]
