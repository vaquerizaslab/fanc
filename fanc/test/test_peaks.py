"""
Tests for fanc/peaks.py: HICCUPS-style loop calling (RaoPeakCaller and
process_matrix_segment_intra), lambda-chunk FDRs, the pixel and merged
peak containers (RaoPeakInfo, PeakInfo), peak filters, pixel merging,
overlap of peak calls, and the peak overlay plots that consume them.

Neighbourhood sums are checked against brute-force index sets that follow
the definitions in Rao et al. (2014): for pixel (i, j) with peak width p and
window w,

- lower-left: rows i+1..i+w, cols j-w..j-1, minus rows i+1..i+p, cols j-p..j-1
- horizontal: rows i-1..i+1, cols j-w..j+w, minus cols j-p..j+p
- vertical: rows i-w..i+w, cols j-1..j+1, minus rows i-p..i+p
- donut: the (2w+1) square, minus the (2p+1) square and the row and
  column through the pixel

Synthetic Hi-C matrices have a smooth distance decay plus added contacts at
chosen "loop" pixels, so the loop pixels are known.

Regression tests for bugs found in the peaks audit carry a
``# Regression PEAK-n`` comment (see AUDIT.md, section 9).
"""
from __future__ import division

import math
import os
import subprocess
import sys
import textwrap
from collections import defaultdict

import msgpack
import msgpack_numpy
import numpy as np
import pytest
from genomic_regions import GenomicRegion
from scipy.stats import poisson

import fanc
import fanc.peaks as peaks_module
from fanc.hic import Hic
from fanc.matrix import Edge, RegionMatrix
from fanc.peaks import (DistancePeakFilter, EnrichmentPeakFilter, FdrPeakFilter, FdrSumFilter,
                        LazyPeak, MappabilityPeakFilter, ObservedPeakFilter, Peak, PeakFilter,
                        PeakInfo, RaoMergedPeakFilter, RaoPeakCaller, RaoPeakFilter, RaoPeakInfo,
                        overlap_peaks, process_matrix_segment_intra)
from fanc.tools.general import pairwise

msgpack_numpy.patch()

TEST_DIR = os.path.dirname(os.path.realpath(__file__))
REPO_DIR = os.path.dirname(os.path.dirname(TEST_DIR))
BS = 10000

RESULT_FIELDS = ('source', 'sink', 'weight', 'w', 'p', 'uncorrected', 'll_sum',
                 'e_ll', 'e_v', 'e_h', 'e_d',
                 'e_ll_chunk', 'e_v_chunk', 'e_h_chunk', 'e_d_chunk',
                 'mappability_ll', 'mappability_v', 'mappability_h', 'mappability_d')
RESULT_COLUMNS = set(RESULT_FIELDS)

PEAK_FIELDS = ('source', 'sink', 'weight', 'uncorrected', 'w', 'p', 'll_sum',
               'e_ll', 'e_h', 'e_v', 'e_d', 'oe_ll', 'oe_h', 'oe_v', 'oe_d',
               'e_ll_chunk', 'e_h_chunk', 'e_v_chunk', 'e_d_chunk',
               'mappability_ll', 'mappability_h', 'mappability_v', 'mappability_d',
               'fdr_ll', 'fdr_h', 'fdr_v', 'fdr_d')


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def make_regions(n, bin_size=BS, chromosome='chr1'):
    return [GenomicRegion(chromosome=chromosome, start=i * bin_size + 1, end=(i + 1) * bin_size)
            for i in range(n)]


def decay(d):
    return 200.0 / (1 + d)


def make_hic(spec=(('chr1', 40),), bin_size=BS, loops=None, skip=(), bias=None, inter=None,
             file_name=None):
    """
    Hic with integer distance-decay contacts plus added contacts at loop pixels.

    :param spec: (chromosome, number of bins) tuples
    :param loops: dict {(global i, global j): added contacts}
    :param skip: global bin indices without any contact (unmappable)
    :param bias: optional bias vector (normalised = raw * b_i * b_j)
    :param inter: optional constant inter-chromosomal count
    """
    loops = loops or {}
    hic = Hic(file_name=file_name, mode='w')
    regions = []
    blocks = []
    offset = 0
    for chromosome, n in spec:
        regions += make_regions(n, bin_size, chromosome)
        blocks.append((offset, n))
        offset += n
    hic.add_regions(regions)

    edges = []
    for o, n in blocks:
        for i in range(o, o + n):
            for j in range(i, o + n):
                if i in skip or j in skip:
                    continue
                edges.append(Edge(i, j, weight=float(round(decay(j - i)) + loops.get((i, j), 0))))
    if inter is not None:
        for a, (o1, n1) in enumerate(blocks):
            for o2, n2 in blocks[a + 1:]:
                for i in range(o1, o1 + n1):
                    for j in range(o2, o2 + n2):
                        if i not in skip and j not in skip:
                            edges.append(Edge(i, j, weight=float(inter)))
    hic.add_edges(edges)
    hic.flush()
    if bias is not None:
        hic.region_data('bias', np.asarray(bias, dtype=float))
    return hic


def neighbourhood(kind, i, j, w, p, shape):
    """Brute-force set of matrix indices in a neighbourhood of pixel (i, j)."""
    rows, cols = shape
    if kind == 'll':
        outer = {(r, c) for r in range(i + 1, i + w + 1) for c in range(j - w, j)}
        inner = {(r, c) for r in range(i + 1, i + p + 1) for c in range(j - p, j)}
        cells = outer - inner
    elif kind == 'h':
        outer = {(r, c) for r in range(i - 1, i + 2) for c in range(j - w, j + w + 1)}
        inner = {(r, c) for r in range(i - 1, i + 2) for c in range(j - p, j + p + 1)}
        cells = outer - inner
    elif kind == 'v':
        outer = {(r, c) for r in range(i - w, i + w + 1) for c in range(j - 1, j + 2)}
        inner = {(r, c) for r in range(i - p, i + p + 1) for c in range(j - 1, j + 2)}
        cells = outer - inner
    elif kind == 'd':
        outer = {(r, c) for r in range(i - w, i + w + 1) for c in range(j - w, j + w + 1)}
        inner = {(r, c) for r in range(i - p, i + p + 1) for c in range(j - p, j + p + 1)}
        cross = {(r, c) for (r, c) in outer if r == i or c == j}
        cells = outer - inner - cross
    else:
        raise ValueError(kind)
    return {(r, c) for r, c in cells if 0 <= r < rows and 0 <= c < cols}


def brute_sum(m, cells):
    m = np.ma.asarray(m)
    mask = np.ma.getmaskarray(m)
    return sum(float(m.data[r, c]) for r, c in cells if not mask[r, c])


def brute_mappable_fraction(mask, cells):
    if len(cells) == 0:
        return float('nan')
    return 1 - sum(1 for r, c in cells if mask[r, c]) / len(cells)


def run_segment(m, e, mappable=None, c=None, w=3, p=1, min_locus_dist=None, min_ll_reads=0,
                min_mappable=0., max_w=20, offset=0, max_locus_dist=None):
    """Run process_matrix_segment_intra on a whole (square) matrix."""
    n = m.shape[0]
    mappable = np.ones(n, dtype=bool) if mappable is None else np.asarray(mappable, dtype=bool)
    c = np.ones(n) if c is None else np.asarray(c, dtype=float)
    min_locus_dist = p if min_locus_dist is None else min_locus_dist
    args = msgpack.dumps([np.asarray(m, dtype=float), [float(x) for x in e], offset,
                          (0, n), (0, n), mappable, c, (0, n), (0, n), mappable, c,
                          w, p, min_locus_dist, min_ll_reads, min_mappable, max_w, max_locus_dist])
    columns = msgpack.loads(process_matrix_segment_intra(args), strict_map_key=False)
    assert set(columns) == RESULT_COLUMNS
    columns = {key: np.asarray(value).tolist() for key, value in columns.items()}
    rows = [dict(zip(columns, values)) for values in zip(*columns.values())]
    return {(r['source'], r['sink']): r for r in rows}


def peak_tuples(peak_info, fields=PEAK_FIELDS):
    return sorted(tuple(getattr(p, f) for f in fields) for p in peak_info.peaks())


def rao_peak_info(pixels, n=100, bin_size=BS, chromosome='chr1', extra_regions=()):
    """RaoPeakInfo with pixels (source, sink, weight[, dict of extra fields])."""
    info = RaoPeakInfo()
    info.add_regions(make_regions(n, bin_size, chromosome) + list(extra_regions))
    edges = []
    for pixel in pixels:
        source, sink, weight = pixel[:3]
        fields = dict(uncorrected=int(weight), e_d=weight / 4, e_ll=weight / 4, e_h=weight / 4,
                      e_v=weight / 4, fdr_d=.01, fdr_ll=.02, fdr_h=.03, fdr_v=.04)
        if len(pixel) > 3:
            fields.update(pixel[3])
        edges.append(Edge(source=source, sink=sink, weight=weight, **fields))
    info.add_edges(edges)
    info.flush()
    return info


class FakePeak(object):
    """Attribute container for filter tests."""
    def __init__(self, **kwargs):
        defaults = dict(source=0, sink=10, uncorrected=10, weight=10.,
                        e_d=1., e_ll=1., e_h=1., e_v=1.,
                        oe_d=3., oe_ll=3., oe_h=3., oe_v=3.,
                        fdr_d=0., fdr_ll=0., fdr_h=0., fdr_v=0.,
                        mappability_d=1., mappability_ll=1., mappability_h=1., mappability_v=1.,
                        radius=0., q_value_sum=0.)
        defaults.update(kwargs)
        self.__dict__.update(defaults)


# ---------------------------------------------------------------------------
# neighbourhood sums and expected values
# ---------------------------------------------------------------------------

SUM_FUNCTIONS = {
    'll': RaoPeakCaller.e_ll_sum,
    'h': RaoPeakCaller.e_h_sum,
    'v': RaoPeakCaller.e_v_sum,
    'd': RaoPeakCaller.e_d_sum,
}
EXPECTED_FUNCTIONS = {
    'll': RaoPeakCaller.e_ll,
    'h': RaoPeakCaller.e_h,
    'v': RaoPeakCaller.e_v,
    'd': RaoPeakCaller.e_d,
}
POSITIONS = [(0, 0), (0, 5), (1, 14), (5, 9), (7, 7), (13, 2), (14, 14), (3, 12), (12, 13)]
WIDTHS = [(1, 0), (2, 1), (3, 1), (3, 2), (5, 2), (4, 4)]


class TestNeighbourhoodSums:
    def setup_method(self, method):
        rng = np.random.default_rng(42)
        self.m = rng.integers(0, 20, size=(15, 15)).astype(float)
        mask = rng.random((15, 15)) < 0.2
        self.mm = np.ma.masked_array(self.m, mask=mask)

    @pytest.mark.parametrize('kind', ['ll', 'h', 'v', 'd'])
    def test_sums_match_brute_force(self, kind):
        for i, j in POSITIONS:
            for w, p in WIDTHS:
                cells = neighbourhood(kind, i, j, w, p, self.m.shape)
                assert SUM_FUNCTIONS[kind](self.m, i, j, w, p) == pytest.approx(brute_sum(self.m, cells))

    @pytest.mark.parametrize('kind', ['h', 'v', 'd'])
    def test_masked_sums_match_brute_force(self, kind):
        for i, j in POSITIONS:
            if self.mm.mask[i, j]:
                continue
            for w, p in WIDTHS:
                cells = neighbourhood(kind, i, j, w, p, self.m.shape)
                value = SUM_FUNCTIONS[kind](self.mm, i, j, w, p)
                assert float(np.ma.filled(value, 0)) == pytest.approx(brute_sum(self.mm, cells))

    def test_ll_sum_is_lower_left_sum(self):
        for i, j in POSITIONS:
            for w, p in WIDTHS:
                assert RaoPeakCaller.ll_sum(self.m, i, j, w, p) == RaoPeakCaller.e_ll_sum(self.m, i, j, w, p)

    def test_masked_ll_sum_with_unmasked_inner_square(self):
        m = np.ma.masked_array(self.m, mask=np.zeros_like(self.m, dtype=bool))
        m[9, 2] = np.ma.masked  # in the lower-left of (5, 6) for w=4, outside its p=1 inner square
        cells = neighbourhood('ll', 5, 6, 4, 1, m.shape)
        assert RaoPeakCaller.ll_sum(m, 5, 6, 4, 1) == pytest.approx(brute_sum(m, cells))

    # Regression PEAK-8
    def test_p0_with_masked_array(self):
        m = np.ma.masked_array(self.m, mask=np.zeros_like(self.m, dtype=bool))
        for i, j in [(5, 9), (3, 12), (7, 7)]:
            cells = neighbourhood('ll', i, j, 3, 0, m.shape)
            assert RaoPeakCaller.ll_sum(m, i, j, 3, 0) == pytest.approx(brute_sum(m, cells))
            assert RaoPeakCaller.e_ll_sum(m, i, j, 3, 0) == pytest.approx(brute_sum(m, cells))

    def test_p0_without_mask(self):
        for i, j in [(5, 9), (3, 12), (7, 7)]:
            cells = neighbourhood('ll', i, j, 3, 0, self.m.shape)
            assert RaoPeakCaller.ll_sum(self.m, i, j, 3, 0) == pytest.approx(brute_sum(self.m, cells))

    def test_fully_masked_donut_is_zero(self):
        m = np.ma.masked_all((9, 9))
        assert RaoPeakCaller.e_d_sum(m, 4, 4, 3, 1) == 0

    # Regression PEAK-8
    def test_fully_masked_lower_left_is_zero(self):
        m = np.ma.masked_all((9, 9))
        assert RaoPeakCaller.ll_sum(m, 2, 6, 3, 1) == 0

    @pytest.mark.parametrize('kind', ['ll', 'h', 'v', 'd'])
    def test_expected_values(self, kind):
        e = np.add.outer(np.arange(15), np.arange(15)) / 7.0 + 1
        for i, j in [(5, 9), (3, 12), (7, 7)]:
            for w, p in [(3, 1), (5, 2)]:
                cells = neighbourhood(kind, i, j, w, p, self.m.shape)
                expected = brute_sum(self.m, cells) / brute_sum(e, cells) * e[i, j]
                assert EXPECTED_FUNCTIONS[kind](self.m, i, j, e, w=w, p=p) == pytest.approx(expected)

    def test_expected_value_of_empty_neighbourhood_is_nan(self):
        with np.errstate(divide='ignore', invalid='ignore'):
            assert np.isnan(RaoPeakCaller.e_ll(self.m, 5, 9, np.ones((15, 15)), w=2, p=2))


class TestRaoPeakCaller:
    """Original hand-computed neighbourhood tests and the real-data peak call."""
    def setup_method(self, method):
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
        # p = 0: see TestNeighbourhoodSums.test_p0_with_masked_array (PEAK-8)
        assert RaoPeakCaller.ll_sum(self.m, 3, 3, w=3, p=1) == 7
        assert RaoPeakCaller.ll_sum(self.m, 3, 3, w=3, p=2) == 3
        assert RaoPeakCaller.ll_sum(self.m, 3, 3, w=3, p=3) == 0
        # change w
        assert RaoPeakCaller.ll_sum(self.m, 3, 3, w=4, p=1) == 7
        assert RaoPeakCaller.ll_sum(self.m, 3, 3, w=2, p=1) == 4
        assert RaoPeakCaller.ll_sum(self.m, 3, 3, w=1, p=1) == 0

        # edge case
        assert RaoPeakCaller.ll_sum(self.m, 2, 2, w=3, p=1) == 2

    def test_e_ll(self):
        assert RaoPeakCaller.e_ll(self.m, 3, 3, self.e, w=3, p=1) == 7/8
        assert RaoPeakCaller.e_ll(self.m, 3, 3, self.e, w=3, p=2) == 3/5
        assert np.isnan(RaoPeakCaller.e_ll(self.m, 3, 3, self.e, w=3, p=3))

        # change w
        assert RaoPeakCaller.e_ll(self.m, 3, 3, self.e, w=2, p=1) == 4/3
        assert np.isnan(RaoPeakCaller.e_ll(self.m, 3, 3, self.e, w=1, p=1))

        # edge case
        assert RaoPeakCaller.e_ll(self.m, 2, 2, self.e, w=3, p=1) == 2/5

    def test_e_h(self):
        assert RaoPeakCaller.e_h(self.m, 3, 3, self.e, w=3, p=0) == (9+45)/(9+9)
        assert RaoPeakCaller.e_h(self.m, 3, 3, self.e, w=3, p=1) == (3+33)/(6+6)
        assert RaoPeakCaller.e_h(self.m, 3, 3, self.e, w=3, p=2) == (0+18)/(3+3)
        assert np.isnan(RaoPeakCaller.e_h(self.m, 3, 3, self.e, w=3, p=3))

        # change w
        assert RaoPeakCaller.e_h(self.m, 3, 3, self.e, w=2, p=1) == (3+15)/6
        assert np.isnan(RaoPeakCaller.e_h(self.m, 3, 3, self.e, w=1, p=1))

    def test_e_v(self):
        assert RaoPeakCaller.e_v(self.m, 3, 3, self.e, w=3, p=1) == (18+18)/(6+6)
        assert RaoPeakCaller.e_v(self.m, 3, 3, self.e, w=3, p=2) == (9+9)/(3+3)
        assert np.isnan(RaoPeakCaller.e_v(self.m, 3, 3, self.e, w=3, p=3))

        # change w
        assert RaoPeakCaller.e_v(self.m, 3, 3, self.e, w=2, p=1) == (18+18)/12
        assert np.isnan(RaoPeakCaller.e_v(self.m, 3, 3, self.e, w=1, p=1))

    def test_e_d(self):
        assert RaoPeakCaller.e_d(self.m, 3, 3, self.e, w=3, p=1) == (7+7+41+41)/(8*4)
        assert RaoPeakCaller.e_d(self.m, 3, 3, self.e, w=3, p=2) == (3+3+27+27)/(5*4)
        assert np.isnan(RaoPeakCaller.e_d(self.m, 3, 3, self.e, w=3, p=3))

        # change w
        assert RaoPeakCaller.e_d(self.m, 3, 3, self.e, w=2, p=1) == (4+4+14+14)/(3*4)
        assert np.isnan(RaoPeakCaller.e_d(self.m, 3, 3, self.e, w=1, p=1))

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

        # 134 before the audit; the Benjamini-Hochberg fix (PEAK-1) no longer
        # gives the highest value of every lambda chunk an FDR of 0
        assert len(valid_peaks) == 121
        assert has_43_57
        assert any(p.source == 43 and p.sink == 57 for p in valid_peaks)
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


# ---------------------------------------------------------------------------
# lambda chunks and FDR
# ---------------------------------------------------------------------------

class TestFindChunk:
    def test_nan_and_infinite(self):
        assert RaoPeakCaller.find_chunk(float('nan')) is None
        assert RaoPeakCaller.find_chunk(np.float64('inf')) is None

    def test_below_one(self):
        assert RaoPeakCaller.find_chunk(0.999) == 0
        assert RaoPeakCaller.find_chunk(-3) == 0

    def test_chunk_bounds_contain_value(self):
        # chunk k covers [2^((k-1)/3), 2^(k/3)): its upper bound (used as the
        # Poisson lambda) is never below the value
        for value in np.exp(np.linspace(0.01, 10, 200)):
            chunk = RaoPeakCaller.find_chunk(value)
            assert 2 ** ((chunk - 1) / 3) <= value * (1 + 1e-12)
            assert value < 2 ** (chunk / 3) * (1 + 1e-12)

    def test_custom_chunk_function(self):
        assert RaoPeakCaller.find_chunk(10, chunk_func=lambda x: x) == 11


def bh_reference(distribution, chunk):
    """
    Benjamini-Hochberg q-values for all pixels of one lambda chunk, with the
    Poisson p-value P(X >= observed) at the chunk's upper lambda.
    """
    lam = 2 ** (chunk / 3)
    total = sum(distribution.values())
    # pixels sorted by p-value (rank 1: smallest p); tied pixels share
    # the largest rank of their group
    pixels = sorted((o for o, count in distribution.items() for _ in range(count)), reverse=True)
    n = len(pixels)
    p_values = [poisson(lam).sf(o - 1) for o in pixels]
    q = [0.] * n
    running = 1.
    for k in range(n - 1, -1, -1):
        rank = max(r + 1 for r in range(n) if p_values[r] <= p_values[k])
        running = min(running, p_values[k] * n / rank)
        q[k] = min(1., running)
    return {o: q[pixels.index(o)] for o in distribution}


def chunk_distribution(counts):
    d = {}
    for e_type in ('ll', 'h', 'v', 'd'):
        d[e_type] = defaultdict(lambda: defaultdict(int))
        for chunk, values in counts.items():
            for observed, count in values.items():
                d[e_type][chunk][observed] = count
    return d


class TestFdrCutoffs:
    def test_all_types_chunks_and_observed_values(self):
        counts = {0: {0: 50, 1: 10, 2: 3}, 5: {0: 90, 3: 9, 10: 1}}
        fdr = RaoPeakCaller._get_fdr_cutoffs(chunk_distribution(counts))
        assert set(fdr) == {'ll', 'h', 'v', 'd'}
        for e_type in fdr:
            assert set(fdr[e_type]) == {0, 5}
            for chunk in counts:
                assert set(fdr[e_type][chunk]) == set(counts[chunk])
                assert all(0 <= v <= 1 for v in fdr[e_type][chunk].values())

    def test_insignificant_values_have_fdr_one(self):
        fdr = RaoPeakCaller._get_fdr_cutoffs(chunk_distribution({5: {0: 90, 3: 9, 10: 1}}))
        assert fdr['d'][5][0] == 1
        assert fdr['d'][5][3] == 1

    # Regression PEAK-1
    def test_benjamini_hochberg(self):
        counts = {5: {0: 60, 2: 20, 4: 10, 6: 6, 9: 3, 14: 1}}
        fdr = RaoPeakCaller._get_fdr_cutoffs(chunk_distribution(counts))
        reference = bh_reference(counts[5], 5)
        for observed, q in reference.items():
            assert fdr['d'][5][observed] == pytest.approx(q)

    # Regression PEAK-1
    def test_q_values_are_monotone(self):
        counts = {8: {0: 30, 3: 30, 5: 2, 6: 30, 9: 5, 12: 1, 20: 3}}
        fdr = RaoPeakCaller._get_fdr_cutoffs(chunk_distribution(counts))['d'][8]
        values = [fdr[o] for o in sorted(fdr)]
        assert all(a >= b for a, b in zip(values, values[1:]))

    # Regression PEAK-1
    def test_highest_observed_value_is_not_automatically_significant(self):
        # one pixel with 10 contacts among 100 at lambda 2^(5/3) ~ 3.2:
        # p = P(X >= 10) ~ 1.7e-3, q = p * 100 / 1 ~ 0.17
        fdr = RaoPeakCaller._get_fdr_cutoffs(chunk_distribution({5: {0: 90, 3: 9, 10: 1}}))
        assert fdr['d'][5][10] == pytest.approx(bh_reference({0: 90, 3: 9, 10: 1}, 5)[10])
        assert fdr['d'][5][10] > 0.1

    # Regression PEAK-1
    def test_single_pixel_chunk(self):
        # one pixel with 1 contact at lambda 3.2: q = p = P(X >= 1) ~ 0.96
        fdr = RaoPeakCaller._get_fdr_cutoffs(chunk_distribution({5: {1: 1}}))
        assert fdr['d'][5][1] == pytest.approx(poisson(2 ** (5 / 3)).sf(0))
        assert fdr['d'][5][1] == pytest.approx(bh_reference({1: 1}, 5)[1])

    # Regression PEAK-1
    def test_rounding_does_not_decide_highest_value(self):
        # ten values with 10% each: 1 - 10 * 0.1 is 1.1e-16, not 0, so the
        # highest value gets FDR 1; with four values (exact sum) it gets 0
        for n in (10, 4):
            counts = {o: 1 for o in range(30 - n, 30)}
            fdr = RaoPeakCaller._get_fdr_cutoffs(chunk_distribution({12: counts}))
            reference = bh_reference(counts, 12)[29]
            assert 0.001 < reference < 0.1
            assert fdr['d'][12][29] == pytest.approx(reference)


# ---------------------------------------------------------------------------
# matrix segments and per-pixel processing
# ---------------------------------------------------------------------------

class TestSegmentMatrixIntra:
    @pytest.mark.parametrize('n,chunk,w_max', [(23, 5, 3), (10, 50, 4), (12, 4, 0), (1, 3, 2)])
    def test_upper_triangle_blocks_covered_once(self, n, chunk, w_max):
        seen = defaultdict(int)
        for i_range, i_inspect, j_range, j_inspect in RaoPeakCaller.segment_matrix_intra(n, chunk, w_max):
            assert i_range == (max(0, i_inspect[0] - w_max), min(n, i_inspect[0] + chunk + w_max))
            assert j_range == (max(0, j_inspect[0] - w_max), min(n, j_inspect[0] + chunk + w_max))
            assert i_inspect[1] == min(i_inspect[0] + chunk, n)
            assert j_inspect[1] == min(j_inspect[0] + chunk, n)
            for i in range(*i_inspect):
                for j in range(*j_inspect):
                    seen[(i, j)] += 1
        assert all(v == 1 for v in seen.values())
        for i in range(n):
            for j in range(i, n):
                assert seen[(i, j)] == 1

    # Regression PEAK-11
    @pytest.mark.parametrize('max_distance', [0, 3, 7, 12, 30])
    def test_max_distance(self, max_distance):
        n, chunk = 40, 5
        seen = set()
        for _, i_inspect, _, j_inspect in RaoPeakCaller.segment_matrix_intra(n, chunk, 2, max_distance):
            # every segment has pixels within the maximum distance
            assert j_inspect[0] - (i_inspect[1] - 1) <= max_distance
            seen.update((i, j) for i in range(*i_inspect) for j in range(*j_inspect))
        assert all((i, j) in seen for i in range(n) for j in range(i, min(n, i + max_distance + 1)))


class TestProcessMatrixSegment:
    def setup_method(self, method):
        n = 30
        d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
        self.n = n
        self.e = [decay(x) for x in range(n)]
        self.m = np.round(decay(d))
        self.m[5, 20] += 60
        self.m[20, 5] += 60

    def test_pixels_by_distance(self):
        results = run_segment(self.m, self.e, w=3, p=1, min_locus_dist=2)
        expected = {(i, j) for i in range(self.n) for j in range(self.n) if j - i >= 3}
        assert set(results) == expected

    def test_offset_and_fields(self):
        results = run_segment(self.m, self.e, w=3, p=1, offset=100)
        r = results[(105, 120)]
        assert r['weight'] == self.m[5, 20]
        assert r['uncorrected'] == self.m[5, 20]
        assert r['w'] == 3
        assert r['p'] == 1

    def test_expected_values_match_brute_force(self):
        results = run_segment(self.m, self.e, w=3, p=1)
        e_matrix = np.array([[self.e[abs(i - j)] for j in range(self.n)] for i in range(self.n)])
        for (i, j) in [(5, 20), (0, 29), (2, 10), (10, 13), (25, 29)]:
            r = results[(i, j)]
            for kind in ('ll', 'h', 'v', 'd'):
                cells = neighbourhood(kind, i, j, r['w'], r['p'], self.m.shape)
                if not cells:
                    continue
                expected = brute_sum(self.m, cells) / brute_sum(e_matrix, cells) * e_matrix[i, j]
                assert r['e_' + kind] == pytest.approx(expected)

    def test_loop_pixel_is_enriched(self):
        results = run_segment(self.m, self.e, w=3, p=1)
        r = results[(5, 20)]
        for kind in ('ll', 'h', 'v', 'd'):
            assert r['weight'] / r['e_' + kind] > 3

    def test_bias_and_chunks(self):
        rng = np.random.default_rng(3)
        c = rng.uniform(0.5, 2, self.n)
        normalised = self.m * np.outer(c, c)
        results = run_segment(normalised, self.e, c=c, w=3, p=1)
        for (i, j) in [(5, 20), (3, 9)]:
            r = results[(i, j)]
            assert r['uncorrected'] == self.m[i, j]
            assert r['weight'] == pytest.approx(normalised[i, j])
            for kind in ('ll', 'h', 'v', 'd'):
                assert r['e_{}_chunk'.format(kind)] == RaoPeakCaller.find_chunk(r['e_' + kind] / (c[i] * c[j]))

    def test_unmappable_bins(self):
        mappable = np.ones(self.n, dtype=bool)
        mappable[[12, 13]] = False
        results = run_segment(self.m, self.e, mappable=mappable, w=3, p=1)
        assert not any(i in (12, 13) or j in (12, 13) for i, j in results)
        mask = np.zeros((self.n, self.n), dtype=bool)
        mask[~mappable] = True
        mask[:, ~mappable] = True
        mm = np.ma.masked_array(self.m, mask=mask)
        e_matrix = np.array([[self.e[abs(i - j)] for j in range(self.n)] for i in range(self.n)])
        em = np.ma.masked_array(e_matrix, mask=mask)
        for (i, j) in [(10, 16), (14, 18), (8, 13 + 3)]:
            r = results[(i, j)]
            for kind in ('h', 'v', 'd'):
                cells = neighbourhood(kind, i, j, 3, 1, self.m.shape)
                assert r['mappability_' + kind] == pytest.approx(brute_mappable_fraction(mask, cells))
                assert r['e_' + kind] == pytest.approx(brute_sum(mm, cells) / brute_sum(em, cells) * e_matrix[i, j])

    def test_min_mappable_fraction(self):
        mappable = np.ones(self.n, dtype=bool)
        mappable[[12, 13]] = False
        all_results = run_segment(self.m, self.e, mappable=mappable, w=3, p=1)
        results = run_segment(self.m, self.e, mappable=mappable, w=3, p=1, min_mappable=0.9)
        assert set(results) < set(all_results)
        for key, r in all_results.items():
            fractions = [r['mappability_' + k] for k in ('ll', 'v', 'h', 'd')]
            passes = all(np.isnan(f) or f >= 0.9 for f in fractions)
            assert (key in results) == passes

    def test_donut_mappability_cutoff(self):
        # unmappable bins 7 (row i-3) and 23 (column j+3) of pixel (10, 20):
        # lower-left, vertical and horizontal stay >= 0.75 mappable, the donut not
        mappable = np.ones(self.n, dtype=bool)
        mappable[[7, 23]] = False
        r = run_segment(self.m, self.e, mappable=mappable, w=3, p=1)[(10, 20)]
        assert min(r['mappability_ll'], r['mappability_v'], r['mappability_h']) >= .75
        assert r['mappability_d'] < .7
        assert (10, 20) not in run_segment(self.m, self.e, mappable=mappable, w=3, p=1, min_mappable=.7)

    def test_min_ll_reads_never_reached(self):
        results = run_segment(np.ones((self.n, self.n)), np.ones(self.n), w=3, p=1,
                              min_ll_reads=10 ** 6, max_w=6)
        assert results == {}

    def test_min_ll_reads_widening_reaches_threshold(self):
        # constant matrix of ones: the lower-left of an interior pixel has w^2 - p^2 reads
        results = run_segment(np.ones((self.n, self.n)), np.ones(self.n), w=3, p=1,
                              min_ll_reads=20, max_w=10)
        r = results[(5, 20)]
        assert r['ll_sum'] >= 20
        cells = neighbourhood('ll', 5, 20, r['w'], 1, (self.n, self.n))
        assert len(cells) >= 20

    # Regression PEAK-7
    def test_width_is_smallest_width_reaching_min_ll_reads(self):
        # w=3, p=1: 3*3 - 1 = 8 reads in the lower-left of an interior pixel
        results = run_segment(np.ones((self.n, self.n)), np.ones(self.n), w=3, p=1,
                              min_ll_reads=8, max_w=10)
        assert results[(5, 20)]['w'] == 3
        assert results[(5, 20)]['ll_sum'] == 8
        # 24 reads need w = 5
        results = run_segment(np.ones((self.n, self.n)), np.ones(self.n), w=3, p=1,
                              min_ll_reads=24, max_w=10)
        assert results[(5, 20)]['w'] == 5

    # Regression PEAK-7
    def test_threshold_reached_at_max_w(self):
        results = run_segment(np.ones((self.n, self.n)), np.ones(self.n), w=3, p=1,
                              min_ll_reads=8, max_w=3)
        assert (5, 20) in results

    # Regression PEAK-8
    def test_pixels_next_to_unmappable_bins_are_tested(self):
        mappable = np.ones(self.n, dtype=bool)
        mappable[10] = False
        results = run_segment(self.m, self.e, mappable=mappable, w=3, p=1, min_ll_reads=16)
        # row 9 (bin i+1 unmappable) and column 11 (bin j-1 unmappable)
        assert (9, 20) in results
        assert (2, 11) in results

    # Regression PEAK-8
    def test_p0_with_unmappable_bin(self):
        mappable = np.ones(self.n, dtype=bool)
        mappable[29] = False
        results = run_segment(self.m, self.e, mappable=mappable, w=3, p=0, min_locus_dist=1,
                              min_ll_reads=16)
        assert (5, 20) in results

    def test_p0_without_unmappable_bins(self):
        results = run_segment(self.m, self.e, w=3, p=0, min_locus_dist=1, min_ll_reads=16)
        assert (5, 20) in results

    # Regression PEAK-12
    def test_mappability_uses_widened_window(self):
        mappable = np.ones(self.n, dtype=bool)
        mappable[9] = False  # in the lower-left of (5, 20) only for w >= 4
        ones = np.ones((self.n, self.n))
        results = run_segment(ones, np.ones(self.n), mappable=mappable, w=3, p=1,
                              min_ll_reads=12, max_w=10)
        r = results[(5, 20)]
        mask = np.zeros((self.n, self.n), dtype=bool)
        mask[9] = True
        mask[:, 9] = True
        cells = neighbourhood('ll', 5, 20, r['w'], 1, mask.shape)
        assert r['mappability_ll'] == pytest.approx(brute_mappable_fraction(mask, cells))
        assert r['mappability_ll'] < 1


# ---------------------------------------------------------------------------
# job processing
# ---------------------------------------------------------------------------

def fake_result(source, sink, weight=10., observed=10, e=(2., 2., 2., 2.), chunks=(3, 3, 3, 3)):
    e_ll, e_v, e_h, e_d = e
    return [source, sink, weight, 4, 1, observed, 30, e_ll, e_v, e_h, e_d,
            chunks[0], chunks[1], chunks[2], chunks[3], 1., .9, .8, .7]


def fake_job_output(results):
    """Columns of a segment job from result rows in RESULT_FIELDS order."""
    return msgpack.dumps({field: np.array([r[k] for r in results])
                          for k, field in enumerate(RESULT_FIELDS)})


class TestProcessJobs:
    def _run(self, monkeypatch, results):
        payload = [fake_job_output(results)]
        monkeypatch.setattr(peaks_module, '_process_jobs_locally', lambda jobs, n, pool=None: payload)
        caller = RaoPeakCaller(n_processes=1)
        info = RaoPeakInfo()
        info.add_regions(make_regions(20))
        distribution = {k: defaultdict(lambda: defaultdict(int)) for k in ('ll', 'h', 'v', 'd')}
        caller._process_jobs([], info, distribution)
        info.flush()
        return info, distribution

    def test_peaks_and_distribution(self, monkeypatch):
        info, distribution = self._run(monkeypatch, [fake_result(1, 5, e=(2., 4., 5., 8.)),
                                                     fake_result(2, 9, weight=0., observed=0)])
        peaks = list(info.peaks())
        assert len(peaks) == 1
        p = peaks[0]
        assert (p.source, p.sink, p.uncorrected, p.w, p.p, p.ll_sum) == (1, 5, 10, 4, 1, 30)
        assert (p.e_ll, p.e_v, p.e_h, p.e_d) == (2., 4., 5., 8.)
        assert (p.oe_ll, p.oe_v, p.oe_h, p.oe_d) == pytest.approx((5., 2.5, 2., 1.25))
        assert (p.mappability_ll, p.mappability_v, p.mappability_h, p.mappability_d) == \
            pytest.approx((1., .9, .8, .7))
        # zero-weight pixels count in the chunk distribution, but are not stored
        for e_type in ('ll', 'h', 'v', 'd'):
            assert distribution[e_type][3] == {10: 1, 0: 1}
        info.close()

    def test_distribution_counts_and_partitions(self, monkeypatch):
        # bins 0-9 on chr1, 10-19 on chr2: pixels of both chromosomes in one job
        results = [fake_result(1, 5), fake_result(2, 6), fake_result(11, 15, observed=3),
                   fake_result(12, 18, chunks=(3, 3, 3, 4))]
        payload = [fake_job_output(results)]
        monkeypatch.setattr(peaks_module, '_process_jobs_locally', lambda jobs, n, pool=None: payload)
        info = RaoPeakInfo()
        info.add_regions(make_regions(10) + make_regions(10, chromosome='chr2'))
        distribution = {k: defaultdict(lambda: defaultdict(int)) for k in ('ll', 'h', 'v', 'd')}
        RaoPeakCaller(n_processes=1)._process_jobs([], info, distribution)
        info.flush()
        assert distribution['ll'][3] == {10: 3, 3: 1}
        assert distribution['d'][3] == {10: 2, 3: 1}
        assert distribution['d'][4] == {10: 1}
        assert sorted((p.source, p.sink) for p in info.peaks()) == [(1, 5), (2, 6), (11, 15), (12, 18)]
        assert sorted((p.source, p.sink) for p in info.edges('chr2')) == [(11, 15), (12, 18)]
        info.close()

    # Regression PEAK-16
    def test_zero_expected_gives_undefined_enrichment(self, monkeypatch):
        info, _ = self._run(monkeypatch, [fake_result(1, 5, e=(2., 2., 0., 2.))])
        p = next(iter(info.peaks()))
        assert np.isnan(p.oe_h)
        assert p.oe_ll == 5.
        info.close()


class TestInternals:
    def test_empty_job_output(self, monkeypatch):
        payload = [msgpack.dumps({field: np.array([]) for field in RESULT_FIELDS})]
        monkeypatch.setattr(peaks_module, '_process_jobs_locally', lambda jobs, n, pool=None: payload)
        info = RaoPeakInfo()
        info.add_regions(make_regions(10))
        distribution = {k: defaultdict(lambda: defaultdict(int)) for k in ('ll', 'h', 'v', 'd')}
        RaoPeakCaller(n_processes=1)._process_jobs([], info, distribution)
        info.flush()
        assert len(info.edges) == 0
        assert all(len(d) == 0 for d in distribution.values())
        info.close()

    def test_append_pixels(self):
        info = RaoPeakInfo()
        info.add_regions(make_regions(10))  # regions not yet flushed
        peaks_module._append_pixels(info, {'source': np.array([], dtype=int), 'sink': np.array([], dtype=int)})
        peaks_module._append_pixels(info, {'source': np.array([1, 2]), 'sink': np.array([5, 7]),
                                           'weight': np.array([3., 4.])})
        info.flush()
        peaks = sorted((p.source, p.sink, p.weight, p.fdr_d, p.e_ll) for p in info.peaks())
        # columns not given get the column defaults
        assert peaks == [(1, 5, 3., 1., 1.), (2, 7, 4., 1., 1.)]
        info.close()

    def test_process_jobs_locally(self):
        jobs = [peaks_module._LocalJob(abs, (-x,)) for x in range(5)]
        assert peaks_module._process_jobs_locally(jobs, 1) == [0, 1, 2, 3, 4]
        assert peaks_module._process_jobs_locally(jobs, 2) == [0, 1, 2, 3, 4]

    def test_segment_matrix_shape_check(self):
        class FakeHic(object):
            def matrix(self, key):
                return np.ma.zeros((2, 2))
        regions = make_regions(5)
        with pytest.raises(ValueError):
            RaoPeakCaller._segment_matrix(FakeHic(), 'chr1', regions, (0, 3), (0, 3))

    def test_unknown_neighbourhood(self):
        with pytest.raises(ValueError):
            peaks_module._neighbourhood(lambda *args: 0, 'x', 1, 1, 1, 0)


# ---------------------------------------------------------------------------
# call_peaks
# ---------------------------------------------------------------------------

class SpyCaller(RaoPeakCaller):
    """Records the peak parameters instead of processing matrices."""
    def __init__(self, *args, **kwargs):
        RaoPeakCaller.__init__(self, *args, **kwargs)
        self.calls = []

    def _find_peaks_intra_chromosome(self, hic, chromosome, e, c, peak_info, mappable, ix_offset,
                                     observed_chunk_distribution, w, p, min_locus_dist, max_w):
        self.calls.append((p, w, min_locus_dist, ix_offset, len(c), max_w))


LOOPS = {(5, 20): 120, (40 + 8, 40 + 25): 100}


@pytest.fixture(scope='module')
def loop_hic():
    hic = make_hic(spec=(('chr1', 40), ('chr2', 40)), loops=LOOPS, inter=1)
    yield hic
    hic.close()


@pytest.fixture(scope='module')
def loop_peaks(loop_hic):
    peaks = RaoPeakCaller(n_processes=1).call_peaks(loop_hic)
    yield peaks
    peaks.close()


class TestCallPeaks:
    def test_only_intra_pixels_beyond_min_distance(self, loop_peaks):
        peaks = list(loop_peaks.peaks())
        assert len(peaks) > 0
        for p in peaks:
            assert (p.source < 40) == (p.sink < 40)
            # 10 kb: p = 2, min_locus_dist = p
            assert p.sink - p.source >= 4

    def test_loop_pixels_are_most_significant(self, loop_peaks):
        by_pixel = {(p.source, p.sink): p for p in loop_peaks.peaks()}
        for pixel in LOOPS:
            loop = by_pixel[pixel]
            assert loop.uncorrected == round(decay(pixel[1] - pixel[0])) + LOOPS[pixel]
            for kind in ('ll', 'h', 'v', 'd'):
                assert getattr(loop, 'oe_' + kind) > 2
                assert getattr(loop, 'fdr_' + kind) < 1e-6
            assert RaoPeakFilter().valid_peak(loop)

    def test_fdrs_are_assigned(self, loop_peaks):
        fdrs = np.array([[p.fdr_ll, p.fdr_h, p.fdr_v, p.fdr_d] for p in loop_peaks.peaks()])
        assert np.all((fdrs >= 0) & (fdrs <= 1))
        assert np.any(fdrs < 1)

    def test_rao_filter_keeps_loops(self, loop_hic):
        peaks = RaoPeakCaller(n_processes=1).call_peaks(loop_hic)
        peaks.filter_rao()
        assert {(p.source, p.sink) for p in peaks.peaks()} >= set(LOOPS)
        peaks.close()

    def test_segments_do_not_change_results(self, loop_hic, loop_peaks):
        peaks = RaoPeakCaller(n_processes=1, slice_size=7).call_peaks(loop_hic)
        a = np.array(peak_tuples(peaks), dtype=float)
        b = np.array(peak_tuples(loop_peaks), dtype=float)
        assert a.shape == b.shape
        assert np.allclose(a, b, rtol=1e-5, atol=1e-6)
        # lambda chunks (and so FDRs) do not depend on rounding differences
        chunks = [PEAK_FIELDS.index('e_{}_chunk'.format(k)) for k in ('ll', 'h', 'v', 'd')]
        assert np.array_equal(a[:, chunks], b[:, chunks])
        peaks.close()

    # Regression PEAK-11
    def test_max_locus_dist(self, loop_hic, loop_peaks):
        peaks = RaoPeakCaller(n_processes=1, slice_size=7, max_locus_dist=12).call_peaks(loop_hic)
        pixels = {(p.source, p.sink) for p in peaks.peaks()}
        expected = {(p.source, p.sink) for p in loop_peaks.peaks() if p.sink - p.source <= 12}
        assert pixels == expected
        peaks.close()

    def test_max_locus_dist_in_segment(self):
        n = 30
        m = np.ones((n, n))
        results = run_segment(m, np.ones(n), w=3, p=1, max_locus_dist=5)
        assert {j - i for i, j in results} == {2, 3, 4, 5}

    def test_parallel_matches_serial(self, loop_hic):
        serial = RaoPeakCaller(n_processes=1, slice_size=15).call_peaks(loop_hic)
        peaks = RaoPeakCaller(n_processes=2, slice_size=15).call_peaks(loop_hic)
        assert peak_tuples(peaks) == peak_tuples(serial)
        peaks.close()
        serial.close()

    def test_chromosome_pairs(self, loop_hic, loop_peaks):
        peaks = RaoPeakCaller(n_processes=1).call_peaks(loop_hic, chromosome_pairs=[('chr2', 'chr2'),
                                                                                    ('chr1', 'chr2')])
        chr2 = [t for t in peak_tuples(loop_peaks) if t[0] >= 40]
        # lambda chunks (and therefore FDRs) are calculated from the selected chromosomes
        fields = PEAK_FIELDS[:-4]
        assert peak_tuples(peaks, fields) == [t[:-4] for t in chr2]
        peaks.close()

    def test_intra_expected_override(self, loop_hic, loop_peaks):
        _, intra_expected, _ = loop_hic.expected_values()
        peaks = RaoPeakCaller(n_processes=1).call_peaks(loop_hic, intra_expected=intra_expected)
        assert peak_tuples(peaks) == peak_tuples(loop_peaks)
        flat = {c: [1.0] * len(e) for c, e in intra_expected.items()}
        peaks_flat = RaoPeakCaller(n_processes=1).call_peaks(loop_hic, intra_expected=flat)
        assert peak_tuples(peaks_flat) != peak_tuples(loop_peaks)
        peaks.close()
        peaks_flat.close()

    def test_unmappable_bins(self):
        hic = make_hic(spec=(('chr1', 30),), loops={(5, 20): 120}, skip=(12,))
        peaks = RaoPeakCaller(n_processes=1).call_peaks(hic)
        pixels = {(p.source, p.sink) for p in peaks.peaks()}
        assert len(pixels) > 0
        assert not any(12 in pixel for pixel in pixels)
        assert (5, 20) in pixels
        peaks.close()
        hic.close()

    def test_bias(self):
        rng = np.random.default_rng(5)
        bias = rng.uniform(0.5, 2, 30)
        plain = make_hic(spec=(('chr1', 30),), loops={(5, 20): 120})
        biased = make_hic(spec=(('chr1', 30),), loops={(5, 20): 120}, bias=bias)
        p_plain = {(p.source, p.sink): p for p in RaoPeakCaller(n_processes=1).call_peaks(plain).peaks()}
        p_biased = {(p.source, p.sink): p for p in RaoPeakCaller(n_processes=1).call_peaks(biased).peaks()}
        assert set(p_plain) == set(p_biased)
        for key in p_plain:
            assert p_plain[key].uncorrected == p_biased[key].uncorrected
            assert p_biased[key].weight == pytest.approx(p_plain[key].weight * bias[key[0]] * bias[key[1]],
                                                         rel=1e-5)
        plain.close()
        biased.close()

    def test_output_file(self, loop_hic, tmpdir):
        file_name = os.path.join(str(tmpdir), 'test.peaks')
        peaks = RaoPeakCaller(n_processes=1).call_peaks(loop_hic, chromosome_pairs=[('chr1', 'chr1')],
                                                        file_name=file_name)
        expected = peak_tuples(peaks)
        peaks.close()
        loaded = fanc.load(file_name, mode='r')
        assert isinstance(loaded, RaoPeakInfo)
        assert peak_tuples(loaded) == expected
        loaded.close()

    def test_process_inter_not_supported(self, loop_hic):
        with pytest.raises(RuntimeError):
            RaoPeakCaller(process_inter=True).call_peaks(loop_hic)

    def test_w_init_must_be_larger_than_p(self):
        with pytest.raises(ValueError):
            RaoPeakCaller(p=3, w_init=3)

    @pytest.mark.parametrize('bin_size,p,w', [(5000, 4, 7), (10000, 2, 5), (20000, 1, 3),
                                              (50000, 1, 3), (100000, 1, 3)])
    def test_default_parameters(self, bin_size, p, w):
        hic = make_hic(spec=(('chr1', 8),), bin_size=bin_size)
        caller = SpyCaller(n_processes=1)
        caller.call_peaks(hic).close()
        assert caller.calls[0][:3] == (p, w, p)
        hic.close()

    def test_explicit_parameters(self):
        hic = make_hic(spec=(('chr1', 8), ('chr2', 6)))
        caller = SpyCaller(n_processes=1, p=1, w_init=4, min_locus_dist=3)
        caller.call_peaks(hic).close()
        assert caller.calls == [(1, 4, 3, 0, 8, 20), (1, 4, 3, 8, 6, 20)]
        hic.close()

    # Regression PEAK-5
    def test_default_parameters_25kb(self):
        hic = make_hic(spec=(('chr1', 8),), bin_size=25000)
        caller = SpyCaller(n_processes=1)
        caller.call_peaks(hic).close()
        assert caller.calls[0][:2] == (1, 3)
        hic.close()

    # Regression PEAK-8
    def test_p0_with_unmappable_bin(self):
        hic = make_hic(spec=(('chr1', 30),), loops={(5, 20): 120}, skip=(29,))
        peaks = RaoPeakCaller(n_processes=1, p=0, w_init=3).call_peaks(hic)
        assert (5, 20) in {(p.source, p.sink) for p in peaks.peaks()}
        peaks.close()
        hic.close()

    # Regression PEAK-6
    def test_w_init_larger_than_max_w(self):
        with pytest.raises(ValueError):
            RaoPeakCaller(p=2, w_init=25, max_w=20)

    # Regression PEAK-6
    def test_default_parameters_1kb_raise_max_w(self):
        hic = make_hic(spec=(('chr1', 8),), bin_size=1000)
        caller = SpyCaller(n_processes=1)
        caller.call_peaks(hic).close()
        assert caller.calls[0][:3] == (24, 27, 24)
        assert caller.calls[0][5] == 27
        hic.close()

    def test_default_parameters_1kb_find_peaks(self):
        hic = make_hic(spec=(('chr1', 80),), bin_size=1000, loops={(10, 70): 150})
        peaks = RaoPeakCaller(n_processes=1, min_ll_reads=1).call_peaks(hic)
        assert len(peaks.edges) > 0
        peaks.close()
        hic.close()

    # Regression PEAK-13
    def test_estimated_w_init_must_be_larger_than_p(self):
        hic = make_hic(spec=(('chr1', 20),))
        with pytest.raises(ValueError):
            RaoPeakCaller(n_processes=1, p=6).call_peaks(hic)  # 10 kb: w_init = 5
        hic.close()

    # Regression PEAK-14
    def test_caller_reuse_across_resolutions(self):
        caller = SpyCaller(n_processes=1)
        for bin_size in (5000, 50000):
            hic = make_hic(spec=(('chr1', 8),), bin_size=bin_size)
            caller.call_peaks(hic).close()
            hic.close()
        assert caller.calls[1][:3] == (1, 3, 1)

    # Regression PEAK-15
    def test_minimum_distance_is_p_plus_min_locus_dist(self):
        # documented: pixels are tested from p + min_locus_dist bins
        hic = make_hic(spec=(('chr1', 30),))
        peaks = RaoPeakCaller(n_processes=1, p=2, w_init=4, min_locus_dist=3).call_peaks(hic)
        assert min(p.sink - p.source for p in peaks.peaks()) == 5
        peaks.close()
        hic.close()


class FakeGridmap(object):
    """Stand-in for the gridmap module."""
    Job = peaks_module._LocalJob

    def __init__(self, drmaa_present):
        self.job = type('job', (object,), {'DRMAA_PRESENT': drmaa_present})
        self.calls = []

    def process_jobs(self, jobs, max_processes, local, **kwargs):
        self.calls.append((len(jobs), max_processes, local, kwargs))
        return [peaks_module._execute_job(job) for job in jobs]


class TestGridmap:
    def test_cluster_without_gridmap(self, monkeypatch):
        monkeypatch.setattr(peaks_module, '_load_gridmap', lambda: None)
        assert RaoPeakCaller(cluster=True).cluster is False

    def test_load_gridmap(self, monkeypatch):
        monkeypatch.setattr(peaks_module, '_gridmap_module', None)
        gridmap = peaks_module._load_gridmap()
        assert gridmap is not None and hasattr(gridmap, 'Job')
        assert peaks_module._load_gridmap() is gridmap

    def test_import_does_not_load_gridmap(self):
        script = "import sys, fanc, fanc.peaks; print('gridmap' in sys.modules)"
        result = subprocess.run([sys.executable, '-c', script], cwd=REPO_DIR, capture_output=True, text=True,
                                env=dict(os.environ, PYTHONPATH=REPO_DIR + os.pathsep + os.environ.get('PYTHONPATH', '')))
        assert result.stdout.strip().splitlines()[-1] == 'False'

    def test_cluster_without_drmaa_runs_locally(self, monkeypatch, loop_hic, loop_peaks):
        gridmap = FakeGridmap(drmaa_present=False)
        monkeypatch.setattr(peaks_module, '_load_gridmap', lambda: gridmap)
        peaks = RaoPeakCaller(n_processes=1, cluster=True).call_peaks(loop_hic)
        assert peak_tuples(peaks) == peak_tuples(loop_peaks)
        assert gridmap.calls == []
        peaks.close()

    def test_cluster_with_drmaa(self, monkeypatch, loop_hic, loop_peaks):
        gridmap = FakeGridmap(drmaa_present=True)
        calls = gridmap.calls
        monkeypatch.setattr(peaks_module, '_load_gridmap', lambda: gridmap)
        monkeypatch.setattr(peaks_module.config, 'gridmap_tmpdir', '/some/tmp')
        peaks = RaoPeakCaller(n_processes=3, cluster=True).call_peaks(loop_hic)
        assert peak_tuples(peaks) == peak_tuples(loop_peaks)
        assert calls and all(c[1:] == (3, False, {'temp_dir': '/some/tmp'}) for c in calls)
        peaks.close()

    # Regression PEAK-19
    def test_call_peaks_without_gridmap(self):
        script = textwrap.dedent("""
            import sys
            sys.modules['gridmap'] = None
            import numpy as np
            import fanc.peaks
            assert fanc.peaks._load_gridmap() is None
            from fanc.hic import Hic
            from fanc.matrix import Edge
            from genomic_regions import GenomicRegion
            hic = Hic()
            hic.add_regions([GenomicRegion(chromosome='chr1', start=i * 10000 + 1, end=(i + 1) * 10000)
                             for i in range(20)])
            hic.add_edges([Edge(i, j, weight=float(100 // (1 + j - i) + 1))
                           for i in range(20) for j in range(i, 20)])
            hic.flush()
            peaks = fanc.peaks.RaoPeakCaller(n_processes=1).call_peaks(hic)
            print(len(peaks.edges))
        """)
        env = dict(os.environ)
        env['PYTHONPATH'] = REPO_DIR + os.pathsep + env.get('PYTHONPATH', '')
        result = subprocess.run([sys.executable, '-c', script], env=env, cwd=REPO_DIR,
                                capture_output=True, text=True)
        assert result.returncode == 0, result.stderr[-2000:]
        assert int(result.stdout.strip().splitlines()[-1]) > 0


# ---------------------------------------------------------------------------
# peak filters
# ---------------------------------------------------------------------------

class TestPeakFilters:
    def test_peak_filter_is_abstract(self):
        with pytest.raises(TypeError):
            PeakFilter()

    def test_observed(self):
        f = ObservedPeakFilter(cutoff=5)
        assert f.valid_peak(FakePeak(uncorrected=5))
        assert not f.valid_peak(FakePeak(uncorrected=4))
        assert ObservedPeakFilter().valid_peak(FakePeak(uncorrected=1))
        assert not ObservedPeakFilter().valid_peak(FakePeak(uncorrected=0))

    def test_distance(self):
        f = DistancePeakFilter(cutoff=3)
        assert f.valid_peak(FakePeak(source=2, sink=5))
        assert not f.valid_peak(FakePeak(source=2, sink=4))
        assert not f.valid_peak(FakePeak(source=5, sink=4))

    def test_fdr(self):
        f = FdrPeakFilter(fdr_cutoff=.1)
        assert f.valid_peak(FakePeak(fdr_d=.1, fdr_ll=.1, fdr_h=.1, fdr_v=.1))
        for kind in ('d', 'll', 'h', 'v'):
            assert not f.valid_peak(FakePeak(**{'fdr_' + kind: .11}))
        f = FdrPeakFilter(fdr_cutoff=.1, fdr_ll_cutoff=.5, fdr_h_cutoff=.5, fdr_v_cutoff=.5, fdr_d_cutoff=.05)
        assert f.valid_peak(FakePeak(fdr_ll=.4, fdr_h=.4, fdr_v=.4, fdr_d=.05))
        assert not f.valid_peak(FakePeak(fdr_d=.06))
        assert FdrPeakFilter().valid_peak(FakePeak(fdr_d=1, fdr_ll=1, fdr_h=1, fdr_v=1))
        assert not FdrPeakFilter(fdr_d_cutoff=.1).valid_peak(FakePeak(fdr_d=.2))

    def test_mappability(self):
        f = MappabilityPeakFilter(mappability_cutoff=.5)
        assert f.valid_peak(FakePeak(mappability_d=.5, mappability_ll=.5, mappability_h=.5, mappability_v=.5))
        for kind in ('d', 'll', 'h', 'v'):
            assert not f.valid_peak(FakePeak(**{'mappability_' + kind: .49}))
        f = MappabilityPeakFilter(mappability_cutoff=.5, mappability_ll_cutoff=.2, mappability_h_cutoff=.2,
                                  mappability_v_cutoff=.2, mappability_d_cutoff=.9)
        assert f.valid_peak(FakePeak(mappability_ll=.3, mappability_h=.3, mappability_v=.3, mappability_d=.9))
        assert not f.valid_peak(FakePeak(mappability_d=.8))
        assert MappabilityPeakFilter().valid_peak(FakePeak(mappability_d=0, mappability_ll=0,
                                                           mappability_h=0, mappability_v=0))

    def test_enrichment(self):
        f = EnrichmentPeakFilter(enrichment_cutoff=2)
        assert f.valid_peak(FakePeak(oe_d=2, oe_ll=2, oe_h=2, oe_v=2))
        for kind in ('d', 'll', 'h', 'v'):
            assert not f.valid_peak(FakePeak(**{'oe_' + kind: 1.9}))
        f = EnrichmentPeakFilter(enrichment_cutoff=2, enrichment_ll_cutoff=1, enrichment_h_cutoff=1,
                                 enrichment_v_cutoff=1, enrichment_d_cutoff=3)
        assert f.valid_peak(FakePeak(oe_ll=1.5, oe_h=1.5, oe_v=1.5, oe_d=3))
        assert not f.valid_peak(FakePeak(oe_d=2.5))
        assert EnrichmentPeakFilter().valid_peak(FakePeak(oe_d=0, oe_ll=0, oe_h=0, oe_v=0))

    def test_enrichment_zero_expected(self):
        for kind in ('d', 'll', 'h', 'v'):
            assert not EnrichmentPeakFilter(enrichment_cutoff=1).valid_peak(FakePeak(**{'e_' + kind: 0}))

    # Regression PEAK-16
    def test_enrichment_zero_expected_without_cutoff(self):
        f = EnrichmentPeakFilter(enrichment_d_cutoff=2)
        assert f.valid_peak(FakePeak(e_h=0, oe_h=float('nan')))
        assert not EnrichmentPeakFilter(enrichment_h_cutoff=2).valid_peak(FakePeak(e_h=0, oe_h=float('nan')))
        # legacy files stored O/E 1 for a zero expected value
        assert not EnrichmentPeakFilter(enrichment_h_cutoff=.5).valid_peak(FakePeak(e_h=0, oe_h=1.))

    def test_rao_passes(self):
        assert RaoPeakFilter().valid_peak(FakePeak(oe_d=2, oe_ll=1.75, oe_h=1.5, oe_v=1.5,
                                                   fdr_d=.1, fdr_ll=.1, fdr_h=.1, fdr_v=.1))

    @pytest.mark.parametrize('fields', [
        dict(e_d=0), dict(e_ll=0), dict(e_h=0), dict(e_v=0),
        dict(oe_d=float('nan'), oe_ll=1.9), dict(oe_h=float('nan')), dict(fdr_d=float('nan')),
        dict(oe_d=1.8, oe_ll=1.9),               # 1: neither 2-fold
        dict(oe_h=1.4, oe_v=1.4),                # 2: neither 1.5-fold
        dict(oe_d=1.7), dict(oe_ll=1.7),         # 3: not both 1.75-fold
        dict(fdr_d=.11), dict(fdr_ll=.11), dict(fdr_h=.11), dict(fdr_v=.11),  # 4
    ])
    def test_rao_fails(self, fields):
        assert not RaoPeakFilter().valid_peak(FakePeak(**fields))

    # Regression PEAK-3
    def test_rao_requires_two_fold_over_donut_or_lower_left(self):
        assert not RaoPeakFilter().valid_peak(FakePeak(oe_d=1.9, oe_ll=1.8))

    # Regression PEAK-4
    @pytest.mark.parametrize('fields', [dict(oe_h=1.0), dict(oe_v=1.0)])
    def test_rao_requires_horizontal_and_vertical(self, fields):
        assert not RaoPeakFilter().valid_peak(FakePeak(**fields))

    def test_rao_merged(self):
        f = RaoMergedPeakFilter()
        assert f.valid_peak(FakePeak(radius=0, q_value_sum=.02))
        assert not f.valid_peak(FakePeak(radius=0, q_value_sum=.021))
        assert f.valid_peak(FakePeak(radius=1, q_value_sum=1))
        assert not RaoMergedPeakFilter(cutoff=.5).valid_peak(FakePeak(radius=0, q_value_sum=.6))

    def test_fdr_sum(self):
        assert FdrSumFilter().valid_peak(FakePeak(q_value_sum=1))
        assert not FdrSumFilter().valid_peak(FakePeak(q_value_sum=1.01))
        assert not FdrSumFilter(cutoff=.1).valid_peak(FakePeak(q_value_sum=.2))


# ---------------------------------------------------------------------------
# RaoPeakInfo
# ---------------------------------------------------------------------------

class TestRaoPeakInfoFilterMasks:
    def setup_method(self, method):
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


class TestRaoPeakInfo:
    def setup_method(self, method):
        good = dict(oe_d=3., oe_ll=3., oe_h=3., oe_v=3., mappability_d=1., mappability_ll=1.,
                    mappability_h=1., mappability_v=1., fdr_d=.01, fdr_ll=.01, fdr_h=.01, fdr_v=.01)
        bad_map = dict(good, mappability_h=.2)
        bad_oe = dict(good, oe_h=1.2, oe_v=1.2)
        bad_rao = dict(good, oe_d=1.8, oe_ll=1.8)
        self.peaks = rao_peak_info([(1, 10, 9., good), (2, 20, 8., bad_map), (3, 30, 7., bad_oe),
                                    (4, 40, 6., bad_rao)])

    def teardown_method(self, method):
        self.peaks.close()

    def _pixels(self):
        return sorted((p.source, p.sink) for p in self.peaks.peaks())

    def test_iteration(self):
        assert sorted((p.source, p.sink) for p in self.peaks) == [(1, 10), (2, 20), (3, 30), (4, 40)]
        lazy = list(p.weight for p in self.peaks.peaks(lazy=True))
        assert sorted(lazy) == [6., 7., 8., 9.]

    def test_filter_mappability(self):
        self.peaks.filter_mappability(.5)
        assert self._pixels() == [(1, 10), (3, 30), (4, 40)]
        assert dict(self.peaks.mask_statistics(self.peaks._edges))['mappability'] == 1

    def test_filter_enrichment(self):
        self.peaks.filter_enrichment(enrichment_v_cutoff=1.5)
        assert self._pixels() == [(1, 10), (2, 20), (4, 40)]
        assert dict(self.peaks.mask_statistics(self.peaks._edges))['o/e'] == 1

    def test_filter_rao(self):
        self.peaks.filter_rao()
        assert self._pixels() == [(1, 10), (2, 20)]

    def test_queued_filters(self):
        self.peaks.filter_mappability(.5, queue=True)
        self.peaks.filter_enrichment(enrichment_v_cutoff=1.5, queue=True)
        self.peaks.filter_rao(queue=True)
        assert len(self._pixels()) == 4
        self.peaks.run_queued_filters()
        assert self._pixels() == [(1, 10)]

    # Regression PEAK-17
    def test_peaks_sorted(self):
        assert [p.weight for p in self.peaks.peaks_sorted('weight')] == [6., 7., 8., 9.]
        assert [p.weight for p in self.peaks.peaks_sorted('weight', reverse=True)] == [9., 8., 7., 6.]
        self.peaks.filter_mappability(.5)
        assert [p.weight for p in self.peaks.peaks_sorted('weight', lazy=True)] == [6., 7., 9.]

    def test_centroid_and_radius(self):
        class P(object):
            def __init__(self, source, sink):
                self.source, self.sink = source, sink
        assert RaoPeakInfo._centroid_and_radius([]) == (0, 0, 0)
        assert RaoPeakInfo._centroid_and_radius([P(2, 4)]) == (2, 4, 0)
        x, y, r = RaoPeakInfo._centroid_and_radius([P(0, 0), P(2, 0), P(1, 3)])
        assert (x, y) == pytest.approx((1, 1))
        assert r == pytest.approx(2)
        assert RaoPeakInfo._euclidian_distance(0, 0, 3, 4) == 5

    def test_parameter_tool(self, monkeypatch, loop_peaks):
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        monkeypatch.setattr(plt, 'show', lambda *args, **kwargs: None)
        observed, oe, fdr, mappability = loop_peaks.parameter_tool('chr1:1-400000')
        assert observed == 1.
        assert oe == {'d': 1., 'h': 1., 'v': 1., 'l': 1.}
        assert fdr == {'d': .1, 'h': .1, 'v': .1, 'l': .1}
        assert mappability == {'d': 0., 'h': 0., 'v': 0., 'l': 0.}
        plt.close('all')


# ---------------------------------------------------------------------------
# merging pixels
# ---------------------------------------------------------------------------

def merged_values(merged):
    return sorted((p.source, p.sink, round(p.x, 6), round(p.y, 6), round(p.radius, 6))
                  for p in merged.peaks())


class TestMergedPeaks:
    def test_fields_of_merged_peak(self):
        info = rao_peak_info([(10, 30, 8., dict(e_d=2., fdr_d=.01, fdr_ll=.02, fdr_h=.03, fdr_v=.04,
                                                uncorrected=7)),
                              (11, 31, 4.)])
        merged = info.merged_peaks()
        peaks = list(merged.peaks())
        assert len(peaks) == 1
        p = peaks[0]
        assert (p.source, p.sink, p.weight, p.uncorrected) == (10, 30, 8., 7)
        assert p.expected_local == 2.
        assert p.oe == 4.
        assert p.p_value == pytest.approx(.01)
        assert p.q_value_sum == pytest.approx(.1)
        info.close()
        merged.close()

    # Regression PEAK-16
    def test_zero_expected_oe(self):
        info = rao_peak_info([(10, 30, 8., dict(e_d=0.))])
        merged = info.merged_peaks()
        assert np.isnan(next(iter(merged.peaks())).oe)
        info.close()
        merged.close()

    def test_clusters(self):
        # two clusters around the highest pixels (10, 30) and (50, 80), plus a far singlet
        info = rao_peak_info([(10, 30, 9.), (11, 30, 5.), (11, 31, 4.), (9, 29, 3.),
                              (50, 80, 8.), (51, 80, 7.), (70, 90, 1.)])
        merged = info.merged_peaks()
        assert sorted((p.source, p.sink) for p in merged.peaks()) == [(10, 30), (50, 80), (70, 90)]
        info.close()
        merged.close()

    def test_merge_distance(self):
        pixels = [(10, 30, 9.), (13, 30, 5.)]
        info = rao_peak_info(pixels)
        assert len(info.merged_peaks(euclidian_distance=30000)) == 1
        assert len(info.merged_peaks(euclidian_distance=29999)) == 2
        info.close()

    def test_chain_grows_with_radius(self):
        # (14, 30) is 40 kb from (10, 30), but within 20 kb + radius (10 kb)
        # of the centroid (11, 30) of (10, 30) and (12, 30)
        info = rao_peak_info([(10, 30, 9.), (12, 30, 5.), (14, 30, 4.)])
        assert len(info.merged_peaks()) == 1
        info.close()

    def test_masked_pixels_are_ignored(self):
        info = rao_peak_info([(10, 30, 9., dict(fdr_d=.5)), (11, 31, 4.)])
        info.filter_fdr(.1)
        merged = info.merged_peaks()
        assert [(p.source, p.sink) for p in merged.peaks()] == [(11, 31)]
        info.close()
        merged.close()

    def test_chromosome_pairs_are_merged_separately(self):
        # bins 0-99 on chr1, 100-199 on chr2; (99, 100) is next to (98, 99) in
        # bin space, but on another chromosome pair
        info = rao_peak_info([(98, 99, 9.), (99, 100, 5.), (110, 120, 4.)],
                             extra_regions=make_regions(100, chromosome='chr2'))
        merged = info.merged_peaks()
        assert sorted((p.source, p.sink) for p in merged.peaks()) == [(98, 99), (99, 100), (110, 120)]
        info.close()
        merged.close()

    # Regression PEAK-21
    def test_ties_resolved_by_position(self):
        # equal weights: the pixel with the lowest (source, sink) seeds the
        # peak (a (10, 35) seed would leave (10, 30) and (10, 32) to a peak
        # seeded at (10, 32))
        info = rao_peak_info([(10, 35, 5.), (10, 32, 5.), (10, 30, 5.)])
        merged = sorted((p.source, p.sink, p.merged_pixels)
                        for p in info.merged_peaks(euclidian_distance=20000).peaks())
        assert merged == [(10, 30, 2), (10, 35, 1)]
        info.close()
        # equal distances: the earlier (higher priority) pixel joins first
        groups = RaoPeakInfo._merge_pixels([10, 10, 10], [32, 30, 34], 2.)
        assert [list(g) for g in groups] == [[0, 1, 2]]

    def test_chromosome_pairs_without_peaks(self):
        info = rao_peak_info([(110, 120, 4.)], extra_regions=make_regions(100, chromosome='chr2') +
                             make_regions(100, chromosome='chr3'))
        merged = info.merged_peaks()
        assert [(p.source, p.sink) for p in merged.peaks()] == [(110, 120)]
        info.close()
        merged.close()

    def test_output_file(self, tmpdir):
        file_name = os.path.join(str(tmpdir), 'merged.peaks')
        info = rao_peak_info([(10, 30, 9.), (50, 80, 8.)])
        info.merged_peaks(file_name=file_name).close()
        loaded = fanc.load(file_name, mode='r')
        assert isinstance(loaded, PeakInfo)
        assert len(loaded) == 2
        loaded.close()
        info.close()

    # Regression PEAK-2
    def test_singlet_centroid(self):
        info = rao_peak_info([(10, 30, 5.)])
        assert merged_values(info.merged_peaks()) == [(10, 30, 10, 30, 0)]
        info.close()

    # Regression PEAK-2
    def test_last_singlet_gets_own_centroid(self):
        info = rao_peak_info([(10, 30, 5.), (50, 80, 4.)])
        assert merged_values(info.merged_peaks()) == [(10, 30, 10, 30, 0), (50, 80, 50, 80, 0)]
        info.close()

    # Regression PEAK-2
    def test_last_cluster_centroid_and_radius(self):
        info = rao_peak_info([(10, 30, 5.), (11, 31, 4.)])
        assert merged_values(info.merged_peaks()) == [(10, 30, 10.5, 30.5, round(math.sqrt(.5), 6))]
        info.close()

    # Regression PEAK-2
    def test_last_cluster_survives_singlet_filter(self):
        info = rao_peak_info([(10, 30, 5., dict(fdr_d=.1)), (11, 31, 4.)])
        merged = info.merged_peaks()
        merged.filter_rao()
        assert len(list(merged.peaks())) == 1
        info.close()
        merged.close()

    # Regression PEAK-18
    def test_merged_pixels(self):
        info = rao_peak_info([(10, 30, 9.), (11, 30, 5.), (11, 31, 4.), (50, 80, 8.)])
        merged = info.merged_peaks()
        assert sorted(p.merged_pixels for p in merged.peaks()) == [1, 3]
        info.close()
        merged.close()


# ---------------------------------------------------------------------------
# PeakInfo
# ---------------------------------------------------------------------------

class TestPeakInfoLazy:
    """
    PeakInfo.peaks(lazy=True) must return lazy peaks (previously the lazy
    peak object was silently discarded) with the same values as non-lazy
    peaks, including when distances are converted to base pairs.
    """
    def setup_method(self, method):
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
        assert all(isinstance(p, LazyPeak) for p in self.peaks.peaks(lazy=True))

    def test_lazy_matches_non_lazy(self):
        for distances_in_bp in (False, True):
            lazy = self._values(self.peaks.peaks(lazy=True, distances_in_bp=distances_in_bp))
            non_lazy = self._values(self.peaks.peaks(lazy=False, distances_in_bp=distances_in_bp))
            assert lazy == non_lazy

    def test_distances_in_bp(self):
        values = self._values(self.peaks.peaks(lazy=True, distances_in_bp=True))
        assert values == [(1, 5, 1500, 5500, 2000), (2, 8, 2000, 8000, 500)]

    def test_edge_subset_distances_in_bp(self):
        values = self._values(self.peaks.edge_subset(('chr1', 'chr1'), distances_in_bp=True))
        assert values == [(1, 5, 1500, 5500, 2000), (2, 8, 2000, 8000, 500)]
        lazy = self._values(self.peaks.edge_subset(('chr1', 'chr1'), lazy=True, distances_in_bp=True))
        assert lazy == values

    def test_getitem(self):
        # edges[i]: the first edge of region i
        p = self.peaks.edges[2]
        assert (p.source, p.sink, p.x, p.radius) == (2, 8, 2., .5)
        assert p.source_node.start == 2001

    def test_edges_iter(self):
        # the (unused in the package) full-table iterator converts distances too
        assert self._values(self.peaks._edges_iter(distances_in_bp=True)) == \
            [(1, 5, 1500, 5500, 2000), (2, 8, 2000, 8000, 500)]
        lazy = list(self.peaks._edges_iter(lazy=True, distances_in_bp=True))
        assert all(isinstance(p, LazyPeak) for p in lazy)

    def test_supplied_lazy_peak_is_used(self):
        lazy_peak = LazyPeak(None, self.peaks._regions, bin_size=10)
        peaks = list(self.peaks.edge_subset(('chr1', 'chr1'), lazy=True, lazy_edge=lazy_peak))
        assert all(p is lazy_peak for p in peaks)

    def test_iteration_and_regions(self):
        peaks = list(self.peaks)
        assert [(p.source, p.sink) for p in peaks] == [(1, 5), (2, 8)]
        assert peaks[0].source_node.start == 1001
        assert peaks[0].sink_node.end == 6000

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

    def test_to_bedpe_options(self, tmpdir):
        bedpe = os.path.join(str(tmpdir), 'peaks.bedpe')
        self.peaks.to_bedpe(bedpe, anchor_radius=False, score_field=None, name_field='weight')
        with open(bedpe) as f:
            lines = [line.rstrip('\n').split('\t') for line in f]
        assert lines == [['chr1', '1000', '2000', 'chr1', '5000', '6000', '3.0', '.'],
                         ['chr1', '2000', '3000', 'chr1', '8000', '9000', '4.0', '.']]


class TestPeakInfo:
    def test_peak_defaults(self):
        p = Peak(1, 2, weight=3.)
        assert (p.e_ll, p.e_h, p.e_v, p.e_d) == (None, None, None, None)
        assert p.weight == 3.

    def test_file_round_trip(self, tmpdir):
        file_name = os.path.join(str(tmpdir), 'test.peaks')
        info = PeakInfo(file_name=file_name, mode='w')
        info.add_regions(make_regions(10))
        info.add_edge(Peak(source=1, sink=5, weight=3., q_value_sum=.5, x=1.2, y=5.3, radius=.7))
        info.flush()
        info.close()
        loaded = fanc.load(file_name, mode='r')
        assert isinstance(loaded, PeakInfo)
        p = next(iter(loaded.peaks()))
        assert (p.source, p.sink, p.weight) == (1, 5, 3.)
        assert (p.q_value_sum, p.x, p.y, p.radius) == pytest.approx((.5, 1.2, 5.3, .7))
        loaded.close()

    def test_filter_rao(self):
        info = PeakInfo()
        info.add_regions(make_regions(10))
        info.add_edges([Peak(source=1, sink=5, weight=1., radius=0., q_value_sum=.5),
                        Peak(source=2, sink=6, weight=1., radius=0., q_value_sum=.01),
                        Peak(source=3, sink=7, weight=1., radius=1., q_value_sum=.5)])
        info.flush()
        info.filter_rao()
        assert [(p.source, p.sink) for p in info.peaks()] == [(2, 6), (3, 7)]
        assert dict(info.mask_statistics(info._edges))['rao'] == 1
        info.close()

    def test_filter_rao_queued(self):
        info = PeakInfo()
        info.add_regions(make_regions(10))
        info.add_edges([Peak(source=1, sink=5, weight=1., radius=0., q_value_sum=.5)])
        info.flush()
        info.filter_rao(queue=True)
        assert len(list(info.peaks())) == 1
        info.run_queued_filters()
        assert len(list(info.peaks())) == 0
        info.close()


# ---------------------------------------------------------------------------
# overlap of peak calls
# ---------------------------------------------------------------------------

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
            p = PeakInfo()
            p.add_regions(regions)
            edges = [Peak(x=x, y=y, source=math.floor(x), sink=math.floor(y), weight=1)
                     for x, y in (tuple(sorted(xy)) for xy in peaks[i])]
            p.add_edges(edges)
            p.flush()
            self.peaks[i] = p

    def teardown_method(self, method):
        for p in self.peaks.values():
            p.close()

    def test_overlap(self):
        stats, merged = overlap_peaks(self.peaks, max_distance=100)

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

    def test_stats_table(self):
        stats, merged = overlap_peaks(self.peaks, max_distance=100)
        assert list(stats.columns) == [0, 1, 2, 'n']
        rows = {tuple(k for k in (0, 1, 2) if row[k]): row['n'] for _, row in stats.iterrows()}
        assert rows == {(0, 1, 2): 1, (0,): 1, (1, 2): 1, (0, 1): 1}
        for p in merged.values():
            p.close()

    def test_no_overlap_with_small_distance(self):
        stats, merged = overlap_peaks(self.peaks, max_distance=1)
        assert set(merged) == {frozenset([0]), frozenset([1]), frozenset([2])}
        for p in merged.values():
            p.close()


def make_peak_info(peaks, bin_size=1000, n=100):
    info = PeakInfo()
    info.add_regions(make_regions(n, bin_size))
    info.add_edges([Peak(source=int(math.floor(min(x, y))), sink=int(math.floor(max(x, y))),
                         x=x, y=y, **fields) for x, y, fields in peaks])
    info.flush()
    return info


class TestOverlapConsensus:
    def test_consensus_attributes(self):
        a = make_peak_info([(10, 20, dict(weight=4., oe=2., uncorrected=4, expected_local=2.,
                                          p_value=.1, q_value_sum=.2))])
        b = make_peak_info([(11, 21, dict(weight=2., oe=4., uncorrected=2, expected_local=1.,
                                          p_value=.3, q_value_sum=.4))])
        stats, merged = overlap_peaks({'a': a, 'b': b}, max_distance=2000)
        peaks = list(merged[frozenset(['a', 'b'])].peaks())
        assert len(peaks) == 1
        p = peaks[0]
        assert (p.x, p.y) == pytest.approx((10.5, 20.5))
        assert p.radius == pytest.approx(math.sqrt(.5))
        assert (p.source, p.sink) == (10, 20)
        assert (p.weight, p.oe, p.uncorrected, p.expected_local) == pytest.approx((3., 3., 3, 1.5))
        assert (p.p_value, p.q_value_sum) == pytest.approx((.4, .6))
        for info in (a, b, *merged.values()):
            info.close()

    def test_singlet_radius_and_regions(self):
        a = make_peak_info([(10, 20, dict(weight=1.))])
        b = make_peak_info([(50, 60, dict(weight=1.))])
        stats, merged = overlap_peaks({'a': a, 'b': b}, max_distance=2000)
        for name, (x, y) in (('a', (10, 20)), ('b', (50, 60))):
            info = merged[frozenset([name])]
            assert len(list(info.regions())) == 100
            p = next(iter(info.peaks()))
            assert (p.x, p.y, p.radius) == (x, y, 0)
        for info in (a, b, *merged.values()):
            info.close()

    def test_peaks_without_weight(self):
        # peaks without a weight sort as weight 1, but the consensus peak
        # summarises the weight, so they cannot be overlapped
        class Container(object):
            bin_size = 1000

            def regions(self):
                return make_regions(100, 1000)

            def __iter__(self):
                p = type('P', (object,), {})()
                p.x, p.y = 10, 20
                yield p

        with pytest.raises(AttributeError):
            overlap_peaks({'a': Container(), 'b': Container()}, max_distance=2000)

    # Regression PEAK-9
    def test_different_regions_raise(self):
        a = make_peak_info([(10, 20, dict(weight=1.))], bin_size=1000)
        b = make_peak_info([(10, 20, dict(weight=1.))], bin_size=5000)
        try:
            with pytest.raises(ValueError):
                overlap_peaks({'a': a, 'b': b}, max_distance=1000)
        finally:
            a.close()
            b.close()


# ---------------------------------------------------------------------------
# peak plots (fanc/plotting/hic_plotter.py)
# ---------------------------------------------------------------------------

class FakeAx(object):
    def __init__(self):
        self.patches = []

    def add_patch(self, patch):
        self.patches.append(patch)


class HicPlot2D(object):
    """Stand-in for the base plot: HicPeakPlot dispatches on the class name."""
    def __init__(self):
        self.ax = FakeAx()


class TestPeakPlots:
    def setup_method(self, method):
        self.peaks = PeakInfo()
        self.peaks.add_regions(make_regions(20))
        self.peaks.add_edge(Peak(source=2, sink=8, weight=1., x=2., y=8., radius=2.))
        self.peaks.flush()

    def teardown_method(self, method):
        self.peaks.close()

    def _circles(self, **kwargs):
        from fanc.plotting.hic_plotter import HicPeakPlot
        base = HicPlot2D()
        HicPeakPlot(self.peaks, **kwargs)._plot(base, GenomicRegion(chromosome='chr1', start=1, end=200000))
        return [(p.center, p.radius) for p in base.ax.patches]

    def test_explicit_radius(self):
        circles = self._circles(radius=50000)
        assert [c for c, _ in circles] == [(25000.5, 85000.5), (85000.5, 25000.5)]
        assert all(r == 50000 for _, r in circles)

    # Regression PEAK-10
    def test_peak_radius_in_bp(self):
        assert all(r == 20000 for _, r in self._circles())

    # Regression PEAK-20
    def test_parameter_plot_fdr_filter(self, monkeypatch, loop_peaks):
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from fanc.plotting.hic_plotter import PeakParameterPlot
        plot = PeakParameterPlot(loop_peaks, fdr_d_init=.01, fdr_h_init=.02, fdr_v_init=.03, fdr_l_init=.04)
        plot.plot('chr1:1-400000')
        f = plot.fdr_filter
        assert (f.fdr_d_cutoff, f.fdr_h_cutoff, f.fdr_v_cutoff, f.fdr_ll_cutoff) == (.01, .02, .03, .04)
        plt.close('all')
