import numpy as np
import pytest
from genomic_regions import GenomicRegion

import fanc
from fanc.hic import ice_balancing, DiagonalFilter


def _random_hic(chromosomes=('chr1',), n_bins=20, bin_size=100, seed=1, inter=True):
    rng = np.random.default_rng(seed)
    hic = fanc.Hic()
    regions = []
    for chromosome in chromosomes:
        regions += [GenomicRegion(chromosome=chromosome, start=i * bin_size + 1,
                                  end=(i + 1) * bin_size) for i in range(n_bins)]
    hic.add_regions(regions, preserve_attributes=False)
    for i in range(len(regions)):
        for j in range(i, len(regions)):
            same_chromosome = regions[i].chromosome == regions[j].chromosome
            if not same_chromosome and not inter:
                continue
            distance_decay = (n_bins - abs(j - i)) if same_chromosome else 1
            hic.add_edge_simple(i, j, weight=float(rng.integers(5, 50) * max(distance_decay, 1)))
    hic.flush()
    return hic


class TestIceRestoreCoverage:
    """AUDIT NORM-1: restore_coverage must preserve the total contact count."""

    @pytest.mark.parametrize("whole_matrix", [True, False])
    def test_restore_coverage_preserves_total(self, whole_matrix):
        hic = _random_hic()
        try:
            raw_total = hic.matrix(norm=False).sum()
            ice_balancing(hic, whole_matrix=whole_matrix, restore_coverage=True)
            normalised_total = hic.matrix(norm=True).sum()
            assert normalised_total == pytest.approx(raw_total, rel=0.05)
        finally:
            hic.close()

    @pytest.mark.parametrize("whole_matrix", [True, False])
    def test_without_restore_rows_sum_to_one(self, whole_matrix):
        hic = _random_hic()
        try:
            ice_balancing(hic, whole_matrix=whole_matrix, restore_coverage=False)
            row_sums = hic.matrix(norm=True).sum(axis=1)
            assert np.allclose(row_sums, 1, rtol=0.05)
        finally:
            hic.close()


class TestDiagonalFilter:
    """AUDIT HFILT-1: the diagonal filter must not mask inter-chromosomal contacts."""

    def _two_chromosome_hic(self):
        hic = fanc.Hic()
        hic.add_regions([GenomicRegion(chromosome=c, start=s, end=s + 999)
                         for c in ('chr1', 'chr2') for s in (1, 1001, 2001)],
                        preserve_attributes=False)
        # bins: chr1 = 0, 1, 2; chr2 = 3, 4, 5
        hic.add_edge_simple(0, 0, weight=1)   # diagonal
        hic.add_edge_simple(0, 1, weight=1)   # off-diagonal, distance 1
        hic.add_edge_simple(0, 2, weight=1)   # distance 2
        hic.add_edge_simple(2, 3, weight=1)   # inter-chromosomal, adjacent indices
        hic.add_edge_simple(1, 3, weight=1)   # inter-chromosomal, index distance 2
        hic.flush()
        return hic

    def test_distance_one(self):
        hic = self._two_chromosome_hic()
        try:
            hic.filter(DiagonalFilter(hic, distance=1))
            remaining = sorted((e.source, e.sink) for e in hic.edges(lazy=False))
            assert remaining == [(0, 2), (1, 3), (2, 3)]
        finally:
            hic.close()

    def test_distance_zero(self):
        hic = self._two_chromosome_hic()
        try:
            hic.filter(DiagonalFilter(hic, distance=0))
            remaining = sorted((e.source, e.sink) for e in hic.edges(lazy=False))
            assert remaining == [(0, 1), (0, 2), (1, 3), (2, 3)]
        finally:
            hic.close()
