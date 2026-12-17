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


# --------------------------------------------------------------------------
# Audit of fanc/hic.py: binning, filters, balancing and LegacyHic.
# --------------------------------------------------------------------------

import os
import random

import tables

import fanc.hic as hic_module
from fanc.hic import (Hic, LegacyHic, HicEdgeFilter, LowCoverageFilter, kr_balancing,
                      vanilla_coverage_norm, sqrt_vanilla_coverage_norm, correct_matrix,
                      get_bias_vector, _get_overlap_map, _edge_overlap_split_rao,
                      _marginal_error, _chromosome_codes, _region_arrays, _overlap_ranges,
                      _rao_split_arrays, _sum_pairs)
from fanc.matrix import Edge
from test_matrix_core import (make_matrix, make_regions, make_list_matrix, make_pairs, DropRegion,
                              dense, all_pairs,
                              weight, N, ListMatrix)


def contact_count(matrix, **kwargs):
    """Number of contacts: sum over the upper triangle including the diagonal."""
    return np.triu(np.asarray(matrix.matrix(mask=False, **kwargs))).sum()


def full_sum(matrix, **kwargs):
    return np.asarray(matrix.matrix(mask=False, **kwargs)).sum()


def fine_hic(file_name=None, spec=(('chr1', 40), ('chr2', 30), ('chr3', 20)), seed=0, **kwargs):
    """Matrix with 100bp bins and random integer counts."""
    rng = np.random.default_rng(seed)
    regions = make_regions(spec=spec, bin_size=100)
    hic = Hic(file_name=file_name, mode='w', **kwargs) if file_name else Hic(**kwargs)
    hic.add_regions(regions)
    hic.add_edges([Edge(i, j, weight=int(rng.integers(1, 10)))
                   for i in range(len(regions)) for j in range(i, len(regions))])
    return hic


@pytest.fixture
def hic():
    m = make_matrix()
    yield m
    m.close()


@pytest.fixture
def fine_hic_file(tmpdir):
    file_name = str(tmpdir.join('fine.hic'))
    fine_hic(file_name=file_name).close()
    return file_name


class TestRaoSplit:
    def test_single_bins(self):
        assert _edge_overlap_split_rao([0, 1, 5], {0: [[3, 1.]], 1: [[4, 1.]]}) == [[3, 4, 5]]

    def test_reversed_bins(self):
        assert _edge_overlap_split_rao([0, 1, 5], {0: [[4, 1.]], 1: [[3, 1.]]}) == [[3, 4, 5]]

    def test_split_across_bins(self):
        edges = _edge_overlap_split_rao([0, 1, 7], {0: [[0, .5], [1, .5]], 1: [[2, 1.]]})
        assert sorted((s, t) for s, t, _ in edges) == [(0, 2), (1, 2)]
        assert sum(w for _, _, w in edges) == 7

    def test_diagonal_across_bins(self):
        edges = _edge_overlap_split_rao([0, 0, 7], {0: [[0, .5], [1, .5]]})
        assert sorted((s, t) for s, t, _ in edges) == [(0, 0), (0, 1), (1, 1)]
        assert sum(w for _, _, w in edges) == 7

    def test_middle_bins_ignored(self):
        # Rao et al.: a region spanning several bins goes to its first and last bin
        edges = _edge_overlap_split_rao([0, 1, 4], {0: [[0, .3], [1, 1.], [2, .3]], 1: [[5, 1.]]})
        assert sorted((s, t) for s, t, _ in edges) == [(0, 5), (2, 5)]

    def test_no_overlap(self):
        assert _edge_overlap_split_rao([0, 1, 5], {0: [], 1: [[4, 1.]]}) == []
        assert _edge_overlap_split_rao([0, 1, 5], {0: [[4, 1.]], 1: []}) == []

    @pytest.mark.parametrize("overlaps", [{0: [[0, 1.]], 1: [[1, 1.]]},
                                          {0: [[0, .5], [1, .5]], 1: [[2, 1.]]}])
    def test_non_integer_weight(self, overlaps):
        edges = _edge_overlap_split_rao([0, 1, 5.5], overlaps)
        assert np.isclose(sum(w for _, _, w in edges), 5.5)


class TestOverlapMap:
    def test_aligned_and_spanning(self):
        old = [GenomicRegion('chr1', 1, 150), GenomicRegion('chr1', 151, 200),
               GenomicRegion('chr2', 1, 100)]
        new = [GenomicRegion('chr1', 1, 100), GenomicRegion('chr1', 101, 200),
               GenomicRegion('chr2', 1, 100)]
        overlap_map = _get_overlap_map(old, new)
        assert [ix for ix, _ in overlap_map[0]] == [0, 1]
        assert [ix for ix, _ in overlap_map[1]] == [1]
        assert [ix for ix, _ in overlap_map[2]] == [2]
        assert np.isclose(overlap_map[0][1][1], 0.5)

    def test_gap_and_missing_chromosome(self):
        old = [GenomicRegion('chr1', i * 100 + 1, (i + 1) * 100) for i in range(10)] + \
              [GenomicRegion('chr9', 1, 100)]
        new = [GenomicRegion('chr1', 1, 300), GenomicRegion('chr1', 601, 1000)]
        overlap_map = _get_overlap_map(old, new)
        assert [len(overlap_map[i]) for i in range(11)] == [1, 1, 1, 0, 0, 0, 1, 1, 1, 1, 0]

    def test_new_regions_start_later(self):
        old = [GenomicRegion('chr1', i * 100 + 1, (i + 1) * 100) for i in range(10)]
        new = [GenomicRegion('chr1', 301, 600), GenomicRegion('chr1', 601, 1000)]
        overlap_map = _get_overlap_map(old, new)
        assert [[ix for ix, _ in overlap_map[i]] for i in range(10)] == \
            [[], [], [], [0], [0], [0], [1], [1], [1], [1]]


class TestLoadFromHic:
    def test_bin_preserves_contacts(self, fine_hic_file):
        with Hic(fine_hic_file, mode='r') as source:
            binned = source.bin(1000)
            try:
                assert [(r.chromosome, r.start, r.end) for r in binned.regions][:2] == \
                    [('chr1', 1, 1000), ('chr1', 1001, 2000)]
                assert len(binned.regions) == 4 + 3 + 2
                assert contact_count(binned, norm=False) == contact_count(source, norm=False)
                m_fine = np.asarray(source.matrix(norm=False))
                m_binned = np.asarray(binned.matrix(norm=False))
                assert m_binned[0, 4] == m_fine[0:10, 40:50].sum()  # chr1 bin 0 x chr2 bin 0
            finally:
                binned.close()

    def test_bin_threads(self, fine_hic_file):
        with Hic(fine_hic_file, mode='r') as source:
            b1 = source.bin(1000, threads=1)
            b3 = source.bin(1000, threads=3)
            try:
                np.testing.assert_array_equal(np.asarray(b1.matrix(norm=False)),
                                              np.asarray(b3.matrix(norm=False)))
            finally:
                b1.close()
                b3.close()

    def test_bin_chromosomes(self, fine_hic_file, tmpdir):
        with Hic(fine_hic_file, mode='r') as source:
            binned = source.bin(1000, chromosomes=['chr2'], file_name=str(tmpdir.join('b.hic')))
            try:
                assert [r.chromosome for r in binned.regions] == ['chr2'] * 3
                assert contact_count(binned, norm=False) == \
                    contact_count(source, key=('chr2', 'chr2'), norm=False)
            finally:
                binned.close()

    def test_small_partitions(self, tmpdir):
        # edge tables of 7 regions, crossing chromosome boundaries
        file_name = str(tmpdir.join('p7.hic'))
        fine_hic(file_name=file_name, partition_strategy=7).close()
        with Hic(file_name, mode='r') as source:
            assert len(source._partition_breaks) > 10
            target = Hic()
            target.add_regions(make_regions(spec=(('chr1', 4), ('chr2', 3), ('chr3', 2)), bin_size=1000))
            target.load_from_hic(source, threads=2)
            try:
                assert contact_count(target, norm=False) == contact_count(source, norm=False)
                m_fine = np.asarray(source.matrix(norm=False))
                m_binned = np.asarray(target.matrix(norm=False))
                assert m_binned[4, 8] == m_fine[40:50, 80:90].sum()  # chr2 bin 0 x chr3 bin 1
            finally:
                target.close()

    def test_worker_error_raised(self, fine_hic_file, monkeypatch):
        import fanc.hic as hic_module

        def broken(edge, overlap_map):
            raise RuntimeError("broken overlap method")
        with Hic(fine_hic_file, mode='r') as source:
            target = Hic()
            target.add_regions(make_regions(spec=(('chr1', 4),), bin_size=1000))
            try:
                with pytest.raises(Exception):
                    target.load_from_hic(source, _edges_by_overlap_method=broken)
            finally:
                target.close()

    def test_copy_into_empty(self, hic):
        hic.bias_vector(np.linspace(0.5, 1.5, N))
        copy = Hic()
        copy.load_from_hic(hic)
        try:
            np.testing.assert_allclose(np.asarray(copy.matrix(norm=False)), np.asarray(hic.matrix(norm=False)))
            np.testing.assert_allclose(np.asarray(copy.matrix()), np.asarray(hic.matrix()))
        finally:
            copy.close()

    def test_non_fanc_source(self):
        source = make_list_matrix()
        target = Hic()
        target.add_regions([GenomicRegion(c, 1, 5000) for c in ('chr1', 'chr2', 'chr3')])
        try:
            target.load_from_hic(source)
            m = np.asarray(target.matrix(norm=False))
            d = dense()
            assert m[0, 1] == d[0:5, 5:8].sum()
            assert m[1, 1] == np.triu(d[5:8, 5:8]).sum()
        finally:
            target.close()

    def test_bin_in_memory(self):
        source = fine_hic()
        try:
            binned = source.bin(1000)
            assert contact_count(binned, norm=False) == contact_count(source, norm=False)
            binned.close()
        finally:
            source.close()

    def test_bin_writable_file(self, tmpdir):
        source = fine_hic(file_name=str(tmpdir.join('w.hic')))
        try:
            binned = source.bin(1000)
            assert contact_count(binned, norm=False) == contact_count(source, norm=False)
            binned.close()
        finally:
            source.close()


class TestHicMethods:
    def test_bias_vector(self, hic):
        np.testing.assert_array_equal(hic.bias_vector(), np.ones(N))
        np.testing.assert_array_equal(hic.bias_vector(np.arange(N, dtype=float)), np.arange(N))

    @pytest.mark.parametrize("method", ['KR', 'ice', 'vc', 'vanilla', 'sqrt_vc', 'VC-SQRT'])
    def test_normalise(self, hic, method):
        bias = hic.normalise(method)
        np.testing.assert_allclose(hic.bias_vector(), bias)
        assert not np.allclose(bias, 1)

    def test_normalise_unknown(self, hic):
        with pytest.raises(ValueError):
            hic.normalise('foo')

    def test_filter_diagonal(self, hic):
        hic.filter_diagonal(distance=1)
        assert all(abs(e.source - e.sink) > 1 or e.source_node.chromosome != e.sink_node.chromosome
                   for e in hic.edges())
        assert hic.filter_statistics()['diagonal'] > 0

    def test_filter_diagonal_queued(self, hic):
        hic.filter_diagonal(queue=True)
        assert len(hic.edges) == len(all_pairs())
        hic.run_queued_filters()
        assert len(hic.edges) == len(all_pairs()) - N

    @pytest.mark.parametrize("kwargs, masked", [
        ({}, []),                                   # default: 10% of the median
        ({'cutoff': 70}, [0, 1]),
        ({'rel_cutoff': 0.8}, [0, 1, 2]),
        ({'cutoff': 70, 'rel_cutoff': 0.8}, [0, 1]),   # lower threshold wins
        ({'cutoff': 100, 'rel_cutoff': 0.6}, [0]),
    ])
    def test_filter_low_coverage(self, hic, kwargs, masked):
        # marginals: 55, 65, 75, ..., 145; median 100
        hic.filter_low_coverage_regions(**kwargs)
        valid = list(hic.region_data('valid'))
        assert [i for i in range(N) if not valid[i]] == masked

    def test_low_coverage_filter_default(self, hic):
        f = LowCoverageFilter(hic)   # 10% of the median
        assert f._regions_to_mask == set()
        f = LowCoverageFilter(hic, cutoff=56)
        assert f._regions_to_mask == {0}

    def test_low_coverage_cutoffs(self, hic):
        f = LowCoverageFilter(hic, rel_cutoff=0.5)
        assert f.calculate_cutoffs(0.5) == (50., 150.)

    @pytest.mark.parametrize("kwargs", [{'cutoff': 0, 'rel_cutoff': 0.9},
                                        {'cutoff': 60, 'rel_cutoff': 0}])
    def test_low_coverage_zero_threshold(self, hic, kwargs):
        assert len(LowCoverageFilter(hic, **kwargs)._regions_to_mask) == 0

    def test_custom_edge_filter(self, hic):
        class DropRegion0(HicEdgeFilter):
            def valid_edge(self, edge):
                return edge.source != 0

        f = DropRegion0()
        f.set_hic_object(hic)
        hic.filter(f)
        assert len(hic.edges) == len(all_pairs()) - N

    def test_custom_edge_filter_without_hic(self, hic):
        class DropRegion0(HicEdgeFilter):
            def valid_edge(self, edge):
                return edge.source != 0

        hic.filter(DropRegion0())
        assert len(hic.edges) == len(all_pairs()) - N


def row_sums(matrix, key=None):
    return np.asarray(matrix.matrix(key, mask=False)).sum(axis=1)


class TestBalancing:
    @pytest.mark.parametrize("whole_matrix", [True, False])
    def test_kr(self, hic, whole_matrix):
        kr_balancing(hic, whole_matrix=whole_matrix)
        if whole_matrix:
            np.testing.assert_allclose(row_sums(hic), 1, rtol=1e-5)
        else:
            for chromosome in ('chr1', 'chr2', 'chr3'):
                np.testing.assert_allclose(row_sums(hic, (chromosome, chromosome)), 1, rtol=1e-5)

    @pytest.mark.parametrize("whole_matrix", [True, False])
    def test_kr_restore_coverage(self, hic, whole_matrix):
        raw = full_sum(hic, norm=False)
        kr_balancing(hic, whole_matrix=whole_matrix, restore_coverage=True)
        if whole_matrix:
            assert np.isclose(full_sum(hic), raw)

    def test_kr_empty_row(self):
        hic = make_matrix(skip=(2,))
        try:
            bias = kr_balancing(hic)
            assert bias[2] == 0
            sums = row_sums(hic)
            np.testing.assert_allclose(np.delete(sums, 2), 1, rtol=1e-5)
        finally:
            hic.close()

    def test_kr_inter_only(self, hic):
        kr_balancing(hic, intra_chromosomal=False)
        m = np.asarray(hic.matrix(mask=False))
        for s, e in ((0, 5), (5, 8), (8, 10)):
            m[s:e, s:e] = 0
        np.testing.assert_allclose(m.sum(axis=1), 1, rtol=1e-5)

    def test_kr_intra_only(self, hic):
        kr_balancing(hic, inter_chromosomal=False)
        m = np.asarray(hic.matrix(mask=False))
        for s, e in ((0, 5), (5, 8), (8, 10)):
            np.testing.assert_allclose(m[s:e, s:e].sum(axis=1), 1, rtol=1e-5)

    def test_ice_intra_only(self, hic):
        ice_balancing(hic, inter_chromosomal=False)
        m = np.asarray(hic.matrix(mask=False))
        for s, e in ((0, 5), (5, 8), (8, 10)):
            np.testing.assert_allclose(m[s:e, s:e].sum(axis=1), 1, rtol=0.05)

    def test_ice_chromosome_without_edges(self, hic):
        from fanc.general import MaskFilter

        class DropChr3(MaskFilter):
            def valid(self, row):
                return row['sink'] < 8

        hic.filter(DropChr3())
        with pytest.warns(UserWarning, match='no valid edges'):
            bias = ice_balancing(hic, whole_matrix=False)
        np.testing.assert_array_equal(bias[8:], 1)

    def test_ice_chromosome_with_zero_contacts(self):
        hic = make_matrix(w=lambda i, j: weight(i, j) if i < 8 else 0.)
        try:
            ice_balancing(hic, whole_matrix=False)
        finally:
            hic.close()

    def test_ice_max_iterations(self, hic):
        bias = ice_balancing(hic, max_iterations=1)
        np.testing.assert_allclose(bias, sqrt_vanilla_coverage_norm(make_matrix()))

    @pytest.mark.parametrize("whole_matrix", [True, False])
    def test_sqrt_vc(self, hic, whole_matrix):
        if whole_matrix:
            marginals = dense().sum(axis=1)
        else:
            marginals = np.concatenate([dense()[s:e, s:e].sum(axis=1) for s, e in ((0, 5), (5, 8), (8, 10))])
        bias = sqrt_vanilla_coverage_norm(hic, whole_matrix=whole_matrix)
        np.testing.assert_allclose(bias, 1 / np.sqrt(marginals))

    def test_vc_per_chromosome(self, hic):
        bias = vanilla_coverage_norm(hic, whole_matrix=False)
        m = dense()[0:5, 0:5].sum(axis=1)
        # bias proportional to 1 / marginal
        np.testing.assert_allclose(bias[0:5] / bias[0], m[0] / m)

    def test_vc_whole_matrix(self, hic):
        bias = vanilla_coverage_norm(hic, whole_matrix=True)
        m = dense().sum(axis=1)
        np.testing.assert_allclose(bias / bias[0], m[0] / m)

    def test_ice_restore_coverage_empty_row(self):
        hic = make_matrix(skip=(2,))
        try:
            raw = full_sum(hic, norm=False)
            ice_balancing(hic, restore_coverage=True)
            assert full_sum(hic) == pytest.approx(raw, rel=0.02)
        finally:
            hic.close()

    @pytest.mark.parametrize("balance", [
        kr_balancing, ice_balancing,
        lambda h: kr_balancing(h, whole_matrix=False),
    ], ids=['kr', 'ice', 'kr-per-chromosome'])
    def test_balancing_ignores_stale_valid_flags(self, balance):
        fresh = make_matrix()
        flagged = make_matrix()
        try:
            expected = balance(fresh)
            flagged.region_data('valid', [i != 2 for i in range(N)])
            np.testing.assert_allclose(balance(flagged), expected)
        finally:
            fresh.close()
            flagged.close()

    def test_ice_per_chromosome_ignores_stale_valid_flags(self):
        fresh = make_matrix()
        flagged = make_matrix()
        try:
            expected = ice_balancing(fresh, whole_matrix=False)
            flagged.region_data('valid', [i != 2 for i in range(N)])
            np.testing.assert_allclose(ice_balancing(flagged, whole_matrix=False), expected)
        finally:
            fresh.close()
            flagged.close()

    def test_correct_matrix_sparse_rows(self):
        m = dense()
        m[2, :] = m[:, 2] = 0
        m[2, 2] = 0
        corrected, bias = correct_matrix(m)
        assert bias[2] == 0
        np.testing.assert_allclose(np.delete(corrected.sum(axis=1), 2), 1, rtol=1e-5)
        corrected, bias = correct_matrix(m, restore_coverage=True)
        assert np.isclose(corrected.sum(), m.sum())

    def test_correct_matrix_gives_up(self, monkeypatch):
        import fanc.hic as hic_module

        def fail(*args, **kwargs):
            raise ValueError("does not converge")
        monkeypatch.setattr(hic_module, 'get_bias_vector', fail)
        with pytest.raises(RuntimeError):
            correct_matrix(dense(), max_attempts=3)

    def test_get_bias_vector(self):
        a = dense()
        for kwargs in ({}, {'high_precision': True}):
            x = get_bias_vector(a, **kwargs)
            np.testing.assert_allclose((x[:, None] * a * x).sum(axis=1), 1, rtol=1e-5)
        x = get_bias_vector(a.tolist())
        np.testing.assert_allclose((x[:, None] * a * x).sum(axis=1), 1, rtol=1e-5)

    def test_get_bias_vector_errors(self):
        a = dense()
        a[2, :] = a[:, 2] = 0
        with pytest.raises(ValueError):
            get_bias_vector(a)
        with pytest.raises(ValueError):
            get_bias_vector(dense(), outer_limit=0)

    def test_get_bias_vector_fl(self):
        get_bias_vector(dense(), fl=1)

    def test_get_bias_vector_x0(self):
        a = dense()
        x = get_bias_vector(a, x0=np.ones(N))
        np.testing.assert_allclose((x[:, None] * a * x).sum(axis=1), 1, rtol=1e-5)

    def test_marginal_error(self):
        assert _marginal_error(np.array([1., 1., 0., 1.])) == 0
        assert _marginal_error(np.array([1., 3.])) > 0


def make_legacy(node_annot_biases=None):
    hic = LegacyHic()
    if node_annot_biases is not None:
        table = hic.file.create_table('/', 'node_annot', {'bias': tables.Float64Col()})
        row = table.row
        for b in node_annot_biases:
            row['bias'] = b
            row.append()
        table.flush()
    hic.add_regions(make_regions())
    hic.add_edges([Edge(i, j, weight=weight(i, j)) for i, j in all_pairs()])
    return hic


class TestLegacyHic:
    def test_bias_vector(self):
        hic = make_legacy(np.ones(N) * 2)
        try:
            np.testing.assert_array_equal(hic.bias_vector(), np.ones(N) * 2)
            np.testing.assert_allclose(np.asarray(hic.matrix(norm=True)), 4 * dense())
        finally:
            hic.close()

    def test_bias_vector_length_mismatch(self):
        hic = make_legacy(np.ones(3) * 2)
        try:
            np.testing.assert_array_equal(hic.bias_vector(), np.ones(N))
        finally:
            hic.close()

    def test_marginals_and_mappable(self):
        hic = make_legacy(np.ones(N))
        try:
            np.testing.assert_allclose(hic.marginals(norm=False), dense().sum(axis=1))
            assert hic.mappable().all()
        finally:
            hic.close()

    def test_expected_values(self):
        hic = make_legacy(np.ones(N))
        try:
            intra, per_chromosome, inter = hic.expected_values(norm=False)
            np.testing.assert_allclose(hic.expected_values(selected_chromosome='chr1'),
                                       per_chromosome['chr1'])
        finally:
            hic.close()

    def test_bias_vector_missing(self):
        hic = make_legacy()
        try:
            np.testing.assert_array_equal(hic.bias_vector(), np.ones(N))
        finally:
            hic.close()

    def test_expected_values_norm(self):
        hic = make_legacy(np.ones(N) * 2)
        try:
            corrected = hic.expected_values(norm=True)[0]
            uncorrected = hic.expected_values(norm=False)[0]
            np.testing.assert_allclose(np.asarray(corrected), 4 * np.asarray(uncorrected))
        finally:
            hic.close()

    def test_marginals_positional_key(self):
        hic = make_legacy(np.ones(N))
        try:
            np.testing.assert_allclose(hic.marginals(('chr2', 'chr2'), masked=False, norm=False),
                                       dense()[5:8, 5:8].sum(axis=1))
        finally:
            hic.close()


class TestHicAuditRegressions:
    @pytest.mark.parametrize("weight_, n", [(7, 3), (6, 3), (-5, 2), (0, 2), (5.5, 2), (np.float64(4.0), 3)])
    def test_split_weight(self, weight_, n):
        from fanc.hic import _split_weight
        parts = _split_weight(weight_, n)
        assert len(parts) == n and np.isclose(sum(parts), weight_)
        if float(weight_).is_integer():
            assert all(float(p).is_integer() for p in parts) and max(parts) - min(parts) <= 1

    def test_in_process_and_worker_binning_agree(self, fine_hic_file):
        results = []
        for mode in ('r', 'a'):   # 'a': binned in this process
            with Hic(fine_hic_file, mode=mode) as source:
                binned = source.bin(1000)
                results.append(np.asarray(binned.matrix(norm=False)))
                binned.close()
        # integer splits of contacts across bins are random: compare per-region sums
        np.testing.assert_array_equal(np.triu(results[0]).sum(), np.triu(results[1]).sum())
        np.testing.assert_allclose(results[0].sum(axis=1), results[1].sum(axis=1), rtol=0.05)

    def test_bin_legacy_creates_hic(self):
        hic = make_legacy(np.ones(N))
        try:
            binned = hic.bin(5000)
            assert type(binned) is Hic
            assert contact_count(binned, norm=False) == contact_count(hic, norm=False)
            binned.close()
        finally:
            hic.close()

    def test_low_coverage_ignores_stale_valid_flags(self, hic):
        hic.region_data('valid', [i != 9 for i in range(N)])
        f = LowCoverageFilter(hic, cutoff=60)
        assert f._regions_to_mask == {0}

    def test_ice_whole_matrix_without_contacts(self):
        hic = Hic()
        hic.add_regions(make_regions())
        try:
            with pytest.warns(UserWarning, match='no valid edges'):
                bias = ice_balancing(hic)
            np.testing.assert_array_equal(bias, 1)
        finally:
            hic.close()

    def test_get_bias_vector_fl(self):
        x = get_bias_vector(dense(), fl=1)
        np.testing.assert_allclose((x[:, None] * dense() * x).sum(axis=1), 1, rtol=1e-5)


# ---------------------------------------------------------------------------
# PERF-1: vectorised binning of fragment-level matrices
# ---------------------------------------------------------------------------

def fragment_regions(spec=(('chr1', 15000), ('chr2', 11000), ('chr3', 2500)), mean_size=150,
                     seed=0, large=3):
    """
    Restriction-fragment-like regions: random sizes, so that fragments
    cross bin boundaries; `large` fragments per chromosome span several kb.
    """
    rng = np.random.default_rng(seed)
    regions = []
    for chromosome, length in spec:
        cuts = set(rng.choice(np.arange(2, length - 1), size=length // mean_size, replace=False).tolist())
        # remove all cuts in a few windows to create large fragments
        if length > 4 * 2500:
            for start in rng.choice(np.arange(1, length - 3000), size=large, replace=False):
                cuts -= set(range(int(start), int(start) + 2500))
        cuts = np.array(sorted(cuts), dtype=np.int64)
        starts = np.concatenate([[1], cuts + 1])
        ends = np.concatenate([cuts, [length]])
        for start, end in zip(starts, ends):
            regions.append(GenomicRegion(chromosome, int(start), int(end), ix=len(regions)))
    return regions


def fragment_hic(file_name=None, n_edges=4000, seed=0, float_weights=False, regions=None, **kwargs):
    """Fragment-level Hic with random contacts (unique pairs) and weights."""
    rng = np.random.default_rng(seed)
    regions = fragment_regions(seed=seed) if regions is None else regions
    hic = Hic(file_name=file_name, mode='w', **kwargs) if file_name else Hic(**kwargs)
    hic.add_regions(regions)
    n = len(regions)
    pairs = set()
    while len(pairs) < n_edges:
        i, j = sorted(rng.integers(0, n, 2).tolist())
        # contacts close to the diagonal are most common, as in Hi-C
        if rng.random() < 0.7:
            j = min(n - 1, i + int(rng.integers(0, 20)))
        pairs.add((i, j))
    edges = []
    for i, j in sorted(pairs):
        w = float(rng.integers(1, 12)) if not float_weights else float(rng.uniform(0.1, 9.0))
        edges.append(Edge(i, j, weight=w))
    hic.add_edges(edges)
    return hic


def _reference(edge, overlap_map):
    """Same as the default overlap method, but forces the per-edge reference path."""
    return _edge_overlap_split_rao(edge, overlap_map)


def edge_dict(matrix):
    edges = {}
    for e in matrix.edges(lazy=True, norm=False):
        assert (e.source, e.sink) not in edges
        edges[(e.source, e.sink)] = e.weight
    return edges


def bin_fast_and_reference(source, bin_size, chromosomes=None):
    """Bin with the vectorised path (Hic.bin) and with the per-edge reference."""
    fast = source.bin(bin_size, chromosomes=chromosomes)
    reference = Hic()
    reference.add_regions(fast.regions(lazy=False), preserve_attributes=False)
    reference.load_from_hic(source, chromosomes=chromosomes, _edges_by_overlap_method=_reference)
    return fast, reference


@pytest.fixture
def deterministic_split(monkeypatch):
    """
    Integer remainders go to the first pairs in both implementations (the
    reference shuffles the parts with random.shuffle, the vectorised one
    ranks them by random priorities).
    """
    monkeypatch.setattr(random, 'shuffle', lambda x: None)
    monkeypatch.setattr(hic_module, '_remainder_priorities', lambda shape, rng: np.zeros(shape))


def _assert_same_edges(a, b, exact=True):
    ea, eb = edge_dict(a), edge_dict(b)
    assert set(ea) == set(eb)
    keys = sorted(ea)
    if exact:
        assert [ea[k] for k in keys] == [eb[k] for k in keys]
    else:
        np.testing.assert_allclose([ea[k] for k in keys], [eb[k] for k in keys], rtol=1e-12)


class TestChromosomeCodes:
    def test_codes(self):
        codes, names, contiguous = _chromosome_codes(np.array([b'chr2', b'chr2', b'chr1', b'chrX']))
        assert codes.tolist() == [0, 0, 1, 2]
        assert names == ['chr2', 'chr1', 'chrX']
        assert contiguous

    def test_not_contiguous(self):
        codes, names, contiguous = _chromosome_codes(np.array(['chr1', 'chr2', 'chr1'], dtype=object))
        assert codes.tolist() == [0, 1, 0]
        assert names == ['chr1', 'chr2']
        assert not contiguous

    def test_empty(self):
        codes, names, contiguous = _chromosome_codes(np.array([]))
        assert len(codes) == 0 and names == [] and contiguous

    def test_region_arrays_table_and_list(self):
        regions = fragment_regions(spec=(('chr1', 2000), ('chr2', 1000)))
        hic = Hic()
        hic.add_regions(regions)
        try:
            from_table = _region_arrays(hic)
            from_list = _region_arrays(make_list_matrix())
        finally:
            hic.close()
        assert from_table[1] == ['chr1', 'chr2'] and from_table[2]
        assert from_table[3].tolist() == [r.start for r in regions]
        assert from_table[4].tolist() == [r.end for r in regions]
        assert from_list[1] == ['chr1', 'chr2', 'chr3']
        assert from_list[3].tolist() == [r.start for r in make_regions()]


class TestOverlapRanges:
    def _check(self, old, new):
        """_overlap_ranges agrees with the first/last regions of _get_overlap_map."""
        overlap_map = _get_overlap_map(old, new)
        hic_old, hic_new = Hic(), Hic()
        hic_old.add_regions(old, preserve_attributes=False)
        hic_new.add_regions(new, preserve_attributes=False)
        try:
            first, last = _overlap_ranges(_region_arrays(hic_old), _region_arrays(hic_new))
        finally:
            hic_old.close()
            hic_new.close()
        assert first.tolist() == [m[0][0] if m else -1 for m in (overlap_map[i] for i in range(len(old)))]
        assert last.tolist() == [m[-1][0] if m else -1 for m in (overlap_map[i] for i in range(len(old)))]

    @pytest.mark.parametrize("bin_size", [100, 250, 1000, 5000])
    def test_fragments(self, bin_size):
        old = fragment_regions()
        new = make_regions(spec=(('chr1', 15000 // bin_size + 1), ('chr2', 11000 // bin_size + 1),
                                 ('chr3', 2500 // bin_size + 1)), bin_size=bin_size)
        self._check(old, new)

    def test_gaps_missing_and_extra_chromosomes(self):
        old = [GenomicRegion('chr1', i * 100 + 1, (i + 1) * 100) for i in range(10)] + \
              [GenomicRegion('chr9', 1, 100)]
        new = [GenomicRegion('chr0', 1, 100), GenomicRegion('chr1', 1, 300),
               GenomicRegion('chr1', 601, 1000)]
        self._check(old, new)

    def test_new_regions_start_later_and_single_base(self):
        old = [GenomicRegion('chr1', i * 100 + 1, (i + 1) * 100) for i in range(10)] + \
              [GenomicRegion('chr1', 1000, 1000)]
        new = [GenomicRegion('chr1', 301, 600), GenomicRegion('chr1', 601, 1000)]
        self._check(old, new)

    def test_unsorted_or_overlapping_regions(self):
        regions = lambda spec: (np.zeros(len(spec), dtype=np.int64), ['chr1'], True,
                                np.array([s for s, _ in spec]), np.array([e for _, e in spec]))
        sorted_bins = regions([(1, 100), (101, 200)])
        # old regions not sorted by start
        assert _overlap_ranges(regions([(101, 150), (1, 100)]), sorted_bins) is None
        # overlapping or unsorted new regions
        assert _overlap_ranges(regions([(1, 100)]), regions([(1, 150), (101, 200)])) is None
        assert _overlap_ranges(regions([(1, 100)]), regions([(101, 200), (1, 100)])) is None
        # region ending before it starts
        assert _overlap_ranges(regions([(100, 1)]), sorted_bins) is None
        assert _overlap_ranges(regions([(1, 100)]), sorted_bins) is not None


class TestRaoSplitArrays:
    def _reference_edges(self, sources, sinks, weights, overlap_map):
        edges = []
        for s, t, w in zip(sources, sinks, weights):
            for new_source, new_sink, new_weight in _edge_overlap_split_rao([s, t, w], overlap_map):
                if new_weight != 0:
                    edges.append((new_source, new_sink, new_weight))
        return edges

    @pytest.mark.parametrize("weights", ['int', 'float', 'mixed'])
    def test_matches_reference(self, deterministic_split, weights):
        rng = np.random.default_rng(1)
        # region 0..n-1 map to random first/last bins: 0, 1, 2 or 3 bins (middle bins ignored)
        n = 60
        first = rng.integers(0, 40, n)
        last = first + rng.choice([0, 0, 1, 2], n)
        first[rng.random(n) < 0.1] = -1
        last[first < 0] = -1
        overlap_map = {i: ([] if first[i] < 0 else
                           [[int(b), 1.0] for b in range(first[i], last[i] + 1)]) for i in range(n)}
        sources = rng.integers(0, n, 3000)
        sinks = rng.integers(0, n, 3000)
        sinks[:300] = sources[:300]  # same-region contacts
        if weights == 'int':
            w = rng.integers(-3, 12, 3000).astype(float)
        elif weights == 'float':
            w = rng.uniform(-2, 9, 3000)
        else:
            w = np.where(rng.random(3000) < 0.5, rng.integers(0, 12, 3000), rng.uniform(0, 9, 3000))
            w[:5] = [np.nan, np.inf, -np.inf, 0.0, 2 ** 40 + 1]

        new_sources, new_sinks, new_weights = _rao_split_arrays(sources, sinks, w, first, last,
                                                                np.random.default_rng())
        got = sorted(zip(new_sources.tolist(), new_sinks.tolist(), new_weights.tolist()),
                     key=lambda x: (x[0], x[1], str(x[2])))
        expected = sorted(((int(s), int(t), float(x)) for s, t, x in
                           self._reference_edges(sources, sinks, w, overlap_map)),
                          key=lambda x: (x[0], x[1], str(x[2])))
        assert len(got) == len(expected)
        for (s1, t1, w1), (s2, t2, w2) in zip(got, expected):
            assert (s1, t1) == (s2, t2)
            assert w1 == w2 or (np.isnan(w1) and np.isnan(w2))

    def test_remainder_is_random_and_balanced(self):
        # a weight of 1 split over two bins goes to either bin with equal probability
        first, last = np.array([0, 2]), np.array([1, 2])
        n = 4000
        sources, sinks, weights = _rao_split_arrays(np.zeros(n, dtype=int), np.ones(n, dtype=int),
                                                    np.ones(n), first, last, np.random.default_rng(3))
        assert len(sources) == n and np.all(weights == 1)
        assert set(zip(sources.tolist(), sinks.tolist())) == {(0, 2), (1, 2)}
        assert abs(np.mean(sources == 0) - 0.5) < 0.05

        # weight 5 over the three pairs of a same-region contact: parts 2, 2, 1 in random order
        sources, sinks, weights = _rao_split_arrays(np.zeros(n, dtype=int), np.zeros(n, dtype=int),
                                                    np.full(n, 5.0), first, last, np.random.default_rng(4))
        pairs = list(zip(sources.tolist(), sinks.tolist()))
        assert set(pairs) == {(0, 0), (0, 1), (1, 1)}
        ones = [p for p, w in zip(pairs, weights) if w == 1]
        assert len(ones) == n and sorted(set(weights.tolist())) == [1.0, 2.0]
        counts = [ones.count(p) / n for p in [(0, 0), (0, 1), (1, 1)]]
        assert all(abs(c - 1 / 3) < 0.05 for c in counts)

    def test_unmapped_and_empty(self):
        first, last = np.array([-1, 0]), np.array([-1, 0])
        out = _rao_split_arrays([0, 1], [1, 1], [3, 4], first, last, np.random.default_rng())
        assert [x.tolist() for x in out] == [[0], [0], [4.0]]
        out = _rao_split_arrays([], [], [], first, last, np.random.default_rng())
        assert all(len(x) == 0 for x in out)

    def test_sum_pairs(self):
        keys, sums = _sum_pairs(np.array([1, 0, 1, 2]), np.array([3, 2, 3, 2]), np.array([1., 2., 3., 4.]), 10)
        assert keys.tolist() == [2, 13, 22] and sums.tolist() == [2., 4., 4.]


class TestAddEdgeArrays:
    def test_matches_add_edge_simple(self):
        rng = np.random.default_rng(0)
        regions = make_regions(spec=(('chr1', 30), ('chr2', 25)), bin_size=100)
        sources = rng.integers(0, len(regions), 500)
        sinks = rng.integers(0, len(regions), 500)
        weights = rng.uniform(0, 5, 500)
        a, b = Hic(partition_strategy=7), Hic(partition_strategy=7)
        try:
            for m in (a, b):
                m.add_regions(regions)
            for s, t, w in zip(sources, sinks, weights):
                a.add_edge_simple(int(s), int(t), weight=float(w))
            a.flush()
            b._add_edge_arrays(sources, sinks, weights)
            b.flush()
            rows = lambda m: sorted((ij, int(r['source']), int(r['sink']), float(r['weight']), int(r['_mask']))
                                    for ij, t in m._iter_edge_tables() for r in t.iterrows())
            assert rows(a) == rows(b)
            assert b._edges_dirty is False
            np.testing.assert_allclose(np.asarray(a.matrix(norm=False)), np.asarray(b.matrix(norm=False)))
        finally:
            a.close()
            b.close()

    def test_empty_and_no_weight_field(self):
        pairs = make_pairs(additional_edge_fields={'foo': tables.Int32Col(pos=0)})
        try:
            pairs._add_edge_arrays([], [])
            with pytest.raises(ValueError):
                pairs._add_edge_arrays([0], [1], [2.0])
        finally:
            pairs.close()


class TestVectorisedBinning:
    """PERF-1: Hic.bin / load_from_hic give the same result as the per-edge reference."""

    @pytest.mark.parametrize("bin_size", [100, 500, 1000, 3000])
    @pytest.mark.parametrize("partition_strategy", ['auto', 'chromosome', 40])
    def test_same_as_reference(self, deterministic_split, tmpdir, bin_size, partition_strategy):
        file_name = str(tmpdir.join('fragments.hic'))
        fragment_hic(file_name=file_name, partition_strategy=partition_strategy).close()
        with Hic(file_name, mode='r') as source:
            fast, reference = bin_fast_and_reference(source, bin_size)
            try:
                _assert_same_edges(fast, reference)
                assert contact_count(fast, norm=False) == contact_count(source, norm=False)
            finally:
                fast.close()
                reference.close()

    def test_float_weights(self, deterministic_split):
        source = fragment_hic(float_weights=True, partition_strategy=40)
        try:
            fast, reference = bin_fast_and_reference(source, 700)
            try:
                _assert_same_edges(fast, reference, exact=False)
            finally:
                fast.close()
                reference.close()
        finally:
            source.close()

    def test_masked_edges(self, deterministic_split):
        source = fragment_hic(partition_strategy=40)
        try:
            source.filter(DropRegion(5))
            source.filter(DiagonalFilter(source, distance=2))
            fast, reference = bin_fast_and_reference(source, 1000)
            try:
                _assert_same_edges(fast, reference)
                all_rows = sum(float(r['weight']) for _, t in source._iter_edge_tables()
                               for r in t._iter_visible_and_masked())
                assert contact_count(fast, norm=False) == contact_count(source, norm=False) < all_rows
            finally:
                fast.close()
                reference.close()
        finally:
            source.close()

    def test_chromosomes(self, deterministic_split):
        source = fragment_hic(partition_strategy=40)
        try:
            fast, reference = bin_fast_and_reference(source, 1000, chromosomes=['chr3', 'chr1'])
            try:
                assert [c for c in fast.chromosomes()] == ['chr3', 'chr1']
                _assert_same_edges(fast, reference)
            finally:
                fast.close()
                reference.close()
        finally:
            source.close()

    def test_bands_written_at_end_when_not_contiguous(self, deterministic_split, monkeypatch):
        source = fragment_hic(partition_strategy=40)
        try:
            fast = source.bin(1000)
            target = Hic()
            target.add_regions(fast.regions(lazy=False), preserve_attributes=False)
            codes, names, _, starts, ends = _region_arrays(source)
            ranges = _overlap_ranges((codes, names, True, starts, ends), _region_arrays(target))
            target._bin_edge_tables(source, ranges, (codes, names, False, starts, ends))
            target.flush()
            try:
                _assert_same_edges(fast, target)
            finally:
                fast.close()
                target.close()
        finally:
            source.close()

    def test_bands_written_early(self, monkeypatch):
        """Each chromosome band is written once, after the edge tables of its chromosome."""
        source = fragment_hic(partition_strategy=40)
        writes = []
        original = Hic._add_summed_pairs

        def spy(self, keys, sums):
            n = len(self.regions)
            writes.append(sorted({self.regions[int(k // n)].chromosome for k in keys}))
            return original(self, keys, sums)
        monkeypatch.setattr(Hic, '_add_summed_pairs', spy)
        try:
            source.bin(1000).close()
        finally:
            source.close()
        assert writes == [['chr1'], ['chr2'], ['chr3']]

    def test_unsorted_regions_use_reference(self, deterministic_split, monkeypatch):
        calls = []
        original = Hic._bin_in_process

        def spy(self, *args, **kwargs):
            calls.append(args[3])
            return original(self, *args, **kwargs)
        monkeypatch.setattr(Hic, '_bin_in_process', spy)

        source = fine_hic()
        targets = []
        try:
            for method in (_edge_overlap_split_rao, _reference):
                target = Hic()
                # overlapping target regions
                target.add_regions([GenomicRegion('chr1', 1, 2000), GenomicRegion('chr1', 1001, 4000)])
                target.load_from_hic(source, _edges_by_overlap_method=method)
                targets.append(target)
            assert calls == [_edge_overlap_split_rao, _reference]
            _assert_same_edges(*targets)
            assert edge_dict(targets[0])[(0, 1)] > 0
        finally:
            source.close()
            for target in targets:
                target.close()

    def test_custom_method_uses_reference(self, monkeypatch):
        calls = []
        source = fine_hic()
        target = Hic()
        target.add_regions(make_regions(spec=(('chr1', 4), ('chr2', 3), ('chr3', 2)), bin_size=1000))

        def method(edge, overlap_map):
            calls.append(edge)
            return _edge_overlap_split_rao(edge, overlap_map)
        try:
            target.load_from_hic(source, _edges_by_overlap_method=method)
            assert len(calls) == len(source.edges)
            assert contact_count(target, norm=False) == contact_count(source, norm=False)
        finally:
            source.close()
            target.close()

    def test_non_fanc_source_same_as_reference(self, deterministic_split):
        source = make_list_matrix()
        targets = []
        try:
            for method in (_edge_overlap_split_rao, _reference):
                target = Hic()
                target.add_regions([GenomicRegion(c, s, s + 2499) for c in ('chr1', 'chr2', 'chr3')
                                    for s in (1, 2501)])
                target.load_from_hic(source, _edges_by_overlap_method=method)
                targets.append(target)
            _assert_same_edges(*targets)
        finally:
            for target in targets:
                target.close()

    def test_legacy_source(self, deterministic_split):
        hic = make_legacy(np.ones(N))
        try:
            fast, reference = bin_fast_and_reference(hic, 2000)
            try:
                _assert_same_edges(fast, reference)
            finally:
                fast.close()
                reference.close()
        finally:
            hic.close()

    def test_random_split_preserves_contacts(self):
        """Without the deterministic patch: totals and per-region sums are preserved."""
        source = fragment_hic(partition_strategy=40)
        try:
            a, b = source.bin(1000), source.bin(1000)
            try:
                ma, mb = np.asarray(a.matrix(norm=False)), np.asarray(b.matrix(norm=False))
                assert np.triu(ma).sum() == np.triu(mb).sum() == contact_count(source, norm=False)
                assert np.all(ma == np.round(ma))
            finally:
                a.close()
                b.close()
        finally:
            source.close()


class TestVectorisedBinningEdgeCases:
    """PERF-1: edge tables without binned regions or unmasked rows, zero weights, empty pairs."""

    def test_unselected_chromosomes_and_masked_tables(self, deterministic_split, monkeypatch):
        source = fragment_hic(partition_strategy='chromosome')
        read_tables = []
        original_read = tables.Table.read

        def spy(table, *args, **kwargs):
            if table._v_file is source.file and table._v_name.startswith('chrpair_'):
                read_tables.append(table._v_name)
            return original_read(table, *args, **kwargs)
        try:
            # all chr3 contacts masked
            chr3_start = source.chromosome_bins['chr3'][0]

            class DropChr3(HicEdgeFilter):
                def valid_edge(self, edge):
                    return edge.sink < chr3_start
            source.filter(DropChr3())
            monkeypatch.setattr(tables.Table, 'read', spy)
            fast, reference = bin_fast_and_reference(source, 1000, chromosomes=['chr2', 'chr3'])
            monkeypatch.undo()
            try:
                # chromosome partitions: chr1 = 0, chr2 = 1, chr3 = 2; tables with chr1 are skipped
                assert sorted(read_tables) == ['chrpair_1_1', 'chrpair_1_2', 'chrpair_2_2']
                _assert_same_edges(fast, reference)
                assert len(edge_dict(fast)) > 0
                assert all(fast.regions[s].chromosome == 'chr2' == fast.regions[t].chromosome
                           for s, t in edge_dict(fast))
            finally:
                fast.close()
                reference.close()
        finally:
            source.close()

    def test_zero_weights(self):
        source = Hic()
        source.add_regions(fragment_regions(spec=(('chr1', 3000),)))
        source.add_edges([Edge(i, i + 1, weight=0.0) for i in range(10)])
        try:
            binned = source.bin(1000)
            try:
                assert len(binned.edges) == 0
            finally:
                binned.close()
        finally:
            source.close()

    def test_non_fanc_source_empty_chromosome_pair(self, deterministic_split):
        # no contacts between chr1 (regions 0-4) and chr3 (regions 8-9)
        source = ListMatrix(make_regions())
        for i, j in all_pairs():
            if not (i < 5 and j >= 8):
                source.add_edge(Edge(i, j, weight=weight(i, j)))
        targets = []
        try:
            for method in (_edge_overlap_split_rao, _reference):
                target = Hic()
                target.add_regions([GenomicRegion(c, 1, 5000) for c in ('chr1', 'chr2', 'chr3')])
                target.load_from_hic(source, _edges_by_overlap_method=method)
                targets.append(target)
            _assert_same_edges(*targets)
            assert (0, 2) not in edge_dict(targets[0])
        finally:
            for target in targets:
                target.close()


def kr_hic(spec=(('chr1', 60), ('chr2', 45), ('chr3', 30)), seed=0, empty=(7, 70), sparse=(20,), **kwargs):
    """
    Hi-C-like matrix for KR balancing: integer counts that decay with distance,
    fewer inter-chromosomal contacts, rows without contacts (empty) and rows
    with a single contact (sparse).
    """
    rng = np.random.default_rng(seed)
    regions = make_regions(spec=spec, bin_size=1000)
    chromosomes = [r.chromosome for r in regions]
    edges = []
    for i in range(len(regions)):
        for j in range(i, len(regions)):
            if i in empty or j in empty:
                continue
            if i in sparse or j in sparse:
                if i == j:
                    edges.append(Edge(i, j, weight=3.))
                continue
            if chromosomes[i] == chromosomes[j]:
                p, mean = 1. / (1 + 0.1 * (j - i)), 40. / (1 + j - i)
            else:
                p, mean = 0.05, 1.
            if rng.random() < p:
                edges.append(Edge(i, j, weight=float(rng.poisson(mean) + 1)))
    hic = Hic(**kwargs)
    hic.add_regions(regions)
    hic.add_edges(edges)
    return hic


KR_MODES = {
    'chromosome': dict(whole_matrix=False),
    'chromosome_cov': dict(whole_matrix=False, restore_coverage=True),
    'whole': dict(whole_matrix=True),
    'whole_cov': dict(whole_matrix=True, restore_coverage=True),
    'inter': dict(whole_matrix=True, intra_chromosomal=False),
    'intra': dict(whole_matrix=True, inter_chromosomal=False),
    'none': dict(whole_matrix=True, intra_chromosomal=False, inter_chromosomal=False),
}


# Sparse and dense matrix-vector products round differently, and the KR
# iterations (convergence tolerance 1e-6) amplify this slightly. Inter-only
# balancing is badly conditioned (biases over 14 orders of magnitude).
KR_RTOL = {'inter': 1e-7}


def dense_kr(hic, monkeypatch, **kwargs):
    """kr_balancing on dense numpy matrices (the implementation before PERF-7)."""
    with monkeypatch.context() as m:
        m.setattr(hic_module, '_kr_edge_source', lambda _: None)
        return kr_balancing(hic, **kwargs)


def dense_raw(hic, key=None):
    return np.array(hic.matrix(key, norm=False, mask=False, check_valid=False))


class TestSparseContactMatrix:
    @pytest.mark.parametrize("partition_strategy", ['chromosome', 7, 'auto'])
    def test_same_as_dense(self, partition_strategy):
        hic = kr_hic(partition_strategy=partition_strategy)
        try:
            codes, names, weight_field = hic_module._kr_edge_source(hic)
            assert names == ['chr1', 'chr2', 'chr3']
            for chromosome, (start, end) in hic.chromosome_bins.items():
                m = hic_module._sparse_contact_matrix(hic, start, end, weight_field)
                assert m.format == 'csr'
                np.testing.assert_array_equal(m.toarray(), dense_raw(hic, (chromosome, chromosome)))
            m = hic_module._sparse_contact_matrix(hic, 0, len(codes), weight_field)
            np.testing.assert_array_equal(m.toarray(), dense_raw(hic))
            # any range, not just chromosomes
            m = hic_module._sparse_contact_matrix(hic, 50, 80, weight_field)
            np.testing.assert_array_equal(m.toarray(), dense_raw(hic)[50:80, 50:80])
        finally:
            hic.close()

    @pytest.mark.parametrize("intra, inter", [(False, True), (True, False), (False, False)])
    def test_intra_inter(self, intra, inter):
        hic = kr_hic(partition_strategy=7)
        try:
            codes, _, weight_field = hic_module._kr_edge_source(hic)
            expected = dense_raw(hic)
            same = codes[:, None] == codes[None, :]
            if not intra:
                expected[same] = 0
            if not inter:
                expected[~same] = 0
            m = hic_module._sparse_contact_matrix(hic, 0, len(codes), weight_field, codes=codes,
                                                  intra_chromosomal=intra, inter_chromosomal=inter)
            np.testing.assert_array_equal(m.toarray(), expected)
        finally:
            hic.close()

    def test_masked_edges(self):
        hic = kr_hic(partition_strategy=7)
        try:
            hic.filter(DropRegion(30))
            codes, _, weight_field = hic_module._kr_edge_source(hic)
            m = hic_module._sparse_contact_matrix(hic, 0, len(codes), weight_field).toarray()
            assert m[30].sum() == 0 and m[:, 30].sum() == 0
            np.testing.assert_array_equal(m, dense_raw(hic))
        finally:
            hic.close()

    def test_diagonal_not_doubled(self, hic):
        _, _, weight_field = hic_module._kr_edge_source(hic)
        m = hic_module._sparse_contact_matrix(hic, 0, N, weight_field).toarray()
        np.testing.assert_array_equal(m, dense())

    def test_empty(self, hic):
        m = hic_module._sparse_contact_matrix(hic, 3, 3, 'weight')
        assert m.shape == (0, 0)
        hic.filter(DropRegion(0))
        m = hic_module._sparse_contact_matrix(hic, 0, 1, 'weight')
        assert m.shape == (1, 1) and m.nnz == 0

    def test_no_weight_column(self, hic):
        assert hic_module._sparse_contact_matrix(hic, 0, N, 'no_such_field') is None

    def test_not_readable_from_tables(self, hic, monkeypatch):
        assert hic_module._kr_edge_source(ListMatrix(regions=make_regions())) is None
        # chromosomes not in consecutive regions (Hic itself rejects these)
        region_arrays = hic_module._region_arrays

        def not_contiguous(regions_object):
            codes, names, _, starts, ends = region_arrays(regions_object)
            return codes, names, False, starts, ends
        monkeypatch.setattr(hic_module, '_region_arrays', not_contiguous)
        assert hic_module._kr_edge_source(hic) is None

    def test_dense_fallback(self, monkeypatch):
        sparse_hic, dense_hic = kr_hic(), kr_hic()
        try:
            calls = []
            matrix = dense_hic.matrix

            def counted(*args, **kwargs):
                calls.append(args)
                return matrix(*args, **kwargs)
            monkeypatch.setattr(dense_hic, 'matrix', counted)
            expected = dense_kr(dense_hic, monkeypatch, whole_matrix=False)
            assert len(calls) == 3
            np.testing.assert_allclose(kr_balancing(sparse_hic, whole_matrix=False), expected,
                                       rtol=1e-9, atol=0)
        finally:
            sparse_hic.close()
            dense_hic.close()


class TestSparseKR:
    @pytest.mark.parametrize("mode", sorted(KR_MODES))
    @pytest.mark.parametrize("partition_strategy", ['chromosome', 7])
    def test_same_as_dense(self, monkeypatch, mode, partition_strategy):
        sparse_hic = kr_hic(partition_strategy=partition_strategy)
        dense_hic = kr_hic(partition_strategy=partition_strategy)
        try:
            expected = dense_kr(dense_hic, monkeypatch, **KR_MODES[mode])
            bias = kr_balancing(sparse_hic, **KR_MODES[mode])
            np.testing.assert_array_equal(bias == 0, expected == 0)
            np.testing.assert_allclose(bias, expected, rtol=KR_RTOL.get(mode, 1e-9), atol=0)
            np.testing.assert_array_equal(np.fromiter(sparse_hic.region_data('bias'), float), bias)
        finally:
            sparse_hic.close()
            dense_hic.close()

    @pytest.mark.parametrize("mode", sorted(KR_MODES))
    def test_no_dense_matrix(self, monkeypatch, mode):
        hic = kr_hic()
        try:
            def no_matrix(*args, **kwargs):
                raise AssertionError("dense matrix requested")
            monkeypatch.setattr(hic, 'matrix', no_matrix)
            kr_balancing(hic, **KR_MODES[mode])
        finally:
            hic.close()

    def test_balanced(self):
        hic = kr_hic()
        try:
            bias = kr_balancing(hic, whole_matrix=False)
            for chromosome in ('chr1', 'chr2', 'chr3'):
                sums = row_sums(hic, (chromosome, chromosome))
                start, end = hic.chromosome_bins[chromosome]
                valid = bias[start:end] != 0
                np.testing.assert_allclose(sums[valid], 1, rtol=1e-5)
            assert bias[7] == bias[70] == 0
            # a row with only a diagonal contact is balanced on its own
            assert bias[20] == pytest.approx(1 / np.sqrt(3))
        finally:
            hic.close()

    def test_masked_edges(self, monkeypatch):
        sparse_hic, dense_hic = kr_hic(), kr_hic()
        try:
            for h in (sparse_hic, dense_hic):
                h.filter(DropRegion(30))
            expected = dense_kr(dense_hic, monkeypatch)
            bias = kr_balancing(sparse_hic)
            assert bias[30] == 0
            np.testing.assert_allclose(bias, expected, rtol=1e-9, atol=0)
        finally:
            sparse_hic.close()
            dense_hic.close()

    def test_chromosome_without_contacts(self, monkeypatch):
        from fanc.general import MaskFilter

        class DropChr3(MaskFilter):
            def valid(self, row):
                return row['sink'] < 105

        sparse_hic, dense_hic = kr_hic(), kr_hic()
        try:
            for h in (sparse_hic, dense_hic):
                h.filter(DropChr3())
            expected = dense_kr(dense_hic, monkeypatch, whole_matrix=False)
            bias = kr_balancing(sparse_hic, whole_matrix=False)
            np.testing.assert_array_equal(bias[105:], 0)
            np.testing.assert_allclose(bias, expected, rtol=1e-9, atol=0)
        finally:
            sparse_hic.close()
            dense_hic.close()

    def test_existing_tests_matrix(self, monkeypatch):
        sparse_hic, dense_hic = make_matrix(), make_matrix()
        try:
            for mode, kwargs in KR_MODES.items():
                np.testing.assert_allclose(kr_balancing(sparse_hic, **kwargs),
                                           dense_kr(dense_hic, monkeypatch, **kwargs),
                                           rtol=KR_RTOL.get(mode, 1e-9), atol=0)
        finally:
            sparse_hic.close()
            dense_hic.close()

    def test_file_round_trip(self, tmpdir):
        file_name = str(tmpdir.join('kr.hic'))
        hic = kr_hic(file_name=file_name, mode='w', partition_strategy=7)
        bias = kr_balancing(hic)
        hic.close()
        with Hic(file_name, mode='r') as hic:
            np.testing.assert_array_equal(np.fromiter(hic.region_data('bias'), float), bias)


class TestSparseKRHelpers:
    @staticmethod
    def matrices(seed=0, n=30):
        from scipy.sparse import csr_matrix
        rng = np.random.default_rng(seed)
        m = np.triu(rng.poisson(2., size=(n, n)).astype(float))
        m = m + np.triu(m, 1).T
        m[4, :] = m[:, 4] = 0
        m[9, :] = m[:, 9] = 0
        m[9, 9] = 1.
        return m, csr_matrix(m)

    @pytest.mark.parametrize("cutoff", [None, 0, 2, 40])
    def test_remove_sparse_rows(self, cutoff):
        m, s = self.matrices()
        expected, expected_ixs = hic_module.remove_sparse_rows(m, cutoff=cutoff)
        reduced, ixs = hic_module._remove_sparse_rows(s, cutoff=cutoff)
        np.testing.assert_array_equal(ixs, expected_ixs)
        np.testing.assert_array_equal(reduced.toarray(), expected)
        dense_reduced, dense_ixs = hic_module._remove_sparse_rows(m, cutoff=cutoff)
        np.testing.assert_array_equal(dense_reduced, expected)

    def test_remove_sparse_rows_coo(self):
        m, s = self.matrices()
        reduced, _ = hic_module._remove_sparse_rows(s.tocoo(), cutoff=0)
        np.testing.assert_array_equal(reduced.toarray(), hic_module.remove_sparse_rows(m, cutoff=0)[0])

    def test_get_bias_vector(self):
        m, s = self.matrices()
        m, _ = hic_module.remove_sparse_rows(m, cutoff=1)
        s, _ = hic_module._remove_sparse_rows(s, cutoff=1)
        expected = get_bias_vector(m)
        np.testing.assert_allclose(get_bias_vector(s), expected, rtol=1e-12)
        np.testing.assert_allclose(get_bias_vector(s.tocoo()), expected, rtol=1e-12)
        np.testing.assert_allclose(get_bias_vector(s, x0=np.ones(s.shape[0])), expected, rtol=1e-12)
        x = get_bias_vector(s, high_precision=True)
        np.testing.assert_allclose(x, expected, rtol=1e-8)
        np.testing.assert_allclose(s.multiply(x).multiply(x[:, None]).sum(axis=1), 1, rtol=1e-5)

    def test_get_bias_vector_errors(self):
        m, s = self.matrices()
        with pytest.raises(ValueError):
            get_bias_vector(s)  # row 4 is empty
        with pytest.raises(ValueError):
            get_bias_vector(hic_module._remove_sparse_rows(s, cutoff=1)[0], outer_limit=0)

    @pytest.mark.parametrize("restore_coverage", [False, True])
    def test_bias_vector_same_as_correct_matrix(self, restore_coverage):
        m, s = self.matrices()
        _, expected = correct_matrix(m, restore_coverage=restore_coverage)
        np.testing.assert_array_equal(hic_module._kr_bias_vector(m, restore_coverage=restore_coverage),
                                      expected)
        bias = hic_module._kr_bias_vector(s, restore_coverage=restore_coverage)
        assert bias[4] == 0
        np.testing.assert_allclose(bias, expected, rtol=1e-12)

    def test_removal_rounds(self, monkeypatch):
        m, s = self.matrices()
        original = hic_module.get_bias_vector
        results = {}
        for name, matrix in (('dense', m), ('sparse', s)):
            calls = []

            def failing(a, *args, **kwargs):
                calls.append(a.shape[0])
                if len(calls) < 3:
                    raise ValueError("no convergence")
                return original(a, *args, **kwargs)

            monkeypatch.setattr(hic_module, 'get_bias_vector', failing)
            results[name] = (hic_module._kr_bias_vector(matrix), calls)
        assert results['dense'][1] == results['sparse'][1]
        np.testing.assert_allclose(results['sparse'][0], results['dense'][0], rtol=1e-12)

    def test_gives_up(self, monkeypatch):
        _, s = self.matrices()

        def fail(*args, **kwargs):
            raise ValueError("does not converge")
        monkeypatch.setattr(hic_module, 'get_bias_vector', fail)
        with pytest.raises(RuntimeError):
            hic_module._kr_bias_vector(s, max_attempts=3)
