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
import queue
import threading

import msgpack
import tables

from fanc.hic import (Hic, LegacyHic, HicEdgeFilter, LowCoverageFilter, kr_balancing,
                      vanilla_coverage_norm, sqrt_vanilla_coverage_norm, correct_matrix,
                      get_bias_vector, _get_overlap_map, _edge_overlap_split_rao,
                      _bin_hic_partition_worker, _marginal_error)
from fanc.matrix import Edge
from test_matrix_core import (make_matrix, make_regions, make_list_matrix, dense, all_pairs,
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


class TestBinWorker:
    """_bin_hic_partition_worker run in this process (it normally runs in child processes)."""
    def _run(self, file_name, partitions, overlap_map):
        qin, qout = queue.Queue(), queue.Queue()
        for p in partitions:
            qin.put(p)
        qin.put(None)
        _bin_hic_partition_worker(file_name, qin, qout, msgpack.dumps(overlap_map),
                                  _edge_overlap_split_rao, threading.Lock())
        return [qout.get() for _ in partitions]

    def test_worker(self, fine_hic_file):
        with Hic(fine_hic_file, mode='r') as source:
            new = make_regions(spec=(('chr1', 4), ('chr2', 3), ('chr3', 2)), bin_size=1000)
            overlap_map = _get_overlap_map(source.regions(lazy=False), new)
            n = len(source.regions)
            raw_total = contact_count(source, norm=False)
        out = self._run(fine_hic_file, [([0, n], [0, n])], overlap_map)
        edges = msgpack.loads(out[0], use_list=False, strict_map_key=False)
        assert sum(edges.values()) == raw_total

    def test_worker_error(self, tmpdir):
        out = self._run(str(tmpdir.join('missing.hic')), [([0, 1], [0, 1])], {})
        assert isinstance(out[0], Exception)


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

    def test_small_partitions(self, fine_hic_file):
        with Hic(fine_hic_file, mode='r') as source:
            target = Hic()
            target.add_regions(make_regions(spec=(('chr1', 4), ('chr2', 3), ('chr3', 2)), bin_size=1000))
            target.load_from_hic(source, threads=2, _regions_soft_max=5)
            try:
                assert contact_count(target, norm=False) == contact_count(source, norm=False)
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
