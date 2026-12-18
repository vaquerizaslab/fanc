"""
Unit tests for fanc/matrix.py: edges, the container interfaces, the PyTables
implementations (RegionPairsTable, RegionMatrixTable) and RegionMatrix.

All tests use small synthetic matrices that are checked against a dense numpy
reference.
"""
import pickle
import warnings

import numpy as np
import pytest
import tables
from genomic_regions import GenomicRegion, RegionWrapper

from fanc.general import MaskFilter
from fanc.hic import Hic
from fanc.matrix import (Edge, LazyEdge, MutableLazyEdge, as_edge,
                         RegionPairsContainer, RegionMatrixContainer,
                         RegionPairsTable, RegionMatrixTable, RegionMatrix)

# chr1: bins 0-4, chr2: bins 5-7, chr3: bins 8-9
CHROMOSOMES = (('chr1', 5), ('chr2', 3), ('chr3', 2))
CHROMOSOME_BINS = {'chr1': (0, 5), 'chr2': (5, 8), 'chr3': (8, 10)}
N = 10


def make_regions(spec=CHROMOSOMES, bin_size=1000):
    regions = []
    for chromosome, n in spec:
        for i in range(n):
            regions.append(GenomicRegion(chromosome=chromosome, start=i * bin_size + 1,
                                         end=(i + 1) * bin_size, ix=len(regions)))
    return regions


def weight(i, j):
    return float(i + j + 1)


def all_pairs(n=N, skip=()):
    return [(i, j) for i in range(n) for j in range(i, n) if i not in skip and j not in skip]


def dense(n=N, w=weight, skip=()):
    m = np.zeros((n, n))
    for i, j in all_pairs(n, skip):
        m[i, j] = m[j, i] = w(i, j)
    return m


def make_matrix(cls=Hic, spec=CHROMOSOMES, w=weight, skip=(), **kwargs):
    matrix = cls(**kwargs)
    regions = make_regions(spec)
    matrix.add_regions(regions)
    matrix.add_edges([Edge(i, j, weight=w(i, j)) for i, j in all_pairs(len(regions), skip)])
    return matrix


def make_pairs(**kwargs):
    kwargs.setdefault('additional_edge_fields', {'weight': tables.Int32Col(pos=0),
                                                 'foo': tables.Int32Col(pos=1)})
    pairs = RegionPairsTable(**kwargs)
    pairs.add_regions(make_regions())
    pairs.add_edges([Edge(i, j, weight=int(weight(i, j)), foo=i * 100 + j) for i, j in all_pairs()])
    return pairs


def edge_tuples(edges, attribute='weight'):
    return sorted((e.source, e.sink, getattr(e, attribute)) for e in edges)


def stored_rows(matrix):
    return sorted((int(r['source']), int(r['sink'])) for _, t in matrix._iter_edge_tables()
                  for r in t.iterrows())


def brute_force_expected(m, valid=None):
    """Per-chromosome, genome-wide and inter-chromosomal expected values of a dense matrix."""
    valid = np.ones(m.shape[0], dtype=bool) if valid is None else np.asarray(valid)
    per_chromosome, sums, counts = {}, np.zeros(N), np.zeros(N)
    for chromosome, (start, end) in CHROMOSOME_BINS.items():
        n = end - start
        ex = np.zeros(n)
        for d in range(n):
            pairs = [(i, i + d) for i in range(start, end - d) if valid[i] and valid[i + d]]
            s = sum(m[i, j] for i, j in pairs)
            sums[d] += s
            counts[d] += len(pairs)
            ex[d] = s / len(pairs) if pairs else 0
        per_chromosome[chromosome] = ex
    max_d = max(e - s for s, e in CHROMOSOME_BINS.values())
    genome = np.array([sums[d] / counts[d] if counts[d] else 0 for d in range(max_d)])

    inter_sum, inter_count = 0., 0
    for c1, (s1, e1) in CHROMOSOME_BINS.items():
        for c2, (s2, e2) in CHROMOSOME_BINS.items():
            if s2 <= s1:
                continue
            for i in range(s1, e1):
                for j in range(s2, e2):
                    inter_sum += m[i, j]
                    inter_count += int(valid[i] and valid[j])
    return genome, per_chromosome, inter_sum / inter_count


class DropRegion(MaskFilter):
    """Masks all edges touching one region."""
    def __init__(self, ix, mask=None):
        super(DropRegion, self).__init__(mask=mask)
        self.ix = ix

    def valid(self, row):
        return row['source'] != self.ix and row['sink'] != self.ix


class DropDiagonal(MaskFilter):
    def valid(self, row):
        return row['source'] != row['sink']


class ListMatrix(RegionMatrixContainer, RegionWrapper):
    """
    Minimal in-memory RegionMatrixContainer that relies on the default
    (non-PyTables) implementations in the base classes.
    """
    def __init__(self, regions=(), mode=None):
        RegionMatrixContainer.__init__(self)
        RegionWrapper.__init__(self, [])
        self._edge_list = []
        for region in regions:
            self.add_region(region)

    def _add_region(self, region, *args, **kwargs):
        region.ix = len(self._regions)
        RegionWrapper._add_region(self, region)

    def add_regions(self, regions, *args, **kwargs):
        for region in regions:
            self.add_region(region)

    def _add_edge(self, edge, *args, **kwargs):
        self._edge_list.append((edge.source, edge.sink, edge.weight))

    def _edges_subset(self, key=None, row_regions=None, col_regions=None, *args, **kwargs):
        rows = {r.ix for r in row_regions}
        cols = {r.ix for r in col_regions}
        for source, sink, w in self._edge_list:
            if (source in rows and sink in cols) or (source in cols and sink in rows):
                yield Edge(self.regions[source], self.regions[sink], weight=w)


def make_list_matrix(w=weight, skip=()):
    lm = ListMatrix(make_regions())
    for i, j in all_pairs(skip=skip):
        lm.add_edge(Edge(i, j, weight=w(i, j)))
    return lm


@pytest.fixture
def hic():
    matrix = make_matrix()
    yield matrix
    matrix.close()


@pytest.fixture
def pairs():
    p = make_pairs()
    yield p
    p.close()


# --------------------------------------------------------------------------
# Edge, LazyEdge, MutableLazyEdge, as_edge
# --------------------------------------------------------------------------

class TestEdge:
    def test_indices_and_weight(self):
        edge = Edge(1, 3, weight=4., foo='bar')
        assert (edge.source, edge.sink, edge.weight, edge.foo) == (1, 3, 4., 'bar')
        assert edge['weight'] == 4. and edge['foo'] == 'bar'
        with pytest.raises(KeyError):
            edge['qux']
        with pytest.raises(AttributeError):
            edge.qux

    def test_bias_and_expected(self):
        edge = Edge(1, 3, weight=4.)
        edge.bias = 0.5
        assert edge.weight == 2.
        edge.expected = 4.
        assert edge.weight == 0.5
        edge.weight = 8.
        assert edge.weight == 1.

    def test_custom_weight_field(self):
        edge = Edge(0, 1, _weight_field='count', count=3., weight=7.)
        edge.bias = 2.
        assert edge.count == 6.
        assert edge.weight == 7.  # plain attribute, not scaled

    def test_nodes(self):
        r1, r2 = GenomicRegion('chr1', 1, 10, ix=4), GenomicRegion('chr1', 11, 20, ix=5)
        edge = Edge(r1, r2, weight=1)
        assert (edge.source, edge.sink) == (4, 5)
        assert edge.source_node is r1 and edge.source_region is r1
        assert edge.sink_node is r2 and edge.sink_region is r2

        edge = Edge(4, 5)
        with pytest.raises(ValueError):
            edge.source_node
        with pytest.raises(ValueError):
            edge.sink_region
        edge.source_node = r1
        edge.sink_node = r2
        assert edge.source_node is r1 and edge.sink_node is r2

    def test_repr(self):
        text = repr(Edge(1, 3, weight=4., foo='bar'))
        assert text.startswith('1--3')
        assert 'foo: bar' in text and 'bias: 1.0' in text

    def test_weightless_edge(self):
        edge = Edge(0, 1)
        try:
            w = edge.weight
        except AttributeError:
            return
        assert w is None or w == 1


class TestLazyEdge:
    def test_lazy_edge(self, hic):
        row = {'source': 1, 'sink': 3, 'weight': 4., 'foo': 'bar'}
        edge = LazyEdge(row, hic._regions)
        assert (edge.source, edge.sink, edge.weight, edge.foo) == (1, 3, 4., 'bar')
        edge.bias = 0.5
        edge.expected = 2.
        assert edge.weight == 1.
        with pytest.raises(AttributeError):
            edge.qux
        assert edge.source_node.ix == 1 and edge.source_region.start == 1001
        assert edge.sink_node.ix == 3 and edge.sink_region.end == 4000
        assert 'LazyEdge' in repr(edge)

    def test_lazy_edge_custom_weight_field(self):
        edge = LazyEdge({'source': 0, 'sink': 1, 'count': 3.}, _weight_field='count')
        edge.bias = 2.
        assert edge.weight == 6.

    def test_lazy_edge_without_regions(self):
        edge = LazyEdge({'source': 0, 'sink': 1, 'weight': 1.})
        with pytest.raises(RuntimeError):
            edge.source_node
        with pytest.raises(RuntimeError):
            edge.sink_node

    def test_mutable_lazy_edge(self):
        class Row(dict):
            """dict that, like a PyTables row, rejects unknown fields"""
            updated = 0

            def __setitem__(self, key, value):
                if key not in self:
                    raise KeyError(key)
                dict.__setitem__(self, key, value)

            def update(self, *args, **kwargs):
                if not args and not kwargs:
                    Row.updated += 1
                else:
                    dict.update(self, *args, **kwargs)

        row = Row(source=0, sink=1, weight=1.)
        edge = MutableLazyEdge(row)
        edge.weight = 5.
        assert row['weight'] == 5.
        edge.bias = 2.            # not a row field: stays an attribute
        assert 'bias' not in row and edge.weight == 10.
        edge._private = 1
        assert 'private' not in row and '_private' not in row
        edge.update()
        assert Row.updated == 1


class TestAsEdge:
    def test_edge_passthrough(self):
        edge = Edge(0, 1, weight=2)
        assert as_edge(edge) is edge

    def test_dict(self):
        edge = as_edge({'source': 0, 'sink': 1, 'weight': 2., 'foo': 3})
        assert (edge.source, edge.sink, edge.weight, edge.foo) == (0, 1, 2., 3)

    def test_list_and_tuple(self):
        assert edge_tuples([as_edge([0, 1, 5.])]) == [(0, 1, 5.)]
        assert edge_tuples([as_edge((0, 1))]) == [(0, 1, 1)]

    def test_region_tuple(self):
        r1, r2 = GenomicRegion('chr1', 1, 10, ix=2), GenomicRegion('chr1', 11, 20, ix=3)
        assert edge_tuples([as_edge((r1, r2, 4.))]) == [(2, 3, 4.)]

    def test_region_tuple_default_weight(self):
        r1, r2 = GenomicRegion('chr1', 1, 10, ix=2), GenomicRegion('chr1', 11, 20, ix=3)
        assert as_edge((r1, r2)).weight == as_edge((2, 3)).weight

    def test_edge_like_objects(self):
        class WithWeight:
            source, sink, weight = 0, 1, 3.

        class WithoutWeight:
            source, sink = 0, 1

        assert edge_tuples([as_edge(WithWeight())]) == [(0, 1, 3.)]
        edge = as_edge(WithoutWeight())
        assert (edge.source, edge.sink) == (0, 1)

    def test_invalid(self):
        with pytest.raises(ValueError):
            as_edge(5)
        with pytest.raises(ValueError):
            as_edge([0])


# --------------------------------------------------------------------------
# Abstract containers and their default implementations
# --------------------------------------------------------------------------

class TestRegionPairsContainerInterface:
    def test_abstract_methods(self):
        container = RegionPairsContainer()
        with pytest.raises(NotImplementedError):
            container._add_edge(Edge(0, 1))
        with pytest.raises(NotImplementedError):
            container._edges_iter()
        with pytest.raises(NotImplementedError):
            container._edges_subset()
        with pytest.raises(NotImplementedError):
            container._edges_getitem(0)
        with pytest.raises(NotImplementedError):
            container[0]

    def test_key_to_regions_invalid_tuple(self, hic):
        with pytest.raises(ValueError):
            hic._key_to_regions(('chr1', 'chr2', 'chr3'))

    def test_default_edges_length_and_iter(self):
        lm = make_list_matrix()
        assert len(lm) == len(lm.edges) == len(all_pairs())
        assert edge_tuples(iter(lm)) == [(i, j, weight(i, j)) for i, j in all_pairs()]
        assert edge_tuples(lm.edges_dict()) == edge_tuples(lm.edges())
        assert edge_tuples(lm.edge_subset(('chr2', 'chr2'))) == \
            [(i, j, weight(i, j)) for i, j in all_pairs() if 5 <= i <= j < 8]

    def test_default_add_edge_variants(self):
        lm = ListMatrix(make_regions())
        lm.add_contact(Edge(0, 1, weight=2.))
        lm.add_edge([0, 2, 3.])
        lm.add_edge({'source': 0, 'sink': 3, 'weight': 4.})
        lm.add_edge_simple(0, 4, 5.)

        class EdgeLike:
            source, sink, weight = 1, 1, 6.
        lm.add_edge(EdgeLike())
        lm.add_contacts([Edge(1, 2, weight=7.)])
        lm.add_edge_from_edge(Edge(1, 3, weight=8.))
        assert lm._edge_list == [(0, 1, 2.), (0, 2, 3.), (0, 3, 4.), (0, 4, 5.),
                                 (1, 1, 6.), (1, 2, 7.), (1, 3, 8.)]

    def test_default_add_edge_node_check(self):
        lm = ListMatrix(make_regions())
        with pytest.raises(ValueError):
            lm.add_edge(Edge(0, 99, weight=1.))
        lm.add_edge(Edge(0, 99, weight=1.), check_nodes_exist=False)

    def test_add_edge_out_of_range_not_stored(self, hic):
        with pytest.raises(ValueError):
            hic.add_edge(Edge(0, 99, weight=5.))
        hic.flush()
        assert (0, 99) not in stored_rows(hic)

    def test_regions_identical(self, hic):
        other = make_matrix()
        shifted = ListMatrix(make_regions(bin_size=2000))
        try:
            assert RegionPairsContainer.regions_identical([hic, other])
            assert not RegionPairsContainer.regions_identical([hic, shifted])
        finally:
            other.close()

    def test_regions_identical_length(self, hic):
        longer = ListMatrix(make_regions(spec=CHROMOSOMES + (('chr4', 2),)))
        assert not RegionPairsContainer.regions_identical([hic, longer])

    def test_default_merge(self):
        merged = RegionMatrixContainer.merge.__func__(ListMatrix, [make_list_matrix(), make_list_matrix()])
        assert len(merged.regions) == N
        assert len(merged._edge_list) == 2 * len(all_pairs())

    def test_default_merge_different_regions(self):
        a = make_list_matrix()
        b = ListMatrix(make_regions(bin_size=2000))
        with pytest.raises(ValueError):
            RegionPairsContainer.merge.__func__(ListMatrix, [a, b])

    def test_mappable(self, hic):
        assert hic.mappable().tolist() == [True] * N
        hic.region_data('valid', [i != 2 for i in range(N)])
        assert hic.mappable().tolist() == [i != 2 for i in range(N)]
        assert hic.mappable('chr1').tolist() == [True, True, False, True, True]

    def test_edge_data(self, hic):
        assert sorted(hic.edge_data('weight', norm=False)) == sorted(weight(i, j) for i, j in all_pairs())
        assert sorted(hic.edge_data('source', ('chr3', 'chr3'))) == [8, 8, 9]

    def test_regions_and_edges(self, hic):
        rows, cols, edges = hic.regions_and_edges(('chr2', 'chr3'))
        assert [r.ix for r in rows] == [5, 6, 7] and [r.ix for r in cols] == [8, 9]
        assert len(list(edges)) == 6

        rows, cols, _ = hic.regions_and_edges((5, 'chr3'))
        assert [r.ix for r in rows] == [5]


class TestEdgeIteration:
    """RegionPairsContainer.edges on the PyTables and the default implementation."""

    @pytest.fixture(params=['hic', 'list'])
    def container(self, request):
        if request.param == 'hic':
            m = make_matrix()
            yield m
            m.close()
        else:
            yield make_list_matrix()

    @pytest.mark.parametrize("key, expected", [
        (None, all_pairs()),
        ('chr2', [(i, j) for i, j in all_pairs() if 5 <= i < 8 or 5 <= j < 8]),
        (('chr2', 'chr2'), [(i, j) for i, j in all_pairs() if 5 <= i <= j < 8]),
        (('chr1', 'chr3'), [(i, j) for i in range(5) for j in range(8, 10)]),
        (('chr3', 'chr1'), [(i, j) for i in range(5) for j in range(8, 10)]),
        (('chr1:1001-3000', 'chr1:2001-5000'),
         sorted({tuple(sorted((i, j))) for i in range(1, 3) for j in range(2, 5)})),
        ((slice(0, 2), slice(1, 3)), sorted({tuple(sorted((i, j))) for i in range(0, 2) for j in range(1, 3)})),
        ((3, 7), [(3, 7)]),
        (GenomicRegion('chr3', 1, 2000), [(i, j) for i, j in all_pairs() if j >= 8]),
    ])
    def test_keys(self, container, key, expected):
        edges = list(container.edges(key, norm=False))
        assert sorted((e.source, e.sink) for e in edges) == sorted(expected)
        assert all(e.weight == weight(e.source, e.sink) for e in edges)

    def test_intra_inter_flags(self, container):
        intra = list(container.edges(inter_chromosomal=False))
        inter = list(container.edges(intra_chromosomal=False))
        assert len(intra) == 15 + 6 + 3
        assert len(inter) == 5 * 3 + 5 * 2 + 3 * 2
        assert all(e.source_node.chromosome == e.sink_node.chromosome for e in intra)

    def test_lazy_and_eager_agree(self, hic):
        lazy = [(e.source, e.sink, e.weight) for e in hic.edges(lazy=True)]
        eager = [(e.source, e.sink, e.weight) for e in hic.edges(lazy=False)]
        assert lazy == eager

    def test_bias(self, hic):
        bias = np.linspace(0.5, 1.5, N)
        hic.bias_vector(bias)
        for edge in hic.edges():
            assert np.isclose(edge.weight, weight(edge.source, edge.sink) * bias[edge.source] * bias[edge.sink])
        for edge in hic.edges(norm=False):
            assert edge.weight == weight(edge.source, edge.sink)

    def test_check_valid(self, hic):
        hic.region_data('valid', [i != 2 for i in range(N)])
        assert all(2 not in (e.source, e.sink) for e in hic.edges())
        assert sum(1 for e in hic.edges(check_valid=False) if 2 in (e.source, e.sink)) == N

    def test_oe(self, hic):
        genome, per_chromosome, inter = brute_force_expected(dense())
        for edge in hic.edges(oe=True, norm=False):
            s, t = edge.source, edge.sink
            if edge.source_node.chromosome == edge.sink_node.chromosome:
                ex = per_chromosome[edge.source_node.chromosome][t - s]
            else:
                ex = inter
            assert np.isclose(edge.weight, weight(s, t) / ex)
        for edge in hic.edges(('chr1', 'chr1'), oe=True, oe_per_chromosome=False, norm=False):
            assert np.isclose(edge.weight, weight(edge.source, edge.sink) / genome[edge.sink - edge.source])

    def test_oe_unsupported(self):
        container = RegionPairsTable()
        with pytest.raises(ValueError):
            list(container.edges(oe=True))
        container.close()

        lm = make_list_matrix()
        lm.expected_values = lambda norm=True: (None, {}, 1.)
        with pytest.raises(ValueError):
            list(lm.edges(oe=True, oe_per_chromosome=False))

    def test_getitem(self, hic):
        edge = hic.edges[(3, 7)]
        assert (edge.source, edge.sink, edge.weight) == (3, 7, weight(3, 7))
        assert len(hic.edges[('chr3', 'chr3')]) == 3
        assert hic[(3, 7)] == weight(3, 7)

    def test_getitem_int(self, hic):
        # bracket access uses region keys: edges[i] is the first edge of region i
        edge = hic.edges[np.int64(5)]
        assert 5 in (edge.source, edge.sink)
        assert (hic.edges[np.int64(3), 7].source, hic.edges[3, np.int64(7)].sink) == (3, 7)

    def test_asymmetric_multi_chromosome_lists(self, hic):
        regions = list(hic.regions)
        rows = regions[0:2] + regions[5:6]
        cols = regions[2:3] + regions[6:8]
        got = {(e.source, e.sink) for e in hic.edges((rows, cols))}
        assert (2, 5) in got


# --------------------------------------------------------------------------
# RegionMatrixContainer: matrix, expected values, marginals, ...
# --------------------------------------------------------------------------

class TestMatrix:
    @pytest.fixture(params=['hic', 'list'])
    def container(self, request):
        if request.param == 'hic':
            m = make_matrix()
            yield m
            m.close()
        else:
            yield make_list_matrix()

    @pytest.mark.parametrize("key, rows, cols", [
        (None, slice(0, 10), slice(0, 10)),
        (('chr1', 'chr2'), slice(0, 5), slice(5, 8)),
        (('chr2', 'chr1'), slice(5, 8), slice(0, 5)),
        ('chr3', slice(8, 10), slice(0, 10)),
        ((slice(2, 6), slice(4, 9)), slice(2, 6), slice(4, 9)),
        (('chr1:2001-4000', 'chr2'), slice(2, 4), slice(5, 8)),
    ])
    def test_matrix(self, container, key, rows, cols):
        m = container.matrix(key, norm=False)
        assert isinstance(m, RegionMatrix)
        np.testing.assert_array_equal(np.asarray(m), dense()[rows, cols])
        assert [r.ix for r in m.row_regions] == list(range(N))[rows]
        assert [r.ix for r in m.col_regions] == list(range(N))[cols]
        np.testing.assert_array_equal(np.asarray(container[key]), np.asarray(container.matrix(key)))

    def test_matrix_int_keys(self, hic):
        assert hic.matrix((3, 7)) == weight(3, 7)
        np.testing.assert_array_equal(np.asarray(hic.matrix((3, slice(None)))), dense()[3])
        np.testing.assert_array_equal(np.asarray(hic.matrix((slice(None), 3))), dense()[:, 3])

    def test_matrix_int_key_with_invalid_region(self, hic):
        hic.region_data('valid', [i != 1 for i in range(N)])
        m = hic.matrix((0, slice(None)))
        assert np.ma.is_masked(m[1])

    def test_matrix_default_value_and_mask(self):
        hic = make_matrix(skip=(1,))
        try:
            m = hic.matrix(norm=False)
            assert m.mask[1].all() and m.mask[:, 1].all() and not m.mask[0, 0]
            m = hic.matrix(norm=False, mask=False, default_value=-1)
            assert np.asarray(m)[1, 1] == -1 and not np.ma.is_masked(m[1, 1])
        finally:
            hic.close()

    def test_score_field(self, pairs):
        # RegionMatrixTable with an extra field
        rmt = RegionMatrixTable(additional_edge_fields={'foo': tables.Int32Col(pos=1)})
        rmt.add_regions(make_regions())
        rmt.add_edges([Edge(i, j, weight=weight(i, j), foo=i * 100 + j) for i, j in all_pairs()])
        try:
            m = np.asarray(rmt.matrix(score_field='foo', mask=False))
            assert m[2, 5] == m[5, 2] == 205
        finally:
            rmt.close()

    def test_log(self, hic):
        m = hic.matrix(('chr1', 'chr1'), norm=False, log=True)
        np.testing.assert_allclose(np.asarray(m), np.log2(dense()[:5, :5]))
        m = hic.matrix(('chr1', 'chr1'), norm=False, log=True, log_base=10)
        np.testing.assert_allclose(np.asarray(m), np.log10(dense()[:5, :5]))

    def test_oe_matrix(self, hic):
        _, per_chromosome, inter = brute_force_expected(dense())
        m = np.asarray(hic.matrix(('chr1', 'chr2'), oe=True, norm=False))
        np.testing.assert_allclose(m, dense()[:5, 5:8] / inter)
        m = np.asarray(hic.matrix(('chr2', 'chr2'), oe=True, norm=False))
        ex = per_chromosome['chr2']
        np.testing.assert_allclose(m, [[dense()[i, j] / ex[abs(i - j)] for j in range(5, 8)] for i in range(5, 8)])

    def test_log_oe_zero(self):
        # Regression COMP-13: a pixel without contacts has log O/E -inf (masked),
        # not log2(1) = 0
        hic = make_matrix(w=lambda i, j: 0. if (i, j) == (0, 1) else weight(i, j))
        try:
            m = hic.matrix(('chr1', 'chr1'), oe=True, log=True, norm=False)
            assert m.mask[0, 1] and m.mask[1, 0]
            assert np.isneginf(m.data[0, 1])
            assert not m.mask[0, 2] and np.isfinite(m[0, 2])
            m = hic.matrix(('chr1', 'chr1'), oe=True, log=True, norm=False, mask=False)
            assert np.isneginf(np.asarray(m)[0, 1]) and not np.ma.is_masked(m[0, 1])
        finally:
            hic.close()

    def test_oe_zero(self):
        # Regression COMP-13: a pixel without contacts has O/E 0 (observed 0),
        # so the mean O/E at each distance is 1
        hic = make_matrix(w=lambda i, j: 0. if (i, j) == (0, 1) else weight(i, j))
        try:
            m = hic.matrix(('chr1', 'chr1'), oe=True, norm=False)
            assert m[0, 1] == 0 and m[1, 0] == 0
            data = np.asarray(m)
            for d in range(5):
                assert np.isclose(np.mean(np.diagonal(data, d)), 1.0)
        finally:
            hic.close()

    def test_oe_explicit_default_value(self):
        # pixel (0, 1) has no edge at all
        hic = Hic()
        hic.add_regions(make_regions())
        hic.add_edges([Edge(i, j, weight=weight(i, j)) for i, j in all_pairs() if (i, j) != (0, 1)])
        try:
            assert hic.matrix(('chr1', 'chr1'), oe=True, norm=False)[0, 1] == 0
            assert hic.matrix(('chr1', 'chr1'), oe=True, log=True, norm=False).mask[0, 1]
            m = hic.matrix(('chr1', 'chr1'), oe=True, norm=False, default_value=1.0)
            assert m[0, 1] == 1.0
            m = hic.matrix(('chr1', 'chr1'), oe=True, log=True, norm=False, default_value=1.0)
            assert m[0, 1] == 0.0 and not np.ma.is_masked(m[0, 1])
        finally:
            hic.close()

    def test_non_contiguous_region_list(self, hic):
        rows = [hic.regions[0], hic.regions[2]]
        m = np.asarray(hic.matrix((rows, rows), norm=False, mask=False))
        np.testing.assert_array_equal(m, dense()[np.ix_([0, 2], [0, 2])])

    def test_empty_selection(self, hic):
        rows, cols, entries = hic.regions_and_matrix_entries(('chr1:100000-200000', 'chr1'))
        assert list(rows) == [] and entries == []


class TestExpectedValues:
    @pytest.mark.parametrize("cls", [Hic, ListMatrix])
    def test_expected_values(self, cls):
        matrix = make_matrix() if cls is Hic else make_list_matrix()
        genome, per_chromosome, inter = brute_force_expected(dense())
        intra, intra_chromosome, inter_ex = matrix.expected_values(norm=False)
        np.testing.assert_allclose(intra, genome)
        for chromosome, values in per_chromosome.items():
            np.testing.assert_allclose(intra_chromosome[chromosome], values)
        assert np.isclose(inter_ex, inter)

        _, _, _, marginals, valid = matrix.expected_values_and_marginals(norm=False)
        np.testing.assert_allclose(marginals, dense().sum(axis=0))
        assert list(valid) == [True] * N
        if cls is Hic:
            matrix.close()

    def test_expected_values_unmappable(self):
        hic = make_matrix(skip=(1, 6))
        try:
            valid = [i not in (1, 6) for i in range(N)]
            genome, per_chromosome, inter = brute_force_expected(dense(skip=(1, 6)), valid)
            intra, intra_chromosome, inter_ex = hic.expected_values(norm=False, force=True)
            np.testing.assert_allclose(intra, genome)
            np.testing.assert_allclose(intra_chromosome['chr2'], per_chromosome['chr2'])
            assert np.isclose(inter_ex, inter)
            assert list(hic.region_data('valid')) == valid
        finally:
            hic.close()

    def test_possible_contacts(self, hic):
        hic.region_data('valid', [True, False, True, True, True, True, True, False, True, True])
        intra, per_chromosome, inter = hic.possible_contacts()
        assert list(intra) == [8, 4, 2, 1, 1]
        assert list(per_chromosome['chr1']) == [4, 2, 2, 1, 1]
        assert list(per_chromosome['chr2']) == [2, 1, 0]
        assert inter == 4 * 2 + 4 * 2 + 2 * 2

    def test_default_score_field_missing(self):
        lm = make_list_matrix()
        lm._default_score_field = 'missing'
        lm._default_value = 2.
        intra, _, inter = lm.expected_values()
        assert np.allclose(intra, 2.) and inter == 2.

    def test_selected_chromosome_list_matrix(self):
        lm = make_list_matrix()
        _, per_chromosome, _ = brute_force_expected(dense())
        ex, marginals, valid = lm.expected_values_and_marginals(selected_chromosome='chr2', norm=False)
        np.testing.assert_allclose(ex, per_chromosome['chr2'])

    def test_selected_chromosome_cached(self, hic):
        _, per_chromosome, _ = brute_force_expected(dense())
        hic.expected_values(norm=False)
        np.testing.assert_allclose(hic.expected_values(selected_chromosome='chr1', norm=False),
                                   per_chromosome['chr1'])

    def test_selected_chromosome_computed(self, hic):
        _, per_chromosome, _ = brute_force_expected(dense())
        np.testing.assert_allclose(hic.expected_values(selected_chromosome='chr1', norm=False, force=True),
                                   per_chromosome['chr1'])

    def test_cache(self, hic):
        group = hic._expected_value_group
        hic.expected_values(norm=False)
        assert {n._v_name for n in hic.file.walk_nodes(group) if isinstance(n, tables.Group)} >= \
            {'uncorrected', 'corrected'}
        cached = hic.expected_values_and_marginals(norm=False)
        assert set(cached[1].keys()) == {'chr1', 'chr2', 'chr3'}
        assert list(cached[4]) == [True] * N
        hic.set_biases(np.ones(N) * 2)
        assert {n._v_name for n in hic.file.walk_nodes(group) if isinstance(n, tables.Group)} == \
            {'expected_values', 'corrected'}
        intra, _, _ = hic.expected_values(norm=True)
        np.testing.assert_allclose(intra, brute_force_expected(dense() * 4)[0])

    def test_cache_invalidated_by_new_edges(self, hic):
        hic.expected_values(norm=False)
        hic.add_edges([Edge(0, 0, weight=100.)])
        intra, _, _ = hic.expected_values(norm=False)
        m = dense()
        m[0, 0] += 100
        np.testing.assert_allclose(intra, brute_force_expected(m)[0])

    def test_uncorrected_cache_after_filter(self, hic):
        hic.expected_values(norm=False)
        hic.filter(DropDiagonal())
        intra, _, _ = hic.expected_values(norm=False)
        assert intra[0] == 0

    def test_corrected_cache_after_filter(self, hic):
        hic.filter(DropRegion(0))
        cached = hic.expected_values(norm=True)[1]['chr1']
        forced = hic.expected_values(norm=True, force=True)[1]['chr1']
        np.testing.assert_allclose(cached, forced)

    def test_raw_expected_values_keep_mappability(self, hic):
        # e.g. a region removed by matrix balancing: zero bias, but raw contacts
        biases = np.ones(N)
        biases[2] = 0
        hic.bias_vector(biases)
        assert not list(hic.region_data('valid'))[2]
        hic.expected_values(norm=False, force=True)
        assert not list(hic.region_data('valid'))[2]
        assert np.ma.is_masked(hic.matrix(norm=False)[2, 3])

    def test_read_only_without_cache(self, tmpdir):
        file_name = str(tmpdir.join('ro.hic'))
        hic = make_matrix(file_name=file_name, mode='w')
        hic._remove_expected_values()
        hic.close()

        with Hic(file_name, mode='r') as hic:
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter('always')
                intra, _, _ = hic.expected_values(norm=False)
            assert any('read-only' in str(x.message) for x in w)
            np.testing.assert_allclose(intra, brute_force_expected(dense())[0])

    def test_reopen_without_expected_group(self, tmpdir):
        file_name = str(tmpdir.join('noex.hic'))
        hic = make_matrix(file_name=file_name, mode='w')
        hic.file.remove_node('/', 'expected_values', recursive=True)
        hic.close()

        with Hic(file_name, mode='r') as hic:
            assert hic._expected_value_group is None
            intra, _, _ = hic.expected_values(norm=False)
            np.testing.assert_allclose(intra, brute_force_expected(dense())[0])
        with Hic(file_name, mode='a') as hic:
            assert hic._expected_value_group is not None


class TestMarginals:
    def test_marginals(self, hic):
        m = hic.marginals(norm=False)
        np.testing.assert_allclose(m, dense().sum(axis=1))
        m = hic.marginals(key=('chr2', 'chr2'), norm=False)
        np.testing.assert_allclose(m, dense()[5:8, 5:8].sum(axis=1))

    def test_marginals_masked(self):
        hic = make_matrix(skip=(1,))
        try:
            m = hic.marginals(norm=False)
            assert np.ma.is_masked(m[1]) and not np.ma.is_masked(m[0])
            m = hic.marginals(norm=False, masked=False)
            assert m[1] == 0
        finally:
            hic.close()

    def test_marginals_positional_key(self, hic):
        m = hic.marginals(('chr2', 'chr2'), masked=False, norm=False)
        np.testing.assert_allclose(m, dense()[5:8, 5:8].sum(axis=1))

    def test_marginals_asymmetric_key(self, hic):
        m = hic.marginals(key='chr2', norm=False, masked=False)
        np.testing.assert_allclose(m, dense()[5:8].sum(axis=1))


class TestMatrixUtilities:
    def test_scaling_factor(self, hic):
        other = make_matrix(w=lambda i, j: 2 * weight(i, j))
        try:
            assert np.isclose(hic.scaling_factor(other), 0.5)
            assert np.isclose(other.scaling_factor(hic, weight_column='weight'), 2.)
        finally:
            other.close()

    def test_deepcopy(self, hic):
        hic.bias_vector(np.linspace(0.5, 1.5, N))
        copy = hic.deepcopy()
        try:
            assert type(copy) is Hic
            np.testing.assert_allclose(np.asarray(copy.matrix()), np.asarray(hic.matrix()))
            np.testing.assert_allclose(copy.bias_vector(), hic.bias_vector())
        finally:
            copy.close()

    def test_deepcopy_intra_only_and_target_class(self, hic):
        copy = hic.deepcopy(target_class=RegionMatrixTable, inter_chromosomal=False)
        try:
            assert type(copy) is RegionMatrixTable
            assert len(list(copy.edges(intra_chromosomal=False))) == 0
            assert len(copy.edges) == 15 + 6 + 3
        finally:
            copy.close()

    def test_deepcopy_old_bias_vector(self, hic, monkeypatch):
        original = Hic.bias_vector

        def broken(self, vector=None):
            if vector is not None:  # e.g. a vector of the wrong length from an old file
                raise IndexError
            return original(self)
        monkeypatch.setattr(Hic, 'bias_vector', broken)
        with pytest.warns(UserWarning, match='matrix balancing'):
            copy = hic.deepcopy()
        copy.close()


# --------------------------------------------------------------------------
# RegionPairsTable / RegionMatrixTable storage
# --------------------------------------------------------------------------

class TestStorage:
    def test_field_names(self, pairs):
        assert pairs.field_names == ['source', 'sink', 'weight', 'foo']

    def test_is_description_fields(self):
        class Fields(tables.IsDescription):
            foo = tables.Int32Col(pos=0)
            bar = tables.Float32Col()

        p = RegionPairsTable(additional_edge_fields=Fields)
        try:
            assert p.field_names[:3] == ['source', 'sink', 'foo'] and 'bar' in p.field_names
        finally:
            p.close()

    @pytest.mark.parametrize("strategy, breaks", [
        ('chromosome', [5, 8]),
        (3, [3, 6, 9]),
        ([2, 7], [2, 7]),
        ('auto', []),
    ])
    def test_partitions(self, strategy, breaks):
        hic = make_matrix(partition_strategy=strategy)
        try:
            assert list(hic._partition_breaks) == breaks
            np.testing.assert_array_equal(np.asarray(hic.matrix(norm=False)), dense())
            for key in (('chr1', 'chr2'), ('chr2', 'chr2'), ('chr1:2001-4000', 'chr1:3001-5000')):
                rows, cols = (list(r) for r in hic._key_to_regions(key))
                want = dense()[rows[0].ix:rows[-1].ix + 1, cols[0].ix:cols[-1].ix + 1]
                np.testing.assert_array_equal(np.asarray(hic.matrix(key, norm=False)), want)
        finally:
            hic.close()

    def test_invalid_partition_strategy(self):
        with pytest.raises(ValueError):
            make_matrix(partition_strategy='foo')

    def test_partition_helpers(self):
        hic = make_matrix(partition_strategy=3)
        try:
            assert hic._get_edge_table_tuple(7, 1) == (0, 2)
            assert hic._partition_region_range(0) == (0, 3)
            assert hic._partition_region_range(3) == (9, 10)
            assert hic._is_partition_covered(3, 9, 9)
            assert not hic._is_partition_covered(0, 0, 1)
            assert not hic._has_edge_table(5, 5)
            with pytest.raises(ValueError):
                hic._edge_table(5, 5, create_if_missing=False)
            assert hic._region_lookup((3, 3)) == {}
        finally:
            hic.close()

    def test_partition_covered_exact(self):
        hic = make_matrix(partition_strategy=3)
        try:
            assert hic._is_partition_covered(0, 0, 2)
        finally:
            hic.close()

    def test_empty(self):
        p = RegionPairsTable()
        try:
            assert p._partition_breaks is None
            assert list(p._iter_edge_tables()) == []
            p._update_partitions()
            assert p._partition_breaks is None
        finally:
            p.close()

    def test_save_and_reopen(self, tmpdir):
        file_name = str(tmpdir.join('pairs.h5'))
        p = make_pairs(file_name=file_name, mode='w', partition_strategy=3)
        p.close()
        with RegionPairsTable(file_name, mode='r') as p:
            assert list(p._partition_breaks) == [3, 6, 9]
            assert p.field_names == ['source', 'sink', 'weight', 'foo']
            assert edge_tuples(p.edges(lazy=True), 'foo') == \
                [(i, j, i * 100 + j) for i, j in all_pairs()]

    def test_reopen_without_partition_meta(self, tmpdir):
        file_name = str(tmpdir.join('pairs.h5'))
        p = make_pairs(file_name=file_name, mode='w', partition_strategy='chromosome')
        delattr(p.meta._meta_attributes, 'partition_breaks')
        p.close()
        with RegionPairsTable(file_name, mode='r') as p:  # cannot store the breaks
            assert list(p._partition_breaks) == [5, 8]
        with RegionPairsTable(file_name, mode='a') as p:
            assert list(p._partition_breaks) == [5, 8]
        with RegionPairsTable(file_name, mode='r') as p:
            assert list(p.meta['partition_breaks']) == [5, 8]

    def test_missing_edge_tables(self):
        # only intra-chromosomal edges: most partition pairs have no edge table
        hic = make_matrix(partition_strategy=3, w=lambda i, j: weight(i, j))
        intra = Hic(partition_strategy=3)
        intra.add_regions(make_regions())
        intra.add_edges([Edge(i, i, weight=1.) for i in range(N)])
        try:
            assert not intra._has_edge_table(0, 3)
            assert list(intra.edges(('chr1', 'chr3'))) == []
            merged = Hic.merge([hic, intra])
            np.testing.assert_array_equal(np.asarray(merged.matrix(norm=False)), dense() + np.eye(N))
            merged.close()
        finally:
            hic.close()
            intra.close()

    def test_row_to_edge_without_lookup(self, pairs):
        row = next(iter(pairs._edge_table(0, 0).iterrows()))
        edge = pairs._row_to_edge(row)
        assert edge.source_node.ix == edge.source and edge.sink_node.ix == edge.sink

    def test_add_edge_variants(self):
        hic = Hic()
        hic.add_regions(make_regions())
        hic.add_edge(Edge(0, 0, weight=1.))
        hic.add_edge([0, 1, 2.])
        hic.add_edge((0, 2, 3.))
        hic.add_edge({'source': 0, 'sink': 3, 'weight': 4., 'unknown': 1})
        hic.add_edge_simple(0, 4, 5.)
        hic.add_edge_from_edge(Edge(1, 1, weight=6.))
        hic.add_edge_from_list([1, 2])
        hic._edge_buffer.add_list([1, 3, 8.])
        hic._edge_buffer.add(np.array([1, 4, 9.]))
        hic._edge_buffer.add({'source': 2, 'sink': 2, 'weight': 10.})
        hic._edge_buffer.add(Edge(2, 3, weight=11.))
        hic._edge_buffer.add([2, 4, 12.])
        with pytest.raises(ValueError):
            hic._edge_buffer.add(5)
        hic.flush()
        try:
            got = {(e.source, e.sink): e.weight for e in hic.edges(norm=False, check_valid=False)}
            assert got == {(0, 0): 1., (0, 1): 2., (0, 2): 3., (0, 3): 4., (0, 4): 5., (1, 1): 6.,
                           (1, 2): 1., (1, 3): 8., (1, 4): 9., (2, 2): 10., (2, 3): 11., (2, 4): 12.}
        finally:
            hic.close()

    def test_add_edge_without_weight(self):
        hic = Hic()
        hic.add_regions(make_regions())
        try:
            hic.add_edge([0, 1])
            hic.add_edge(Edge(0, 2))
            hic.flush()
            got = {(e.source, e.sink): e.weight for e in hic.edges(norm=False, check_valid=False)}
            assert got[(0, 1)] == got[(0, 2)] == as_edge((0, 1)).weight
        finally:
            hic.close()

    def test_add_edge_before_region_flush(self):
        hic = Hic()
        try:
            hic.add_region(GenomicRegion('chr1', 1, 1000))
            hic.add_edge(Edge(0, 0, weight=1.))
            hic.flush()
            assert len(hic.edges) == 1
        finally:
            hic.close()

    def test_add_edges_flushes_regions(self):
        hic = Hic()
        try:
            hic.add_region(GenomicRegion('chr1', 1, 1000))
            hic.add_edges([Edge(0, 0, weight=1.)])
            assert len(hic.edges) == 1
        finally:
            hic.close()

    @pytest.mark.parametrize("strategy", [10, 'auto'])  # many small / one large partition
    def test_buffer_overflow(self, strategy):
        hic = Hic(_edge_buffer_size='1k', partition_strategy=strategy)
        try:
            hic.add_regions(make_regions(spec=(('chr1', 40),)))
            edges = [Edge(i, j, weight=1.) for i in range(40) for j in range(i, 40)]
            hic.add_edges(edges)
            assert len(hic.edges) == len(edges)
            assert np.asarray(hic.matrix(norm=False)).sum() == 40 * 40
        finally:
            hic.close()

    def test_buffer_flush_before_use(self):
        hic = Hic()
        try:
            hic._edge_buffer.flush()  # not initialised: no-op
        finally:
            hic.close()

    def test_edges_iter(self, pairs):
        assert edge_tuples(pairs._edges_iter(), 'foo') == [(i, j, i * 100 + j) for i, j in all_pairs()]
        assert edge_tuples(pairs._edges_iter(lazy=True), 'foo') == \
            [(i, j, i * 100 + j) for i, j in all_pairs()]

    def test_edges_dict_rows(self, pairs):
        # rows are reused by PyTables: read the values inside the loop
        rows = [(r['source'], r['sink'], r['foo']) for r in pairs.edges_dict(('chr2', 'chr2'))]
        assert sorted(rows) == \
            [(i, j, i * 100 + j) for i, j in all_pairs() if 5 <= i <= j < 8]

    def test_writable_lazy_edges(self, pairs):
        for edge in pairs.edges(('chr3', 'chr3'), lazy=True, writable=True):
            edge.foo = -1
            edge.update()
        assert [e.foo for e in pairs.edges(('chr3', 'chr3'))] == [-1, -1, -1]

    def test_filter(self, hic):
        hic.filter(DropRegion(0, mask=hic.add_mask_description('drop0', 'drop region 0')))
        assert len(hic.edges) == len(all_pairs(skip=(0,)))
        assert list(hic.region_data('valid'))[0] is False or not list(hic.region_data('valid'))[0]
        hic.reset_filters()
        assert len(hic.edges) == len(all_pairs())

    def test_queued_filters(self, pairs):
        pairs.filter(DropRegion(0), queue=True)
        pairs.filter(DropDiagonal(), queue=True)
        assert len(pairs.edges) == len(all_pairs())
        pairs.run_queued_filters()
        assert len(pairs.edges) == len([p for p in all_pairs(skip=(0,)) if p[0] != p[1]])
        assert not list(pairs.region_data('valid'))[0]
        assert all(list(pairs.region_data('valid'))[1:])

    def test_update_mappability_score_field(self, pairs):
        pairs.filter(DropRegion(1))
        pairs._default_score_field = 'foo'   # foo == 0 only for edge (0, 0)
        pairs._update_mappability()
        assert list(pairs.region_data('valid'))[:3] == [True, False, True]
        pairs._default_score_field = 'missing'
        pairs._update_mappability()
        assert list(pairs.region_data('valid'))[:3] == [True, False, True]

    def test_weight_without_weight_field(self):
        p = RegionPairsTable()
        try:
            p.add_regions(make_regions())
            with pytest.raises(ValueError):
                p.add_edge([0, 1, 5])
        finally:
            p.close()

    def test_field_definitions_not_modified(self):
        edge_fields = {'foo': tables.Int32Col()}
        region_fields = {'name': tables.StringCol(10)}
        m = RegionMatrixTable(additional_edge_fields=edge_fields, additional_region_fields=region_fields)
        try:
            assert list(edge_fields) == ['foo'] and edge_fields['foo']._v_pos is None
            assert list(region_fields) == ['name']
            assert 'foo' in m.field_names
        finally:
            m.close()

    def test_update_mappability_without_weight(self):
        p = RegionPairsTable()
        try:
            p.add_regions(make_regions())
            p.add_edges([[0, 1], [2, 2]])
            assert list(p.region_data('valid')) == [i in (0, 1, 2) for i in range(N)]
        finally:
            p.close()

    def test_region_data_bias_updates_expected(self, hic):
        hic.region_data('bias', np.ones(N) * 2)
        intra, _, _ = hic.expected_values()
        np.testing.assert_allclose(intra, brute_force_expected(dense() * 4)[0])


class TestDownsample:
    @pytest.mark.parametrize("n", [5, 0.5])
    def test_downsample_counts_bounded(self, hic, n):
        np.random.seed(0)
        sample = hic.downsample(n)
        try:
            total = dense()[np.triu_indices(N)].sum()
            target = n if n >= 1 else int(n * total)
            got = sum(e.weight for e in sample.edges(norm=False))
            assert target - max(weight(i, j) for i, j in all_pairs()) <= got <= target
            for e in sample.edges(norm=False):
                assert e.weight <= weight(e.source, e.sink)
        finally:
            sample.close()

    def test_downsample_pairs_keeps_fields(self, pairs):
        np.random.seed(0)
        sample = pairs.downsample(10)
        try:
            assert sample.field_names == pairs.field_names
            assert sum(e.weight for e in sample.edges(lazy=True, norm=False)) == 10
        finally:
            sample.close()

    def test_downsample_too_many(self, hic):
        with pytest.raises(ValueError):
            hic.downsample(10 ** 6)

    def test_downsample_reference(self, hic, tmpdir):
        reference = make_matrix(w=lambda i, j: 1., file_name=str(tmpdir.join('ref.hic')), mode='w')
        try:
            for ref in (reference, str(tmpdir.join('ref.hic'))):
                if isinstance(ref, str):
                    reference.close()
                np.random.seed(0)
                sample = hic.downsample(ref)
                got = sum(e.weight for e in sample.edges(norm=False))
                assert got <= len(all_pairs())
                sample.close()
        finally:
            if reference.file.isopen:
                reference.close()

    @pytest.mark.parametrize("n", [1, 7, 100])
    def test_downsample_exact(self, hic, n):
        np.random.seed(0)
        sample = hic.downsample(n)
        try:
            assert sum(e.weight for e in sample.edges(norm=False)) == n
        finally:
            sample.close()


class TestSubset:
    def test_subset(self, hic):
        hic.bias_vector(np.linspace(0.5, 1.5, N))
        sub = hic.subset('chr1:2001-4000', 'chr3')
        try:
            assert [(r.chromosome, r.start) for r in sub.regions] == \
                [('chr1', 2001), ('chr1', 3001), ('chr3', 1), ('chr3', 1001)]
            ix = [2, 3, 8, 9]
            np.testing.assert_allclose(np.asarray(sub.matrix(norm=False)), dense()[np.ix_(ix, ix)])
            np.testing.assert_allclose(np.asarray(sub.matrix()), np.asarray(hic.matrix())[np.ix_(ix, ix)])
            np.testing.assert_allclose(sub.bias_vector(), hic.bias_vector()[ix])
        finally:
            sub.close()

    def test_subset_norm_kwarg(self, hic):
        hic.subset('chr1', norm=False).close()

    def test_subset_normalised(self, hic):
        hic.bias_vector(np.linspace(0.5, 1.5, N))
        sub = hic.subset('chr2', norm=True)
        try:
            assert np.allclose(sub.bias_vector(), 1)
            np.testing.assert_allclose(np.asarray(sub.matrix()), np.asarray(hic.matrix(('chr2', 'chr2'))))
        finally:
            sub.close()

    def test_subset_reverse_order(self, hic):
        sub = hic.subset('chr2', 'chr1')
        try:
            assert all(s <= t for s, t in stored_rows(sub))
        finally:
            sub.close()


class TestMerge:
    def test_merge_matrices(self, hic):
        other = make_matrix()
        merged = Hic.merge([hic, other])
        try:
            np.testing.assert_array_equal(np.asarray(merged.matrix(norm=False)), 2 * dense())
        finally:
            merged.close()
            other.close()

    def test_merge_different_regions(self, hic):
        other = make_matrix(spec=(('chr1', 5), ('chr2', 3), ('chr4', 2)))
        try:
            with pytest.raises(ValueError):
                Hic.merge([hic, other])
            with pytest.raises(ValueError):
                Hic.merge_region_matrix_tables([hic, other])
        finally:
            other.close()

    def test_merge_tables_checking_regions(self, hic, pairs):
        other = make_matrix()
        merged = Hic.merge_region_matrix_tables([hic, other], check_regions_identical=True)
        other_pairs = make_pairs()
        fields = {'weight': tables.Int32Col(pos=0), 'foo': tables.Int32Col(pos=1)}
        merged_pairs = RegionPairsTable.merge_region_pairs_tables([pairs, other_pairs],
                                                                  additional_edge_fields=fields)
        try:
            np.testing.assert_array_equal(np.asarray(merged.matrix(norm=False)), 2 * dense())
            assert len(merged_pairs.edges) == 2 * len(all_pairs())
        finally:
            for m in (other, merged, other_pairs, merged_pairs):
                m.close()

    def test_merge_pairs_missing_tables(self):
        fields = {'weight': tables.Int32Col(pos=0), 'foo': tables.Int32Col(pos=1)}
        a = make_pairs(partition_strategy=3)
        b = RegionPairsTable(additional_edge_fields=fields, partition_strategy=3)
        b.add_regions(make_regions())
        b.add_edges([Edge(i, i, weight=1, foo=0) for i in range(N)])
        merged = RegionPairsTable.merge([a, b], additional_edge_fields=fields)
        try:
            assert len(merged.edges) == len(all_pairs()) + N
        finally:
            for m in (a, b, merged):
                m.close()

    def test_merge_region_matrix_tables_incompatible(self, hic):
        with pytest.raises(ValueError):
            Hic.merge_region_matrix_tables([hic, make_list_matrix()])

    @pytest.mark.parametrize("other", ['partitions', 'container'])
    def test_merge_fallback(self, hic, other):
        other = make_matrix(partition_strategy=3) if other == 'partitions' else make_list_matrix()
        merged = Hic.merge([hic, other])
        try:
            np.testing.assert_array_equal(np.asarray(merged.matrix(norm=False)), 2 * dense())
        finally:
            merged.close()

    def test_merge_region_count_mismatch(self, hic):
        other = make_matrix(spec=CHROMOSOMES + (('chr4', 2),))
        try:
            with pytest.raises(ValueError):
                Hic.merge([hic, other]).close()
        finally:
            other.close()

    def test_merge_files_fast_path(self, tmpdir):
        file_names = [str(tmpdir.join('m{}.hic'.format(i))) for i in range(2)]
        for file_name in file_names:
            make_matrix(file_name=file_name, mode='w', partition_strategy=3).close()

        matrices = [Hic(f, mode='r') for f in file_names]
        merged = Hic.merge_region_matrix_tables(matrices)
        try:
            assert list(merged._partition_breaks) == [3, 6, 9]
            np.testing.assert_array_equal(np.asarray(merged.matrix(norm=False)), 2 * dense())
        finally:
            merged.close()
            for m in matrices:
                m.close()

    def test_merge_pair_files(self, tmpdir):
        file_names = [str(tmpdir.join('p{}.h5'.format(i))) for i in range(2)]
        for file_name in file_names:
            make_pairs(file_name=file_name, mode='w', partition_strategy=3).close()
        pairs = [RegionPairsTable(f, mode='r') for f in file_names]
        merged = RegionPairsTable.merge_region_pairs_tables(pairs)
        try:
            assert merged.field_names == ['source', 'sink', 'weight', 'foo']
            assert len(merged.edges) == 2 * len(all_pairs())
        finally:
            merged.close()
            for p in pairs:
                p.close()

    def test_merge_pairs(self, pairs):
        other = make_pairs()
        fields = {'weight': tables.Int32Col(pos=0), 'foo': tables.Int32Col(pos=1)}
        merged = RegionPairsTable.merge([pairs, other], additional_edge_fields=fields)
        try:
            assert len(merged.edges) == 2 * len(all_pairs())
            assert edge_tuples(merged.edges(lazy=True), 'foo')[:2] == [(0, 0, 0), (0, 0, 0)]
        finally:
            merged.close()
            other.close()

    def test_merge_pairs_different_regions(self, pairs):
        other = RegionPairsTable()
        other.add_regions(make_regions(bin_size=2000))
        try:
            with pytest.raises(ValueError):
                RegionPairsTable.merge([pairs, other])
            with pytest.raises(ValueError):
                RegionPairsTable.merge_region_pairs_tables([pairs, other])
        finally:
            other.close()

    def test_merge_pairs_skips_masked(self, pairs):
        other = make_pairs()
        pairs.filter(DropDiagonal())
        fields = {'weight': tables.Int32Col(pos=0), 'foo': tables.Int32Col(pos=1)}
        merged = RegionPairsTable.merge([pairs, other], additional_edge_fields=fields)
        try:
            assert len(merged.edges) == 2 * len(all_pairs()) - N
        finally:
            merged.close()
            other.close()

    def test_merge_pairs_fallback(self, pairs):
        fields = {'weight': tables.Int32Col(pos=0), 'foo': tables.Int32Col(pos=1)}
        other = make_pairs(partition_strategy=3)
        merged = RegionPairsTable.merge([pairs, other], additional_edge_fields=fields)
        try:
            assert len(merged.edges) == 2 * len(all_pairs())
        finally:
            merged.close()
            other.close()

    def test_merge_pairs_keeps_fields(self, pairs):
        other = make_pairs()
        merged = RegionPairsTable.merge([pairs, other])
        try:
            assert merged.field_names == pairs.field_names
        finally:
            merged.close()
            other.close()


# --------------------------------------------------------------------------
# RegionMatrix
# --------------------------------------------------------------------------

def make_region_matrix(invalid=(3,), mask=True):
    regions = make_regions()
    for r in regions:
        r.valid = r.ix not in invalid
    return RegionMatrix(dense(), row_regions=regions, col_regions=regions, mask=mask)


class TestRegionMatrixIndexing:
    def test_mask(self):
        m = make_region_matrix()
        assert m.mask[3].all() and m.mask[:, 3].all() and m.mask.sum() == 2 * N - 1
        assert not np.ma.is_masked(make_region_matrix(mask=False)[3, 3])

    def test_no_regions(self):
        m = RegionMatrix(np.ones((2, 2)))
        assert m.row_regions is None and not np.ma.is_masked(m)
        assert m[0, 0] == 1
        m = RegionMatrix(np.ones((0, 0)), row_regions=[], col_regions=[])
        assert m.shape == (0, 0)

    @pytest.mark.parametrize("key, rows, cols", [
        ('chr2', slice(5, 8), slice(0, 10)),
        (('chr2', 'chr1:2001-3000'), slice(5, 8), slice(2, 3)),
        ((GenomicRegion('chr1', 1500, 3500), 'chr3'), slice(1, 4), slice(8, 10)),
        (('chr1:3001',), slice(3, 4), slice(0, 10)),
        ((slice(1, 3), slice(4, 6)), slice(1, 3), slice(4, 6)),
    ])
    def test_region_keys(self, key, rows, cols):
        m = make_region_matrix(invalid=())
        sub = m[key]
        np.testing.assert_array_equal(np.asarray(sub), dense()[rows, cols])
        assert [r.ix for r in sub.row_regions] == list(range(N))[rows]
        assert [r.ix for r in sub.col_regions] == list(range(N))[cols]

    def test_scalar_and_vectors(self):
        m = make_region_matrix(invalid=())
        assert m[2, 3] == dense()[2, 3]
        row = m[2]
        assert [r.ix for r in row.row_regions] == [2] and len(row.col_regions) == N
        col = m[:, 'chr1:2001-3000']
        assert [r.ix for r in col.col_regions] == [2] and len(col.row_regions) == N

    def test_getslice_and_long_keys(self):
        m = make_region_matrix(invalid=())
        np.testing.assert_array_equal(np.asarray(m.__getslice__(1, 3)), dense()[1:3])
        sub = m[..., 1:3, None]
        assert sub.shape == (N, 2, 1) and sub.row_regions is None

    def test_setitem(self):
        m = make_region_matrix(invalid=())
        m[0, 0] = 99
        m[1:3, 1:3] = -1
        assert m[0, 0] == 99 and (np.asarray(m[1:3, 1:3]) == -1).all()

    def test_convert_key_errors(self):
        m = make_region_matrix(invalid=())
        with pytest.raises(ValueError):
            m['chr5']
        with pytest.raises(ValueError):
            m['chr1:100000-200000']

    def test_masked_submatrix(self):
        m = make_region_matrix()
        sub = m[2:6, 2:6]
        assert sub.mask[1].all() and sub.mask[:, 1].all() and not sub.mask[0, 0]

    def test_region_key_on_submatrix(self):
        sub = make_region_matrix(invalid=())[2:6, 2:6]
        np.testing.assert_array_equal(np.asarray(sub['chr1:4001-5000', 'chr1:4001-5000']), dense()[4:5, 4:5])

    def test_regions_survive_copy(self):
        m = make_region_matrix(invalid=())
        assert m.copy().row_regions is not None
        assert (m * 2).row_regions is not None

    def test_transpose(self):
        regions = make_regions()
        m = RegionMatrix(dense()[0:5, 5:8], row_regions=regions[0:5], col_regions=regions[5:8])
        for t in (m.T, m.transpose(), m.transpose(1, 0)):
            assert t.shape == (3, 5)
            assert [r.ix for r in t.row_regions] == [5, 6, 7]
            assert [r.ix for r in t.col_regions] == [0, 1, 2, 3, 4]
            np.testing.assert_array_equal(np.asarray(t['chr2:2001-3000', 'chr1:1-1000']), [[dense()[0, 7]]])

    def test_index_arrays(self):
        m = make_region_matrix(invalid=())
        assert [r.ix for r in m[[1, 4], :].row_regions] == [1, 4]
        selected = np.zeros(N, dtype=bool)
        selected[[2, 3]] = True
        assert [r.ix for r in m[:, selected].col_regions] == [2, 3]

    def test_vector_region_keys(self):
        m = make_region_matrix(invalid=(3,))
        row = m[1]
        np.testing.assert_array_equal(np.asarray(row['chr2']), dense()[1, 5:8])
        assert [r.ix for r in row['chr2'].col_regions] == [5, 6, 7]
        assert np.ma.is_masked(row[3])
        col = m[:, 1]
        assert [r.ix for r in col[2:4].row_regions] == [2, 3]
        assert row[np.array([0, 2])].col_regions[1].ix == 2

    def test_pickle(self):
        m = make_region_matrix()
        m2 = pickle.loads(pickle.dumps(m))
        np.testing.assert_array_equal(np.asarray(m2), np.asarray(m))
        np.testing.assert_array_equal(m2.mask, m.mask)
        assert [r.ix for r in m2['chr2'].row_regions] == [5, 6, 7]

    def test_pickle_from_hic(self, hic):
        m = hic.matrix(('chr1', 'chr2'))
        m2 = pickle.loads(pickle.dumps(m))
        np.testing.assert_array_equal(np.asarray(m2), np.asarray(m))


def _reference_mappability(pairs):
    """Previous RegionPairsTable._update_mappability: edge by edge over unmasked rows."""
    mappable = [False] * len(pairs.regions)
    weight_field = getattr(pairs, '_default_score_field', None)
    default_value = getattr(pairs, '_default_value', 1.)
    for _, table in pairs._iter_edge_tables():
        for row in table:
            try:
                weight = row[weight_field] if weight_field is not None else default_value
            except KeyError:
                weight = default_value
            if weight != 0:
                mappable[row['source']] = True
                mappable[row['sink']] = True
    return mappable


class TestUpdateMappabilityVectorised:
    """PERF-3: RegionPairsTable._update_mappability reads columns instead of edges."""

    def _pairs(self, partition_strategy, seed=0):
        rng = np.random.default_rng(seed)
        regions = make_regions(spec=(('chr1', 40), ('chr2', 30), ('chr3', 20)), bin_size=100)
        pairs = RegionPairsTable(partition_strategy=partition_strategy,
                                 additional_edge_fields={'weight': tables.Int32Col(pos=0),
                                                         'foo': tables.Float64Col(pos=1)})
        pairs.add_regions(regions)
        edges = set()
        while len(edges) < 150:
            i, j = sorted(rng.integers(0, len(regions), 2).tolist())
            edges.add((i, j))
        # a few regions without edges
        edges = [(i, j) for i, j in sorted(edges) if i not in (3, 50) and j not in (3, 50)]
        pairs.add_edges([Edge(i, j, weight=int(rng.integers(0, 3)),
                              foo=float(rng.choice([0.0, np.nan, 1.5])))
                         for i, j in edges])
        return pairs

    @pytest.mark.parametrize("partition_strategy", [7, 'chromosome', 'auto'])
    @pytest.mark.parametrize("score_field, default_value", [(None, 1.0), (None, 0.0), ('weight', 1.0),
                                                            ('foo', 1.0), ('missing', 1.0),
                                                            ('missing', 0.0)])
    def test_same_as_reference(self, partition_strategy, score_field, default_value):
        pairs = self._pairs(partition_strategy)
        try:
            pairs.filter(DropRegion(10))
            pairs._default_score_field = score_field
            pairs._default_value = default_value
            pairs._update_mappability()
            valid = [bool(v) for v in pairs.region_data('valid')]
            assert valid == _reference_mappability(pairs)
            assert not valid[3] and not valid[50] and not valid[10]
            if default_value == 0 and score_field in (None, 'missing'):
                assert not any(valid)
            elif score_field is None:
                assert sum(valid) > 60
        finally:
            pairs.close()

    def test_no_edges(self):
        pairs = RegionPairsTable()
        pairs.add_regions(make_regions())
        try:
            pairs._update_mappability()
            assert not any(pairs.region_data('valid'))
        finally:
            pairs.close()


class TestExpectedValueSumsVectorised:
    """PERF-5: RegionMatrixTable._expected_value_sums gives exactly the edge-loop sums."""

    @staticmethod
    def _matrix(partition_strategy, seed=0, n_edges=600, special=False, cls=None):
        rng = np.random.default_rng(seed)
        spec = (('chr1', 40), ('chr2', 30), ('chr3', 20), ('chr4', 5))
        regions = make_regions(spec=spec, bin_size=100)
        cls = cls or Hic
        m = cls(partition_strategy=partition_strategy)
        m.add_regions(regions)
        edges = set()
        while len(edges) < n_edges:
            i, j = sorted(rng.integers(0, 90, 2).tolist())   # chr4 (90-94) has no edges
            if rng.random() < 0.6:
                j = min(89, i + int(rng.integers(0, 6)))
            edges.add((i, j))
        weights = rng.uniform(0.01, 9.7, len(edges))
        if special:
            weights[:6] = [0.0, -0.0, np.nan, 1e-300, 1e300, -3.3]
        m.add_edges([Edge(i, j, weight=float(w)) for (i, j), w in zip(sorted(edges), weights)])
        return m

    @staticmethod
    def _assert_identical(a, b):
        assert set(a) == set(b)
        for key in a:
            x, y = a[key], b[key]
            if isinstance(x, dict):
                assert set(x) == set(y)
                for c in x:
                    np.testing.assert_array_equal(np.asarray(x[c], dtype=float), np.asarray(y[c], dtype=float))
                    assert np.array_equal(np.signbit(np.asarray(x[c], dtype=float)),
                                          np.signbit(np.asarray(y[c], dtype=float)))
            elif isinstance(x, (list, np.ndarray)):
                np.testing.assert_array_equal(np.asarray(x), np.asarray(y), err_msg=key)
            else:
                assert (x == y) or (np.isnan(x) and np.isnan(y)), key

    @pytest.mark.parametrize("partition_strategy", [7, 13, 'chromosome', 'auto'])
    @pytest.mark.parametrize("norm", [True, False])
    @pytest.mark.parametrize("special", [False, True])
    def test_identical_to_edge_loop(self, partition_strategy, norm, special):
        m = self._matrix(partition_strategy, special=special)
        try:
            rng = np.random.default_rng(1)
            m.region_data('bias', rng.uniform(0.2, 3.0, len(m.regions)))
            m.filter(DropRegion(11))
            fast = m._expected_value_sums(norm=norm)
            reference = RegionMatrixContainer._expected_value_sums(m, norm=norm)
            self._assert_identical(fast, reference)
            assert fast['valid'][11] is False and fast['valid'][92] is False
        finally:
            m.close()

    @pytest.mark.parametrize("norm", [True, False])
    def test_other_score_fields(self, norm):
        """Score fields other than 'weight' are summed without biases; missing ones count as default."""
        rng = np.random.default_rng(3)
        m = Hic(partition_strategy=7, additional_edge_fields={'other': tables.Float64Col(pos=1)})
        m.add_regions(make_regions(spec=(('chr1', 20), ('chr2', 10)), bin_size=100))
        m.add_edges([Edge(i, j, weight=float(rng.uniform(1, 5)), other=float(rng.uniform(-1, 1)))
                     for i in range(30) for j in range(i, 30) if rng.random() < 0.3])
        try:
            m.region_data('bias', rng.uniform(0.5, 2, 30))
            for field in ('other', 'missing'):
                m._default_score_field = field
                self._assert_identical(m._expected_value_sums(norm=norm),
                                       RegionMatrixContainer._expected_value_sums(m, norm=norm))
        finally:
            m.close()

    def test_no_edges(self):
        m = Hic()
        m.add_regions(make_regions())
        try:
            self._assert_identical(m._expected_value_sums(), RegionMatrixContainer._expected_value_sums(m))
        finally:
            m.close()

    def test_not_float64_falls_back(self, monkeypatch):
        m = self._matrix(7)
        calls = []
        original = RegionMatrixContainer._expected_value_sums

        def spy(self, *args, **kwargs):
            calls.append(1)
            return original(self, *args, **kwargs)
        try:
            monkeypatch.setattr(RegionMatrixContainer, '_expected_value_sums', spy)
            m._expected_value_sums()
            assert calls == []
            m._default_score_field = None
            m._expected_value_sums()
            assert calls == [1]
        finally:
            m.close()

    def test_expected_values_unchanged(self):
        m = self._matrix(13)
        try:
            m.region_data('bias', np.random.default_rng(2).uniform(0.5, 2, len(m.regions)))
            fast = m.expected_values_and_marginals(force=True)
            m._expected_value_sums = lambda norm=True: RegionMatrixContainer._expected_value_sums(m, norm=norm)
            reference = m.expected_values_and_marginals(force=True)
            for x, y in zip(fast, reference):
                if isinstance(x, dict):
                    for c in x:
                        np.testing.assert_array_equal(x[c], y[c])
                else:
                    np.testing.assert_array_equal(np.asarray(x), np.asarray(y))
        finally:
            m.close()


def _reference_possible_by_distance(mappable_chromosome):
    """Previous loop of possible_contacts."""
    mappable_chromosome = np.array(mappable_chromosome)
    d = len(mappable_chromosome)
    possible_by_distance = np.zeros(d)
    sub = np.ones(d)
    for i, mappable in enumerate(mappable_chromosome):
        if mappable:
            possible_by_distance[:(d - i)] += np.ones(d - i)
        else:
            sub[i] = 0
            possible_by_distance[:(i + 1)] -= sub[:(i + 1)][::-1]
    return possible_by_distance


class TestPossibleContactsVectorised:
    """PERF-5: possible_contacts counts mappable pairs exactly, without a quadratic Python loop."""

    @pytest.mark.parametrize("d", [0, 1, 2, 7, 2048, 2049, 5000, 30000])
    @pytest.mark.parametrize("density", [0.0, 0.3, 0.9, 1.0])
    def test_counts(self, d, density):
        from fanc.matrix import mappable_pairs_by_distance
        m = np.random.default_rng(d).random(d) < density
        counts = mappable_pairs_by_distance(m)
        reference = _reference_possible_by_distance(m)
        np.testing.assert_array_equal(counts, reference)
        assert not np.any(np.signbit(counts))
        if d:
            assert counts[0] == m.sum()

    def test_truthy_values(self):
        from fanc.matrix import mappable_pairs_by_distance
        values = [1, 0, 2.5, np.nan, 0.0, True, False, 1]
        np.testing.assert_array_equal(mappable_pairs_by_distance(values),
                                      _reference_possible_by_distance(values))

    def test_possible_contacts(self, hic):
        valid = [i not in (1, 6) for i in range(N)]
        intra, chromosome_intra, inter = hic.possible_contacts(mappability=valid)
        expected = {c: _reference_possible_by_distance(valid[s:e]) for c, (s, e) in CHROMOSOME_BINS.items()}
        for c in expected:
            np.testing.assert_array_equal(chromosome_intra[c], expected[c])
        whole = np.zeros(5)
        for c in expected:
            whole[:len(expected[c])] += expected[c]
        assert list(intra) == list(whole)
        assert inter == 4 * 2 + 4 * 2 + 2 * 2
