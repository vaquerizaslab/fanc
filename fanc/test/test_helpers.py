"""
Tests for fanc/architecture/helpers.py: ``RegionScoreMatrix`` (the matrix
returned by ``RegionScoreParameterTable.score_matrix``, rows are genomic
regions, columns are parameters).

``vector_enrichment_profile`` is tested against a brute-force reference
in test_compartments.py.

Regression tests for bugs found in the stats/helpers audit carry a
``# Regression HELP-n`` comment (see AUDIT.md, section 8).
"""
import copy
import pickle

import numpy as np
import pytest
from genomic_regions import GenomicRegion

from fanc.architecture.domains import RegionScoreParameterTable
from fanc.architecture.helpers import RegionScoreMatrix

B = 1000


def regions(spec=(('chr1', 3), ('chr2', 2))):
    return [GenomicRegion(chromosome=c, start=i * B + 1, end=(i + 1) * B)
            for c, n in spec for i in range(n)]


def names(rs):
    return None if rs is None else [str(r) for r in rs]


DATA = np.arange(10, dtype=float).reshape(5, 2)
ALL = ['chr1:1-1000', 'chr1:1001-2000', 'chr1:2001-3000', 'chr2:1-1000', 'chr2:1001-2000']


@pytest.fixture
def m():
    return RegionScoreMatrix(DATA.copy(), row_regions=regions(), columns=['a', 'b'])


# ---------------------------------------------------------------------------
# construction
# ---------------------------------------------------------------------------

class TestConstruction:
    def test_basic(self, m):
        assert isinstance(m, np.ma.MaskedArray)
        assert m.shape == (5, 2)
        np.testing.assert_array_equal(np.asarray(m), DATA)
        assert names(m.row_regions) == ALL
        assert m.columns == ['a', 'b']
        assert not np.ma.getmaskarray(m).any()

    def test_mask_argument(self):
        mask = DATA > 5
        m = RegionScoreMatrix(DATA, row_regions=regions(), columns=['a', 'b'], mask=mask)
        np.testing.assert_array_equal(np.ma.getmaskarray(m), mask)

    def test_without_regions_and_columns(self):
        m = RegionScoreMatrix(DATA)
        assert m.row_regions is None
        assert m._row_region_trees is None
        assert m.columns is None
        np.testing.assert_array_equal(np.asarray(m), DATA)

    def test_from_list(self):
        m = RegionScoreMatrix([[1., 2.], [3., 4.]], row_regions=regions()[:2], columns=['a', 'b'])
        assert m.shape == (2, 2)
        assert m[1, 0] == 3.

    def test_interval_trees(self, m):
        trees = m._row_region_trees
        assert set(trees.keys()) == {'chr1', 'chr2'}
        chr1 = sorted((i.begin, i.end, i.data) for i in trees['chr1'])
        # 1-based closed regions -> 0-based half-open intervals, data = row index
        assert chr1 == [(0, 1000, 0), (1000, 2000, 1), (2000, 3000, 2)]
        chr2 = sorted((i.begin, i.end, i.data) for i in trees['chr2'])
        assert chr2 == [(0, 1000, 3), (1000, 2000, 4)]

    def test_set_row_regions(self, m):
        m.set_row_regions(None)
        assert m.row_regions is None and m._row_region_trees is None
        m.set_row_regions(regions())
        assert m['chr2'].shape == (2, 2)

    @pytest.mark.parametrize('make_copy', [copy.copy, copy.deepcopy,
                                           lambda x: x.view(), lambda x: x.astype(float)])
    def test_copies_keep_regions_columns_and_mask(self, m, make_copy):
        m[0, 1] = np.ma.masked
        c = make_copy(m)
        assert names(c.row_regions) == ALL
        assert c.columns == ['a', 'b']
        assert np.ma.getmaskarray(c)[0, 1]
        np.testing.assert_array_equal(np.asarray(c['chr2:1-1000']), [[6., 7.]])

    def test_from_score_matrix(self):
        t = RegionScoreParameterTable(parameter_values=[10, 20], parameter_prefix='p_')
        try:
            t.add_regions(regions())
            t.scores(10, [1., 2., 3., 4., 5.])
            t.scores(20, [-1., np.nan, 0.5, 0., 2.])
            m = t.score_matrix()
        finally:
            t.close()
        assert isinstance(m, RegionScoreMatrix)
        assert m.columns == ['p_10', 'p_20']
        sub = m['chr1:1001-3000']
        np.testing.assert_array_equal(np.asarray(sub), [[2., np.nan], [3., 0.5]])
        assert names(sub.row_regions) == ALL[1:3]
        assert sub.columns == ['p_10', 'p_20']


# ---------------------------------------------------------------------------
# indexing by region
# ---------------------------------------------------------------------------

class TestRegionKeys:
    @pytest.mark.parametrize('key, rows', [
        ('chr1', [0, 1, 2]),
        ('chr2', [3, 4]),
        ('chr1:1-1000', [0]),
        ('chr1:1000-1000', [0]),        # last base of the first bin
        ('chr1:1001-1001', [1]),        # first base of the second bin
        ('chr1:1000-1001', [0, 1]),     # spans the bin border
        ('chr1:1500-2500', [1, 2]),
        ('chr1:2500-99999', [2]),       # beyond the last bin
        ('chr2:1-2000', [3, 4]),
    ])
    def test_string_key(self, m, key, rows):
        out = m[key]
        assert isinstance(out, RegionScoreMatrix)
        np.testing.assert_array_equal(np.asarray(out), DATA[rows])
        assert names(out.row_regions) == [ALL[i] for i in rows]
        assert out.columns == ['a', 'b']

    def test_genomic_region_key(self, m):
        out = m[GenomicRegion(chromosome='chr1', start=1500, end=2500)]
        np.testing.assert_array_equal(np.asarray(out), DATA[1:3])
        assert names(out.row_regions) == ALL[1:3]

    def test_region_key_without_start(self, m):
        out = m[GenomicRegion(chromosome='chr1', end=1500)]
        np.testing.assert_array_equal(np.asarray(out), DATA[0:2])

    def test_region_and_column_index(self, m):
        out = m['chr1:1-1000', 1]
        np.testing.assert_array_equal(np.asarray(out), [1.])
        assert names(out.row_regions) == ALL[:1]
        assert out.columns == ['b']

    def test_region_and_column_slice(self, m):
        out = m['chr2', 0:1]
        np.testing.assert_array_equal(np.asarray(out), [[6.], [8.]])
        assert names(out.row_regions) == ALL[3:]
        assert out.columns == ['a']

    def test_one_element_tuple(self, m):
        out = m[('chr1',)]
        np.testing.assert_array_equal(np.asarray(out), DATA[:3])
        assert names(out.row_regions) == ALL[:3]
        assert out.columns == ['a', 'b']

    def test_unknown_chromosome(self, m):
        with pytest.raises(ValueError, match='chromosome chr3 was not found'):
            m['chr3']

    def test_region_in_gap(self, m):
        with pytest.raises(ValueError, match='was not found'):
            m['chr1:5000-6000']

    def test_mask_follows_region_slice(self):
        mask = np.zeros(DATA.shape, dtype=bool)
        mask[3, 1] = True
        m = RegionScoreMatrix(DATA, row_regions=regions(), columns=['a', 'b'], mask=mask)
        np.testing.assert_array_equal(np.ma.getmaskarray(m['chr2']), [[False, True], [False, False]])


# ---------------------------------------------------------------------------
# indexing by position
# ---------------------------------------------------------------------------

class TestPositionalKeys:
    def test_scalar(self, m):
        v = m[0, 1]
        assert not isinstance(v, np.ndarray)
        assert v == 1.

    def test_int_row(self, m):
        out = m[3]
        np.testing.assert_array_equal(np.asarray(out), [6., 7.])
        assert names(out.row_regions) == [ALL[3]]
        assert out.columns == ['a', 'b']

    def test_int_column(self, m):
        out = m[:, 1]
        np.testing.assert_array_equal(np.asarray(out), DATA[:, 1])
        assert names(out.row_regions) == ALL
        assert out.columns == ['b']

    def test_row_slice(self, m):
        out = m[1:3]
        np.testing.assert_array_equal(np.asarray(out), DATA[1:3])
        assert names(out.row_regions) == ALL[1:3]
        assert out.columns == ['a', 'b']

    def test_reverse_slice(self, m):
        out = m[::-1]
        np.testing.assert_array_equal(np.asarray(out), DATA[::-1])
        assert names(out.row_regions) == ALL[::-1]

    def test_column_slice(self, m):
        out = m[:, 1:]
        np.testing.assert_array_equal(np.asarray(out), DATA[:, 1:])
        assert names(out.row_regions) == ALL
        assert out.columns == ['b']

    def test_ellipsis(self, m):
        out = m[..., 0]
        np.testing.assert_array_equal(np.asarray(out), DATA[:, 0])
        assert out.columns == ['a']

    def test_too_many_indices(self, m):
        with pytest.raises(IndexError):
            m[0, 0, 0]

    def test_one_dimensional(self):
        m = RegionScoreMatrix(np.arange(3.), row_regions=regions()[:3])
        out = m[1:]
        np.testing.assert_array_equal(np.asarray(out), [1., 2.])
        assert names(out.row_regions) == ALL[1:3]
        assert m['chr1:1001-2000'].tolist() == [1.]
        assert m[2] == 2.

    def test_without_regions(self):
        m = RegionScoreMatrix(DATA)
        out = m[1:3]
        np.testing.assert_array_equal(np.asarray(out), DATA[1:3])
        assert out.row_regions is None


class TestSetItem:
    def test_set_value(self, m):
        m[1, 0] = -5.
        assert m[1, 0] == -5.
        assert names(m.row_regions) == ALL

    def test_set_row(self, m):
        m[2] = [7., 8.]
        np.testing.assert_array_equal(np.asarray(m[2]), [7., 8.])

    def test_set_masked(self, m):
        m[4, 1] = np.ma.masked
        assert np.ma.getmaskarray(m)[4, 1]
        assert m.sum() == DATA.sum() - DATA[4, 1]


# ---------------------------------------------------------------------------
# regressions (audit section 8)
# ---------------------------------------------------------------------------

class TestRegionScoreMatrixRegressions:
    # Regression HELP-1
    @pytest.mark.parametrize('first, key, rows', [
        ('chr2', 'chr2:1-1000', [3]),
        ('chr2', 'chr2:1001-2000', [4]),
        (slice(1, 3), 'chr1:1001-2000', [1]),
        (slice(1, 5), 'chr2', [3, 4]),
    ])
    def test_region_key_on_slice(self, m, first, key, rows):
        out = m[first][key]
        np.testing.assert_array_equal(np.asarray(out), DATA[rows])
        assert names(out.row_regions) == [ALL[i] for i in rows]

    # Regression HELP-1
    def test_region_key_on_column(self, m):
        out = m[:, 1]['chr2']
        np.testing.assert_array_equal(np.asarray(out), [7., 9.])

    # Regression HELP-2
    @pytest.mark.parametrize('key', [[0, 2], np.array([0, 2]),
                                     np.array([True, False, True, False, False])])
    def test_fancy_row_keys_keep_regions(self, m, key):
        out = m[key]
        np.testing.assert_array_equal(np.asarray(out), DATA[[0, 2]])
        assert names(out.row_regions) == [ALL[0], ALL[2]]
        assert out.columns == ['a', 'b']

    # Regression HELP-3
    @pytest.mark.parametrize('key', [[1], np.array([1]), np.array([False, True])])
    def test_fancy_column_keys_keep_columns(self, m, key):
        out = m[:, key]
        np.testing.assert_array_equal(np.asarray(out), DATA[:, [1]])
        assert out.columns == ['b']

    # Regression HELP-3
    def test_no_columns_stay_none(self):
        m = RegionScoreMatrix(DATA, row_regions=regions())
        assert m[1:3].columns is None

    # Regression HELP-3
    def test_tuple_columns(self):
        m = RegionScoreMatrix(DATA, row_regions=regions(), columns=('a', 'b'))
        assert list(m[1:3].columns) == ['a', 'b']

    # Regression HELP-4
    def test_masked_input_keeps_mask(self):
        data = np.ma.masked_invalid([[np.nan, 1.], [2., 3.]])
        m = RegionScoreMatrix(data, row_regions=regions()[:2], columns=['a', 'b'])
        np.testing.assert_array_equal(np.ma.getmaskarray(m), [[True, False], [False, False]])

    # Regression HELP-5
    def test_pickle(self, m):
        p = pickle.loads(pickle.dumps(m))
        np.testing.assert_array_equal(np.asarray(p), DATA)
        assert names(p.row_regions) == ALL
        assert p.columns == ['a', 'b']

    # Regression HELP-6
    def test_region_key_without_regions(self):
        m = RegionScoreMatrix(DATA)
        with pytest.raises(ValueError):
            m['chr1']

    # Regression HELP-7
    def test_setitem_region_key(self, m):
        m['chr2'] = -1.
        np.testing.assert_array_equal(np.asarray(m[3:]), [[-1., -1.], [-1., -1.]])
        np.testing.assert_array_equal(np.asarray(m[:3]), DATA[:3])

    # Regression HELP-8
    @pytest.mark.parametrize('op, expected', [
        (lambda x: x.copy(), DATA),
        (lambda x: x * 2, DATA * 2),
        (lambda x: x + x, DATA * 2),
        (lambda x: np.log2(x + 1), np.log2(DATA + 1)),
    ])
    def test_derived_arrays_keep_regions(self, m, op, expected):
        out = op(m)
        np.testing.assert_allclose(np.asarray(out), expected)
        assert names(out.row_regions) == ALL
        assert out.columns == ['a', 'b']

    # Regression HELP-4
    def test_masked_input_and_mask_argument_combine(self):
        data = np.ma.masked_invalid([[np.nan, 1.], [2., 3.]])
        mask = [[False, False], [False, True]]
        m = RegionScoreMatrix(data, row_regions=regions()[:2], columns=['a', 'b'], mask=mask)
        np.testing.assert_array_equal(np.ma.getmaskarray(m), [[True, False], [False, True]])

    # Regression HELP-5
    def test_pickle_keeps_mask(self, m):
        m[1, 0] = np.ma.masked
        p = pickle.loads(pickle.dumps(m))
        assert np.ma.getmaskarray(p)[1, 0]
        assert np.ma.getmaskarray(p).sum() == 1
        np.testing.assert_array_equal(np.asarray(p['chr2']), DATA[3:])

    # Regression HELP-7
    def test_setitem_region_and_column(self, m):
        m['chr1:1001-2000', 1] = 99.
        assert m[1, 1] == 99.
        assert np.asarray(m).sum() == DATA.sum() - DATA[1, 1] + 99.

    # Regression HELP-7
    def test_setitem_region_masked(self, m):
        m['chr2'] = np.ma.masked
        np.testing.assert_array_equal(np.ma.getmaskarray(m)[:, 0], [False, False, False, True, True])

    # Regression HELP-7
    def test_setitem_unknown_region(self, m):
        with pytest.raises(ValueError, match='not found'):
            m['chr3'] = 1.

    # Regression HELP-1
    def test_region_key_after_copy_and_arithmetic(self, m):
        np.testing.assert_array_equal(np.asarray(m.copy()['chr2']), DATA[3:])
        np.testing.assert_array_equal(np.asarray((m * 2)['chr1:1-1000']), DATA[:1] * 2)


class TestDerivedArrays:
    def test_transpose_drops_regions(self, m):
        t = m.T
        np.testing.assert_array_equal(np.asarray(t), DATA.T)
        assert t.row_regions is None and t.columns is None
        assert m.transpose().row_regions is None

    def test_square_transpose_drops_regions(self):
        m = RegionScoreMatrix(np.arange(4.).reshape(2, 2), row_regions=regions()[:2], columns=['a', 'b'])
        assert m.T.row_regions is None

    def test_reductions_drop_regions(self, m):
        for out in (m.mean(axis=0), m.mean(axis=1), m.sum(axis=0)):
            assert out.row_regions is None
            assert out.columns is None
        assert m.sum() == DATA.sum()

    def test_reshape_drops_regions(self, m):
        out = m.reshape(2, 5)
        assert out.row_regions is None and out.columns is None

    def test_boolean_matrix_key(self, m):
        out = m[np.asarray(m) > 5]
        np.testing.assert_array_equal(np.asarray(out), [6., 7., 8., 9.])
        assert out.row_regions is None and out.columns is None

    def test_regions_are_not_shared_by_reference(self):
        rs = regions()
        m = RegionScoreMatrix(DATA, row_regions=rs, columns=['a', 'b'])
        rs.pop()
        assert len(m.row_regions) == 5

    def test_trees_built_lazily(self, m):
        out = m[1:4]
        assert out._row_trees is None
        assert sorted(i.data for i in out._row_region_trees['chr1']) == [0, 1]
        assert out._row_trees is not None


class TestVectors:
    """1D matrices: single rows (entries are columns) and single columns (entries are regions)."""

    def test_column_vector_region_key(self, m):
        col = m[:, 1]
        out = col['chr1:1001-3000']
        np.testing.assert_array_equal(np.asarray(out), [3., 5.])
        assert names(out.row_regions) == ALL[1:3]
        assert out.columns == ['b']

    def test_column_vector_tuple_key(self, m):
        out = m[:, 0][('chr2',)]
        np.testing.assert_array_equal(np.asarray(out), [6., 8.])

    def test_column_vector_fancy_key(self, m):
        out = m[:, 0][[0, 4]]
        np.testing.assert_array_equal(np.asarray(out), [0., 8.])
        assert names(out.row_regions) == [ALL[0], ALL[4]]

    def test_row_vector_slices_columns(self, m):
        row = m[3]
        out = row[1:]
        np.testing.assert_array_equal(np.asarray(out), [7.])
        assert out.columns == ['b']
        assert names(out.row_regions) == [ALL[3]]
        assert row[0] == 6.

    def test_row_vector_region_key(self, m):
        with pytest.raises(ValueError, match='not regions'):
            m[3]['chr2']

    def test_row_vector_setitem(self, m):
        row = m[3]
        row[1] = -1.
        assert row[1] == -1.
        with pytest.raises(ValueError, match='not regions'):
            row['chr2'] = 0.

    def test_column_vector_setitem_region(self):
        v = RegionScoreMatrix(np.arange(5.), row_regions=regions())
        v['chr2'] = 0.
        np.testing.assert_array_equal(np.asarray(v), [0., 1., 2., 0., 0.])

    def test_vector_without_metadata(self):
        v = RegionScoreMatrix(np.arange(3.))
        out = v[1:]
        assert out.row_regions is None and out.columns is None
        with pytest.raises(ValueError, match='not regions'):
            v['chr1']

    def test_vector_tuple_key_drops_metadata(self, m):
        out = m[:, 0][..., None]
        assert out.shape == (5, 1)
        assert out.row_regions is None

    def test_row_vector_arithmetic_keeps_metadata(self, m):
        out = m[3] * 2
        np.testing.assert_array_equal(np.asarray(out), [12., 14.])
        assert names(out.row_regions) == [ALL[3]]
        assert out.columns == ['a', 'b']
        assert out[1] == 14.

    def test_fit(self):
        from fanc.architecture.helpers import _fit
        assert _fit(None, 2) is None
        assert _fit([1, 2], 2) == [1, 2]
        assert _fit([1], 2) is None
