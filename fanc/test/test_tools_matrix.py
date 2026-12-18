"""
Tests for fanc/tools/matrix.py: removal and restoration of sparse rows
(ICE balancing in hic.py), symmetry check, sliding-window functions
(insulation normalisation and boundary calling in domains.py), diagonal
indices and trimmed statistics.

Regression tests for bugs found in the tools audit carry a
``# Regression TOOL-n`` comment (see AUDIT.md, section 10).
"""
import numpy as np
import pytest
from scipy.stats import trim_mean
from scipy.stats.mstats import gmean

from fanc.tools.matrix import (remove_sparse_rows, restore_sparse_rows, is_symmetric,
                               apply_sliding_func, delta_window, kth_diag_indices,
                               trim_stats, nangmean)


class TestSparseRows:
    def test_remove_min(self):
        m = np.array([[1., 0, 2], [0, 0, 0], [2, 0, 3]])
        removed, ixs = remove_sparse_rows(m)
        assert list(ixs) == [1]
        assert np.array_equal(removed, [[1, 2], [2, 3]])

    def test_remove_cutoff(self):
        m = np.array([[5., 1, 1], [1, 1, 0], [1, 0, 9]])
        removed, ixs = remove_sparse_rows(m, cutoff=2)
        assert list(ixs) == [1]
        removed, ixs = remove_sparse_rows(m, cutoff=0)
        assert list(ixs) == []
        assert np.array_equal(removed, m)

    def test_restore_single(self):
        m = np.array([[1., 2], [3, 4]])
        res = restore_sparse_rows(m, [[0, 2]])
        expected = np.zeros((4, 4))
        expected[np.ix_([1, 3], [1, 3])] = m
        assert np.array_equal(res, expected)

    def test_restore_vector(self):
        # original 5 entries: round 1 removes index 1, round 2 removes
        # indices 0 and 2 of the remaining [0, 2, 3, 4] -> originals 0, 3;
        # the values belong to originals 2 and 4
        res = restore_sparse_rows(np.array([1., 2]), [[1], [0, 2]])
        assert np.array_equal(res, [0, 0, 1, 0, 2])

    @pytest.mark.parametrize('seed', range(5))
    def test_round_trip_brute_force(self, seed):
        rng = np.random.default_rng(seed)
        for _ in range(60):
            n = int(rng.integers(1, 15))
            remaining = np.arange(n)
            sets = []
            for _ in range(int(rng.integers(1, 4))):
                k = int(rng.integers(0, len(remaining) + 1))
                idx = np.sort(rng.choice(len(remaining), size=k, replace=False))
                sets.append(list(idx))
                remaining = np.delete(remaining, idx)
            values = remaining.astype(float) + 1
            expected = np.zeros(n)
            expected[remaining] = values
            assert np.array_equal(restore_sparse_rows(values, sets), expected)

            mat = np.outer(values, values)
            expected_m = np.zeros((n, n))
            expected_m[np.ix_(remaining, remaining)] = mat
            assert np.array_equal(restore_sparse_rows(mat, sets), expected_m)

    def test_remove_restore_iterative(self):
        rng = np.random.default_rng(1)
        m = rng.random((8, 8))
        m = m + m.T
        m[3, :] = m[:, 3] = 0
        m[6, :] = m[:, 6] = 0
        sets = []
        reduced, ixs = remove_sparse_rows(m, cutoff=0)
        sets.append(ixs)
        reduced, ixs = remove_sparse_rows(reduced)
        sets.append(ixs)
        restored = restore_sparse_rows(reduced, sets)
        removed_rows = np.all(restored == 0, axis=1)
        assert removed_rows.sum() == 3
        assert np.array_equal(restored[~removed_rows][:, ~removed_rows], reduced)
        assert np.array_equal(restored[np.ix_(~removed_rows, ~removed_rows)],
                              m[np.ix_(~removed_rows, ~removed_rows)])


class TestIsSymmetric:
    def test_symmetric(self):
        m = np.array([[1., 2], [2, 3]])
        assert is_symmetric(m)
        assert is_symmetric(m + np.array([[0, 1e-12], [0, 0]]))

    def test_not_symmetric(self):
        assert not is_symmetric(np.array([[1., 2], [2.1, 3]]))
        assert is_symmetric(np.array([[1., 2], [2.1, 3]]), tol=0.2)


def _sliding_reference(a, window, func):
    out = []
    for i in range(len(a)):
        w = a[max(0, i - window):i + window + 1]
        out.append(func(w[~np.isnan(w)]))
    return np.array(out, dtype=float)


class TestApplySlidingFunc:
    def test_mean(self):
        a = np.array([1., 2, 3, 4, 5])
        assert np.allclose(apply_sliding_func(a, 1), [1.5, 2, 3, 4, 4.5])

    def test_nan_ignored(self):
        a = np.array([1., np.nan, 3, np.nan, 5, 6])
        res = apply_sliding_func(a, 1, func=np.mean)
        assert np.allclose(res, _sliding_reference(a, 1, np.mean))
        assert np.allclose(res, [1, 2, 3, 4, 5.5, 5.5])

    @pytest.mark.parametrize('window', [0, 1, 3, 10])
    def test_random(self, window):
        rng = np.random.default_rng(window)
        a = rng.random(30)
        a[rng.random(30) < 0.2] = np.nan
        assert np.allclose(apply_sliding_func(a, window, func=np.median),
                           _sliding_reference(a, window, np.median), equal_nan=True)

    def test_masked_default(self):
        a = np.ma.MaskedArray([1., 100, 3], mask=[False, True, False])
        assert np.allclose(apply_sliding_func(a, 1), [1, 2, 3])


def _delta_reference(x, window, mask_thresh=0.5, ignore_mask=False):
    x = np.ma.masked_invalid(np.ma.asarray(x, dtype=float))
    n = len(x)
    out = np.full(n, np.nan)
    for i in range(window, n - window):
        down = x[i + 1:i + window + 1]
        up = x[i - window:i]
        if not ignore_mask and (np.ma.count_masked(down) > window * mask_thresh or
                                np.ma.count_masked(up) > window * mask_thresh):
            continue
        out[i] = np.ma.mean(down - x[i]) - np.ma.mean(up - x[i])
    return out


class TestDeltaWindow:
    def test_linear(self):
        x = np.arange(10, dtype=float)
        d = delta_window(x, 2)
        assert np.all(np.isnan(d[:2])) and np.all(np.isnan(d[-2:]))
        assert np.allclose(d[2:-2], 3.0)  # mean(+1.5) - mean(-1.5)

    @pytest.mark.parametrize('window', [1, 2, 4])
    def test_random_with_nan(self, window):
        rng = np.random.default_rng(window)
        x = rng.normal(size=40)
        x[rng.random(40) < 0.2] = np.nan
        d = delta_window(x.copy(), window)
        assert np.allclose(d, _delta_reference(x, window), equal_nan=True)

    def test_ignore_mask_and_threshold(self):
        x = np.array([1., np.nan, np.nan, 4, 5, 6, 7])
        assert np.allclose(delta_window(x.copy(), 2, ignore_mask=True),
                           _delta_reference(x, 2, ignore_mask=True), equal_nan=True)
        assert np.allclose(delta_window(x.copy(), 2, mask_thresh=1.0),
                           _delta_reference(x, 2, mask_thresh=1.0), equal_nan=True)
        assert np.isnan(delta_window(x.copy(), 2)[3])

    def test_masked_input(self):
        x = np.ma.MaskedArray([1., 2, 99, 4, 5], mask=[False, False, True, False, False])
        d = delta_window(x, 1)
        assert np.isnan(d[1]) and np.isnan(d[3])  # masked neighbour > window * mask_thresh
        assert np.allclose(d, _delta_reference(np.ma.MaskedArray([1., 2, 99, 4, 5],
                                                                 mask=[0, 0, 1, 0, 0]), 1),
                           equal_nan=True)

    # Regression TOOL-25: delta_window masks non-finite values in the caller's array in place
    def test_input_mask_unchanged(self):
        x = np.ma.MaskedArray([1., np.nan, 3, 4, 5], mask=[False] * 5)
        delta_window(x, 1)
        assert not x.mask.any()


class TestKthDiagIndices:
    @pytest.mark.parametrize('k', [-5, -3, -1, 0, 1, 2, 4, 5])
    def test_indices(self, k):
        m = np.arange(25).reshape(5, 5)
        rows, cols = kth_diag_indices(5, k)
        assert np.array_equal(m[rows, cols], np.diagonal(m, k))


class TestTrimStats:
    @pytest.mark.parametrize('proportion', [0, 0.1, 0.2, 0.25, 0.49])
    def test_trim_mean(self, proportion):
        rng = np.random.default_rng(3)
        a = rng.normal(size=41)
        assert np.isclose(trim_stats(a, proportion), trim_mean(a, proportion))

    def test_custom_stat(self):
        a = np.array([5., 1, 100, 3, 2, -50])
        assert trim_stats(a, 0.2, stat=np.median) == np.median([1, 2, 3, 5])

    def test_too_much(self):
        with pytest.raises(ValueError):
            trim_stats(np.arange(10), 0.5)

    # Regression TOOL-22: trim_stats trims with len(s) and applies stat to all axes
    def test_axis_1(self):
        a = np.arange(20, dtype=float).reshape(2, 10)
        assert np.allclose(trim_stats(a, 0.1, axis=1), trim_mean(a, 0.1, axis=1))


class TestNangmean:
    def test_ignores_non_finite(self):
        a = np.array([1., 4, np.nan, np.inf, 16])
        assert np.isclose(nangmean(a), gmean([1, 4, 16]))

    # Regression TOOL-22: nangmean flattens the array, so axis has no effect
    def test_axis(self):
        a = np.array([[1., 4], [2, 8]])
        assert np.allclose(nangmean(a, axis=1), [2, 4])
