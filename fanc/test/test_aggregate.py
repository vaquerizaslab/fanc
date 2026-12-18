"""
Tests for fanc/architecture/aggregate.py: aggregate matrices around region
centres, variable-size regions and region pairs, TAD and loop strength,
and the AggregateMatrix storage class.

Submatrices are checked against brute-force observed/expected references
computed from small synthetic Hi-C matrices.

Regression tests for the aggregate audit name their audit ID (AGG-n, see
AUDIT.md) in a comment.
"""
import os

import numpy as np
import pytest
from genomic_regions import GenomicRegion

import fanc
import fanc.architecture.aggregate as agg
from fanc.architecture.aggregate import (AggregateMatrix, extract_submatrices,
                                         _rescale_oe_matrix, tad_strength,
                                         loop_strength, loop_strength_by_region_pair,
                                         aggregate_tads, aggregate_boundaries,
                                         aggregate_loops, contact_directionality_bias)
from fanc.hic import Hic
from fanc.matrix import Edge

B = 1000


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def toeplitz_weight(i, j):
    """Depends only on the distance from the diagonal: O/E is exactly 1."""
    return 100.0 / (1 + j - i)


def patterned_weight(i, j):
    """Irregular, deterministic weight (not symmetric under flipping)."""
    return float((i * 7 + j * 13) % 17 + 1) / (1 + j - i)


def tad_weight(i, j, size=10):
    """Blocks of `size` bins with 10x enriched contacts inside."""
    return (10.0 if i // size == j // size else 1.0) / (1 + j - i)


def make_hic(spec=(('chr1', 40),), weight=toeplitz_weight, skip=(), zero=(),
             inter=None, **kwargs):
    """
    In-memory Hic with bin size B.

    :param skip: global bin indices without any contacts (unmappable)
    :param zero: set of (i, j) global index pairs without a contact
    :param inter: if not None, weight of every inter-chromosomal contact
    """
    hic = Hic(**kwargs)
    regions = []
    for chromosome, n in spec:
        regions += [GenomicRegion(chromosome=chromosome, start=i * B + 1, end=(i + 1) * B)
                    for i in range(n)]
    hic.add_regions(regions)

    edges = []
    offset = 0
    offsets = []
    for _, n in spec:
        offsets.append((offset, n))
        for i in range(n):
            for j in range(i, n):
                gi, gj = offset + i, offset + j
                if gi in skip or gj in skip or (gi, gj) in zero:
                    continue
                edges.append(Edge(gi, gj, weight=weight(i, j)))
        offset += n

    if inter is not None:
        for a in range(len(offsets)):
            for b in range(a + 1, len(offsets)):
                oa, na = offsets[a]
                ob, nb = offsets[b]
                for i in range(oa, oa + na):
                    for j in range(ob, ob + nb):
                        if i not in skip and j not in skip:
                            edges.append(Edge(i, j, weight=inter))
    hic.add_edges(edges)
    return hic


def region(chromosome, first_bin, last_bin=None, strand=None):
    """Region covering bins first_bin..last_bin (inclusive)."""
    if last_bin is None:
        last_bin = first_bin
    return GenomicRegion(chromosome=chromosome, start=first_bin * B + 1,
                         end=(last_bin + 1) * B, strand=strand)


def ref_oe(hic, chromosome, rows, cols, log=True, norm=True):
    """Brute-force O/E (optionally log2) of an intra-chromosomal submatrix.

    rows/cols are chromosome-local bin index ranges."""
    m = np.array(hic.matrix((chromosome, chromosome), norm=norm, mask=False), dtype=float)
    _, intra, _ = hic.expected_values(norm=norm)
    e = np.asarray(intra[chromosome])
    out = np.empty((len(rows), len(cols)))
    for a, i in enumerate(rows):
        for b, j in enumerate(cols):
            out[a, b] = m[i, j] / e[abs(i - j)]
    if log:
        with np.errstate(divide='ignore'):
            out = np.log2(out)
    return out


def ref_tad_strength(hic, chromosome, first_bin, last_bin):
    """TAD strength: mean O/E inside the TAD over the mean of the mean O/E
    between the TAD and its up- and downstream flank of equal size (log2)."""
    length = last_bin - first_bin + 1
    bins = range(first_bin - length, last_bin + length + 1)
    m = ref_oe(hic, chromosome, bins, bins, log=False)
    up = slice(0, length)
    tad = slice(length, 2 * length)
    down = slice(2 * length, 3 * length)
    return np.log2(m[tad, tad].mean() / ((m[up, tad].mean() + m[down, tad].mean()) / 2))


def dense(m):
    """Aggregate matrix with NaN where nothing was aggregated."""
    return np.asarray(m, dtype=float)


@pytest.fixture
def hic():
    h = make_hic(weight=patterned_weight)
    yield h
    h.close()


@pytest.fixture
def toeplitz():
    h = make_hic()
    yield h
    h.close()


@pytest.fixture
def unmappable():
    """Toeplitz Hic where bin 20 has no contacts."""
    h = make_hic(skip=(20,))
    yield h
    h.close()


# ---------------------------------------------------------------------------
# extract_submatrices
# ---------------------------------------------------------------------------

class TestExtractSubmatrices:
    def test_oe_log_matches_reference(self, hic):
        pairs = [(region('chr1', 5, 9), region('chr1', 5, 9)),
                 (region('chr1', 10, 12), region('chr1', 20, 25))]
        result = list(extract_submatrices(hic, pairs, oe=True, log=True))
        assert [p for p, _ in result] == pairs
        np.testing.assert_allclose(result[0][1], ref_oe(hic, 'chr1', range(5, 10), range(5, 10)))
        np.testing.assert_allclose(result[1][1], ref_oe(hic, 'chr1', range(10, 13), range(20, 26)))

    def test_oe_linear_matches_reference(self, hic):
        pairs = [(region('chr1', 10, 12), region('chr1', 20, 25))]
        (_, m), = extract_submatrices(hic, pairs, oe=True, log=False)
        np.testing.assert_allclose(m, ref_oe(hic, 'chr1', range(10, 13), range(20, 26), log=False))

    def test_plain_matrix(self, hic):
        pairs = [(region('chr1', 10, 12), region('chr1', 20, 25))]
        (_, m), = extract_submatrices(hic, pairs, oe=False, log=False)
        full = np.array(hic.matrix(('chr1', 'chr1')))
        np.testing.assert_allclose(m, full[10:13, 20:26])

    @pytest.mark.parametrize('oe', [True, False])
    def test_no_cache_equals_cache(self, oe):
        h = make_hic(spec=(('chr1', 20), ('chr2', 20)), weight=patterned_weight, inter=2.)
        pairs = [(region('chr2', 3, 6), region('chr2', 8, 12)),
                 (region('chr1', 3, 6), region('chr2', 8, 12)),
                 (region('chr1', 1, 4), region('chr1', 1, 4))]
        cached = list(extract_submatrices(h, pairs, oe=oe, cache=True))
        uncached = list(extract_submatrices(h, pairs, oe=oe, cache=False))
        for (p1, m1), (p2, m2) in zip(cached, uncached):
            assert p1 == p2
            np.testing.assert_allclose(m1, m2)
        h.close()

    def test_inter_chromosomal_oe(self):
        h = make_hic(spec=(('chr1', 20), ('chr2', 20)), inter=2.)
        _, _, inter_expected = h.expected_values()
        (_, m), = extract_submatrices(h, [(region('chr1', 3, 6), region('chr2', 8, 12))],
                                      oe=True, log=False)
        assert m.shape == (4, 5)
        np.testing.assert_allclose(m, 2. / inter_expected)
        h.close()

    def test_order_and_invalid(self):
        h = make_hic(spec=(('chr1', 20), ('chr2', 20)))
        pairs = [(region('chr2', 1, 2), region('chr2', 1, 2)),
                 (GenomicRegion('chr1', 0, 1000), region('chr1', 0)),  # start < 1
                 (region('chr1', 1, 2), region('chr1', 1, 2)),
                 (region('chr1', 18, 20), region('chr1', 1)),  # past chromosome end
                 (region('chrX', 1), region('chrX', 1)),  # unknown chromosome
                 (None, None),
                 (region('chr1', 3), region('chr1', 4, 25))]  # second region invalid
        result = list(extract_submatrices(h, pairs, keep_invalid=True))
        assert [p for p, _ in result] == pairs
        assert [m is None for _, m in result] == [False, True, False, True, True, True, True]

        valid = list(extract_submatrices(h, pairs, keep_invalid=False))
        assert [p for p, _ in valid] == [pairs[0], pairs[2]]
        h.close()

    def test_mask_inf(self, unmappable):
        pair = [(region('chr1', 18, 22), region('chr1', 18, 22))]
        (_, m), = extract_submatrices(unmappable, pair, oe=True, log=True, mask_inf=True)
        assert m.mask[2].all() and m.mask[:, 2].all()
        assert not np.isinf(np.ma.compressed(m)).any()
        np.testing.assert_allclose(np.ma.compressed(m), 0.)

    def test_zero_contacts_masked_in_log_mode(self):
        h = make_hic(zero={(10, 12)})
        (_, m), = extract_submatrices(h, [(region('chr1', 10), region('chr1', 12))],
                                      oe=True, log=True)
        assert m.mask[0, 0]
        h.close()

    @pytest.mark.parametrize('log', [True, False])
    def test_zero_expected_is_masked(self, log):
        # distance 39 only has one pair, which has no contact: expected is 0,
        # masked division leaves the pixel masked (not NaN)
        h = make_hic(zero={(0, 39)})
        pair = [(region('chr1', 0), region('chr1', 39))]
        (_, m), = extract_submatrices(h, pair, oe=True, log=log)
        assert m.mask[0, 0]
        h.close()

    @pytest.mark.parametrize('strand, flipped', [('-', True), ('+', False), (None, False)])
    def test_orient_strand(self, hic, strand, flipped):
        r = region('chr1', 10, 14, strand=strand)
        (_, m), = extract_submatrices(hic, [(r, r)], oe=True, log=True, orient_strand=True)
        ref = ref_oe(hic, 'chr1', range(10, 15), range(10, 15))
        if flipped:
            ref = ref[::-1, ::-1]
        np.testing.assert_allclose(m, ref)

    def test_orient_strand_needs_both_reverse(self, hic):
        r1 = region('chr1', 10, 12, strand='-')
        r2 = region('chr1', 20, 22, strand='+')
        (_, m), = extract_submatrices(hic, [(r1, r2)], oe=True, log=True, orient_strand=True)
        np.testing.assert_allclose(m, ref_oe(hic, 'chr1', range(10, 13), range(20, 23)))

    # Regression AGG-10: log is only applied in the O/E branch
    def test_log_without_oe(self, hic):
        pair = [(region('chr1', 10, 12), region('chr1', 20, 22))]
        (_, m), = extract_submatrices(hic, pair, oe=False, log=True)
        full = np.array(hic.matrix(('chr1', 'chr1')))
        np.testing.assert_allclose(m, np.log2(full[10:13, 20:23]))

    # Regression AGG-11: expected values always come from the normalised matrix, also with norm=False
    def test_oe_norm_false_uses_raw_expected(self):
        h = make_hic()
        h.region_data('bias', np.linspace(0.5, 2., 40))
        pair = [(region('chr1', 10, 12), region('chr1', 20, 22))]
        (_, m), = extract_submatrices(h, pair, oe=True, log=False, norm=False)
        # raw counts are a Toeplitz matrix, so raw O/E is exactly 1
        np.testing.assert_allclose(m, 1.)
        h.close()

    def test_oe_norm_true_with_bias(self):
        h = make_hic()
        h.region_data('bias', np.linspace(0.5, 2., 40))
        pair = [(region('chr1', 10, 12), region('chr1', 20, 22))]
        (_, m), = extract_submatrices(h, pair, oe=True, log=False)
        np.testing.assert_allclose(m, ref_oe(h, 'chr1', range(10, 13), range(20, 23), log=False))
        h.close()


# ---------------------------------------------------------------------------
# AggregateMatrix storage
# ---------------------------------------------------------------------------

class TestAggregateMatrixStorage:
    def test_round_trip(self, tmpdir, unmappable):
        file_name = str(tmpdir.join('test.agg'))
        regions = [region('chr1', 20, strand='+'), region('chr1', 10, strand='-')]
        am = AggregateMatrix.from_center(unmappable, regions, window=4 * B, file_name=file_name)
        m = am.matrix()
        pairs = am.region_pairs()
        components = am.components()
        am.close()

        loaded = fanc.load(file_name)
        assert isinstance(loaded, AggregateMatrix)
        np.testing.assert_allclose(loaded.matrix(), m)
        assert loaded.region_pairs() == pairs
        assert [r1.strand for r1, _ in loaded.region_pairs()] == [1, -1]
        loaded_components = loaded.components()
        assert len(loaded_components) == len(components) == 2
        for c1, c2 in zip(components, loaded_components):
            np.testing.assert_array_equal(c1.mask, c2.mask)
            np.testing.assert_allclose(c1.filled(0), c2.filled(0))
        assert loaded_components[0].mask.sum() == 9
        loaded.close()

    def test_setters_replace(self):
        am = AggregateMatrix()
        am.matrix(np.ones((2, 2)))
        np.testing.assert_array_equal(am.matrix(np.zeros((3, 3))), np.zeros((3, 3)))
        r = GenomicRegion('chr1', 1, 10)
        am.region_pairs([(r, r)])
        pairs = am.region_pairs([(r, GenomicRegion('chr2', 5, 6, strand='-'))])
        assert len(pairs) == 1
        assert pairs[0][1].chromosome == 'chr2' and pairs[0][1].strand == -1
        assert not pairs[0][0].is_reverse()  # None is stored as 0
        am.components([np.ones((2, 2))])
        comps = am.components([np.ma.masked_array(np.ones((2, 2)), mask=[[True, False], [False, False]]),
                               None, np.arange(4.).reshape(2, 2)])
        assert len(comps) == 3
        assert comps[0].mask[0, 0] and not comps[0].mask[1, 1]
        assert comps[1] is None
        np.testing.assert_array_equal(comps[2], np.arange(4.).reshape(2, 2))
        assert not np.ma.is_masked(comps[2])
        am.close()

    def test_empty_components(self, toeplitz):
        am = AggregateMatrix.from_center(toeplitz, [region('chr1', 20)], window=4 * B,
                                         keep_components=False)
        assert am.components() == []
        assert len(am.region_pairs()) == 1
        am.close()

    # Regression AGG-17: a genuine (1,) NaN component is read back as None
    def test_single_nan_component(self):
        am = AggregateMatrix()
        comps = am.components([np.array([np.nan]), None])
        assert comps[0] is not None and np.isnan(comps[0][0])
        assert comps[1] is None
        am.close()

    def test_components_without_invalid_marker(self):
        # files written before the marker store invalid components as a single NaN
        am = AggregateMatrix()
        am.components([np.array([np.nan]), np.ones(2)])
        group = am.file.get_node(am._group, 'components')
        del group._v_attrs.invalid_marker
        comps = am.components()
        assert comps[0] is None
        np.testing.assert_array_equal(comps[1], np.ones(2))
        am.close()

    def test_none_region_pairs(self, tmpdir):
        file_name = str(tmpdir.join('none.agg'))
        am = AggregateMatrix(file_name=file_name, mode='w')
        r = GenomicRegion('chr1', 1, 10, strand='-')
        am.region_pairs([(None, None), (r, r)])
        am.close()
        with fanc.load(file_name) as loaded:
            pairs = loaded.region_pairs()
        assert pairs[0] == (None, None)
        assert pairs[1] == (r, r) and pairs[1][0].strand == -1


# ---------------------------------------------------------------------------
# AggregateMatrix.from_center
# ---------------------------------------------------------------------------

class TestFromCenter:
    def test_matches_reference(self, hic):
        regions = [region('chr1', 10), region('chr1', 20), region('chr1', 25, 27)]
        am = AggregateMatrix.from_center(hic, regions, window=6 * B)
        refs = [ref_oe(hic, 'chr1', range(c - 3, c + 4), range(c - 3, c + 4)) for c in (10, 20, 26)]
        np.testing.assert_allclose(am.matrix(), np.mean(refs, axis=0), rtol=1e-5)
        assert am.matrix().shape == (7, 7)
        for c, ref in zip(am.components(), refs):
            np.testing.assert_allclose(c, ref, rtol=1e-5)
        am.close()

    def test_toeplitz_log_oe_is_zero(self, toeplitz):
        am = AggregateMatrix.from_center(toeplitz, [region('chr1', 10), region('chr1', 20)],
                                         window=4 * B)
        np.testing.assert_allclose(am.matrix(), 0, atol=1e-6)
        am.close()

    def test_regions_near_ends_are_dropped(self, toeplitz):
        regions = [region('chr1', 1), region('chr1', 20), region('chr1', 39)]
        am = AggregateMatrix.from_center(toeplitz, regions, window=10 * B)
        pairs = am.region_pairs()
        assert len(pairs) == 1 and len(am.components()) == 1
        # window snapped to whole bins around the viewpoint bin
        assert (pairs[0][0].start, pairs[0][0].end) == (15 * B + 1, 26 * B)
        am.close()

    def test_window_up_to_short_last_bin(self):
        # the last bin of chr1 is 500bp long: a window ending in it is valid
        h = Hic()
        h.add_regions([region('chr1', i) for i in range(9)] +
                      [GenomicRegion('chr1', 9 * B + 1, 9 * B + 500)])
        h.add_edges([Edge(i, j, weight=toeplitz_weight(i, j)) for i in range(10) for j in range(i, 10)])
        am = AggregateMatrix.from_center(h, [region('chr1', 7), region('chr1', 8)], window=4 * B,
                                         keep_invalid=True)
        assert am.region_pairs()[0][0] == GenomicRegion('chr1', 5 * B + 1, 9 * B + 500)
        assert am.components()[0].shape == (5, 5)
        assert am.components()[1] is None
        h.close()

    def test_viewpoint_outside_matrix(self, toeplitz):
        regions = [region('chrX', 20), region('chr1', 20)]
        am = AggregateMatrix.from_center(toeplitz, regions, window=2 * B, keep_invalid=True)
        assert am.region_pairs()[0] == (None, None)
        assert am.components()[0] is None
        am.close()

    @pytest.mark.parametrize('viewpoint, strand, viewpoint_bin', [
        ('center', None, 22),
        ('start', None, 20),
        ('end', None, 24),
        ('five_prime', '+', 20),
        ('five_prime', '-', 24),
        ('three_prime', '+', 24),
        ('three_prime', '-', 20),
    ])
    def test_region_viewpoint(self, hic, viewpoint, strand, viewpoint_bin):
        am = AggregateMatrix.from_center(hic, [region('chr1', 20, 24, strand=strand)],
                                         window=4 * B, region_viewpoint=viewpoint)
        (r1, r2), = am.region_pairs()
        assert r1 == r2
        assert (r1.start, r1.end) == ((viewpoint_bin - 2) * B + 1, (viewpoint_bin + 3) * B)
        assert r1.is_reverse() == (strand == '-')
        bins = range(viewpoint_bin - 2, viewpoint_bin + 3)
        np.testing.assert_allclose(am.matrix(), ref_oe(hic, 'chr1', bins, bins), rtol=1e-5)
        am.close()

    def test_rescale(self, hic):
        regions = [region('chr1', 10), region('chr1', 20)]
        plain = AggregateMatrix.from_center(hic, regions, window=4 * B, log=False)
        rescaled = AggregateMatrix.from_center(hic, regions, window=4 * B, log=False,
                                               rescale=True, scaling_exponent=-0.5)
        np.testing.assert_allclose(rescaled.matrix(),
                                   _rescale_oe_matrix(plain.matrix(), B, scaling_exponent=-0.5),
                                   rtol=1e-5)
        plain.close()
        rescaled.close()

    def test_orient_strand(self, hic):
        fwd = AggregateMatrix.from_center(hic, [region('chr1', 20, strand='+')], window=4 * B,
                                          orient_strand=True)
        rev = AggregateMatrix.from_center(hic, [region('chr1', 20, strand='-')], window=4 * B,
                                          orient_strand=True)
        np.testing.assert_allclose(rev.matrix(), fwd.matrix()[::-1, ::-1])
        fwd.close()
        rev.close()

    def test_unmasked_aggregate_is_mean_of_components(self, hic):
        am = AggregateMatrix.from_center(hic, [region('chr1', 10), region('chr1', 20)],
                                         window=4 * B)
        stacked = np.ma.stack(am.components())
        np.testing.assert_allclose(am.matrix(), stacked.mean(axis=0).filled(np.nan), rtol=1e-5)
        am.close()

    # Regression AGG-1: masked pixels add their underlying data (1.0 in log O/E mode) to the aggregate sum
    def test_masked_unmappable_pixels_are_ignored(self, unmappable):
        am = AggregateMatrix.from_center(unmappable, [region('chr1', 20), region('chr1', 15)],
                                         window=4 * B)
        # unmasked values are all log2(1) = 0
        np.testing.assert_allclose(am.matrix(), 0, atol=1e-6)
        am.close()

    # Regression AGG-1: zero-contact pixels are masked as -inf, but add 1.0 to the sum in log O/E mode
    def test_masked_zero_pixels_are_ignored(self):
        h = make_hic(zero={(9, 11)})
        am = AggregateMatrix.from_center(h, [region('chr1', 10), region('chr1', 20)],
                                         window=2 * B)
        stacked = np.ma.stack(am.components())
        assert stacked.mask.sum() == 2  # (9, 11) and (11, 9)
        np.testing.assert_allclose(am.matrix(), stacked.mean(axis=0).filled(np.nan), atol=1e-6)
        h.close()

    def test_masked_pixels_linear_mode(self, unmappable):
        # in linear O/E mode masked data is 0, so the sum is unaffected
        am = AggregateMatrix.from_center(unmappable, [region('chr1', 20), region('chr1', 15)],
                                         window=4 * B, log=False)
        np.testing.assert_allclose(am.matrix(), 1, atol=1e-6)
        am.close()

    def test_all_masked_pixel_is_nan(self, unmappable):
        am = AggregateMatrix.from_center(unmappable, [region('chr1', 20)], window=4 * B,
                                         log=False)
        m = am.matrix()
        assert np.isnan(m[2]).all() and np.isnan(m[:, 2]).all()
        assert not np.isnan(m[0, 0])
        am.close()

    # Regression AGG-7: the number of bins depends on the region alignment when window is not a multiple of the bin size (broadcast ValueError)
    def test_window_not_multiple_of_bin_size(self, toeplitz):
        regions = [region('chr1', 20), GenomicRegion('chr1', 15001, 15500)]
        am = AggregateMatrix.from_center(toeplitz, regions, window=4500)
        assert len(am.components()) == 2
        assert [c.shape for c in am.components()] == [(5, 5), (5, 5)]
        assert am.matrix().shape == (5, 5)
        am.close()

    def test_window_as_string(self, toeplitz):
        am = AggregateMatrix.from_center(toeplitz, [region('chr1', 20)], window='4kb')
        assert am.matrix().shape == (5, 5)
        am.close()

    # Regression AGG-8: keep_invalid=True passes None into the sum (AttributeError)
    def test_keep_invalid(self, toeplitz):
        am = AggregateMatrix.from_center(toeplitz, [region('chr1', 1), region('chr1', 20)],
                                         window=10 * B, keep_invalid=True)
        assert am.components()[0] is None
        np.testing.assert_allclose(am.matrix(), 0, atol=1e-6)
        am.close()

    # Regression AGG-9: no valid regions gives TypeError (None / None) instead of a clear error
    def test_no_valid_regions(self, toeplitz):
        with pytest.raises(ValueError):
            AggregateMatrix.from_center(toeplitz, [region('chr1', 1)], window=10 * B)


# ---------------------------------------------------------------------------
# AggregateMatrix.from_regions
# ---------------------------------------------------------------------------

class TestFromRegions:
    def test_identity_resize(self, hic):
        # regions of exactly `pixels` bins with no expansion are not interpolated
        regions = [region('chr1', 5, 9), region('chr1', 20, 24)]
        am = AggregateMatrix.from_regions(hic, regions, pixels=5, relative_extension=0.,
                                          anti_aliasing=False)
        refs = [ref_oe(hic, 'chr1', range(a, a + 5), range(a, a + 5)) for a in (5, 20)]
        np.testing.assert_allclose(am.matrix(), np.mean(refs, axis=0), rtol=1e-5)
        comps = am.components()
        assert [c.shape for c in comps] == [(5, 5), (5, 5)]
        am.close()

    def test_resizes_to_pixels(self, hic):
        regions = [region('chr1', 10, 12), region('chr1', 20, 29)]
        am = AggregateMatrix.from_regions(hic, regions, pixels=12, interpolation=1)
        assert am.matrix().shape == (12, 12)
        assert [c.shape for c in am.components()] == [(9, 9), (30, 30)]
        assert am.region_pairs()[0][0] == GenomicRegion('chr1', 7 * B + 1, 16 * B)
        am.close()

    def test_absolute_extension(self, toeplitz):
        am = AggregateMatrix.from_regions(toeplitz, [region('chr1', 10, 12)], pixels=7,
                                          relative_extension=0., absolute_extension=2 * B)
        assert am.components()[0].shape == (7, 7)
        np.testing.assert_allclose(am.matrix(), 0, atol=1e-6)
        am.close()

    def test_rescale(self, hic):
        regions = [region('chr1', 10, 12), region('chr1', 20, 24)]
        kwargs = dict(pixels=6, log=False, relative_extension=0.5)
        plain = AggregateMatrix.from_regions(hic, regions, **kwargs)
        rescaled = AggregateMatrix.from_regions(hic, regions, rescale=True, **kwargs)
        np.testing.assert_allclose(rescaled.matrix(), _rescale_oe_matrix(plain.matrix(), B),
                                   rtol=1e-5)
        plain.close()
        rescaled.close()

    def test_keep_components_false(self, toeplitz):
        am = AggregateMatrix.from_regions(toeplitz, [region('chr1', 10, 12)], pixels=4,
                                          keep_components=False)
        assert am.components() == []
        am.close()

    def test_keep_invalid(self, toeplitz):
        regions = [region('chr1', 30, 39), region('chr1', 10, 14)]
        am = AggregateMatrix.from_regions(toeplitz, regions, pixels=6, keep_invalid=True)
        comps = am.components()
        assert comps[0] is None and comps[1].shape == (15, 15)
        assert len(am.region_pairs()) == 2
        np.testing.assert_allclose(am.matrix(), 0, atol=1e-6)
        am.close()

    def test_invalid_dropped_by_default(self, toeplitz):
        regions = [region('chr1', 30, 39), region('chr1', 10, 14)]
        am = AggregateMatrix.from_regions(toeplitz, regions, pixels=6)
        assert len(am.components()) == 1
        assert len(am.region_pairs()) == 1
        am.close()

    # Regression AGG-2: skimage.resize drops the mask, so masked pixels (1.0 in log O/E mode) are interpolated into the aggregate; the keep_mask branch is dead code
    def test_masked_pixels_are_ignored(self, unmappable):
        regions = [region('chr1', 18, 22), region('chr1', 5, 9)]
        am = AggregateMatrix.from_regions(unmappable, regions, pixels=5, relative_extension=0.)
        np.testing.assert_allclose(np.nan_to_num(am.matrix()), 0, atol=1e-6)
        am.close()

    # Regression AGG-5: expansion past the chromosome start is clamped to 1 (asymmetric window) instead of making the region invalid, as past the end
    def test_expansion_past_chromosome_start_is_invalid(self, toeplitz):
        am = AggregateMatrix.from_regions(toeplitz, [region('chr1', 0, 9), region('chr1', 15, 19)],
                                          pixels=6, keep_invalid=True)
        assert am.components()[0] is None
        assert am.region_pairs()[0][0].start == -10 * B + 1
        am.close()

    @pytest.mark.parametrize('interpolation, anti_aliasing', [(0, True), (1, True), (3, False)])
    def test_masked_pixels_are_ignored_when_resizing(self, unmappable, interpolation, anti_aliasing):
        regions = [region('chr1', 16, 23), region('chr1', 18, 22), region('chr1', 5, 14)]
        for keep_mask in (True, False):
            am = AggregateMatrix.from_regions(unmappable, regions, pixels=6, relative_extension=0.,
                                              interpolation=interpolation,
                                              anti_aliasing=anti_aliasing, keep_mask=keep_mask)
            m = am.matrix()
            assert not np.isnan(m).all()
            np.testing.assert_allclose(np.nan_to_num(m), 0, atol=1e-6)
            am.close()

    def test_keep_mask(self, unmappable):
        # nearest-neighbour identity resize: masked pixels stay masked either way
        am = AggregateMatrix.from_regions(unmappable, [region('chr1', 18, 22)], pixels=5,
                                          relative_extension=0., anti_aliasing=False)
        m = am.matrix()
        assert np.isnan(m[2]).all() and np.isnan(m[:, 2]).all()
        assert np.isfinite(m[0, 0])
        am.close()

    def test_no_valid_regions(self, toeplitz):
        with pytest.raises(ValueError):
            AggregateMatrix.from_regions(toeplitz, [region('chr1', 30, 39)], pixels=6)


# ---------------------------------------------------------------------------
# AggregateMatrix.from_center_pairs
# ---------------------------------------------------------------------------

class TestFromCenterPairs:
    @pytest.mark.parametrize('pixels, left, right', [(5, 2, 2), (4, 2, 1), (1, 0, 0)])
    def test_matches_reference(self, hic, pixels, left, right):
        pairs = [(region('chr1', 10), region('chr1', 30)),
                 (region('chr1', 5, 7), region('chr1', 20))]
        am = AggregateMatrix.from_center_pairs(hic, pairs, pixels=pixels)
        refs = [ref_oe(hic, 'chr1', range(a - left, a + right + 1), range(b - left, b + right + 1))
                for a, b in ((10, 30), (6, 20))]
        np.testing.assert_allclose(am.matrix(), np.mean(refs, axis=0), rtol=1e-5)
        assert am.matrix().shape == (pixels, pixels)
        (r1, r2), _ = am.region_pairs()
        assert (r1.start, r1.end) == ((10 - left) * B + 1, (11 + right) * B)
        assert (r2.start, r2.end) == ((30 - left) * B + 1, (31 + right) * B)
        am.close()

    def test_anchor_order_is_normalised(self, hic):
        a = AggregateMatrix.from_center_pairs(hic, [(region('chr1', 10), region('chr1', 30))], pixels=3)
        b = AggregateMatrix.from_center_pairs(hic, [(region('chr1', 30), region('chr1', 10))], pixels=3)
        np.testing.assert_allclose(a.matrix(), b.matrix())
        assert a.region_pairs() == b.region_pairs()
        a.close()
        b.close()

    def test_region_viewpoint(self, hic):
        pairs = [(region('chr1', 10, 14), region('chr1', 30, 34))]
        am = AggregateMatrix.from_center_pairs(hic, pairs, pixels=3, region_viewpoint='end')
        np.testing.assert_allclose(am.matrix(), ref_oe(hic, 'chr1', range(13, 16), range(33, 36)),
                                   rtol=1e-5)
        am.close()

    def test_bedpe_input(self, hic, tmpdir):
        bedpe_file = str(tmpdir.join('loops.bedpe'))
        with open(bedpe_file, 'w') as f:
            f.write('chr1\t10000\t11000\tchr1\t30000\t31000\n'
                    'chr1\t5000\t8000\tchr1\t20000\t21000\n')
        bedpe = fanc.load(bedpe_file)
        from_bedpe = AggregateMatrix.from_center_pairs(hic, bedpe, pixels=3)
        pairs = [(region('chr1', 10), region('chr1', 30)), (region('chr1', 5, 7), region('chr1', 20))]
        from_pairs = AggregateMatrix.from_center_pairs(hic, pairs, pixels=3)
        np.testing.assert_allclose(from_bedpe.matrix(), from_pairs.matrix())
        assert from_bedpe.region_pairs() == from_pairs.region_pairs()
        from_bedpe.close()
        from_pairs.close()

    def test_invalid_pairs_dropped(self, hic):
        pairs = [(region('chr1', 0), region('chr1', 30)),  # window leaves chromosome
                 (region('chrX', 10), region('chrX', 30)),  # unknown chromosome
                 (region('chr1', 10), region('chr1', 30))]
        am = AggregateMatrix.from_center_pairs(hic, pairs, pixels=3)
        assert len(am.region_pairs()) == 1
        np.testing.assert_allclose(am.matrix(), ref_oe(hic, 'chr1', range(9, 12), range(29, 32)),
                                   rtol=1e-5)
        am.close()

    def test_inter_chromosomal(self):
        h = make_hic(spec=(('chr1', 20), ('chr2', 20)), inter=3.)
        am = AggregateMatrix.from_center_pairs(h, [(region('chr2', 10), region('chr1', 5))],
                                               pixels=3, log=False)
        (r1, r2), = am.region_pairs()
        assert (r1.chromosome, r2.chromosome) == ('chr1', 'chr2')
        np.testing.assert_allclose(am.matrix(), 3. / h.expected_values()[2])
        h.close()

    # Regression AGG-6: pixels = np.round(window / bin_size) is a float, np.zeros((float, float)) raises TypeError
    def test_window(self, hic):
        am = AggregateMatrix.from_center_pairs(hic, [(region('chr1', 10), region('chr1', 30))],
                                               window=5 * B)
        assert am.matrix().shape == (5, 5)
        am.close()

    # Regression AGG-8: keep_invalid=True adds None to the sum (UFuncTypeError)
    def test_keep_invalid(self, toeplitz):
        pairs = [(region('chr1', 0), region('chr1', 30)), (region('chr1', 10), region('chr1', 30))]
        am = AggregateMatrix.from_center_pairs(toeplitz, pairs, pixels=3, keep_invalid=True)
        assert am.components()[0] is None
        assert len(am.region_pairs()) == 2
        np.testing.assert_allclose(am.matrix(), 0, atol=1e-6)
        am.close()

    def test_keep_invalid_unknown_chromosome(self, toeplitz):
        pairs = [(region('chrX', 10), region('chrX', 30)), (region('chr1', 10), region('chr1', 30))]
        am = AggregateMatrix.from_center_pairs(toeplitz, pairs, pixels=3, keep_invalid=True)
        assert am.region_pairs()[0] == (None, None)
        assert am.components()[0] is None
        am.close()

    def test_no_valid_pairs(self, toeplitz):
        with pytest.raises(ValueError):
            AggregateMatrix.from_center_pairs(toeplitz, [(region('chrX', 10), region('chrX', 30))],
                                              pixels=3)

    # Regression AGG-12: anchors are replaced by strandless bins, so orient_strand has no effect on region pairs
    def test_orient_strand(self, hic):
        fwd = AggregateMatrix.from_center_pairs(
            hic, [(region('chr1', 10, strand='+'), region('chr1', 30, strand='+'))],
            pixels=3, orient_strand=True)
        rev = AggregateMatrix.from_center_pairs(
            hic, [(region('chr1', 10, strand='-'), region('chr1', 30, strand='-'))],
            pixels=3, orient_strand=True)
        np.testing.assert_allclose(rev.matrix(), fwd.matrix()[::-1, ::-1])
        assert [r.strand for r in rev.region_pairs()[0]] == [-1, -1]
        fwd.close()
        rev.close()

    # Regression AGG-1: masked pixels add 1.0 to the sum in log O/E mode
    def test_masked_pixels_are_ignored(self, unmappable):
        pairs = [(region('chr1', 10), region('chr1', 20)), (region('chr1', 10), region('chr1', 25))]
        am = AggregateMatrix.from_center_pairs(unmappable, pairs, pixels=3)
        np.testing.assert_allclose(am.matrix(), 0, atol=1e-6)
        am.close()


# ---------------------------------------------------------------------------
# aggregation helpers
# ---------------------------------------------------------------------------

class TestAggregationHelpers:
    def test_mismatched_component_is_skipped(self):
        r = GenomicRegion('chr1', 1, 10)
        components = [((r, r), np.ma.zeros((2, 2))), ((r, r), np.ma.ones((3, 3)))]
        with pytest.warns(UserWarning):
            am, pairs, comps = agg._aggregate(components, (2, 2))
        np.testing.assert_array_equal(am, 0)
        assert len(pairs) == len(comps) == 1

    def test_masked_mean(self):
        assert np.isnan(agg._masked_mean(np.ma.masked_all((2, 2))))
        assert np.isnan(agg._masked_mean(np.full((2, 2), np.nan)))
        m = np.ma.masked_array([[1., np.nan], [np.inf, 3.]], mask=[[False, False], [False, True]])
        assert agg._masked_mean(m) == 1.


# ---------------------------------------------------------------------------
# _rescale_oe_matrix
# ---------------------------------------------------------------------------

class TestRescale:
    def test_plain(self):
        m = np.arange(9.).reshape(3, 3)
        r = _rescale_oe_matrix(m, 10, scaling_exponent=-1)
        expected = np.array([[m[i, j] / (abs(i - j) * 10 + 10) for j in range(3)] for i in range(3)])
        np.testing.assert_allclose(r, expected)

    def test_masked_entries_are_zero(self):
        m = np.ma.masked_array(np.ones((3, 3)), mask=np.eye(3, dtype=bool))
        r = _rescale_oe_matrix(m, 1, scaling_exponent=-1)
        np.testing.assert_allclose(np.diag(r), 0)
        np.testing.assert_allclose(r[0, 1], 0.5)
        np.testing.assert_allclose(r[0, 2], 1 / 3.)


# ---------------------------------------------------------------------------
# TAD strength
# ---------------------------------------------------------------------------

@pytest.fixture
def tads():
    h = make_hic(weight=tad_weight)
    yield h
    h.close()


class TestTadStrength:
    def test_components_used(self, tads):
        # thirds of each expanded component are TAD and flanks
        am = AggregateMatrix.from_regions(tads, [region('chr1', 10, 19)], pixels=9, log=False)
        assert am.components()[0].shape == (30, 30)
        am.close()

    # Regression AGG-3: the downstream flank is m[lower, upper] (contacts between the two flanks) instead of the TAD x downstream flank
    def test_matches_reference(self, tads):
        regions = [region('chr1', 10, 19), region('chr1', 20, 29)]
        strengths = tad_strength(tads, regions)
        expected = [ref_tad_strength(tads, 'chr1', 10, 19), ref_tad_strength(tads, 'chr1', 20, 29)]
        np.testing.assert_allclose(strengths, expected, rtol=1e-5)

    def test_flat_matrix_has_zero_strength(self, toeplitz):
        strengths = tad_strength(toeplitz, [region('chr1', 10, 19), region('chr1', 15, 20)])
        np.testing.assert_allclose(strengths, 0, atol=1e-6)

    def test_enriched_tads_are_positive(self, tads):
        strengths = tad_strength(tads, [region('chr1', 10, 19), region('chr1', 20, 29)])
        assert all(s > 0 for s in strengths)

    def test_aggregate_matrix_input(self, tads):
        regions = [region('chr1', 10, 19), region('chr1', 20, 29)]
        am = AggregateMatrix.from_regions(tads, regions, pixels=9, log=False)
        np.testing.assert_allclose(tad_strength(am), tad_strength(tads, regions))
        am.close()

    def test_requires_regions(self, tads):
        with pytest.raises(ValueError):
            tad_strength(tads)

    def test_keep_invalid(self, tads):
        regions = [region('chr1', 30, 39), region('chr1', 10, 19)]
        strengths = tad_strength(tads, regions, keep_invalid=True)
        assert len(strengths) == 2
        assert np.isnan(strengths[0]) and not np.isnan(strengths[1])
        assert tad_strength(tads, regions, keep_invalid=False) == strengths[1:]

    def test_ignores_aggregate_arguments(self, tads):
        regions = [region('chr1', 10, 19)]
        assert tad_strength(tads, regions, pixels=5, rescale=True, keep_components=False,
                            relative_extension=3.) == tad_strength(tads, regions)

    def test_no_flank_contacts(self):
        # no contacts between the TAD and its flanks: undefined strength
        zero = {(i, j) for i in range(0, 10) for j in range(10, 20)}
        zero |= {(i, j) for i in range(10, 20) for j in range(20, 30)}
        h = make_hic(weight=tad_weight, zero=zero)
        strength, = tad_strength(h, [region('chr1', 10, 19)])
        assert np.isnan(strength)
        h.close()

    def test_masked_pixels(self):
        # unmappable bin inside the TAD
        h = make_hic(weight=tad_weight, skip=(15,))
        strength, = tad_strength(h, [region('chr1', 10, 19)])
        assert np.isfinite(strength) and strength > 0
        h.close()

    def test_aggregate_matrix_with_invalid_components(self, tads):
        regions = [region('chr1', 30, 39), region('chr1', 10, 19)]
        am = AggregateMatrix.from_regions(tads, regions, pixels=9, log=False, keep_invalid=True)
        strengths = tad_strength(am)
        assert np.isnan(strengths[0]) and np.isfinite(strengths[1])
        assert tad_strength(am, keep_invalid=False) == strengths[1:]
        am.close()

    # Regression AGG-4: invalid TADs are dropped by default, so the list does not line up with the input regions
    def test_one_value_per_region(self, tads):
        regions = [region('chr1', 30, 39), region('chr1', 10, 19)]
        assert len(tad_strength(tads, regions)) == 2

    # Regression AGG-5: a TAD at the chromosome start gets a clamped, asymmetric window and a meaningless strength
    def test_tad_at_chromosome_start_is_invalid(self, tads):
        strengths = tad_strength(tads, [region('chr1', 0, 9)], keep_invalid=True)
        assert np.isnan(strengths[0])

    # Regression AGG-18: tad_strength leaves its AggregateMatrix open
    def test_no_intermediate_aggregate(self, tads, monkeypatch):
        created = []
        original = AggregateMatrix.__init__

        def init(self, *args, **kwargs):
            created.append(self)
            return original(self, *args, **kwargs)

        monkeypatch.setattr(AggregateMatrix, '__init__', init)
        tad_strength(tads, [region('chr1', 10, 19)])
        assert created == []


# ---------------------------------------------------------------------------
# Loop strength
# ---------------------------------------------------------------------------

class TestLoopStrength:
    def test_flat_matrix_has_zero_strength(self, toeplitz):
        loops = [(region('chr1', 10), region('chr1', 20)), (region('chr1', 15), region('chr1', 22))]
        result = list(loop_strength_by_region_pair(toeplitz, loops, pixels=3))
        assert [p for p, _ in result] == loops
        np.testing.assert_allclose([s for _, s in result], 0, atol=1e-6)
        np.testing.assert_allclose(loop_strength(toeplitz, loops, pixels=3), 0, atol=1e-6)

    def test_matches_reference(self, hic):
        # loop at (12, 20): controls (4, 12) and (20, 28)
        loop = (region('chr1', 12), region('chr1', 20))
        (_, s), = loop_strength_by_region_pair(hic, [loop], pixels=3)

        def window_mean(a, b):
            return ref_oe(hic, 'chr1', range(a - 1, a + 2), range(b - 1, b + 2), log=False).mean()

        expected = np.log2(window_mean(12, 20) / ((window_mean(4, 12) + window_mean(20, 28)) / 2))
        np.testing.assert_allclose(s, expected, rtol=1e-5)

    def test_one_control_outside(self, hic):
        def window_mean(a, b):
            return ref_oe(hic, 'chr1', range(a - 1, a + 2), range(b - 1, b + 2), log=False).mean()

        # left control at (-8, 2) is invalid
        (_, s), = loop_strength_by_region_pair(hic, [(region('chr1', 2), region('chr1', 12))], pixels=3)
        np.testing.assert_allclose(s, np.log2(window_mean(2, 12) / window_mean(12, 22)), rtol=1e-5)
        # right control at (30, 42) is invalid
        (_, s), = loop_strength_by_region_pair(hic, [(region('chr1', 20), region('chr1', 30))], pixels=3)
        np.testing.assert_allclose(s, np.log2(window_mean(20, 30) / window_mean(10, 20)), rtol=1e-5)

    def test_invalid_loops(self, toeplitz):
        loops = [(region('chr1', 2), region('chr1', 30)),  # both controls outside
                 (region('chr1', 0), region('chr1', 10)),  # loop window outside
                 (region('chr1', 10), region('chr1', 20))]
        result = list(loop_strength_by_region_pair(toeplitz, loops, pixels=3, keep_invalid=False))
        assert [p for p, _ in result] == loops[2:]
        # one value per loop by default
        result = list(loop_strength_by_region_pair(toeplitz, loops, pixels=3))
        assert [p for p, _ in result] == loops
        assert len(loop_strength(toeplitz, loops, pixels=3)) == 3
        assert np.isnan(result[0][1]) and np.isnan(result[1][1])
        assert result[2][1] == pytest.approx(0, abs=1e-6)

    def test_zero_control(self):
        # no contacts around the right control at (30, 50), left control outside
        zero = {(i, j) for i in range(29, 32) for j in range(49, 52)}
        h = make_hic(spec=(('chr1', 60),), zero=zero)
        loop = [(region('chr1', 10), region('chr1', 30))]
        assert list(loop_strength_by_region_pair(h, loop, pixels=3, keep_invalid=False)) == []
        (pair, s), = loop_strength_by_region_pair(h, loop, pixels=3)
        assert np.isnan(s)
        h.close()

    def test_bedpe_input(self, toeplitz, tmpdir):
        bedpe_file = str(tmpdir.join('loops.bedpe'))
        with open(bedpe_file, 'w') as f:
            f.write('chr1\t10000\t11000\tchr1\t20000\t21000\n')
        bedpe = fanc.load(bedpe_file)
        (pair, s), = loop_strength_by_region_pair(toeplitz, bedpe, pixels=3)
        assert pair == (region('chr1', 10), region('chr1', 20))
        assert s == pytest.approx(0, abs=1e-6)

    # Regression AGG-14: the downstream control of an inter-chromosomal loop is placed on the first anchor's chromosome
    def test_inter_chromosomal_controls(self, monkeypatch):
        h = make_hic(spec=(('chr1', 40), ('chr2', 40)), inter=1.)
        seen = []
        original = agg._loop_matrix_iterator

        def spy(hic, loop_regions, *args, **kwargs):
            seen.extend(loop_regions)
            return original(hic, loop_regions, *args, **kwargs)

        monkeypatch.setattr(agg, '_loop_matrix_iterator', spy)
        list(loop_strength_by_region_pair(h, [(region('chr1', 10), region('chr2', 20))], pixels=3))
        original_pair, left_control, right_control = seen
        assert left_control[1].chromosome == 'chr1'
        assert right_control[0].chromosome == right_control[1].chromosome == 'chr2'
        h.close()


# ---------------------------------------------------------------------------
# Legacy module functions
# ---------------------------------------------------------------------------

class TestLegacyFunctions:
    def test_aggregate_tads(self, hic):
        regions = [region('chr1', 5, 9), region('chr1', 20, 24)]
        with pytest.warns(DeprecationWarning):
            m = aggregate_tads(hic, regions, pixels=5, oe=True, log=True, anti_aliasing=False)
        am = AggregateMatrix.from_regions(hic, regions, pixels=5, interpolation=1,
                                          anti_aliasing=False)
        np.testing.assert_allclose(m, am.matrix(), rtol=1e-5)
        am.close()

    def test_aggregate_tads_rescale(self, hic):
        regions = [region('chr1', 5, 9)]
        with pytest.warns(DeprecationWarning):
            m = aggregate_tads(hic, regions, pixels=5, rescale=True, oe=True, log=False)
            plain = aggregate_tads(hic, regions, pixels=5, oe=True, log=False)
        np.testing.assert_allclose(m, _rescale_oe_matrix(plain, B), rtol=1e-5)

    # Regression AGG-13: iterates over (pair, matrix) tuples (AttributeError)
    def test_aggregate_boundaries(self, hic):
        regions = [region('chr1', 10), region('chr1', 20)]
        with pytest.warns(DeprecationWarning):
            m = aggregate_boundaries(hic, regions, window=4 * B)
        am = AggregateMatrix.from_center(hic, regions, window=4 * B, oe=False, log=False)
        np.testing.assert_allclose(m, am.matrix(), rtol=1e-5)
        am.close()

    # Regression AGG-13: iterates over (pair, matrix) tuples (ValueError)
    def test_aggregate_loops(self, hic):
        pairs = [(region('chr1', 10), region('chr1', 30))]
        with pytest.warns(DeprecationWarning):
            m = aggregate_loops(hic, pairs, pixels=3)
        am = AggregateMatrix.from_center_pairs(hic, pairs, pixels=3, oe=False, log=False)
        np.testing.assert_allclose(m, am.matrix(), rtol=1e-5)
        am.close()

    # Regression AGG-13: iterates over (pair, matrix) tuples (TypeError)
    def test_contact_directionality_bias(self, toeplitz):
        regions = [region('chr1', 20, strand='+'), region('chr1', 20, strand='-')]
        with pytest.warns(DeprecationWarning):
            d, forward, reverse = contact_directionality_bias(toeplitz, regions, distance=3 * B)
        assert d == [0, B, 2 * B, 3 * B]
        np.testing.assert_allclose(forward, 1)
        np.testing.assert_allclose(reverse, 1)


# ---------------------------------------------------------------------------
# fanc aggregate (CLI paths into this module)
# ---------------------------------------------------------------------------

def _hic_file(tmpdir, weight=toeplitz_weight, n=60):
    file_name = str(tmpdir.join('agg.hic'))
    h = make_hic(spec=(('chr1', n),), weight=weight, file_name=file_name, mode='w')
    h.close()
    return file_name


def _read(file_name):
    with open(file_name) as f:
        return [line.rstrip('\n').split('\t') for line in f]


class TestAggregateCommand:
    def test_window_matrix_and_reload(self, tmpdir):
        from fanc.commands import fanc_commands
        hic_file = _hic_file(tmpdir)
        bed = str(tmpdir.join('r.bed'))
        with open(bed, 'w') as f:
            f.write('chr1\t20000\t21000\nchr1\t30000\t31000\n')
        out = str(tmpdir.join('r.agg'))
        mat = str(tmpdir.join('r.txt'))
        fanc_commands.aggregate(['fanc', 'aggregate', hic_file, bed, out, '-w', '4kb',
                                 '-e', '-l', '-m', mat, '--keep-submatrices'])
        m = np.loadtxt(mat)
        assert m.shape == (5, 5)
        np.testing.assert_allclose(m, 0, atol=1e-6)
        with fanc.load(out) as am:
            assert len(am.components()) == 2

        mat2 = str(tmpdir.join('r2.txt'))
        fanc_commands.aggregate(['fanc', 'aggregate', out, '-m', mat2])
        np.testing.assert_allclose(np.loadtxt(mat2), m)

    def test_presets_are_exclusive(self, tmpdir):
        from fanc.commands import fanc_commands
        with pytest.raises(SystemExit):
            fanc_commands.aggregate(['fanc', 'aggregate', 'x.hic', 'x.bed', '--tads', '--loops'])

    # Regression AGG-4: the --tad-strength file zips the strengths of valid TADs with all input regions
    def test_tad_strength_file_alignment(self, tmpdir):
        from fanc.commands import fanc_commands
        hic_file = _hic_file(tmpdir, weight=tad_weight, n=40)
        bed = str(tmpdir.join('tads.bed'))
        with open(bed, 'w') as f:
            # the first TAD's expanded window leaves the chromosome
            f.write('chr1\t30000\t40000\nchr1\t10000\t20000\n')
        out = str(tmpdir.join('tad_strength.bed'))
        fanc_commands.aggregate(['fanc', 'aggregate', hic_file, bed, str(tmpdir.join('t.agg')),
                                 '--tads', '--pixels', '10', '--tad-strength', out])
        with fanc.load(hic_file) as h:
            expected = tad_strength(h, [region('chr1', 10, 19)])[0]
        lines = _read(out)
        assert lines[0][:3] == ['chr1', '30000', '40000'] and lines[0][4] == 'nan'
        assert lines[1][:3] == ['chr1', '10000', '20000']
        assert float(lines[1][4]) == pytest.approx(expected)

    # Regression AGG-6: fanc aggregate -w with BEDPE input crashes
    def test_loops_window(self, tmpdir):
        from fanc.commands import fanc_commands
        hic_file = _hic_file(tmpdir)
        bedpe = str(tmpdir.join('loops.bedpe'))
        with open(bedpe, 'w') as f:
            f.write('chr1\t10000\t11000\tchr1\t30000\t31000\n')
        mat = str(tmpdir.join('l.txt'))
        fanc_commands.aggregate(['fanc', 'aggregate', hic_file, bedpe, str(tmpdir.join('l.agg')),
                                 '--loops', '-w', '5kb', '-m', mat])
        assert np.loadtxt(mat).shape == (5, 5)

    # Regression AGG-15: --loop-strength silently omits loops whose controls are both invalid
    def test_loop_strength_file_has_every_loop(self, tmpdir):
        from fanc.commands import fanc_commands
        hic_file = _hic_file(tmpdir, n=40)
        bedpe = str(tmpdir.join('loops.bedpe'))
        with open(bedpe, 'w') as f:
            f.write('chr1\t2000\t3000\tchr1\t30000\t31000\n'
                    'chr1\t10000\t11000\tchr1\t20000\t21000\n')
        out = str(tmpdir.join('loop_strength.bedpe'))
        fanc_commands.aggregate(['fanc', 'aggregate', hic_file, bedpe, str(tmpdir.join('l.agg')),
                                 '--loops', '--pixels', '3', '--loop-strength', out])
        assert len(_read(out)) == 2

    # Regression AGG-16: --loop-strength ignores --pixels (always 16)
    def test_loop_strength_uses_pixels(self, tmpdir):
        from fanc.commands import fanc_commands
        hic_file = _hic_file(tmpdir, weight=patterned_weight)
        bedpe = str(tmpdir.join('loops.bedpe'))
        with open(bedpe, 'w') as f:
            f.write('chr1\t20000\t21000\tchr1\t30000\t31000\n')
        out = str(tmpdir.join('loop_strength.bedpe'))
        fanc_commands.aggregate(['fanc', 'aggregate', hic_file, bedpe, str(tmpdir.join('l.agg')),
                                 '--loops', '--pixels', '3', '--loop-strength', out])
        with fanc.load(hic_file) as h:
            (_, expected), = loop_strength_by_region_pair(h, [(region('chr1', 20), region('chr1', 30))],
                                                          pixels=3)
        assert float(_read(out)[0][7]) == pytest.approx(expected)

    # Regression AGG-19: window labels read '--2kb' (human_format of a negative number plus '-')
    def test_window_labels(self, tmpdir, monkeypatch):
        from fanc.commands import fanc_commands
        import fanc.plotting.statistics as statistics
        seen = {}

        def fake_plot(aggregate_matrix, labels=None, **kwargs):
            seen['labels'] = labels

        monkeypatch.setattr(statistics, 'aggregate_plot', fake_plot)
        hic_file = _hic_file(tmpdir)
        bed = str(tmpdir.join('r.bed'))
        with open(bed, 'w') as f:
            f.write('chr1\t20000\t21000\n')
        fanc_commands.aggregate(['fanc', 'aggregate', hic_file, bed, str(tmpdir.join('r.agg')),
                                 '-w', '4kb', '-p', str(tmpdir.join('r.pdf'))])
        assert seen['labels'] == ['-2kb', '', '+2kb']
