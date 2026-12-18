"""
Tests for fanc/architecture/comparisons.py: edge collections and their
filters and selectors (used by hic_pca), matrix comparisons
(ComparisonMatrix.from_matrices with FoldChangeMatrix / DifferenceMatrix),
parameter-based score comparisons (ComparisonScores.from_scores), region
score comparisons (ComparisonRegions.from_regions), SplitMatrix and the
``fanc compare`` / ``fanc pca`` commands.

Synthetic Hi-C matrices have a pure distance decay (weight 10 / (1 + d),
times a per-matrix factor), optionally with deterministic noise, so that
expected values and O/E are known exactly. Comparison results are checked
against brute-force references computed from dense matrices.

Regression tests for bugs found in the comparisons audit carry a
``# Regression CMPR-n`` comment (see AUDIT.md).
"""
import logging
import os

import numpy as np
import pytest
import tables
from genomic_regions import GenomicRegion
from sklearn.decomposition import PCA

import fanc
from fanc.architecture.comparisons import (
    _edge_collection, EdgeCollectionFilter, ObservedExpectedFilter, NonzeroFilter,
    AbsoluteWeightFilter, MinMaxDistanceFilter, ComparisonMatrix, FoldChangeMatrix,
    DifferenceMatrix, ComparisonScores, FoldChangeScores, DifferenceScores,
    ComparisonRegions, FoldChangeRegions, DifferenceRegions, SplitMatrix,
    EdgeCollectionSelector, LargestVarianceSelector, PassthroughSelector,
    LargestFoldChangeSelector, hic_pca)
from fanc.architecture.domains import InsulationScores, RegionScoreParameterTable
from fanc.hic import Hic
from fanc.matrix import Edge, RegionMatrix
from fanc.regions import RegionsTable

B = 1000


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def decay(d):
    return 10.0 / (1 + d)


def noise_factor(gi, gj, noise):
    return 1 + noise * (((gi * gj + 3 * gi + gj) % 7) / 7.)


def make_hic(spec=(('chr1', 6),), factor=1.0, skip=(), zero=(), inter=None,
             noise=0.0, bin_size=B, bias=None, file_name=None):
    """
    Hic with a distance-decay matrix.

    :param spec: (chromosome, number of bins[, chromosome factor]) tuples
    :param factor: multiplies all weights (sequencing depth)
    :param skip: global bin indices without contacts (unmappable)
    :param zero: (i, j) global index pairs without a contact
    :param inter: constant inter-chromosomal weight (times factor), or None
    :param noise: amplitude of deterministic per-pixel noise
    :param bias: optional bias vector (normalised weight = raw * b_i * b_j)
    """
    hic = Hic(file_name=file_name, mode='w')
    regions = []
    blocks = []
    offset = 0
    for entry in spec:
        chromosome, n = entry[0], entry[1]
        chromosome_factor = entry[2] if len(entry) > 2 else 1.0
        regions += [GenomicRegion(chromosome=chromosome, start=i * bin_size + 1,
                                  end=(i + 1) * bin_size) for i in range(n)]
        blocks.append((offset, n, chromosome_factor))
        offset += n
    hic.add_regions(regions)

    edges = []
    for o, n, chromosome_factor in blocks:
        for i in range(o, o + n):
            for j in range(i, o + n):
                if i in skip or j in skip or (i, j) in zero:
                    continue
                w = factor * chromosome_factor * decay(j - i) * noise_factor(i, j, noise)
                edges.append(Edge(i, j, weight=w))
    if inter is not None:
        for a in range(len(blocks)):
            for b in range(a + 1, len(blocks)):
                oa, na, _ = blocks[a]
                ob, nb, _ = blocks[b]
                for i in range(oa, oa + na):
                    for j in range(ob, ob + nb):
                        if i in skip or j in skip or (i, j) in zero:
                            continue
                        edges.append(Edge(i, j, weight=factor * inter))
    hic.add_edges(edges)
    if bias is not None:
        hic.region_data('bias', bias)
    return hic


def dense(hic, **kwargs):
    return np.array(np.ma.getdata(hic.matrix(mask=False, **kwargs)), dtype=float)


def stored_edges(matrix):
    return {(e.source, e.sink): e.weight
            for e in matrix.edges(lazy=False, check_valid=False)}


def is_missing(m, i, j):
    return bool(np.ma.getmaskarray(m)[i, j]) or bool(np.isnan(np.ma.getdata(m)[i, j]))


def upper_pixels(hic, chromosomes_only=True):
    """(i, j) of all upper-triangle intra-chromosomal pixels."""
    pixels = []
    for chromosome, (start, end) in hic.chromosome_bins.items():
        for i in range(start, end):
            for j in range(i, end):
                pixels.append((i, j))
    return pixels


def write_bed(path, rows):
    with open(path, 'w') as f:
        for chromosome, start, end, score in rows:
            f.write('{}\t{}\t{}\t.\t{}\t+\n'.format(chromosome, start, end, score))
    return str(path)


def make_scores(values, parameters=(1000, 2000), n=3, cls=InsulationScores,
                file_name=None, chromosome='chr1', **kwargs):
    scores = cls(parameter_values=list(parameters), file_name=file_name, mode='w', **kwargs)
    scores.add_regions([GenomicRegion(chromosome, i * B + 1, (i + 1) * B) for i in range(n)])
    for p, v in zip(parameters, values):
        scores.scores(p, list(v))
    return scores


def make_regions_table(values, attribute='foo', regions=None):
    if regions is None:
        regions = [GenomicRegion('chr1', i * B + 1, (i + 1) * B) for i in range(len(values))]
    rt = RegionsTable(additional_fields={attribute: tables.Float64Col()})
    rt.add_regions(regions)
    rt.region_data(attribute, list(values))
    return rt


# ---------------------------------------------------------------------------
# _edge_collection
# ---------------------------------------------------------------------------

TWO_CHROMOSOMES = (('chr1', 4), ('chr2', 3))


class TestEdgeCollection:
    def test_weights_per_sample(self):
        h1 = make_hic()
        h2 = make_hic(factor=2.0, zero={(0, 3)})
        ec = _edge_collection(h1, h2, scale=False)
        assert len(ec) == 21
        assert ec[(0, 1)] == pytest.approx([5.0, 10.0])
        assert ec[(0, 3)] == pytest.approx([2.5, 0])
        assert all(len(w) == 2 for w in ec.values())

    def test_missing_in_first_sample(self):
        h1 = make_hic(zero={(0, 3)})
        h2 = make_hic(factor=2.0)
        ec = _edge_collection(h1, h2, scale=False)
        assert ec[(0, 3)] == pytest.approx([0, 5.0])

    def test_missing_in_middle_sample(self):
        h1 = make_hic()
        h2 = make_hic(zero={(0, 3)})
        h3 = make_hic(factor=3.0)
        ec = _edge_collection(h1, h2, h3, scale=False)
        assert ec[(0, 3)] == pytest.approx([2.5, 0, 7.5])

    def test_list_argument(self):
        h1, h2 = make_hic(), make_hic(factor=2.0)
        ec = _edge_collection([h1, h2], scale=False)
        assert ec[(0, 1)] == pytest.approx([5.0, 10.0])

    def test_default_excludes_inter_chromosomal(self):
        h = make_hic(spec=TWO_CHROMOSOMES, inter=1.0)
        ec = _edge_collection(h, make_hic(spec=TWO_CHROMOSOMES, inter=1.0), scale=False)
        assert all((s < 4) == (t < 4) for s, t in ec)
        assert len(ec) == 10 + 6

    def test_whole_genome_inter_chromosomal(self):
        hics = [make_hic(spec=TWO_CHROMOSOMES, inter=1.0) for _ in range(2)]
        ec = _edge_collection(*hics, scale=False, inter_chromosomal=True)
        assert len(ec) == 10 + 6 + 12
        assert ec[(0, 4)] == pytest.approx([1.0, 1.0])

    @pytest.mark.parametrize('region', ['chr1:1-3000',
                                        GenomicRegion('chr1', 1, 3000)])
    def test_single_region(self, region):
        hics = [make_hic(spec=TWO_CHROMOSOMES, inter=1.0) for _ in range(2)]
        ec = _edge_collection(*hics, region=region, scale=False)
        assert set(ec) == {(i, j) for i in range(3) for j in range(i, 3)}

    def test_region_list_intra_only(self):
        hics = [make_hic(spec=TWO_CHROMOSOMES, inter=1.0) for _ in range(2)]
        ec = _edge_collection(*hics, region=['chr1', 'chr2'], scale=False)
        assert len(ec) == 16
        assert all((s < 4) == (t < 4) for s, t in ec)

    def test_region_list_inter_chromosomal(self):
        hics = [make_hic(spec=TWO_CHROMOSOMES, inter=1.0) for _ in range(2)]
        ec = _edge_collection(*hics, region=['chr1', 'chr2'], scale=False,
                              inter_chromosomal=True)
        assert len(ec) == 28
        assert all(len(w) == 2 for w in ec.values())

    # Regression CMPR-27
    def test_overlapping_regions_not_duplicated(self):
        hics = [make_hic(), make_hic(factor=2.0)]
        ec = _edge_collection(*hics, region=['chr1:1-4000', 'chr1:2001-6000'], scale=False)
        assert len(ec) == 21
        assert all(len(w) == 2 for w in ec.values())

    def test_filters_applied(self):
        h1, h2 = make_hic(), make_hic(factor=0.5)
        ec = _edge_collection(h1, h2, scale=False, filters=[AbsoluteWeightFilter(4.0)])
        # decay(d) >= 4 for d <= 1
        assert set(ec) == {(i, j) for i in range(6) for j in range(i, min(i + 2, 6))}

    def test_kwargs_passed_to_edges(self):
        h1 = make_hic(bias=[0.5] * 6)
        h2 = make_hic(bias=[0.5] * 6)
        ec_norm = _edge_collection(h1, h2, scale=False)
        ec_raw = _edge_collection(h1, h2, scale=False, norm=False)
        assert ec_norm[(0, 1)] == pytest.approx([1.25, 1.25])
        assert ec_raw[(0, 1)] == pytest.approx([5.0, 5.0])

    # Regression CMPR-8
    def test_incompatible_regions(self):
        with pytest.raises(ValueError, match='identical regions'):
            _edge_collection(make_hic(), make_hic(bin_size=2 * B))

    def test_scale_identical_depth(self):
        h1, h2 = make_hic(noise=0.5), make_hic(noise=0.5)
        ec = _edge_collection(h1, h2, scale=True)
        for w in ec.values():
            assert w[0] == pytest.approx(w[1])

    # Regression CMPR-1
    def test_scale_to_reference_depth(self):
        h1, h2 = make_hic(), make_hic(factor=2.0)
        ec = _edge_collection(h1, h2, scale=True)
        assert ec[(0, 1)] == pytest.approx([5.0, 5.0])

    # Regression CMPR-4
    def test_unmappable_region_excluded(self):
        h1 = make_hic(skip=(2,))
        h2 = make_hic(factor=2.0)
        ec = _edge_collection(h1, h2, scale=False)
        assert not any(2 in key for key in ec)

    # Regression CMPR-5
    def test_filtered_edge_not_resurrected(self):
        h1 = make_hic()
        h2 = make_hic(factor=1.5, zero={(0, 3)})
        filters = [NonzeroFilter(), MinMaxDistanceFilter([h1, h2], min_distance=0)]
        ec = _edge_collection(h1, h2, scale=False, filters=filters)
        assert (0, 3) not in ec
        assert all(len(w) == 2 for w in ec.values())

    # Regression CMPR-20
    def test_oe_not_scaled(self):
        h1, h2 = make_hic(noise=0.3), make_hic(factor=2.0, noise=0.3)
        ec = _edge_collection(h1, h2, scale=True, oe=True)
        for w in ec.values():
            assert w[0] == pytest.approx(w[1])


# ---------------------------------------------------------------------------
# edge collection filters
# ---------------------------------------------------------------------------

class TestEdgeCollectionFilters:
    def test_base_filter_not_implemented(self):
        with pytest.raises(NotImplementedError):
            EdgeCollectionFilter().valid(0, 1, [1.0])

    def test_nonzero_filter(self):
        f = NonzeroFilter()
        assert f.valid(0, 1, [1.0, 2.0])
        assert not f.valid(0, 1, [1.0, 0])
        assert not f.valid(0, 1, [0.0, 2.0])

    def test_absolute_weight_filter(self):
        f = AbsoluteWeightFilter(5.0)
        assert f.cutoff == 5.0
        assert f.valid(0, 1, [0, 5.0])
        assert not f.valid(0, 1, [4.9, 4.9])
        f = AbsoluteWeightFilter(5.0, min_above_cutoff=2)
        assert f.valid(0, 1, [5.0, 6.0, 0])
        assert not f.valid(0, 1, [5.0, 4.0, 0])
        f = AbsoluteWeightFilter([5.0, 10.0])
        assert f.valid(0, 1, [0, 10.0])
        assert not f.valid(0, 1, [4.0, 9.0])

    def test_min_max_distance_filter(self):
        hics = [make_hic(), make_hic()]
        f = MinMaxDistanceFilter(hics, min_distance=2000, max_distance=3000)
        assert f.bin_size == B
        assert f.min_distance == 2 and f.max_distance == 3
        assert not f.valid(0, 1, [1])
        assert f.valid(0, 2, [1])
        assert f.valid(3, 0, [1])
        assert not f.valid(0, 4, [1])

    def test_min_max_distance_filter_open(self):
        f = MinMaxDistanceFilter([make_hic()])
        assert f.min_distance is None and f.max_distance is None
        assert f.valid(0, 0, [1]) and f.valid(0, 5, [1])
        f = MinMaxDistanceFilter([make_hic()], min_distance=1000)
        assert not f.valid(2, 2, [1]) and f.valid(0, 5, [1])
        f = MinMaxDistanceFilter([make_hic()], max_distance=1000)
        assert f.valid(2, 2, [1]) and not f.valid(0, 5, [1])

    def test_min_max_distance_filter_bin_size_mismatch(self):
        with pytest.raises(ValueError):
            MinMaxDistanceFilter([make_hic(), make_hic(bin_size=2 * B)], min_distance=1000)

    # Regression CMPR-17
    def test_min_max_distance_inter_chromosomal(self):
        hics = [make_hic(spec=(('chr1', 3), ('chr2', 3)), inter=1.0)]
        # bins 2 (chr1) and 3 (chr2) are adjacent in index, but on different chromosomes
        assert not MinMaxDistanceFilter(hics, max_distance=3000).valid(2, 3, [1])
        assert MinMaxDistanceFilter(hics, min_distance=3000).valid(2, 3, [1])

    def test_observed_expected_filter_per_chromosome(self):
        hics = [make_hic(), make_hic(factor=2.0)]
        f = ObservedExpectedFilter(hics, fold_change_cutoff=1.2, min_valid_edges=1)
        # expected at d=1 is 5 (sample 1) and 10 (sample 2)
        assert f.valid(0, 1, [7.5, 15.0])
        assert not f.valid(0, 1, [5.0, 10.0])

    def test_observed_expected_filter_genome_wide(self):
        spec = (('chr1', 4, 1.0), ('chr2', 4, 3.0))
        hics = [make_hic(spec=spec), make_hic(spec=spec)]
        # chr1 pixel at d=1: observed 5, per-chromosome expected 5,
        # genome-wide expected 10
        per_chromosome = ObservedExpectedFilter(hics, fold_change_cutoff=0.75, min_valid_edges=1)
        genome = ObservedExpectedFilter(hics, fold_change_cutoff=0.75, min_valid_edges=1,
                                        oe_per_chromosome=False)
        assert per_chromosome.valid(0, 1, [5.0, 5.0])
        assert not genome.valid(0, 1, [5.0, 5.0])

    def test_observed_expected_filter_inter_chromosomal(self):
        spec = (('chr1', 3), ('chr2', 3))
        hics = [make_hic(spec=spec, inter=1.0), make_hic(spec=spec, inter=1.0)]
        f = ObservedExpectedFilter(hics, fold_change_cutoff=2.0, min_valid_edges=1)
        assert f.valid(0, 5, [3.0, 3.0])
        assert not f.valid(0, 5, [1.0, 1.0])

    def test_observed_expected_filter_zero_expected(self):
        # no contacts at distance 5: expected 0, O/E not finite, not counted
        h = make_hic(zero={(0, 5)})
        f = ObservedExpectedFilter([h, h], fold_change_cutoff=0.5, min_valid_edges=1)
        with np.errstate(divide='ignore', invalid='ignore'):
            assert not f.valid(0, 5, [5.0, 5.0])

    # Regression CMPR-6
    def test_observed_expected_filter_min_valid(self):
        hics = [make_hic(), make_hic()]
        f = ObservedExpectedFilter(hics, fold_change_cutoff=1.2, min_valid_edges=1)
        assert f.valid(0, 1, [7.5, 5.0])

    # Regression CMPR-21
    def test_observed_expected_filter_with_scaling(self):
        # both samples have O/E 1 everywhere; all edges pass a 0.75 cutoff
        h1, h2 = make_hic(), make_hic(factor=2.0)
        f = ObservedExpectedFilter([h1, h2], fold_change_cutoff=0.75, min_valid_edges=2)
        ec = _edge_collection(h1, h2, scale=True, filters=[f])
        assert len(ec) == 21


# ---------------------------------------------------------------------------
# selectors
# ---------------------------------------------------------------------------

class TestSelectors:
    def test_base_selector_not_implemented(self):
        with pytest.raises(NotImplementedError):
            EdgeCollectionSelector().filter_edge_collection({}, None)

    def test_largest_variance(self):
        ec = {(0, 0): [1.0, 1.0], (0, 1): [0.0, 10.0], (0, 2): [1.0, 3.0],
              (0, 3): [np.nan, np.nan]}
        with np.errstate(invalid='ignore'), pytest.warns(RuntimeWarning):
            selected = list(LargestVarianceSelector().filter_edge_collection(ec, None))
        assert [(s, t) for s, t, _ in selected] == [(0, 1), (0, 2), (0, 0)]
        assert selected[0][2] == [0.0, 10.0]
        with pytest.warns(RuntimeWarning):
            selected = list(LargestVarianceSelector().filter_edge_collection(ec, 2))
        assert [(s, t) for s, t, _ in selected] == [(0, 1), (0, 2)]

    def test_passthrough_all(self):
        ec = {(i, i): [1.0, 2.0] for i in range(10)}
        selected = list(PassthroughSelector().filter_edge_collection(ec, None))
        assert [(s, t) for s, t, _ in selected] == list(ec.keys())

    # Regression CMPR-18
    def test_passthrough_sample_size(self):
        ec = {(i, i): [1.0, 2.0] for i in range(10)}
        assert len(list(PassthroughSelector().filter_edge_collection(ec, 3))) == 3

    def test_largest_fold_change(self):
        ec = {(0, 0): [1.0, 1.0], (0, 1): [1.0, 4.0], (0, 2): [4.0, 2.0]}
        selected = list(LargestFoldChangeSelector().filter_edge_collection(ec))
        assert [(s, t) for s, t, _ in selected] == [(0, 1), (0, 2), (0, 0)]
        selected = list(LargestFoldChangeSelector().filter_edge_collection(ec, 1))
        assert [(s, t) for s, t, _ in selected] == [(0, 1)]

    def test_largest_fold_change_with_zero(self):
        ec = {(0, 1): [0.0, 10.0], (0, 2): [1.0, 2.0]}
        # without pseudocount, an infinite fold change cannot be ranked
        selected = list(LargestFoldChangeSelector().filter_edge_collection(ec, None))
        assert [(s, t) for s, t, _ in selected] == [(0, 2)]

    # Regression CMPR-19
    def test_largest_fold_change_pseudocount(self):
        ec = {(0, 1): [0.0, 10.0], (0, 2): [1.0, 2.0], (0, 3): [0.0, 0.0]}
        selector = LargestFoldChangeSelector(pseudocount=1)
        selected = list(selector.filter_edge_collection(ec, None))
        assert [(s, t) for s, t, _ in selected] == [(0, 1), (0, 2), (0, 3)]


# ---------------------------------------------------------------------------
# hic_pca
# ---------------------------------------------------------------------------

def pca_samples(n=4, **kwargs):
    return [make_hic(factor=1.0 + 0.3 * k, noise=0.2 * k, **kwargs) for k in range(n)]


def reference_pca(hics, pixels, log=False):
    y = np.array([[dense(h)[i, j] for h in hics] for i, j in pixels])
    if log:
        y = np.log(y)
    pca = PCA()
    return pca, pca.fit_transform(y.T)


class TestHicPca:
    def test_matches_reference(self):
        hics = pca_samples()
        pca, res = hic_pca(*hics, scale=False)
        ref_pca, ref_res = reference_pca(hics, upper_pixels(hics[0]))
        assert pca.n_features_in_ == 21
        assert res.shape == ref_res.shape == (4, 4)
        assert np.allclose(pca.explained_variance_ratio_, ref_pca.explained_variance_ratio_)
        assert np.allclose(np.abs(res), np.abs(ref_res))

    @pytest.mark.parametrize('strategy', ['variance', 'fold-change', None, 'passthrough'])
    def test_strategies(self, strategy):
        hics = pca_samples()
        pca, res = hic_pca(*hics, scale=False, strategy=strategy)
        assert pca.n_features_in_ == 21

    @pytest.mark.parametrize('strategy', [
        'variance', 'fold-change',
        'passthrough'])
    # Regression CMPR-18
    def test_sample_size(self, strategy):
        hics = pca_samples()
        pca, res = hic_pca(*hics, scale=False, strategy=strategy, sample_size=5)
        assert pca.n_features_in_ == 5

    def test_variance_sample_size_picks_largest_variance(self):
        hics = pca_samples()
        pca, _ = hic_pca(*hics, scale=False, sample_size=3)
        pixels = upper_pixels(hics[0])
        variances = sorted(np.var([dense(h)[i, j] for h in hics]) for i, j in pixels)[::-1]
        # explained_variance_ uses ddof=1
        assert np.sum(pca.explained_variance_) == pytest.approx(sum(variances[:3]) * 4 / 3.)

    def test_ignore_zeros(self):
        hics = pca_samples()
        hics[1] = make_hic(factor=1.3, noise=0.2, zero={(0, 3)})
        pca, _ = hic_pca(*hics, scale=False, ignore_zeros=True)
        assert pca.n_features_in_ == 20

    def test_min_max_distance(self):
        hics = pca_samples()
        pca, _ = hic_pca(*hics, scale=False, min_distance=1000, max_distance=2000)
        assert pca.n_features_in_ == 5 + 4

    def test_oe_enrichment(self):
        hics = pca_samples()
        # all samples share the same noise pattern per sample; use one with
        # identical O/E so that min_libraries does not matter
        hics = [make_hic(factor=f, noise=0.4) for f in (1.0, 2.0, 3.0)]
        oe = dense(hics[0], oe=True)
        expected = sum(1 for i, j in upper_pixels(hics[0]) if oe[i, j] > 1.1)
        pca, _ = hic_pca(*hics, scale=False, oe_enrichment=1.1)
        assert 0 < expected < 21
        assert pca.n_features_in_ == expected

    @pytest.mark.parametrize('enrichment', [1.0, 1.5])
    def test_background_ligation(self, enrichment):
        # Regression CMPR-25: each sample has its own background (5 * factor)
        spec = (('chr1', 6), ('chr2', 6))
        factors = [1.0 + 0.2 * k for k in range(3)]
        hics = [make_hic(spec=spec, inter=5.0, factor=f, noise=0.3 * k)
                for k, f in enumerate(factors)]
        pca, _ = hic_pca(*hics, scale=False, background_ligation=True,
                         background_enrichment=enrichment)
        n = sum(1 for i, j in upper_pixels(hics[0])
                if any(dense(h)[i, j] >= 5.0 * f * enrichment for h, f in zip(hics, factors)))
        assert 0 < n < 42
        assert pca.n_features_in_ == n

    def test_region(self):
        spec = (('chr1', 6), ('chr2', 4))
        hics = [make_hic(spec=spec, factor=1.0 + 0.2 * k, noise=0.3 * k) for k in range(3)]
        pca, _ = hic_pca(*hics, scale=False, region='chr2')
        assert pca.n_features_in_ == 10

    def test_log(self):
        hics = pca_samples()
        pca, res = hic_pca(*hics, scale=False, log=True)
        ref_pca, ref_res = reference_pca(hics, upper_pixels(hics[0]), log=True)
        assert np.allclose(pca.explained_variance_ratio_, ref_pca.explained_variance_ratio_)
        assert np.allclose(np.abs(res), np.abs(ref_res))

    def test_scale_identical_samples(self):
        hics = [make_hic(noise=0.3) for _ in range(3)]
        _, res = hic_pca(*hics, scale=True)
        assert np.allclose(res, 0)

    # Regression CMPR-1
    def test_scale_depth_only(self):
        hics = [make_hic(factor=f, noise=0.3) for f in (1.0, 2.0, 3.0)]
        _, res = hic_pca(*hics, scale=True)
        assert np.allclose(res, 0, atol=1e-6)

    # Regression CMPR-5
    @pytest.mark.parametrize('strategy', ['passthrough', 'fold-change'])
    def test_ignore_zeros_with_distance(self, strategy):
        hics = pca_samples(3)
        hics[1] = make_hic(factor=1.3, noise=0.2, zero={(0, 3)})
        pca, _ = hic_pca(*hics, scale=False, ignore_zeros=True, min_distance=1000,
                         strategy=strategy)
        assert pca.n_features_in_ == 15 - 1

    # Regression CMPR-23
    def test_log_with_zeros(self):
        hics = pca_samples(3)
        hics[1] = make_hic(factor=1.3, noise=0.2, zero={(0, 3)})
        pca, res = hic_pca(*hics, scale=False, log=True)
        assert np.all(np.isfinite(res))
        assert pca.n_features_in_ == 20

    # Regression CMPR-23
    def test_log_pseudocount(self):
        hics = pca_samples(3)
        hics[1] = make_hic(factor=1.3, noise=0.2, zero={(0, 3)})
        pca, res = hic_pca(*hics, scale=False, log=True, pseudocount=1)
        assert pca.n_features_in_ == 21
        y = np.array([[dense(h)[i, j] for h in hics] for i, j in upper_pixels(hics[0])])
        ref = PCA().fit(np.log(y + 1).T)
        assert np.allclose(pca.explained_variance_ratio_, ref.explained_variance_ratio_)

    # Regression CMPR-19
    def test_fold_change_pseudocount(self):
        hics = pca_samples(3)
        hics[1] = make_hic(factor=1.3, noise=0.2, zero={(0, 3)})
        pca, _ = hic_pca(*hics, scale=False, strategy='fold-change')
        assert pca.n_features_in_ == 20
        pca, _ = hic_pca(*hics, scale=False, strategy='fold-change', pseudocount=1)
        assert pca.n_features_in_ == 21

    def test_nothing_left(self):
        with pytest.raises(ValueError, match='No pixels'):
            hic_pca(*pca_samples(2), scale=False, min_distance=10000)

    # Regression CMPR-8
    def test_incompatible_regions(self):
        with pytest.raises(ValueError, match='identical regions'):
            hic_pca(make_hic(), make_hic(spec=(('chr1', 5),)), scale=False)

    # Regression CMPR-24
    def test_list_input_with_filters(self):
        hics = pca_samples(3)
        pca, _ = hic_pca(hics, scale=False, min_distance=1000)
        assert pca.n_features_in_ == 15

    # Regression CMPR-24
    def test_unknown_strategy(self):
        with pytest.raises(ValueError):
            hic_pca(*pca_samples(2), strategy='foo')


# ---------------------------------------------------------------------------
# ComparisonMatrix.from_matrices
# ---------------------------------------------------------------------------

CMP_SPEC = (('chr1', 5), ('chr2', 4))


@pytest.fixture
def matrix_pair():
    h1 = make_hic(spec=CMP_SPEC, inter=1.0, noise=0.4, zero={(0, 3), (5, 8)})
    h2 = make_hic(spec=CMP_SPEC, inter=2.0, noise=0.8, factor=1.5, zero={(0, 4), (5, 8)})
    return h1, h2


class TestComparisonMatrix:
    def test_base_class_compare_not_implemented(self):
        with pytest.raises(NotImplementedError):
            ComparisonMatrix().compare(1.0, 2.0)
        with pytest.raises(NotImplementedError):
            ComparisonMatrix.from_matrices(make_hic(), make_hic(), scale=False)

    def test_fold_change_compare(self):
        fc = FoldChangeMatrix()
        assert fc.compare(4.0, 2.0) == 2.0
        assert np.isposinf(fc.compare(1.0, 0))
        assert np.isnan(fc.compare(0, 0))

    def test_difference_compare(self):
        assert DifferenceMatrix().compare(4.0, 2.5) == 1.5

    @pytest.mark.parametrize('cls, op', [(FoldChangeMatrix, np.divide),
                                         (DifferenceMatrix, np.subtract)])
    def test_values(self, matrix_pair, cls, op):
        h1, h2 = matrix_pair
        c = cls.from_matrices(h1, h2, scale=False)
        m1, m2 = dense(h1), dense(h2)
        edges = stored_edges(c)
        both = [(i, j) for i in range(9) for j in range(i, 9) if m1[i, j] > 0 and m2[i, j] > 0]
        assert len(both) > 20
        for i, j in both:
            assert edges[(i, j)] == pytest.approx(op(m1[i, j], m2[i, j]))
        # inter-chromosomal pixels are compared as well
        assert edges[(0, 5)] == pytest.approx(op(1.0, 3.0))
        # pixels without contacts in either matrix are not stored
        assert (5, 8) not in edges
        assert [(r.chromosome, r.start, r.end) for r in c.regions] == \
               [(r.chromosome, r.start, r.end) for r in h1.regions]

    def test_pixel_only_in_one_matrix(self, matrix_pair):
        h1, h2 = matrix_pair
        m1, m2 = dense(h1), dense(h2)
        diff = stored_edges(DifferenceMatrix.from_matrices(h1, h2, scale=False))
        assert diff[(0, 4)] == pytest.approx(m1[0, 4])
        assert diff[(0, 3)] == pytest.approx(-m2[0, 3])
        with np.errstate(divide='ignore'):
            fc = stored_edges(FoldChangeMatrix.from_matrices(h1, h2, scale=False,
                                                             ignore_infinite=False))
        assert np.isposinf(fc[(0, 4)])
        assert fc[(0, 3)] == 0

    def test_ignore_infinite(self, matrix_pair):
        h1, h2 = matrix_pair
        with np.errstate(divide='ignore'):
            fc = stored_edges(FoldChangeMatrix.from_matrices(h1, h2, scale=False))
        assert (0, 4) not in fc
        assert fc[(0, 3)] == 0
        assert all(np.isfinite(w) for w in fc.values())

    def test_ignore_zeros(self, matrix_pair):
        h1, h2 = matrix_pair
        diff = stored_edges(DifferenceMatrix.from_matrices(h1, h2, scale=False,
                                                           ignore_zeros=True))
        assert (0, 3) not in diff and (0, 4) not in diff
        assert (0, 1) in diff

    def test_log_cmp(self, matrix_pair):
        h1, h2 = matrix_pair
        fc = stored_edges(FoldChangeMatrix.from_matrices(h1, h2, scale=False))
        with np.errstate(divide='ignore'):
            log_fc = stored_edges(FoldChangeMatrix.from_matrices(h1, h2, scale=False,
                                                                 log_cmp=True))
        assert (0, 3) not in log_fc  # log2(0) = -inf is ignored
        for key, w in log_fc.items():
            assert w == pytest.approx(np.log2(fc[key]))

    def test_log_cmp_keep_infinite(self, matrix_pair):
        h1, h2 = matrix_pair
        c = DifferenceMatrix.from_matrices(h1, h2, scale=False, log_cmp=True,
                                           ignore_infinite=False)
        log_diff = stored_edges(c)
        assert log_diff[(0, 4)] == pytest.approx(np.log2(dense(h1)[0, 4]))
        # log of a negative difference (and of 0 - 0) has no value
        assert (0, 3) not in log_diff
        assert np.isnan(c._default_value)
        m = c.matrix()
        assert is_missing(m, 0, 3) and is_missing(m, 5, 8)

    def test_intra_only(self, matrix_pair):
        h1, h2 = matrix_pair
        c = stored_edges(DifferenceMatrix.from_matrices(h1, h2, scale=False,
                                                        inter_chromosomal=False))
        assert all((s < 5) == (t < 5) for s, t in c)

    def test_norm_kwarg(self):
        h1 = make_hic(bias=[0.5] * 6)
        h2 = make_hic(factor=2.0, bias=[0.5] * 6)
        norm = stored_edges(DifferenceMatrix.from_matrices(h1, h2, scale=False))
        raw = stored_edges(DifferenceMatrix.from_matrices(h1, h2, scale=False, norm=False))
        assert norm[(0, 1)] == pytest.approx(0.25 * (5.0 - 10.0))
        assert raw[(0, 1)] == pytest.approx(5.0 - 10.0)

    def test_oe(self, matrix_pair, caplog):
        h1, h2 = matrix_pair
        with caplog.at_level(logging.WARNING, logger='fanc.architecture.comparisons'):
            c = stored_edges(FoldChangeMatrix.from_matrices(h1, h2, oe=True,
                                                            inter_chromosomal=False))
        assert 'O/E' in caplog.text
        oe1, oe2 = dense(h1, oe=True), dense(h2, oe=True)
        for (i, j), w in c.items():
            assert w == pytest.approx(oe1[i, j] / oe2[i, j])

    def test_scale_identical_depth(self):
        h1 = make_hic(noise=0.3)
        h2 = make_hic(noise=0.3)
        c = stored_edges(FoldChangeMatrix.from_matrices(h1, h2))
        assert all(w == pytest.approx(1.0) for w in c.values())

    # Regression CMPR-1
    def test_scale_to_first_matrix(self):
        h1 = make_hic(noise=0.3)
        h2 = make_hic(factor=2.0, noise=0.3)
        c = stored_edges(FoldChangeMatrix.from_matrices(h1, h2))
        assert all(w == pytest.approx(1.0) for w in c.values())

    # Regression CMPR-9
    def test_scale_unnormalised(self):
        h1 = make_hic(bias=[0.5] * 6)
        h2 = make_hic(factor=2.0)
        c = stored_edges(DifferenceMatrix.from_matrices(h1, h2, norm=False))
        assert all(w == pytest.approx(0.0) for w in c.values())

    # Regression CMPR-3
    @pytest.mark.parametrize('cls', [FoldChangeMatrix, DifferenceMatrix])
    @pytest.mark.parametrize('unmappable_in', [0, 1])
    def test_unmappable_region_masked(self, cls, unmappable_in):
        hics = [make_hic(noise=0.3), make_hic(factor=1.5)]
        hics[unmappable_in] = make_hic(skip=(2,))
        with np.errstate(divide='ignore'):
            c = cls.from_matrices(hics[0], hics[1], scale=False, ignore_infinite=False)
        m = c.matrix()
        assert all(is_missing(m, 2, j) for j in range(6))
        assert not any(is_missing(m, 0, j) for j in (0, 1, 3, 4, 5))

    # Regression CMPR-8
    @pytest.mark.parametrize('spec', [(('chr1', 3),), (('chr2', 6),)])
    def test_incompatible_regions(self, spec):
        with pytest.raises(ValueError):
            FoldChangeMatrix.from_matrices(make_hic(), make_hic(spec=spec), scale=False)

    # Regression CMPR-22
    @pytest.mark.parametrize('cls', [FoldChangeMatrix, DifferenceMatrix])
    def test_ignored_pixels_not_zero(self, matrix_pair, cls):
        h1, h2 = matrix_pair
        c = cls.from_matrices(h1, h2, scale=False, ignore_zeros=True,
                              log_cmp=cls is FoldChangeMatrix)
        m = c.matrix()
        assert is_missing(m, 0, 3) and is_missing(m, 0, 4)
        assert np.isnan(m.data[0, 3])
        # zeros are ignored: pixels without contacts in both matrices too
        assert is_missing(m, 5, 8)
        assert not is_missing(m, 0, 1)

    # Regression CMPR-22
    def test_default_value_per_class(self, matrix_pair):
        h1, h2 = matrix_pair
        # pixel (5, 8) has no contacts in both matrices
        diff = DifferenceMatrix.from_matrices(h1, h2, scale=False)
        assert diff._default_value == 0
        m = diff.matrix()
        assert m[5, 8] == 0 and not is_missing(m, 5, 8)
        fc = FoldChangeMatrix.from_matrices(h1, h2, scale=False)
        assert np.isnan(fc._default_value)
        m = fc.matrix()
        assert is_missing(m, 5, 8)
        # pixel only in matrix2: FC 0 is a value
        assert m[0, 3] == 0 and not is_missing(m, 0, 3)
        # ignored infinite FC
        assert is_missing(m, 0, 4)
        assert np.isnan(np.ma.getdata(fc.matrix(mask=False))[0, 4])

    # Regression CMPR-22
    def test_nan_stored_when_default_is_a_value(self, matrix_pair):
        class GuardedDifference(ComparisonMatrix):
            _classid = 'TESTGUARDEDDIFFERENCEMATRIX'

            def compare(self, weight1, weight2):
                return np.nan if weight1 > 0 and weight2 == 0 else weight1 - weight2

        h1, h2 = matrix_pair
        c = GuardedDifference.from_matrices(h1, h2, scale=False)
        assert c._default_value == 0
        edges = stored_edges(c)
        assert np.isnan(edges[(0, 4)])
        m = c.matrix()
        assert is_missing(m, 0, 4) and m[5, 8] == 0

    # Regression CMPR-22
    def test_default_value_saved(self, matrix_pair, tmp_path):
        h1, h2 = matrix_pair
        path = str(tmp_path / 'cmp.fc')
        FoldChangeMatrix.from_matrices(h1, h2, file_name=path, scale=False).close()
        with fanc.load(path) as c:
            assert np.isnan(c._default_value)
            assert is_missing(c.matrix(), 5, 8)

    def test_file_without_default_value(self, tmp_path):
        path = str(tmp_path / 'old.fc')
        c = FoldChangeMatrix(file_name=path, mode='w')
        c.add_regions([GenomicRegion('chr1', 1, 1000), GenomicRegion('chr1', 1001, 2000)])
        c.add_edge_simple(0, 0, weight=2.0)
        c.add_edge_simple(1, 1, weight=2.0)
        c.flush()
        c.close()
        with fanc.load(path) as c:
            assert c._default_value == 0
            assert c.matrix()[0, 1] == 0

    # Regression CMPR-7
    def test_log_matrix(self, matrix_pair):
        h1, h2 = matrix_pair
        c = stored_edges(DifferenceMatrix.from_matrices(h1, h2, scale=False, log_matrix=True))
        m1, m2 = dense(h1), dense(h2)
        assert c[(0, 1)] == pytest.approx(np.log2(m1[0, 1]) - np.log2(m2[0, 1]))
        # log2(0) = -inf: infinite differences are ignored
        assert (0, 3) not in c and (0, 4) not in c

    def test_validity_from_inputs(self):
        # identical rows have difference 0 everywhere but are still valid
        h1 = make_hic(noise=0.3)
        c = DifferenceMatrix.from_matrices(h1, make_hic(noise=0.3))
        assert all(r.valid for r in c.regions)
        assert not np.ma.getmaskarray(c.matrix()).any()

    def test_scalar_key(self, matrix_pair):
        h1, h2 = matrix_pair
        c = DifferenceMatrix.from_matrices(h1, h2, scale=False)
        assert c.matrix((0, 1)) == pytest.approx(dense(h1)[0, 1] - dense(h2)[0, 1])

    @pytest.mark.parametrize('cls', [FoldChangeMatrix, DifferenceMatrix])
    def test_file_round_trip(self, matrix_pair, tmp_path, cls):
        h1, h2 = matrix_pair
        path = str(tmp_path / 'cmp.fc')
        c = cls.from_matrices(h1, h2, file_name=path, scale=False)
        expected = stored_edges(c)
        c.close()
        with fanc.load(path) as loaded:
            assert type(loaded) is cls
            assert stored_edges(loaded) == pytest.approx(expected)

    def test_tmpdir(self, matrix_pair, tmp_path):
        h1, h2 = matrix_pair
        path = str(tmp_path / 'cmp.diff')
        c = DifferenceMatrix.from_matrices(h1, h2, file_name=path, scale=False,
                                           tmpdir=str(tmp_path))
        expected = stored_edges(c)
        c.close()
        with fanc.load(path) as loaded:
            assert stored_edges(loaded) == pytest.approx(expected)

    def test_custom_comparison(self, matrix_pair):
        class MaxComparisonMatrix(ComparisonMatrix):
            _classid = 'TESTMAXCOMPARISONMATRIX'

            def compare(self, weight1, weight2):
                return max(weight1, weight2)

        h1, h2 = matrix_pair
        c = stored_edges(MaxComparisonMatrix.from_matrices(h1, h2, scale=False))
        m1, m2 = dense(h1), dense(h2)
        for (i, j), w in c.items():
            assert w == pytest.approx(max(m1[i, j], m2[i, j]))

    def test_matrix_interface(self, matrix_pair):
        h1, h2 = matrix_pair
        c = DifferenceMatrix.from_matrices(h1, h2, scale=False)
        m = c.matrix(('chr1', 'chr1'))
        ref = dense(h1)[:5, :5] - dense(h2)[:5, :5]
        assert np.allclose(np.ma.getdata(m), ref)


# ---------------------------------------------------------------------------
# ComparisonScores.from_scores
# ---------------------------------------------------------------------------

class TestComparisonScores:
    def test_base_class_compare_not_implemented(self):
        with pytest.raises(NotImplementedError):
            ComparisonScores().compare(1.0, 2.0)

    def test_compare_functions(self):
        assert FoldChangeScores().compare(6.0, 3.0) == 2.0
        assert DifferenceScores().compare(6.0, 3.5) == 2.5

    def test_difference(self):
        s1 = make_scores([[1., 2., 3.], [4., 5., 6.]])
        s2 = make_scores([[1., 1., 1.], [2., 0., 2.]])
        c = DifferenceScores.from_scores(s1, s2)
        assert list(c._parameters) == [1000, 2000]
        assert c.scores(1000) == pytest.approx([0., 1., 2.])
        assert c.scores(2000) == pytest.approx([2., 5., 4.])
        assert c._score_fields == ['cmp_1000', 'cmp_2000']
        assert [(r.chromosome, r.start, r.end) for r in c.regions] == \
               [(r.chromosome, r.start, r.end) for r in s1.regions]

    def test_fold_change_and_log(self):
        s1 = make_scores([[1., 2., 8.], [4., 5., 6.]])
        s2 = make_scores([[1., 1., 2.], [2., 5., 3.]])
        c = FoldChangeScores.from_scores(s1, s2)
        assert c.scores(1000) == pytest.approx([1., 2., 4.])
        c = FoldChangeScores.from_scores(s1, s2, log=True)
        assert c.scores(1000) == pytest.approx([0., 1., 2.])
        assert c.scores(2000) == pytest.approx([1., 0., 1.])

    def test_attributes_subset(self):
        s1 = make_scores([[1., 2., 3.], [4., 5., 6.]])
        s2 = make_scores([[1., 1., 1.], [2., 0., 2.]])
        c = DifferenceScores.from_scores(s1, s2, attributes=[2000])
        assert list(c._parameters) == [2000]
        assert c.scores(2000) == pytest.approx([2., 5., 4.])

    def test_only_shared_parameters(self):
        s1 = make_scores([[1., 2., 3.], [4., 5., 6.]])
        s2 = make_scores([[3., 3., 3.]], parameters=(2000,))
        c = DifferenceScores.from_scores(s1, s2)
        assert list(c._parameters) == [2000]
        assert c.scores(2000) == pytest.approx([1., 2., 3.])

    def test_parameter_order(self):
        s1 = make_scores([[1., 2., 3.], [4., 5., 6.]])
        s2 = make_scores([[1., 1., 1.], [1., 2., 3.]], parameters=(2000, 1000))
        c = DifferenceScores.from_scores(s1, s2)
        assert c.scores(1000) == pytest.approx([0., 0., 0.])
        assert c.scores(2000) == pytest.approx([3., 4., 5.])

    def test_field_prefix(self):
        s1 = make_scores([[1., 2., 3.]], parameters=(1000,))
        c = DifferenceScores.from_scores(s1, s1, field_prefix='delta_')
        assert c._score_fields == ['delta_1000']
        assert [r.delta_1000 for r in c.regions] == pytest.approx([0., 0., 0.])

    def test_generic_parameter_table(self):
        s1 = make_scores([[1., 2., 3.]], parameters=(5,), cls=RegionScoreParameterTable,
                         parameter_prefix='foo_')
        s2 = make_scores([[0., 2., 1.]], parameters=(5,), cls=RegionScoreParameterTable,
                         parameter_prefix='foo_')
        c = DifferenceScores.from_scores(s1, s2)
        assert c.scores(5) == pytest.approx([1., 0., 2.])

    def test_nan_propagates(self):
        s1 = make_scores([[1., np.nan, 3.]], parameters=(1000,))
        s2 = make_scores([[1., 1., 1.]], parameters=(1000,))
        c = DifferenceScores.from_scores(s1, s2)
        assert np.isnan(c.scores(1000)[1])

    def test_score_regions(self):
        s1 = make_scores([[1., 2., 3.]], parameters=(1000,))
        s2 = make_scores([[1., 1., 1.]], parameters=(1000,))
        c = DifferenceScores.from_scores(s1, s2)
        assert [r.score for r in c.score_regions(1000).regions] == pytest.approx([0., 1., 2.])

    # Regression CMPR-13
    def test_region_subset(self):
        s1 = make_scores([[1., 2., 3.]], parameters=(1000,))
        s2 = make_scores([[1., 1., 1.]], parameters=(1000,))
        c = DifferenceScores.from_scores(s1, s2, key='chr1:1001-3000', lazy=True)
        assert [(r.start, r.end) for r in c.regions] == [(1001, 2000), (2001, 3000)]
        assert c.scores(1000) == pytest.approx([1., 2.])

    @pytest.mark.parametrize('cls', [FoldChangeScores, DifferenceScores])
    def test_file_round_trip(self, tmp_path, cls):
        s1 = make_scores([[1., 2., 3.], [4., 5., 6.]])
        s2 = make_scores([[1., 1., 1.], [2., 1., 2.]])
        path = str(tmp_path / 'cmp.scores')
        c = cls.from_scores(s1, s2, file_name=path)
        expected = c.scores(2000)
        c.close()
        with fanc.load(path) as loaded:
            assert type(loaded) is cls
            assert loaded.scores(2000) == pytest.approx(expected)
            assert list(loaded._parameters) == [1000, 2000]

    # Regression CMPR-10
    def test_fold_change_zero(self):
        s1 = make_scores([[1., 2., 3.]], parameters=(1000,))
        s2 = make_scores([[1., 0., 1.]], parameters=(1000,))
        c = FoldChangeScores.from_scores(s1, s2)
        assert not np.isfinite(c.scores(1000)[1])

    # Regression CMPR-12
    def test_window_sizes(self):
        s1 = make_scores([[1., 2., 3.], [4., 5., 6.]])
        c = DifferenceScores.from_scores(s1, s1)
        assert list(c.window_sizes) == [1000, 2000]

    # Regression CMPR-13
    @pytest.mark.parametrize('n2', [2, 4])
    def test_mismatched_regions(self, n2):
        s1 = make_scores([[1., 2., 3.]], parameters=(1000,))
        s2 = make_scores([[1.] * n2], parameters=(1000,), n=n2)
        with pytest.raises(ValueError):
            DifferenceScores.from_scores(s1, s2)


# ---------------------------------------------------------------------------
# ComparisonRegions.from_regions
# ---------------------------------------------------------------------------

@pytest.fixture
def bed_pair(tmp_path):
    b1 = write_bed(tmp_path / 'a.bed', [('chr1', 0, 1000, 1.0), ('chr1', 1000, 2000, 2.0),
                                        ('chr2', 0, 1000, 3.0)])
    b2 = write_bed(tmp_path / 'b.bed', [('chr1', 0, 1000, 2.0), ('chr1', 1000, 2000, 8.0),
                                        ('chr2', 0, 1000, 6.0)])
    return b1, b2


class TestComparisonRegions:
    def test_base_class_compare_not_implemented(self):
        with pytest.raises(NotImplementedError):
            ComparisonRegions().compare(1.0, 2.0)

    def test_compare_functions(self):
        assert FoldChangeRegions().compare(6.0, 3.0) == 2.0
        assert DifferenceRegions().compare(6.0, 3.5) == 2.5

    def test_difference_bed(self, bed_pair):
        r1, r2 = (fanc.load(b) for b in bed_pair)
        c = DifferenceRegions.from_regions(r1, r2)
        assert [(r.chromosome, r.start, r.end) for r in c.regions] == \
               [('chr1', 1, 1000), ('chr1', 1001, 2000), ('chr2', 1, 1000)]
        assert [r.score for r in c.regions] == pytest.approx([-1., -6., -3.])

    def test_fold_change_and_log(self, bed_pair):
        r1, r2 = (fanc.load(b) for b in bed_pair)
        c = FoldChangeRegions.from_regions(r1, r2)
        assert [r.score for r in c.regions] == pytest.approx([0.5, 0.25, 0.5])
        c = FoldChangeRegions.from_regions(r1, r2, log=True)
        assert [r.score for r in c.regions] == pytest.approx([-1., -2., -1.])

    def test_other_attribute(self):
        r1 = make_regions_table([1., 2., 3.])
        r2 = make_regions_table([0.5, 0.5, 0.5])
        c = DifferenceRegions.from_regions(r1, r2, attribute='foo')
        assert [r.foo for r in c.regions] == pytest.approx([0.5, 1.5, 2.5])

    # Regression CMPR-13
    def test_region_subset(self, bed_pair):
        r1, r2 = (fanc.load(b) for b in bed_pair)
        c = DifferenceRegions.from_regions(r1, r2, key='chr1')
        assert [(r.chromosome, r.start, r.score) for r in c.regions] == \
               [('chr1', 1, pytest.approx(-1.)), ('chr1', 1001, pytest.approx(-6.))]

    @pytest.mark.parametrize('cls', [FoldChangeRegions, DifferenceRegions])
    def test_file_round_trip(self, bed_pair, tmp_path, cls):
        r1, r2 = (fanc.load(b) for b in bed_pair)
        path = str(tmp_path / 'cmp.regions')
        c = cls.from_regions(r1, r2, file_name=path)
        expected = [r.score for r in c.regions]
        c.close()
        with fanc.load(path) as loaded:
            assert type(loaded) is cls
            assert [r.score for r in loaded.regions] == pytest.approx(expected)

    # Regression CMPR-2
    def test_different_region_order(self, tmp_path):
        b1 = write_bed(tmp_path / 'a.bed', [('chr1', 0, 1000, 1.0), ('chr1', 1000, 2000, 2.0),
                                            ('chr2', 0, 1000, 3.0)])
        b2 = write_bed(tmp_path / 'b.bed', [('chr2', 0, 1000, 6.0), ('chr1', 0, 1000, 2.0),
                                            ('chr1', 1000, 2000, 8.0)])
        c = DifferenceRegions.from_regions(fanc.load(b1), fanc.load(b2))
        scores = {(r.chromosome, r.start): r.score for r in c.regions}
        assert scores == {('chr1', 1): pytest.approx(-1.), ('chr1', 1001): pytest.approx(-6.),
                          ('chr2', 1): pytest.approx(-3.)}

    # Regression CMPR-11
    def test_score_field(self, bed_pair):
        r1, r2 = (fanc.load(b) for b in bed_pair)
        c = DifferenceRegions.from_regions(r1, r2, score_field='delta')
        assert [r.delta for r in c.regions] == pytest.approx([-1., -6., -3.])

    # Regression CMPR-10
    def test_fold_change_zero(self, tmp_path):
        b1 = write_bed(tmp_path / 'a.bed', [('chr1', 0, 1000, 1.0), ('chr1', 1000, 2000, 2.0)])
        b2 = write_bed(tmp_path / 'b.bed', [('chr1', 0, 1000, 0.0), ('chr1', 1000, 2000, 1.0)])
        c = FoldChangeRegions.from_regions(fanc.load(b1), fanc.load(b2))
        scores = [r.score for r in c.regions]
        assert not np.isfinite(scores[0]) and scores[1] == pytest.approx(2.0)

    @pytest.mark.parametrize('rows2', [
        [('chr1', 0, 1000, 1.0)],
        [('chr1', 0, 1000, 1.0), ('chr1', 1000, 2000, 1.0),
                      ('chr3', 0, 1000, 1.0)]])
    # Regression CMPR-13
    def test_mismatched_regions(self, tmp_path, rows2):
        b1 = write_bed(tmp_path / 'a.bed', [('chr1', 0, 1000, 1.0), ('chr1', 1000, 2000, 2.0)])
        b2 = write_bed(tmp_path / 'b.bed', rows2)
        with pytest.raises(ValueError, match='region'):
            DifferenceRegions.from_regions(fanc.load(b1), fanc.load(b2))


# ---------------------------------------------------------------------------
# SplitMatrix
# ---------------------------------------------------------------------------

@pytest.fixture
def split():
    top = make_hic(noise=0.4)
    bottom = make_hic(factor=2.0, noise=0.9)
    return top, bottom, SplitMatrix(top, bottom, scaling_factor=0.5)


def split_reference(top, bottom, sf, **kwargs):
    t, b = dense(top, **kwargs), dense(bottom, **kwargs) * sf
    return np.where(np.triu(np.ones(t.shape, dtype=bool)), t, b)


class TestSplitMatrix:
    def test_attributes(self, split):
        top, bottom, s = split
        assert s.matrix_top is top and s.matrix_bottom is bottom
        assert s.scaling_factor == 0.5
        assert SplitMatrix(top, bottom).scaling_factor == 1.

    def test_full_matrix(self, split):
        top, bottom, s = split
        m = s.matrix()
        assert isinstance(m, RegionMatrix)
        assert np.allclose(np.ma.getdata(m), split_reference(top, bottom, 0.5))
        assert [r.ix for r in m.row_regions] == list(range(6))

    @pytest.mark.parametrize('key', [('chr1:1-4000', 'chr1:2001-6000'),
                                     ('chr1:2001-6000', 'chr1:1-4000'),
                                     ('chr1:2001-5000', 'chr1:2001-5000')])
    def test_blocks_crossing_diagonal(self, split, key):
        top, bottom, s = split
        ref = split_reference(top, bottom, 0.5)
        rows = [r.ix for r in top.regions(key[0])]
        cols = [r.ix for r in top.regions(key[1])]
        assert np.allclose(np.ma.getdata(s.matrix(key)), ref[np.ix_(rows, cols)])

    # Regression CMPR-16
    @pytest.mark.parametrize('key', [(1, 4), (4, 1), (2, 2)])
    def test_scalar_keys(self, split, key):
        top, bottom, s = split
        ref = split_reference(top, bottom, 0.5)
        assert s.matrix(key) == pytest.approx(ref[key])

    def test_row_and_column_keys(self, split):
        top, bottom, s = split
        ref = split_reference(top, bottom, 0.5)
        assert np.allclose(np.ma.getdata(s.matrix(3)), ref[3])
        assert np.allclose(np.ma.getdata(s.matrix((3, slice(None)))), ref[3])
        assert np.allclose(np.ma.getdata(s.matrix((slice(None), 3))), ref[:, 3])

    def test_block_above_diagonal(self, split):
        top, bottom, s = split
        key = ('chr1:1-2000', 'chr1:4001-6000')
        assert np.allclose(np.ma.getdata(s.matrix(key)), dense(top)[:2, 4:])

    def test_kwargs_passed(self):
        top = make_hic(bias=[0.5] * 6)
        bottom = make_hic(factor=2.0, bias=[0.5] * 6)
        s = SplitMatrix(top, bottom)
        ref = split_reference(top, bottom, 1.0, norm=False)
        assert np.allclose(np.ma.getdata(s.matrix(norm=False)), ref)

    # Regression CMPR-16
    def test_block_below_diagonal(self, split):
        top, bottom, s = split
        key = ('chr1:4001-6000', 'chr1:1-2000')
        assert np.allclose(np.ma.getdata(s.matrix(key)), dense(bottom)[4:, :2] * 0.5)

    # Regression CMPR-14
    def test_log_scaled(self, split):
        top, bottom, s = split
        m = s.matrix(log=True)
        ref = np.log2(split_reference(top, bottom, 0.5))
        assert np.allclose(np.ma.getdata(m), ref)

    # Regression CMPR-14
    def test_oe_not_scaled(self, split):
        top, bottom, s = split
        m = s.matrix(oe=True)
        ref = split_reference(top, bottom, 1.0, oe=True)
        assert np.allclose(np.ma.getdata(m), ref)

    # Regression CMPR-15
    @pytest.mark.parametrize('skip_top, skip_bottom', [((), (4,)), ((1,), ())])
    def test_masks(self, skip_top, skip_bottom):
        top = make_hic(skip=skip_top)
        bottom = make_hic(factor=2.0, skip=skip_bottom)
        mask = np.ma.getmaskarray(SplitMatrix(top, bottom).matrix())
        for i in range(6):
            for j in range(6):
                source = skip_top if i <= j else skip_bottom
                assert mask[i, j] == (i in source or j in source), (i, j)


# ---------------------------------------------------------------------------
# fanc compare
# ---------------------------------------------------------------------------

def run_compare(*args):
    from fanc.commands.fanc_commands import compare
    compare(['fanc', 'compare'] + [str(a) for a in args])


@pytest.fixture
def hic_files(tmp_path):
    p1, p2 = str(tmp_path / 'a.hic'), str(tmp_path / 'b.hic')
    make_hic(spec=CMP_SPEC, inter=1.0, noise=0.4, zero={(0, 3)}, file_name=p1).close()
    make_hic(spec=CMP_SPEC, inter=2.0, noise=0.8, factor=1.5, zero={(0, 4)},
             file_name=p2).close()
    return p1, p2


def load_dense(path, *paths, **kwargs):
    with fanc.load(path) as h:
        return dense(h, **kwargs)


class TestCompareCommand:
    @pytest.mark.parametrize('flag, cls, op', [
        ([], FoldChangeMatrix, np.divide),
        (['-c', 'fc'], FoldChangeMatrix, np.divide),
        (['-c', 'difference'], DifferenceMatrix, np.subtract),
        (['-c', 'diff'], DifferenceMatrix, np.subtract)])
    def test_matrix(self, hic_files, tmp_path, flag, cls, op):
        out = tmp_path / 'out.cmp'
        with np.errstate(divide='ignore'):
            run_compare(*hic_files, out, '-S', *flag)
        m1, m2 = load_dense(hic_files[0]), load_dense(hic_files[1])
        with fanc.load(str(out)) as c:
            assert type(c) is cls
            edges = stored_edges(c)
        assert edges[(0, 1)] == pytest.approx(op(m1[0, 1], m2[0, 1]))
        assert edges[(0, 5)] == pytest.approx(op(1.0, 3.0))

    def test_matrix_default_scaling(self, hic_files, tmp_path):
        out = tmp_path / 'out.cmp'
        with np.errstate(divide='ignore'):
            run_compare(*hic_files, out)
        with fanc.load(str(out)) as c:
            assert len(stored_edges(c)) > 30

    def test_matrix_options(self, hic_files, tmp_path):
        out = tmp_path / 'out.cmp'
        with np.errstate(divide='ignore'):
            run_compare(*hic_files, out, '-S', '-l', '-I')
        m1, m2 = load_dense(hic_files[0]), load_dense(hic_files[1])
        with fanc.load(str(out)) as c:
            edges = stored_edges(c)
        assert edges[(0, 1)] == pytest.approx(np.log2(m1[0, 1] / m2[0, 1]))
        assert (0, 3) not in edges and (0, 4) not in edges

    def test_matrix_ignore_zero(self, hic_files, tmp_path):
        out = tmp_path / 'out.cmp'
        run_compare(*hic_files, out, '-S', '-Z', '-c', 'diff')
        with fanc.load(str(out)) as c:
            edges = stored_edges(c)
        assert (0, 3) not in edges and (0, 4) not in edges and (0, 1) in edges

    def test_matrix_oe_uncorrected(self, hic_files, tmp_path):
        out = tmp_path / 'out.cmp'
        with np.errstate(divide='ignore'):
            run_compare(*hic_files, out, '-e', '-u', '-I')
        oe1 = load_dense(hic_files[0], oe=True, norm=False)
        oe2 = load_dense(hic_files[1], oe=True, norm=False)
        with fanc.load(str(out)) as c:
            edges = stored_edges(c)
        assert edges[(0, 1)] == pytest.approx(oe1[0, 1] / oe2[0, 1])

    def test_matrix_tmp(self, hic_files, tmp_path):
        out = tmp_path / 'out.cmp'
        run_compare(*hic_files, out, '-S', '-c', 'diff', '-tmp')
        with fanc.load(str(out)) as c:
            assert isinstance(c, DifferenceMatrix)

    # Regression CMPR-7
    def test_log_matrix(self, hic_files, tmp_path):
        out = tmp_path / 'out.cmp'
        run_compare(*hic_files, out, '-S', '-c', 'diff', '--log-matrix')
        m1, m2 = load_dense(hic_files[0]), load_dense(hic_files[1])
        with fanc.load(str(out)) as c:
            edges = stored_edges(c)
        assert edges[(0, 1)] == pytest.approx(np.log2(m1[0, 1]) - np.log2(m2[0, 1]))

    @pytest.mark.parametrize('kind', ['matrix', 'scores', 'regions'])
    def test_unknown_comparison(self, kind, hic_files, tmp_path, bed_pair):
        if kind == 'matrix':
            inputs = hic_files
        elif kind == 'scores':
            inputs = []
            for name in ('s1', 's2'):
                path = str(tmp_path / name)
                make_scores([[1., 2., 3.]], parameters=(1000,), file_name=path).close()
                inputs.append(path)
        else:
            inputs = bed_pair
        with pytest.raises(SystemExit):
            run_compare(*inputs, tmp_path / 'out', '-c', 'ratio')

    @pytest.mark.parametrize('flag, expected', [
        ([], [1. / 1., 2. / 1., 3. / 2.]),
        (['-c', 'diff'], [0., 1., 1.]),
        (['-l'], list(np.log2([1., 2., 1.5])))])
    def test_scores(self, tmp_path, flag, expected):
        p1, p2 = str(tmp_path / 's1.ins'), str(tmp_path / 's2.ins')
        make_scores([[1., 2., 3.], [4., 5., 6.]], file_name=p1).close()
        make_scores([[1., 1., 2.], [2., 1., 2.]], file_name=p2).close()
        out = str(tmp_path / 'cmp.ins')
        run_compare(p1, p2, out, *flag)
        with fanc.load(out) as c:
            assert isinstance(c, ComparisonScores)
            assert c.scores(1000) == pytest.approx(expected)

    @pytest.mark.parametrize('fmt', ['bed', 'gff', 'bigwig'])
    def test_regions_output_formats(self, bed_pair, tmp_path, fmt):
        out = str(tmp_path / ('out.' + fmt))
        run_compare(*bed_pair, out, '-o', fmt, '-c', 'diff')
        loaded = fanc.load(out)
        scores = sorted((r.chromosome, r.start, r.score) for r in loaded.regions)
        assert scores == [('chr1', 1, pytest.approx(-1.)), ('chr1', 1001, pytest.approx(-6.)),
                          ('chr2', 1, pytest.approx(-3.))]

    def test_regions_bed_log(self, bed_pair, tmp_path):
        out = str(tmp_path / 'out.bed')
        run_compare(*bed_pair, out, '-o', 'bed', '-l')
        with open(out) as f:
            scores = [float(line.split('\t')[4]) for line in f]
        assert scores == pytest.approx([-1., -2., -1.])

    # Regression CMPR-29
    def test_inputs_closed(self, hic_files, tmp_path):
        run_compare(*hic_files, tmp_path / 'out.cmp', '-S', '-c', 'diff')
        open_files = [f.filename for f in tables.file._open_files.handlers]
        assert not any(os.path.samefile(f, p) for f in open_files if os.path.exists(f)
                       for p in hic_files)

    def test_regions_native(self, bed_pair, tmp_path):
        out = str(tmp_path / 'out.regions')
        run_compare(*bed_pair, out, '-c', 'diff')
        with fanc.load(out) as c:
            assert isinstance(c, DifferenceRegions)
            assert [r.score for r in c.regions] == pytest.approx([-1., -6., -3.])


# ---------------------------------------------------------------------------
# fanc pca
# ---------------------------------------------------------------------------

def run_pca(*args):
    from fanc.commands.fanc_commands import pca
    pca(['fanc', 'pca'] + [str(a) for a in args])


def read_pca(path):
    with open(path) as f:
        rows = [line.rstrip('\n').split('\t') for line in f]
    return rows[0], {r[0]: [float(x) for x in r[1:]] for r in rows[1:]}


@pytest.fixture
def pca_files(tmp_path):
    paths = []
    for k in range(3):
        path = str(tmp_path / 'm{}.hic'.format(k))
        make_hic(spec=(('chr1', 6), ('chr2', 6)), inter=3.0, factor=1.0 + 0.3 * k,
                 noise=0.3 * k, file_name=path).close()
        paths.append(path)
    return paths


class TestPcaCommand:
    def test_output_table(self, pca_files, tmp_path):
        out = str(tmp_path / 'pca.txt')
        run_pca(*pca_files, out, '-S')
        header, rows = read_pca(out)
        assert header == ['sample', 'ev_1', 'ev_2', 'ev_3']
        assert list(rows) == ['matrix_0', 'matrix_1', 'matrix_2', 'variance']
        assert sum(rows['variance']) == pytest.approx(1.0)
        hics = [fanc.load(p) for p in pca_files]
        try:
            ref_pca, ref_res = reference_pca(hics, upper_pixels(hics[0]))
        finally:
            for h in hics:
                h.close()
        assert rows['variance'] == pytest.approx(list(ref_pca.explained_variance_ratio_))
        for i in range(3):
            assert np.abs(rows['matrix_{}'.format(i)]) == pytest.approx(np.abs(ref_res[i]))

    # Regression CMPR-28
    def test_options_and_plot(self, pca_files, tmp_path):
        out = str(tmp_path / 'pca.txt')
        plot = str(tmp_path / 'pca.png')
        run_pca(*pca_files, out, '-n', 'a', 'b', 'c', '-p', plot, '-c', 'red', 'blue', 'green',
                '-m', 'o', 's', '^', '--strategy', 'fold-change', '-s', '10',
                '--min-distance', '1kb', '--max-distance', '4kb', '-r', 'chr1,chr2',
                '--inter-chromosomal', '-e', '0.5', '-b', '1')
        header, rows = read_pca(out)
        assert list(rows) == ['a', 'b', 'c', 'variance']
        assert os.path.getsize(plot) > 0

    def test_options(self, pca_files, tmp_path):
        out = str(tmp_path / 'pca.txt')
        run_pca(*pca_files, out, '-n', 'a', 'b', 'c', '--strategy', 'fold-change', '-s', '10',
                '--min-distance', '1kb', '--max-distance', '4kb', '-r', 'chr1,chr2',
                '--inter-chromosomal', '-e', '0.5', '-b', '1', '-tmp')
        header, rows = read_pca(out)
        assert list(rows) == ['a', 'b', 'c', 'variance']

    # Regression CMPR-28
    def test_plot_from_existing_table(self, pca_files, tmp_path):
        out = str(tmp_path / 'pca.txt')
        run_pca(*pca_files, out)
        plot = str(tmp_path / 'replot.png')
        run_pca(out, str(tmp_path / 'unused.txt'), '-p', plot)
        assert os.path.getsize(plot) > 0

    def test_existing_output(self, pca_files, tmp_path):
        out = tmp_path / 'pca.txt'
        out.write_text('x')
        with pytest.raises(SystemExit):
            run_pca(*pca_files, out)
        run_pca(*pca_files, out, '-f')
        assert read_pca(str(out))[0][0] == 'sample'

    def test_existing_plot(self, pca_files, tmp_path):
        plot = tmp_path / 'pca.png'
        plot.write_text('x')
        with pytest.raises(SystemExit):
            run_pca(*pca_files, tmp_path / 'pca.txt', '-p', plot)

    @pytest.mark.parametrize('flag', [['-n', 'a', 'b'], ['-c', 'red'], ['-m', 'o', 's']])
    def test_argument_count_mismatch(self, pca_files, tmp_path, flag):
        with pytest.raises(SystemExit):
            run_pca(*pca_files, tmp_path / 'pca.txt', *flag)

    # Regression CMPR-5
    def test_no_zeros_with_min_distance(self, tmp_path):
        paths = []
        for k in range(3):
            path = str(tmp_path / 'z{}.hic'.format(k))
            zero = {(0, 3)} if k == 1 else ()
            make_hic(factor=1.0 + 0.3 * k, noise=0.3 * k, zero=zero, file_name=path).close()
            paths.append(path)
        out = str(tmp_path / 'pca.txt')
        run_pca(*paths, out, '-Z', '--min-distance', '1kb', '--strategy', 'passthrough')
        assert 'variance' in read_pca(out)[1]

    # Regression CMPR-25
    def test_background_filter_value(self, pca_files, tmp_path):
        run_pca(*pca_files, tmp_path / 'b1.txt', '-b', '1', '-S')
        run_pca(*pca_files, tmp_path / 'b2.txt', '-b', '2', '-S')
        assert read_pca(str(tmp_path / 'b1.txt'))[1]['variance'] != \
            pytest.approx(read_pca(str(tmp_path / 'b2.txt'))[1]['variance'])

    # Regression CMPR-26
    def test_eigenvectors_option(self, pca_files, tmp_path):
        plot = str(tmp_path / 'pca.png')
        run_pca(*pca_files, tmp_path / 'pca.txt', '-p', plot, '-v', '1', '3')
        assert os.path.getsize(plot) > 0


# ---------------------------------------------------------------------------
# fanc boundaries on comparison scores
# ---------------------------------------------------------------------------

class TestBoundariesOnComparisonScores:
    # Regression CMPR-12
    def test_boundaries_without_window(self, tmp_path):
        from fanc.commands.fanc_commands import boundaries
        values = [[0., -1., 0., 1., 0., -2., 0.], [0., -1., 0., 1., 0., -2., 0.]]
        s1 = make_scores(values, n=7)
        s2 = make_scores([[0.] * 7, [0.] * 7], n=7)
        path = str(tmp_path / 'cmp.ins')
        DifferenceScores.from_scores(s1, s2, file_name=path).close()
        out = str(tmp_path / 'b.bed')
        boundaries(['fanc', 'boundaries', path, out])
        assert os.path.exists(out + '_1kb.bed') and os.path.exists(out + '_2kb.bed')
