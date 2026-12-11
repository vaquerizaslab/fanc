"""
Tests for fanc/architecture/domains.py: insulation scores, directionality
index, boundary calling and the region score tables they are stored in.

Scores are checked against brute-force reference implementations computed
from small synthetic Hi-C matrices.

Regression tests for the domains audit name their audit ID (DOM-n, see
AUDIT.md) in a comment or docstring.
"""
import os
import warnings

import numpy as np
import pytest
import tables
from genomic_regions import GenomicRegion

import fanc
from fanc.architecture import maxima_callers
from fanc.architecture.maxima_callers import MaximaCallerDelta, nan_savgol_filter
from fanc.architecture.domains import (RegionScoreTable, RegionMultiScoreTable,
                                       RegionScoreParameterTable, InsulationScore,
                                       InsulationScores, DirectionalityIndex,
                                       DirectionalityIndexes, Boundaries)
from fanc.hic import Hic
from fanc.matrix import Edge
from fanc.tools.matrix import delta_window

BIN_SIZE = 100


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def patterned_weight(i, j):
    """Deterministic, irregular weight that depends only on local bin indices,
    so chromosomes of the same length get identical matrices."""
    return float((i * 7 + j * 13) % 17 + 1) / (1 + j - i)


def toeplitz_weight(i, j):
    """Weight that depends only on the distance from the diagonal."""
    return 100.0 / (1 + j - i)


def make_regions(spec, bin_size=BIN_SIZE):
    regions = []
    for chromosome, n in spec:
        for i in range(n):
            regions.append(GenomicRegion(chromosome=chromosome, start=i * bin_size + 1,
                                         end=(i + 1) * bin_size))
    return regions


def make_hic(spec=(('chr1', 20),), weight=patterned_weight, skip=(), reverse=False, **kwargs):
    """
    In-memory Hic with intra-chromosomal contacts only.

    :param skip: global bin indices without any contacts (unmappable)
    :param reverse: mirror every chromosome (bin i -> n - 1 - i)
    """
    hic = Hic(**kwargs)
    hic.add_regions(make_regions(spec))
    edges = []
    offset = 0
    for _, n in spec:
        for i in range(n):
            for j in range(i, n):
                if offset + i in skip or offset + j in skip:
                    continue
                if reverse:
                    w = weight(n - 1 - j, n - 1 - i)
                else:
                    w = weight(i, j)
                edges.append(Edge(offset + i, offset + j, weight=w))
        offset += n
    hic.add_edges(edges)
    return hic


def dense_chromosome(hic, chromosome, norm=True):
    """Dense intra-chromosomal matrix with unmappable rows/columns set to NaN."""
    m = hic.matrix((chromosome, chromosome), norm=norm, mask=False)
    m = np.array(m, dtype=float)
    mappable = hic.mappable(chromosome)
    m[~mappable, :] = np.nan
    m[:, ~mappable] = np.nan
    return m


def ref_insulation_raw(hic, window_size, window_offset=0, na_threshold=0.5,
                       impute_missing=False):
    """Brute-force, un-normalised insulation score per chromosome.

    For bin k the score is the mean of the w x w square with rows
    k-o-w+1..k-o and columns k+o..k+o+w-1, where w is half the window size in
    bins and o = window_offset + 1.
    """
    w = int(hic.distance_to_bins(window_size) / 2)
    o = window_offset + 1
    if impute_missing:
        _, expected_chromosome, _ = hic.expected_values()
    out = []
    for chromosome in hic.chromosomes():
        m = dense_chromosome(hic, chromosome)
        n = m.shape[0]
        if impute_missing:
            e = np.asarray(expected_chromosome[chromosome])
            for a in range(n):
                for b in range(n):
                    if np.isnan(m[a, b]):
                        m[a, b] = e[abs(a - b)]
        scores = np.full(n, np.nan)
        for k in range(n):
            if k < w + o - 1 or k + o > n - w:
                continue
            square = m[k - o - w + 1:k - o + 1, k + o:k + o + w]
            na = np.isnan(square).sum()
            if na > w * w * na_threshold:
                continue
            scores[k] = np.nansum(square) / (w * w - na)
        out.append(scores)
    return out


def ref_directionality(hic, window_size, norm=True):
    """Brute-force directionality index (Dixon et al. 2012), per chromosome.

    Up- and downstream windows have d = min(w, distance to the chromosome end)
    bins, each sum is scaled by d / (mappable bins in its window). NaN for
    unmappable bins and where either window has fewer than w/2 mappable bins.
    """
    w = int(hic.distance_to_bins(window_size) / 2)
    out = []
    for chromosome in hic.chromosomes():
        m = dense_chromosome(hic, chromosome, norm=norm)
        mappable = hic.mappable(chromosome)
        n = m.shape[0]
        di = np.full(n, np.nan)
        for i in range(n):
            if not mappable[i]:
                continue
            d = min(w, i, n - 1 - i)
            left = list(range(i - d, i))
            right = list(range(i + 1, i + d + 1))
            lm = mappable[left].sum()
            rm = mappable[right].sum()
            if lm < w / 2 or rm < w / 2:
                continue
            a = np.nansum(m[i, left]) * d / lm
            b = np.nansum(m[i, right]) * d / rm
            e = (a + b) / 2
            if e == 0 or a == b:
                di[i] = 0.
            else:
                di[i] = np.sign(b - a) * ((a - e) ** 2 / e + (b - e) ** 2 / e)
        out.append(di)
    return out


def scores_of(obj, parameter=None):
    if parameter is None:
        return np.array(list(obj.scores()), dtype=float)
    return np.array(list(obj.scores(parameter)), dtype=float)


def per_chromosome(values, hic):
    out = []
    for chromosome in hic.chromosomes():
        start, stop = hic.chromosome_bins[chromosome]
        out.append(np.asarray(values)[start:stop])
    return out


def score_regions(values, chromosome='chr1', bin_size=BIN_SIZE, field='score'):
    regions = []
    for i, v in enumerate(values):
        r = GenomicRegion(chromosome=chromosome, start=i * bin_size + 1, end=(i + 1) * bin_size)
        setattr(r, field, v)
        regions.append(r)
    return regions


def boundary_tuples(boundaries):
    return [(r.chromosome, r.start, r.end) for r in boundaries.regions]


@pytest.fixture(autouse=True)
def _quiet():
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        yield


# ---------------------------------------------------------------------------
# score tables
# ---------------------------------------------------------------------------

class TestRegionScoreTable:
    def test_scores(self):
        t = RegionScoreTable()
        t.add_regions(make_regions((('chr1', 4),)))
        t.region_data('score', [1., 2., 3., 4.])
        assert list(t.scores()) == [1., 2., 3., 4.]
        assert [r.score for r in t.regions] == [1., 2., 3., 4.]
        t.close()

    def test_additional_fields_kept(self):
        t = RegionScoreTable(additional_fields={'foo': tables.Int32Col(pos=1)})
        t.add_regions(make_regions((('chr1', 2),)))
        t.region_data('foo', [5, 6])
        assert list(t.region_data('foo')) == [5, 6]
        assert list(t.scores()) == [0., 0.]
        t.close()

    def test_persistence(self, tmpdir):
        file_name = str(tmpdir.join('scores.h5'))
        t = RegionScoreTable(file_name=file_name, mode='w')
        t.add_regions(make_regions((('chr1', 3),)))
        t.region_data('score', [1., -1., 0.5])
        t.close()
        t = fanc.load(file_name)
        assert type(t) is RegionScoreTable
        assert list(t.scores()) == [1., -1., 0.5]
        t.close()

    def test_does_not_mutate_additional_fields(self):
        fields = {'foo': tables.Int32Col(pos=1)}
        t = RegionScoreTable(additional_fields=fields)
        t.close()
        assert list(fields) == ['foo']

    def test_scores_returns_list(self):
        t = RegionScoreTable()
        t.add_regions(make_regions((('chr1', 2),)))
        scores = t.scores()
        t.close()
        assert isinstance(scores, list)


class TestRegionMultiScoreTable:
    def test_score_fields(self):
        t = RegionMultiScoreTable(['a', 'b'])
        t.add_regions(make_regions((('chr1', 3),)))
        t.region_data('a', [1, 2, 3])
        t.region_data('b', [4, 5, 6])
        regions = list(t.regions)
        assert [r.a for r in regions] == [1, 2, 3]
        assert [r.b for r in regions] == [4, 5, 6]
        t.close()

    def test_additional_fields(self):
        t = RegionMultiScoreTable(['a'], additional_fields={'foo': tables.Int32Col(pos=1)})
        t.add_regions(make_regions((('chr1', 2),)))
        t.region_data('foo', [7, 8])
        t.region_data('a', [0.5, 1.5])
        assert [(r.a, r.foo) for r in t.regions] == [(0.5, 7), (1.5, 8)]
        t.close()

    def test_no_score_fields(self):
        t = RegionMultiScoreTable()
        t.add_regions(make_regions((('chr1', 3),)))
        assert len(t.regions) == 3
        with pytest.raises(KeyError):
            t.region_data('a')
        t.close()


@pytest.fixture
def parameter_table():
    t = RegionScoreParameterTable(parameter_values=[10, 20], parameter_prefix='p_')
    t.add_regions([GenomicRegion(chromosome='chr1', start=1, end=100, strand=1),
                   GenomicRegion(chromosome='chr1', start=101, end=200, strand=-1),
                   GenomicRegion(chromosome='chr2', start=1, end=100, strand=1)])
    t.scores(10, [1., 2., 3.])
    t.scores(20, [-1., np.nan, 0.5])
    yield t
    t.close()


class TestRegionScoreParameterTable:
    def test_fields_and_meta(self, parameter_table):
        assert parameter_table._score_field_converter() == ['p_10', 'p_20']
        assert parameter_table._score_field_converter([5]) == ['p_5']
        assert parameter_table.meta['parameter_values'] == [10, 20]
        assert parameter_table.meta['parameter_prefix'] == 'p_'

    def test_scores(self, parameter_table):
        assert list(parameter_table.scores(10)) == [1., 2., 3.]
        s = np.array(list(parameter_table.scores(20)))
        assert s[0] == -1. and np.isnan(s[1]) and s[2] == 0.5

    def test_unknown_parameter(self, parameter_table):
        with pytest.raises(KeyError):
            parameter_table.scores(30)

    def test_wrong_number_of_scores(self, parameter_table):
        with pytest.raises(ValueError):
            parameter_table.scores(10, [1., 2.])

    def test_reload(self, tmpdir):
        file_name = str(tmpdir.join('p.h5'))
        t = RegionScoreParameterTable(parameter_values=[10, 20], parameter_prefix='p_',
                                      file_name=file_name, mode='w')
        t.add_regions(make_regions((('chr1', 2),)))
        t.scores(20, [3., 4.])
        t.close()

        t = fanc.load(file_name, mode='r')
        assert type(t) is RegionScoreParameterTable
        assert t._parameter_prefix == 'p_'
        assert list(t._parameters) == [10, 20]
        assert t._score_fields == ['p_10', 'p_20']
        assert list(t.scores(20)) == [3., 4.]
        t.close()

    def test_score_regions(self, parameter_table, tmpdir):
        file_name = str(tmpdir.join('r.h5'))
        r = parameter_table.score_regions(10, file_name=file_name, mode='w')
        assert isinstance(r, RegionScoreTable)
        regions = list(r.regions)
        assert [x.score for x in regions] == [1., 2., 3.]
        assert [(x.chromosome, x.start, x.end, x.strand) for x in regions] == \
               [('chr1', 1, 100, 1), ('chr1', 101, 200, -1), ('chr2', 1, 100, 1)]
        r.close()
        assert os.path.exists(file_name)

    def test_score_matrix(self, parameter_table):
        m = parameter_table.score_matrix()
        assert m.shape == (3, 2)
        assert m.columns == ['p_10', 'p_20']
        assert len(m.row_regions) == 3
        np.testing.assert_array_equal(np.asarray(m[:, 0]), [1., 2., 3.])

    def test_score_matrix_subset(self, parameter_table):
        m = parameter_table.score_matrix(region='chr1', parameters=[20])
        assert m.shape == (2, 1)
        assert m.columns == ['p_20']
        assert [r.chromosome for r in m.row_regions] == ['chr1', 'chr1']
        assert m[0, 0] == -1.

    def test_to_bed(self, parameter_table, tmpdir):
        file_name = str(tmpdir.join('s.bed'))
        assert parameter_table.to_bed(file_name, 10) == file_name
        with open(file_name) as f:
            lines = [line.split('\t') for line in f.read().splitlines()]
        assert [(l[0], int(l[2]), float(l[4])) for l in lines] == \
               [('chr1', 100, 1.), ('chr1', 200, 2.), ('chr2', 100, 3.)]

    def test_to_bed_coordinates(self, parameter_table, tmpdir):
        file_name = str(tmpdir.join('s.bed'))
        parameter_table.to_bed(file_name, 10)
        with open(file_name) as f:
            starts = [int(line.split('\t')[1]) for line in f.read().splitlines()]
        assert starts == [0, 100, 0]

    def test_to_bed_subset(self, parameter_table, tmpdir):
        file_name = str(tmpdir.join('s.bed'))
        parameter_table.to_bed(file_name, 10, subset='chr2')
        with open(file_name) as f:
            lines = f.read().splitlines()
        assert len(lines) == 1 and lines[0].startswith('chr2')

    def test_to_gff(self, parameter_table, tmpdir):
        file_name = str(tmpdir.join('s.gff'))
        assert parameter_table.to_gff(file_name, 10, subset='chr1') == file_name
        with open(file_name) as f:
            lines = [line.split('\t') for line in f.read().splitlines()]
        assert [(l[0], int(l[4]), float(l[5])) for l in lines] == \
               [('chr1', 100, 1.), ('chr1', 200, 2.)]

    def test_to_gff_coordinates(self, parameter_table, tmpdir):
        file_name = str(tmpdir.join('s.gff'))
        parameter_table.to_gff(file_name, 10)
        with open(file_name) as f:
            starts = [int(line.split('\t')[3]) for line in f.read().splitlines()]
        assert starts == [1, 101, 1]

    def test_to_bigwig(self, parameter_table, tmpdir):
        import pyBigWig
        file_name = str(tmpdir.join('s.bw'))
        assert parameter_table.to_bigwig(file_name, 10) == file_name
        bw = pyBigWig.open(file_name)
        try:
            assert bw.chroms() == {'chr1': 200, 'chr2': 100}
            assert bw.intervals('chr1') == ((0, 100, 1.), (100, 200, 2.))
            assert bw.intervals('chr2') == ((0, 100, 3.),)
        finally:
            bw.close()

    @pytest.mark.parametrize('cls', [RegionScoreParameterTable, InsulationScores,
                                     DirectionalityIndexes])
    def test_empty(self, cls, tmpdir):
        file_name = str(tmpdir.join('empty.h5'))
        t = cls(file_name=file_name, mode='w')
        t.close()
        t = fanc.load(file_name)
        assert isinstance(t, cls)
        t.close()


# ---------------------------------------------------------------------------
# insulation score
# ---------------------------------------------------------------------------

def insulation(hic, window_sizes, **kwargs):
    kwargs.setdefault('normalise', False)
    kwargs.setdefault('log', False)
    return InsulationScores.from_hic(hic, window_sizes, **kwargs)


class TestInsulationScores:
    @pytest.mark.parametrize('window_size', [200, 400, 600, 1000])
    @pytest.mark.parametrize('window_offset', [0, 1, 2])
    def test_raw_matches_reference(self, window_size, window_offset):
        # unmappable bins inside and at the end of a chromosome
        hic = make_hic((('chr1', 20), ('chr2', 16)), skip=(9, 25, 35))
        ins = insulation(hic, window_size, window_offset=window_offset)
        expected = np.concatenate(ref_insulation_raw(hic, window_size, window_offset=window_offset))
        np.testing.assert_allclose(scores_of(ins, window_size), expected, rtol=1e-5)
        hic.close()
        ins.close()

    @pytest.mark.parametrize('na_threshold', [0., 0.2, 0.5, 1.])
    def test_na_threshold(self, na_threshold):
        hic = make_hic((('chr1', 30),), skip=(10, 11, 14))
        ins = insulation(hic, 800, na_threshold=na_threshold)
        expected = np.concatenate(ref_insulation_raw(hic, 800, na_threshold=na_threshold))
        np.testing.assert_allclose(scores_of(ins, 800), expected, rtol=1e-5)
        if na_threshold == 0.:
            assert np.isnan(scores_of(ins, 800)[8:16]).all()
        hic.close()
        ins.close()

    def test_short_chromosome_all_nan(self):
        hic = make_hic((('chr1', 20), ('chr2', 4)))
        ins = insulation(hic, 600)
        s = scores_of(ins, 600)
        assert np.isnan(s[20:]).all()
        assert np.isfinite(s[3:17]).all()
        hic.close()
        ins.close()

    def test_multiple_window_sizes(self):
        hic = make_hic((('chr1', 20),), skip=(7,))
        ins = insulation(hic, [600, 400])
        assert ins.window_sizes == [400, 600]
        assert ins._score_fields == ['insulation_400', 'insulation_600']
        for w in (400, 600):
            single = insulation(hic, w)
            np.testing.assert_array_equal(scores_of(ins, w), scores_of(single, w))
            single.close()
        hic.close()
        ins.close()

    def test_uses_normalised_weights(self):
        hic = make_hic((('chr1', 20),))
        bias = np.linspace(0.5, 2., 20)
        hic.region_data('bias', bias)
        ins = insulation(hic, 600)
        expected = np.concatenate(ref_insulation_raw(hic, 600))
        np.testing.assert_allclose(scores_of(ins, 600), expected, rtol=1e-5)
        hic.close()
        ins.close()

    def test_mirror_symmetry(self):
        hic = make_hic((('chr1', 25),), skip=(6,))
        rev = make_hic((('chr1', 25),), skip=(18,), reverse=True)
        a = scores_of(insulation(hic, 600), 600)
        b = scores_of(insulation(rev, 600), 600)
        np.testing.assert_allclose(a, b[::-1], rtol=1e-5)
        hic.close()
        rev.close()

    def test_identical_chromosomes(self):
        hic = make_hic((('chr1', 20), ('chr2', 20)))
        s = scores_of(insulation(hic, 600, normalise=True, log=True), 600)
        np.testing.assert_array_equal(s[:20], s[20:])
        hic.close()

    def test_normalise_chromosome_mean(self):
        hic = make_hic((('chr1', 20), ('chr2', 16)), skip=(9,))
        raw = ref_insulation_raw(hic, 600)
        s = scores_of(insulation(hic, 600, normalise=True), 600)
        expected = np.concatenate([r / np.nanmean(r) for r in raw])
        np.testing.assert_allclose(s, expected, rtol=1e-5)
        # default: normalise and log2
        s = scores_of(InsulationScores.from_hic(hic, 600), 600)
        np.testing.assert_allclose(s, np.log2(expected), rtol=1e-5, atol=1e-6)
        hic.close()

    def test_subtract_mean(self):
        hic = make_hic((('chr1', 20),))
        raw = ref_insulation_raw(hic, 600)[0]
        s = scores_of(insulation(hic, 600, normalise=True, subtract_mean=True), 600)
        np.testing.assert_allclose(s, raw - np.nanmean(raw), rtol=1e-5, atol=1e-6)
        assert abs(np.nanmean(s)) < 1e-5
        hic.close()

    def test_geometric_mean(self):
        from scipy.stats import gmean
        hic = make_hic((('chr1', 20),))
        raw = ref_insulation_raw(hic, 600)[0]
        s = scores_of(insulation(hic, 600, normalise=True, geometric_mean=True, log=True), 600)
        expected = np.log2(raw / gmean(raw[np.isfinite(raw)]))
        np.testing.assert_allclose(s, expected, rtol=1e-5, atol=1e-6)
        # log2 scores are centred at exactly 0 with the geometric mean
        assert abs(np.nanmean(s)) < 1e-5
        hic.close()

    def test_trimmed_mean(self):
        from scipy.stats import trim_mean
        hic = make_hic((('chr1', 30),))
        raw = ref_insulation_raw(hic, 600)[0]
        s = scores_of(insulation(hic, 600, normalise=True, trim_mean_proportion=0.2), 600)
        finite = raw[np.isfinite(raw)]
        np.testing.assert_allclose(s, raw / trim_mean(finite, 0.2), rtol=1e-5)
        with pytest.raises(ValueError):
            insulation(hic, 600, normalise=True, trim_mean_proportion=0.5)
        hic.close()

    def test_normalisation_window(self):
        hic = make_hic((('chr1', 30),))
        raw = ref_insulation_raw(hic, 600)[0]
        s = scores_of(insulation(hic, 600, normalise=True, normalisation_window=4), 600)
        expected = np.empty_like(raw)
        for i in range(len(raw)):
            window = raw[max(0, i - 4):i + 5]
            expected[i] = raw[i] / np.mean(window[np.isfinite(window)])
        np.testing.assert_allclose(s, expected, rtol=1e-5)
        hic.close()

    def test_toeplitz_is_flat(self):
        hic = make_hic((('chr1', 20), ('chr2', 20)), weight=toeplitz_weight)
        s = scores_of(InsulationScores.from_hic(hic, 600), 600)
        finite = s[np.isfinite(s)]
        assert len(finite) == 28
        np.testing.assert_allclose(finite, 0., atol=1e-6)
        hic.close()

    def test_impute_matches_reference_small_window(self):
        hic = make_hic((('chr1', 20),), skip=(9,))
        s = scores_of(insulation(hic, 400, impute_missing=True), 400)
        expected = ref_insulation_raw(hic, 400, impute_missing=True)[0]
        np.testing.assert_allclose(s, expected, rtol=1e-5)
        hic.close()

    def test_impute_fills_unmappable_windows(self):
        hic = make_hic((('chr1', 30),), skip=(12, 13, 14, 15))
        plain = scores_of(insulation(hic, 600), 600)
        imputed = scores_of(insulation(hic, 600, impute_missing=True), 600)
        assert np.isnan(plain[13:15]).all()
        assert np.isfinite(imputed[3:27]).all()
        assert np.isnan(imputed[:3]).all() and np.isnan(imputed[27:]).all()
        hic.close()

    @pytest.mark.parametrize('window_size', [600, 1000, 1400])
    def test_impute_matches_reference(self, window_size):
        """DOM-3"""
        hic = make_hic((('chr1', 20),), skip=(9,))
        s = scores_of(insulation(hic, window_size, impute_missing=True), window_size)
        expected = ref_insulation_raw(hic, window_size, impute_missing=True)[0]
        np.testing.assert_allclose(s, expected, rtol=1e-5)
        hic.close()

    def test_impute_multiple_window_sizes(self):
        """DOM-2"""
        hic = make_hic((('chr1', 20),), skip=(9,))
        multi = insulation(hic, [200, 400], impute_missing=True)
        single = insulation(hic, 400, impute_missing=True)
        np.testing.assert_allclose(scores_of(multi, 400), scores_of(single, 400), rtol=1e-5)
        hic.close()

    def test_persistence(self, tmpdir):
        file_name = str(tmpdir.join('ins.h5'))
        hic = make_hic((('chr1', 20),))
        ins = InsulationScores.from_hic(hic, [400, 600], file_name=file_name)
        expected = scores_of(ins, 600)
        ins.close()
        ins = fanc.load(file_name)
        assert type(ins) is InsulationScores
        assert ins.window_sizes == [400, 600]
        np.testing.assert_array_equal(scores_of(ins, 600), expected)
        ins.close()
        hic.close()

    def test_tmpdir(self, tmpdir):
        file_name = str(tmpdir.join('ins.h5'))
        hic = make_hic((('chr1', 20),))
        ins = InsulationScores.from_hic(hic, 400, file_name=file_name, tmpdir=str(tmpdir))
        ins.close()
        ins = fanc.load(file_name)
        assert ins.window_sizes == [400]
        ins.close()
        hic.close()

    def test_cooler_input(self, tmpdir):
        pytest.importorskip('cooler')
        from fanc.compatibility.cooler import to_cooler
        file_name = str(tmpdir.join('m.cool'))
        hic = make_hic((('chr1', 20), ('chr2', 15)), skip=(4,),
                       weight=lambda i, j: float((i * 7 + j * 13) % 17 + 1))
        to_cooler(hic, file_name, balance=False, multires=False)
        cool = fanc.load(file_name)
        ins = insulation(cool, 600)
        np.testing.assert_allclose(scores_of(ins, 600), scores_of(insulation(hic, 600), 600),
                                   rtol=1e-5)
        di = DirectionalityIndexes.from_hic(cool, 600)
        np.testing.assert_allclose(scores_of(di, 600),
                                   scores_of(DirectionalityIndexes.from_hic(hic, 600), 600),
                                   rtol=1e-5)
        hic.close()

    def test_subtract_mean_with_log(self):
        """DOM-9: log2 after mean subtraction would make half the scores NaN."""
        hic = make_hic((('chr1', 20),))
        with pytest.raises(ValueError):
            InsulationScores.from_hic(hic, 600, subtract_mean=True)
        # without normalisation, subtract_mean has no effect
        InsulationScores.from_hic(hic, 600, subtract_mean=True, normalise=False).close()
        hic.close()

    def test_negative_offset(self):
        hic = make_hic((('chr1', 20),))
        with pytest.raises(ValueError):
            insulation(hic, 600, window_offset=-1)
        hic.close()

    def test_geometric_mean_without_normalisation(self):
        """DOM-17"""
        hic = make_hic((('chr1', 20),), weight=lambda i, j: 0. if 8 <= i < 10 and 10 < j <= 12
                       else patterned_weight(i, j))
        plain = scores_of(insulation(hic, 400), 400)
        assert plain[10] == 0.
        geo = scores_of(insulation(hic, 400, geometric_mean=True), 400)
        np.testing.assert_array_equal(geo, plain)
        hic.close()

    def test_window_smaller_than_two_bins(self):
        hic = make_hic((('chr1', 20),))
        with pytest.raises(ValueError):
            insulation(hic, 100)


class TestInsulationScore:
    def test_from_hic(self, tmpdir):
        file_name = str(tmpdir.join('ins.h5'))
        hic = make_hic((('chr1', 20), ('chr2', 10)), skip=(5,))
        ins = InsulationScore.from_hic(hic, 600, file_name=file_name, normalise=False, log=False)
        expected = np.concatenate(ref_insulation_raw(hic, 600))
        np.testing.assert_allclose(scores_of(ins), expected, rtol=1e-5)
        ins.close()
        ins = fanc.load(file_name)
        assert type(ins) is InsulationScore
        np.testing.assert_allclose(scores_of(ins), expected, rtol=1e-5)
        ins.close()
        hic.close()

    def test_from_hic_closes_intermediate(self, monkeypatch):
        created = []
        original = InsulationScores.from_hic.__func__

        def recording(cls, *args, **kwargs):
            obj = original(cls, *args, **kwargs)
            created.append(obj)
            return obj

        monkeypatch.setattr(InsulationScores, 'from_hic', classmethod(recording))
        hic = make_hic((('chr1', 20),))
        ins = InsulationScore.from_hic(hic, 600)
        ins.close()
        hic.close()
        assert len(created) == 1
        assert not created[0].file.isopen

    def test_boundaries(self):
        hic = make_hic((('chr1', 40),), weight=tad_weight)
        ins = InsulationScore.from_hic(hic, 600)
        b = ins.boundaries()
        assert isinstance(b, Boundaries)
        assert [r.start for r in b.regions] == [1001, 2001, 3001]
        b.close()
        ins.close()
        hic.close()


# ---------------------------------------------------------------------------
# directionality index
# ---------------------------------------------------------------------------

def tad_weight(i, j, tad_size=10):
    """Toeplitz background with 5x enrichment inside TADs of tad_size bins."""
    w = 10.0 / (1 + j - i)
    if i // tad_size == j // tad_size:
        w *= 5
    return w


class TestDirectionalityIndexes:
    @pytest.mark.parametrize('window_size', [400, 600, 1000, 1400])
    def test_matches_reference(self, window_size):
        # unmappable bins in the interior, near and at chromosome ends
        hic = make_hic((('chr1', 30), ('chr2', 25)), skip=(1, 12, 20, 29, 32, 40, 54))
        di = DirectionalityIndexes.from_hic(hic, window_size)
        expected = np.concatenate(ref_directionality(hic, window_size))
        got = scores_of(di, window_size)
        np.testing.assert_allclose(got, expected, rtol=1e-5)
        assert np.isfinite(got).sum() > 20
        hic.close()
        di.close()

    def test_tad_sign(self):
        hic = make_hic((('chr1', 40),), weight=tad_weight)
        s = scores_of(DirectionalityIndexes.from_hic(hic, 600), 600)
        # first bins of a TAD look downstream, last bins look upstream
        for start in (10, 20):
            assert s[start] > 0
            assert s[start - 1] < 0
        hic.close()

    def test_multiple_window_sizes(self):
        hic = make_hic((('chr1', 30),), skip=(12,))
        di = DirectionalityIndexes.from_hic(hic, [1000, 400])
        assert di.window_sizes == [1000, 400]
        for w in (400, 1000):
            single = DirectionalityIndexes.from_hic(hic, w)
            np.testing.assert_array_equal(scores_of(di, w), scores_of(single, w))
            single.close()
        hic.close()
        di.close()

    def test_edges_kwargs_and_weight_field(self):
        hic = make_hic((('chr1', 30),))
        hic.region_data('bias', np.linspace(0.5, 2., 30))
        normed = scores_of(DirectionalityIndexes.from_hic(hic, 600), 600)
        raw = scores_of(DirectionalityIndexes.from_hic(hic, 600, norm=False), 600)
        explicit = scores_of(DirectionalityIndexes.from_hic(hic, 600, weight_field='weight'), 600)
        np.testing.assert_array_equal(normed, explicit)
        np.testing.assert_allclose(raw, ref_directionality(hic, 600, norm=False)[0], rtol=1e-5)
        np.testing.assert_allclose(normed, ref_directionality(hic, 600)[0], rtol=1e-5)
        assert not np.allclose(raw[5:25], normed[5:25])
        hic.close()

    def test_persistence(self, tmpdir):
        file_name = str(tmpdir.join('di.h5'))
        hic = make_hic((('chr1', 20),))
        di = DirectionalityIndexes.from_hic(hic, [400, 600], file_name=file_name)
        expected = scores_of(di, 400)
        di.close()
        di = fanc.load(file_name)
        assert type(di) is DirectionalityIndexes
        assert di.window_sizes == [400, 600]
        assert di._score_fields == ['directionality_400', 'directionality_600']
        np.testing.assert_array_equal(scores_of(di, 400), expected)
        di.close()
        hic.close()

    def test_toeplitz_is_zero(self):
        """DOM-4: windows shortened at chromosome ends are scaled symmetrically."""
        hic = make_hic((('chr1', 20), ('chr2', 20)), weight=toeplitz_weight)
        s = scores_of(DirectionalityIndexes.from_hic(hic, 1000), 1000)
        np.testing.assert_allclose(s[np.isfinite(s)], 0., atol=1e-9)
        # w = 5: bins closer than w/2 to a chromosome end have too small windows
        expected_nan = [0, 1, 2, 17, 18, 19]
        assert list(np.flatnonzero(np.isnan(s[:20]))) == expected_nan
        assert list(np.flatnonzero(np.isnan(s[20:]))) == expected_nan
        hic.close()

    def test_identical_chromosomes(self):
        """DOM-5: windows do not extend into neighbouring chromosomes."""
        hic = make_hic((('chr1', 20), ('chr2', 20)))
        s = scores_of(DirectionalityIndexes.from_hic(hic, 600), 600)
        np.testing.assert_array_equal(s[:20], s[20:])
        hic.close()

    def test_mirror_symmetry(self):
        hic = make_hic((('chr1', 30),), skip=(20,))
        rev = make_hic((('chr1', 30),), skip=(9,), reverse=True)
        # DOM-6: the downstream window is i+1..i+w, mirroring i-w..i-1
        a = scores_of(DirectionalityIndexes.from_hic(hic, 1000), 1000)
        b = scores_of(DirectionalityIndexes.from_hic(rev, 1000), 1000)
        np.testing.assert_allclose(a, -b[::-1], rtol=1e-5)
        hic.close()
        rev.close()

    def test_unmappable_bin_is_nan(self):
        """DOM-7"""
        hic = make_hic((('chr1', 30),), skip=(15,))
        s = scores_of(DirectionalityIndexes.from_hic(hic, 600), 600)
        assert np.isnan(s[15])
        hic.close()

    def test_window_smaller_than_two_bins(self):
        hic = make_hic((('chr1', 20),))
        with pytest.raises(ValueError):
            DirectionalityIndexes.from_hic(hic, 100)
        hic.close()


class TestDirectionalityIndex:
    def test_from_hic(self, tmpdir):
        file_name = str(tmpdir.join('di.h5'))
        hic = make_hic((('chr1', 20),))
        di = DirectionalityIndex.from_hic(hic, 600, file_name=file_name)
        expected = scores_of(DirectionalityIndexes.from_hic(hic, 600), 600)
        np.testing.assert_array_equal(scores_of(di), expected)
        di.close()
        hic.close()

    def test_load_empty(self, tmpdir):
        file_name = str(tmpdir.join('di.h5'))
        DirectionalityIndex(file_name=file_name, mode='w').close()
        di = fanc.load(file_name)
        assert type(di) is DirectionalityIndex
        di.close()


# ---------------------------------------------------------------------------
# boundaries
# ---------------------------------------------------------------------------

def cosine(n=60, period=20, phase=0.):
    return list(np.cos(2 * np.pi * (np.arange(n) - phase) / period))


class TestBoundaries:
    def test_nan_at_delta_edges(self):
        """DOM-1: the delta vector is NaN at its ends, which newer SciPy rejected."""
        b = Boundaries.from_insulation_score(score_regions(cosine()))
        assert len(b.regions) == 3
        b.close()

    def test_minima(self):
        b = Boundaries.from_insulation_score(score_regions(cosine()))
        assert boundary_tuples(b) == [('chr1', 1001, 1100), ('chr1', 3001, 3100),
                                      ('chr1', 5001, 5100)]
        scores = [r.score for r in b.regions]
        # the maxima next to the first and last minimum lie in the NaN margins
        # of the delta vector, so these minima have no score (DOM-12)
        assert np.isnan(scores[0]) and np.isnan(scores[2])
        assert scores[1] > 0
        b.close()

    def test_maxima(self):
        b = Boundaries.from_insulation_score(score_regions(cosine()), call_maxima=True)
        assert [r.start for r in b.regions] == [2001, 4001]
        b.close()

    def test_min_score(self):
        # minima get shallower along the vector
        x = np.array(cosine(100)) * np.linspace(2, 0.5, 100)
        b = Boundaries.from_insulation_score(score_regions(x))
        all_scores = {r.start: r.score for r in b.regions if np.isfinite(r.score)}
        b.close()
        assert len(all_scores) == 3
        # threshold halfway between the two lowest distinct scores (avoids
        # float32 storage ties)
        distinct = sorted(set(all_scores.values()))
        threshold = (distinct[0] + distinct[1]) / 2
        b = Boundaries.from_insulation_score(score_regions(x), min_score=threshold)
        kept = sorted(r.start for r in b.regions if np.isfinite(r.score))
        assert kept == sorted(s for s, v in all_scores.items() if v >= threshold)
        assert 0 < len(kept) < len(all_scores)
        b.close()

    def test_log(self):
        x = 2 ** (np.array(cosine()) + 2)
        a = Boundaries.from_insulation_score(score_regions(x), log=True)
        b = Boundaries.from_insulation_score(score_regions(np.log2(x)))
        assert boundary_tuples(a) == boundary_tuples(b)
        assert [r.score for r in a.regions] == pytest.approx([r.score for r in b.regions],
                                                             nan_ok=True)
        a.close()
        b.close()

    def test_score_field(self):
        b = Boundaries.from_insulation_score(score_regions(cosine(), field='foo'),
                                             score_field='foo')
        assert [r.start for r in b.regions] == [1001, 3001, 5001]
        b.close()

    def test_delta_window(self):
        # the minimum at bin 70 is too close to the end for a delta window of 5
        b = Boundaries.from_insulation_score(score_regions(cosine(80)), delta_window=5)
        assert [r.start for r in b.regions] == [1001, 3001, 5001]
        b.close()
        b = Boundaries.from_insulation_score(score_regions(cosine(80)), delta_window=3)
        assert [r.start for r in b.regions] == [1001, 3001, 5001, 7001]
        b.close()

    def test_region_based_input(self):
        t = RegionScoreTable()
        t.add_regions(score_regions(cosine()))
        b = Boundaries.from_insulation_score(t)
        assert [r.start for r in b.regions] == [1001, 3001, 5001]
        b.close()
        t.close()

    def test_insulation_scores_input(self):
        t = InsulationScores(parameter_values=[100, 200], parameter_prefix='insulation_')
        t.add_regions(make_regions((('chr1', 60),)))
        t.scores(200, cosine())
        t.scores(100, cosine(phase=5))
        b = Boundaries.from_insulation_score(t, window_size=200)
        assert [r.start for r in b.regions] == [1001, 3001, 5001]
        b.close()
        b = Boundaries.from_insulation_score(t, window_size=100)
        assert [r.start for r in b.regions] == [1501, 3501]
        b.close()
        with pytest.raises(ValueError):
            Boundaries.from_insulation_score(t)
        t.close()

    def test_sub_bin_precision_integer_crossing(self):
        x = cosine(phase=0.5)  # minima exactly between two bins
        b = Boundaries.from_insulation_score(score_regions(x), sub_bin_precision=True)
        assert [r.end - r.start for r in b.regions] == [99, 99, 99]
        b.close()

    def test_output_file(self, tmpdir):
        file_name = str(tmpdir.join('b.h5'))
        b = Boundaries.from_insulation_score(score_regions(cosine()), file_name=file_name,
                                             mode='w')
        b.close()
        b = fanc.load(file_name)
        assert type(b) is Boundaries
        assert [r.start for r in b.regions] == [1001, 3001, 5001]
        b.close()

    def test_from_hic_insulation(self):
        hic = make_hic((('chr1', 40), ('chr2', 30)), weight=tad_weight)
        ins = InsulationScores.from_hic(hic, [600, 800])
        b = Boundaries.from_insulation_score(ins, window_size=600)
        assert boundary_tuples(b) == [('chr1', 1001, 1100), ('chr1', 2001, 2100),
                                      ('chr1', 3001, 3100), ('chr2', 1001, 1100),
                                      ('chr2', 2001, 2100)]
        b.close()
        ins.close()
        hic.close()

    def test_sub_bin_precision_minimum_at_bin(self):
        b = Boundaries.from_insulation_score(score_regions([abs(i - 10) for i in range(21)]),
                                             sub_bin_precision=True)
        assert boundary_tuples(b) == [('chr1', 1001, 1100)]
        b.close()

    def test_sub_bin_precision_minimum_between_bins(self):
        b = Boundaries.from_insulation_score(score_regions(cosine(phase=0.5)),
                                             sub_bin_precision=True)
        # the true minima lie on the border between bins 10|11, 30|31 and 50|51
        assert [r.start for r in b.regions] == [1051, 3051, 5051]
        b.close()

    def test_no_boundary_across_chromosomes(self):
        regions = (score_regions(np.linspace(10, 1, 15), chromosome='chr1') +
                   score_regions(np.linspace(1, 10, 15), chromosome='chr2'))
        b = Boundaries.from_insulation_score(regions)
        assert boundary_tuples(b) == []
        b.close()

    def test_score_independent_of_distant_values(self):
        # minima at bins 10 and 50; the inflection point upstream of bin 10 is
        # at bin 0, where the delta vector is NaN
        x = np.cos(2 * np.pi * (np.arange(60) + 10) / 40)
        y = x.copy()
        y[45:] *= 3  # change only the far end of the vector
        a = Boundaries.from_insulation_score(score_regions(x))
        b = Boundaries.from_insulation_score(score_regions(y))
        assert a.regions[0].start == b.regions[0].start == 1001
        score_a, score_b = a.regions[0].score, b.regions[0].score
        a.close()
        b.close()
        assert score_a == score_b or (np.isnan(score_a) and np.isnan(score_b))

    def test_min_score_drops_nan(self):
        regions = score_regions([abs(i - 10) for i in range(21)])
        b = Boundaries.from_insulation_score(regions)
        assert np.isnan(b.regions[0].score)
        b.close()
        b = Boundaries.from_insulation_score(regions, min_score=1.)
        assert len(b.regions) == 0
        b.close()

    def test_generator_input(self):
        b = Boundaries.from_insulation_score(r for r in score_regions(cosine()))
        assert [r.start for r in b.regions] == [1001, 3001, 5001]
        b.close()


def test_delta_window_mask_threshold():
    x = np.array([1, 2, 3, 4, np.nan, np.nan, 7, 8, 9, 10.])
    d = delta_window(x, 3)
    # downstream window of bin 3 is 2/3 missing, upstream window of bin 6 too
    assert np.isnan(d[3]) and np.isnan(d[6])


def test_delta_window_mask_threshold_end_margin():
    """DOM-14: full windows on both sides, so NaN margins are symmetric."""
    d = delta_window(np.arange(10.), 3)
    assert list(np.flatnonzero(np.isnan(d))) == [0, 1, 2, 7, 8, 9]
    np.testing.assert_allclose(d[3:7], 4.)


# ---------------------------------------------------------------------------
# maxima callers (DOM-1, DOM-12)
# ---------------------------------------------------------------------------

class TestNanSavgolFilter:
    def test_finite_matches_scipy(self):
        from scipy.signal import savgol_filter
        x = np.sin(np.linspace(0, 6, 40))
        for deriv in (0, 1, 2):
            np.testing.assert_allclose(nan_savgol_filter(x, 7, 2, deriv=deriv),
                                       savgol_filter(x, 7, 2, deriv=deriv))

    def test_nan_propagation(self):
        from scipy.signal import savgol_filter
        x = np.sin(np.linspace(0, 6, 40))
        x[[0, 20]] = np.nan
        y = nan_savgol_filter(x, 7, 2, deriv=1)
        # edge fit (0-2) uses the first 7 values, interior values (3-) their
        # centred window
        expected_nan = set(range(0, 4)) | set(range(17, 24))
        assert set(np.flatnonzero(np.isnan(y))) == expected_nan
        clean = np.sin(np.linspace(0, 6, 40))
        ok = ~np.isnan(y)
        np.testing.assert_allclose(y[ok][3:], savgol_filter(clean, 7, 2, deriv=1)[ok][3:],
                                   rtol=1e-6, atol=1e-9)

    def test_too_short(self):
        y = nan_savgol_filter(np.arange(5.), 7, 2)
        assert len(y) == 5 and np.isnan(y).all()

    def test_short_chromosome_boundaries(self):
        # a chromosome shorter than the smoothing window yields no boundaries
        regions = score_regions(cosine(), chromosome='chr1') + \
                  score_regions([3., 1., 3.], chromosome='chr2')
        b = Boundaries.from_insulation_score(regions)
        assert [r.chromosome for r in b.regions] == ['chr1'] * 3
        b.close()


def test_maxima_caller_matrix_smoke():
    x = np.tile(np.array(cosine(60))[:, np.newaxis], (1, 12))
    x[:2] = np.nan
    m = maxima_callers.MaximaCallerMatrix(x, seed_delta_ix=10, seed_delta_window=7)
    m.filter(min_threshold=0, max_threshold=0, start=0, end=12)
    peaks, scores = m.get_peaks()
    assert len(peaks) == len(scores)


def test_getitem_interpolated_last_element():
    a = np.arange(5.)
    assert maxima_callers.getitem_interpolated(a, np.array([4.0]))[0] == 4.
    assert maxima_callers.getitem_interpolated(a, np.array([1.5]))[0] == 1.5


# ---------------------------------------------------------------------------
# command line (DOM-9, DOM-21)
# ---------------------------------------------------------------------------

@pytest.fixture
def hic_file(tmpdir):
    file_name = str(tmpdir.join('m.hic'))
    hic = make_hic((('chr1', 40), ('chr2', 30)), weight=tad_weight, skip=(25,),
                   file_name=file_name, mode='w')
    hic.close()
    return file_name


class TestDomainCommands:
    def test_insulation_subtract_requires_no_log(self, hic_file, tmpdir):
        from fanc.commands import fanc_commands
        out = str(tmpdir.join('ins.h5'))
        with pytest.raises(SystemExit):
            fanc_commands.insulation(['fanc', 'insulation', hic_file, out, '-w', '600', '-s'])
        fanc_commands.insulation(['fanc', 'insulation', hic_file, out, '-w', '600', '-s', '-L'])
        with fanc.load(out) as ins:
            s = scores_of(ins, 600)
        assert abs(np.nanmean(s[:40])) < 1e-5

    def test_insulation_and_boundaries(self, hic_file, tmpdir):
        from fanc.commands import fanc_commands
        out = str(tmpdir.join('ins.h5'))
        fanc_commands.insulation(['fanc', 'insulation', hic_file, out, '-w', '600', '800'])
        prefix = str(tmpdir.join('b'))
        fanc_commands.boundaries(['fanc', 'boundaries', out, prefix])
        ins = fanc.load(out)
        expected = {}
        for window in (600, 800):
            b = Boundaries.from_insulation_score(ins, window_size=window)
            # BED output is 0-based
            expected[window] = [(r.chromosome, r.start - 1, r.end) for r in b.regions]
            b.close()
        ins.close()
        for window in (600, 800):
            with open('{}_{}b.bed'.format(prefix, window)) as f:
                lines = [line.split('\t') for line in f.read().splitlines()]
            assert [(l[0], int(l[1]), int(l[2])) for l in lines] == expected[window]
            assert len(lines) >= 4
        single = str(tmpdir.join('single.bed'))
        fanc_commands.boundaries(['fanc', 'boundaries', out, single, '-w', '600'])
        with open(single) as f:
            lines = [line.split('\t') for line in f.read().splitlines()]
        assert [(l[0], int(l[1]), int(l[2])) for l in lines] == expected[600]

    def test_directionality_sub_region(self, hic_file, tmpdir):
        """DOM-21: sub-region output keeps the directionality_ score fields."""
        from fanc.commands import fanc_commands
        full = str(tmpdir.join('di.h5'))
        sub = str(tmpdir.join('di_chr2.h5'))
        fanc_commands.directionality(['fanc', 'directionality', hic_file, full, '-w', '600'])
        fanc_commands.directionality(['fanc', 'directionality', full, sub, '-w', '600',
                                      '-r', 'chr2'])
        with fanc.load(full) as di:
            expected = scores_of(di, 600)[40:]
        with fanc.load(sub) as di:
            assert type(di) is DirectionalityIndexes
            assert di._score_fields == ['directionality_600']
            np.testing.assert_array_equal(scores_of(di, 600), expected)


def test_maxima_caller_delta_filter():
    x = np.array(cosine(100)) * np.linspace(2, 0.5, 100)
    m = MaximaCallerDelta(x, window_size=3)
    peaks, scores = m.get_peaks()
    threshold = np.nanmedian(scores)
    m.filter(delta_score_thresh=threshold)
    kept, kept_scores = m.get_peaks()
    assert 0 < len(kept) < len(peaks)
    assert (kept_scores > threshold).all()
    m.filter()  # no threshold: unchanged
    assert len(m.get_peaks()[0]) == len(kept)
