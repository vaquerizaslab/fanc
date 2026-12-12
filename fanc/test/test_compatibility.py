"""
Tests for the hictkpy-based Cooler and Juicer readers
(fanc.compatibility.hictk, .cooler, .juicer).
"""
import os
import warnings

import numpy as np
import pytest

import fanc
from fanc.compatibility.cooler import CoolerHic, is_cooler, to_cooler
from fanc.compatibility.hictk import HictkHic, split_at_notation
from fanc.compatibility.juicer import JuicerHic, is_juicer
from fanc.hic import Hic
from fanc.matrix import Edge, RegionMatrixContainer
from genomic_regions import GenomicRegion

pytest.importorskip("hictkpy")

test_dir = os.path.dirname(os.path.realpath(__file__))
MATRIX_DIR = os.path.join(test_dir, 'test_matrix')
COOLER_FILE = os.path.join(MATRIX_DIR, 'test_cooler.hic')
JUICER_FILE = os.path.join(MATRIX_DIR, 'test_juicer.hic')
NATIVE_FILE = os.path.join(MATRIX_DIR, 'test_fanc.hic')


def _reference_edges():
    edges = {}
    with open(os.path.join(MATRIX_DIR, 'test_edges_uncorrected.txt')) as f:
        for line in f:
            fields = line.rstrip().split("\t")
            if len(fields) < 3 or np.isnan(float(fields[2])):
                continue
            edges[(int(fields[0]), int(fields[1]))] = float(fields[2])
    return edges


def _open(kind, **kwargs):
    if kind == 'cooler':
        return CoolerHic(COOLER_FILE, **kwargs)
    return JuicerHic(JUICER_FILE, resolution=1000000, **kwargs)


@pytest.fixture(scope='module')
def native():
    hic = Hic(NATIVE_FILE, mode='r')
    yield hic
    hic.close()


@pytest.fixture(scope='module', params=['cooler', 'juicer'])
def matrix(request):
    m = _open(request.param)
    yield m
    m.close()


def _write_cooler(path, chromosomes, pixels, weights=None):
    """Cooler file with 10bp bins; chromosomes: list of (name, length)."""
    cooler = pytest.importorskip("cooler")
    import pandas
    bins = []
    for name, length in chromosomes:
        for start in range(0, length, 10):
            bins.append((name, start, min(start + 10, length)))
    bins = pandas.DataFrame(bins, columns=['chrom', 'start', 'end'])
    if weights is not None:
        bins['weight'] = weights
    pixels = pandas.DataFrame(sorted(pixels), columns=['bin1_id', 'bin2_id', 'count'])
    cooler.create_cooler(path, bins, pixels)
    return bins


class TestCompleteness:
    @pytest.mark.parametrize('kind', ['cooler', 'juicer'])
    def test_all_edges_match_reference(self, kind):
        # the previous custom Juicer parser lost ~0.7% of the pixels
        reference = _reference_edges()
        with _open(kind) as m:
            edges = {(e.source, e.sink): e.weight
                     for e in m.edges(lazy=True, norm=False, check_valid=False)}
        assert set(edges) == set(reference)
        keys = sorted(reference)
        assert np.allclose([edges[k] for k in keys], [reference[k] for k in keys])

    @pytest.mark.parametrize('kind', ['cooler', 'juicer'])
    def test_edges_length(self, kind):
        with _open(kind) as m:
            assert len(m.edges) == len(_reference_edges())

    def test_single_bin_last_chromosome(self):
        # MT is a single 1Mb bin at the end of the matrix: hictk alone
        # returns no pixels for queries starting on it
        with _open('cooler') as m:
            assert m.matrix(('MT', 'MT'), norm=False)[0, 0] == 125
            edges = list(m.edges(('MT', 'MT'), norm=False))
            assert [(e.source, e.sink, e.weight) for e in edges] == [(3113, 3113, 125)]


class TestSingleBinChromosomes:
    def test_pixels_of_single_bin_chromosomes(self, tmpdir):
        path = str(tmpdir.join('single.cool'))
        # a: bins 0-2, b: bin 3 (single bin), c: bins 4-5, d: bin 6 (single bin, last)
        chromosomes = [('a', 25), ('b', 5), ('c', 12), ('d', 7)]
        pixels = [(0, 0, 1), (0, 3, 2), (1, 6, 3), (3, 3, 4), (3, 4, 5), (3, 6, 6),
                  (4, 5, 7), (5, 6, 8), (6, 6, 9)]
        _write_cooler(path, chromosomes, pixels)

        with CoolerHic(path) as m:
            assert m.normalisation == 'NONE'
            edges = sorted((e.source, e.sink, e.weight) for e in m.edges(norm=False))
            assert edges == sorted((a, b, float(c)) for a, b, c in pixels)

            dense = np.zeros((7, 7))
            for a, b, c in pixels:
                dense[a, b] = dense[b, a] = c
            assert np.array_equal(m.matrix(norm=False), dense)
            for key in [('b', 'b'), ('b', 'c'), ('c', 'b'), ('b', 'd'), ('d', 'd'),
                        ('a', 'b'), ('d', 'c'), 'b', 'd']:
                rows, cols = m._key_to_regions(key)
                rows = [r.ix for r in rows]
                cols = [r.ix for r in cols]
                assert np.array_equal(m.matrix(key, norm=False), dense[np.ix_(rows, cols)]), key


class TestAgainstNative:
    """Cooler and Juicer readers against the same data in FAN-C format."""

    @pytest.mark.parametrize('key', [
        ('2', '2'), ('2', '5'), ('5', '2'), '3', ('X', 'Y'), ('Y', 'X'),
        ('MT', 'MT'), ('Y', 'MT'), ('MT', 'Y'),
        ('2:1-50mb', '2:30mb-120mb'),
        ('2:30mb-120mb', '2:1-50mb'),
        ('2:10mb-100mb', '2:30mb-50mb'),   # rows contain columns
        ('2:30mb-50mb', '2:10mb-100mb'),   # columns contain rows
        ('2:1-20mb', '2:60mb-80mb'),       # disjoint
        ('2:60mb-80mb', '2:1-20mb'),
        ('2:5mb-6mb', '2:5mb-6mb'),
    ])
    def test_raw_matrix(self, matrix, native, key):
        # validity differs between formats (e.g. regions without KR weights
        # in the Juicer file), so compare all pixels
        expected = native.matrix(key, norm=False, mask=False, check_valid=False)
        observed = matrix.matrix(key, norm=False, mask=False, check_valid=False)
        assert observed.shape == expected.shape
        assert np.array_equal(np.asarray(observed), np.asarray(expected))

    def test_regions(self, matrix, native):
        observed = [(r.chromosome, r.start, r.end, r.ix) for r in matrix.regions(lazy=True)]
        expected = [(r.chromosome, r.start, r.end, r.ix) for r in native.regions(lazy=True)]
        assert observed == expected

    @pytest.mark.parametrize('region', ['2', '2:10mb-20mb', '2:10000001-20000000',
                                        '2:10000000-20000001', 'MT', 'Y:59mb-70mb'])
    def test_region_subset(self, matrix, native, region):
        observed = [(r.chromosome, r.start, r.end, r.ix) for r in matrix.regions(region)]
        expected = [(r.chromosome, r.start, r.end, r.ix) for r in native.regions(region)]
        assert observed == expected
        observed_bins, expected_bins = matrix.region_bins(region), native.region_bins(region)
        assert (observed_bins.start, observed_bins.stop) == (expected_bins.start, expected_bins.stop)


class TestEdges:
    @pytest.mark.parametrize('key', [('2', '2'), ('2', '5'), ('5', '2'),
                                     ('2:1-50mb', '2:30mb-120mb'), None])
    def test_lazy_equals_non_lazy(self, matrix, key):
        lazy = [(e.source, e.sink, e.weight) for e in matrix.edges(key, lazy=True)]
        edges = list(matrix.edges(key, lazy=False))
        assert [(e.source, e.sink, e.weight) for e in edges] == lazy
        for e in edges[:1000]:
            assert isinstance(e, Edge)
            assert e.source_node.ix == e.source and e.sink_node.ix == e.sink
            assert e.source <= e.sink

    def test_lazy_edge_nodes(self, matrix):
        for e in matrix.edges(('2', '5'), lazy=True):
            assert e.source_node.ix == e.source
            assert e.sink_node.chromosome == '5'
            break

    def test_getitem(self, matrix):
        all_edges = [(e.source, e.sink, e.weight)
                     for e in matrix._edges_iter(lazy=True)]
        for i in (0, 5, 40000, len(all_edges) - 1, -1):
            e = matrix.edges[i]
            assert (e.source, e.sink, e.weight) == all_edges[i]
        assert [(e.source, e.sink, e.weight) for e in matrix.edges[10:20:3]] == all_edges[10:20:3]
        assert [(e.source, e.sink, e.weight) for e in matrix.edges[[3, 1]]] == [all_edges[3], all_edges[1]]
        with pytest.raises(IndexError):
            matrix.edges[len(all_edges)]

    def test_get_regions(self, matrix):
        assert matrix.regions[5].ix == 5
        assert matrix.regions[-1].ix == len(matrix.regions) - 1
        assert [r.ix for r in matrix.regions[2:5]] == [2, 3, 4]
        with pytest.raises(IndexError):
            matrix.regions[len(matrix.regions)]


class TestNormalisation:
    def test_default_juicer_is_kr(self):
        with _open('juicer') as m:
            assert m.normalisation == 'KR'
            kr = m.normalisation_vector()
            valid = np.isfinite(kr) & (kr != 0)
            assert np.array_equal(m.mappable(), valid)
            assert np.allclose(m.bias_vector()[valid], 1 / kr[valid])
            assert np.all(m.bias_vector()[~valid] == 0)
            assert [r.valid for r in m.regions(lazy=True)] == valid.tolist()

    def test_juicer_at_notation(self):
        with JuicerHic(JUICER_FILE + '@1mb@VC') as m:
            assert m.normalisation == 'VC'
            assert m.bin_size == 1000000
            vc = m.normalisation_vector('2')
            start, end = m.chromosome_bins['2']
            assert len(vc) == end - start
            valid = np.isfinite(vc) & (vc != 0)
            assert np.allclose(m.bias_vector()[start:end][valid], 1 / vc[valid])

    def test_default_cooler_is_weight(self):
        cooler = pytest.importorskip("cooler")
        weights = cooler.Cooler(COOLER_FILE).bins()['weight'][:].values
        with _open('cooler') as m:
            assert m.normalisation == 'weight'
            assert np.allclose(m.bias_vector(), weights)
            assert np.allclose(m.normalisation_vector(divisive=False), weights)

    @pytest.mark.parametrize('kind', ['cooler', 'juicer'])
    def test_none(self, kind):
        with _open(kind, norm='NONE') as m:
            assert m.normalisation == 'NONE'
            assert np.all(m.bias_vector() == 1)
            assert all(r.valid for r in m.regions(lazy=True))
            normalised = sorted((e.source, e.sink, e.weight) for e in m.edges(lazy=True, norm=True))
            raw = sorted((e.source, e.sink, e.weight) for e in m.edges(lazy=True, norm=False))
            assert normalised == raw
            # without balancing weights, regions without contacts are unmappable
            has_contacts = np.zeros(len(m.regions), dtype=bool)
            for e in m.edges(lazy=True, norm=False):
                has_contacts[e.source] = has_contacts[e.sink] = True
            assert np.array_equal(m.mappable(), has_contacts)
            assert np.array_equal(m.mappable('2'), has_contacts[slice(*m.chromosome_bins['2'])])

    @pytest.mark.parametrize('kind', ['cooler', 'juicer'])
    def test_normalised_edges(self, kind):
        with _open(kind) as m:
            bias = m.bias_vector()
            valid = m.mappable()
            n = 0
            for e in m.edges(('2', '5'), lazy=True, norm=True):
                assert valid[e.source] and valid[e.sink]
                n += 1
            raw = {(e.source, e.sink): e.weight
                   for e in m.edges(('2', '5'), lazy=True, norm=False)}
            for e in m.edges(('2', '5'), lazy=False, norm=True):
                assert e.weight == pytest.approx(raw[(e.source, e.sink)] * bias[e.source] * bias[e.sink])
            assert n > 0

    @pytest.mark.parametrize('kind', ['cooler', 'juicer'])
    def test_unknown_normalisation(self, kind):
        with pytest.raises(ValueError, match="Cannot find normalisation"):
            _open(kind, norm='FOO')

    def test_missing_default_juicer_normalisation_warns(self, monkeypatch):
        monkeypatch.setattr(JuicerHic, '_default_normalisation', lambda self: 'SCALE')
        with pytest.warns(UserWarning, match="Default normalisation 'SCALE' not found"):
            m = _open('juicer')
        assert m.normalisation == 'NONE'
        m.close()

    def test_unbalanced_cooler_does_not_warn(self, tmpdir):
        path = str(tmpdir.join('unbalanced.cool'))
        _write_cooler(path, [('a', 30)], [(0, 1, 3)])
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            with CoolerHic(path) as m:
                assert m.normalisation == 'NONE'

    def test_invalid_weights(self, tmpdir):
        path = str(tmpdir.join('balanced.cool'))
        _write_cooler(path, [('a', 40)], [(0, 1, 3), (1, 2, 4), (2, 3, 5)],
                      weights=[0.5, np.nan, 2., 0.])
        with CoolerHic(path) as m:
            assert m.normalisation == 'weight'
            assert m.bias_vector().tolist() == [0.5, 0., 2., 0.]
            assert [r.valid for r in m.regions()] == [True, False, True, False]
            assert [r.bias for r in m.regions(lazy=True)] == [0.5, 0., 2., 0.]
            assert [(e.source, e.sink, e.weight) for e in m.edges()] == []
            assert [(e.source, e.sink, e.weight) for e in m.edges(check_valid=False)] == \
                   [(0, 1, 0.), (1, 2, 0.), (2, 3, 0.)]
            assert [(e.source, e.sink, e.weight) for e in m.edges(norm=False, check_valid=False)] == \
                   [(0, 1, 3.), (1, 2, 4.), (2, 3, 5.)]


class TestExpectedValues:
    @pytest.mark.parametrize('norm', [True, False])
    def test_vectorised_equals_generic(self, matrix, norm):
        observed = matrix.expected_values_and_marginals(norm=norm)
        expected = RegionMatrixContainer.expected_values_and_marginals(matrix, norm=norm)
        assert np.allclose(observed[0], expected[0])
        for chromosome in matrix.chromosomes():
            assert np.allclose(observed[1][chromosome], expected[1][chromosome])
        assert observed[2] == pytest.approx(expected[2])
        assert np.allclose(observed[3], expected[3])
        assert observed[4] == expected[4]

    def test_cached_per_norm(self, matrix):
        normalised = matrix.expected_values(norm=True)
        raw = matrix.expected_values(norm=False)
        assert not np.allclose(normalised[0][:5], raw[0][:5])
        assert matrix.expected_values(norm=True)[0] == normalised[0]
        assert matrix.expected_values(selected_chromosome='2', norm=False) == raw[1]['2']

    def test_oe(self, matrix):
        _, intra, inter = matrix.expected_values()
        m = matrix.matrix(('2', '2'), oe=True, mask=False)
        n = matrix.matrix(('2', '2'), mask=False)
        e = np.asarray(intra['2'])
        assert m[3, 5] == pytest.approx(n[3, 5] / e[2])
        m = matrix.matrix(('2', '5'), oe=True, mask=False)
        n = matrix.matrix(('2', '5'), mask=False)
        assert np.allclose(np.asarray(m), np.asarray(n) / inter)


class TestOpening:
    def test_split_at_notation(self):
        assert split_at_notation('foo.hic@1mb') == ('foo.hic', 1000000, None)
        assert split_at_notation('foo.hic@25kb@VC') == ('foo.hic', 25000, 'VC')
        assert split_at_notation('foo.hic') == ('foo.hic', None, None)
        with pytest.raises(ValueError):
            split_at_notation('foo.hic@1mb@VC@x')

    def test_existing_file_with_at(self, tmpdir):
        path = str(tmpdir.join('a@b.cool'))
        _write_cooler(path, [('a', 30)], [(0, 1, 3)])
        assert split_at_notation(path) == (path, None, None)
        assert is_cooler(path)
        with fanc.load(path) as m:
            assert isinstance(m, CoolerHic)

    def test_is_functions(self):
        assert is_cooler(COOLER_FILE)
        assert not is_cooler(JUICER_FILE)
        assert is_juicer(JUICER_FILE)
        assert is_juicer(JUICER_FILE + '@1mb')
        assert is_juicer(JUICER_FILE + '@1mb@VC')
        assert not is_juicer(COOLER_FILE)
        assert not is_cooler(NATIVE_FILE)
        assert not is_juicer(NATIVE_FILE)
        assert not is_cooler(os.path.join(MATRIX_DIR, 'does_not_exist.cool'))

    def test_load(self):
        with fanc.load(JUICER_FILE + '@1mb@VC') as m:
            assert isinstance(m, JuicerHic) and isinstance(m, HictkHic)
            assert m.normalisation == 'VC'
        with fanc.load(COOLER_FILE) as m:
            assert isinstance(m, CoolerHic)
        with fanc.load(COOLER_FILE + '@1mb@NONE') as m:
            assert isinstance(m, CoolerHic)
            assert m.normalisation == 'NONE'

    def test_juicer_resolutions(self):
        with pytest.warns(UserWarning, match="No resolution chosen"):
            m = JuicerHic(JUICER_FILE)
        bp, fragments = m.resolutions()
        assert m.bin_size == max(bp) == 2500000
        assert 1000000 in bp and fragments == []
        assert m.version == 8
        assert m.juicer_attributes['format'] == 'HIC'
        m.close()

    def test_wrong_resolution(self):
        with pytest.raises(ValueError, match="not supported"):
            JuicerHic(JUICER_FILE, resolution=1234)
        with pytest.raises(ValueError, match="not supported"):
            CoolerHic(COOLER_FILE, resolution=5000)
        with pytest.raises(ValueError, match="Conflicting"):
            JuicerHic(JUICER_FILE + '@1mb', resolution=500000)
        with pytest.raises(ValueError, match="Conflicting"):
            JuicerHic(JUICER_FILE + '@1mb@VC', norm='KR')

    def test_wrong_format(self):
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            with pytest.raises(ValueError, match="not a Cooler file"):
                CoolerHic(JUICER_FILE + '@1mb')
            with pytest.raises(ValueError, match="not a Juicer .hic file"):
                JuicerHic(COOLER_FILE)
            with pytest.raises(ValueError, match="not a Juicer .hic file"):
                JuicerHic(NATIVE_FILE)

    def test_mode_warning(self):
        with pytest.warns(UserWarning, match="read-only"):
            m = CoolerHic(COOLER_FILE, mode='a')
        m.close()

    @pytest.mark.parametrize('kind', ['cooler', 'juicer'])
    def test_tmpdir(self, kind, tmpdir):
        m = _open(kind, tmpdir=str(tmpdir))
        tmp_file = m.tmp_file_name
        assert tmp_file is not None and os.path.dirname(tmp_file) == str(tmpdir)
        assert os.path.exists(tmp_file)
        assert m.matrix(('MT', 'MT'), norm=False)[0, 0] == 125
        m.close()
        assert not os.path.exists(tmp_file)


@pytest.fixture(scope='module')
def mcool(tmpdir_factory):
    pytest.importorskip("cooler")
    nodes = []
    for chromosome, n_bins in (("chr1", 8), ("chr2", 4), ("chr3", 1)):
        for i in range(n_bins):
            nodes.append(GenomicRegion(chromosome=chromosome, start=i * 1000 + 1,
                                       end=(i + 1) * 1000))
    rng = np.random.default_rng(42)
    hic = Hic()
    hic.add_regions(nodes)
    hic.add_edges([Edge(source=i, sink=j, weight=int(rng.integers(1, 50)))
                   for i in range(len(nodes)) for j in range(i, len(nodes))])
    path = str(tmpdir_factory.mktemp('mcool').join('test.mcool'))
    to_cooler(hic, path, resolutions=[1000, 2000, 4000])
    yield path, hic
    hic.close()


# tiny matrices: cooler balancing does not converge, so all regions are masked
@pytest.mark.filterwarnings("ignore:No valid weight normalisation weights")
class TestMultiResolutionCooler:
    def test_to_cooler_returns_reader(self, mcool, tmpdir):
        path, hic = mcool
        with CoolerHic(path + '@1kb@NONE') as m:
            assert np.allclose(np.asarray(m.matrix(norm=False)), np.asarray(hic.matrix(norm=False)))
            assert [(r.chromosome, r.start, r.end) for r in m.regions] == \
                   [(r.chromosome, r.start, r.end) for r in hic.regions]

    @pytest.mark.parametrize('spec', ['{}@2kb', '{}::/resolutions/2000', '{}::resolutions/2000'])
    def test_resolution_selection(self, mcool, spec):
        path, hic = mcool
        name = spec.format(path)
        assert is_cooler(name)
        with fanc.load(name) as m:
            assert isinstance(m, CoolerHic)
            assert m.bin_size == 2000
            assert m.normalisation == 'weight'  # balanced by to_cooler
            assert len(m.regions) == 4 + 2 + 1
            # coarse matrix has the same total number of contacts
            observed = np.asarray(m.matrix(norm=False, mask=False, check_valid=False))
            expected = np.asarray(hic.matrix(norm=False, mask=False, check_valid=False))
            assert np.sum(np.triu(observed)) == np.sum(np.triu(expected))

    def test_resolution_argument(self, mcool):
        path, _ = mcool
        with CoolerHic(path, resolution=4000) as m:
            assert m.bin_size == 4000

    def test_default_resolution(self, mcool):
        path, _ = mcool
        assert is_cooler(path)
        with pytest.warns(UserWarning, match="No resolution chosen"):
            m = CoolerHic(path)
        assert m.bin_size == 4000
        m.close()


class TestForkSafety:
    """
    hictkpy runs a background logging thread: forking a process that has
    imported it can deadlock (seen with multiprocessing managers).
    """

    def test_managers_do_not_fork(self, monkeypatch):
        from fanc.tools.general import spawn_manager, WorkerMonitor

        def fail():
            raise AssertionError("os.fork() called")
        monkeypatch.setattr(os, 'fork', fail)

        manager = spawn_manager()
        try:
            lock = manager.Lock()
            queue = manager.Queue()
            with lock:
                queue.put(1)
            assert queue.get() == 1
            monitor = WorkerMonitor(manager=manager)
            monitor.increment()
            assert monitor.value() == 1
        finally:
            manager.shutdown()

    def test_hictkpy_only_imported_for_matrix_files(self):
        import subprocess
        import sys
        bed = os.path.join(MATRIX_DIR, 'test_regions.bed')
        code = ("import sys, fanc\n"
                "regions = fanc.load({!r})\n"
                "assert 'hictkpy' not in sys.modules\n"
                "fanc.load({!r}).close()\n"
                "assert 'hictkpy' in sys.modules\n").format(bed, COOLER_FILE)
        env = dict(os.environ)
        env['PYTHONPATH'] = os.path.dirname(os.path.dirname(test_dir)) + os.pathsep + env.get('PYTHONPATH', '')
        result = subprocess.run([sys.executable, '-c', code], env=env, capture_output=True, text=True)
        assert result.returncode == 0, result.stderr[-2000:]
