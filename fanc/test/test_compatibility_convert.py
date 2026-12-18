"""
Tests for the conversion functions in fanc/compatibility: Cooler export
(``to_cooler``), Juicer export and import through juicer_tools
(``to_juicer``) and import (``convert_juicer_to_hic``, ``fanc from-juicer``),
and the text matrix import (``fanc.compatibility.txt``, ``fanc from-txt``).

juicer_tools is a Java program and is not available in the test
environment. A fake ``java`` executable (``FAKE_JAVA``) is put on PATH: it
records every juicer_tools call and copies the files passed to ``pre``.
``pre`` writes a real .hic file with hictkpy, binning the read pairs it
was given.

Regression tests for bugs found in the compatibility audit are marked with
'# Regression COMPAT-n' (see AUDIT.md).
"""
import gzip
import json
import os
import stat
import sys
import tempfile
import warnings

import numpy as np
import pytest
from genomic_regions import GenomicRegion

import fanc
from fanc.compatibility.cooler import CoolerHic, is_cooler, to_cooler
from fanc.compatibility.juicer import JuicerHic, convert_juicer_to_hic, to_juicer
from fanc.compatibility.txt import load_contacts, load_regions
from fanc.config import config
from fanc.hic import Hic
from fanc.matrix import Edge
from fanc.pairs import MinimalRead, ReadPairs

pytest.importorskip("hictkpy")
cooler = pytest.importorskip("cooler")

# .hic files written by the fake juicer_tools have no normalisation vectors
pytestmark = pytest.mark.filterwarnings("ignore:Default normalisation 'SCALE' not found")


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def _hic(chromosomes=(('chr1', 4), ('chr2', 2)), bin_size=1000, weight=None,
         bias=None, valid=None):
    """In-memory Hic with all region pairs; weight(i, j) gives the raw count."""
    if weight is None:
        def weight(i, j):
            return float(i + j + 1)
    nodes = []
    for chromosome, n in chromosomes:
        for i in range(n):
            nodes.append(GenomicRegion(chromosome=chromosome, start=i * bin_size + 1,
                                       end=(i + 1) * bin_size))
    hic = Hic()
    hic.add_regions(nodes)
    hic.add_edges([Edge(source=i, sink=j, weight=weight(i, j))
                   for i in range(len(nodes)) for j in range(i, len(nodes))
                   if weight(i, j) != 0])
    if bias is not None:
        hic.region_data('bias', np.asarray(bias, dtype=float))
    if valid is not None:
        hic.region_data('valid', np.asarray(valid, dtype=bool))
    return hic


def _raw(m, key=None):
    return np.asarray(m.matrix(key, norm=False, mask=False, check_valid=False))


def _regions(m):
    return [(r.chromosome, r.start, r.end) for r in m.regions]


FAKE_JAVA = r'''#!{python}
"""Fake 'java -jar juicer_tools.jar <command>' that records calls."""
import gzip, json, os, shutil, sys

log = os.environ['FAKE_JUICER_LOG']
args = sys.argv[1:]
assert args[0] == '-jar', args
command, rest = args[2], args[3:]
with open(os.path.join(log, 'calls.jsonl'), 'a') as f:
    f.write(json.dumps([command] + rest) + '\n')
rc = int(os.environ.get('FAKE_JUICER_RC_' + command.lstrip('-').upper(), '0'))

if command == 'pre' and rc == 0:
    pairs_file, out_file, sizes_file = rest[-3:]
    shutil.copyfile(pairs_file, os.path.join(log, 'pre_pairs'))
    shutil.copyfile(sizes_file, os.path.join(log, 'pre_chrom_sizes'))
    if '-f' in rest:
        shutil.copyfile(rest[rest.index('-f') + 1], os.path.join(log, 'pre_re_sites'))
    opener = gzip.open if pairs_file.endswith('.gz') else open
    with opener(pairs_file, 'rt') as f:
        lines = [line.split() for line in f if line.strip()]
    chromosomes = dict()
    with open(sizes_file) as f:
        for line in f:
            name, size = line.split()
            chromosomes[name] = int(size)
    order = list(chromosomes)
    if '-r' in rest:
        resolutions = sorted(int(r) for r in rest[rest.index('-r') + 1].split(','))
    else:
        resolutions = [1000]
    r = resolutions[0]
    pixels = dict()
    for fields in lines:
        a = (order.index(fields[1]), int(fields[2]) // r)
        b = (order.index(fields[5]), int(fields[6]) // r)
        key = (min(a, b), max(a, b))
        pixels[key] = pixels.get(key, 0) + 1
    import hictkpy, pandas
    writer = hictkpy.hic.FileWriter(out_file, chromosomes, resolutions,
                                    tmpdir=os.path.dirname(os.path.abspath(out_file)))
    if pixels:
        rows = []
        for ((c1, b1), (c2, b2)), count in sorted(pixels.items()):
            n1, n2 = order[c1], order[c2]
            rows.append((n1, b1 * r, min((b1 + 1) * r, chromosomes[n1]),
                         n2, b2 * r, min((b2 + 1) * r, chromosomes[n2]), count))
        writer.add_pixels(pandas.DataFrame(rows, columns=['chrom1', 'start1', 'end1', 'chrom2',
                                                          'start2', 'end2', 'count']))
    writer.finalize()
sys.exit(rc)
'''


class FakeJuicer(object):
    def __init__(self, tmpdir, monkeypatch):
        self.dir = str(tmpdir.mkdir('fake_juicer'))
        bin_dir = os.path.join(self.dir, 'bin')
        os.makedirs(bin_dir)
        java = os.path.join(bin_dir, 'java')
        with open(java, 'w') as f:
            f.write(FAKE_JAVA.format(python=sys.executable))
        os.chmod(java, os.stat(java).st_mode | stat.S_IEXEC)
        self.jar = os.path.join(self.dir, 'juicer_tools.jar')
        open(self.jar, 'w').close()
        self.log = os.path.join(self.dir, 'log')
        os.makedirs(self.log)
        monkeypatch.setenv('PATH', bin_dir + os.pathsep + os.environ.get('PATH', ''))
        monkeypatch.setenv('FAKE_JUICER_LOG', self.log)
        self._monkeypatch = monkeypatch

    def fail(self, command, rc=1):
        self._monkeypatch.setenv('FAKE_JUICER_RC_' + command.upper(), str(rc))

    def calls(self, command=None):
        path = os.path.join(self.log, 'calls.jsonl')
        if not os.path.exists(path):
            return []
        with open(path) as f:
            calls = [json.loads(line) for line in f]
        return [c for c in calls if command is None or c[0] == command]

    def file(self, name):
        with open(os.path.join(self.log, name), 'rb') as f:
            return f.read()

    def pairs_lines(self):
        raw = self.file('pre_pairs')
        if raw[:2] == b'\x1f\x8b':
            raw = gzip.decompress(raw)
        return raw.decode().splitlines()


@pytest.fixture
def juicer(tmpdir, monkeypatch):
    return FakeJuicer(tmpdir, monkeypatch)


# three fragments per chromosome, 1 kb each
READS = [
    # intra-chromosomal, left read forward, right reverse
    (MinimalRead('chr1', 10, '+'), MinimalRead('chr1', 2500, '-')),
    # inter-chromosomal, given chr2 first: FAN-C stores chr1 as the left read
    (MinimalRead('chr2', 100, '-'), MinimalRead('chr1', 1500, '+')),
    (MinimalRead('chr2', 1100, '+'), MinimalRead('chr2', 2900, '-')),
    (MinimalRead('chr2', 1200, '-'), MinimalRead('chr2', 2950, '-')),
]


def _fragments():
    return [GenomicRegion(chromosome=c, start=i * 1000 + 1, end=(i + 1) * 1000)
            for c in ('chr1', 'chr2') for i in range(3)]


def _pairs(reads=READS):
    pairs = ReadPairs()
    pairs.add_regions(_fragments())
    pairs.add_read_pairs(reads, threads=1)
    return pairs


@pytest.fixture
def pairs():
    p = _pairs()
    yield p
    p.close()


def _record_mkdtemp(monkeypatch):
    created = []
    mkdtemp = tempfile.mkdtemp

    def recording_mkdtemp(*args, **kwargs):
        created.append(mkdtemp(*args, **kwargs))
        return created[-1]
    monkeypatch.setattr(tempfile, 'mkdtemp', recording_mkdtemp)
    return created


# ---------------------------------------------------------------------------
# to_cooler
# ---------------------------------------------------------------------------

class TestToCoolerSingleResolution:
    def test_roundtrip(self, tmpdir):
        hic = _hic()
        path = str(tmpdir.join('out.cool'))
        m = to_cooler(hic, path, multires=False, balance=False)
        try:
            assert isinstance(m, CoolerHic)
            assert is_cooler(path)
            assert m.bin_size == 1000
            assert _regions(m) == _regions(hic)
            assert np.array_equal(_raw(m), _raw(hic))
            assert 'weight' not in cooler.Cooler(path).bins().columns
        finally:
            m.close()
            hic.close()

    def test_bias_written(self, tmpdir):
        bias = [1., 0.5, 2., 0.25, 1.5, 3.]
        hic = _hic(bias=bias)
        path = str(tmpdir.join('out.cool'))
        to_cooler(hic, path, multires=False).close()
        hic.close()
        assert np.allclose(cooler.Cooler(path).bins()['weight'][:].values, bias)
        with CoolerHic(path) as m:
            assert m.normalisation == 'weight'
            assert np.allclose(m.bias_vector(), bias)

    def test_natural_order(self, tmpdir):
        # FAN-C order chr10, chr2: natural order puts chr2 first, so the
        # inter-chromosomal pixels have to be flipped to the upper triangle
        hic = _hic(chromosomes=(('chr10', 2), ('chr2', 3)), bias=[1., 2., 3., 4., 5.])
        path = str(tmpdir.join('out.cool'))
        to_cooler(hic, path, multires=False).close()
        order = [2, 3, 4, 0, 1]
        with CoolerHic(path) as m:
            assert m.chromosomes() == ['chr2', 'chr10']
            assert np.array_equal(_raw(m), _raw(hic)[np.ix_(order, order)])
            assert np.allclose(m.bias_vector(), np.array([1., 2., 3., 4., 5.])[order])
        hic.close()

    def test_file_order(self, tmpdir):
        hic = _hic(chromosomes=(('chr10', 2), ('chr2', 3)))
        path = str(tmpdir.join('out.cool'))
        to_cooler(hic, path, multires=False, natural_order=False).close()
        with CoolerHic(path) as m:
            assert m.chromosomes() == ['chr10', 'chr2']
            assert np.array_equal(_raw(m), _raw(hic))
        hic.close()

    def test_chromosome_subset(self, tmpdir):
        hic = _hic(bias=[1., 2., 3., 4., 5., 6.])
        path = str(tmpdir.join('out.cool'))
        to_cooler(hic, path, multires=False, chromosomes=['chr2']).close()
        with CoolerHic(path) as m:
            assert m.chromosomes() == ['chr2']
            assert np.array_equal(_raw(m), _raw(hic, ('chr2', 'chr2')))
            assert np.allclose(m.bias_vector(), [5., 6.])
        hic.close()

    def test_from_cooler_input(self, tmpdir):
        hic = _hic(bias=[1., 2., 3., 4., 5., 6.])
        first = str(tmpdir.join('first.cool'))
        to_cooler(hic, first, multires=False).close()
        second = str(tmpdir.join('second.cool'))
        with CoolerHic(first) as m:
            to_cooler(m, second, multires=False).close()
        with CoolerHic(second) as m:
            assert np.array_equal(_raw(m), _raw(hic))
            assert np.allclose(m.bias_vector(), hic.bias_vector())
        hic.close()

    def test_unnormalised_cooler_input(self, tmpdir):
        hic = _hic(bias=[1., 2., 3., 4., 5., 6.])
        first = str(tmpdir.join('first.cool'))
        to_cooler(hic, first, multires=False).close()
        hic.close()
        second = str(tmpdir.join('second.cool'))
        with CoolerHic(first, norm='NONE') as m:
            to_cooler(m, second, multires=False).close()
        assert 'weight' not in cooler.Cooler(second).bins().columns

    def test_count_type(self, tmpdir):
        hic = _hic(weight=lambda i, j: (i + j + 1) / 4.)
        path = str(tmpdir.join('out.cool'))
        to_cooler(hic, path, multires=False, balance=False, count_type='int').close()
        assert np.issubdtype(cooler.Cooler(path).pixels()[:]['count'].dtype, np.integer)
        with pytest.raises(ValueError, match="count_type"):
            to_cooler(hic, str(tmpdir.join('other.cool')), multires=False, count_type='double')
        hic.close()

    # Regression COMPAT-7: non-integer raw weights are truncated to int
    def test_fractional_counts(self, tmpdir):
        hic = _hic(weight=lambda i, j: (i + j + 1) / 4.)
        path = str(tmpdir.join('out.cool'))
        with to_cooler(hic, path, multires=False, balance=False) as m:
            assert np.allclose(_raw(m), _raw(hic))
        hic.close()

    # Regression COMPAT-8: invalid regions get weight 0 instead of NaN
    def test_invalid_regions_nan_weight(self, tmpdir):
        hic = _hic(bias=[1., 0.5, 0., 2., 1., 1.], valid=[True, True, False, True, True, True])
        path = str(tmpdir.join('out.cool'))
        to_cooler(hic, path, multires=False).close()
        hic.close()
        weights = cooler.Cooler(path).bins()['weight'][:].values
        assert np.isnan(weights[2])
        # cooler (and cooltools, HiGlass) treat bins with NaN weight as masked
        assert np.all(np.isnan(cooler.Cooler(path).matrix(balance=True)[:][2]))

    # Regression COMPAT-9: raw contacts of invalid regions are not exported
    def test_invalid_regions_raw_contacts(self, tmpdir):
        hic = _hic(bias=[1., 0.5, 0., 2., 1., 1.], valid=[True, True, False, True, True, True])
        path = str(tmpdir.join('out.cool'))
        to_cooler(hic, path, multires=False, balance=False).close()
        assert np.array_equal(cooler.Cooler(path).matrix(balance=False)[:], _raw(hic))
        hic.close()

    # Regression COMPAT-11: an unbalanced matrix gets a weight column of ones
    def test_unbalanced_matrix_no_weight(self, tmpdir):
        hic = _hic()
        path = str(tmpdir.join('out.cool'))
        to_cooler(hic, path, multires=False).close()
        hic.close()
        with CoolerHic(path) as m:
            assert m.normalisation == 'NONE'


class TestToCoolerMultiResolution:
    def test_default_resolutions(self, tmpdir):
        hic = _hic(chromosomes=(('chr1', 8),))
        path = str(tmpdir.join('out.mcool'))
        m = to_cooler(hic, path, n_zooms=3, balance=False)
        try:
            assert m.bin_size == 1000
            assert np.array_equal(_raw(m), _raw(hic))
        finally:
            m.close()
        assert cooler.fileops.list_coolers(path) == ['/resolutions/1000', '/resolutions/2000',
                                                     '/resolutions/4000']
        with CoolerHic(path + '@2kb') as m:
            coarse = _raw(m)
            fine = _raw(hic)
            assert coarse[0, 1] == fine[0:2, 2:4].sum()
        hic.close()

    def test_max_resolution(self, tmpdir):
        hic = _hic(chromosomes=(('chr1', 8),))
        path = str(tmpdir.join('out.mcool'))
        to_cooler(hic, path, n_zooms=5, max_resolution=4000, balance=False).close()
        assert cooler.fileops.list_coolers(path) == ['/resolutions/1000', '/resolutions/2000']
        hic.close()

    def test_balanced(self, tmpdir):
        import h5py
        rng = np.random.default_rng(1)
        counts = rng.integers(20, 100, size=(30, 30))
        hic = _hic(chromosomes=(('chr1', 30),), weight=lambda i, j: float(counts[i, j]))
        path = str(tmpdir.join('out.mcool'))
        to_cooler(hic, path, resolutions=[1000, 2000], ignore_diags=0, min_nnz=0, mad_max=0).close()
        hic.close()
        for resolution in (1000, 2000):
            with h5py.File(path, 'r') as h5:
                weights = h5['resolutions/{}/bins/weight'.format(resolution)]
                assert np.all(np.isfinite(weights[:]))
                assert weights.attrs['converged']
            with CoolerHic('{}::resolutions/{}'.format(path, resolution)) as m:
                assert m.normalisation == 'weight'
                # balanced: all rows sum to the same value
                marginals = np.asarray(m.matrix(mask=False)).sum(axis=0)
                assert np.allclose(marginals, marginals[0], rtol=1e-3)

    def test_resolution_not_multiple(self, tmpdir, monkeypatch):
        tmp = tmpdir.mkdir('tmp')
        monkeypatch.setattr(tempfile, 'tempdir', str(tmp))
        hic = _hic()
        path = str(tmpdir.join('out.mcool'))
        with pytest.raises(ValueError, match="must be a multiple"):
            to_cooler(hic, path, resolutions=[1000, 1500])
        assert not os.path.exists(path)
        assert tmp.listdir() == []
        hic.close()

    def test_temporary_single_resolution_file_removed(self, tmpdir, monkeypatch):
        tmp = tmpdir.mkdir('tmp')
        monkeypatch.setattr(tempfile, 'tempdir', str(tmp))
        hic = _hic()
        to_cooler(hic, str(tmpdir.join('out.mcool')), resolutions=[1000], balance=False).close()
        assert tmp.listdir() == []
        hic.close()


def test_to_cooler_without_cooler_package(monkeypatch, tmpdir):
    monkeypatch.setitem(sys.modules, 'cooler', None)
    hic = _hic()
    with pytest.raises(ImportError, match="requires the cooler package"):
        to_cooler(hic, str(tmpdir.join('out.cool')))
    hic.close()


def test_to_cooler_from_juicer(tmpdir):
    hictkpy = pytest.importorskip('hictkpy')
    import pandas
    path = str(tmpdir.join('in.hic'))
    writer = hictkpy.hic.FileWriter(path, {'a': 35, 'b': 12}, 10, tmpdir=str(tmpdir))
    writer.add_pixels(pandas.DataFrame({'bin1_id': [0, 0, 1, 4], 'bin2_id': [0, 2, 3, 5],
                                        'count': [1, 2, 3, 4]}))
    writer.finalize()
    out = str(tmpdir.join('out.cool'))
    with JuicerHic(path) as m:
        to_cooler(m, out, multires=False, balance=False).close()
        expected = _raw(m)
    with CoolerHic(out) as m:
        assert np.array_equal(_raw(m), expected)
        assert _regions(m) == [('a', 1, 10), ('a', 11, 20), ('a', 21, 30), ('a', 31, 35),
                               ('b', 1, 10), ('b', 11, 12)]


# ---------------------------------------------------------------------------
# RegionMatrixContainer.deepcopy of Cooler input (fanc hic --deepcopy)
# ---------------------------------------------------------------------------

# Regression COMPAT-10: deepcopy drops the raw contacts of regions without balancing weight
def test_deepcopy_keeps_raw_contacts_of_invalid_regions(tmpdir):
    hic = _hic(bias=[1., 0.5, 0., 2., 1., 1.], valid=[True, True, False, True, True, True])
    path = str(tmpdir.join('out.cool'))
    to_cooler(hic, path, multires=False, balance=False).close()
    with CoolerHic(path) as m:
        copy = m.deepcopy(target_class=Hic)
    assert np.array_equal(_raw(copy), _raw(hic))
    copy.close()
    hic.close()


def test_deepcopy_of_cooler(tmpdir):
    hic = _hic(bias=[1., 0.5, 3., 2., 1., 1.])
    path = str(tmpdir.join('out.cool'))
    to_cooler(hic, path, multires=False).close()
    with CoolerHic(path) as m:
        copy = m.deepcopy(target_class=Hic)
        assert np.array_equal(_raw(copy), _raw(hic))
        assert np.allclose(np.asarray(copy.matrix()), np.asarray(m.matrix()))
    copy.close()
    hic.close()


# ---------------------------------------------------------------------------
# to_juicer
# ---------------------------------------------------------------------------

class TestToJuicer:
    def test_pairs_file(self, juicer, pairs, tmpdir):
        out = str(tmpdir.join('out.hic'))
        to_juicer(pairs, out, juicer_tools_jar_path=juicer.jar, resolutions=[1000]).close()
        # short format: <str1> <chr1> <pos1> <frag1> <str2> <chr2> <pos2> <frag2>,
        # strand 0 = forward, chr1 <= chr2, fragments numbered per chromosome
        assert juicer.pairs_lines() == [
            '0 chr1 10 0 1 chr1 2500 2',
            '0 chr1 1500 1 1 chr2 100 0',
            '0 chr2 1100 1 1 chr2 2900 2',
            '1 chr2 1200 1 1 chr2 2950 2',
        ]
        assert juicer.file('pre_chrom_sizes').decode() == 'chr1\t3000\nchr2\t3000\n'

    def test_swaps_reads_by_chromosome_name(self, juicer, tmpdir):
        # FAN-C chromosome order chr2, chr1: the left read is on chr2
        p = ReadPairs()
        p.add_regions([GenomicRegion(chromosome=c, start=1, end=1000) for c in ('chr2', 'chr1')])
        p.add_read_pairs([(MinimalRead('chr2', 5, '-'), MinimalRead('chr1', 7, '+'))], threads=1)
        to_juicer(p, str(tmpdir.join('out.hic')), juicer_tools_jar_path=juicer.jar).close()
        assert juicer.pairs_lines() == ['0 chr1 7 0 1 chr2 5 0']
        p.close()

    def test_command(self, juicer, pairs, tmpdir):
        out = str(tmpdir.join('out.hic'))
        to_juicer(pairs, out, juicer_tools_jar_path=juicer.jar, resolutions=[1000, 2000],
                  verbose=True).close()
        help_call, pre_call = juicer.calls()
        assert help_call == ['-h']
        assert pre_call[:4] == ['pre', '-r', '1000,2000', '-v']
        assert pre_call[4].endswith('.txt.gz')
        assert pre_call[5] == out
        assert pre_call[6].endswith('.chrom.sizes')
        assert not os.path.exists(pre_call[4])

    def test_result(self, juicer, pairs, tmpdir):
        out = str(tmpdir.join('out.hic'))
        m = to_juicer(pairs, out, juicer_tools_jar_path=juicer.jar, resolutions=[1000])
        assert isinstance(m, JuicerHic)
        assert sorted((e.source, e.sink, e.weight) for e in m.edges(norm=False)) == \
            [(0, 2, 1.), (1, 3, 1.), (4, 5, 2.)]
        m.close()

    def test_list_of_pairs(self, juicer, tmpdir):
        p1 = _pairs(READS[:1])
        p2 = _pairs(READS[2:3])
        to_juicer([p1, p2], str(tmpdir.join('out.hic')), juicer_tools_jar_path=juicer.jar).close()
        assert juicer.pairs_lines() == ['0 chr1 10 0 1 chr1 2500 2',
                                        '0 chr2 1100 1 1 chr2 2900 2']
        p1.close()
        p2.close()

    def test_tmp(self, juicer, pairs, tmpdir, monkeypatch):
        created = _record_mkdtemp(monkeypatch)
        to_juicer(pairs, str(tmpdir.join('out.hic')), juicer_tools_jar_path=juicer.jar,
                  tmp=True).close()
        pre_call = juicer.calls('pre')[0]
        assert pre_call[1:3] == ['-t', created[0]]
        assert os.path.dirname(pre_call[3]) == created[0]
        assert not os.path.exists(created[0])

    def test_fragment_map(self, juicer, pairs, tmpdir):
        to_juicer(pairs, str(tmpdir.join('out.hic')), juicer_tools_jar_path=juicer.jar,
                  fragment_map=True).close()
        assert juicer.calls('pre')[0][1] == '-f'
        assert juicer.file('pre_re_sites').decode() == 'chr1 1000 2000 3000\nchr2 1000 2000 3000\n'

    # Regression COMPAT-20: fragment numbers are global FAN-C indices, not per chromosome
    def test_fragment_numbers_per_chromosome(self, juicer, pairs, tmpdir):
        to_juicer(pairs, str(tmpdir.join('out.hic')), juicer_tools_jar_path=juicer.jar,
                  fragment_map=True).close()
        # fragment number = index of the fragment in the chromosome's site list
        assert juicer.pairs_lines()[1:] == [
            '0 chr1 1500 1 1 chr2 100 0',
            '0 chr2 1100 1 1 chr2 2900 2',
            '1 chr2 1200 1 1 chr2 2950 2',
        ]

    # Regression COMPAT-1: without gzip, the buffered pairs are never written before juicer pre runs
    def test_no_gzip(self, juicer, pairs, tmpdir):
        to_juicer(pairs, str(tmpdir.join('out.hic')), juicer_tools_jar_path=juicer.jar,
                  gzip_intermediates=False).close()
        assert juicer.calls('pre')[0][-3].endswith('.txt')
        assert len(juicer.pairs_lines()) == 4

    # Regression COMPAT-19: the chromosome sizes file is never deleted
    def test_temporary_files_removed(self, juicer, pairs, tmpdir):
        to_juicer(pairs, str(tmpdir.join('out.hic')), juicer_tools_jar_path=juicer.jar).close()
        for path in juicer.calls('pre')[0][-3::2]:
            assert not os.path.exists(path)

    def test_jar_from_config(self, juicer, pairs, tmpdir, monkeypatch):
        monkeypatch.setitem(config, 'juicer_tools_jar_path', juicer.jar)
        to_juicer(pairs, str(tmpdir.join('out.hic'))).close()
        assert len(juicer.calls('pre')) == 1

    def test_no_jar(self, juicer, pairs, tmpdir, monkeypatch):
        monkeypatch.setitem(config, 'juicer_tools_jar_path', None)
        with pytest.raises(ValueError, match="juicer tools jar path"):
            to_juicer(pairs, str(tmpdir.join('out.hic')))

    def test_missing_jar(self, juicer, pairs, tmpdir):
        with pytest.raises(ValueError, match="does not exist"):
            to_juicer(pairs, str(tmpdir.join('out.hic')),
                      juicer_tools_jar_path=juicer.jar + '.missing')
        assert juicer.calls() == []

    def test_help_fails(self, juicer, pairs, tmpdir):
        juicer.fail('h')
        with pytest.raises(RuntimeError, match="nonzero exit status"):
            to_juicer(pairs, str(tmpdir.join('out.hic')), juicer_tools_jar_path=juicer.jar)
        assert juicer.calls('pre') == []

    def test_pre_fails(self, juicer, pairs, tmpdir, monkeypatch):
        created = _record_mkdtemp(monkeypatch)
        juicer.fail('pre')
        with pytest.raises(RuntimeError, match="juicer pre had nonzero exit status"):
            to_juicer(pairs, str(tmpdir.join('out.hic')), juicer_tools_jar_path=juicer.jar, tmp=True)
        assert not os.path.exists(created[0])

    def test_cli(self, juicer, tmpdir):
        from fanc.commands.fanc_commands import to_juicer as to_juicer_command
        pairs_file = str(tmpdir.join('in.pairs'))
        p = ReadPairs(file_name=pairs_file, mode='w')
        p.add_regions(_fragments())
        p.add_read_pairs(READS, threads=1)
        p.close()
        out = str(tmpdir.join('out.hic'))
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            to_juicer_command(['fanc', 'to-juicer', pairs_file, out,
                               '--juicer-tools-jar', juicer.jar, '-r', '1kb', '2kb'])
        assert juicer.calls('pre')[0][1:3] == ['-r', '1000,2000']
        assert len(juicer.pairs_lines()) == 4
        assert os.path.exists(out)

    def test_no_fragment_map_by_default(self, juicer, pairs, tmpdir):
        to_juicer(pairs, str(tmpdir.join('out.hic')), juicer_tools_jar_path=juicer.jar).close()
        assert '-f' not in juicer.calls('pre')[0]


# ---------------------------------------------------------------------------
# convert_juicer_to_hic (deprecated; fanc from-juicer)
# ---------------------------------------------------------------------------

JUICER_FILE = os.path.join(os.path.dirname(os.path.realpath(__file__)), 'test_matrix', 'test_juicer.hic')


@pytest.fixture
def small_juicer(tmpdir):
    hictkpy = pytest.importorskip('hictkpy')
    import pandas
    path = str(tmpdir.join('in.hic'))
    writer = hictkpy.hic.FileWriter(path, {'chr1': 3000, 'chr2': 2500}, [1000, 2000],
                                    tmpdir=str(tmpdir))
    writer.add_pixels(pandas.DataFrame({'bin1_id': [0, 0, 1, 3], 'bin2_id': [0, 2, 5, 4],
                                        'count': [5, 3, 7, 2]}))
    writer.finalize()
    return path


def _convert(*args, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', DeprecationWarning)
        return convert_juicer_to_hic(*args, **kwargs)


class TestConvertJuicerToHic:
    def test_deprecated(self, small_juicer):
        with pytest.warns(DeprecationWarning, match="matrix copying"):
            convert_juicer_to_hic(small_juicer, None, 1000).close()

    def test_edges(self, small_juicer, tmpdir):
        output = str(tmpdir.join('out.hic'))
        # genome and jar are ignored: no Java needed
        hic = _convert(small_juicer, 'unused.fa', 1000, juicer_tools_jar_path='unused.jar',
                       output_file=output)
        hic.close()
        with fanc.load(output) as hic:
            assert isinstance(hic, Hic)
            assert _regions(hic) == [('chr1', 1, 1000), ('chr1', 1001, 2000), ('chr1', 2001, 3000),
                                     ('chr2', 1, 1000), ('chr2', 1001, 2000), ('chr2', 2001, 2500)]
            assert sorted((e.source, e.sink, e.weight) for e in hic.edges(norm=False)) == \
                [(0, 0, 5.), (0, 2, 3.), (1, 5, 7.), (3, 4, 2.)]
            assert np.all(hic.bias_vector() == 1)

    def test_resolution_string_and_options(self, small_juicer):
        hic = _convert(small_juicer, None, '2kb', inter_chromosomal=False, chromosomes=['chr2', 'chr1'])
        assert _regions(hic) == [('chr2', 1, 2000), ('chr2', 2001, 2500),
                                 ('chr1', 1, 2000), ('chr1', 2001, 3000)]
        # chr2 bins 0, 1; chr1 bins 2, 3; the chr1-chr2 contact is not copied
        assert sorted((e.source, e.sink, e.weight) for e in hic.edges(norm=False)) == \
            [(0, 0, 2.), (2, 2, 5.), (2, 3, 3.)]
        hic.close()

    def test_reordered_chromosomes(self, small_juicer):
        hic = _convert(small_juicer, None, 1000, chromosomes=['chr2', 'chr1'])
        # chr2 bins 0-2, chr1 bins 3-5: the chr1-chr2 contact (1, 5) becomes (2, 4)
        assert sorted((e.source, e.sink, e.weight) for e in hic.edges(norm=False)) == \
            [(0, 1, 2.), (2, 4, 7.), (3, 3, 5.), (3, 5, 3.)]
        hic.close()

    def test_error_closes_output(self, small_juicer, monkeypatch):
        closed = []
        close = Hic.close

        def recording_close(self, *args, **kwargs):
            closed.append(self)
            return close(self, *args, **kwargs)

        def fail(self, *args, **kwargs):
            raise RuntimeError("mappability failed")
        monkeypatch.setattr(Hic, 'close', recording_close)
        monkeypatch.setattr(JuicerHic, 'mappable', fail)
        with pytest.raises(RuntimeError, match="mappability failed"):
            _convert(small_juicer, None, 1000)
        assert len(closed) == 1

    def test_unknown_chromosome(self, small_juicer):
        with pytest.raises(ValueError, match="chr3 not found"):
            _convert(small_juicer, None, 1000, chromosomes=['chr1', 'chr3'])

    def test_unknown_normalisation(self, small_juicer):
        with pytest.raises(ValueError, match="Cannot find normalisation"):
            _convert(small_juicer, None, 1000, norm='KR')

    def test_normalisation_as_bias(self):
        # Regression COMPAT-18: normalised values were stored as raw counts
        hic = _convert(JUICER_FILE, None, 1000000, norm='KR', chromosomes=['21', '22'])
        with JuicerHic(JUICER_FILE, resolution=1000000, norm='KR') as juicer:
            rows = list(range(*juicer.chromosome_bins['21'])) + list(range(*juicer.chromosome_bins['22']))
            full_raw = _raw(juicer)
            full_norm = np.asarray(juicer.matrix(mask=False))
            assert np.array_equal(_raw(hic), full_raw[np.ix_(rows, rows)])
            assert np.allclose(np.asarray(hic.matrix(mask=False)), full_norm[np.ix_(rows, rows)])
            assert [r.valid for r in hic.regions] == juicer.mappable()[rows].tolist()
            assert not all(r.valid for r in hic.regions)  # some regions without KR weight
        hic.close()

    def test_cli(self, small_juicer, tmpdir):
        from fanc.commands.fanc_commands import from_juicer
        output = str(tmpdir.join('out.hic'))
        from_juicer(['fanc', 'from-juicer', small_juicer, 'unused.fa', '1kb', output,
                     '--no-inter-chromosomal', '-tmp'])
        with fanc.load(output) as hic:
            assert sorted((e.source, e.sink, e.weight) for e in hic.edges(norm=False)) == \
                [(0, 0, 5.), (0, 2, 3.), (3, 4, 2.)]


# ---------------------------------------------------------------------------
# txt import
# ---------------------------------------------------------------------------

def _write(path, text):
    with open(str(path), 'w') as f:
        f.write(text)
    return str(path)


class TestLoadContacts:
    def test_sparse(self, tmpdir):
        path = _write(tmpdir.join('c.txt'), '# comment\n0\t1\t5\n1\t1\t2.5\n')
        assert list(load_contacts(path)) == [(0, 1, 5.), (1, 1, 2.5)]

    def test_sparse_separator(self, tmpdir):
        path = _write(tmpdir.join('c.csv'), '0,1,5\n2,3,1\n')
        assert list(load_contacts(path, sep=',')) == [(0, 1, 5.), (2, 3, 1.)]

    def test_sparse_names(self, tmpdir):
        path = _write(tmpdir.join('c.txt'), 'b1 b2 5\nb2 b2 1\n')
        assert list(load_contacts(path, ix_converter={'b1': 0, 'b2': 1})) == [(0, 1, 5.), (1, 1, 1.)]

    # Regression COMPAT-4: an empty file raises EOFError
    def test_empty(self, tmpdir):
        assert list(load_contacts(_write(tmpdir.join('c.txt'), ''))) == []

    # Regression COMPAT-4: blank lines raise IndexError
    def test_sparse_blank_lines(self, tmpdir):
        path = _write(tmpdir.join('c.txt'), '0\t1\t5\n\n1\t1\t2\n\n')
        assert list(load_contacts(path)) == [(0, 1, 5.), (1, 1, 2.)]

    # Regression COMPAT-3: square matrices yield both triangles and zero pixels
    def test_square(self, tmpdir):
        m = np.array([[1., 2., 0., 0.], [2., 3., 4., 0.], [0., 4., 5., 1.], [0., 0., 1., 2.]])
        path = str(tmpdir.join('m.txt'))
        np.savetxt(path, m)
        assert sorted(load_contacts(path)) == [(0, 0, 1.), (0, 1, 2.), (1, 1, 3.), (1, 2, 4.),
                                               (2, 2, 5.), (2, 3, 1.), (3, 3, 2.)]

    # Regression COMPAT-4: square matrices with up to three columns are parsed as sparse
    def test_square_three_columns(self, tmpdir):
        path = str(tmpdir.join('m.txt'))
        np.savetxt(path, np.array([[1.5, 2., 0.], [2., 3., 4.], [0., 4., 5.]]))
        assert sorted(load_contacts(path)) == [(0, 0, 1.5), (0, 1, 2.), (1, 1, 3.), (1, 2, 4.), (2, 2, 5.)]

    # Regression COMPAT-4: the separator is not used for square matrices
    def test_square_separator(self, tmpdir):
        path = str(tmpdir.join('m.csv'))
        np.savetxt(path, np.eye(4), delimiter=',')
        assert sorted(load_contacts(path, sep=',')) == [(i, i, 1.) for i in range(4)]

    def test_square_not_symmetric(self, tmpdir):
        path = str(tmpdir.join('m.txt'))
        np.savetxt(path, np.arange(16.).reshape(4, 4))
        with pytest.raises(ValueError, match="symmetric"):
            list(load_contacts(path))

    def test_square_not_square(self, tmpdir):
        path = str(tmpdir.join('m.npy'))
        np.save(path, np.ones((2, 3)))
        with pytest.raises(ValueError, match="square"):
            list(load_contacts(path))

    def test_square_ragged(self, tmpdir):
        path = _write(tmpdir.join('m.txt'), '1 2 0 0\n2 1 0\n')
        with pytest.raises(ValueError, match="different lengths"):
            list(load_contacts(path))

    def test_forced_formats(self, tmpdir):
        # integer 3x3 matrices look like sparse files
        path = _write(tmpdir.join('m.txt'), '1 2 0\n2 3 4\n0 4 5\n')
        assert list(load_contacts(path)) == [(1, 2, 0.), (2, 3, 4.), (0, 4, 5.)]
        assert sorted(load_contacts(path, matrix_format='square')) == \
            [(0, 0, 1.), (0, 1, 2.), (1, 1, 3.), (1, 2, 4.), (2, 2, 5.)]
        assert list(load_contacts(_write(tmpdir.join('e.txt'), '# empty\n'), matrix_format='square')) == []
        with pytest.raises(ValueError, match="Unknown matrix format"):
            list(load_contacts(path, matrix_format='dense'))

    def test_sparse_lower_triangle_and_short_lines(self, tmpdir):
        assert list(load_contacts(_write(tmpdir.join('c.txt'), '3 1 2\n'))) == [(1, 3, 2.)]
        with pytest.raises(ValueError, match="three fields"):
            list(load_contacts(_write(tmpdir.join('d.txt'), '0 1 2\n0 1\n')))

    def test_names_detection(self, tmpdir):
        path = _write(tmpdir.join('c.txt'), 'b1 b2 5\n')
        # names in the converter: sparse; otherwise not parseable as square
        assert list(load_contacts(path, ix_converter={'b1': 0, 'b2': 1})) == [(0, 1, 5.)]
        with pytest.raises(ValueError):
            list(load_contacts(path, ix_converter={'x': 0}))

    # Regression COMPAT-2: .npy matrices yield no contacts
    def test_npy(self, tmpdir):
        path = str(tmpdir.join('m.npy'))
        np.save(path, np.array([[1., 2.], [2., 3.]]))
        assert sorted(load_contacts(path)) == [(0, 0, 1.), (0, 1, 2.), (1, 1, 3.)]


class TestLoadRegions:
    def test_bed(self, tmpdir):
        path = _write(tmpdir.join('r.bed'), 'chr1\t0\t100\nchr1\t100\t200\nchr2\t0\t50\n')
        regions, ix_converter = load_regions(path)
        assert [(r.chromosome, r.end, r.ix) for r in regions] == \
            [('chr1', 100, 0), ('chr1', 200, 1), ('chr2', 50, 2)]
        assert ix_converter is None

    def test_names(self, tmpdir):
        path = _write(tmpdir.join('r.bed'), 'chr1 0 100 1\nchr1 100 200 2\n')
        regions, ix_converter = load_regions(path, sep=' ')
        assert [r.ix for r in regions] == [0, 1]
        assert ix_converter == {'1': 0, '2': 1}

    def test_dot_names(self, tmpdir):
        path = _write(tmpdir.join('r.bed'), 'chr1\t0\t100\t.\nchr1\t100\t200\t.\n')
        assert load_regions(path)[1] is None

    def test_short_line(self, tmpdir):
        path = _write(tmpdir.join('r.bed'), 'chr1\t0\t100\nchr1\t100\n')
        with pytest.raises(ValueError, match="at least three fields"):
            load_regions(path)

    def test_duplicate_names(self, tmpdir):
        path = _write(tmpdir.join('r.bed'), 'chr1\t0\t100\tx\nchr1\t100\t200\tx\n')
        with pytest.raises(ValueError, match="unique"):
            load_regions(path)

    # Regression COMPAT-5: BED starts are not converted to 1-based starts
    def test_one_based_start(self, tmpdir):
        path = _write(tmpdir.join('r.bed'), 'chr1\t0\t100\nchr1\t100\t200\n')
        regions, _ = load_regions(path)
        assert [(r.start, r.end) for r in regions] == [(1, 100), (101, 200)]

    # Regression COMPAT-6: header lines shift region indices
    def test_header(self, tmpdir):
        path = _write(tmpdir.join('r.bed'), 'track name=bins\nchr1\t0\t100\t1\nchr1\t100\t200\t2\n')
        regions, ix_converter = load_regions(path)
        assert [r.ix for r in regions] == [0, 1]
        assert ix_converter == {'1': 0, '2': 1}


class TestFromTxt:
    def _run(self, *args):
        from fanc.commands.fanc_commands import from_txt
        from_txt(['fanc', 'from-txt'] + [str(a) for a in args])

    def test_sparse(self, tmpdir):
        regions = _write(tmpdir.join('r.bed'), 'chr1\t0\t100\nchr1\t100\t200\nchr2\t0\t100\n')
        contacts = _write(tmpdir.join('c.txt'), '0\t0\t1\n0\t1\t2\n1\t2\t3\n')
        out = tmpdir.join('out.hic')
        self._run(contacts, regions, out)
        with fanc.load(str(out)) as hic:
            assert np.array_equal(_raw(hic), [[1., 2., 0.], [2., 0., 3.], [0., 3., 0.]])
            assert hic.chromosomes() == ['chr1', 'chr2']

    def test_tmp(self, tmpdir):
        regions = _write(tmpdir.join('r.bed'), 'chr1\t0\t100\nchr1\t100\t200\n')
        contacts = _write(tmpdir.join('c.txt'), '0\t1\t2\n')
        out = tmpdir.join('out.hic')
        self._run(contacts, regions, out, '-tmp')
        with fanc.load(str(out)) as hic:
            assert np.array_equal(_raw(hic), [[0., 2.], [2., 0.]])
        assert os.path.exists(contacts) and os.path.exists(regions)

    def test_hicpro(self, tmpdir):
        # HiC-Pro: 1-based bin IDs in the 4th BED column and in the matrix
        regions = _write(tmpdir.join('r_abs.bed'), 'chr1\t0\t100\t1\nchr1\t100\t200\t2\nchr1\t200\t300\t3\n')
        contacts = _write(tmpdir.join('c.matrix'), '1\t1\t4\n1\t3\t2\n2\t3\t1\n')
        out = tmpdir.join('out.hic')
        self._run(contacts, regions, out)
        with fanc.load(str(out)) as hic:
            assert np.array_equal(_raw(hic), [[4., 0., 2.], [0., 0., 1.], [2., 1., 0.]])

    # Regression COMPAT-6: header lines shift region indices
    def test_hicpro_with_header(self, tmpdir):
        regions = _write(tmpdir.join('r_abs.bed'),
                         'track name=x\nchr1\t0\t100\t1\nchr1\t100\t200\t2\nchr1\t200\t300\t3\n')
        contacts = _write(tmpdir.join('c.matrix'), '1\t1\t4\n1\t2\t2\n')
        out = tmpdir.join('out.hic')
        self._run(contacts, regions, out)
        with fanc.load(str(out)) as hic:
            assert np.array_equal(_raw(hic), [[4., 2., 0.], [2., 0., 0.], [0., 0., 0.]])

    # Regression COMPAT-3: square matrices store every contact twice
    def test_square_marginals(self, tmpdir):
        m = np.array([[1., 2., 0., 0.], [2., 3., 4., 0.], [0., 4., 5., 1.], [0., 0., 1., 2.]])
        contacts = str(tmpdir.join('m.txt'))
        np.savetxt(contacts, m)
        regions = _write(tmpdir.join('r.bed'), ''.join('chr1\t{}\t{}\n'.format(i * 100, (i + 1) * 100)
                                                       for i in range(4)))
        out = tmpdir.join('out.hic')
        self._run(contacts, regions, out)
        with fanc.load(str(out)) as hic:
            assert np.array_equal(_raw(hic), m)
            assert len(hic.edges) == 7
            assert all(e.source <= e.sink for e in hic.edges(norm=False))
            assert np.allclose(hic.marginals(norm=False), m.sum(axis=0))

    # Regression COMPAT-5: BED starts are not converted to 1-based starts
    def test_region_lookup(self, tmpdir):
        regions = _write(tmpdir.join('r.bed'), 'chr1\t0\t100\nchr1\t100\t200\nchr1\t200\t300\n')
        contacts = _write(tmpdir.join('c.txt'), '0\t1\t2\n')
        out = tmpdir.join('out.hic')
        self._run(contacts, regions, out)
        with fanc.load(str(out)) as hic:
            assert [r.ix for r in hic.regions('chr1:101-200')] == [1]
