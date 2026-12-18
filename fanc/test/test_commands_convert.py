"""
Tests for the ``fanc to-fanc``, ``fanc from-cooler``, ``fanc to-cooler``,
``fanc dump``, ``fanc subset``, ``fanc downsample`` and ``fanc upgrade``
commands (audit batch 4).

Commands are called in-process with an argv list, on small generated Hic
files (two chromosomes of 500 bp bins), the Cooler and Juicer test files,
the old (pre chromosome table) test Hic, and a hand-made file in the old
generic FAN-C format.

Regression tests for bugs found in the audit are marked with their audit
ID (CMD-n, see AUDIT.md).
"""
import contextlib
import io
import os
import shutil
import tempfile

import numpy as np
import pytest
import tables

import fanc
from fanc.commands import fanc_commands
from fanc.compatibility.cooler import CoolerHic
from fanc.test.test_commands_pairs_hic import write_hic

TEST_DIR = os.path.dirname(os.path.realpath(__file__))
MATRIX_DIR = os.path.join(TEST_DIR, 'test_matrix')
COOLER = os.path.join(MATRIX_DIR, 'test_cooler.hic')
JUICER = os.path.join(MATRIX_DIR, 'test_juicer.hic')
OLD_HIC = os.path.join(MATRIX_DIR, 'cerevisiae.chrI.HindIII_upgrade.hic')

pytestmark = pytest.mark.filterwarnings("ignore::DeprecationWarning",
                                        "ignore::FutureWarning",
                                        "ignore::UserWarning",
                                        "ignore::tables.NaturalNameWarning")


def run(command, *args):
    """Run a fanc command, return its stdout."""
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        getattr(fanc_commands, command)(['fanc', command] + [str(a) for a in args])
    return out.getvalue()


def is_open(path):
    return str(path) in tables.file._open_files.filenames


def close_leaked(*paths):
    """Close files that a command left open (CMD-39/40), so that the test can read them."""
    for path in paths:
        for handler in list(tables.file._open_files.get_handlers_by_name(str(path))):
            handler.close()


def raw_matrix(path, key=None):
    with fanc.load(str(path)) as m:
        return np.asarray(m.matrix(key, norm=False, mask=False, check_valid=False))


def total(path):
    return int(raw_matrix(path)[np.triu_indices(raw_matrix(path).shape[0])].sum())


@pytest.fixture
def private_tmp(tmpdir, monkeypatch):
    """Temporary files of the command (tempfile module) go into this directory."""
    directory = tmpdir.mkdir('private_tmp')
    monkeypatch.setattr(tempfile, 'tempdir', str(directory))
    return directory


@pytest.fixture
def hic(tmpdir):
    """Normalised Hic, chr1 (20 bins) and chr2 (10 bins) of 500 bp."""
    path = write_hic(tmpdir.join('in.hic'))
    run('hic', path, '-n', '--norm-method', 'kr', '-f')
    return path


@pytest.fixture
def bad_input(tmpdir):
    path = tmpdir.join('bad.txt')
    path.write('not a matrix\n')
    return str(path)


# ---------------------------------------------------------------------------
# to-fanc, from-cooler
# ---------------------------------------------------------------------------

class TestToFanc:
    def test_cooler(self, tmpdir):
        out = tmpdir.join('o.hic')
        run('to_fanc', COOLER, out)
        close_leaked(out)
        with fanc.load(str(out)) as h, fanc.load(COOLER) as c:
            assert isinstance(h, fanc.Hic)
            assert np.allclose(np.nan_to_num(h.matrix(norm=False)), np.nan_to_num(c.matrix(norm=False)))
            assert np.allclose(np.nan_to_num(h.bias_vector()), np.nan_to_num(c.bias_vector()))

    def test_juicer_intra_tmp(self, tmpdir, private_tmp):
        out = tmpdir.join('o.hic')
        run('to_fanc', JUICER + '@2500000', out, '-I', '-tmp')
        with fanc.load(str(out)) as h, fanc.load(JUICER + '@2500000') as j:
            assert all(h.regions[e.source].chromosome == h.regions[e.sink].chromosome
                       for e in h.edges(lazy=True))
            chromosome = h.chromosomes()[0]
            assert np.allclose(np.nan_to_num(h.matrix((chromosome, chromosome), norm=False)),
                               np.nan_to_num(j.matrix((chromosome, chromosome), norm=False)))
        assert private_tmp.listdir() == []

    def test_fanc_input(self, tmpdir, hic):
        out = tmpdir.join('o.hic')
        run('to_fanc', hic, out)
        close_leaked(out)
        assert np.array_equal(raw_matrix(out), raw_matrix(hic))

    def test_from_cooler(self, tmpdir, private_tmp):
        out = tmpdir.join('o.hic')
        run('from_cooler', COOLER, out, '-tmp')
        with fanc.load(str(out)) as h, fanc.load(COOLER) as c:
            assert np.allclose(np.nan_to_num(h.matrix(norm=False)), np.nan_to_num(c.matrix(norm=False)))
        assert private_tmp.listdir() == []

    # CMD-36
    @pytest.mark.parametrize('command', ['to_fanc', 'from_cooler'])
    # CMD-36 (fixed): -tmp: a failure leaves an empty output file
    def test_tmp_failure(self, tmpdir, private_tmp, bad_input, command):
        out = tmpdir.join('o.hic')
        with pytest.raises((ValueError, OSError, SystemExit)):
            run(command, bad_input, out, '-tmp')
        assert not out.exists()
        assert private_tmp.listdir() == []

    # CMD-40
    @pytest.mark.parametrize('command', ['to_fanc', 'from_cooler'])
    # CMD-40 (fixed): the output file is left open
    def test_output_closed(self, tmpdir, hic, command):
        out = tmpdir.join('o.hic')
        run(command, hic, out)
        assert not is_open(out)


# ---------------------------------------------------------------------------
# to-cooler
# ---------------------------------------------------------------------------

class TestToCooler:
    def test_single_resolution(self, tmpdir, hic, private_tmp):
        out = tmpdir.join('o.cool')
        run('to_cooler', hic, out, '-M', '-tmp')
        with fanc.load(str(out)) as c, fanc.load(hic) as h:
            assert isinstance(c, CoolerHic)
            assert np.allclose(np.nan_to_num(c.matrix(norm=False)), np.nan_to_num(h.matrix(norm=False)))
            assert np.allclose(np.nan_to_num(c.matrix()), np.nan_to_num(h.matrix()))
        assert private_tmp.listdir() == []

    def test_multi_resolution(self, tmpdir, hic):
        out = tmpdir.join('o.mcool')
        run('to_cooler', hic, out, '-r', '1kb', '2kb')
        for resolution in (500, 1000, 2000):
            with fanc.load(str(out) + '@{}'.format(resolution)) as c:
                assert c.bin_size == resolution

    def test_options(self, tmpdir, hic, monkeypatch):
        import fanc.compatibility.cooler
        calls = []
        original = fanc.compatibility.cooler.to_cooler

        def spy(matrix, file_name, **kwargs):
            calls.append(kwargs)
            return original(matrix, file_name, **kwargs)
        monkeypatch.setattr(fanc.compatibility.cooler, 'to_cooler', spy)
        run('to_cooler', hic, tmpdir.join('o.cool'), '-u', '-M', '-S', '-t', 2, '--chromosomes', 'chr2,chr1')
        assert calls == [dict(balance=False, multires=False, resolutions=None, threads=2,
                              natural_order=False, chromosomes=['chr2', 'chr1'])]
        with fanc.load(str(tmpdir.join('o.cool'))) as c:
            assert c.chromosomes() == ['chr2', 'chr1']

    # CMD-36 (fixed): -tmp: a failure leaves an empty output file
    def test_tmp_failure(self, tmpdir, private_tmp, bad_input):
        out = tmpdir.join('o.cool')
        with pytest.raises((ValueError, OSError, SystemExit)):
            run('to_cooler', bad_input, out, '-tmp')
        assert not out.exists()
        assert private_tmp.listdir() == []

    # CMD-41 (fixed): resolutions (-r) are silently ignored with -M
    def test_resolutions_without_multi(self, tmpdir, hic):
        with pytest.raises(SystemExit):
            run('to_cooler', hic, tmpdir.join('o.cool'), '-M', '-r', '1kb')


# ---------------------------------------------------------------------------
# dump
# ---------------------------------------------------------------------------

def parse_sparse(text):
    rows = []
    for line in text.splitlines():
        fields = line.split('\t')
        rows.append((fields[0], int(fields[1]), int(fields[2]), fields[3], int(fields[4]), int(fields[5]),
                     float(fields[6])))
    return rows


def matrix_value(hic, row, **kwargs):
    """Matrix value for a dumped (chr, start, end, chr, start, end, value) row."""
    with fanc.load(hic) as h:
        regions = list(h.regions)
        ixs = {(r.chromosome, r.start - 1): r.ix for r in regions}  # dump writes BED starts
        m = h.matrix(**kwargs)
        return float(m[ixs[(row[0], row[1])], ixs[(row[3], row[4])]])


class TestDump:
    def test_sparse_stdout(self, hic):
        rows = parse_sparse(run('dump', hic))
        with fanc.load(hic) as h:
            n_edges = sum(1 for _ in h.edges(lazy=True))
            first = h.regions[0]
        assert len(rows) == n_edges
        assert rows[0][:3] == (first.chromosome, first.start - 1, first.end)
        for row in rows[::25]:
            assert np.isclose(row[6], matrix_value(hic, row))

    @pytest.mark.parametrize('args,kwargs', [
        (['-u'], dict(norm=False)),
        (['-e'], dict(oe=True)),
        (['-e', '-l', '-u'], dict(oe=True, log=True, norm=False)),
    ])
    def test_sparse_values(self, hic, args, kwargs):
        rows = parse_sparse(run('dump', hic, *args))
        for row in rows[::20]:
            assert np.isclose(row[6], matrix_value(hic, row, **kwargs))

    def test_only_intra(self, hic):
        rows = parse_sparse(run('dump', hic, '--only-intra'))
        assert rows and all(row[0] == row[3] for row in rows)

    def test_files_and_subset(self, tmpdir, hic, private_tmp):
        matrix, regions = tmpdir.join('m.txt'), tmpdir.join('r.bed')
        run('dump', hic, matrix, regions, '-s', 'chr1--chr2', '-tmp')
        row_regions = regions.dirpath().join('r_row.bed').readlines()
        col_regions = regions.dirpath().join('r_col.bed').readlines()
        assert len(row_regions) == 20 and len(col_regions) == 10
        with fanc.load(hic) as h:
            m = np.asarray(h.matrix(('chr1', 'chr2')))
        for line in matrix.readlines():
            i, j, value = line.split('\t')
            assert np.isclose(float(value), m[int(i), int(j)])
        assert private_tmp.listdir() == []

    def test_same_subset_regions(self, tmpdir, hic):
        regions = tmpdir.join('r.bed')
        run('dump', hic, tmpdir.join('m.txt'), regions, '-s', 'chr2--chr2')
        assert len(regions.readlines()) == 10

    def test_dense(self, tmpdir, hic):
        matrix, regions = tmpdir.join('m.txt'), tmpdir.join('r.bed')
        run('dump', hic, matrix, regions, '-S', '-e', '-l', '-s', 'chr1')
        with fanc.load(hic) as h:
            expected = np.asarray(np.ma.filled(h.matrix(('chr1', None), oe=True, log=True), np.nan))
        dumped = np.loadtxt(str(matrix))
        assert dumped.shape == (20, 30)
        finite = np.isfinite(expected)
        assert np.allclose(dumped[finite], expected[finite])

    # CMD-37 (fixed): -tmp without output file: nothing is printed, the temporary file is left
    def test_stdout_tmp(self, hic, private_tmp):
        assert run('dump', hic, '-tmp') == run('dump', hic)
        assert private_tmp.listdir() == []

    # CMD-37 (fixed): a subset with the row chromosome after the column chromosome raises KeyError
    def test_reversed_subset(self, hic):
        rows = parse_sparse(run('dump', hic, '-s', 'chr2--chr1'))
        assert len(rows) == len(parse_sparse(run('dump', hic, '-s', 'chr1--chr2')))
        assert all(row[0] == 'chr2' and row[3] == 'chr1' for row in rows)

    # CMD-37 (fixed): --only-intra is ignored for dense output
    def test_dense_only_intra(self, tmpdir, hic):
        matrix = tmpdir.join('m.txt')
        run('dump', hic, matrix, tmpdir.join('r.bed'), '-S', '--only-intra')
        dumped = np.loadtxt(str(matrix))
        assert np.all(np.nan_to_num(dumped[:20, 20:]) == 0)

    # CMD-37 (fixed): dense output without files raises ValueError
    def test_dense_requires_files(self, hic):
        with pytest.raises(SystemExit):
            run('dump', hic, '-S')

    # CMD-38 (fixed): region starts are written 1-based (FAN-C), not as BED (0-based)
    def test_bed_coordinates(self, tmpdir, hic):
        rows = parse_sparse(run('dump', hic))
        assert rows[0][1] == 0 and rows[0][2] == 500
        regions = tmpdir.join('r.bed')
        run('dump', hic, tmpdir.join('m.txt'), regions)
        assert regions.readlines()[0] == 'chr1\t0\t500\n'


# ---------------------------------------------------------------------------
# subset
# ---------------------------------------------------------------------------

class TestSubset:
    def test_subset(self, tmpdir, hic):
        out = tmpdir.join('s.hic')
        run('subset', hic, out, 'chr2', 'chr1:1-5000')
        with fanc.load(str(out)) as s:
            assert s.chromosomes() == ['chr2', 'chr1'] and len(s.regions) == 20
        assert np.array_equal(raw_matrix(out, ('chr2', 'chr2')), raw_matrix(hic, ('chr2', 'chr2')))

    def test_cooler_input(self, tmpdir):
        with pytest.raises(SystemExit):
            run('subset', COOLER, tmpdir.join('s.hic'), 'chr1')

    # CMD-41 (fixed): an unknown region silently gives an empty Hic
    def test_unknown_region(self, tmpdir, hic):
        with pytest.raises(SystemExit):
            run('subset', hic, tmpdir.join('s.hic'), 'chrX')

    # CMD-40 (fixed): the input file is left open
    def test_input_closed(self, tmpdir, hic):
        run('subset', hic, tmpdir.join('s.hic'), 'chr2')
        assert not is_open(hic)


# ---------------------------------------------------------------------------
# downsample
# ---------------------------------------------------------------------------

class TestDownsample:
    def test_fraction(self, tmpdir, hic):
        out = tmpdir.join('o.hic')
        run('downsample', hic, 0.5, out)
        assert total(out) == int(0.5 * total(hic))
        assert np.all(raw_matrix(out) <= raw_matrix(hic))

    def test_count_and_reference(self, tmpdir, hic, private_tmp):
        count = tmpdir.join('count.hic')
        run('downsample', hic, 1000, count)
        assert total(count) == 1000
        out = tmpdir.join('ref.hic')
        run('downsample', hic, count, out, '-tmp')
        assert total(out) == 1000
        assert private_tmp.listdir() == []

    # CMD-36 (fixed): -tmp: a failure leaves an empty output file
    def test_tmp_failure(self, tmpdir, hic, private_tmp):
        out = tmpdir.join('o.hic')
        with pytest.raises((ValueError, SystemExit)):
            run('downsample', hic, 10 ** 9, out, '-tmp')  # larger than the matrix
        assert not out.exists()
        assert private_tmp.listdir() == []

    # CMD-41 (fixed): an invalid sample size raises ValueError
    @pytest.mark.parametrize('n', ['abc', 0])
    def test_invalid_sample_size(self, tmpdir, hic, n):
        with pytest.raises(SystemExit):
            run('downsample', hic, n, tmpdir.join('o.hic'))

    # CMD-40 (fixed): the reference file is left open
    def test_reference_closed(self, tmpdir, hic):
        reference = tmpdir.join('ref.hic')
        run('downsample', hic, 500, reference)
        run('downsample', hic, reference, tmpdir.join('o.hic'))
        assert not is_open(reference)


# ---------------------------------------------------------------------------
# upgrade
# ---------------------------------------------------------------------------

OLD_BIAS = [1., 2., 0.5, 1.]
OLD_RAW = {(0, 0): 4, (0, 1): 6, (1, 2): 8, (2, 3): 2, (3, 3): 10}


def write_old_format(path, partitioned=False):
    """
    A Hic in the old generic FAN-C format: corrected weights, biases in
    /node_annot, edges in one table (or partitioned into /edges/chrpair_0_0).
    """
    fb = fanc.FileBased(str(path), mode='w')
    fb.meta._classid = 'HIC'

    class Node(tables.IsDescription):
        ix = tables.Int32Col(pos=0)
        chromosome = tables.StringCol(50, pos=1)
        start = tables.Int64Col(pos=2)
        end = tables.Int64Col(pos=3)

    class Annotation(tables.IsDescription):
        bias = tables.Float64Col(pos=0)

    class OldEdge(tables.IsDescription):
        source = tables.Int32Col(pos=0)
        sink = tables.Int32Col(pos=1)
        weight = tables.Float64Col(pos=2)

    nodes = fb.file.create_table('/', 'nodes', Node)
    annotations = fb.file.create_table('/', 'node_annot', Annotation)
    if partitioned:
        group = fb.file.create_group('/', 'edges')
        edges = fb.file.create_table(group, 'chrpair_0_0', OldEdge)
    else:
        edges = fb.file.create_table('/', 'edges', OldEdge)
    for i, bias in enumerate(OLD_BIAS):
        row = nodes.row
        row['ix'], row['chromosome'], row['start'], row['end'] = i, 'chr1', i * 100 + 1, (i + 1) * 100
        row.append()
        row = annotations.row
        row['bias'] = bias
        row.append()
    for (i, j), weight in OLD_RAW.items():
        row = edges.row
        row['source'], row['sink'], row['weight'] = i, j, weight * OLD_BIAS[i] * OLD_BIAS[j]
        row.append()
    fb.file.flush()
    fb.close()
    return str(path)


def write_legacy_hic(path):
    """A LegacyHic ('ACCESSOPTIMISEDHIC'): corrected weights, biases in /node_annot."""
    from fanc.hic import LegacyHic
    legacy = LegacyHic(str(path), mode='w')
    legacy.add_regions([fanc.GenomicRegion(chromosome='chr1', start=i * 100 + 1, end=(i + 1) * 100)
                        for i in range(4)])
    legacy.add_edges([fanc.Edge(source=i, sink=j, weight=weight * OLD_BIAS[i] * OLD_BIAS[j])
                      for (i, j), weight in OLD_RAW.items()])
    legacy.flush()

    class Annotation(tables.IsDescription):
        bias = tables.Float64Col(pos=0)
    annotations = legacy.file.create_table('/', 'node_annot', Annotation)
    for bias in OLD_BIAS:
        row = annotations.row
        row['bias'] = bias
        row.append()
    legacy.file.flush()
    legacy.close()
    return str(path)


def old_raw_matrix():
    m = np.zeros((4, 4))
    for (i, j), weight in OLD_RAW.items():
        m[i, j] = m[j, i] = weight
    return m


@pytest.fixture
def old_hic(tmpdir):
    """The old test Hic (no chromosome table)."""
    path = str(tmpdir.join('old.hic'))
    shutil.copy(OLD_HIC, path)
    return path


def has_chromosome_table(path):
    with fanc.load(str(path)) as h:
        return h._chromosomes_info is not None


class TestUpgrade:
    def test_chromosome_table_in_place(self, old_hic):
        before = raw_matrix(old_hic)
        assert not has_chromosome_table(old_hic)
        run('upgrade', old_hic, '-f')
        assert has_chromosome_table(old_hic)
        assert np.array_equal(raw_matrix(old_hic), before)

    def test_up_to_date(self, tmpdir, hic):
        with pytest.raises(SystemExit):
            run('upgrade', hic, tmpdir.join('o.hic'))
        peaks = os.path.join(TEST_DIR, 'test_peaks', 'rao2014.chr11_77400000_78600000.peaks')
        with pytest.raises(SystemExit):  # other current FAN-C files
            run('upgrade', peaks, tmpdir.join('o.peaks'))

    def test_old_format(self, tmpdir):
        old = write_old_format(tmpdir.join('old.h5'))
        out = tmpdir.join('new.hic')
        run('upgrade', old, out)
        close_leaked(old, out)
        assert np.array_equal(raw_matrix(out), old_raw_matrix())

    def test_old_format_partitioned(self, tmpdir):
        old = write_old_format(tmpdir.join('old.h5'), partitioned=True)
        out = tmpdir.join('new.hic')
        run('upgrade', old, out)
        close_leaked(old, out)
        assert np.array_equal(raw_matrix(out), old_raw_matrix())

    def test_legacy_hic(self, tmpdir):
        legacy = write_legacy_hic(tmpdir.join('legacy.hic'))
        out = tmpdir.join('new.hic')
        run('upgrade', legacy, out, '-f')
        assert np.array_equal(raw_matrix(out), old_raw_matrix())
        with fanc.load(str(out)) as h:
            assert np.allclose(h.bias_vector(), OLD_BIAS)

    def test_load_failure_closes_file(self, tmpdir):
        # CMD-40: a FAN-C class that fails to open the file must not leave it open
        old = write_old_format(tmpdir.join('old.h5'))
        with pytest.raises((ValueError, TypeError)):
            fanc.load(old)
        assert not is_open(old)

    def test_force_up_to_date_to_output(self, tmpdir, hic):
        out = tmpdir.join('o.hic')
        run('upgrade', hic, out, '-f')
        assert has_chromosome_table(out)
        assert np.array_equal(raw_matrix(out), raw_matrix(hic))

    def test_old_format_tmp(self, tmpdir, private_tmp):
        old = write_old_format(tmpdir.join('old.h5'))
        out = tmpdir.join('new.hic')
        run('upgrade', old, out, '-tmp')
        assert np.array_equal(raw_matrix(out), old_raw_matrix())
        assert private_tmp.listdir() == []

    def test_unknown_class(self, tmpdir):
        fb = fanc.FileBased(str(tmpdir.join('x.h5')), mode='w')
        fb.meta._classid = 'SOMETHING'
        fb.close()
        with pytest.raises(SystemExit):
            run('upgrade', str(tmpdir.join('x.h5')), tmpdir.join('o.hic'))

    # CMD-39 (fixed): the old format upgrade drops the biases (normalisation)
    def test_old_format_biases(self, tmpdir):
        old = write_old_format(tmpdir.join('old.h5'))
        out = tmpdir.join('new.hic')
        run('upgrade', old, out)
        close_leaked(old, out)
        with fanc.load(str(out)) as h:
            assert np.allclose(h.bias_vector(), OLD_BIAS)
            corrected = np.asarray(h.matrix())
        assert np.isclose(corrected[0, 1], 6 * OLD_BIAS[0] * OLD_BIAS[1])

    # CMD-39 (fixed): the old format upgrade without output file reports success, but writes nothing
    def test_old_format_without_output(self, tmpdir):
        old = write_old_format(tmpdir.join('old.h5'))
        with pytest.raises(SystemExit):
            run('upgrade', old)

    # CMD-39 (fixed): the old format upgrade leaves files open
    def test_old_format_closed(self, tmpdir):
        old = write_old_format(tmpdir.join('old.h5'))
        out = tmpdir.join('new.hic')
        run('upgrade', old, out)
        assert not is_open(old) and not is_open(out)

    # CMD-39 (fixed): a missing chromosome table is only upgraded with -f
    def test_chromosome_table_without_force(self, old_hic):
        run('upgrade', old_hic)
        assert has_chromosome_table(old_hic)

    # CMD-39 (fixed): the chromosome table upgrade into an output file fails with a misleading error
    @pytest.mark.parametrize('args', [[], ['-tmp']])
    def test_chromosome_table_to_output(self, tmpdir, old_hic, private_tmp, args):
        out = tmpdir.join('new.hic')
        run('upgrade', old_hic, out, *args)
        assert private_tmp.listdir() == []
        assert has_chromosome_table(out) and not has_chromosome_table(old_hic)
        assert np.array_equal(raw_matrix(out), raw_matrix(old_hic))

    # CMD-39 (fixed): -tmp without output file raises TypeError
    def test_chromosome_table_in_place_tmp(self, old_hic, private_tmp):
        run('upgrade', old_hic, '-f', '-tmp')
        assert has_chromosome_table(old_hic)
        assert private_tmp.listdir() == []

    # CMD-36 (fixed): -tmp: a failed upgrade leaves an empty output file
    def test_tmp_failure(self, tmpdir, hic, private_tmp):
        out = tmpdir.join('o.hic')
        with pytest.raises(SystemExit):
            run('upgrade', hic, out, '-tmp')  # up to date
        assert not out.exists()
        assert private_tmp.listdir() == []
