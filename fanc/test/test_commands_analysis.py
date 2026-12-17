"""
Command-level tests for the analysis commands (audit batch 6, light pass):
``fanc compare``, ``fanc aggregate``, ``fanc insulation``,
``fanc directionality``, ``fanc compartments``, ``fanc pca``,
``fanc boundaries`` and ``fanc cis-trans``.

The analysis itself is tested with the library modules (test_comparisons,
test_aggregate, test_domains, test_compartments, test_stats); these tests
cover argument handling, outputs and file handling of the commands.

Regression tests for bugs found in the audit are marked with their audit
ID (CMD-n, see AUDIT.md).
"""
import contextlib
import io
import os

import numpy as np
import pytest
import tables

import fanc
from fanc.commands import fanc_commands
from fanc.test.test_commands_pairs_hic import write_hic

pytestmark = pytest.mark.filterwarnings("ignore::DeprecationWarning",
                                        "ignore::FutureWarning",
                                        "ignore::UserWarning",
                                        "ignore::RuntimeWarning",
                                        "ignore::tables.NaturalNameWarning")


def run(command, *args):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        getattr(fanc_commands, command)(['fanc', command] + [str(a) for a in args])
    return out.getvalue()


def is_open(path):
    return str(path) in tables.file._open_files.filenames


@pytest.fixture
def hics(tmpdir):
    """Two normalised Hic files, chr1 (20 bins) and chr2 (10 bins) of 500 bp."""
    paths = write_hic(tmpdir.join('a.hic')), write_hic(tmpdir.join('b.hic'), seed=2)
    for path in paths:
        run('hic', path, '-n', '-f')
    return paths


@pytest.fixture
def bed(tmpdir):
    path = tmpdir.join('r.bed')
    path.write('chr1\t2000\t4000\nchr1\t6000\t8000\n')
    return str(path)


@pytest.fixture
def scored_bed(tmpdir):
    path = tmpdir.join('scores.bed')
    path.write('chr1\t2000\t4000\t.\t2\nchr1\t6000\t8000\t.\t3\n')
    return str(path)


class TestCompare:
    def test_regions_bed(self, tmpdir, scored_bed):
        out = tmpdir.join('fc.bed')
        run('compare', scored_bed, scored_bed, out, '-o', 'bed')
        scores = [float(line.split('\t')[4]) for line in out.readlines()]
        assert scores == [1.0, 1.0]

    def test_matrices(self, tmpdir, hics):
        out = tmpdir.join('fc.cmp')
        run('compare', hics[0], hics[1], out, '-c', 'difference', '-u', '-S')
        with fanc.load(str(out)) as d, fanc.load(hics[0]) as a, fanc.load(hics[1]) as b:
            expected = np.asarray(a.matrix(norm=False)) - np.asarray(b.matrix(norm=False))  # first - second
            m = np.asarray(d.matrix())
            assert np.allclose(np.nan_to_num(m), np.nan_to_num(expected))

    def test_unknown_comparison(self, tmpdir, hics):
        with pytest.raises(SystemExit):
            run('compare', hics[0], hics[1], tmpdir.join('x.cmp'), '-c', 'ratio')

    # CMD-48 (fixed): an unknown output format for region comparisons silently writes nothing
    def test_unknown_output_format(self, tmpdir, scored_bed):
        with pytest.raises(SystemExit):
            run('compare', scored_bed, scored_bed, tmpdir.join('fc.out'), '-o', 'xyz')


class TestAggregate:
    def test_matrix_and_aggregate_input(self, tmpdir, hics, bed):
        agg, m1, m2 = tmpdir.join('a.agg'), tmpdir.join('m1.txt'), tmpdir.join('m2.txt')
        run('aggregate', hics[0], bed, agg, '-m', m1)
        run('aggregate', agg, '-m', m2)
        assert np.allclose(np.loadtxt(str(m1)), np.loadtxt(str(m2)), equal_nan=True)

    # CMD-49 (fixed): a matrix without a regions file raises TypeError
    def test_missing_regions(self, tmpdir, hics):
        with pytest.raises(SystemExit):
            run('aggregate', hics[0], '-m', tmpdir.join('m.txt'))

    # CMD-49 (fixed): a FAN-C regions file is left open
    def test_regions_file_closed(self, tmpdir, hics):
        run('aggregate', hics[0], hics[1], '-m', tmpdir.join('m.txt'))
        assert not is_open(hics[1])


class TestDomainScores:
    def test_insulation_outputs(self, tmpdir, hics):
        out = tmpdir.join('a.ins')
        run('insulation', hics[0], out, '-w', '1500', '2500')
        with fanc.load(str(out)) as scores:
            assert scores.window_sizes == [1500, 2500]
        run('insulation', out, tmpdir.join('ins'), '-o', 'bed')
        assert sorted(f.basename for f in tmpdir.listdir('ins_*')) == ['ins_1.5kb.bed', 'ins_2.5kb.bed']
        assert 'Window sizes' in run('insulation', out)

    def test_directionality(self, tmpdir, hics):
        out = tmpdir.join('a.di')
        run('directionality', hics[0], out, '-w', '1500', '-r', 'chr1')
        with fanc.load(str(out)) as scores:
            assert scores.chromosomes() == ['chr1']

    # CMD-50 (fixed): the input matrix is left open
    @pytest.mark.parametrize('command', ['insulation', 'directionality'])
    def test_input_closed(self, tmpdir, hics, command):
        run(command, hics[0], tmpdir.join('scores'), '-w', '1500')
        assert not is_open(hics[0])


class TestCompartments:
    def test_ab_and_eigenvector(self, tmpdir, hics):
        ab, ev = tmpdir.join('a.ab'), tmpdir.join('ev.bed')
        run('compartments', hics[0], ab, '-v', ev)
        assert len(ev.readlines()) == 30
        with pytest.raises(SystemExit):  # existing eigenvector file
            run('compartments', hics[0], ab, '-v', ev)

    # CMD-51 (fixed): the message for an existing non-AB file has a literal {} and suggests -f
    def test_existing_matrix_at_output(self, tmpdir, hics, capsys):
        with pytest.raises(SystemExit):
            run('compartments', hics[0], hics[1])
        err = capsys.readouterr().err
        assert hics[1] in err and '--recalculate' in err

    # CMD-51 (fixed): an existing non-FAN-C file at the output raises ValueError
    def test_existing_text_at_output(self, tmpdir, hics):
        other = tmpdir.join('other.txt')
        other.write('x')
        with pytest.raises(SystemExit):
            run('compartments', hics[0], other)


class TestPca:
    def test_pca_and_replot(self, tmpdir, hics):
        out, plot = tmpdir.join('pca.txt'), tmpdir.join('pca.pdf')
        run('pca', hics[0], hics[1], out, '-n', 'a', 'b', '-s', '50')
        lines = out.readlines()
        assert lines[0].split('\t')[0] == 'sample' and lines[1].startswith('a\t')
        replot = tmpdir.join('replot.pdf')
        run('pca', out, tmpdir.join('unused.txt'), '-p', replot)
        assert replot.size() > 0
        with pytest.raises(SystemExit):  # existing output
            run('pca', hics[0], hics[1], out)

    def test_replot_with_names_colors_markers(self, tmpdir, hics):
        """Found in the audit run: names, colours and markers were counted against the
        number of input files (1) instead of the samples in the table."""
        out = tmpdir.join('pca.txt')
        run('pca', hics[0], hics[1], hics[0], out, '-n', 'a', 'b', 'c', '-s', '50')
        replot = tmpdir.join('replot.pdf')
        run('pca', out, tmpdir.join('unused.txt'), '-p', replot, '-v', '1', '2',
            '-n', 'x', 'y', 'z', '-c', 'red', 'blue', 'green', '-m', 'o', 's', '^')
        assert replot.size() > 0
        for option, values in (('-n', ['x', 'y']), ('-c', ['red']), ('-m', ['o', 's', '^', 'D'])):
            with pytest.raises(SystemExit):
                run('pca', out, tmpdir.join('unused.txt'), '-f', '-p', replot, option, *values)

    # CMD-52 (fixed): a single matrix input does nothing, or fails reading it as a PCA table
    @pytest.mark.parametrize('plot', [False, True])
    def test_single_matrix(self, tmpdir, hics, plot):
        args = [hics[0], tmpdir.join('pca.txt')] + (['-p', tmpdir.join('pca.pdf')] if plot else [])
        with pytest.raises(SystemExit):
            run('pca', *args)


class TestBoundariesCisTrans:
    def test_boundaries(self, tmpdir, hics):
        scores = tmpdir.join('a.ins')
        run('insulation', hics[0], scores, '-w', '1500')
        out = tmpdir.join('b.bed')
        run('boundaries', scores, out)
        assert out.exists()

    def test_cis_trans(self, tmpdir, hics):
        out = tmpdir.join('ct.txt')
        printed = run('cis_trans', hics[0], hics[1], '-o', out)
        lines = out.readlines()
        assert lines[0] == 'file\tcis\ttrans\tratio\tfactor\n' and len(lines) == 3
        assert 'ratio' in printed

    def test_boundaries_bed_input(self, tmpdir):
        """Scores from a BED file (found in the audit run: crashed closing the BED object)."""
        scores = tmpdir.join('scores.bed')
        values = [1.0, 0.9, 1.1, 1.0, 0.8, 0.5, 0.1, -2.0, 0.2, 0.6, 0.9, 1.0, 1.1, 0.9, 1.0]
        scores.write(''.join('chr1\t{}\t{}\t.\t{}\n'.format(i * 1000, (i + 1) * 1000, v)
                             for i, v in enumerate(values)))
        out = tmpdir.join('b.bed')
        run('boundaries', scores, out)
        lines = [line.split('\t') for line in out.readlines()]
        assert [(l[0], int(l[1]), int(l[2])) for l in lines] == [('chr1', 7000, 8000)]

    # CMD-53 (fixed): a Hic input raises AttributeError
    def test_boundaries_matrix_input(self, tmpdir, hics):
        with pytest.raises(SystemExit):
            run('boundaries', hics[0], tmpdir.join('b.bed'))
