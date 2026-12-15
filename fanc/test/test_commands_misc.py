"""
Tests for ``fanc expected``, ``fanc stats``, ``fanc write-config``, the
top-level parser (``fanc_parser``) and the ``bin/fanc`` dispatcher (audit
batch 5).

Commands are called in-process with an argv list. ``bin/fanc`` is loaded as
a module and run with a patched ``sys.argv``; e-mails are recorded instead
of sent.

Regression tests for bugs found in the audit are marked with their audit
ID (CMD-n, see AUDIT.md).
"""
import contextlib
import gzip
import importlib.machinery
import importlib.util
import io
import logging
import os
import sys
import tempfile

import numpy as np
import pytest
import tables

import fanc
from fanc.commands import fanc_commands
from fanc.test.test_commands_pairs_hic import write_hic, run_pairs, run_hic, SAM1, SAM2, FASTA

TEST_DIR = os.path.dirname(os.path.realpath(__file__))
REPO_DIR = os.path.dirname(os.path.dirname(TEST_DIR))
BIN_FANC = os.path.join(REPO_DIR, 'bin', 'fanc')

pytestmark = pytest.mark.filterwarnings("ignore::DeprecationWarning",
                                        "ignore::FutureWarning",
                                        "ignore::UserWarning",
                                        "ignore::tables.NaturalNameWarning")


def run(command, *args):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        getattr(fanc_commands, command)(['fanc', command] + [str(a) for a in args])
    return out.getvalue()


def is_open(path):
    return str(path) in tables.file._open_files.filenames


@pytest.fixture
def private_tmp(tmpdir, monkeypatch):
    directory = tmpdir.mkdir('private_tmp')
    monkeypatch.setattr(tempfile, 'tempdir', str(directory))
    return directory


@pytest.fixture
def hic_files(tmpdir):
    return write_hic(tmpdir.join('a.hic')), write_hic(tmpdir.join('b.hic'), seed=2)


# ---------------------------------------------------------------------------
# bin/fanc and fanc_parser
# ---------------------------------------------------------------------------

@pytest.fixture
def fanc_main(monkeypatch):
    """Run bin/fanc in-process: main(*argv) -> stdout. Restores the root logger."""
    loader = importlib.machinery.SourceFileLoader('fanc_bin', BIN_FANC)
    spec = importlib.util.spec_from_loader('fanc_bin', loader)
    module = importlib.util.module_from_spec(spec)
    loader.exec_module(module)

    root = logging.getLogger('')
    handlers, level = list(root.handlers), root.level

    def main(*argv):
        monkeypatch.setattr(sys, 'argv', ['fanc'] + [str(a) for a in argv])
        out = io.StringIO()
        try:
            with contextlib.redirect_stdout(out):
                module.Fanc()
        finally:
            main.output = out.getvalue()
        return main.output

    yield main
    for handler in root.handlers:
        if handler not in handlers:
            handler.close()
    root.handlers[:] = handlers
    root.setLevel(level)


@pytest.fixture
def emails(monkeypatch):
    sent = []
    import fanc.tools.emails

    def send_email(to_address, message, subject='', **kwargs):
        sent.append(dict(to=to_address, message=message, subject=subject, **kwargs))
    monkeypatch.setattr(fanc.tools.emails, 'send_email', send_email)
    return sent


EMAIL_ARGS = ['-m', 'me@example.org', '--smtp-server', 'smtp.example.org:587',
              '--smtp-username', 'user', '--smtp-password', 's3cr3t',
              '--smtp-sender-address', 'fanc@example.org']


class TestTopLevel:
    def test_no_command(self, fanc_main):
        with pytest.raises(SystemExit) as e:
            fanc_main()
        assert e.value.code == 1

    def test_unknown_command(self, fanc_main):
        with pytest.raises(SystemExit):
            fanc_main('no-such-command')

    def test_version(self, fanc_main):
        with pytest.raises(SystemExit):
            fanc_main('-V')
        assert fanc_main.output.strip() == fanc.__version__

    def test_dispatch_and_logging(self, fanc_main, tmpdir):
        log = tmpdir.join('log.txt')
        config_file = tmpdir.join('fanc.conf')
        fanc_main('-vvv', '-l', log, 'write-config', config_file)
        assert config_file.exists()
        assert 'FAN-C version' in log.read()
        assert logging.getLogger('').level == logging.DEBUG

    @pytest.mark.parametrize('flags,level', [([], logging.INFO), (['-v'], logging.WARN),
                                             (['-vv'], logging.INFO)])
    def test_verbosity(self, fanc_main, tmpdir, flags, level):
        fanc_main(*(flags + ['write-config', tmpdir.join('c')]))
        assert logging.getLogger('').level == level

    def test_silent(self, fanc_main, tmpdir):
        before = len([h for h in logging.getLogger('').handlers if type(h) is logging.StreamHandler])
        fanc_main('-s', 'write-config', tmpdir.join('c'))
        after = len([h for h in logging.getLogger('').handlers if type(h) is logging.StreamHandler])
        assert after == before

    def test_email_success(self, fanc_main, emails, tmpdir):
        fanc_main(*(EMAIL_ARGS + ['write-config', tmpdir.join('c')]))
        assert len(emails) == 1 and 'completed' in emails[0]['subject']
        assert emails[0]['to'] == 'me@example.org' and emails[0]['server'] == 'smtp.example.org:587'
        assert emails[0]['credentials'] == ('user', 's3cr3t')
        assert emails[0]['from_address'] == 'fanc@example.org'

    def test_email_failure(self, fanc_main, emails, tmpdir, monkeypatch):
        def fail(argv, **kwargs):
            raise RuntimeError("command failed")
        monkeypatch.setattr(fanc_commands, 'write_config', fail)
        with pytest.raises(RuntimeError):
            fanc_main(*(EMAIL_ARGS + ['write-config', tmpdir.join('c')]))
        assert len(emails) == 1 and 'failed' in emails[0]['subject']
        assert 'command failed' in emails[0]['message']

    def test_usage_lists_commands(self):
        usage = fanc_commands.fanc_parser().format_usage()
        for name in dir(fanc_commands):
            if name.endswith('_parser') and name != 'fanc_parser':
                assert name[:-7].replace('_', '-') in usage
        deprecated = usage[usage.index('-- Deprecated --'):]
        for name in ('from-juicer', 'from-cooler', 'stats', 'subset'):
            assert name in deprecated

    # CMD-42 (fixed): the SMTP password is written to the log and the e-mail
    def test_password_not_logged(self, fanc_main, emails, tmpdir):
        log = tmpdir.join('log.txt')
        fanc_main(*(['-vvv', '-l', log] + EMAIL_ARGS + ['write-config', tmpdir.join('c')]))
        assert 's3cr3t' not in log.read()
        assert 's3cr3t' not in emails[0]['message']
        assert '--smtp-password ***' in log.read()

    # CMD-43 (fixed): module attributes that are not commands were dispatched
    @pytest.mark.parametrize('name', ['os', 'logger', 'fanc_parser', 'map_parser', '_remove_files'])
    def test_not_a_command(self, fanc_main, name):
        with pytest.raises(SystemExit):
            fanc_main(name)

    # CMD-44 (fixed): the log file (-l) is not passed on to the fanc auto subcommands
    def test_auto_silent(self, fanc_main, tmpdir):
        out = fanc_main('-s', 'auto', SAM1, SAM2, tmpdir.join('out'), '-g', FASTA, '-r', 'HindIII',
                        '--run-with', 'test')
        commands = [line for line in out.splitlines() if 'fanc' in line]
        assert commands and all('fanc -s ' in line for line in commands)

    def test_auto_log_file(self, fanc_main, tmpdir):
        log = tmpdir.join('log.txt')
        out = fanc_main('-l', log, 'auto', SAM1, SAM2, tmpdir.join('out'), '-g', FASTA, '-r', 'HindIII',
                        '--run-with', 'test')
        commands = [line for line in out.splitlines() if 'fanc' in line]
        assert commands and all('-l {}'.format(log) in line for line in commands)


# ---------------------------------------------------------------------------
# expected
# ---------------------------------------------------------------------------

def read_table(path):
    with open(str(path)) as f:
        header = f.readline().rstrip('\n').split('\t')
        rows = [line.rstrip('\n').split('\t') for line in f]
    return header, rows


class TestExpected:
    def test_two_matrices(self, tmpdir, hic_files):
        out, plot = tmpdir.join('e.tsv'), tmpdir.join('e.pdf')
        run('expected', hic_files[0], hic_files[1], out, '-l', 'a', 'b', '-p', plot)
        header, rows = read_table(out)
        assert header == ['distance', 'a', 'b']
        for i, path in enumerate(hic_files):
            with fanc.load(path) as h:
                expected = h.expected_values()[0]
            assert np.allclose([float(r[i + 1]) for r in rows], expected)
        assert [int(r[0]) for r in rows] == [i * 500 for i in range(len(rows))]
        assert plot.size() > 0

    def test_chromosome_options(self, tmpdir, hic_files, private_tmp):
        run_hic(hic_files[0], '-n', '-f')
        out = tmpdir.join('e.tsv')
        run('expected', hic_files[0], out, '-c', 'chr2', '-N', '--recalculate', '-tmp')
        header, rows = read_table(out)
        assert header == ['distance', 'Matrix_0']
        with fanc.load(hic_files[0]) as h:
            expected = h.expected_values(selected_chromosome='chr2', norm=False)
        assert np.allclose([float(r[1]) for r in rows], expected)
        assert private_tmp.listdir() == []

    def test_label_mismatch(self, tmpdir, hic_files):
        with pytest.raises(SystemExit):
            run('expected', hic_files[0], tmpdir.join('e.tsv'), '-l', 'a', 'b')

    # CMD-45 (fixed, user decision: usage error): matrices with different numbers of bins raised IndexError
    def test_different_sizes(self, tmpdir, hic_files):
        small = str(tmpdir.join('small.hic'))
        run_hic(hic_files[1], small, '-b', '500', '--chromosomes', 'chr2')
        for inputs in ([hic_files[0], small], [small, hic_files[0]]):
            out = tmpdir.join('e.tsv')
            with pytest.raises(SystemExit):
                run('expected', inputs[0], inputs[1], out, '-l', 'x', 'y')
            assert not out.exists()
        # the same chromosome in both matrices works
        out = tmpdir.join('chr2.tsv')
        run('expected', hic_files[0], small, out, '-c', 'chr2')
        assert len(read_table(out)[1]) == 10

    # CMD-45 (fixed): matrices with different bin sizes gave an empty output file
    def test_different_bin_sizes(self, tmpdir, hic_files):
        binned = str(tmpdir.join('binned.hic'))
        run_hic(hic_files[1], binned, '-b', '1kb')
        out = tmpdir.join('e.tsv')
        with pytest.raises(SystemExit):
            run('expected', hic_files[0], binned, out, '-l', 'x', 'y')
        assert not out.exists()

    # CMD-45 (fixed): an unknown chromosome raises KeyError
    def test_unknown_chromosome(self, tmpdir, hic_files):
        with pytest.raises(SystemExit):
            run('expected', hic_files[0], tmpdir.join('e.tsv'), '-c', 'chrX')


# ---------------------------------------------------------------------------
# stats
# ---------------------------------------------------------------------------

def read_stats(path):
    with open(str(path)) as f:
        assert f.readline() == 'type\tfile\tproperty\tcount\n'
        return [tuple(line.rstrip('\n').split('\t')) for line in f]


@pytest.fixture
def filtered_hic(tmpdir):
    path = write_hic(tmpdir.join('f.hic'))
    run_hic(path, '-d', '1', '-f')  # mask the diagonal and its neighbours
    return path


class TestStats:
    @pytest.fixture
    def pairs(self, tmpdir):
        path = str(tmpdir.join('p.pairs'))
        run_pairs(SAM1, SAM2, path, '-g', FASTA, '-r', 'HindIII', '-l', '-d', '5000')
        return path

    def test_pairs(self, tmpdir, pairs):
        out = tmpdir.join('s.txt')
        run('stats', out, '-p', str(tmpdir))
        rows = read_stats(out)
        per_file = {r[2]: int(r[3]) for r in rows if r[1] == pairs}
        with fanc.load(pairs) as p:
            statistics = p.filter_statistics()
        for key in ('self-ligations', 'restriction site distance', 'valid'):
            assert per_file[key] == statistics[key]
        summary = {r[2]: int(r[3]) for r in rows if r[1] == 'total'}
        assert summary['remaining'] == per_file['valid']
        assert summary['filtered'] == per_file['total'] - per_file['valid']

    # CMD-46 (fixed): pairs statistics leave out the read filters applied while loading
    def test_pairs_read_filters(self, tmpdir, pairs):
        out = tmpdir.join('s.txt')
        run('stats', out, '-p', pairs)
        per_file = {r[2]: int(r[3]) for r in read_stats(out) if r[1] == pairs}
        with fanc.load(pairs) as p:
            statistics = p.filter_statistics()
        for key, value in statistics.items():
            assert per_file.get(key, 0) == value

    def test_fastq(self, tmpdir):
        directory = tmpdir.mkdir('fastq')
        directory.join('a.fq').write('@r\nACGT\n+\nIIII\n' * 3)
        with gzip.open(str(directory.join('b.fastq.gz')), 'wt') as f:
            f.write('@r\nACGT\n+\nIIII\n' * 5)
        directory.join('other.txt').write('x')
        out = tmpdir.join('s.txt')
        run('stats', out, '-f', directory)
        rows = read_stats(out)
        counts = {os.path.basename(r[1]): float(r[3]) for r in rows}
        assert counts == {'a.fq': 3, 'b.fastq.gz': 5, 'total': 8}

    def test_hic_per_file(self, tmpdir, filtered_hic):
        out = tmpdir.join('s.txt')
        run('stats', out, '-c', filtered_hic)
        rows = read_stats(out)
        with fanc.load(filtered_hic) as h:
            statistics = h.filter_statistics()
        per_file = {r[2]: int(r[3]) for r in rows if r[1] == filtered_hic}
        for key, value in statistics.items():
            assert per_file.get(key, 0) == value

    # CMD-46 (fixed): Hic summary: remaining/filtered use a missing key, total is the last file only
    def test_hic_summary(self, tmpdir, filtered_hic, hic_files):
        out = tmpdir.join('s.txt')
        run('stats', out, '-c', filtered_hic, hic_files[0])
        rows = read_stats(out)
        per_file = {(r[1], r[2]): int(r[3]) for r in rows if r[1] != 'total'}
        summary = {r[2]: int(r[3]) for r in rows if r[1] == 'total'}
        files = (filtered_hic, hic_files[0])
        assert summary['total'] == sum(per_file[(f, 'total')] for f in files)
        assert summary['remaining'] == sum(per_file[(f, 'valid')] for f in files)
        assert summary['filtered'] == summary['total'] - summary['remaining'] > 0

    # CMD-46 (fixed): FASTQ read counts are written as floats
    def test_fastq_integer_counts(self, tmpdir):
        tmpdir.join('a.fq').write('@r\nACGT\n+\nIIII\n' * 3)
        out = tmpdir.join('s.txt')
        run('stats', out, '-f', tmpdir.join('a.fq'))
        assert all('.' not in r[3] for r in read_stats(out))

    # CMD-46 (fixed): input files are left open
    def test_files_closed(self, tmpdir, hic_files):
        run('stats', tmpdir.join('s.txt'), '-c', hic_files[0])
        assert not is_open(hic_files[0])


# ---------------------------------------------------------------------------
# write-config
# ---------------------------------------------------------------------------

class TestWriteConfig:
    def test_write(self, tmpdir):
        from fanc.config import _default_config_content
        path = tmpdir.join('fanc.conf')
        run('write_config', path)
        assert path.read() == _default_config_content
        path.write('old')
        run('write_config', path, '-f')
        assert path.read() == _default_config_content

    def test_default_location(self, tmpdir, monkeypatch):
        monkeypatch.setenv('HOME', str(tmpdir))
        run('write_config')
        assert tmpdir.join('.fanc.conf').exists()

    # CMD-47 (fixed): an existing file raises OSError instead of a usage error
    def test_existing_file(self, tmpdir):
        path = tmpdir.join('fanc.conf')
        path.write('old')
        with pytest.raises(SystemExit):
            run('write_config', path)
        assert path.read() == 'old'
