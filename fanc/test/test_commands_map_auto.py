"""
Tests for the ``fanc map``, ``fanc fragments``, ``fanc sort_sam`` and
``fanc auto`` commands (audit batch 2).

Commands are called in-process with an argv list. Mapping uses small
Bowtie2, BWA and BWA-mem2 indexes of the lambda phage genome (built once
per module) and simulated read pairs. ``fanc auto`` is tested by its
generated commands (``--run-with test``), with fake SGE/Slurm submission
commands, and with one complete local run.

Regression tests for bugs found in the audit are marked with their audit
ID (CMD-n, see AUDIT.md).
"""
import gzip
import os
import random
import shutil
import subprocess
import sys
import tempfile
import time
import warnings

import numpy as np
import pysam
import pytest

import fanc
import fanc.map
import fanc.commands.auto as auto_module
from fanc.commands.auto import (auto, file_type, file_basename, CommandTask,
                                ParallelTaskRunner, SgeTaskRunner, SlurmTaskRunner)
from fanc.commands import fanc_commands
from fanc.commands.fanc_commands import fragments, sort_sam
from fanc.config import config
from fanc.tools.general import which, get_sam_mapper, mapper_index

TEST_DIR = os.path.dirname(os.path.realpath(__file__))
REPO_DIR = os.path.dirname(os.path.dirname(TEST_DIR))
FASTA = os.path.join(TEST_DIR, 'test_pairs', 'lambda_genome', 'lambda_virus.fa')
SAM1 = os.path.join(TEST_DIR, 'test_pairs', 'lambda_reads1.sam')
SAM2 = os.path.join(TEST_DIR, 'test_pairs', 'lambda_reads2.sam')
JUICER = os.path.join(TEST_DIR, 'test_matrix', 'test_juicer.hic')
COOLER = os.path.join(TEST_DIR, 'test_matrix', 'test_cooler.hic')
LAMBDA = 'gi|9626243|ref|NC_001416.1|'
N_READS = 200

pytestmark = pytest.mark.filterwarnings("ignore::DeprecationWarning",
                                        "ignore::FutureWarning",
                                        "ignore::UserWarning")

needs_mappers = pytest.mark.skipif(
    any(which(tool) is None for tool in ('bowtie2', 'bowtie2-build', 'bwa', 'bwa-mem2')),
    reason="Bowtie2, BWA and BWA-mem2 are required")


def run_map(*args):
    fanc_commands.map(['fanc', 'map'] + [str(a) for a in args])


class _Closable(object):
    def close(self):
        pass


class Spy(object):
    """Replace attribute ``name`` of ``owner`` with a recording wrapper."""

    def __init__(self, monkeypatch, owner, name, call_original=True, result=None):
        self.calls = []
        original = getattr(owner, name)

        def spy(*args, **kwargs):
            self.calls.append((args, kwargs))
            if call_original:
                return original(*args, **kwargs)
            return result
        monkeypatch.setattr(owner, name, spy)


@pytest.fixture
def private_tmp(tmpdir, monkeypatch):
    """Temporary files of the command (tempfile module) go into this directory."""
    directory = tmpdir.mkdir('private_tmp')
    monkeypatch.setattr(tempfile, 'tempdir', str(directory))
    return directory


def n_reads(path):
    with pysam.AlignmentFile(str(path), check_sq=False) as f:
        return sum(1 for _ in f)


def read_names(path):
    with pysam.AlignmentFile(str(path), check_sq=False) as f:
        return [r.query_name for r in f]


# ---------------------------------------------------------------------------
# fixtures: genome indexes and reads
# ---------------------------------------------------------------------------

@pytest.fixture(scope='module')
def lambda_reads(tmpdir_factory):
    """Simulated read pairs: 50 bp from both ends of 300-2500 bp fragments."""
    directory = tmpdir_factory.mktemp('reads')
    rng = random.Random(1)
    with open(FASTA) as f:
        sequence = ''.join(line.strip() for line in f if not line.startswith('>'))
    complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
    r1, r2 = str(directory.join('reads_1.fq')), str(directory.join('reads_2.fq'))
    with open(r1, 'w') as f1, open(r2, 'w') as f2:
        for i in range(N_READS):
            a = rng.randrange(0, len(sequence) - 3000)
            b = a + rng.randrange(300, 2500)
            s2 = ''.join(complement[c] for c in reversed(sequence[b:b + 50]))
            f1.write('@r{}\n{}\n+\n{}\n'.format(i, sequence[a:a + 50], 'I' * 50))
            f2.write('@r{}\n{}\n+\n{}\n'.format(i, s2, 'I' * 50))
    return r1, r2


@pytest.fixture(scope='module')
def indexes(tmpdir_factory):
    if any(which(tool) is None for tool in ('bowtie2-build', 'bwa', 'bwa-mem2')):
        pytest.skip("Bowtie2, BWA and BWA-mem2 are required")
    directory = tmpdir_factory.mktemp('index')
    paths = {name: str(directory.join(name)) for name in ('bt2', 'large', 'bwa', 'mem2')}
    null = subprocess.DEVNULL
    subprocess.check_call(['bowtie2-build', '-q', FASTA, paths['bt2']], stdout=null, stderr=null)
    subprocess.check_call(['bowtie2-build', '-q', '--large-index', FASTA, paths['large']],
                          stdout=null, stderr=null)
    subprocess.check_call(['bwa', 'index', '-p', paths['bwa'], FASTA], stdout=null, stderr=null)
    subprocess.check_call(['bwa-mem2', 'index', '-p', paths['mem2'], FASTA], stdout=null, stderr=null)
    return paths


@pytest.fixture
def fanc_on_path(tmpdir, monkeypatch):
    """A 'fanc' executable on PATH that runs bin/fanc with this Python."""
    bin_dir = tmpdir.mkdir('bin')
    shim = bin_dir.join('fanc')
    shim.write('#!/bin/sh\nexec "{}" "{}" "$@"\n'.format(sys.executable,
                                                          os.path.join(REPO_DIR, 'bin', 'fanc')))
    shim.chmod(0o755)
    monkeypatch.setenv('PATH', str(bin_dir) + os.pathsep + os.environ.get('PATH', ''))
    return str(shim)


# ---------------------------------------------------------------------------
# fanc map
# ---------------------------------------------------------------------------

@needs_mappers
class TestMap:
    @pytest.mark.parametrize('index,mapper', [('bt2', 'bowtie2'), ('bwa', 'bwa'), ('mem2', 'bwa-mem2')])
    def test_index_types(self, indexes, lambda_reads, tmpdir, index, mapper):
        out = tmpdir.join('out.bam')
        run_map(lambda_reads[0], indexes[index], out)
        assert n_reads(out) == N_READS
        assert get_sam_mapper(str(out)) == mapper

    def test_mapper_type(self, indexes, lambda_reads, tmpdir, monkeypatch):
        spy = Spy(monkeypatch, fanc.map, 'iterative_mapping')
        out = tmpdir.join('out.bam')
        run_map(lambda_reads[0], indexes['bwa'] + '.', out, '--mapper-type', 'bwa')
        assert type(spy.calls[0][0][2]) is fanc.map.BwaMapper
        assert n_reads(out) == N_READS

    def test_options_reach_library(self, indexes, lambda_reads, tmpdir, monkeypatch):
        spy = Spy(monkeypatch, fanc.map, 'iterative_mapping')
        out = str(tmpdir.join('out.bam'))
        run_map(lambda_reads[0], indexes['bt2'], out, '-m', 30, '-s', 5, '--trim-front', '-t', 3,
                '-q', 20, '-r', 'HindIII,DpnII', '-k', 2, '-b', 50, '--memory-map')
        (fastq, output, mapper), kwargs = spy.calls[0]
        assert (fastq, output) == (lambda_reads[0], out)
        assert kwargs == dict(threads=1, min_size=30, step_size=5, batch_size=50, trim_front=True,
                              restriction_enzyme=['HindIII', 'DpnII'])
        assert type(mapper) is fanc.map.Bowtie2Mapper
        assert (mapper.threads, mapper.min_quality) == (3, 20)
        assert mapper.args == ['--mm', '-k', '2']
        assert n_reads(out) >= N_READS

    def test_defaults(self, indexes, lambda_reads, tmpdir, monkeypatch):
        spy = Spy(monkeypatch, fanc.map, 'iterative_mapping', call_original=False)
        for index in ('bt2', 'bwa', 'mem2'):
            run_map(lambda_reads[0], indexes[index], tmpdir.join(index + '.bam'))
        qualities = [call[0][2].min_quality for call in spy.calls]
        assert qualities == [30, 3, 3]
        assert spy.calls[0][1]['restriction_enzyme'] is None
        assert spy.calls[2][0][2]._path == config.bwa_mem2_path

    def test_fanc_parallel_and_all_alignments(self, indexes, lambda_reads, tmpdir, monkeypatch):
        spy = Spy(monkeypatch, fanc.map, 'iterative_mapping', call_original=False)
        run_map(lambda_reads[0], indexes['bt2'], tmpdir.join('o.bam'), '--fanc-parallel', '-t', 4,
                '-a', '-k', 3)
        (_, _, mapper), kwargs = spy.calls[0]
        assert kwargs['threads'] == 4 and mapper.threads == 1
        assert mapper.args == ['-a']

    @pytest.mark.parametrize('index,cls', [('bt2', fanc.map.SimpleBowtie2Mapper),
                                           ('bwa', fanc.map.SimpleBwaMapper)])
    def test_no_iterative(self, indexes, lambda_reads, tmpdir, monkeypatch, index, cls):
        spy = Spy(monkeypatch, fanc.map, 'iterative_mapping')
        out = tmpdir.join('o.bam')
        run_map(lambda_reads[0], indexes[index], out, '--no-iterative')
        assert type(spy.calls[0][0][2]) is cls
        assert n_reads(out) == N_READS

    def test_bwa_memory_map(self, indexes, lambda_reads, tmpdir, monkeypatch):
        spy = Spy(monkeypatch, fanc.map, 'iterative_mapping', call_original=False)
        run_map(lambda_reads[0], indexes['bwa'], tmpdir.join('o.bam'), '--memory-map')
        assert spy.calls[0][0][2].memory_map

    def test_multiple_inputs(self, indexes, lambda_reads, tmpdir):
        gz = str(tmpdir.join('second.fastq.gz'))
        with open(lambda_reads[1], 'rb') as f, gzip.open(gz, 'wb') as g:
            g.write(f.read())
        out = tmpdir.join('out')
        run_map(lambda_reads[0], gz, indexes['bt2'], out)
        assert sorted(os.listdir(str(out))) == ['reads_1.bam', 'second.bam']
        assert n_reads(out.join('second.bam')) == N_READS

    def test_output_folder(self, indexes, lambda_reads, tmpdir):
        out = tmpdir.mkdir('out')
        run_map(lambda_reads[0], indexes['bt2'], out)
        assert n_reads(out.join('reads_1.bam')) == N_READS

    @pytest.mark.parametrize('index', ['bt2', 'bwa', 'mem2'])
    def test_tmp(self, indexes, lambda_reads, tmpdir, private_tmp, index):
        """also checks that the index copy is complete (all index files)"""
        out = tmpdir.join('out.bam')
        run_map(lambda_reads[0], indexes[index], out, '-tmp')
        assert n_reads(out) == N_READS
        assert private_tmp.listdir() == []

    def test_split_fastq(self, indexes, lambda_reads, tmpdir, monkeypatch, private_tmp):
        commands = []

        def fake_call(command, *args, **kwargs):
            # run the chunk mapping in-process
            commands.append(command)
            fanc_commands.map(command)
            return 0
        monkeypatch.setattr(subprocess, 'call', fake_call)
        out = tmpdir.join('out.bam')
        run_map(lambda_reads[0], indexes['bt2'], out, '--split-fastq', '-tmp', '-s', 7, '-r', 'HindIII',
                '--trim-front', '--memory-map', '--no-iterative', '--fanc-parallel')
        assert sorted(read_names(out)) == sorted('r{}'.format(i) for i in range(N_READS))
        command = commands[0]
        for option in ('-tmp', '--trim-front', '--memory-map', '--no-iterative', '--fanc-parallel'):
            assert option in command
        assert command[command.index('-s') + 1] == '7'
        assert command[command.index('--restriction-enzyme') + 1] == 'HindIII'
        assert [f for f in os.listdir(str(tmpdir)) if f.startswith('tmp')] == []
        assert private_tmp.listdir() == []

    def test_split_fastq_failure(self, indexes, lambda_reads, tmpdir, monkeypatch):
        monkeypatch.setattr(subprocess, 'call', lambda *args, **kwargs: 1)
        with pytest.raises(RuntimeError, match="non-zero exit status"):
            run_map(lambda_reads[0], indexes['bt2'], tmpdir.join('out.bam'), '--split-fastq')
        assert tmpdir.listdir() == []

    def test_no_index(self, lambda_reads, tmpdir):
        with pytest.raises(RuntimeError, match="Cannot detect mapper type"):
            run_map(lambda_reads[0], tmpdir.join('nothing'), tmpdir.join('out.bam'))

    # CMD-14
    def test_mapper_type_without_index(self, indexes, lambda_reads, tmpdir):
        with pytest.raises(SystemExit):
            run_map(lambda_reads[0], indexes['bt2'], tmpdir.join('o.bam'), '--mapper-type', 'bwa')

    def test_enzyme_cut_pattern(self, indexes, lambda_reads, tmpdir, monkeypatch):
        spy = Spy(monkeypatch, fanc.map, 'iterative_mapping', call_original=False)
        run_map(lambda_reads[0], indexes['bt2'], tmpdir.join('o.bam'), '-r', 'A^AGCT_T,DpnII')
        assert spy.calls[0][1]['restriction_enzyme'] == ['A^AGCT_T', 'DpnII']

    def test_tmp_failure_keeps_existing_output(self, indexes, lambda_reads, tmpdir, monkeypatch,
                                               private_tmp):
        def fail(*args, **kwargs):
            raise RuntimeError("mapping failed")
        monkeypatch.setattr(fanc.map, 'iterative_mapping', fail)
        out = tmpdir.join('out.bam')
        out.write('previous')
        with pytest.raises(RuntimeError, match="mapping failed"):
            run_map(lambda_reads[0], indexes['bt2'], out, '-tmp')
        assert out.read() == 'previous'
        assert private_tmp.listdir() == []

    def test_split_fastq_bwa_options(self, indexes, lambda_reads, tmpdir, monkeypatch):
        commands = []
        monkeypatch.setattr(subprocess, 'call', lambda command, *a, **k: commands.append(command) or 1)
        with pytest.raises(RuntimeError):
            run_map(lambda_reads[0], indexes['mem2'], tmpdir.join('out.bam'), '--split-fastq',
                    '--fanc-parallel', '-t', 3, '-a', '-tmp')
        command = commands[0]
        assert command[command.index('-t') + 1] == '3' and '--fanc-parallel' in command
        assert '-a' in command and '-k' not in command and '-tmp' in command
        assert command[command.index('--mapper-type') + 1] == 'bwa-mem2'
        assert command[3] == indexes['mem2']  # the original index, not a temporary copy
        assert command[command.index('-q') + 1] == '3'

    # CMD-14 (fixed): --split-fastq maps the chunks with one thread
    def test_split_fastq_threads(self, indexes, lambda_reads, tmpdir, monkeypatch):
        commands = []
        monkeypatch.setattr(subprocess, 'call', lambda command, *a, **k: commands.append(command) or 1)
        with pytest.raises(RuntimeError):
            run_map(lambda_reads[0], indexes['bt2'], tmpdir.join('out.bam'), '--split-fastq',
                    '-t', 4, '-k', 3, '--mapper-type', 'bowtie2')
        command = commands[0]
        assert command[command.index('-t') + 1] == '4'
        assert '--fanc-parallel' not in command
        assert command[command.index('-k') + 1] == '3'
        assert command[command.index('--mapper-type') + 1] == 'bowtie2'

    # CMD-15 (fixed): -tmp: a failed mapping leaves an empty output file at the destination
    def test_tmp_failure_leaves_no_output(self, indexes, lambda_reads, tmpdir, monkeypatch):
        def fail(*args, **kwargs):
            raise RuntimeError("mapping failed")
        monkeypatch.setattr(fanc.map, 'iterative_mapping', fail)
        out = tmpdir.join('out.bam')
        with pytest.raises(RuntimeError, match="mapping failed"):
            run_map(lambda_reads[0], indexes['bt2'], out, '-tmp')
        assert not out.exists()

    # CMD-16 (fixed): Bowtie2 large indexes (.bt2l) are not detected
    def test_large_index(self, indexes, lambda_reads, tmpdir, private_tmp):
        out = tmpdir.join('out.bam')
        run_map(lambda_reads[0], indexes['large'], out, '-tmp')
        assert n_reads(out) == N_READS

    # CMD-17 (fixed): an unknown --mapper-type raises AttributeError
    def test_unknown_mapper_type(self, indexes, lambda_reads, tmpdir):
        with pytest.raises(SystemExit):
            run_map(lambda_reads[0], indexes['bt2'], tmpdir.join('o.bam'), '--mapper-type', 'Bowtie2')

    # CMD-17 (fixed): -k/-a are silently ignored for BWA
    def test_bwa_alignment_options(self, indexes, lambda_reads, tmpdir, monkeypatch):
        spy = Spy(monkeypatch, fanc.map, 'iterative_mapping', call_original=False)
        run_map(lambda_reads[0], indexes['bwa'], tmpdir.join('o.bam'), '-a')
        assert spy.calls[0][0][2].args == ['-a']
        with pytest.raises(SystemExit):  # bwa mem -k is the seed length
            run_map(lambda_reads[0], indexes['bwa'], tmpdir.join('o.bam'), '-k', 3)

    # CMD-18 (fixed): with several inputs, the mapper is closed after the first one
    def test_mapper_closed_once(self, indexes, lambda_reads, tmpdir, monkeypatch):
        spy = Spy(monkeypatch, fanc.map.BwaMapper, 'close', call_original=False)
        Spy(monkeypatch, fanc.map, 'iterative_mapping', call_original=False)
        run_map(lambda_reads[0], lambda_reads[1], indexes['bwa'], tmpdir.join('out'), '--memory-map')
        assert len(spy.calls) == 1

    # CMD-19 (fixed): an unknown restriction enzyme fails in a mapping worker
    def test_unknown_enzyme(self, indexes, lambda_reads, tmpdir):
        with pytest.raises(SystemExit):
            run_map(lambda_reads[0], indexes['bt2'], tmpdir.join('o.bam'), '-r', 'NoSuchEnzyme')


# ---------------------------------------------------------------------------
# fanc fragments
# ---------------------------------------------------------------------------

def read_bed(path):
    with open(str(path)) as f:
        return [(fields[0], int(fields[1]), int(fields[2]))
                for fields in (line.split('\t') for line in f)]


@pytest.fixture
def two_chromosome_fasta(tmpdir):
    rng = random.Random(2)
    path = tmpdir.join('genome.fa')
    with open(str(path), 'w') as f:
        for name, length in (('chrA', 3000), ('chrB', 2000)):
            f.write('>{}\n{}\n'.format(name, ''.join(rng.choice('ACGT') for _ in range(length))))
    return str(path)


class TestFragments:
    def test_enzyme(self, tmpdir):
        out = tmpdir.join('f.bed')
        fragments(['fanc', 'fragments', FASTA, 'HindIII', str(out)])
        regions = fanc.regions.genome_regions(FASTA, restriction_enzyme='HindIII')
        assert read_bed(out) == [(r.chromosome, r.start - 1, r.end) for r in regions.regions]
        regions.close()
        assert len(read_bed(out)) == 7

    def test_enzymes(self, tmpdir):
        out = tmpdir.join('f.bed')
        fragments(['fanc', 'fragments', FASTA, 'HindIII,DpnII', str(out)])
        regions = fanc.regions.genome_regions(FASTA, restriction_enzyme=['HindIII', 'DpnII'])
        assert read_bed(out) == [(r.chromosome, r.start - 1, r.end) for r in regions.regions]
        regions.close()

    def test_bin_size(self, tmpdir):
        out = tmpdir.join('f.bed')
        fragments(['fanc', 'fragments', FASTA, '10kb', str(out)])
        bed = read_bed(out)
        assert bed[0] == (LAMBDA, 0, 10000) and bed[1] == (LAMBDA, 10000, 20000)
        assert bed[-1][2] == 48502

    def test_chromosomes(self, tmpdir, two_chromosome_fasta):
        out = tmpdir.join('f.bed')
        fragments(['fanc', 'fragments', two_chromosome_fasta, '1000', str(out), '-c', 'chrB,chrA'])
        assert [r[0] for r in read_bed(out)] == ['chrB'] * 2 + ['chrA'] * 3

    # CMD-30 (fixed): a regions file (BED) as input crashes
    def test_regions_file(self, tmpdir):
        bed = tmpdir.join('in.bed')
        bed.write('chr1\t0\t100\nchr1\t100\t250\n')
        out = tmpdir.join('f.bed')
        fragments(['fanc', 'fragments', str(bed), 'HindIII', str(out)])
        assert read_bed(out) == [('chr1', 0, 100), ('chr1', 100, 250)]

    def test_errors(self, tmpdir):
        with pytest.raises(ValueError):
            fragments(['fanc', 'fragments', FASTA, 'NoSuchEnzyme', str(tmpdir.join('f.bed'))])

    # CMD-20 (fixed): the error for an unknown chromosome does not name it
    def test_unknown_chromosome(self, tmpdir):
        with pytest.raises(ValueError, match="chrX"):
            fragments(['fanc', 'fragments', FASTA, 'HindIII', str(tmpdir.join('f.bed')), '-c', 'chrX'])


# ---------------------------------------------------------------------------
# fanc sort_sam
# ---------------------------------------------------------------------------

def is_name_sorted(path):
    names = read_names(path)
    with pysam.AlignmentFile(str(path), check_sq=False) as f:
        return f.header.to_dict().get('HD', {}).get('SO') == 'queryname' and len(names) > 0


@pytest.fixture
def unsorted_bam(tmpdir):
    path = str(tmpdir.join('in.bam'))
    pysam.sort('-o', path, SAM1)  # coordinate sorted
    return path


class TestSortSam:
    def test_output(self, unsorted_bam, tmpdir):
        out = str(tmpdir.join('sorted.bam'))
        sort_sam(['fanc', 'sort_sam', unsorted_bam, out])
        assert is_name_sorted(out)
        assert sorted(read_names(out)) == sorted(read_names(unsorted_bam))

    def test_in_place(self, unsorted_bam):
        n = n_reads(unsorted_bam)
        sort_sam(['fanc', 'sort_sam', unsorted_bam])
        assert is_name_sorted(unsorted_bam) and n_reads(unsorted_bam) == n

    @pytest.mark.parametrize('with_output', [True, False])
    def test_tmp(self, unsorted_bam, tmpdir, private_tmp, with_output):
        out = str(tmpdir.join('sorted.bam')) if with_output else unsorted_bam
        sort_sam(['fanc', 'sort_sam', unsorted_bam] + ([out] if with_output else []) + ['-tmp', '-S'])
        assert is_name_sorted(out)
        assert private_tmp.listdir() == []

    def test_options_reach_library(self, unsorted_bam, tmpdir, monkeypatch):
        import fanc.tools.files
        spy = Spy(monkeypatch, fanc.tools.files, 'sort_natural_sam')
        out = str(tmpdir.join('sorted.bam'))
        sort_sam(['fanc', 'sort_sam', unsorted_bam, out, '-t', '2', '-S'])
        assert spy.calls[0] == ((unsorted_bam, out), dict(threads=2, sambamba=False))

    def test_tmp_failure(self, tmpdir, private_tmp):
        bad = tmpdir.join('bad.sam')
        bad.write('garbage\n')
        out = tmpdir.join('out.sam')
        with pytest.raises(Exception):
            sort_sam(['fanc', 'sort_sam', str(bad), str(out), '-tmp'])
        assert not out.exists()
        assert bad.read() == 'garbage\n'
        assert private_tmp.listdir() == []

    # CMD-21 (fixed): -tmp without output: a failure is hidden by a TypeError
    def test_tmp_in_place_failure(self, tmpdir, private_tmp):
        bad = tmpdir.join('bad.sam')
        bad.write('garbage\n')
        with pytest.raises(pysam.utils.SamtoolsError):  # the real error, not a TypeError
            sort_sam(['fanc', 'sort_sam', str(bad), '-tmp'])
        assert bad.read() == 'garbage\n'
        assert private_tmp.listdir() == []


# ---------------------------------------------------------------------------
# fanc auto: helpers and task generation (--run-with test)
# ---------------------------------------------------------------------------

def run_auto(capsys, *args, **kwargs):
    """Run 'fanc auto --run-with test'; return (tasks, dependencies) per task."""
    import re
    task_re = re.compile(r'^(\d+) \(threads: (\d+), depends on: ([\d, ]*)\): (.*)$')
    auto(['fanc', 'auto'] + [str(a) for a in args] + ['--run-with', 'test'], **kwargs)
    tasks = []
    for line in capsys.readouterr().out.splitlines():
        m = task_re.match(line)
        if m is not None:
            depends = [int(i) for i in m.group(3).split(', ') if i]
            tasks.append(dict(command=m.group(4).split(), threads=int(m.group(2)), depends=depends))
    return tasks


def subcommand(command):
    i = 1
    while command[i].startswith('-'):
        i += 2 if command[i] == '-l' else 1
    return command[i]


def by_subcommand(tasks, name):
    return [t for t in tasks if subcommand(t['command']) == name]


def option(command, name):
    return command[command.index(name) + 1]


class TestAutoHelpers:
    def test_file_type(self, tmpdir, lambda_reads):
        hicpro = tmpdir.join('pairs.txt')
        hicpro.write('r1\tchr1\t100\t+\tchr1\t30000\t-\n')
        fourdn = tmpdir.join('x.pairs.gz')
        with gzip.open(str(fourdn), 'wt') as f:
            f.write('## pairs format v1.0\n#columns: readID chr1 pos1 chr2 pos2 strand1 strand2\n')
        gz = str(tmpdir.join('r.fastq.gz'))
        with open(lambda_reads[0], 'rb') as f, gzip.open(gz, 'wb') as g:
            g.write(f.read())
        bam = str(tmpdir.join('x.bam'))
        pysam.sort('-o', bam, SAM1)
        assert file_type(str(hicpro)) == 'pairs_txt'
        assert file_type(str(fourdn)) == 'pairs_txt'
        assert file_type(lambda_reads[0]) == 'fastq'
        assert file_type(gz) == 'fastq'
        assert file_type(SAM1) == 'sam'
        assert file_type(bam) == 'sam'
        assert file_type(JUICER) == 'hic'
        other = tmpdir.join('x.txt')
        other.write('a b\n')
        assert file_type(str(other)) is None

    @needs_mappers
    def test_mapper_index(self, indexes, tmpdir):
        mapper, files = mapper_index(indexes['bt2'] + '.')
        assert mapper == 'bowtie2' and len(files) == 6 and files[0] == indexes['bt2'] + '.1.bt2'
        mapper, files = mapper_index(indexes['large'])
        assert mapper == 'bowtie2' and all(f.endswith('.bt2l') for f in files)
        assert mapper_index(indexes['bwa'])[0] == 'bwa'
        assert mapper_index(indexes['mem2'])[0] == 'bwa-mem2'
        assert mapper_index(indexes['bwa'], mapper_type='bowtie2') == (None, [])
        assert mapper_index(indexes['bt2'], mapper_type='bowtie2')[0] == 'bowtie2'
        assert mapper_index(str(tmpdir.join('none'))) == (None, [])

    def test_file_basename(self):
        assert file_basename('/a/b/sample_1.fastq.gz') == 'sample_1'
        assert file_basename('sample.fq.gzip') == 'sample'
        assert file_basename('x.bam') == 'x'

    def test_command_task(self):
        assert CommandTask('fanc map "a b"').command == ['fanc', 'map', 'a b']
        assert CommandTask(['a', 'b']).command == ['a', 'b']


@needs_mappers
class TestAutoTasks:
    def test_fastq_pipeline(self, capsys, tmpdir, indexes, lambda_reads):
        out = tmpdir.join('out')
        tasks = run_auto(capsys, lambda_reads[0], lambda_reads[1], out, '-g', FASTA, '-r', 'HindIII',
                         '-i', indexes['bt2'] + '.', '-b', '10kb', '1.5kb', '-t', 4, verbosity=1,
                         log_file='log.txt')
        names = [subcommand(t['command']) for t in tasks]
        assert names == ['map', 'map', 'sort_sam', 'sort_sam', 'pairs', 'pairs', 'pairs', 'pairs',
                         'hic', 'hic', 'hic']
        assert tasks[0]['command'][:4] == ['fanc', '-v', '-l', 'log.txt']
        m = tasks[0]['command']
        assert option(m, '-s') == '3' and option(m, '-t') == '4' and '--no-iterative' in m
        assert m[-3:] == [lambda_reads[0], indexes['bt2'], str(out) + '/sam/reads_1.bam']
        # in-place sort of mapped files, after all mapping
        assert tasks[2]['command'][-1] == str(out) + '/sam/reads_1.bam'
        assert tasks[2]['depends'] == [0, 1] and option(tasks[2]['command'], '-t') == '4'
        load = tasks[4]
        assert load['depends'] == [2, 3] and '-us' in load['command'] and '-S' in load['command']
        assert load['command'][-1] == str(out) + '/pairs/reads.pairs'
        filtering = tasks[5]
        assert option(filtering['command'], '-d') == '10000' and '-l' in filtering['command']
        assert option(filtering['command'], '-p') == '2'
        assert tasks[6]['depends'] == [5] and tasks[7]['depends'] == [5]
        binned = [t['command'] for t in tasks[9:]]
        assert binned[0][-1] == str(out) + '/hic/binned/reads_10kb.hic'
        assert binned[1][-1] == str(out) + '/hic/binned/reads_1.5kb.hic'
        assert option(binned[0], '--norm-method') == 'kr' and option(binned[0], '-r') == '0.1'
        assert not out.exists()  # test mode creates no folders

    def test_options(self, capsys, tmpdir, indexes, lambda_reads):
        tasks = run_auto(capsys, lambda_reads[0], lambda_reads[1], tmpdir.join('out'), '-g', FASTA,
                         '-r', 'HindIII', '-i', indexes['bwa'], '-b', '10kb', '-tmp', '--fanc-parallel',
                         '--split-fastq', '--memory-map', '--iterative', '--iterative-quality-cutoff', 10,
                         '-q', 0.9, '--split-ligation-junction', '--no-sambamba', '--restore-coverage',
                         '--norm-method', 'ice', '-s', 5, '-n', 'sample')
        mapping = by_subcommand(tasks, 'map')[0]['command']
        for flag in ('-tmp', '--fanc-parallel', '--split-fastq', '--memory-map'):
            assert flag in mapping
        assert '--no-iterative' not in mapping
        assert option(mapping, '-q') == '10' and option(mapping, '--restriction-enzyme') == 'HindIII'
        assert '--no-sambamba' in by_subcommand(tasks, 'sort_sam')[0]['command']
        load = by_subcommand(tasks, 'pairs')[0]['command']
        assert option(load, '-q') == '0.9' and '--bwa' in load and '-tmp' in load
        assert load[-1].endswith('/pairs/sample.pairs')
        binned = by_subcommand(tasks, 'hic')[-1]['command']
        assert '-c' in binned and option(binned, '--norm-method') == 'ice' and '-tmp' in binned

    @pytest.mark.parametrize('args,expected', [
        (['--le-inward-cutoff', 1000], ['-i', '1000', '-o', '0']),
        (['--le-outward-cutoff', 2000], ['-o', '2000', '-i', '0']),
        (['--le-inward-cutoff', 1000, '--le-outward-cutoff', 2000], ['-i', '1000', '-o', '2000']),
        (['--auto-le-cutoff'], ['--filter-ligation-auto']),
    ])
    def test_ligation_cutoffs(self, capsys, tmpdir, args, expected):
        tasks = run_auto(capsys, SAM1, SAM2, tmpdir.join('out'), '-g', FASTA, '-r', 'HindIII', *args)
        filtering = by_subcommand(tasks, 'pairs')[1]['command']
        joined = ' '.join(filtering)
        assert ' '.join(expected) in joined or all(e in filtering for e in expected)

    def test_sam_inputs(self, capsys, tmpdir):
        out = tmpdir.join('out')
        tasks = run_auto(capsys, SAM1, SAM2, out, '-g', FASTA, '-r', 'HindIII', '--no-filter-pairs',
                         '--no-hic', '--ice')
        assert [subcommand(t['command']) for t in tasks] == ['sort_sam', 'sort_sam', 'pairs']
        assert tasks[0]['command'][-2:] == [SAM1, str(out) + '/sam/lambda_reads1_sort.sam']
        assert tasks[2]['depends'] == [0, 1]
        assert tasks[2]['command'][-3:] == [str(out) + '/sam/lambda_reads1_sort.sam',
                                            str(out) + '/sam/lambda_reads2_sort.sam',
                                            str(out) + '/pairs/lambda_reads.pairs']

    def test_no_sam_sort(self, capsys, tmpdir):
        tasks = run_auto(capsys, SAM1, SAM2, tmpdir.join('out'), '-g', FASTA, '-r', 'HindIII',
                         '--no-sam-sort', '--no-hic')
        load = tasks[0]['command']
        assert subcommand(load) == 'pairs' and '-S' not in load and load[-3:-1] == [SAM1, SAM2]

    def test_pairs_and_hic_inputs(self, capsys, tmpdir):
        from fanc.test.test_commands_pairs_hic import run_pairs
        pairs = str(tmpdir.join('a.pairs'))
        run_pairs(SAM1, SAM2, pairs, '-g', FASTA, '-r', 'HindIII')
        hic = str(tmpdir.join('b.hic'))
        fanc_commands.hic(['fanc', 'hic', pairs, hic])
        renamed = str(tmpdir.join('c.fanc'))
        shutil.copy(hic, renamed)
        out = tmpdir.join('out')
        tasks = run_auto(capsys, pairs, hic, renamed, out, '-b', '10kb', '-n', 'x')
        # the input pairs file is copied, and the copy is filtered
        assert tasks[0]['command'] == ['cp', pairs, str(out) + '/pairs/a.pairs']
        names = [subcommand(t['command']) for t in tasks[1:]]
        assert names == ['pairs', 'pairs', 'pairs', 'hic', 'hic', 'hic']
        assert tasks[1]['depends'] == [0]
        assert all(t['command'][-1] == str(out) + '/pairs/a.pairs' for t in tasks[1:4])
        # FAN-C pairs without .pairs extension, no common basename, no verbosity flag
        renamed_pairs = str(tmpdir.join('zz.data'))
        shutil.copy(pairs, renamed_pairs)
        tasks2 = run_auto(capsys, renamed_pairs, hic, tmpdir.join('out2'), '-b', '10kb', verbosity=0)
        assert tasks2[0]['command'][-1] == str(tmpdir.join('out2')) + '/pairs/zz.pairs'
        assert tasks2[1]['command'][:2] == ['fanc', 'pairs']
        assert tasks2[-1]['command'][-1].endswith('/hic/binned/zz_10kb.hic')
        merge = tasks[5]['command']
        assert merge[-4:] == [str(out) + '/hic/a.hic', hic, renamed, str(out) + '/hic/x.hic']
        assert tasks[6]['command'][-2] == str(out) + '/hic/x.hic'

    def test_pairs_txt_inputs(self, capsys, tmpdir):
        txt = tmpdir.join('reads.txt')
        txt.write('r1\t{c}\t100\t+\t{c}\t30000\t-\n'.format(c=LAMBDA))
        out = tmpdir.join('out')
        tasks = run_auto(capsys, txt, SAM1, SAM2, out, '-g', FASTA, '-r', 'HindIII', '-n', 's',
                         '--no-hic', '-t', 4)
        loads = [t for t in by_subcommand(tasks, 'pairs') if '-g' in t['command']]
        assert loads[0]['command'][-1] == str(out) + '/pairs/s_0.pairs' and loads[0]['threads'] == 4
        assert loads[1]['command'][-1] == str(out) + '/pairs/s_1.pairs'

    def test_existing_outputs(self, capsys, tmpdir, indexes, lambda_reads):
        out = tmpdir.join('out')
        for path in ('sam/reads_1.bam', 'sam/lambda_reads1_sort.sam', 'pairs/lambda_reads.pairs',
                     'hic/lambda_reads.hic', 'hic/binned/lambda_reads_10kb.hic'):
            target = out.join(path)
            target.dirpath().ensure(dir=True)
            target.write('')
            args = [SAM1, SAM2] if not path.startswith('sam/reads') else list(lambda_reads)
            with pytest.raises(SystemExit):
                run_auto(capsys, *args, out, '-g', FASTA, '-r', 'HindIII', '-i', indexes['bt2'],
                         '-b', '10kb')
            run_auto(capsys, *args, out, '-g', FASTA, '-r', 'HindIII', '-i', indexes['bt2'],
                     '-b', '10kb', '-f')
            target.remove()

    def test_errors(self, capsys, tmpdir, indexes, lambda_reads):
        out = tmpdir.join('out')
        bed = tmpdir.join('f.bed')
        bed.write('{}\t0\t20000\n{}\t20000\t48502\n'.format(LAMBDA, LAMBDA))
        fq = list(lambda_reads)
        cases = [
            fq + [out, '-g', FASTA, '-r', 'HindIII'],  # no index
            fq + [out, '-g', FASTA, '-r', 'HindIII', '-i', tmpdir.join('none')],  # no index found
            fq + [out, '-r', 'HindIII', '-i', indexes['bt2']],  # no genome
            fq + [out, '-g', FASTA, '-i', indexes['bt2']],  # FASTA without enzyme
            fq + [out, '-g', FASTA, '-r', 'NoSuchEnzyme', '-i', indexes['bt2']],
            [SAM1, out, '-g', FASTA, '-r', 'HindIII'],  # no partner
            [tmpdir.join('x.txt'), out],  # unknown type
        ]
        tmpdir.join('x.txt').write('a b\n')
        for args in cases:
            with pytest.raises(SystemExit):
                run_auto(capsys, *args)
        with pytest.raises(SystemExit):
            auto(['fanc', 'auto', SAM1, SAM2, str(out), '-g', FASTA, '-r', 'HindIII', '--run-with', 'nothing'])
        # fragments file: no enzyme needed
        assert run_auto(capsys, SAM1, SAM2, out, '-g', bed, '--no-hic')

    def test_missing_cluster_tools(self, capsys, tmpdir, monkeypatch):
        monkeypatch.setitem(config, 'sge_qsub_path', str(tmpdir.join('no_qsub')))
        monkeypatch.setitem(config, 'slurm_sbatch_path', str(tmpdir.join('no_sbatch')))
        for runner in ('sge', 'slurm'):
            with pytest.raises(SystemExit):
                auto(['fanc', 'auto', SAM1, SAM2, str(tmpdir.join('out')), '-g', FASTA, '-r', 'HindIII',
                      '--run-with', runner])

    def test_bwa_flag(self, capsys, tmpdir, indexes, lambda_reads):
        # BWA-mem2 output gets BWA filters, too
        tasks = run_auto(capsys, *lambda_reads, tmpdir.join('out'), '-g', FASTA, '-r', 'HindIII',
                         '-i', indexes['mem2'], '-q', 0.9, '--no-hic')
        assert '--bwa' in by_subcommand(tasks, 'pairs')[0]['command']
        # SAM input: detected by 'fanc pairs' from the SAM header
        tasks = run_auto(capsys, *lambda_reads, SAM1, SAM2, tmpdir.join('out'), '-g', FASTA,
                         '-r', 'HindIII', '-i', indexes['bwa'], '--no-hic')
        loads = [t['command'] for t in by_subcommand(tasks, 'pairs') if '-g' in t['command']]
        assert ['--bwa' in load for load in loads] == [True, False]

    def test_score_fraction_with_bowtie2_sam(self, capsys, tmpdir):
        assert get_sam_mapper(SAM1) == 'bowtie2'
        with pytest.raises(SystemExit):
            run_auto(capsys, SAM1, SAM2, tmpdir.join('out'), '-g', FASTA, '-r', 'HindIII', '-q', 0.5)
        assert run_auto(capsys, SAM1, SAM2, tmpdir.join('out'), '-g', FASTA, '-r', 'HindIII', '-q', 30)

    def test_cooler_input(self, capsys, tmpdir):
        with pytest.raises(SystemExit):
            run_auto(capsys, COOLER, tmpdir.join('out'), '-b', '10kb')
        assert 'Cooler' in capsys.readouterr().err

    def test_job_prefix(self, capsys, tmpdir):
        with pytest.raises(SystemExit):
            run_auto(capsys, SAM1, SAM2, tmpdir.join('out'), '-g', FASTA, '-r', 'HindIII',
                     '--job-prefix', 'a;b')
        with pytest.raises(ValueError):
            SgeTaskRunner(task_prefix='a b')
        with pytest.raises(ValueError):
            SlurmTaskRunner(task_prefix='$x')

    def test_pairs_input_copy(self, capsys, tmpdir):
        from fanc.test.test_commands_pairs_hic import run_pairs
        pairs = str(tmpdir.join('a.pairs'))
        run_pairs(SAM1, SAM2, pairs, '-g', FASTA, '-r', 'HindIII')
        out = tmpdir.join('out')
        # not filtered: no copy
        tasks = run_auto(capsys, pairs, out, '-b', '10kb', '--no-filter-pairs')
        assert subcommand(tasks[0]['command']) == 'hic' and tasks[0]['command'][-2] == pairs
        # name clash with the pairs file from the SAM input
        with pytest.raises(SystemExit):
            run_auto(capsys, pairs, SAM1, SAM2, out, '-g', FASTA, '-r', 'HindIII', '-n', 'a')
        # existing copy
        out.join('pairs').ensure(dir=True)
        out.join('pairs', 'a.pairs').write('')
        with pytest.raises(SystemExit):
            run_auto(capsys, pairs, out, '-b', '10kb')
        assert run_auto(capsys, pairs, out, '-b', '10kb', '-f')[0]['command'][0] == 'cp'
        # the input is already in the output folder: filtered in place
        shutil.copy(pairs, str(out.join('pairs', 'a.pairs')))
        tasks = run_auto(capsys, str(out.join('pairs', 'a.pairs')), out, '-b', '10kb', '-f')
        assert subcommand(tasks[0]['command']) == 'pairs'

    # CMD-25 (fixed): a missing input file raises FileNotFoundError
    def test_missing_input(self, capsys, tmpdir):
        with pytest.raises(SystemExit):
            run_auto(capsys, tmpdir.join('missing.fq'), tmpdir.join('out'))

    # CMD-25 (fixed): an empty file is detected as HiC-Pro pairs
    def test_empty_input(self, capsys, tmpdir):
        empty = tmpdir.join('empty.txt').ensure()
        assert file_type(str(empty)) is None

    # CMD-26 (fixed): text pairs input without -g raises TypeError
    def test_pairs_txt_without_genome(self, capsys, tmpdir):
        txt = tmpdir.join('reads.txt')
        txt.write('r1\t{c}\t100\t+\t{c}\t30000\t-\n'.format(c=LAMBDA))
        with pytest.raises(SystemExit):
            run_auto(capsys, txt, tmpdir.join('out'), '-r', 'HindIII')

    # CMD-26 (fixed): --split-ligation-junction without -r raises TypeError
    def test_split_ligation_without_enzyme(self, capsys, tmpdir, indexes, lambda_reads):
        bed = tmpdir.join('f.bed')
        bed.write('{}\t0\t48502\n'.format(LAMBDA))
        with pytest.raises(SystemExit):
            run_auto(capsys, *lambda_reads, tmpdir.join('out'), '-g', bed, '-i', indexes['bt2'],
                     '--split-ligation-junction')

    # CMD-26 (fixed): an alignment score fraction with a Bowtie2 index fails only in the pairs step
    def test_score_fraction_with_bowtie2(self, capsys, tmpdir, indexes, lambda_reads):
        with pytest.raises(SystemExit):
            run_auto(capsys, *lambda_reads, tmpdir.join('out'), '-g', FASTA, '-r', 'HindIII',
                     '-i', indexes['bt2'], '-q', 0.5)

    # CMD-27 (fixed): Juicer .hic input is accepted, the binning step fails
    def test_juicer_input(self, capsys, tmpdir):
        with pytest.raises(SystemExit):
            run_auto(capsys, JUICER, tmpdir.join('out'), '-b', '10kb')

    # CMD-28 (fixed): the default basename is the common prefix of the first two files only
    def test_basename_all_files(self, capsys, tmpdir, lambda_reads):
        files = []
        for name in ('rep1_R1.fq', 'rep1_R2.fq', 'rep2_R1.fq', 'rep2_R2.fq'):
            shutil.copy(lambda_reads[0], str(tmpdir.join(name)))
            files.append(tmpdir.join(name))
        index = tmpdir.join('idx')
        for suffix in ('.1.bt2', '.2.bt2', '.3.bt2', '.4.bt2', '.rev.1.bt2', '.rev.2.bt2'):
            tmpdir.join('idx' + suffix).write('')
        tasks = run_auto(capsys, *files, tmpdir.join('out'), '-g', FASTA, '-r', 'HindIII', '-i', index,
                         '-b', '10kb')
        assert by_subcommand(tasks, 'hic')[-1]['command'][-1].endswith('/hic/binned/rep_10kb.hic')


# ---------------------------------------------------------------------------
# fanc auto: task runners
# ---------------------------------------------------------------------------

class TestParallelTaskRunner:
    def test_dependencies(self, tmpdir):
        log = tmpdir.join('log')
        runner = ParallelTaskRunner(threads=2)
        first = CommandTask(['sh', '-c', 'sleep 0.3; echo first >> {}'.format(log)])
        second = CommandTask(['sh', '-c', 'echo second >> {}'.format(log)])
        third = CommandTask(['sh', '-c', 'echo third >> {}'.format(log)])
        runner.add_task(first, threads=2)
        runner.add_task(second, wait_for=first)
        runner.add_task(third, wait_for=[first, second])
        runner.run()
        assert log.read().split() == ['first', 'second', 'third']

    def test_errors(self):
        runner = ParallelTaskRunner(threads=1)
        runner.add_task(CommandTask(['true']), threads=2)
        with pytest.raises(RuntimeError, match="more threads"):
            runner.run()
        runner = ParallelTaskRunner(threads=1)
        runner.add_task(CommandTask(['false']))
        with pytest.raises(RuntimeError, match="non-zero exit status"):
            runner.run()
        with pytest.raises(NotImplementedError):
            auto_module.TaskRunner().run()

    # CMD-22 (fixed): running commands are not stopped when another task fails
    def test_failure_stops_running_tasks(self, tmpdir):
        # In a separate process without coverage: coverage's SIGTERM handler
        # raises inside subprocess.call, which then kills the command itself.
        script = """
import os, sys, time
from fanc.commands.auto import ParallelTaskRunner, CommandTask
started, marker = sys.argv[1:3]
runner = ParallelTaskRunner(threads=2)
runner.add_task(CommandTask(['sh', '-c', 'touch {}; sleep 2; touch {}'.format(started, marker)]))
runner.add_task(CommandTask(['sh', '-c', 'while [ ! -e {} ]; do sleep 0.05; done; exit 1'.format(started)]))
try:
    runner.run()
except RuntimeError:
    pass
time.sleep(2.5)
print(os.path.exists(marker))
"""
        env = {k: v for k, v in os.environ.items() if not k.startswith('COVERAGE')}
        result = subprocess.run([sys.executable, '-c', script, str(tmpdir.join('started')),
                                 str(tmpdir.join('marker'))], env=env, cwd=REPO_DIR,
                                capture_output=True, text=True, check=True)
        assert result.stdout.strip() == 'False'


    def test_stop_processes(self):
        started = time.time()
        interruptible = subprocess.Popen(['sh', '-c', 'sleep 30'], start_new_session=True)
        # ignores SIGINT: stopped with SIGTERM after the timeout
        stubborn = subprocess.Popen(['sh', '-c', 'trap "" INT; sleep 30'], start_new_session=True)
        finished = subprocess.Popen(['true'], start_new_session=True)
        finished.wait()
        auto_module._stop_processes([interruptible, stubborn, finished], timeout=0.5)
        assert interruptible.returncode == -2 or interruptible.returncode == 130
        assert stubborn.returncode in (-15, 143)
        assert time.time() - started < 10

    def test_sigterm_stops_running_tasks(self, tmpdir):
        script = """
import sys
from fanc.commands.auto import ParallelTaskRunner, CommandTask
started, marker = sys.argv[1:3]
runner = ParallelTaskRunner(threads=1)
runner.add_task(CommandTask(['sh', '-c', 'touch {}; sleep 2; touch {}'.format(started, marker)]))
runner.run()
"""
        started, marker = tmpdir.join('started'), tmpdir.join('marker')
        env = {k: v for k, v in os.environ.items() if not k.startswith('COVERAGE')}
        process = subprocess.Popen([sys.executable, '-c', script, str(started), str(marker)],
                                   env=env, cwd=REPO_DIR, stderr=subprocess.DEVNULL)
        deadline = time.time() + 60
        while not started.exists() and time.time() < deadline:
            time.sleep(0.05)
        process.terminate()
        assert process.wait(timeout=30) != 0
        time.sleep(2.5)
        assert not marker.exists()


@pytest.fixture
def fake_cluster(monkeypatch):
    """Record cluster submissions: (command, job script) pairs."""
    submissions = []

    def record(command, *args, **kwargs):
        with open(command[-1]) as f:
            submissions.append((command, f.read()))
        return 0

    def record_sbatch(command, *args, **kwargs):
        record(command)
        return 'Submitted batch job {}\n'.format(100 + len(submissions)).encode()

    monkeypatch.setattr(auto_module.subprocess, 'call', record)
    monkeypatch.setattr(auto_module.subprocess, 'check_output', record_sbatch)
    return submissions


class TestClusterRunners:
    def _tasks(self, runner):
        first, second = CommandTask(['fanc', 'map', 'a']), CommandTask(['fanc', 'pairs', 'b'])
        runner.add_task(first, threads=4)
        runner.add_task(second, wait_for=[first], threads=1)

    def test_sge(self, tmpdir, fake_cluster, monkeypatch):
        startup, cleanup = tmpdir.join('startup.sh'), tmpdir.join('cleanup.sh')
        startup.write('source activate fanc')
        cleanup.write('rm -rf scratch')
        runner = SgeTaskRunner(task_prefix='job_', log_dir=str(tmpdir),
                               startup_commands_file=str(startup), cleanup_commands_file=str(cleanup))
        self._tasks(runner)
        runner.run()
        (c1, s1), (c2, s2) = fake_cluster
        assert c1[:7] == [config.sge_qsub_path, '-N', 'job_0', '-cwd', '-pe',
                          config.sge_parallel_environment, '4']
        assert '-hold_jid' not in c1 and option(c2, '-hold_jid') == 'job_0'
        assert option(c1, '-o') == os.path.join(str(tmpdir), 'job_0_o')
        assert 'source activate fanc' in s1 and 'rm -rf scratch' in s1 and 'fanc map a' in s1
        assert '{} "job_*"'.format(config.sge_qdel_path) in s1
        assert 'PYTHONUNBUFFERED' in s1 and 'trap notify_handler SIGUSR1' in s1

    def test_sge_defaults(self, fake_cluster, monkeypatch):
        monkeypatch.setitem(config, 'sge_log_dir', None)
        monkeypatch.setitem(config, 'sge_default_queue', None)
        monkeypatch.setitem(config, 'sge_shell', None)
        runner = SgeTaskRunner(trap_sigusr=False, buffer_python_output=True)
        self._tasks(runner)
        runner.run()
        command, script = fake_cluster[0]
        assert command[2].startswith('fanc_') and option(command, '-o') == '/dev/null'
        assert '-q' not in command and option(command, '-S') == '/bin/bash'
        assert 'trap' not in script and 'PYTHONUNBUFFERED' not in script

    def test_slurm(self, tmpdir, fake_cluster, capsys):
        startup = tmpdir.join('startup.sh')
        startup.write('module load fanc')
        cleanup = tmpdir.join('cleanup.sh')
        cleanup.write('echo done')
        runner = SlurmTaskRunner(task_prefix='job_', log_dir=str(tmpdir), startup_commands_file=str(startup),
                                 cleanup_commands_file=str(cleanup))
        self._tasks(runner)
        runner.run()
        (c1, s1), (c2, s2) = fake_cluster
        assert c1[0] == config.slurm_sbatch_path
        assert '#SBATCH --cpus-per-task=4' in s1 and '#SBATCH --dependency' not in s1
        assert '#SBATCH --dependency=afterok:101' in s2
        assert '#SBATCH --output={}'.format(os.path.join(str(tmpdir), 'job_0_o')) in s1
        assert 'module load fanc' in s1 and 'echo done' in s1 and 'fanc map a' in s1

    def test_slurm_defaults(self, fake_cluster, monkeypatch):
        monkeypatch.setitem(config, 'slurm_log_dir', None)
        runner = SlurmTaskRunner(trap_sigusr=False, buffer_python_output=True)
        self._tasks(runner)
        runner.run()
        script = fake_cluster[0][1]
        assert '#SBATCH --output=/dev/null' in script and 'trap' not in script

    def test_slurm_unsubmitted_dependency(self, fake_cluster):
        runner = SlurmTaskRunner(task_prefix='job_')
        task = CommandTask(['true'])
        runner.add_task(task)
        queued = runner._tasks[0]
        queued.wait_for = [CommandTask(['false'])]
        with pytest.raises(RuntimeError, match="not been submitted"):
            runner._submit_batch_command(queued)

    def test_auto_sge(self, capsys, tmpdir, fake_cluster, monkeypatch):
        import fanc.tools.general
        monkeypatch.setattr(fanc.tools.general, 'which', lambda path: '/usr/bin/' + path)
        out = tmpdir.join('out')
        auto(['fanc', 'auto', SAM1, SAM2, str(out), '-g', FASTA, '-r', 'HindIII', '-b', '10kb',
              '--run-with', 'sge', '--job-prefix', 'p_'])
        assert out.join('sge_logs').isdir()
        assert [c[2] for c, _ in fake_cluster] == ['p_{}'.format(i) for i in range(len(fake_cluster))]

    def test_auto_slurm(self, capsys, tmpdir, fake_cluster, monkeypatch):
        import fanc.tools.general
        monkeypatch.setattr(fanc.tools.general, 'which', lambda path: '/usr/bin/' + path)
        out = tmpdir.join('out')
        auto(['fanc', 'auto', SAM1, SAM2, str(out), '-g', FASTA, '-r', 'HindIII', '-b', '10kb',
              '--run-with', 'slurm'])
        assert out.join('slurm_logs').isdir() and len(fake_cluster) == 8

    # CMD-23 (fixed): a failed Slurm job does not cancel the remaining jobs
    def test_slurm_failure_cancels(self, fake_cluster):
        runner = SlurmTaskRunner(task_prefix='job_')
        self._tasks(runner)
        runner.run()
        script = fake_cluster[0][1]
        assert '{} -n "job_"'.format(config.slurm_scancel_path) in script

    # CMD-23 (fixed): the Slurm runner prints every job script
    def test_slurm_quiet(self, fake_cluster, capsys):
        runner = SlurmTaskRunner(task_prefix='job_')
        self._tasks(runner)
        runner.run()
        assert '#SBATCH' not in capsys.readouterr().out

    @pytest.mark.parametrize('runner_class,cancel_key', [(SgeTaskRunner, 'sge_qdel_path'),
                                                          (SlurmTaskRunner, 'slurm_scancel_path')])
    @pytest.mark.parametrize('command,status', [('false', 1), ('true', 0)])
    def test_job_script(self, fake_cluster, tmpdir, monkeypatch, runner_class, cancel_key,
                        command, status):
        """Run the job script: failure log, then cleanup, then cancel; exit status kept."""
        events = tmpdir.join('events')
        cancel = tmpdir.join('cancel')
        cancel.write('#!/bin/sh\necho "cancel $*" >> {}\n'.format(events))
        cancel.chmod(0o755)
        monkeypatch.setitem(config, cancel_key, str(cancel))
        cleanup = tmpdir.join('cleanup.sh')
        cleanup.write('echo "cleanup $res" >> {}'.format(events))
        logs = tmpdir.mkdir('my logs')
        runner = runner_class(task_prefix='job_', log_dir=str(logs), cleanup_commands_file=str(cleanup),
                              trap_sigusr=False)
        runner.add_task(CommandTask(['true']))
        runner.add_task(CommandTask([command]))
        runner.run()
        job_script = tmpdir.join('job.sh')
        job_script.write(fake_cluster[1][1])
        assert subprocess.run(['bash', str(job_script)], cwd=str(tmpdir)).returncode == status
        if status:
            assert events.read().splitlines() == ['cleanup failed', 'cancel -n job_' if
                                                  runner_class is SlurmTaskRunner else 'cancel job_*']
            assert logs.join('job_FAILED').read() == 'Failed job ID: job_1\n'
        else:
            assert events.read().splitlines() == ['cleanup succeeded']
            assert not logs.join('job_FAILED').exists()

    @pytest.mark.parametrize('runner_class', [SgeTaskRunner, SlurmTaskRunner])
    # CMD-24 (fixed): job scripts do not quote file names
    def test_quoting(self, fake_cluster, tmpdir, runner_class):
        marker = tmpdir.join('a b;touch c')
        runner = runner_class(task_prefix='job_')
        runner.add_task(CommandTask(['touch', str(marker)]))
        runner.run()
        script = fake_cluster[0][1]
        line = [l for l in script.splitlines() if l.startswith('touch')][0]
        subprocess.run(line, shell=True, cwd=str(tmpdir), check=True)  # call is faked
        assert marker.exists() and not tmpdir.join('c').exists()


# ---------------------------------------------------------------------------
# fanc auto: complete local run
# ---------------------------------------------------------------------------

@needs_mappers
def test_auto_local_run(tmpdir, indexes, lambda_reads, fanc_on_path):
    out = tmpdir.join('out')
    fanc_commands.auto(['fanc', 'auto', lambda_reads[0], lambda_reads[1], str(out), '-g', FASTA,
                        '-r', 'HindIII', '-i', indexes['bt2'], '-b', '10kb', '-t', '2', '-n', 'lam',
                        '--norm-method', 'vc', '--split-ligation-junction'])
    assert n_reads(out.join('sam', 'reads_1.bam')) == N_READS
    with fanc.load(str(out.join('pairs', 'lam.pairs'))) as pairs:
        assert 0 < len(pairs) <= N_READS
        assert {'self-ligations', 'restriction site distance'} <= set(pairs.filter_statistics())
    with fanc.load(str(out.join('hic', 'binned', 'lam_10kb.hic'))) as hic:
        assert hic.bin_size == 10000
        assert np.asarray(hic.matrix(norm=False)).sum() > 0
        assert not np.all(hic.bias_vector() == 1)
    for plot in ('lam.pairs.stats.pdf', 'lam.pairs.ligation_error.pdf', 'lam.pairs.re_dist.pdf',
                 'lam_10kb.stats.pdf'):
        assert out.join('plots', 'stats', plot).size() > 0
