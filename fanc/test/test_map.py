"""
Tests for fanc/map.py (iterative mapping).

Most tests use FakeMapper, which "maps" reads by length without an external
program, so that the iterative mapping machinery can be tested deterministically.
Tests with real mappers (bowtie2, bwa) use a small random genome and are skipped
if the programs are not installed.
"""
import collections
import gzip
import os
import queue
import random
import shutil
import subprocess
import threading
import time

import pysam
import pytest

import fanc.map as fmap
from fanc.map import (Mapper, Bowtie2Mapper, BwaMapper, SimpleBowtie2Mapper, SimpleBwaMapper,
                      iterative_mapping, read_name, _trim_read, _fastq_to_queue,
                      _resubmissions_to_queue, Monitor)
from fanc.tools.general import ligation_site_pattern


SAM_HEADER = '@HD\tVN:1.0\n@SQ\tSN:chr1\tLN:100000\n'


class FakeMapper(Mapper):
    """
    Maps a read with MAPQ 60 once it is at most map_length long. Reads whose name
    starts with 'never' never map, reads starting with 'low' map with MAPQ 1,
    reads starting with 'fail' make _map raise.
    Unmapped reads are left out of the SAM output (like bowtie2 --no-unal), or
    reported with flag 4 and MAPQ 0 (like bwa) if report_unmapped is True.
    """
    def __init__(self, map_length=30, report_unmapped=False, min_quality=30, **kwargs):
        Mapper.__init__(self, **kwargs)
        self.map_length = map_length
        self.report_unmapped = report_unmapped
        self.min_quality = min_quality

    def _map(self, input_file, output_file, *args, **kwargs):
        with open(input_file) as f:
            lines = [line.rstrip('\n') for line in f]
        with open(output_file, 'w') as o:
            o.write(SAM_HEADER)
            for i in range(0, len(lines) - 3, 4):
                name = lines[i][1:].split()[0]
                if name.startswith('fail'):
                    raise RuntimeError("mapping failed")
                sequence = lines[i + 1]
                if not name.startswith('never') and len(sequence) <= self.map_length:
                    mapq = '1' if name.startswith('low') else '60'
                    o.write('\t'.join([name, '0', 'chr1', '100', mapq, '{}M'.format(len(sequence)),
                                       '*', '0', '0', sequence, lines[i + 3]]) + '\n')
                elif self.report_unmapped:
                    o.write('\t'.join([name, '4', '*', '0', '0', '*', '*', '0', '0',
                                       sequence, lines[i + 3]]) + '\n')
        return 0

    def _resubmit(self, sam_fields):
        return int(sam_fields[4]) < self.min_quality


class FailingMapper(FakeMapper):
    def _map(self, input_file, output_file, *args, **kwargs):
        return 1, "something went wrong"


def random_sequence(n, rng=random.Random(0)):
    return ''.join(rng.choice('ACGT') for _ in range(n))


def write_fastq(path, reads, compress=False):
    open_ = gzip.open if compress else open
    with open_(str(path), 'wt') as f:
        for name, sequence in reads:
            f.write('@{}\n{}\n+\n{}\n'.format(name, sequence, 'I' * len(sequence)))
    return str(path)


def read_fastq(path):
    with open(path) as f:
        lines = [line.rstrip('\n') for line in f]
    return [(lines[i][1:], lines[i + 1]) for i in range(0, len(lines) - 3, 4)]


def mapped_reads(path):
    """{read name: number of mapped alignments}"""
    with pysam.AlignmentFile(path, check_sq=False) as sam:
        return collections.Counter(r.query_name for r in sam if not r.is_unmapped)


def write_sam(path, records):
    with open(str(path), 'w') as f:
        f.write(SAM_HEADER)
        for name, flag, mapq in records:
            f.write('\t'.join([name, str(flag), 'chr1' if not flag & 4 else '*', '100', str(mapq),
                               '4M', '*', '0', '0', 'ACGT', 'IIII']) + '\n')
    return str(path)


class FakeMonitor(object):
    """
    Monitor for testing the submission threads without worker processes. A batch
    submitted to the input queue is answered with no resubmissions, as by a worker.
    """
    def __init__(self, value=0, idle=True, submitting=False, resubmission_queue=None):
        self._value = value
        self.idle = idle
        self.submitting = submitting
        self.resubmitting = False
        self.resubmission_queue = resubmission_queue

    def value(self):
        return self._value

    def increment(self):
        self._value += 1
        if self.resubmission_queue is not None:
            self.resubmission_queue.put(None)

    def is_submitting(self):
        return self.submitting

    def set_submitting(self, value):
        self.submitting = value

    def set_resubmitting(self, value):
        self.resubmitting = value

    def workers_idle(self):
        return self.idle


def run_resubmitter(tmpdir, files, idle=True, batch_size=1000, **kwargs):
    """Run _resubmissions_to_queue on resubmission files, return submitted reads."""
    resubmission_queue, input_queue = queue.Queue(), queue.Queue()
    for f in files:
        resubmission_queue.put(f)
    monitor = FakeMonitor(len(files), idle=idle, resubmission_queue=resubmission_queue)
    thread = threading.Thread(target=_resubmissions_to_queue,
                              args=(resubmission_queue, str(tmpdir), batch_size, input_queue, monitor),
                              kwargs=kwargs, daemon=True)
    thread.start()
    thread.join(30)
    assert not thread.is_alive(), "resubmitter did not finish"
    submitted = []
    while not input_queue.empty():
        submitted.append(read_fastq(input_queue.get()))
    return submitted


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------

class TestHelpers:
    def test_read_name(self):
        assert read_name('@r1 1:N:0:ACGT') == ('r1', '1:N:0:ACGT')
        assert read_name('@r2') == ('r2', None)
        assert read_name('@r3\tinfo') == ('r3', 'info')
        with pytest.raises(ValueError, match='FASTQ'):
            read_name('ACGT')

    def test_trim_read(self):
        record = ('@r', 'ACGTACGTAC', '+', 'ABCDEFGHIJ')
        assert _trim_read(record, step_size=3, min_size=5) == ('@r', 'ACGTACG', '+', 'ABCDEFG')
        assert _trim_read(record, step_size=3, min_size=5, front=True) == ('@r', 'TACGTAC', '+', 'DEFGHIJ')
        assert _trim_read(record, step_size=8, min_size=5) == ('@r', 'ACGTA', '+', 'ABCDE')
        with pytest.raises(ValueError):
            _trim_read(record, min_size=10)

    def test_monitor(self):
        monitor = Monitor()
        assert not monitor.is_submitting() and not monitor.is_resubmitting()
        monitor.set_submitting(True)
        monitor.set_resubmitting(True)
        assert monitor.is_submitting() and monitor.is_resubmitting()
        monitor.increment()
        assert monitor.value() == 1
        monitor.set_worker_busy('w')
        assert not monitor.workers_idle()
        monitor.set_worker_idle('w')
        assert monitor.workers_idle()

    def test_base_mapper(self, tmpdir):
        mapper = Mapper()
        with pytest.raises(NotImplementedError):
            mapper._map('in', 'out')
        with pytest.raises(NotImplementedError):
            mapper._resubmit([])
        assert mapper.resubmit(['r', '4'])   # unmappable
        mapper.close()


# --------------------------------------------------------------------------
# Mapper.map and resubmission files
# --------------------------------------------------------------------------

class TestMapperMap:
    def test_valid_and_resubmissions(self, tmpdir):
        fastq = write_fastq(tmpdir.join('in.fq'), [('a', 'A' * 30), ('b', 'C' * 40), ('never', 'G' * 30)])
        valid, resubmission = FakeMapper().map(fastq, output_folder=str(tmpdir))
        assert mapped_reads(valid) == {'a': 1}
        assert [name for name, _ in read_fastq(resubmission)] == ['b', 'never']

    def test_reported_unmapped_low_quality(self, tmpdir):
        fastq = write_fastq(tmpdir.join('in.fq'), [('a', 'A' * 30), ('b', 'C' * 40)])
        valid, resubmission = FakeMapper(report_unmapped=True).map(fastq, output_folder=str(tmpdir))
        assert mapped_reads(valid) == {'a': 1}
        assert [name for name, _ in read_fastq(resubmission)] == ['b']

    def test_no_resubmissions(self, tmpdir):
        fastq = write_fastq(tmpdir.join('in.fq'), [('a', 'A' * 30)])
        valid, resubmission = FakeMapper().map(fastq, output_folder=str(tmpdir))
        assert resubmission is None

    def test_no_resubmission_at_all(self, tmpdir):
        fastq = write_fastq(tmpdir.join('in.fq'), [('a', 'A' * 30), ('b', 'C' * 40)])
        mapper = FakeMapper(resubmit_unmappable=False, attempt_resubmit=False)
        valid, resubmission = mapper.map(fastq, output_folder=str(tmpdir))
        assert resubmission is None and mapped_reads(valid) == {'a': 1}

    def test_default_output_folder(self, tmpdir):
        fastq = write_fastq(tmpdir.join('in.fq'), [('a', 'A' * 30)])
        valid, resubmission = FakeMapper().map(fastq)
        assert mapped_reads(valid) == {'a': 1} and resubmission is None
        os.remove(valid)

    def test_mapping_error(self, tmpdir):
        fastq = write_fastq(tmpdir.join('in.fq'), [('a', 'A' * 30)])
        with pytest.raises(RuntimeError, match='something went wrong'):
            FailingMapper().map(fastq, output_folder=str(tmpdir))

    @pytest.mark.parametrize("report_unmapped", [False, True])
    def test_resubmit_low_quality_only(self, tmpdir, report_unmapped):
        fastq = write_fastq(tmpdir.join('in.fq'), [('a', 'A' * 30), ('low', 'C' * 30), ('never', 'G' * 30)])
        mapper = FakeMapper(report_unmapped=report_unmapped, resubmit_unmappable=False)
        valid, resubmission = mapper.map(fastq, output_folder=str(tmpdir))
        with pysam.AlignmentFile(valid, check_sq=False) as f:
            assert sorted(r.query_name for r in f) == (['a', 'never'] if report_unmapped else ['a'])
        assert resubmission is not None and [n for n, _ in read_fastq(resubmission)] == ['low']

    def test_no_quality_check(self, tmpdir):
        fastq = write_fastq(tmpdir.join('in.fq'), [('a', 'A' * 30), ('low', 'C' * 30), ('never', 'G' * 30)])
        mapper = FakeMapper(attempt_resubmit=False)
        valid, resubmission = mapper.map(fastq, output_folder=str(tmpdir))
        assert mapped_reads(valid) == {'a': 1, 'low': 1}
        assert [n for n, _ in read_fastq(resubmission)] == ['never']

    def test_mate_suffix_removed_by_mapper(self, tmpdir):
        fastq = write_fastq(tmpdir.join('in.fq'), [('a/1', 'A' * 30), ('b/2', 'C' * 30), ('c/1', 'G' * 30)])
        sam = write_sam(tmpdir.join('in.sam'), [('a', 0, 60), ('b', 0, 5)])
        mapper = FakeMapper()
        valid, resubmit = mapper._valid_and_resubmissions(sam, str(tmpdir))
        resubmission = mapper._resubmission_fastq(fastq, resubmit, str(tmpdir))
        assert [n for n, _ in read_fastq(resubmission)] == ['b/2', 'c/1']

    def test_empty_reads(self, tmpdir):
        # empty sequences (e.g. after adapter trimming) are kept as 4-line records
        fastq = write_fastq(tmpdir.join('in.fq'), [('a', 'A' * 30), ('empty', ''), ('b', 'C' * 40)])
        valid, resubmission = FakeMapper(map_length=-1).map(fastq, output_folder=str(tmpdir))
        with open(resubmission) as f:
            assert f.read() == '@a\n{}\n+\n{}\n@empty\n\n+\n\n@b\n{}\n+\n{}\n'.format(
                'A' * 30, 'I' * 30, 'C' * 40, 'I' * 40)
        submitted = run_resubmitter(tmpdir, [resubmission])
        assert [name for batch in submitted for name, _ in batch] == ['a', 'b']

    def test_secondary_alignments_without_primary(self, tmpdir):
        sam = write_sam(tmpdir.join('in.sam'), [('a', 256, 5), ('a', 256, 60), ('b', 2048, 5)])
        valid, resubmit = FakeMapper()._valid_and_resubmissions(sam, str(tmpdir))
        assert resubmit == {'a': False, 'b': True}
        with pysam.AlignmentFile(valid, check_sq=False) as f:
            assert [r.query_name for r in f] == ['a', 'a']

    def test_reported_unmapped_min_quality_zero(self, tmpdir):
        fastq = write_fastq(tmpdir.join('in.fq'), [('a', 'A' * 30), ('b', 'C' * 40)])
        mapper = FakeMapper(report_unmapped=True, min_quality=0)
        valid, resubmission = mapper.map(fastq, output_folder=str(tmpdir))
        assert resubmission is not None and [n for n, _ in read_fastq(resubmission)] == ['b']

    def test_supplementary_alignments(self, tmpdir):
        sam = write_sam(tmpdir.join('in.sam'), [('a', 0, 60), ('a', 2048, 5),     # valid primary
                                                ('b', 0, 5), ('b', 2048, 60)])    # resubmitted primary
        valid, resubmit = FakeMapper()._valid_and_resubmissions(sam, str(tmpdir))
        with pysam.AlignmentFile(valid, check_sq=False) as f:
            names = [(r.query_name, r.is_supplementary) for r in f]
        assert names == [('a', False), ('a', True)]
        assert resubmit == {'a': False, 'b': True}


# --------------------------------------------------------------------------
# submission threads
# --------------------------------------------------------------------------

class TestFastqToQueue:
    def _run(self, tmpdir, fastq, batch_size=2, restriction_enzyme=None):
        input_queue, exception_queue = queue.Queue(), queue.Queue()
        monitor = FakeMonitor(submitting=True)
        _fastq_to_queue(fastq, str(tmpdir), batch_size, input_queue, monitor,
                        exception_queue=exception_queue, restriction_enzyme=restriction_enzyme)
        batches = []
        while not input_queue.empty():
            batches.append(read_fastq(input_queue.get()))
        errors = []
        while not exception_queue.empty():
            errors.append(exception_queue.get())
        return batches, errors, monitor

    @pytest.mark.parametrize("compress", [False, True])
    def test_batches(self, tmpdir, compress):
        reads = [('r{}'.format(i), 'ACGT' * 5) for i in range(5)]
        fastq = write_fastq(tmpdir.join('in.fq' + ('.gz' if compress else '')), reads, compress)
        batches, errors, monitor = self._run(tmpdir, fastq)
        assert [len(b) for b in batches] == [2, 2, 1] and monitor.value() == 3 and not errors
        assert not monitor.is_submitting()
        assert [r for b in batches for r in b] == reads

    def test_full_batches(self, tmpdir):
        fastq = write_fastq(tmpdir.join('in.fq'), [('r{}'.format(i), 'ACGT') for i in range(4)])
        batches, _, monitor = self._run(tmpdir, fastq)
        assert [len(b) for b in batches] == [2, 2] and monitor.value() == 2

    def test_ligation_junction(self, tmpdir):
        # HindIII A^AGCTT: ligation junction AAGCTAGCTT
        fastq = write_fastq(tmpdir.join('in.fq'), [('r1 info', 'CCCCCAAGCTAGCTTGGGGG'), ('r2', 'CCCCC')])
        batches, errors, _ = self._run(tmpdir, fastq, batch_size=10, restriction_enzyme='HindIII')
        assert not errors
        assert batches == [[('r1__0 info', 'CCCCCAAGCT'), ('r1__1 info', 'AGCTTGGGGG'), ('r2', 'CCCCC')]]

    def test_invalid_restriction_enzyme(self, tmpdir):
        fastq = write_fastq(tmpdir.join('in.fq'), [('r1', 'ACGT')])
        batches, errors, _ = self._run(tmpdir, fastq, restriction_enzyme='FooI')
        assert batches == [] and len(errors) == 1

    def test_incomplete_last_record(self, tmpdir, caplog):
        fastq = str(tmpdir.join('in.fq'))
        with open(fastq, 'w') as f:
            f.write('@r1\nACGT\n+\nIIII\n@r2\nACGT\n')
        with caplog.at_level('WARNING', logger='fanc.map'):
            batches, errors, _ = self._run(tmpdir, fastq, batch_size=10)
        assert batches == [[('r1', 'ACGT')]] and not errors
        assert 'incomplete' in caplog.text

    def test_trailing_empty_lines(self, tmpdir, caplog):
        fastq = str(tmpdir.join('in.fq'))
        with open(fastq, 'w') as f:
            f.write('@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\nIIII\n\n\n')
        with caplog.at_level('WARNING', logger='fanc.map'):
            batches, errors, monitor = self._run(tmpdir, fastq)
        assert batches == [[('r1', 'ACGT'), ('r2', 'ACGT')]] and monitor.value() == 1
        assert not errors and 'incomplete' not in caplog.text

    def test_empty_file(self, tmpdir):
        fastq = write_fastq(tmpdir.join('in.fq'), [])
        batches, errors, monitor = self._run(tmpdir, fastq)
        assert batches == [] and not errors and monitor.value() == 0
        assert os.listdir(str(tmpdir)) == ['in.fq']

    def test_invalid_restriction_enzyme_flag(self, tmpdir):
        fastq = write_fastq(tmpdir.join('in.fq'), [('r1', 'ACGT')])
        _, _, monitor = self._run(tmpdir, fastq, restriction_enzyme='FooI')
        assert not monitor.is_submitting()


class TestResubmissionsToQueue:
    def test_trim_and_submit(self, tmpdir):
        files = [write_fastq(tmpdir.join('r.fq'), [('a', 'A' * 40), ('b', 'C' * 33)])]
        submitted = run_resubmitter(tmpdir, files, step_size=5, min_size=30)
        assert submitted == [[('a', 'A' * 35), ('b', 'C' * 30)]]

    def test_finishes_without_files(self, tmpdir):
        assert run_resubmitter(tmpdir, []) == []
        assert os.listdir(str(tmpdir)) == []

    def test_submitter_finishes_without_new_batch(self, tmpdir):
        # all results collected while the submission thread is still running, which
        # then finishes without submitting another batch
        resubmission_queue, input_queue = queue.Queue(), queue.Queue()
        monitor = FakeMonitor(submitting=True, resubmission_queue=resubmission_queue)
        thread = threading.Thread(target=_resubmissions_to_queue,
                                  args=(resubmission_queue, str(tmpdir), 1000, input_queue, monitor),
                                  daemon=True)
        thread.start()
        time.sleep(0.5)
        monitor.set_submitting(False)
        thread.join(30)
        assert not thread.is_alive()

    def test_trim_front(self, tmpdir):
        files = [write_fastq(tmpdir.join('r.fq'), [('a', 'AC' * 20)])]
        submitted = run_resubmitter(tmpdir, files, step_size=4, min_size=25, trim_front=True)
        assert submitted == [[('a', ('AC' * 20)[4:])]]

    def test_full_batch(self, tmpdir):
        files = [write_fastq(tmpdir.join('r.fq'), [('r{}'.format(i), 'A' * 40) for i in range(5)])]
        submitted = run_resubmitter(tmpdir, files, batch_size=2)
        assert [len(b) for b in submitted] == [2, 2, 1]

    def test_read_at_min_size(self, tmpdir):
        files = [write_fastq(tmpdir.join('r.fq'), [('short', 'A' * 25), ('a', 'C' * 40), ('b', 'G' * 40)])]
        submitted = run_resubmitter(tmpdir, files)
        assert [name for batch in submitted for name, _ in batch] == ['a', 'b']

    def test_pending_reads_workers_busy(self, tmpdir):
        files = [write_fastq(tmpdir.join('r.fq'), [('a', 'C' * 40), ('b', 'G' * 40)])]
        submitted = run_resubmitter(tmpdir, files, idle=False)
        assert [name for batch in submitted for name, _ in batch] == ['a', 'b']

    def test_pending_reads_last_batch_empty(self, tmpdir):
        files = [write_fastq(tmpdir.join('r.fq'), [('a', 'C' * 40), ('b', 'G' * 40)]), None]
        submitted = run_resubmitter(tmpdir, files)
        assert [name for batch in submitted for name, _ in batch] == ['a', 'b']


# --------------------------------------------------------------------------
# iterative_mapping with FakeMapper
# --------------------------------------------------------------------------

class TestIterativeMappingFake:
    @pytest.mark.parametrize("extension", ['.sam', '.bam'])
    def test_direct(self, tmpdir, extension):
        fastq = write_fastq(tmpdir.join('in.fq'), [('r{}'.format(i), random_sequence(30)) for i in range(10)])
        output = str(tmpdir.join('out' + extension))
        assert iterative_mapping(fastq, output, FakeMapper(), threads=2, batch_size=3) == output
        assert mapped_reads(output) == {'r{}'.format(i): 1 for i in range(10)}

    def test_one_round_of_trimming(self, tmpdir):
        fastq = write_fastq(tmpdir.join('in.fq'), [('r{}'.format(i), random_sequence(35)) for i in range(10)])
        output = str(tmpdir.join('out.sam'))
        iterative_mapping(fastq, output, FakeMapper(), threads=1, batch_size=100,
                          tmp_folder=str(tmpdir))
        assert mapped_reads(output) == {'r{}'.format(i): 1 for i in range(10)}

    def test_ligation_junction(self, tmpdir):
        sequence = 'C' * 25 + 'AAGCTAGCTT' + 'G' * 25
        fastq = write_fastq(tmpdir.join('in.fq'), [('r1', sequence)])
        output = str(tmpdir.join('out.sam'))
        iterative_mapping(fastq, output, FakeMapper(), restriction_enzyme='HindIII')
        with pysam.AlignmentFile(output, check_sq=False) as sam:
            alignments = sorted((r.query_name, r.get_tag('ZL'), r.query_length) for r in sam)
        assert alignments == [('r1', 0, 30), ('r1', 1, 30)]

    def test_worker_error(self, tmpdir):
        fastq = write_fastq(tmpdir.join('in.fq'), [('fail', random_sequence(30))])
        with pytest.raises(Exception, match='mapping failed'):
            iterative_mapping(fastq, str(tmpdir.join('out.sam')), FakeMapper())

    def test_several_rounds_and_batches(self, tmpdir):
        fastq = write_fastq(tmpdir.join('in.fq'), [('r{}'.format(i), random_sequence(50)) for i in range(40)])
        output = str(tmpdir.join('out.bam'))
        iterative_mapping(fastq, output, FakeMapper(), threads=3, batch_size=7)
        assert mapped_reads(output) == {'r{}'.format(i): 1 for i in range(40)}

    def test_last_batch_maps_completely(self, tmpdir):
        reads = [('slow{}'.format(i), random_sequence(40)) for i in range(5)] + \
                [('fast{}'.format(i), random_sequence(30)) for i in range(5)]
        fastq = write_fastq(tmpdir.join('in.fq'), reads)
        output = str(tmpdir.join('out.sam'))
        iterative_mapping(fastq, output, FakeMapper(), threads=2, batch_size=5)
        assert set(mapped_reads(output)) == {name for name, _ in reads}

    def test_variable_read_lengths(self, tmpdir):
        reads = [('never', random_sequence(30))] + [('r{}'.format(i), random_sequence(40)) for i in range(10)]
        fastq = write_fastq(tmpdir.join('in.fq'), reads)
        output = str(tmpdir.join('out.sam'))
        iterative_mapping(fastq, output, FakeMapper(), threads=1, batch_size=100)
        assert set(mapped_reads(output)) == {'r{}'.format(i) for i in range(10)}

    def test_late_resubmission(self, tmpdir, monkeypatch):
        original = fmap.Monitor.set_resubmitting

        def slow_set_resubmitting(self, value):
            if value:
                time.sleep(2)   # widen the gap between getting a file and flagging it
            original(self, value)
        monkeypatch.setattr(fmap.Monitor, 'set_resubmitting', slow_set_resubmitting)

        fastq = write_fastq(tmpdir.join('in.fq'), [('r{}'.format(i), random_sequence(35)) for i in range(5)])
        output = str(tmpdir.join('out.sam'))
        iterative_mapping(fastq, output, FakeMapper(), threads=1, batch_size=100)
        assert set(mapped_reads(output)) == {'r{}'.format(i) for i in range(5)}

    def test_bam_conversion_failure(self, tmpdir):
        fastq = write_fastq(tmpdir.join('in.fq'), [('r1', random_sequence(30))])
        output = str(tmpdir.join('missing', 'out.bam'))
        with pytest.raises(RuntimeError, match='Could not convert'):
            iterative_mapping(fastq, output, FakeMapper())

    @pytest.mark.parametrize("existing", [False, True])
    def test_bam_conversion_failure_keeps_sam(self, tmpdir, monkeypatch, existing):
        def failing_view(*args, **kwargs):
            raise pysam.SamtoolsError("conversion failed")
        monkeypatch.setattr(fmap.pysam, 'view', failing_view)
        if existing:
            tmpdir.join('out.sam').write('other file')
        fastq = write_fastq(tmpdir.join('in.fq'), [('r1', random_sequence(30))])
        with pytest.raises(RuntimeError, match='The alignments are in SAM file') as e:
            iterative_mapping(fastq, str(tmpdir.join('out.bam')), FakeMapper())
        kept = str(e.value).split('SAM file ')[-1]
        assert kept.endswith('.sam') and mapped_reads(kept) == {'r1': 1}
        if existing:
            assert kept != str(tmpdir.join('out.sam')) and tmpdir.join('out.sam').read() == 'other file'
        else:
            assert kept == str(tmpdir.join('out.sam'))

    @pytest.mark.parametrize("extension", ['.sam', '.bam'])
    def test_empty_input(self, tmpdir, extension):
        fastq = write_fastq(tmpdir.join('in.fq'), [])
        output = str(tmpdir.join('out' + extension))
        iterative_mapping(fastq, output, FakeMapper(), threads=2)
        if extension == '.sam':
            with open(output) as f:
                assert f.read() == '@HD\tVN:1.0\n'
        else:
            assert mapped_reads(output) == {}

    def test_many_reads_rounds_and_batches(self, tmpdir):
        rng = random.Random(3)
        reads = [('r{}'.format(i), random_sequence(rng.randint(25, 60), rng)) for i in range(150)] + \
                [('never{}'.format(i), random_sequence(rng.randint(25, 60), rng)) for i in range(10)]
        rng.shuffle(reads)
        fastq = write_fastq(tmpdir.join('in.fq'), reads)
        output = str(tmpdir.join('out.bam'))
        iterative_mapping(fastq, output, FakeMapper(), threads=3, batch_size=7, tmp_folder=str(tmpdir))
        assert mapped_reads(output) == {'r{}'.format(i): 1 for i in range(150)}
        assert sorted(os.listdir(str(tmpdir))) == ['in.fq', 'out.bam']   # temporary files removed

    def test_threads_and_batch_sizes(self, tmpdir):
        reads = [('r{}'.format(i), random_sequence(45)) for i in range(20)]
        fastq = write_fastq(tmpdir.join('in.fq'), reads)
        for threads in (1, 4):
            for batch_size in (1, 3, 100):
                output = str(tmpdir.join('out_{}_{}.sam'.format(threads, batch_size)))
                iterative_mapping(fastq, output, FakeMapper(), threads=threads, batch_size=batch_size)
                assert mapped_reads(output) == {'r{}'.format(i): 1 for i in range(20)}

    def test_many_ligation_parts(self, tmpdir):
        fastq = write_fastq(tmpdir.join('in.fq'), [('r1__12', random_sequence(30))])
        output = str(tmpdir.join('out.sam'))
        iterative_mapping(fastq, output, FakeMapper())
        with pysam.AlignmentFile(output, check_sq=False) as sam:
            assert [(r.query_name, r.get_tag('ZL')) for r in sam] == [('r1', 12)]


# --------------------------------------------------------------------------
# real mappers
# --------------------------------------------------------------------------

requires_bowtie2 = pytest.mark.skipif(shutil.which('bowtie2') is None, reason="bowtie2 not installed")
requires_bwa = pytest.mark.skipif(shutil.which('bwa') is None, reason="bwa not installed")


@pytest.fixture(scope='module')
def genome(tmp_path_factory):
    folder = tmp_path_factory.mktemp('genome')
    sequence = random_sequence(20000, random.Random(42))
    fasta = str(folder / 'genome.fa')
    with open(fasta, 'w') as f:
        f.write('>chr1\n' + sequence + '\n')
    indexes = {'fasta': fasta, 'sequence': sequence}
    if shutil.which('bowtie2-build'):
        subprocess.run(['bowtie2-build', '-q', fasta, str(folder / 'bt2')], check=True)
        indexes['bowtie2'] = str(folder / 'bt2')
    if shutil.which('bwa'):
        subprocess.run(['bwa', 'index', fasta], check=True, stderr=subprocess.DEVNULL)
        indexes['bwa'] = fasta
    return indexes


def genome_reads(genome, n=20, length=50, suffix=''):
    sequence = genome['sequence']
    return [('m{}{}'.format(i, suffix), sequence[i * 300:i * 300 + length]) for i in range(n)]


@requires_bowtie2
class TestBowtie2:
    def test_iterative(self, tmpdir, genome):
        reads = genome_reads(genome) + [('unmappable', random_sequence(50, random.Random(7)))]
        fastq = write_fastq(tmpdir.join('in.fq'), reads)
        output = str(tmpdir.join('out.bam'))
        iterative_mapping(fastq, output, Bowtie2Mapper(genome['bowtie2'] + '.', min_quality=30), threads=2)
        assert mapped_reads(output) == {'m{}'.format(i): 1 for i in range(20)}

    def test_simple(self, tmpdir, genome):
        fastq = write_fastq(tmpdir.join('in.fq'), genome_reads(genome))
        output = str(tmpdir.join('out.sam'))
        iterative_mapping(fastq, output, SimpleBowtie2Mapper(genome['bowtie2']))
        assert len(mapped_reads(output)) == 20

    def test_errors(self, tmpdir, genome):
        with pytest.raises(ValueError):
            Bowtie2Mapper(genome['bowtie2'], _bowtie2_path='no-such-bowtie2')
        fastq = write_fastq(tmpdir.join('in.fq'), genome_reads(genome, n=1))
        with pytest.raises(RuntimeError):
            Bowtie2Mapper(str(tmpdir.join('no-index'))).map(fastq, output_folder=str(tmpdir))

    def test_much_stderr_output(self, tmpdir, genome):
        fastq = write_fastq(tmpdir.join('in.fq'), [('e{}'.format(i), 'A') for i in range(5000)])
        mapper = Bowtie2Mapper(genome['bowtie2'])
        result = []
        thread = threading.Thread(target=lambda: result.append(mapper._map(fastq, str(tmpdir.join('o.sam')))),
                                  daemon=True)
        thread.start()
        thread.join(60)
        assert result and result[0][0] == 0


@requires_bwa
class TestBwa:
    def test_iterative(self, tmpdir, genome):
        reads = genome_reads(genome) + [('unmappable', random_sequence(50, random.Random(7)))]
        fastq = write_fastq(tmpdir.join('in.fq'), reads)
        output = str(tmpdir.join('out.bam'))
        mapper = BwaMapper(genome['bwa'] + '.', min_quality=3, threads=1)
        iterative_mapping(fastq, output, mapper, threads=2)
        mapper.close()
        assert mapped_reads(output) == {'m{}'.format(i): 1 for i in range(20)}

    def test_simple(self, tmpdir, genome):
        fastq = write_fastq(tmpdir.join('in.fq'), genome_reads(genome))
        output = str(tmpdir.join('out.sam'))
        mapper = SimpleBwaMapper(genome['bwa'])
        iterative_mapping(fastq, output, mapper)
        assert len(mapped_reads(output)) == 20
        assert not mapper.resubmit_unmappable and not mapper.attempt_resubmit

    def test_memory_map(self, genome, monkeypatch):
        bwa = shutil.which('bwa')
        calls = []
        # pgrep: no bwa process running
        monkeypatch.setattr(fmap.subprocess, 'call',
                            lambda command, **kwargs: calls.append(command) or int(command[0] == 'pgrep'))
        monkeypatch.setattr(fmap, '_run_mapper', lambda command: (0, ''))
        mapper = BwaMapper(genome['bwa'], memory_map=True, _bwa_path=bwa)
        mapper._map('in.fq', 'out.sam')
        mapper._map('in.fq', 'out.sam')
        assert calls == [[bwa, 'shm', genome['bwa']]]
        mapper.close()
        assert calls[1:] == [['pgrep', '-x', 'bwa'], [bwa, 'shm', '-d']]

    def test_errors(self, tmpdir, genome):
        with pytest.raises(ValueError):
            BwaMapper(genome['bwa'], _bwa_path='no-such-bwa')
        fastq = write_fastq(tmpdir.join('in.fq'), genome_reads(genome, n=1))
        with pytest.raises(RuntimeError):
            BwaMapper(str(tmpdir.join('no-index'))).map(fastq, output_folder=str(tmpdir))

    def test_read_names_with_mate_suffix(self, tmpdir, genome):
        fastq = write_fastq(tmpdir.join('in.fq'), genome_reads(genome, n=10, suffix='/1'))
        output = str(tmpdir.join('out.sam'))
        iterative_mapping(fastq, output, BwaMapper(genome['bwa'], min_quality=3))
        assert max(mapped_reads(output).values()) == 1


def test_mapper_paths_from_config(tmpdir, monkeypatch):
    bowtie2 = shutil.which('bowtie2')
    if bowtie2 is None:
        pytest.skip("bowtie2 not installed")
    custom = str(tmpdir.join('my-bowtie2'))
    os.symlink(bowtie2, custom)
    monkeypatch.setattr(fmap.config, 'bowtie2_path', custom)
    assert Bowtie2Mapper('index')._path == custom
    assert SimpleBowtie2Mapper('index')._path == custom
