"""
Tests for fanc/tools/files.py: temporary/HDF5 file helpers, file type
checks, FASTQ and SAM splitting/merging, mate pairing of name-sorted SAM
files, BED/GFF/BigWig writers and natural sorting of SAM files.

Regression tests for bugs found in the tools audit carry a
``# Regression TOOL-n`` comment (see AUDIT.md, section 10).
"""
import gzip
import io
import os
import subprocess
import sys
import textwrap

import numpy as np
import pysam
import pytest
import tables
from genomic_regions import GenomicRegion

from fanc.tools import files as F
from fanc.tools.general import which

SAMBAMBA = which('sambamba')


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

HEADER = '@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:500\n'


def sam_line(name, flag=0, chrom='chr1', pos=10):
    if flag & 4:
        return '{}\t{}\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII'.format(name, flag)
    return '{}\t{}\t{}\t{}\t30\t4M\t*\t0\t0\tACGT\tIIII'.format(name, flag, chrom, pos)


def write_sam(path, reads, header=HEADER):
    with open(str(path), 'w') as f:
        f.write(header)
        for r in reads:
            f.write((sam_line(*r) if isinstance(r, tuple) else sam_line(r)) + '\n')
    return str(path)


def read_names(path):
    with pysam.AlignmentFile(str(path)) as f:
        return [a.query_name for a in f]


def fastq_records(n, prefix='r'):
    return ''.join('@{}{}\nACGT\n+\nIIII\n'.format(prefix, i) for i in range(n))


def write_fastq(path, n, prefix='r', gz=False):
    opener = gzip.open if gz else open
    with opener(str(path), 'wt') as f:
        f.write(fastq_records(n, prefix))
    return str(path)


def read_text(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(str(path), 'rt') as f:
        return f.read()


# ---------------------------------------------------------------------------
# small helpers
# ---------------------------------------------------------------------------

class TestSmallHelpers:
    def test_get_number_of_lines(self, tmp_path):
        p = tmp_path / 'x.txt'
        p.write_text('a\nb\nc\n')
        assert F.get_number_of_lines(str(p)) == 3
        p.write_text('')
        assert F.get_number_of_lines(str(p)) == 0

    def test_tmp_file_name(self, tmp_path):
        name = F.tmp_file_name(str(tmp_path), prefix='pre', extension='.x')
        assert os.path.dirname(name) == str(tmp_path)
        assert os.path.basename(name).startswith('pre')
        assert name.endswith('.x')
        assert not os.path.exists(name)

    def test_random_name(self):
        name = F.random_name()
        assert len(name) == 6
        assert name.isalnum() and name.upper() == name
        assert len(F.random_name(12)) == 12
        assert F.random_name(20) != F.random_name(20)

    @pytest.mark.parametrize('name, expected', [
        ('a.fastq', ('a', '.fastq')),
        ('a.fastq.gz', ('a', '.fastq.gz')),
        ('dir/a.fq.gzip', ('dir/a', '.fq.gzip')),
        ('a.gz', ('a', '.gz')),
        ('a', ('a', '')),
    ])
    def test_gzip_splitext(self, name, expected):
        assert F.gzip_splitext(name) == expected

    @pytest.mark.parametrize('name, gz', [('a.fastq', False), ('a.fastq.gz', True),
                                          ('a.gzip', True), ('a.fq', False)])
    def test_fastq_reader(self, name, gz):
        assert F.fastq_reader(name) is (gzip.open if gz else open)

    def test_read_chromosome_sizes(self, tmp_path):
        p = tmp_path / 'sizes.txt'
        p.write_text('chr1\t1000\n\nchr2\t500\n')
        assert F.read_chromosome_sizes(str(p)) == {'chr1': 1000, 'chr2': 500}

    def test_copy_or_expand(self, tmp_path, monkeypatch):
        monkeypatch.setenv('HOME', str(tmp_path))
        src = tmp_path / 'in.txt'
        src.write_text('x')
        assert F.copy_or_expand('~/in.txt') == str(src)

        out = tmp_path / 'out.txt'
        assert F.copy_or_expand(str(src), str(out)) == str(out)
        assert out.read_text() == 'x'

        d = tmp_path / 'd'
        d.mkdir()
        res = F.copy_or_expand(str(src), str(d))
        assert res == '{}/in.txt'.format(d)
        assert open(res).read() == 'x'


# ---------------------------------------------------------------------------
# create_or_open_pytables_file
# ---------------------------------------------------------------------------

class TestCreateOrOpenPytablesFile:
    def test_in_memory(self):
        f = F.create_or_open_pytables_file()
        try:
            assert f.isopen
            f.create_group('/', 'g')
            assert not os.path.exists(f.filename)  # not backed by a file
        finally:
            f.close()

    def test_file(self, tmp_path):
        name = str(tmp_path / 'x.h5')
        f = F.create_or_open_pytables_file(name)
        f.create_group('/', 'g')
        f.close()
        f = F.create_or_open_pytables_file(name)  # existing HDF5, mode 'a'
        assert '/g' in f
        f.close()
        f = F.create_or_open_pytables_file(name, mode='r')
        assert f.mode == 'r'
        f.close()

    def test_tables_file_passthrough(self, tmp_path):
        with tables.open_file(str(tmp_path / 'x.h5'), 'w') as f:
            assert F.create_or_open_pytables_file(f) is f

    def test_not_hdf5(self, tmp_path):
        p = tmp_path / 'x.txt'
        p.write_text('not hdf5')
        with pytest.raises(ValueError):
            F.create_or_open_pytables_file(str(p))

    # Regression TOOL-27: an existing non-HDF5 file raises ImportError, not a file format error
    def test_not_hdf5_error_type(self, tmp_path):
        p = tmp_path / 'x.txt'
        p.write_text('not hdf5')
        with pytest.raises((ValueError, OSError)):
            F.create_or_open_pytables_file(str(p))


# ---------------------------------------------------------------------------
# file type checks
# ---------------------------------------------------------------------------

class TestFileTypes:
    def test_is_sambam_file(self, tmp_path):
        sam = write_sam(tmp_path / 'a.sam', ['r1'])
        bam = str(tmp_path / 'a.bam')
        pysam.view('-b', '-o', bam, sam, catch_stdout=False)
        txt = tmp_path / 'a.txt'
        txt.write_text('hello\n')
        assert F.is_sambam_file(sam)
        assert F.is_sambam_file(bam)
        assert not F.is_sambam_file(str(txt))
        assert not F.is_sambam_file(str(tmp_path / 'missing.bam'))

    def test_is_fasta_file(self, tmp_path):
        fa = tmp_path / 'a.fa'
        fa.write_text('>chr1\nACGT\n')
        fagz = tmp_path / 'a.fa.gz'
        with gzip.open(str(fagz), 'wt') as f:
            f.write('>chr1\nACGT\n')
        empty = tmp_path / 'e.fa'
        empty.write_text('')
        fq = write_fastq(tmp_path / 'a.fastq', 2)
        binary = tmp_path / 'b.bin'
        binary.write_bytes(b'\x89\xff\x00\x01' * 10)
        assert F.is_fasta_file(str(fa))
        assert F.is_fasta_file(str(fagz))
        assert not F.is_fasta_file(str(empty))
        assert not F.is_fasta_file(fq)
        assert not F.is_fasta_file(str(binary))
        assert not F.is_fasta_file(str(tmp_path / 'missing.fa'))


# ---------------------------------------------------------------------------
# split_fastq
# ---------------------------------------------------------------------------

class TestSplitFastq:
    @pytest.mark.parametrize('parallel', [True, False])
    @pytest.mark.parametrize('gz', [False, True])
    def test_split(self, tmp_path, parallel, gz):
        ext = '.fastq.gz' if gz else '.fastq'
        fq = write_fastq(tmp_path / ('reads' + ext), 10, gz=gz)
        out = list(F.split_fastq(fq, str(tmp_path / 'out'), chunk_size=3, parallel=parallel))
        assert out == [str(tmp_path / 'out' / '{}_reads{}'.format(i, ext)) for i in range(4)]
        assert ''.join(read_text(o) for o in out) == fastq_records(10)
        assert [read_text(o).count('\n') for o in out] == [12, 12, 12, 4]

    def test_single_chunk(self, tmp_path):
        fq = write_fastq(tmp_path / 'reads.fastq', 5)
        out = list(F.split_fastq(fq, str(tmp_path / 'out'), chunk_size=10))
        assert len(out) == 1
        assert read_text(out[0]) == fastq_records(5)

    def test_unzip_plain(self, tmp_path):
        fq = write_fastq(tmp_path / 'reads.fq', 4)
        out = list(F.split_fastq(fq, str(tmp_path / 'out'), chunk_size=2, unzip=True, parallel=False))
        assert [os.path.basename(o) for o in out] == ['0_reads.fastq', '1_reads.fastq']

    @pytest.mark.parametrize('parallel', [True, False])
    def test_pairs(self, tmp_path, parallel):
        fq1 = write_fastq(tmp_path / 'a_1.fastq', 5, prefix='a')
        fq2 = write_fastq(tmp_path / 'a_2.fastq.gz', 5, prefix='b', gz=True)
        out = list(F.split_fastq((fq1, fq2), str(tmp_path / 'out'), chunk_size=2, parallel=parallel))
        assert len(out) == 3
        assert out[0] == (str(tmp_path / 'out' / '0_a_1.fastq'), str(tmp_path / 'out' / '0_a_2.fastq.gz'))
        assert ''.join(read_text(o[0]) for o in out) == fastq_records(5, 'a')
        assert ''.join(read_text(o[1]) for o in out) == fastq_records(5, 'b')

    def test_pairs_unzip_plain(self, tmp_path):
        fq1 = write_fastq(tmp_path / 'a_1.fq', 2, prefix='a')
        fq2 = write_fastq(tmp_path / 'a_2.fq', 2, prefix='b')
        out = list(F.split_fastq([fq1, fq2], str(tmp_path / 'out'), chunk_size=5, unzip=True,
                                 parallel=False))
        assert out == [(str(tmp_path / 'out' / '0_a_1.fastq'), str(tmp_path / 'out' / '0_a_2.fastq'))]

    # Regression TOOL-4: gzip input is read as bytes and written to a text-mode file
    def test_unzip_gz(self, tmp_path):
        fq = write_fastq(tmp_path / 'reads.fastq.gz', 4, gz=True)
        out = list(F.split_fastq(fq, str(tmp_path / 'out'), chunk_size=2, unzip=True, parallel=False))
        assert [os.path.basename(o) for o in out] == ['0_reads.fastq', '1_reads.fastq']
        assert ''.join(read_text(o) for o in out) == fastq_records(4)

    # Regression TOOL-4: gzip input is read as bytes and written to a text-mode file
    def test_pairs_unzip_gz(self, tmp_path):
        fq1 = write_fastq(tmp_path / 'a_1.fastq.gz', 2, gz=True)
        fq2 = write_fastq(tmp_path / 'a_2.fastq.gz', 2, gz=True)
        out = list(F.split_fastq((fq1, fq2), str(tmp_path / 'out'), unzip=True, parallel=False))
        assert read_text(out[0][0]) == fastq_records(2)

    def test_pairs_need_two_files(self, tmp_path):
        fq = write_fastq(tmp_path / 'a.fastq', 1)
        with pytest.raises(ValueError):
            list(F.split_fastq((fq, fq, fq), str(tmp_path / 'out')))

    def test_pairs_mismatch_parallel(self, tmp_path):
        fq1 = write_fastq(tmp_path / 'a_1.fastq', 3)
        fq2 = write_fastq(tmp_path / 'a_2.fastq', 2)
        with pytest.raises(ValueError):
            list(F.split_fastq((fq1, fq2), str(tmp_path / 'out'), chunk_size=1, parallel=True))

    def test_gz_chunks_fast_compression(self, tmp_path):
        fq = write_fastq(tmp_path / 'reads.fastq.gz', 3, gz=True)
        out = list(F.split_fastq(fq, str(tmp_path / 'out'), parallel=False))
        with open(out[0], 'rb') as f:
            header = f.read(10)
        assert header[:2] == b'\x1f\x8b'
        assert header[8] == 4  # XFL: fastest compression

    def test_missing_file_serial(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            list(F.split_fastq(str(tmp_path / 'missing.fastq'), str(tmp_path / 'out'), parallel=False))

    # Regression TOOL-3: an error in the splitting thread leaves the generator waiting forever
    def test_missing_file_parallel_does_not_hang(self, tmp_path):
        code = textwrap.dedent("""
            import sys
            from fanc.tools.files import split_fastq
            try:
                list(split_fastq(sys.argv[1], sys.argv[2], parallel=True))
            except Exception:
                sys.exit(3)
        """)
        try:
            res = subprocess.run([sys.executable, '-c', code, str(tmp_path / 'missing.fastq'),
                                  str(tmp_path / 'out')], timeout=30, cwd=os.getcwd(),
                                 stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        except subprocess.TimeoutExpired:
            pytest.fail('split_fastq hangs')
        assert res.returncode == 3

    # Regression TOOL-5: a longer second FASTQ file is silently truncated
    def test_pairs_second_longer(self, tmp_path):
        fq1 = write_fastq(tmp_path / 'a_1.fastq', 2)
        fq2 = write_fastq(tmp_path / 'a_2.fastq', 3)
        with pytest.raises(ValueError):
            list(F.split_fastq((fq1, fq2), str(tmp_path / 'out'), parallel=False))

    # Regression TOOL-5: a shorter second FASTQ file raises "generator raised StopIteration"
    def test_pairs_first_longer(self, tmp_path):
        fq1 = write_fastq(tmp_path / 'a_1.fastq', 3)
        fq2 = write_fastq(tmp_path / 'a_2.fastq', 2)
        with pytest.raises(ValueError):
            list(F.split_fastq((fq1, fq2), str(tmp_path / 'out'), parallel=False))

    # Regression TOOL-6: mates with the same file name are written to the same chunk file
    def test_pairs_same_basename(self, tmp_path):
        (tmp_path / 'm1').mkdir()
        (tmp_path / 'm2').mkdir()
        fq1 = write_fastq(tmp_path / 'm1' / 'x.fastq', 2, prefix='a')
        fq2 = write_fastq(tmp_path / 'm2' / 'x.fastq', 2, prefix='b')
        out = list(F.split_fastq((fq1, fq2), str(tmp_path / 'out'), parallel=False))
        assert out[0][0] != out[0][1]
        assert read_text(out[0][0]) == fastq_records(2, 'a')
        assert read_text(out[0][1]) == fastq_records(2, 'b')


# ---------------------------------------------------------------------------
# split_sam, merge_sam
# ---------------------------------------------------------------------------

class TestSplitMergeSam:
    def test_split_sam(self, tmp_path):
        sam = write_sam(tmp_path / 'in.sam', ['r{}'.format(i) for i in range(5)])
        out = F.split_sam(sam, str(tmp_path / 'out'), chunk_size=2)
        assert [os.path.basename(o) for o in out] == ['0_in.sam', '1_in.sam', '2_in.sam']
        assert [read_names(o) for o in out] == [['r0', 'r1'], ['r2', 'r3'], ['r4']]
        with pysam.AlignmentFile(out[0]) as f:
            assert f.references == ('chr1', 'chr2')

    def test_split_bam(self, tmp_path):
        sam = write_sam(tmp_path / 'in.sam', ['r{}'.format(i) for i in range(3)])
        bam = str(tmp_path / 'in.bam')
        pysam.view('-b', '-o', bam, sam, catch_stdout=False)
        out = F.split_sam(bam, str(tmp_path / 'out'), chunk_size=2)
        assert [read_names(o) for o in out] == [['r0', 'r1'], ['r2']]
        with open(out[0], 'rb') as f:
            assert f.read(2) == b'\x1f\x8b'  # BGZF

    @pytest.mark.parametrize('ext', ['.sam', '.bam'])
    def test_merge_sam(self, tmp_path, ext):
        a = write_sam(tmp_path / 'a.sam', ['r1', 'r2'])
        b = write_sam(tmp_path / 'b.sam', ['r3'])
        out = str(tmp_path / ('merged' + ext))
        assert F.merge_sam([a, b], out) == out
        assert read_names(out) == ['r1', 'r2', 'r3']

    def test_merge_sam_tmp(self, tmp_path, monkeypatch):
        import tempfile
        created = []
        original = tempfile.mkdtemp

        def mkdtemp(*args, **kwargs):
            d = original(dir=str(tmp_path))
            created.append(d)
            return d
        monkeypatch.setattr(tempfile, 'mkdtemp', mkdtemp)
        a = write_sam(tmp_path / 'a.sam', ['r1'])
        b = write_sam(tmp_path / 'b.sam', ['r2'])
        out = str(tmp_path / 'merged.bam')
        F.merge_sam([a, b], out, tmp=True)
        assert read_names(out) == ['r1', 'r2']
        assert len(created) == 1 and not os.path.exists(created[0])
        assert os.path.exists(a) and os.path.exists(b)

    def test_merge_sam_tmp_false(self, tmp_path):
        a = write_sam(tmp_path / 'a.sam', ['r1'])
        out = str(tmp_path / 'merged.sam')
        F.merge_sam([a], out, tmp=False)
        assert read_names(out) == ['r1']

    def test_merge_sam_tmp_dir_used(self, tmp_path):
        a = write_sam(tmp_path / 'a.sam', ['r1'])
        b = write_sam(tmp_path / 'b.sam', ['r2'])
        work = tmp_path / 'work'
        work.mkdir()
        out = str(tmp_path / 'merged.sam')
        F.merge_sam([a, b], out, tmp=str(work))
        assert read_names(out) == ['r1', 'r2']

    # Regression TOOL-10: merge_sam removes a caller-supplied tmp directory with rmtree
    def test_merge_sam_keeps_user_tmp_dir(self, tmp_path):
        a = write_sam(tmp_path / 'a.sam', ['r1'])
        work = tmp_path / 'work'
        work.mkdir()
        (work / 'keep.txt').write_text('x')
        F.merge_sam([a], str(tmp_path / 'merged.sam'), tmp=str(work))
        assert (work / 'keep.txt').exists()


# ---------------------------------------------------------------------------
# reads_with_same_qname, split_sam_pairs
# ---------------------------------------------------------------------------

class TestReadsWithSameQname:
    def test_groups(self, tmp_path):
        sam = write_sam(tmp_path / 'a.sam', ['r1', ('r1', 256), ('r2', 4), 'r3'])
        with pysam.AlignmentFile(sam) as f:
            it = iter(f)
            qname, reads, nxt = F.reads_with_same_qname(it)
            assert qname == b'r1' and len(reads) == 2 and nxt.query_name == 'r2'
            qname, reads, nxt = F.reads_with_same_qname(it, last_read=nxt)
            assert qname == b'r2' and reads == [] and nxt.query_name == 'r3'
            qname, reads, nxt = F.reads_with_same_qname(it, last_read=nxt)
            assert qname == b'r3' and len(reads) == 1 and nxt is None
            with pytest.raises(StopIteration):
                F.reads_with_same_qname(it, last_read=nxt)

    def test_last_group_unmapped(self, tmp_path):
        sam = write_sam(tmp_path / 'a.sam', ['r1', ('r2', 4)])
        with pysam.AlignmentFile(sam) as f:
            it = iter(f)
            qname, reads, nxt = F.reads_with_same_qname(it)
            qname, reads, nxt = F.reads_with_same_qname(it, last_read=nxt)
            assert qname == b'r2' and reads == [] and nxt is None

    def test_mate_suffixes(self, tmp_path):
        sam = write_sam(tmp_path / 'a.sam', ['r1/1', 'r1/1', 'r2/1'])
        with pysam.AlignmentFile(sam) as f:
            qname, reads, nxt = F.reads_with_same_qname(iter(f))
            assert len(reads) == 2 and nxt.query_name == 'r2/1'


class TestSplitSamPairs:
    def test_pairs_and_flags(self, tmp_path):
        a = write_sam(tmp_path / 'a.sam', ['r1', ('r2', 4), 'r3', ('r3', 2048), 'r5', 'r6'])
        b = write_sam(tmp_path / 'b.sam', ['r1', 'r2', 'r3', 'r4', ('r5', 4), ('r6', 0x80)])
        f1 = pysam.AlignmentFile(a)
        f2 = pysam.AlignmentFile(b)
        res = list(F.split_sam_pairs(f1, f2, str(tmp_path / 'out')))
        f1.close()
        f2.close()
        assert len(res) == 1
        name, total, unmappable = res[0]
        assert total == 3  # r1, r3, r6
        assert unmappable == 3  # r2 (mate 1 unmapped), r4 (no mate 1), r5 (mate 2 unmapped)
        with pysam.AlignmentFile(name) as f:
            reads = list(f)
        assert [r.query_name for r in reads] == ['r1', 'r1', 'r3', 'r3', 'r3', 'r6', 'r6']
        assert [r.is_read1 for r in reads] == [True, False, True, True, False, True, False]
        assert [r.is_read2 for r in reads] == [False, True, False, False, True, False, True]

    def test_chunks(self, tmp_path):
        names = ['r{}'.format(i) for i in range(5)]
        a = write_sam(tmp_path / 'a.sam', names)
        b = write_sam(tmp_path / 'b.sam', names)
        res = list(F.split_sam_pairs(a, b, str(tmp_path / 'out'), chunk_size=2))
        assert [r[1] for r in res] == [2, 2, 1]
        assert [read_names(r[0]) for r in res] == [['r0'] * 2 + ['r1'] * 2,
                                                   ['r2'] * 2 + ['r3'] * 2, ['r4'] * 2]

    def test_empty_and_trailing(self, tmp_path):
        empty = write_sam(tmp_path / 'e.sam', [])
        b = write_sam(tmp_path / 'b.sam', ['r1', 'r2'])
        assert [r[1:] for r in F.split_sam_pairs(empty, b, str(tmp_path / 'o1'))] == [(0, 2)]
        assert [r[1:] for r in F.split_sam_pairs(b, empty, str(tmp_path / 'o2'))] == [(0, 2)]
        a = write_sam(tmp_path / 'a.sam', ['r1', 'r2', 'r3'])
        b = write_sam(tmp_path / 'c.sam', ['r1'])
        assert [r[1:] for r in F.split_sam_pairs(a, b, str(tmp_path / 'o3'))] == [(1, 2)]

    def test_unsorted(self, tmp_path):
        a = write_sam(tmp_path / 'a.sam', ['r1', 'r3', 'r2'])
        b = write_sam(tmp_path / 'b.sam', ['r1', 'r4'])
        with pytest.raises(ValueError, match='First SAM file'):
            list(F.split_sam_pairs(a, b, str(tmp_path / 'out')))
        a = write_sam(tmp_path / 'a.sam', ['r1', 'r4'])
        b = write_sam(tmp_path / 'b.sam', ['r1', 'r3', 'r2'])
        with pytest.raises(ValueError, match='Second SAM file'):
            list(F.split_sam_pairs(a, b, str(tmp_path / 'out')))
        # check disabled
        a = write_sam(tmp_path / 'a.sam', ['r1', 'r3', 'r2'])
        b = write_sam(tmp_path / 'b.sam', ['r1', 'r4'])
        res = list(F.split_sam_pairs(a, b, str(tmp_path / 'out'), check_sorted=False))
        assert res[-1][1] == 1

    # Regression TOOL-11: trailing reads of the longer file are not counted as unmappable
    def test_trailing_unpaired_counted(self, tmp_path):
        a = write_sam(tmp_path / 'a.sam', ['r1'])
        b = write_sam(tmp_path / 'b.sam', ['r1', 'r2', 'r3'])
        res = list(F.split_sam_pairs(a, b, str(tmp_path / 'out')))
        assert sum(r[2] for r in res) == 2

    # Regression TOOL-11: a final all-unmapped read group is not counted as unmappable
    def test_last_group_unmapped_counted(self, tmp_path):
        a = write_sam(tmp_path / 'a.sam', ['r1', ('r2', 4)])
        b = write_sam(tmp_path / 'b.sam', ['r1', 'r2'])
        res = list(F.split_sam_pairs(a, b, str(tmp_path / 'out')))
        assert sum(r[2] for r in res) == 1

    # Regression TOOL-12: sort order is not checked after a matching pair advances both files
    def test_unsorted_after_match_detected(self, tmp_path):
        a = write_sam(tmp_path / 'a.sam', ['r1', 'r5', 'r2'])
        b = write_sam(tmp_path / 'b.sam', ['r1', 'r2', 'r5'])
        with pytest.raises(ValueError):
            list(F.split_sam_pairs(a, b, str(tmp_path / 'out')))

    # Regression TOOL-13: an empty chunk is yielded when the last chunk is exactly full
    def test_no_empty_trailing_chunk(self, tmp_path):
        a = write_sam(tmp_path / 'a.sam', ['r1', 'r2'])
        b = write_sam(tmp_path / 'b.sam', ['r1', 'r2'])
        res = list(F.split_sam_pairs(a, b, str(tmp_path / 'out'), chunk_size=2))
        assert [r[1] for r in res] == [2]


# ---------------------------------------------------------------------------
# write_bed, write_gff, write_bigwig
# ---------------------------------------------------------------------------

def _regions():
    return [GenomicRegion('chr1', 1, 1000, score=1.5, name='a', strand='+'),
            GenomicRegion('chr1', 1001, 2000, score=2.5, name='b', strand='-'),
            GenomicRegion('chr2', 1, 500, score=-1.0, name='c')]


class TestWriters:
    def test_bed_file(self, tmp_path):
        out = str(tmp_path / 'x.bed')
        assert F.write_bed(out, _regions()) == out
        lines = [l.split('\t') for l in open(out).read().splitlines()]
        assert [l[:3] for l in lines] == [['chr1', '0', '1000'], ['chr1', '1000', '2000'],
                                          ['chr2', '0', '500']]
        F.write_bed(out, _regions()[:1], mode='a')
        assert len(open(out).read().splitlines()) == 4

    def test_bed_handle_and_stdout(self, capsys):
        buf = io.StringIO()
        assert F.write_bed(buf, _regions()[:1]) is buf
        assert not buf.closed
        assert buf.getvalue().startswith('chr1\t0\t1000')
        F.write_bed('-', _regions()[:1])
        assert capsys.readouterr().out.startswith('chr1\t0\t1000')

    def test_gff(self, tmp_path, capsys):
        out = str(tmp_path / 'x.gff')
        F.write_gff(out, _regions())
        lines = [l.split('\t') for l in open(out).read().splitlines()]
        assert [(l[0], l[3], l[4]) for l in lines] == [('chr1', '1', '1000'), ('chr1', '1001', '2000'),
                                                     ('chr2', '1', '500')]
        buf = io.StringIO()
        F.write_gff(buf, _regions()[:1])
        assert buf.getvalue().split('\t')[3] == '1'
        F.write_gff('-', _regions()[:1])
        assert capsys.readouterr().out.split('\t')[3] == '1'

    def test_bigwig(self, tmp_path):
        import pyBigWig
        regions = _regions()
        regions.append(GenomicRegion('chr2', 501, 600))  # no score -> NaN
        regions.append(GenomicRegion(b'chr3', 1, 100, score=4.0))  # bytes chromosome
        out = str(tmp_path / 'x.bw')
        assert F.write_bigwig(out, regions) == out
        bw = pyBigWig.open(out)
        try:
            assert bw.chroms() == {'chr1': 2000, 'chr2': 600, 'chr3': 100}
            assert bw.intervals('chr1') == ((0, 1000, 1.5), (1000, 2000, 2.5))
            iv = bw.intervals('chr2')
            assert iv[0] == (0, 500, -1.0)
            assert iv[1][:2] == (500, 600) and np.isnan(iv[1][2])
            assert bw.intervals('chr3') == ((0, 100, 4.0),)
        finally:
            bw.close()

    def test_bigwig_bytes_chromosome(self, tmp_path):
        import pyBigWig
        from types import SimpleNamespace
        out = str(tmp_path / 'x.bw')
        F.write_bigwig(out, [SimpleNamespace(chromosome=b'chrB', start=1, end=10, score=1.0)])
        bw = pyBigWig.open(out)
        assert bw.intervals('chrB') == ((0, 10, 1.0),)
        bw.close()

    def test_bigwig_int_chromosome_and_empty(self, tmp_path):
        import pyBigWig
        from types import SimpleNamespace
        out = str(tmp_path / 'x.bw')
        F.write_bigwig(out, [SimpleNamespace(chromosome=1, start=1, end=10, score=None)])
        bw = pyBigWig.open(out)
        assert bw.chroms() == {'1': 10}
        assert np.isnan(bw.intervals('1')[0][2])
        bw.close()
        with pytest.raises(ValueError):
            F.write_bigwig(str(tmp_path / 'y.bw'), [])

    def test_bigwig_score_field(self, tmp_path):
        import pyBigWig
        out = str(tmp_path / 'x.bw')
        F.write_bigwig(out, [GenomicRegion('chr1', 1, 10, insulation=0.25)], score_field='insulation')
        bw = pyBigWig.open(out)
        assert bw.intervals('chr1') == ((0, 10, 0.25),)
        bw.close()

    # Regression TOOL-17: unsorted regions are not sorted, the chromosome length is the last end
    def test_bigwig_unsorted(self, tmp_path):
        import pyBigWig
        regions = [GenomicRegion('chr1', 1001, 2000, score=2.0), GenomicRegion('chr2', 1, 10, score=3.0),
                   GenomicRegion('chr1', 1, 1000, score=1.0)]
        out = str(tmp_path / 'x.bw')
        F.write_bigwig(out, regions)
        bw = pyBigWig.open(out)
        assert bw.intervals('chr1') == ((0, 1000, 1.0), (1000, 2000, 2.0))
        bw.close()


# ---------------------------------------------------------------------------
# sort_natural_sam
# ---------------------------------------------------------------------------

UNSORTED = ['r10', 'r2', 'r1', 'r1', 'a9']
SORTED = ['a9', 'r1', 'r1', 'r2', 'r10']


class TestSortNaturalSam:
    def test_pysam_output_file(self, tmp_path):
        sam = write_sam(tmp_path / 'in.sam', UNSORTED, header=HEADER.replace('queryname', 'unsorted'))
        out = str(tmp_path / 'out.bam')
        assert F.sort_natural_sam(sam, out, sambamba=False) == out
        assert read_names(out) == SORTED
        assert read_names(sam) == UNSORTED

    def test_pysam_replace_input(self, tmp_path):
        sam = write_sam(tmp_path / 'in.sam', UNSORTED)
        assert F.sort_natural_sam(sam, sambamba=False) == sam
        assert read_names(sam) == SORTED
        assert not [f for f in os.listdir(str(tmp_path)) if f != 'in.sam']

    def test_failing_sambamba_bam(self, tmp_path):
        fake = tmp_path / 'fakesambamba'
        fake.write_text('#!/bin/sh\nexit 1\n')
        fake.chmod(0o755)
        sam = write_sam(tmp_path / 'in.sam', UNSORTED)
        bam = str(tmp_path / 'in.bam')
        pysam.view('-b', '-o', bam, sam, catch_stdout=False)
        assert F.sort_natural_sam(bam, sambamba=True, _sambamba_path=str(fake)) == bam
        assert read_names(bam) == SORTED
        assert sorted(os.listdir(str(tmp_path))) == ['fakesambamba', 'in.bam', 'in.sam']

    def test_failing_sort_keeps_input(self, tmp_path):
        bad = tmp_path / 'in.bam'
        bad.write_bytes(b'not a bam file')
        with pytest.raises(Exception):
            F.sort_natural_sam(str(bad), sambamba=False)
        assert bad.read_bytes() == b'not a bam file'
        assert os.listdir(str(tmp_path)) == ['in.bam']

    def test_is_bam(self, tmp_path):
        sam = write_sam(tmp_path / 'in.sam', UNSORTED)
        bam = str(tmp_path / 'in.bam')
        pysam.view('-b', '-o', bam, sam, catch_stdout=False)
        gz = tmp_path / 'x.gz'
        with gzip.open(str(gz), 'wb') as f:
            f.write(b'hello')
        assert F._is_bam(bam)
        assert not F._is_bam(sam)
        assert not F._is_bam(str(gz))
        assert not F._is_bam(str(tmp_path / 'missing.bam'))

    def test_missing_sambamba_falls_back(self, tmp_path):
        sam = write_sam(tmp_path / 'in.sam', UNSORTED)
        out = str(tmp_path / 'out.sam')
        F.sort_natural_sam(sam, out, sambamba=True, _sambamba_path=str(tmp_path / 'nope'))
        assert read_names(out) == SORTED

    @pytest.mark.skipif(SAMBAMBA is None, reason='sambamba not installed')
    def test_sambamba(self, tmp_path):
        sam = write_sam(tmp_path / 'in.sam', UNSORTED)
        bam = str(tmp_path / 'in.bam')
        pysam.view('-b', '-o', bam, sam, catch_stdout=False)
        out = str(tmp_path / 'out.bam')
        F.sort_natural_sam(bam, out, sambamba=True, threads=2)
        assert read_names(out) == SORTED
        assert F.sort_natural_sam(bam, sambamba=True) == bam
        assert read_names(bam) == SORTED

    # Regression TOOL-1: a failing sambamba replaces the input with an empty file (no fallback)
    def test_failing_sambamba_keeps_input(self, tmp_path):
        fake = tmp_path / 'fakesambamba'
        fake.write_text('#!/bin/sh\nexit 1\n')
        fake.chmod(0o755)
        sam = write_sam(tmp_path / 'in.sam', UNSORTED)
        size = os.path.getsize(sam)
        try:
            F.sort_natural_sam(sam, sambamba=True, _sambamba_path=str(fake))
        except Exception:
            pass
        assert os.path.getsize(sam) >= size
        assert sorted(read_names(sam)) == sorted(UNSORTED)

    # Regression TOOL-1: a failing sambamba does not fall back to samtools as logged
    def test_failing_sambamba_falls_back(self, tmp_path):
        fake = tmp_path / 'fakesambamba'
        fake.write_text('#!/bin/sh\nexit 1\n')
        fake.chmod(0o755)
        sam = write_sam(tmp_path / 'in.sam', UNSORTED)
        out = str(tmp_path / 'out.sam')
        F.sort_natural_sam(sam, out, sambamba=True, _sambamba_path=str(fake))
        assert read_names(out) == SORTED

    @pytest.mark.skipif(SAMBAMBA is None, reason='sambamba not installed')
    # Regression TOOL-1: sambamba cannot read SAM: the default in-place sort empties a SAM input
    def test_sambamba_sam_input_in_place(self, tmp_path):
        sam = write_sam(tmp_path / 'in.sam', UNSORTED)
        F.sort_natural_sam(sam, sambamba=True)
        assert read_names(sam) == SORTED

    @pytest.mark.skipif(SAMBAMBA is None, reason='sambamba not installed')
    # Regression TOOL-1: sambamba cannot read SAM: no output file, no error
    def test_sambamba_sam_input_output_file(self, tmp_path):
        sam = write_sam(tmp_path / 'in.sam', UNSORTED)
        out = str(tmp_path / 'out.sam')
        F.sort_natural_sam(sam, out, sambamba=True)
        assert read_names(out) == SORTED
