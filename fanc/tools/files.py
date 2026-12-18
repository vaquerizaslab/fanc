import gzip
import itertools
import queue
import logging
import os.path
import pyBigWig
import random
import shutil
import string
import subprocess
import sys
import tempfile
import threading
from collections import defaultdict

import numpy as np
import pysam
import tables as t
from Bio import SeqIO
from future.utils import string_types

from .general import mkdir, which
from .sambam import natural_cmp


# configure logging
logger = logging.getLogger(__name__)


def get_number_of_lines(file_name):
    with open(file_name, 'r') as f:
        return sum(1 for _ in f)


def tmp_file_name(tmpdir, prefix='tmp_fanc', extension='.h5'):
    with tempfile.NamedTemporaryFile('w', prefix=prefix, dir=tmpdir, suffix=extension) as f:
        name = f.name
    return name


def random_name(length=6):
    return ''.join(random.SystemRandom().choice(string.ascii_uppercase + string.digits) for _ in range(length))


def create_or_open_pytables_file(file_name=None, mode='a'):
    in_memory = False
    if file_name is None:
        file_name = random_name()
        in_memory = True
    
    # check if already is pytables File
    if isinstance(file_name, t.file.File):
        return file_name
    
    # check if is existing
    if mode == 'a' and os.path.isfile(file_name):
        try:
            f = t.open_file(file_name, "r", chunk_cache_size=270536704, chunk_cache_nelmts=2084)
            f.close()
        except t.HDF5ExtError:
            raise ValueError("File {} exists and is not an HDF5 file".format(file_name))
    
    if in_memory:
        return t.open_file(file_name, mode, driver="H5FD_CORE", driver_core_backing_store=0)
    else:
        # 256Mb cache
        return t.open_file(file_name, mode, chunk_cache_size=270536704, chunk_cache_nelmts=2084)


def is_sambam_file(file_name):
    file_name = os.path.expanduser(file_name)
    if not os.path.isfile(file_name):
        return False
    
    try:
        sb = pysam.AlignmentFile(file_name, 'rb')
        sb.close()
    except (ValueError, IOError):
        return False
    return True


def is_fasta_file(file_name):
    file_name = os.path.expanduser(file_name)
    if not os.path.isfile(file_name):
        return False

    try:
        is_fasta = True
        open_ = gzip.open if file_name.endswith('.gz') or file_name.endswith('.gzip') else open

        with open_(file_name, 'rt') as f:
            fastas = SeqIO.parse(f, 'fasta')

            try:
                next(fastas)
            except StopIteration:
                is_fasta = False
    except Exception:
        return False
        
    return is_fasta 
        

def copy_or_expand(input_file, output_file=None):
    # copy file if required
    input_path = os.path.expanduser(input_file)
    if output_file:
        output_path = os.path.expanduser(output_file)
        shutil.copy(input_path, output_path)
        if os.path.isdir(output_path):
            input_path = "%s/%s" % (output_path, os.path.basename(input_path))
        else:
            input_path = output_path
    return input_path


def read_chromosome_sizes(file_name):
    chrom_sizes = {}
    with open(os.path.expanduser(file_name), 'r') as chrom_sizes_file:
        for line in chrom_sizes_file:
            line = line.rstrip()
            if line != '':
                chromosome, chromosome_length = line.split("\t")
                chrom_sizes[chromosome] = int(chromosome_length)
    return chrom_sizes


def fastq_reader(file_name):
    """
    Return appropriate 'open' method by filename extension.

    :param file_name: Filename of the FASTQ or gzipped FASTQ
                      file.
    :return: gzip.open for '.gz' and '.gzip' files, 'os.open'
             otherwise.
    """
    input_extension = os.path.splitext(file_name)[1]
    if input_extension == ".gz" or input_extension == ".gzip":
        return gzip.open
    return open


def gzip_splitext(file_name):
    basepath, extension = os.path.splitext(file_name)
    if extension == '.gz' or extension == '.gzip':
        basepath, extension2 = os.path.splitext(basepath)
        extension = extension2 + extension
    return basepath, extension


# split FASTQ chunks are temporary: fast compression
_SPLIT_FASTQ_COMPRESSLEVEL = 1


def _fastq_chunk_writer(extension):
    if extension.endswith('.gz') or extension.endswith('.gzip'):
        return lambda name: gzip.open(name, 'wb', compresslevel=_SPLIT_FASTQ_COMPRESSLEVEL)
    return lambda name: open(name, 'wb')


def _split_fastq_worker(fastq_file, output_folder, chunk_size=10000000, unzip=False, q=None):
    fastq_file = os.path.expanduser(fastq_file)
    output_folder = mkdir(output_folder)

    basepath, extension = gzip_splitext(fastq_file)
    basename = os.path.basename(basepath)

    fastq_open = fastq_reader(fastq_file)
    if unzip:
        extension = '.fastq'
    fastq_write = _fastq_chunk_writer(extension)

    with fastq_open(fastq_file, 'rb') as fastq:
        current_chunk_number = 0
        current_chunk_size = 0
        current_file_name = os.path.join(output_folder, '{}_{}{}'.format(current_chunk_number,
                                                                         basename, extension))
        current_split_file = fastq_write(current_file_name)
        try:
            for i, line in enumerate(fastq):
                if i % 4 == 0:
                    if current_chunk_size >= chunk_size:
                        current_split_file.close()
                        q.put(current_file_name)
                        current_chunk_size = 0
                        current_chunk_number += 1
                        current_file_name = os.path.join(output_folder, '{}_{}{}'.format(current_chunk_number,
                                                                                         basename, extension))
                        current_split_file = fastq_write(current_file_name)
                    current_chunk_size += 1
                current_split_file.write(line)
        finally:
            current_split_file.close()
    q.put(current_file_name)
    q.put(None)


def _split_fastq_pair_worker(fastq_pair, output_folder, chunk_size=10000000, unzip=False, q=None):
    fastq_file_1 = os.path.expanduser(fastq_pair[0])
    fastq_file_2 = os.path.expanduser(fastq_pair[1])
    output_folder = mkdir(output_folder)

    basepath_1, extension_1 = gzip_splitext(fastq_file_1)
    basename_1 = os.path.basename(basepath_1)

    basepath_2, extension_2 = gzip_splitext(fastq_file_2)
    basename_2 = os.path.basename(basepath_2)

    # mates with the same file name (in different folders) need distinct chunk names
    if basename_1 == basename_2:
        basename_1 += '_1'
        basename_2 += '_2'

    fastq_open_1 = fastq_reader(fastq_file_1)
    fastq_open_2 = fastq_reader(fastq_file_2)

    if unzip:
        extension_1 = '.fastq'
        extension_2 = '.fastq'

    fastq_write_1 = _fastq_chunk_writer(extension_1)
    fastq_write_2 = _fastq_chunk_writer(extension_2)

    def chunk_names(n):
        return (os.path.join(output_folder, '{}_{}{}'.format(n, basename_1, extension_1)),
                os.path.join(output_folder, '{}_{}{}'.format(n, basename_2, extension_2)))

    with fastq_open_1(fastq_file_1, 'rb') as fastq_1:
        with fastq_open_2(fastq_file_2, 'rb') as fastq_2:
            current_chunk_number = 0
            current_chunk_size = 0
            current_file_name_1, current_file_name_2 = chunk_names(current_chunk_number)
            current_split_file_1 = fastq_write_1(current_file_name_1)
            current_split_file_2 = fastq_write_2(current_file_name_2)
            try:
                for i, (line_1, line_2) in enumerate(itertools.zip_longest(fastq_1, fastq_2)):
                    if line_1 is None or line_2 is None:
                        raise ValueError("FASTQ files {} and {} have a different number of "
                                         "lines!".format(fastq_file_1, fastq_file_2))
                    if i % 4 == 0:
                        if current_chunk_size >= chunk_size:
                            current_split_file_1.close()
                            current_split_file_2.close()
                            q.put((current_file_name_1, current_file_name_2))
                            current_chunk_size = 0
                            current_chunk_number += 1
                            current_file_name_1, current_file_name_2 = chunk_names(current_chunk_number)
                            current_split_file_1 = fastq_write_1(current_file_name_1)
                            current_split_file_2 = fastq_write_2(current_file_name_2)
                        current_chunk_size += 1
                    current_split_file_1.write(line_1)
                    current_split_file_2.write(line_2)
            finally:
                current_split_file_1.close()
                current_split_file_2.close()
    q.put((current_file_name_1, current_file_name_2))
    q.put(None)


class _SplitError(object):
    def __init__(self, exception):
        self.exception = exception


def split_fastq(fastq_file, output_folder, chunk_size=10000000, parallel=True, unzip=False):
    """
    Split a FASTQ file (or a pair of FASTQ files) into chunks.

    :param fastq_file: Path to FASTQ file (may be gzipped), or tuple/list of
                       two paths (mates)
    :param output_folder: Output folder for the chunk files
    :param chunk_size: Number of reads per chunk
    :param parallel: Split in a thread while chunks are being consumed
    :param unzip: Write uncompressed chunks
    :return: iterator over chunk file names (tuples of two names for pairs)
    """
    if isinstance(fastq_file, string_types):
        _worker = _split_fastq_worker
    else:
        if len(fastq_file) != 2:
            raise ValueError("Need exactly two FASTQ files for pairs, got {}".format(len(fastq_file)))
        _worker = _split_fastq_pair_worker

    q = queue.Queue()

    def _run():
        try:
            _worker(fastq_file, output_folder, chunk_size=chunk_size, q=q, unzip=unzip)
        except BaseException as e:
            q.put(_SplitError(e))

    t = None
    if parallel:
        t = threading.Thread(target=_run)
        t.daemon = True
        t.start()
    else:
        _run()

    while True:
        file_name = q.get()
        if file_name is None:
            break
        if isinstance(file_name, _SplitError):
            if t is not None:
                t.join()
            raise file_name.exception
        yield file_name

    if parallel:
        t.join()


def split_sam(sam_file, output_folder, chunk_size=5000000):
    sam_file = os.path.expanduser(sam_file)
    output_folder = mkdir(output_folder)

    basepath, extension = gzip_splitext(sam_file)
    basename = os.path.basename(basepath)

    split_files = []
    with pysam.AlignmentFile(sam_file) as sambam:
        mode = 'wb' if os.path.splitext(sam_file)[1] == '.bam' else 'wh'

        current_chunk_number = 0
        current_chunk_size = 0
        current_file_name = os.path.join(output_folder, '{}_{}{}'.format(current_chunk_number,
                                                                         basename, extension))
        split_files.append(current_file_name)
        current_split_file = pysam.AlignmentFile(current_file_name, mode, template=sambam)
        for i, alignment in enumerate(sambam):
            if current_chunk_size >= chunk_size:
                current_split_file.close()
                current_chunk_size = 0
                current_chunk_number += 1
                current_file_name = os.path.join(output_folder, '{}_{}{}'.format(current_chunk_number,
                                                                                 basename, extension))
                split_files.append(current_file_name)
                current_split_file = pysam.AlignmentFile(current_file_name, mode, template=sambam)
            current_chunk_size += 1
            current_split_file.write(alignment)
    current_split_file.close()

    return split_files


def merge_sam(input_sams, output_sam, tmp=None):
    output_sam = os.path.expanduser(output_sam)
    first_sam = os.path.expanduser(input_sams[0])

    # tmp: True for a new temporary directory, or the path of a directory in
    # which one is created. Only that new directory is removed afterwards.
    if tmp is not None:
        if isinstance(tmp, string_types):
            tmp = tempfile.mkdtemp(dir=os.path.expanduser(tmp))
        elif tmp:
            tmp = tempfile.mkdtemp()

        if tmp:
            logger.info("Working from tmp dir {}".format(tmp))

    try:
        with pysam.AlignmentFile(first_sam) as fs:
            mode = 'wb' if os.path.splitext(output_sam)[1] == '.bam' else 'wh'
            with pysam.AlignmentFile(output_sam, mode, template=fs) as o:
                for input_sam in input_sams:
                    input_sam = os.path.expanduser(input_sam)
                    if tmp:
                        shutil.copy(input_sam, tmp)
                        input_sam = os.path.join(tmp, os.path.basename(input_sam))
                        logger.info("Copied input SAM to {}".format(input_sam))
                    with pysam.AlignmentFile(input_sam) as r:
                        for alignment in r:
                            o.write(alignment)
                    if tmp:
                        os.remove(input_sam)
    finally:
        if tmp:
            shutil.rmtree(tmp)
    return output_sam


def reads_with_same_qname(iterator, last_read=None):
    """
    Collect consecutive alignments with the same read name.

    :param iterator: iterator over :class:`~pysam.AlignedSegment`
    :param last_read: first alignment of the group, if already read
                      from the iterator
    :return: tuple (read name as bytes, list of mapped alignments,
             first alignment of the next group or None at the end)
    :raises StopIteration: if there are no more alignments
    """
    if last_read is not None:
        read = last_read
    else:
        read = next(iterator)
    qname = read.qname.encode('utf-8')

    reads = []
    next_read = read
    try:
        while natural_cmp(next_read.qname.encode('utf-8'), qname) == 0:
            if not next_read.is_unmapped:
                reads.append(next_read)
            next_read = next(iterator)
    except StopIteration:
        next_read = None

    return qname, reads, next_read


def _qname_groups(iterator):
    """Iterate over (read name, mapped alignments) of consecutive groups."""
    last_read = None
    while True:
        try:
            qname, reads, last_read = reads_with_same_qname(iterator, last_read=last_read)
        except StopIteration:
            return
        yield qname, reads
        if last_read is None:
            return


def split_sam_pairs(sam_file_1, sam_file_2, output_prefix,
                    chunk_size=10000000, check_sorted=True):
    """
    Form mate pairs and write them into separate chunks of predefined size.

    :param sam_file_1: Path to SAM/BAM file or :class:`~pysam.AlignmentFile`
    :param sam_file_2: Path to SAM/BAM file or :class:`~pysam.AlignmentFile`
    :param output_prefix: prefix str that will form the output files of the form
                          <output_prefix>_<n>.sam
    :param check_sorted: If True, will raise an Exception if SAM/BAM files are not
                         sorted by read name
    :param chunk_size: Number of read pairs per chunk
    :return: iterator over tuples with path to chunk output file, valid read pairs,
             unmappable read pairs (read names without a mapped alignment in
             both files)
    """
    logger.debug("Chunk size: {}".format(chunk_size))
    opened = []
    if isinstance(sam_file_1, pysam.AlignmentFile):
        sam1 = sam_file_1
    else:
        sam1 = pysam.AlignmentFile(sam_file_1)
        opened.append(sam1)

    if isinstance(sam_file_2, pysam.AlignmentFile):
        sam2 = sam_file_2
    else:
        sam2 = pysam.AlignmentFile(sam_file_2)
        opened.append(sam2)

    def groups(sam, label):
        previous = None
        for qname, reads in _qname_groups(iter(sam)):
            if check_sorted and previous is not None and natural_cmp(previous, qname) > 0:
                raise ValueError("{} SAM file is not sorted by "
                                 "read name (samtools sort -n)! Read names:"
                                 "{} and {}".format(label, previous, qname))
            previous = qname
            yield qname, reads

    output_counter = 0
    output_base = output_prefix + "_{}.sam"
    output_file_name = output_base.format(output_counter)
    output_file = open(output_file_name, 'w')
    output_file.write(str(sam1.header))

    unmappable = 0
    total = 0
    try:
        groups1 = groups(sam1, 'First')
        groups2 = groups(sam2, 'Second')
        group1 = next(groups1, None)
        group2 = next(groups2, None)

        while group1 is not None and group2 is not None:
            qname1, reads1 = group1
            qname2, reads2 = group2
            cmp = natural_cmp(qname1, qname2)
            if cmp == 0:  # read name identical
                # both mates need at least one mapped alignment, otherwise
                # alignments of a single mate would be paired with each other
                if len(reads1) > 0 and len(reads2) > 0:
                    total += 1
                    # mates are mapped separately, so mark which mate each
                    # alignment belongs to (needed to resolve chimeric reads)
                    for read in reads1:
                        read.flag = (read.flag | 0x40) & ~0x80
                        output_file.write(read.to_string() + '\n')
                    for read in reads2:
                        read.flag = (read.flag | 0x80) & ~0x40
                        output_file.write(read.to_string() + '\n')
                else:
                    unmappable += 1

                if total >= chunk_size:
                    output_file.close()
                    yield output_file_name, total, unmappable
                    output_counter += 1
                    output_file_name = output_base.format(output_counter)
                    output_file = open(output_file_name, 'w')
                    output_file.write(str(sam1.header))
                    total = 0
                    unmappable = 0

                group1 = next(groups1, None)
                group2 = next(groups2, None)
            elif cmp < 0:  # first pointer behind: no mate in the second file
                unmappable += 1
                group1 = next(groups1, None)
            else:  # second pointer behind: no mate in the first file
                unmappable += 1
                group2 = next(groups2, None)

        # reads left in one of the files have no mate
        while group1 is not None:
            unmappable += 1
            group1 = next(groups1, None)
        while group2 is not None:
            unmappable += 1
            group2 = next(groups2, None)
    finally:
        output_file.close()
        for f in opened:
            f.close()

    # not in 'finally': yielding there breaks closing the generator early and
    # would hand out the last chunk even after an error
    if total == 0 and unmappable == 0 and output_counter > 0:
        # the previous chunk was exactly full
        os.remove(output_file_name)
    else:
        yield output_file_name, total, unmappable


def _bed_line(region, **kwargs):
    # FAN-C regions are 1-based and closed, BED is 0-based and half-open
    # (GenomicRegion.as_bed_line writes the start unchanged)
    fields = region.as_bed_line(**kwargs).split('\t')
    fields[1] = str(int(region.start) - 1)
    return '\t'.join(fields)


def _gff_line(region, **kwargs):
    # FAN-C regions and GFF are both 1-based and closed
    # (GenomicRegion.as_gff_line writes start + 1)
    fields = region.as_gff_line(**kwargs).split('\t')
    fields[3] = str(int(region.start))
    return '\t'.join(fields)


def write_bed(file_name, regions, mode='w', **kwargs):
    """
    Write FAN-C regions (1-based, closed intervals) to a BED file
    (0-based, half-open intervals).

    :param file_name: Output path, '-' for stdout, or an open file
    :param regions: iterable of :class:`~genomic_regions.GenomicRegion`
    :param mode: File mode
    :param kwargs: Passed to :func:`~genomic_regions.GenomicRegion.as_bed_line`
    """
    if file_name == '-':
        bed_file = sys.stdout
        must_close = False
    elif hasattr(file_name, 'write'):
        must_close = False
        bed_file = file_name
    else:
        bed_file = open(file_name, mode)
        must_close = True

    try:
        for region in regions:
            bed_file.write(_bed_line(region, **kwargs) + '\n')
    finally:
        if must_close:
            bed_file.close()
        else:
            bed_file.flush()

    return file_name


def write_gff(file_name, regions, mode='w', **kwargs):
    """
    Write FAN-C regions (1-based, closed intervals) to a GFF file.

    :param file_name: Output path, '-' for stdout, or an open file
    :param regions: iterable of :class:`~genomic_regions.GenomicRegion`
    :param mode: File mode
    :param kwargs: Passed to :func:`~genomic_regions.GenomicRegion.as_gff_line`
    """
    if file_name == '-':
        gff_file = sys.stdout
        must_close = False
    elif hasattr(file_name, 'write'):
        must_close = False
        gff_file = file_name
    else:
        gff_file = open(file_name, mode)
        must_close = True

    try:
        for region in regions:
            gff_file.write(_gff_line(region, **kwargs) + '\n')
    finally:
        if must_close:
            gff_file.close()
        else:
            gff_file.flush()

    return file_name


def write_bigwig(file_name, regions, mode='w', score_field='score'):
    """
    Write region scores to a BigWig file.

    Chromosomes appear in the order of their first region, intervals are
    sorted by start, and each chromosome length is the largest region end.
    Regions without the score field get NaN.

    :param file_name: Output path
    :param regions: iterable of :class:`~genomic_regions.GenomicRegion`
                    (1-based, closed intervals)
    :param mode: File mode
    :param score_field: Region attribute holding the value
    """
    logger.debug("Writing output...")

    chromosome_order = dict()
    chromosome_lengths = defaultdict(int)
    intervals = []
    for region in regions:
        chromosome = region.chromosome
        if isinstance(chromosome, bytes):
            chromosome = chromosome.decode()
        elif not isinstance(chromosome, str):
            chromosome = str(chromosome)

        if chromosome not in chromosome_order:
            chromosome_order[chromosome] = len(chromosome_order)
        chromosome_lengths[chromosome] = max(chromosome_lengths[chromosome], int(region.end))

        try:
            score = float(getattr(region, score_field))
        except (AttributeError, TypeError):
            score = np.nan
        intervals.append((chromosome_order[chromosome], int(region.start) - 1, int(region.end),
                          chromosome, score))

    if len(intervals) == 0:
        raise ValueError("No regions to write to {}".format(file_name))
    intervals.sort(key=lambda x: (x[0], x[1], x[2]))

    bw = pyBigWig.open(file_name, mode)
    try:
        bw.addHeader([(chromosome, chromosome_lengths[chromosome]) for chromosome in chromosome_order])
        bw.addEntries([i[3] for i in intervals], [i[1] for i in intervals],
                      ends=[i[2] for i in intervals], values=[i[4] for i in intervals])
    finally:
        bw.close()
    return file_name


def _is_bam(file_name):
    """True if the file is BAM (BGZF-compressed with the BAM magic)."""
    try:
        with gzip.open(file_name, 'rb') as f:
            return f.read(4) == b'BAM\x01'
    except (OSError, EOFError):
        return False


def sort_natural_sam(sam_file, output_file=None, sambamba=True, threads=1, _sambamba_path='sambamba'):
    """
    Sort a SAM/BAM file by read name (``samtools sort -n`` order).

    Uses sambamba for BAM input and output if available, otherwise (and if
    sambamba fails) samtools via pysam. The result is written to a temporary
    file next to the destination and only moved into place if sorting
    succeeded, so the input is never replaced by a partial or empty file.

    :param sam_file: Path to SAM/BAM file
    :param output_file: Output path. If None, the input file is replaced by
                        the sorted file
    :param sambamba: Use sambamba if possible
    :param threads: Number of sorting threads
    :return: path to the sorted file
    """
    sam_file = os.path.expanduser(sam_file)
    replace_input = output_file is None
    output_file = sam_file if replace_input else os.path.expanduser(output_file)
    extension = os.path.splitext(output_file)[1]

    if sambamba and which(_sambamba_path) is None:
        logger.info('Cannot find {} on this machine, falling back to samtools sort. '
                    'This is not a problem, but if you want to speed up your SAM/BAM '
                    'file sorting, install sambamba and ensure it is in your PATH!'.format(_sambamba_path))
        sambamba = False

    if sambamba and (extension.lower() != '.bam' or not _is_bam(sam_file)):
        # sambamba reads and writes BAM only
        logger.info("sambamba needs BAM input and output, using samtools sort")
        sambamba = False

    fd, tmp_output_file = tempfile.mkstemp(prefix='fanc_sort_', suffix=extension,
                                           dir=os.path.dirname(os.path.abspath(output_file)))
    os.close(fd)
    try:
        sorted_ok = False
        if sambamba:
            logger.debug("Using sambamba to sort")
            sambamba_command = [_sambamba_path, 'sort', '-N', '-t', str(threads),
                                '-o', tmp_output_file, sam_file]
            ret = subprocess.call(sambamba_command)
            if ret == 0:
                sorted_ok = True
            else:
                logger.warning("{} failed, falling back to pysam/samtools".format(_sambamba_path))

        if not sorted_ok:
            logger.debug("Using pysam to sort")
            pysam.sort('-n', '-@', str(max(0, threads - 1)), '-o', tmp_output_file, sam_file)

        if replace_input:
            logger.info("Replacing input SAM/BAM file {} with sorted version...".format(sam_file))
        shutil.move(tmp_output_file, output_file)
    finally:
        if os.path.exists(tmp_output_file):
            os.remove(tmp_output_file)

    return output_file
