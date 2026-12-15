import itertools
try:
    from itertools import izip as zip
except ImportError:
    pass
import random
import collections
import progressbar
import tables as t
import re
import os
import errno
from builtins import object
from datetime import timedelta
import timeit
import decimal
from Bio import Restriction
from Bio.Seq import reverse_complement
from future.utils import string_types
import pysam
import threading
import multiprocessing as mp
import warnings

random.seed(0)

sam_reference_consumers = {0, 2, 3, 7, 8}  # M, D, N, =, X
sam_query_consumers = {0, 1, 4, 7, 8}  # M, I, S, =, X


class Map(dict):
    """
    Dictionary whose items can also be accessed as attributes. Missing keys
    read as None.

    Example:
    m = Map({'first_name': 'Foo'}, last_name='Bar', age=99, sports=['Baz'])
    """
    def __getattr__(self, attr):
        # special names (__setstate__, __deepcopy__, ...) must not read as
        # None, or pickle and copy try to call them
        if attr.startswith('__') and attr.endswith('__'):
            raise AttributeError(attr)
        return self.get(attr)

    def __setattr__(self, key, value):
        self[key] = value

    def __delattr__(self, item):
        try:
            del self[item]
        except KeyError:
            raise AttributeError(item)


class CachedIterator(object):
    def __init__(self, it, cache_size=1):
        self.it = iter(it)
        self.current = None
        self._started = False
        self.cache = collections.deque(maxlen=cache_size)
        self.cache_offset = 0

    def __iter__(self):
        return self

    def __next__(self):
        if self.cache_offset:
            self.cache_offset -= 1
            if self.cache_offset:
                return self.cache[-self.cache_offset]
            return self.current
        current = next(self.it)  # StopIteration ends the iteration
        if self._started:
            self.cache.append(self.current)
        self._started = True
        self.current = current
        return self.current

    def prev(self):
        try:
            self.cache_offset += 1
            return self.cache[-self.cache_offset]
        except IndexError as e:
            self.cache_offset -= 1
            raise e


def ranges(i):
    for _, b in itertools.groupby(enumerate(i), lambda xy: xy[1] - xy[0]):
        b = list(b)
        yield b[0][1], b[-1][1]


def range_overlap(source_start, source_end, sink_start, sink_end):
    overlap = (max(source_start, sink_start), min(source_end, sink_end))
    if overlap[0] <= overlap[1]:
        return overlap
    return None


def bit_flags_from_int(number, base=2):
    # find largest power of 2
    exponent = -1
    while base**(1+exponent) <= number:
        exponent += 1
    
    # number does not contain any power of 2 (0)
    if exponent == -1:
        return set([])
    
    # find all powers
    bits = []
    while exponent >= 0:
        power = base**exponent
        if number - power >= 0:
            number -= power
            bits.append(exponent)
        exponent -= 1
    
    return set(bits)


def find_alignment_match_positions(alignment, longest=False):
    reference_pos = alignment.reference_start
    query_pos = 0
    reference_matches = []
    query_matches = []
    longest_match_ix = None
    longest_match_length = 0
    try:
        for operation, n in alignment.cigartuples:
            # aligned blocks: M, = and X (M blocks include mismatches, too)
            if operation == 0 or operation == 7 or operation == 8:
                match_start_ref, match_end_ref = reference_pos, reference_pos + n
                match_start_query, match_end_query = query_pos, query_pos + n
                reference_matches.append((match_start_ref, match_end_ref))
                query_matches.append((match_start_query, match_end_query))
                if longest_match_length < n:
                    longest_match_ix = len(reference_matches) - 1
                    longest_match_length = n

            if operation in sam_reference_consumers:
                reference_pos += n

            if operation in sam_query_consumers:
                query_pos += n

        if longest:
            return reference_matches[longest_match_ix], query_matches[longest_match_ix]
        else:
            return reference_matches, query_matches
    except TypeError:
        if alignment.is_unmapped:
            warnings.warn("Cannot extract match positions for {} because it is unmapped!".format(alignment.qname))
        else:
            warnings.warn("Cannot extract match positions for {} (unknown reason)!".format(alignment.qname))
        return (None, None), (None, None)


def distribute_integer(value, divisor, _shuffle=True):
    a = [int(value/divisor)] * divisor
    remaining = value - sum(a)
    i = 0
    while remaining:
        a[i] += 1
        i += 1
        remaining -= 1
    if _shuffle:
        random.shuffle(a)
    return a


def create_col_index(col):
    """
    Create index for Pytables column in a
    safe manner.
    If index already exists, does nothing.
    If index is corrupt, recreates index.
    """
    try:
        col.create_index()
    except ValueError:
        # Index exists
        pass
    except t.NodeError:
        col.remove_index()
        col.create_index()


def to_slice(l):
    if len(l) == 0:
        return slice(0, 0)
    if len(l) == 1:
        return slice(l[0], l[0]+1)

    d = l[1] - l[0]
    if d == 0:
        raise ValueError("Repeated elements, cannot make slice")
    for i in range(len(l)-1):
        if l[i+1] - l[i] != d:
            raise ValueError("Step size between elements varies, cannot make slice")
    stop = l[-1] + (1 if d > 0 else -1)
    if stop < 0:
        stop = None  # descending to index 0
    return slice(l[0], stop, d)


def mkdir(*dir_name):
    dir_name = os.path.expanduser(os.path.join(*dir_name))

    # raises FileExistsError if dir_name exists, but is not a directory
    os.makedirs(dir_name, exist_ok=True)

    if not dir_name.endswith('/'):
        dir_name += '/'

    return dir_name


def which(program):
    """
    Check if executable exists in PATH
    :param program: executable name or path to executable
    :return: full path if found, None if not
    """
    import os

    def is_exe(fpath):
        return os.path.isfile(fpath) and os.access(fpath, os.X_OK)

    fpath, fname = os.path.split(program)
    if fpath:
        if is_exe(program):
            return program
    else:
        for path in os.environ.get("PATH", os.defpath).split(os.pathsep):
            path = path.strip('"')
            exe_file = os.path.join(path, program)
            if is_exe(exe_file):
                return exe_file

    return None


_HUMAN_SUFFIXES = ['', 'k', 'M', 'G', 'T', 'P', 'E', 'Z', 'Y']


def human_format(num, precision=2, lowercase=False):
    """
    Format a number as a string, suffixing letter for 1000 (k), 1000000 (M), ...

    The number is rounded half up to ``precision`` decimals after choosing the
    suffix, and the suffix is increased if rounding reaches 1000
    (999999 -> '1M').

    :param num: any number
    :param precision: maximum number of positions after decimal point
    :param lowercase: return lowercase suffix letters if True
    :return: string representing the number
    """
    value = decimal.Decimal(str(num))
    with decimal.localcontext() as context:
        # enough digits to quantize large numbers without InvalidOperation
        context.prec = max(28, value.adjusted() + precision + 10)
        quantum = decimal.Decimal(1).scaleb(-precision)
        magnitude = 0
        rounded = value.quantize(quantum, rounding=decimal.ROUND_HALF_UP)
        while abs(rounded) >= 1000 and magnitude < len(_HUMAN_SUFFIXES) - 1:
            magnitude += 1
            value = value.scaleb(-3)
            rounded = value.quantize(quantum, rounding=decimal.ROUND_HALF_UP)
        if rounded == 0:
            rounded = decimal.Decimal(0)
        num_str = '{}{}'.format(format(rounded.normalize(), 'f'), _HUMAN_SUFFIXES[magnitude])
    return num_str if not lowercase else num_str.lower()


_STR_TO_INT_MULTIPLIERS = {
    'gb': 1000000000,
    'mb': 1000000,
    'kb': 1000,
    'bp': 1,
    'g': 1000000000,
    'm': 1000000,
    'k': 1000,
    'b': 1,
}


def str_to_int(num_string, decimal_separator='.', thousand_separator=','):
    """
    Convert a string such as '1,000', '2.5kb' or '1Mb' to an integer.

    Non-string input is returned unchanged.

    :raises ValueError: if the string cannot be converted, or if it
                        describes a fractional number ('1.5b')
    """
    try:
        num_string = num_string.replace(thousand_separator, '').lower().strip()
    except AttributeError:
        return num_string

    try:
        return int(num_string)
    except ValueError:
        i = 1 if num_string[:1] in ('-', '+') else 0
        while i < len(num_string) and (num_string[i].isdigit() or num_string[i] == decimal_separator):
            i += 1

        try:
            number = decimal.Decimal(num_string[:i].replace(decimal_separator, '.'))
            value = number * _STR_TO_INT_MULTIPLIERS[num_string[i:]]
        except (KeyError, ValueError, decimal.InvalidOperation):
            raise ValueError("Cannot convert '{}' to integer!".format(num_string))

        if value != value.to_integral_value():
            raise ValueError("'{}' is not a whole number!".format(num_string))
        return int(value)


def natural_sort(l):
    def convert(text):
        return int(text) if text.isdigit() else text.lower()
    return sorted(l, key=lambda key: [convert(c) for c in re.split('([0-9]+)', key)])


def natural_cmp(pa, pb):
    """
    Compare read names like ``samtools sort -n`` (pure-Python version of
    :func:`fanc.tools.sambam.natural_cmp`, which is used for SAM files).

    Numbers are compared by value, ignoring leading zeros; /1 and /2 mate
    suffixes are ignored if both names have one.
    """
    if len(pa) > 1 and len(pb) > 1 and pa[-2] == '/' == pb[-2]:
        pa = pa[:-2]
        pb = pb[:-2]

    def isdigit(s, k):
        return k < len(s) and s[k] in '0123456789'

    i = j = 0
    while i < len(pa) and j < len(pb):
        if not isdigit(pa, i) or not isdigit(pb, j):
            if pa[i] != pb[j]:
                return -1 if pa[i] < pb[j] else 1
            i += 1
            j += 1
        else:
            while i < len(pa) and pa[i] == '0':
                i += 1
            while j < len(pb) and pb[j] == '0':
                j += 1
            while isdigit(pa, i) and isdigit(pb, j) and pa[i] == pb[j]:
                i += 1
                j += 1
            diff = 0
            if isdigit(pa, i) and isdigit(pb, j):
                diff = -1 if pa[i] < pb[j] else 1
            while isdigit(pa, i) and isdigit(pb, j):
                i += 1
                j += 1
            if isdigit(pa, i):
                return 1
            if isdigit(pb, j):
                return -1
            if diff:
                return diff
    return 1 if i < len(pa) else -1 if j < len(pb) else 0


_IUPAC_REGEX = {
    'N': '[ACGT]', 'R': '[AG]', 'Y': '[CT]', 'S': '[CG]', 'W': '[AT]', 'K': '[GT]',
    'M': '[AC]', 'B': '[CGT]', 'D': '[AGT]', 'H': '[ACT]', 'V': '[ACG]',
}


def _iupac_to_regex(sequence):
    return ''.join(_IUPAC_REGEX.get(c, c) for c in sequence.upper())


def ligation_site_pattern(restriction_enzyme):
    """
    Regular expressions for the ligation junction of a restriction enzyme.

    The junction is the sequence formed when two cut ends are ligated after
    Hi-C end processing: for 5' overhangs the filled-in overhang appears
    twice (HindIII A^AGCT_T: AAGCT|AGCTT), blunt ends give the site
    (AluI AG^CT: AG|CT), and 3' overhangs, which are not filled in, give the
    religated site (NlaIII CATG^: CATG|).

    :param restriction_enzyme: Enzyme name (Bio.Restriction, case-sensitive),
                               a Bio.Restriction enzyme, or a cut pattern such
                               as 'A^AGCT_T' ('^': cut in the top strand,
                               '_': cut in the bottom strand; without '_',
                               the site is assumed to be palindromic)
    :return: tuple (forward regex, split position in forward match,
             reverse complement regex, split position in reverse match)
    """
    if isinstance(restriction_enzyme, string_types):
        if "^" in restriction_enzyme:
            cut_pattern = restriction_enzyme
        else:
            cut_pattern = getattr(Restriction, restriction_enzyme).elucidate()
    else:
        cut_pattern = restriction_enzyme.elucidate()

    site = []
    top_cut = bottom_cut = None
    for character in cut_pattern:
        if character == '^':
            top_cut = len(site)
        elif character == '_':
            bottom_cut = len(site)
        else:
            site.append(character)
    site = "".join(site)
    if top_cut is None:
        raise ValueError("Cut pattern {} has no top strand cut ('^')".format(cut_pattern))
    if bottom_cut is None:
        bottom_cut = len(site) - top_cut

    if top_cut <= bottom_cut:
        # 5' overhang (filled in) or blunt end
        forward = site[:bottom_cut] + site[top_cut:]
        split = bottom_cut
    else:
        # 3' overhang: sticky ends religate the site
        forward = site
        split = top_cut

    reverse = reverse_complement(forward)
    return _iupac_to_regex(forward), split, _iupac_to_regex(reverse), len(forward) - split


def split_at_ligation_junction(sequence, pattern):
    """
    Split a read sequence at predicted ligation junctions.

    :param sequence: read sequence (str or bytes)
    :param pattern: enzyme name, pattern tuple from
                    :func:`ligation_site_pattern`, or a list of either
    :return: list of sub-sequences (concatenated, they give the sequence)
    """
    patterns = []
    if isinstance(pattern, string_types):
        patterns.append(ligation_site_pattern(pattern))
    elif isinstance(pattern, tuple) or isinstance(pattern, list):
        if (isinstance(pattern, tuple) and len(pattern) == 4 and
                isinstance(pattern[1], int) and isinstance(pattern[3], int)):
            patterns.append(pattern)
        else:
            for p in pattern:
                if isinstance(p, tuple) and len(p) == 4:
                    patterns.append(p)
                else:
                    patterns.append(ligation_site_pattern(p))

    if isinstance(sequence, bytes):
        sequence = sequence.decode()

    hits = set()
    for pattern in patterns:
        forward, lf, reverse, lr = pattern
        for m in re.finditer(forward, sequence, re.IGNORECASE):
            hits.add(m.start() + lf)

        if forward != reverse:
            for m in re.finditer(reverse, sequence, re.IGNORECASE):
                hits.add(m.start() + lr)

    # unique positions inside the sequence: no empty sub-sequences
    sub_sequences = []
    previous_hit = 0
    for hit in sorted(hits):
        if 0 < hit < len(sequence):
            sub_sequences.append(sequence[previous_hit:hit])
            previous_hit = hit
    sub_sequences.append(sequence[previous_hit:])

    return sub_sequences


def add_dict(x, y):
    return {k: x.get(k, 0) + y.get(k, 0) for k in set(x) | set(y)}


class RareUpdateProgressBar(progressbar.ProgressBar):
    def __init__(self, min_value=0, max_value=None, widgets=None,
                 left_justify=True, initial_value=0, poll_interval=None,
                 percent_update_interval=1, silent=False, prefix=None,
                 **kwargs):
        self.manual_poll_interval = True
        if poll_interval is None:
            self.manual_poll_interval = False

        self._devnull = None
        if silent:
            self._devnull = open(os.devnull, "w")
            kwargs['fd'] = self._devnull

        if widgets is None:
            widgets = [progressbar.widgets.Percentage(), ' (', progressbar.widgets.SimpleProgress(), ') ',
                       progressbar.widgets.Bar(), ' ', progressbar.widgets.Timer(), ' ',
                       progressbar.widgets.AdaptiveETA()]

        if prefix is not None:
            widgets = [prefix + ' '] + widgets

        progressbar.ProgressBar.__init__(self, min_value=min_value, max_value=max_value, widgets=widgets,
                                         left_justify=left_justify, initial_value=initial_value,
                                         poll_interval=poll_interval, **kwargs)

        if self.max_value is not None:
            self.one_percent = self.max_value*(1.0*percent_update_interval)/100
        else:
            self.one_percent = 1

        self.silent = silent
        self.next_update = min_value

    def _needs_update(self):
        """
        Returns whether the ProgressBar should redraw the line.
        """
        if self.value > self.next_update or self.end_time:
            # next redraw one percent after the current value (not after the
            # previous threshold, which lags behind after large jumps)
            self.next_update = self.value + self.one_percent
            return True

        elif self.manual_poll_interval:
            # progressbar2 (>= 4) keeps the interval in seconds and the time of
            # the last update as a timer value
            poll_interval = self.poll_interval
            if isinstance(poll_interval, timedelta):
                poll_interval = poll_interval.total_seconds()
            last_update = getattr(self, '_last_update_timer', None)
            if last_update is None or poll_interval is None:
                return True
            return timeit.default_timer() - last_update > poll_interval
        return False

    def finish(self, *args, **kwargs):
        try:
            return progressbar.ProgressBar.finish(self, *args, **kwargs)
        finally:
            if self._devnull is not None and not self._devnull.closed:
                self._devnull.close()


def pairwise(iterable):
    "s -> (s0,s1), (s1,s2), (s2, s3), ..."
    a, b = itertools.tee(iterable)
    next(b, None)
    return zip(a, b)


def spawn_manager():
    """
    Start a :class:`multiprocessing.Manager` in a spawned server process.

    The default start method on Linux, fork, is unsafe once a library with
    background threads (such as hictkpy, used to read Cooler and Juicer
    files) has been imported: the forked process can deadlock. The worker
    pools that use the managed objects are spawned as well.
    """
    return mp.get_context('spawn').Manager()


class WorkerMonitor(object):
    """
    Counter and worker busy/idle states shared between processes.

    All state lives in the manager (the monitor is pickled into spawned
    worker processes, so plain attributes would be per-process copies).
    """
    def __init__(self, value=0, manager=None):
        if manager is None:
            manager = spawn_manager()

        self.counter_lock = manager.Lock()
        self.worker_lock = manager.Lock()
        self._value = manager.Value('i', value)
        self._worker_states = manager.dict()

    def increment(self):
        with self.counter_lock:
            self._value.value += 1

    def value(self):
        with self.counter_lock:
            return self._value.value

    def set_worker_busy(self, worker_uuid):
        with self.worker_lock:
            self._worker_states[worker_uuid] = True

    def set_worker_idle(self, worker_uuid):
        with self.worker_lock:
            self._worker_states[worker_uuid] = False

    def get_worker_state(self, worker_uuid):
        with self.worker_lock:
            return self._worker_states[worker_uuid]

    def workers_idle(self):
        with self.worker_lock:
            return not any(self._worker_states.values())


# index file suffixes of the supported mappers, in detection order
# (BWA and BWA-mem2 share .amb/.ann/.pac; Bowtie2 indexes > 4 Gbp use .bt2l)
_MAPPER_INDEX_SUFFIXES = (
    ('bwa', ('.amb', '.ann', '.bwt', '.pac', '.sa')),
    ('bwa-mem2', ('.amb', '.ann', '.bwt.2bit.64', '.pac', '.0123')),
    ('bowtie2', ('.1.bt2', '.2.bt2', '.3.bt2', '.4.bt2', '.rev.1.bt2', '.rev.2.bt2')),
    ('bowtie2', ('.1.bt2l', '.2.bt2l', '.3.bt2l', '.4.bt2l', '.rev.1.bt2l', '.rev.2.bt2l')),
)

MAPPER_TYPES = ('bowtie2', 'bwa', 'bwa-mem2')


def mapper_index(index_path, mapper_type=None):
    """
    Detect the mapper of a genome index from its files.

    :param index_path: Index prefix (a trailing '.' is ignored)
    :param mapper_type: 'bowtie2', 'bwa' or 'bwa-mem2' to only look for that
                        index type, or None to detect it (BWA, then BWA-mem2,
                        then Bowtie2 and Bowtie2 large indexes)
    :return: tuple (mapper type, list of index files), or (None, []) if no
             complete index was found
    """
    index_path = os.path.expanduser(index_path)
    if index_path.endswith('.'):
        index_path = index_path[:-1]
    for index_type, suffixes in _MAPPER_INDEX_SUFFIXES:
        if mapper_type is not None and index_type != mapper_type:
            continue
        files = [index_path + suffix for suffix in suffixes]
        if all(os.path.isfile(f) for f in files):
            return index_type, files
    return None, []


# programs that write @PG lines without mapping reads
_SAM_UTILITIES = {'samtools', 'sambamba', 'picard', 'fanc', 'fanc-map', 'gatk', 'bamutil', 'biobambam'}


def get_sam_mapper(sam_file):
    """
    Name of the program that mapped the reads in a SAM/BAM file.

    Returns the ID of the first @PG line that does not belong to a known
    post-processing tool (samtools, sambamba, Picard, ...), ignoring ID
    suffixes such as 'bwa.1'. Falls back to the first @PG ID.

    :return: str, or False if there is no @PG line or the file cannot be read
    """
    try:
        if isinstance(sam_file, pysam.AlignmentFile):
            pgs = sam_file.header.to_dict().get('PG', [])
        else:
            with pysam.AlignmentFile(sam_file) as sam:
                pgs = sam.header.to_dict().get('PG', [])
        if len(pgs) == 0:
            return False
        for pg in pgs:
            program = re.sub(r'\.\d+$', '', pg.get('PN', pg['ID']))
            if program.lower() not in _SAM_UTILITIES:
                return re.sub(r'\.\d+$', '', pg['ID'])
        return pgs[0]['ID']
    except Exception:
        return False
