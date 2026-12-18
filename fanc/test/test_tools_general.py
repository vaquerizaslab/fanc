"""
Tests for fanc/tools/general.py: small helpers (Map, ranges, string and
number formatting, natural sorting, ligation junctions, alignment match
positions), the progress bar, and the multiprocessing monitor.

Regression tests for bugs found in the tools audit carry a
``# Regression TOOL-n`` comment (see AUDIT.md, section 10).
"""
import copy
import io
import itertools
import multiprocessing as mp
import os
import pickle
import re
import warnings

import pysam
import pytest
import tables

from fanc.tools import general
from fanc.tools.general import (Map, CachedIterator, ranges, range_overlap, bit_flags_from_int,
                                find_alignment_match_positions, distribute_integer,
                                create_col_index, to_slice, mkdir, which, human_format,
                                str_to_int, natural_sort, ligation_site_pattern,
                                split_at_ligation_junction, add_dict, RareUpdateProgressBar,
                                pairwise, spawn_manager, WorkerMonitor, get_sam_mapper)


# ---------------------------------------------------------------------------
# Map
# ---------------------------------------------------------------------------

class TestMap:
    def test_init_from_dict_and_kwargs(self):
        m = Map({'first_name': 'Foo'}, last_name='Bar', age=99)
        assert m == {'first_name': 'Foo', 'last_name': 'Bar', 'age': 99}
        assert m.first_name == 'Foo'
        assert m.last_name == 'Bar'
        assert m['age'] == 99

    def test_init_from_pairs(self):
        m = Map([('x', 1)])
        assert m['x'] == 1
        assert m.x == 1

    def test_missing_attribute_is_none(self):
        assert Map().foo is None

    def test_set_attribute_and_item(self):
        m = Map()
        m.a = 1
        m['b'] = 2
        assert m == {'a': 1, 'b': 2}
        assert m.a == 1 and m.b == 2

    def test_delete_missing(self):
        m = Map()
        with pytest.raises(AttributeError):
            del m.a
        assert not hasattr(m, '__foo__')

    def test_delete(self):
        m = Map(a=1, b=2)
        del m.a
        del m['b']
        assert m == {}
        assert m.a is None
        assert m.b is None

    # Regression TOOL-20: dict.update does not refresh the attribute cache
    def test_update_refreshes_attribute(self):
        m = Map(a=1)
        m.update(a=2)
        assert m.a == 2

    # Regression TOOL-20: dict.pop leaves a stale attribute
    def test_pop_removes_attribute(self):
        m = Map(a=1)
        m.pop('a')
        assert m.a is None

    # Regression TOOL-20: del of a key set by dict.__init__ raises KeyError
    def test_delete_key_from_pairs_init(self):
        m = Map([('x', 1)])
        del m.x
        assert m == {}

    # Regression TOOL-20: __getattr__ returns None for __setstate__, unpickling calls it
    def test_pickle(self):
        m = Map(a=1)
        assert pickle.loads(pickle.dumps(m)) == m

    # Regression TOOL-20: __getattr__ returns None for __setstate__, deepcopy calls it
    def test_deepcopy(self):
        m = Map(a=[1])
        c = copy.deepcopy(m)
        assert c == m and c.a is not m.a


# ---------------------------------------------------------------------------
# CachedIterator (unused)
# ---------------------------------------------------------------------------

class TestCachedIterator:
    def test_next_and_prev(self):
        it = CachedIterator([1, 2, 3], cache_size=2)
        assert next(it) == 1
        assert next(it) == 2
        assert next(it) == 3
        assert it.prev() == 2
        assert it.prev() == 1
        assert next(it) == 2
        assert next(it) == 3

    def test_prev_beyond_cache(self):
        it = CachedIterator([1, 2, 3], cache_size=1)
        next(it)
        next(it)
        next(it)
        assert it.prev() == 2
        with pytest.raises(IndexError):
            it.prev()
        assert it.cache_offset == 1
        assert next(it) == 3

    def test_iter_returns_self(self):
        it = CachedIterator([1])
        assert iter(it) is it

    # Regression TOOL-23: __next__ returns None at the end instead of raising StopIteration
    def test_iteration_terminates(self):
        assert list(itertools.islice(CachedIterator([1, 2]), 5)) == [1, 2]

    # Regression TOOL-23: prev() after the first element returns the initial None
    def test_prev_at_start_raises(self):
        it = CachedIterator([1, 2])
        next(it)
        with pytest.raises(IndexError):
            it.prev()


# ---------------------------------------------------------------------------
# ranges, range_overlap, bit flags, distribute_integer, to_slice
# ---------------------------------------------------------------------------

class TestRanges:
    @pytest.mark.parametrize('values, expected', [
        ([], []),
        ([4], [(4, 4)]),
        ([1, 2, 3, 5, 6, 9], [(1, 3), (5, 6), (9, 9)]),
        ([0, 2, 4], [(0, 0), (2, 2), (4, 4)]),
        (range(10, 15), [(10, 14)]),
    ])
    def test_ranges(self, values, expected):
        assert list(ranges(values)) == expected

    @pytest.mark.parametrize('a, expected', [
        ((1, 10, 5, 20), (5, 10)),
        ((5, 20, 1, 10), (5, 10)),
        ((1, 10, 10, 20), (10, 10)),
        ((1, 10, 11, 20), None),
        ((1, 100, 20, 30), (20, 30)),
    ])
    def test_range_overlap(self, a, expected):
        assert range_overlap(*a) == expected

    @pytest.mark.parametrize('number', [0, 1, 2, 3, 5, 0b1011, 1024, 2 ** 20 + 7, -1])
    def test_bit_flags(self, number):
        expected = {i for i in range(32) if number > 0 and number & (1 << i)}
        assert bit_flags_from_int(number) == expected

    @pytest.mark.parametrize('value, divisor', [(7, 3), (9, 3), (0, 4), (1, 5), (100, 7)])
    def test_distribute_integer(self, value, divisor):
        parts = distribute_integer(value, divisor, _shuffle=False)
        assert len(parts) == divisor
        assert sum(parts) == value
        assert max(parts) - min(parts) <= 1
        assert parts == sorted(parts, reverse=True)
        shuffled = distribute_integer(value, divisor)
        assert sorted(shuffled) == sorted(parts)

    @pytest.mark.parametrize('values', [[], [3], [2, 5], [1, 3, 5, 7], [4, 5, 6]])
    def test_to_slice(self, values):
        assert list(range(20))[to_slice(values)] == list(values)

    def test_to_slice_uneven(self):
        with pytest.raises(ValueError):
            to_slice([1, 2, 4])
        with pytest.raises(ValueError):
            to_slice([3, 3])

    def test_to_slice_descending_to_zero(self):
        assert list(range(5))[to_slice([2, 1, 0])] == [2, 1, 0]
        assert list(range(5))[to_slice([4, 2, 0])] == [4, 2, 0]

    # Regression TOOL-23: to_slice gives the wrong stop for descending lists
    @pytest.mark.parametrize('values', [[5, 3], [5, 3, 1]])
    def test_to_slice_descending(self, values):
        assert list(range(20))[to_slice(values)] == list(values)


# ---------------------------------------------------------------------------
# find_alignment_match_positions
# ---------------------------------------------------------------------------

def _alignment(cigar, start=10, flag=0, length=None):
    header = pysam.AlignmentHeader.from_dict({'SQ': [{'SN': 'chr1', 'LN': 1000}]})
    a = pysam.AlignedSegment(header)
    a.query_name = 'r'
    a.flag = flag
    if flag & 4:
        a.query_sequence = 'A' * (length or 5)
        return a
    a.reference_id = 0
    a.reference_start = start
    a.cigarstring = cigar
    a.query_sequence = 'A' * a.infer_query_length()
    return a


class TestFindAlignmentMatchPositions:
    def test_matches(self):
        a = _alignment('5S10M2I3M4D6M')
        ref, query = find_alignment_match_positions(a)
        assert ref == [(10, 20), (20, 23), (27, 33)]
        assert query == [(5, 15), (17, 20), (20, 26)]

    def test_longest(self):
        a = _alignment('5S10M2I3M4D16M')
        assert find_alignment_match_positions(a, longest=True) == ((27, 43), (20, 36))

    def test_sequence_match_ops_and_skips(self):
        # = and X are aligned, N consumes the reference only, H nothing
        a = _alignment('2H3=1X100N4=3H', start=0)
        ref, query = find_alignment_match_positions(a)
        assert ref == [(0, 3), (3, 4), (104, 108)]
        assert query == [(0, 3), (3, 4), (4, 8)]

    # Regression TOOL-23: X (mismatch) blocks are dropped, although M blocks include mismatches
    def test_mismatch_op_is_aligned(self):
        a = _alignment('3=1X4=', start=0)
        assert find_alignment_match_positions(a) == ([(0, 3), (3, 4), (4, 8)], [(0, 3), (3, 4), (4, 8)])
        assert find_alignment_match_positions(_alignment('2=5X3=', start=0), longest=True) == ((2, 7), (2, 7))

    def test_matches_agree_with_pysam(self):
        a = _alignment('3S7M1D5M2I8M')
        ref, query = find_alignment_match_positions(a)
        pairs = a.get_aligned_pairs(matches_only=True)
        ours = [(q, r) for (rs, re_), (qs, qe) in zip(ref, query)
                for q, r in zip(range(qs, qe), range(rs, re_))]
        assert ours == pairs

    @pytest.mark.parametrize('longest', [False, True])
    def test_unmapped(self, longest):
        a = _alignment(None, flag=4)
        with pytest.warns(UserWarning, match='unmapped'):
            assert find_alignment_match_positions(a, longest=longest) == ((None, None), (None, None))

    def test_mapped_without_match(self):
        a = _alignment('5S10M')
        a.cigartuples = [(4, 15)]
        with pytest.warns(UserWarning, match='unknown reason'):
            assert find_alignment_match_positions(a, longest=True) == ((None, None), (None, None))


# ---------------------------------------------------------------------------
# create_col_index
# ---------------------------------------------------------------------------

class TestCreateColIndex:
    class Row(tables.IsDescription):
        a = tables.Int32Col()

    def test_create_and_repeat(self, tmp_path):
        with tables.open_file(str(tmp_path / 'x.h5'), 'w') as f:
            table = f.create_table('/', 't', self.Row)
            table.append([(i,) for i in range(10)])
            create_col_index(table.cols.a)
            assert table.cols.a.is_indexed
            create_col_index(table.cols.a)  # existing index: no error
            assert table.cols.a.is_indexed

    def test_recreate_on_node_error(self):
        calls = []

        class Col(object):
            def __init__(self):
                self.n = 0

            def create_index(self):
                self.n += 1
                calls.append('create')
                if self.n == 1:
                    raise tables.NodeError('corrupt')

            def remove_index(self):
                calls.append('remove')

        create_col_index(Col())
        assert calls == ['create', 'remove', 'create']


# ---------------------------------------------------------------------------
# mkdir, which
# ---------------------------------------------------------------------------

class TestMkdirWhich:
    def test_mkdir(self, tmp_path):
        d = mkdir(str(tmp_path), 'a', 'b')
        assert d == str(tmp_path / 'a' / 'b') + '/'
        assert os.path.isdir(d)
        assert mkdir(d) == d  # existing

    def test_mkdir_expanduser(self, tmp_path, monkeypatch):
        monkeypatch.setenv('HOME', str(tmp_path))
        assert mkdir('~', 'x') == str(tmp_path / 'x') + '/'

    def test_mkdir_other_error(self, tmp_path):
        parent = tmp_path / 'f'
        parent.write_text('')
        with pytest.raises(OSError):
            mkdir(str(parent), 'sub')

    # Regression TOOL-24: mkdir returns an existing file as a directory
    def test_mkdir_on_file(self, tmp_path):
        f = tmp_path / 'f'
        f.write_text('')
        with pytest.raises(OSError):
            mkdir(str(f))

    def test_which(self, tmp_path, monkeypatch):
        exe = tmp_path / 'prog'
        exe.write_text('#!/bin/sh\n')
        exe.chmod(0o755)
        noexe = tmp_path / 'noexe'
        noexe.write_text('')
        monkeypatch.setenv('PATH', '"{}"'.format(tmp_path) + os.pathsep + '/nonexistent')
        assert which('prog') == str(exe)
        assert which('noexe') is None
        assert which('missing') is None
        assert which(str(exe)) == str(exe)
        assert which(str(noexe)) is None

    # Regression TOOL-27: which raises KeyError when PATH is not set
    def test_which_without_path(self, monkeypatch):
        monkeypatch.delenv('PATH')
        assert which('definitely-not-a-program-xyz') is None
        assert which('sh') in (None, '/bin/sh', '/usr/bin/sh')  # os.defpath


# ---------------------------------------------------------------------------
# human_format, str_to_int
# ---------------------------------------------------------------------------

class TestHumanFormat:
    @pytest.mark.parametrize('num, kwargs, expected', [
        (0, {}, '0'),
        (999, {}, '999'),
        (1000, {}, '1k'),
        (1500, {}, '1.5k'),
        (1234567, {}, '1.23M'),
        (10 ** 9, {}, '1G'),
        (2 * 10 ** 12, {}, '2T'),
        (3 * 10 ** 15, {}, '3P'),
        (-1500, {}, '-1.5k'),
        (25000, {'lowercase': True}, '25k'),
        (1234567, {'lowercase': True}, '1.23m'),
        (1234567, {'precision': 1}, '1.2M'),
        (0.5, {}, '0.5'),
        (5000, {'precision': 0}, '5k'),
    ])
    def test_format(self, num, kwargs, expected):
        assert human_format(num, **kwargs) == expected

    # Regression TOOL-8: rounding after choosing the suffix gives 1000k
    @pytest.mark.parametrize('num, expected', [(999999, '1M'), (999.999, '1k')])
    def test_rounding_carries_into_next_suffix(self, num, expected):
        assert human_format(num) == expected

    # Regression TOOL-8: precision=0 used banker's rounding: 2500 -> 2k, 1500 -> 2k
    @pytest.mark.parametrize('num, expected', [(1500, '2k'), (2500, '3k'), (500, '500'),
                                               (2500000, '3M'), (1.005, '1')])
    def test_round_half_up(self, num, expected):
        assert human_format(num, 0) == expected

    # Regression TOOL-8: labels with enough precision round-trip (fanc auto file names)
    @pytest.mark.parametrize('num', [1500, 2500, 2500000, 1234567, 5000, 10 ** 6])
    def test_exact_label_round_trip(self, num):
        assert str_to_int(human_format(num, precision=9, lowercase=True) + 'b') == num

    # Regression TOOL-8: numbers >= 1e18 raised IndexError
    def test_huge(self):
        assert human_format(10 ** 18) == '1E'
        assert human_format(10 ** 27) == '1000Y'

    def test_numpy_and_small(self):
        import numpy as np
        assert human_format(np.int64(25000)) == '25k'
        assert human_format(np.float64(1.5e6)) == '1.5M'
        assert human_format(0.001) == '0'
        assert human_format(-0.001) == '0'


class TestStrToInt:
    @pytest.mark.parametrize('s, expected', [
        ('100', 100),
        ('-5', -5),
        ('1,000,000', 1000000),
        ('1kb', 1000),
        ('1KB', 1000),
        ('2.5kb', 2500),
        ('1.5mb', 1500000),
        ('3gb', 3000000000),
        ('10bp', 10),
        ('5k', 5000),
        ('5m', 5000000),
        ('2g', 2000000000),
        ('7b', 7),
        ('1.15kb', 1150),
        ('0.29kb', 290),
    ])
    def test_convert(self, s, expected):
        assert str_to_int(s) == expected

    @pytest.mark.parametrize('s, expected', [('-5kb', -5000), (' 5kb ', 5000), ('+2mb', 2000000),
                                             ('1.0b', 1)])
    def test_sign_and_whitespace(self, s, expected):
        assert str_to_int(s) == expected

    @pytest.mark.parametrize('value', [5, 2.5, None])
    def test_non_string_returned(self, value):
        assert str_to_int(value) == value

    @pytest.mark.parametrize('s', ['kb', '1.5', '1x', '1.2.3kb', 'abc', '5 kb'])
    def test_invalid(self, s):
        with pytest.raises(ValueError):
            str_to_int(s)

    def test_custom_thousand_separator(self):
        assert str_to_int('1.000.000', thousand_separator='.', decimal_separator=',') == 1000000

    # Regression TOOL-9: int() truncates the float product: 2.01mb -> 2009999
    @pytest.mark.parametrize('s, expected', [('2.01mb', 2010000), ('1.005mb', 1005000)])
    def test_decimal_rounding(self, s, expected):
        assert str_to_int(s) == expected

    # Regression TOOL-9: a fractional number of base pairs is silently truncated
    def test_fractional_bp(self):
        with pytest.raises(ValueError):
            str_to_int('1.5b')

    # Regression TOOL-9: decimal_separator other than "." is not converted before float()
    def test_custom_decimal_separator(self):
        assert str_to_int('1,5kb', decimal_separator=',', thousand_separator='.') == 1500


# ---------------------------------------------------------------------------
# natural sorting (the pure-Python natural_cmp is unused, sambam.natural_cmp
# is tested in test_tools_misc.py)
# ---------------------------------------------------------------------------

class TestNatural:
    def test_natural_sort(self):
        names = ['chr10', 'chr2', 'chrX', 'chr1', 'Chr3', 'chr1_random']
        assert natural_sort(names) == ['chr1', 'chr1_random', 'chr2', 'Chr3', 'chr10', 'chrX']

    @pytest.mark.parametrize('a, b, sign', [
        ('read1', 'read2', -1),
        ('read10', 'read9', 1),
        ('read9', 'read10', -1),
        ('read10', 'read10', 0),
        ('read10/1', 'read10/2', 0),
        ('abc', 'abd', -1),
        ('abd', 'abc', 1),
        ('r12a', 'r12b', -1),
        ('r12', 'r12a', -1),
        ('r12a', 'r12', 1),
        ('r123', 'r124', -1),
        ('r1234', 'r124', 1),
        ('r12', 'r123', -1),
        ('r123', 'r12', 1),
        ('r12x5', 'r12x50', -1),
        ('r1x', 'r01x', 0),
        ('r01x', 'r1x', 0),
        ('r1a', 'r01b', -1),
        ('r01b', 'r1a', 1),
        ('HWI:400.', 'HWI:0400:a', -1),
        ('a', 'b', -1),
        ('r12', 'r1x', 1),
        ('r1x', 'r12', -1),
        ('r12x', 'r13x', -1),
        ('r123x', 'r12y', 1),
        ('r12y', 'r123x', -1),
    ])
    def test_python_natural_cmp(self, a, b, sign):
        res = general.natural_cmp(a, b)
        assert (res > 0) - (res < 0) == sign

    @pytest.mark.parametrize('a, b, sign', [
        ('r12', 'r13', -1),
        ('r13', 'r12', 1),
        ('r1', 'r01', 0),
    ])
    def test_python_natural_cmp_digits_at_end(self, a, b, sign):
        res = general.natural_cmp(a, b)
        assert (res > 0) - (res < 0) == sign

    # Regression TOOL-23: the unused Python natural_cmp raises IndexError for 1-character names
    def test_python_natural_cmp_short(self):
        assert general.natural_cmp('a', 'b') < 0


# ---------------------------------------------------------------------------
# Ligation junctions
# ---------------------------------------------------------------------------

class TestLigationSitePattern:
    @pytest.mark.parametrize('enzyme, expected', [
        ('HindIII', ('AAGCTAGCTT', 5, 'AAGCTAGCTT', 5)),
        ('NcoI', ('CCATGCATGG', 5, 'CCATGCATGG', 5)),
        ('DpnII', ('[ACGT]GATCGATC[ACGT]', 5, '[ACGT]GATCGATC[ACGT]', 5)),
        ('AluI', ('AGCT', 2, 'AGCT', 2)),
        ('HinfI', ('GA[ACGT]TA[ACGT]TC', 4, 'GA[ACGT]TA[ACGT]TC', 4)),
        ('A^AGCT_T', ('AAGCTAGCTT', 5, 'AAGCTAGCTT', 5)),
    ])
    def test_pattern(self, enzyme, expected):
        assert ligation_site_pattern(enzyme) == expected

    def test_three_prime_overhang_split(self):
        assert ligation_site_pattern('NlaIII') == ('CATG', 4, 'CATG', 0)
        assert split_at_ligation_junction('AAAACATGTTTT', 'NlaIII') == ['AAAACATG', 'TTTT']
        # junction at the read end: no empty sub-sequence
        assert split_at_ligation_junction('AAAACATG', 'NlaIII') == ['AAAACATG']

    def test_palindromic_pattern_without_bottom_cut(self):
        assert ligation_site_pattern('A^AGCTT') == ligation_site_pattern('HindIII')

    def test_cut_pattern_without_top_cut(self):
        class Enzyme(object):
            def elucidate(self):
                return 'GATC'
        with pytest.raises(ValueError):
            ligation_site_pattern(Enzyme())

    def test_enzyme_object(self):
        from Bio import Restriction
        assert ligation_site_pattern(Restriction.HindIII) == ligation_site_pattern('HindIII')

    def test_non_palindromic(self):
        # BsaI is not palindromic: forward and reverse differ
        forward, lf, reverse, lr = ligation_site_pattern('G^GTCTC_')
        assert forward == 'GGTCTCGTCTC'
        assert lf == 6 and lr == 5
        assert reverse == 'GAGACGAGACC'

    # Regression TOOL-2: 3' overhang enzymes (cut "_CATG^") give an empty pattern
    @pytest.mark.parametrize('enzyme', ['NlaIII', 'NspI'])
    def test_three_prime_overhang(self, enzyme):
        forward, lf, reverse, lr = ligation_site_pattern(enzyme)
        assert len(forward) >= 4
        assert re.fullmatch(forward, 'CATG', re.IGNORECASE) or 'CATG' in forward

    # Regression TOOL-15: IUPAC codes other than N stay literal and never match
    def test_ambiguity_codes(self):
        forward, _, _, _ = ligation_site_pattern('BstYI')  # R^GATC_Y
        assert re.search(forward, 'AAGATCGATCTA')
        assert re.search(forward, 'GGATCGATCC')


class TestSplitAtLigationJunction:
    def test_no_junction(self):
        assert split_at_ligation_junction('ACGTACGTACGT', 'HindIII') == ['ACGTACGTACGT']

    def test_single_junction(self):
        seq = 'CCCCCAAGCTAGCTTGGGGG'
        assert split_at_ligation_junction(seq, 'HindIII') == ['CCCCCAAGCT', 'AGCTTGGGGG']

    def test_case_insensitive_and_bytes(self):
        seq = b'cccccaagctagcttggggg'
        assert split_at_ligation_junction(seq, 'HindIII') == ['cccccaagct', 'agcttggggg']

    def test_multiple_junctions_and_enzymes(self):
        seq = 'AAAAGCTAGCTTCCCTGATCGATCAGGG'
        res = split_at_ligation_junction(seq, ['HindIII', 'DpnII'])
        assert res == ['AAAAGCT', 'AGCTTCCCTGATC', 'GATCAGGG']
        assert ''.join(res) == seq

    def test_precomputed_patterns(self):
        seq = 'AAAAGCTAGCTTCCCTGATCGATCAGGG'
        p1 = ligation_site_pattern('HindIII')
        p2 = ligation_site_pattern('DpnII')
        assert split_at_ligation_junction(seq, p1) == ['AAAAGCT', 'AGCTTCCCTGATCGATCAGGG']
        assert split_at_ligation_junction(seq, [p1, p2]) == ['AAAAGCT', 'AGCTTCCCTGATC', 'GATCAGGG']
        assert split_at_ligation_junction(seq, (p1, 'DpnII')) == ['AAAAGCT', 'AGCTTCCCTGATC', 'GATCAGGG']

    def test_non_palindromic_reverse(self):
        pattern = ligation_site_pattern('G^GTCTC_')
        seq = 'TTTTGAGACGAGACCTTTT'  # reverse complement junction
        assert split_at_ligation_junction(seq, [pattern]) == ['TTTTGAGAC', 'GAGACCTTTT']

    # Regression TOOL-16: overlapping patterns (isoschizomers) give empty sub-sequences
    def test_duplicate_hits(self):
        res = split_at_ligation_junction('AAAGATCGATCAAA', ['DpnII', 'MboI'])
        assert res == ['AAAGATC', 'GATCAAA']

    # Regression TOOL-2: NlaIII splits every read into single bases
    def test_nlaiii(self):
        assert split_at_ligation_junction('ACGTACGTAAAA', 'NlaIII') == ['ACGTACGTAAAA']


# ---------------------------------------------------------------------------
# add_dict, pairwise
# ---------------------------------------------------------------------------

def test_add_dict():
    assert add_dict({'a': 1, 'b': 2}, {'b': 3, 'c': 4}) == {'a': 1, 'b': 5, 'c': 4}
    assert add_dict({}, {}) == {}


def test_pairwise():
    assert list(pairwise([1, 2, 3])) == [(1, 2), (2, 3)]
    assert list(pairwise([1])) == []
    assert list(pairwise([])) == []


# ---------------------------------------------------------------------------
# RareUpdateProgressBar
# ---------------------------------------------------------------------------

class TestRareUpdateProgressBar:
    def test_progress(self):
        fd = io.StringIO()
        with RareUpdateProgressBar(max_value=100, fd=fd, prefix='Test') as pb:
            for i in range(100):
                pb.update(i)
        assert 'Test' in fd.getvalue()
        assert '100%' in fd.getvalue()

    def test_custom_widgets(self):
        import progressbar
        fd = io.StringIO()
        pb = RareUpdateProgressBar(max_value=10, fd=fd, widgets=[progressbar.widgets.Percentage()])
        assert not pb.manual_poll_interval
        pb.start()
        pb.update(10)
        pb.finish()
        assert '100%' in fd.getvalue()

    # Regression TOOL-21: poll_interval: progressbar2 stores seconds as float, compared with a timedelta
    def test_poll_interval(self):
        import timeit
        pb = RareUpdateProgressBar(max_value=10, fd=io.StringIO(), poll_interval=0.5)
        assert pb.manual_poll_interval
        pb.start()
        pb.value = 0
        pb.next_update = 5
        pb._last_update_timer = timeit.default_timer()
        assert not pb._needs_update()  # within the poll interval
        pb._last_update_timer = timeit.default_timer() - 2
        assert pb._needs_update()  # poll interval elapsed
        pb.finish()

    def test_poll_interval_without_previous_update(self):
        pb = RareUpdateProgressBar(max_value=10, fd=io.StringIO(), poll_interval=0.5)
        pb.start()
        pb.value = 0
        pb.next_update = 5
        import timeit
        from datetime import timedelta
        pb._last_update_timer = None
        assert pb._needs_update()
        pb._last_update_timer = timeit.default_timer() - 2
        pb.poll_interval = timedelta(seconds=1)
        assert pb._needs_update()
        pb.poll_interval = timedelta(seconds=100)
        assert not pb._needs_update()
        pb.poll_interval = 0.1
        pb.finish()

    def test_silent(self):
        pb = RareUpdateProgressBar(max_value=10, silent=True)
        assert pb.silent
        assert pb.fd.name == os.devnull
        pb.start()
        pb.update(5)
        pb.finish()
        pb.fd.close()

    def test_unknown_length(self):
        pb = RareUpdateProgressBar(max_value=None, fd=io.StringIO())
        assert pb.one_percent == 1
        pb.start()
        pb.update(3)
        pb.finish()

    def test_rare_updates(self):
        pb = RareUpdateProgressBar(max_value=1000, fd=io.StringIO())
        pb.start()
        n = 0
        for v in range(1, 1000):
            pb.value = v
            if pb._needs_update():
                n += 1
        assert n <= 101
        pb.finish()

    # Regression TOOL-21: next_update advances one percent per redraw, so it lags after a jump
    def test_rare_updates_after_jump(self):
        pb = RareUpdateProgressBar(max_value=1000, fd=io.StringIO())
        pb.start()
        pb.update(500)
        n = 0
        for v in range(501, 520):
            pb.value = v
            if pb._needs_update():
                n += 1
        assert n <= 2
        pb.finish()

    # Regression TOOL-21: silent=True opens os.devnull and never closes it
    def test_silent_closes_devnull(self):
        pb = RareUpdateProgressBar(max_value=10, silent=True)
        pb.start()
        pb.finish()
        assert pb.fd.closed


# ---------------------------------------------------------------------------
# WorkerMonitor
# ---------------------------------------------------------------------------

def _monitor_child(monitor):
    monitor.set_worker_busy('child')
    monitor.increment()


@pytest.fixture(scope='module')
def manager():
    m = spawn_manager()
    yield m
    m.shutdown()


class TestWorkerMonitor:
    def test_counter(self, manager):
        monitor = WorkerMonitor(value=3, manager=manager)
        assert monitor.value() == 3
        monitor.increment()
        assert monitor.value() == 4

    def test_worker_states(self, manager):
        monitor = WorkerMonitor(manager=manager)
        assert monitor.workers_idle()
        monitor.set_worker_busy('a')
        monitor.set_worker_idle('b')
        assert monitor.get_worker_state('a') is True
        assert monitor.get_worker_state('b') is False
        assert not monitor.workers_idle()
        monitor.set_worker_idle('a')
        assert monitor.workers_idle()
        with pytest.raises(KeyError):
            monitor.get_worker_state('c')

    def test_own_manager(self):
        monitor = WorkerMonitor()
        monitor.increment()
        assert monitor.value() == 1

    def test_threads(self, manager):
        import threading
        monitor = WorkerMonitor(manager=manager)
        threads = [threading.Thread(target=lambda: [monitor.increment() for _ in range(20)])
                   for _ in range(4)]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        assert monitor.value() == 80

    # Regression TOOL-7: only the locks are shared, the counter and worker states are per-process copies
    def test_state_shared_with_spawned_process(self, manager):
        monitor = WorkerMonitor(manager=manager)
        p = mp.get_context('spawn').Process(target=_monitor_child, args=(monitor,))
        p.start()
        p.join(60)
        assert p.exitcode == 0
        assert monitor.value() == 1
        assert not monitor.workers_idle()


# ---------------------------------------------------------------------------
# get_sam_mapper
# ---------------------------------------------------------------------------

def _sam_with_header(path, header_lines):
    with open(path, 'w') as f:
        f.write('@SQ\tSN:chr1\tLN:100\n')
        for line in header_lines:
            f.write(line + '\n')
    return str(path)


class TestGetSamMapper:
    def test_first_pg(self, tmp_path):
        sam = _sam_with_header(tmp_path / 'a.sam', ['@PG\tID:bwa\tPN:bwa',
                                                    '@PG\tID:samtools\tPN:samtools\tPP:bwa'])
        assert get_sam_mapper(sam) == 'bwa'

    def test_alignment_file(self, tmp_path):
        sam = _sam_with_header(tmp_path / 'a.sam', ['@PG\tID:bowtie2\tPN:bowtie2'])
        with pysam.AlignmentFile(sam) as f:
            assert get_sam_mapper(f) == 'bowtie2'

    def test_pn_and_suffix(self, tmp_path):
        sam = _sam_with_header(tmp_path / 'a.sam', ['@PG\tID:samtools.1',
                                                    '@PG\tID:bwa-mem2.2\tPN:bwa-mem2'])
        assert get_sam_mapper(sam) == 'bwa-mem2'

    def test_only_utilities(self, tmp_path):
        sam = _sam_with_header(tmp_path / 'a.sam', ['@PG\tID:samtools\tPN:samtools',
                                                    '@PG\tID:sambamba\tPN:sambamba'])
        assert get_sam_mapper(sam) == 'samtools'

    def test_no_pg(self, tmp_path):
        sam = _sam_with_header(tmp_path / 'a.sam', [])
        assert get_sam_mapper(sam) is False

    def test_missing_file(self, tmp_path):
        assert get_sam_mapper(str(tmp_path / 'missing.sam')) is False

    # Regression TOOL-26: only the first @PG line is checked
    def test_mapper_not_first(self, tmp_path):
        sam = _sam_with_header(tmp_path / 'a.sam', ['@PG\tID:samtools\tPN:samtools',
                                                    '@PG\tID:bwa\tPN:bwa\tPP:samtools'])
        assert get_sam_mapper(sam) == 'bwa'
