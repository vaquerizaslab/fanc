"""
Tests for parts of fanc/pairs.py that the main test module does not exercise:
read filters on real alignments, merging, the convenience loaders, input
validation and edge cases of the loader workers.
"""
import collections
import logging
import os
import pickle
import queue
import threading

import pysam
import pytest

import fanc
from genomic_regions import GenomicRegion
from fanc.general import Mask
from fanc.pairs import (
    ReadPairs, ReadFilter, MinimalRead, ReadPairGenerator, SamBamReadPairGenerator,
    PairedSamBamReadPairGenerator, TxtReadPairGenerator, FourDNucleomePairGenerator,
    FragmentRead, FragmentReadPair, LazyFragment, Monitor, OutwardPairsFilter,
    QualityFilter, UniquenessFilter, UnmappedFilter, BwaMemQualityFilter,
    BwaMemUniquenessFilter, ContaminantFilter, generate_pairs, generate_pairs_split,
    five_prime_position, _read_pairs_worker, _split_sam_worker,
)
from fanc.test.test_pairs import (
    TEST_DIR, LAMBDA_CHROMOSOME, LAMBDA_SAM1, LAMBDA_SAM2, SAM_HEADER,
    _lambda_read_pairs, _small_read_pairs, _write_sam, _run_with_timeout, _SlowIterable,
)

PAIRS_DATA = os.path.join(TEST_DIR, 'test_pairs')
LAMBDA_FASTA = os.path.join(PAIRS_DATA, 'lambda_genome', 'lambda_virus.fa')
DMEL_FASTA = os.path.join(PAIRS_DATA, 'dmel_genome', '4.fa')
BOWTIE2_SAM = os.path.join(PAIRS_DATA, 'test1.sam')
BWA_SAM1 = os.path.join(PAIRS_DATA, 'test_bwa1.sam')
BWA_SAM2 = os.path.join(PAIRS_DATA, 'test_bwa2.sam')

_HEADER = pysam.AlignmentHeader.from_dict(SAM_HEADER)


def _aligned(flag=0, tags=(), cigar='30M', pos=100):
    """A single alignment on chr1 with the given SAM tags."""
    a = pysam.AlignedSegment(_HEADER)
    a.query_name = 'q'
    a.flag = flag
    a.query_sequence = 'A' * 30
    if not flag & 4:
        a.reference_id = 0
        a.reference_start = pos
        a.cigarstring = cigar
    a.set_tags(list(tags))
    return a


def _pair_keys(pairs):
    """Multiset of stored pairs as ((chromosome, position, strand), (...))."""
    return collections.Counter(
        ((p.left.fragment.chromosome, p.left.position, p.left.strand),
         (p.right.fragment.chromosome, p.right.position, p.right.strand))
        for p in pairs.pairs()
    )


def _read_key(read):
    return read.reference_name, five_prime_position(read), -1 if read.flag & 16 else 1


def _sorted_sam(source, target):
    pysam.sort('-n', '-o', target, source)
    return target


# ---------------------------------------------------------------------------
# Read filters on alignments
# ---------------------------------------------------------------------------

class TestUniquenessFilter:
    def test_no_xs_is_unique(self):
        read = _aligned(tags=[('AS', -2)])
        assert UniquenessFilter(strict=True).valid_read(read)
        assert UniquenessFilter(strict=False).valid_read(read)

    def test_strict_rejects_any_xs(self):
        assert not UniquenessFilter(strict=True).valid_read(_aligned(tags=[('AS', 0), ('XS', -30)]))

    @pytest.mark.parametrize('alignment_score,suboptimal_score,valid', [
        (0, -5, True),     # best alternative is worse
        (-5, -5, False),   # tie
        (-10, -5, False),  # alternative is better
    ])
    def test_non_strict_compares_scores(self, alignment_score, suboptimal_score, valid):
        read = _aligned(tags=[('AS', alignment_score), ('XS', suboptimal_score)])
        assert UniquenessFilter(strict=False).valid_read(read) is valid

    def test_bowtie2_output(self):
        # strict mode removes exactly the reads with an XS tag
        reads = list(pysam.AlignmentFile(BOWTIE2_SAM))
        with_xs = sum(read.has_tag('XS') for read in reads)
        assert 0 < with_xs < len(reads)
        strict = UniquenessFilter(strict=True)
        assert sum(not strict.valid_read(read) for read in reads) == with_xs
        lenient = UniquenessFilter(strict=False)
        expected = sum(read.has_tag('XS') and read.get_tag('AS') <= read.get_tag('XS') for read in reads)
        assert sum(not lenient.valid_read(read) for read in reads) == expected


class TestBwaMemUniquenessFilter:
    def test_no_alternative_hits(self):
        read = _aligned(tags=[('NM', 0)])
        assert BwaMemUniquenessFilter(strict=True).valid_read(read)
        assert BwaMemUniquenessFilter(strict=False).valid_read(read)

    def test_strict_rejects_any_alternative(self):
        read = _aligned(tags=[('NM', 0), ('XA', 'chr2,+5000,30M,3;')])
        assert not BwaMemUniquenessFilter(strict=True).valid_read(read)

    @pytest.mark.parametrize('xa,valid', [
        ('chr2,+5000,30M,3;', True),                    # alternative has more mismatches
        ('chr2,+5000,30M,1;', False),                   # as good as the primary
        ('chr2,+5000,30M,0;', False),                   # better than the primary
        ('chr2,+5000,30M,4;chr1,-900,30M,1;', False),   # any alternative as good counts
    ])
    def test_non_strict_compares_edit_distance(self, xa, valid):
        read = _aligned(tags=[('NM', 1), ('XA', xa)])
        assert BwaMemUniquenessFilter(strict=False).valid_read(read) is valid

    def test_non_strict_without_edit_distance(self):
        read = _aligned(tags=[('XA', 'chr2,+5000,30M,3;')])
        assert not BwaMemUniquenessFilter(strict=False).valid_read(read)

    def test_bwa_output(self):
        reads = [read for read in pysam.AlignmentFile(BWA_SAM1) if not read.is_unmapped]
        with_xa = sum(read.has_tag('XA') for read in reads)
        assert 0 < with_xa < len(reads)
        strict = BwaMemUniquenessFilter(strict=True)
        assert sum(not strict.valid_read(read) for read in reads) == with_xa
        lenient = BwaMemUniquenessFilter(strict=False)
        lenient_invalid = sum(not lenient.valid_read(read) for read in reads)
        assert 0 < lenient_invalid < with_xa


class TestBwaMemQualityFilter:
    @pytest.mark.parametrize('alignment_score,valid', [(30, True), (27, True), (26, False)])
    def test_score_per_aligned_base(self, alignment_score, valid):
        # 27 / 30 aligned bases = 0.9
        read = _aligned(tags=[('AS', alignment_score)])
        assert BwaMemQualityFilter(0.9).valid_read(read) is valid

    def test_without_alignment(self):
        read = _aligned(flag=4, tags=[('AS', 0)])
        assert not BwaMemQualityFilter(0.5).valid_read(read)


class TestUnmappedAndQualityFilters:
    def test_unmapped(self):
        f = UnmappedFilter()
        assert f.valid_read(_aligned(flag=0))
        assert f.valid_read(_aligned(flag=16))
        assert not f.valid_read(_aligned(flag=4))

    def test_quality(self):
        read = _aligned()
        read.mapping_quality = 30
        assert QualityFilter(30).valid_read(read)
        assert not QualityFilter(31).valid_read(read)


class TestReadFilterBase:
    def test_mask_from_string(self):
        f = UnmappedFilter(mask='my mask')
        assert isinstance(f.mask, Mask)
        assert f.mask.name == 'my mask'

    def test_default_mask(self):
        assert UnmappedFilter().mask.name == 'default'

    def test_valid_read_not_implemented(self):
        with pytest.raises(NotImplementedError):
            ReadFilter().valid_read(_aligned())

    @pytest.mark.parametrize('read_filter,attributes', [
        (QualityFilter(25, mask=Mask('q', 'q', ix=3)), ('cutoff',)),
        (UniquenessFilter(strict=False, mask=Mask('u', 'u', ix=1)), ('strict',)),
        (BwaMemUniquenessFilter(strict=False, mask=Mask('u', 'u', ix=1)), ('strict',)),
        (BwaMemQualityFilter(0.8, mask=Mask('a', 'a', ix=2)), ('cutoff',)),
        (UnmappedFilter(mask=Mask('m', 'm', ix=0)), ()),
    ], ids=lambda x: type(x).__name__ if isinstance(x, ReadFilter) else '')
    def test_pickle_round_trip(self, read_filter, attributes):
        # filters are pickled into the spawned SAM workers
        copy = pickle.loads(pickle.dumps(read_filter))
        assert type(copy) is type(read_filter)
        for attribute in attributes:
            assert getattr(copy, attribute) == getattr(read_filter, attribute)
        assert (copy.mask.name, copy.mask.ix) == (read_filter.mask.name, read_filter.mask.ix)

    def test_minimal_read_has_no_tags(self):
        with pytest.raises(KeyError):
            MinimalRead('chr1', 10, '+').get_tag('AS')


# ---------------------------------------------------------------------------
# Read filters while loading SAM files (both loaders)
# ---------------------------------------------------------------------------

@pytest.fixture(scope='module')
def bwa_data(tmp_path_factory):
    """Name-sorted bwa mem output on D. melanogaster chr4 and its HindIII fragments."""
    directory = tmp_path_factory.mktemp('bwa')
    sam1 = _sorted_sam(BWA_SAM1, str(directory / 'bwa1.sam'))
    sam2 = _sorted_sam(BWA_SAM2, str(directory / 'bwa2.sam'))
    genome = fanc.Genome.from_string(DMEL_FASTA)
    regions = list(genome.get_regions('HindIII').regions(lazy=False))
    genome.close()
    return sam1, sam2, regions


def _bwa_filters():
    return [BwaMemUniquenessFilter(strict=False, mask=Mask('multi-mapping', 'multi-mapping', ix=0)),
            BwaMemQualityFilter(0.9, mask=Mask('alignment score', 'alignment score', ix=1))]


def _new_pairs(regions):
    pairs = ReadPairs()
    pairs.add_regions(regions, preserve_attributes=False)
    return pairs


class TestReadFiltersWhileLoading:
    def test_both_loaders_apply_filters(self, bwa_data):
        sam1, sam2, regions = bwa_data
        chromosomes = {r.chromosome for r in regions}

        # expected: unfiltered pairs where both reads pass all filters
        filters = _bwa_filters()
        expected = collections.Counter()
        filtered = collections.Counter()
        for read1, read2 in SamBamReadPairGenerator(sam1, sam2):
            failed = [f.mask.name for f in filters if not (f.valid_read(read1) and f.valid_read(read2))]
            filtered.update(failed)
            if not failed and read1.reference_name in chromosomes and read2.reference_name in chromosomes:
                expected[tuple(sorted([_read_key(read1), _read_key(read2)]))] += 1
        assert filtered['multi-mapping'] > 0 and filtered['alignment score'] > 0

        two_file = _new_pairs(regions)
        split = _new_pairs(regions)
        try:
            generator = SamBamReadPairGenerator(sam1, sam2)
            for f in _bwa_filters():
                generator.add_filter(f)
            two_file.add_read_pairs(generator, threads=2)
            split.add_read_pairs_from_sam(sam1, sam2, threads=2, read_filters=_bwa_filters())

            assert sum(expected.values()) > 100
            stored = _pair_keys(two_file)
            assert {tuple(sorted(k)) for k in stored} == set(expected)
            assert sum(stored.values()) == sum(expected.values())
            assert _pair_keys(split) == stored

            for pairs in (two_file, split):
                stats = pairs.meta.read_filter_stats
                assert stats['multi-mapping'] == filtered['multi-mapping']
                assert stats['alignment score'] == filtered['alignment score']
        finally:
            two_file.close()
            split.close()

    def test_explicit_unmapped_filter_is_dropped(self, caplog):
        generator = SamBamReadPairGenerator(LAMBDA_SAM1, LAMBDA_SAM2)
        generator.add_filter(UnmappedFilter(mask=Mask('unmappable', 'unmappable', ix=0)))
        with caplog.at_level(logging.WARNING, logger='fanc.pairs'):
            n = sum(1 for _ in generator)
        assert n == 44
        assert generator.filters == []
        assert 'filtered by default' in caplog.text

    def test_generator_filter_helpers(self):
        generator = SamBamReadPairGenerator(LAMBDA_SAM1, LAMBDA_SAM2)
        generator.filter_quality(30)
        generator.filter_multi_mapping(strict=False)
        generator.filter_unmapped()
        assert [type(f) for f in generator.filters] == [QualityFilter, UniquenessFilter, UnmappedFilter]
        assert [f.mask.ix for f in generator.filters] == [0, 1, 2]
        assert generator.filters[0].cutoff == 30
        assert not generator.filters[1].strict

        pairs = list(generator)
        stats = generator.stats()
        assert stats['valid'] == len(pairs) < 44
        assert stats['map quality'] == 44 - len(pairs)
        # the unmapped filter is dropped (unmapped reads are always removed),
        # and filters that remove nothing are not listed
        assert [type(f) for f in generator.filters] == [QualityFilter, UniquenessFilter]
        assert 'multi-mapping' not in stats

    def test_add_filter_requires_read_filter(self):
        with pytest.raises(ValueError):
            SamBamReadPairGenerator(LAMBDA_SAM1, LAMBDA_SAM2).add_filter(lambda read: True)

    def test_stats_name_filters_without_mask(self):
        class NoMask(ReadFilter):
            def __init__(self):
                pass  # no mask attribute

            def valid_read(self, read):
                return read.reference_start > 20000

        generator = SamBamReadPairGenerator(LAMBDA_SAM1, LAMBDA_SAM2)
        generator.add_filter(NoMask())
        valid = sum(1 for _ in generator)
        stats = generator.stats()
        assert stats['valid'] == valid
        assert stats['filter_0'] == 44 - valid > 0


# ---------------------------------------------------------------------------
# ReadPairs.merge (AUDIT PAIRS-20)
# ---------------------------------------------------------------------------

def _lambda_pairs_from_sam(**kwargs):
    pairs = _lambda_read_pairs()
    pairs.add_read_pairs_from_sam(LAMBDA_SAM1, LAMBDA_SAM2, threads=1)
    return pairs


class TestMerge:
    def setup_method(self, method):
        self.a = _lambda_pairs_from_sam()
        self.b = _lambda_pairs_from_sam()
        self.merged = []

    def teardown_method(self, method):
        for pairs in [self.a, self.b] + self.merged:
            pairs.close()

    def _merge(self, inputs, **kwargs):
        merged = ReadPairs.merge(inputs, **kwargs)
        self.merged.append(merged)
        return merged

    def test_pair_indexes_unique(self):
        merged = self._merge([self.a, self.b])
        assert len(merged) == 88
        assert sorted(p.ix for p in merged.pairs()) == list(range(88))
        assert _pair_keys(merged) == _pair_keys(self.a) + _pair_keys(self.b)

    def test_pcr_duplicates_after_merge(self):
        # every pair of b duplicates one of a: exactly one copy must remain
        merged = self._merge([self.a, self.b])
        merged.filter_pcr_duplicates(threshold=0)
        assert len(merged) == 44
        assert _pair_keys(merged) == _pair_keys(self.a)

    def test_pairs_added_after_merge_continue_numbering(self):
        merged = self._merge([self.a, self.b])
        merged.add_read_pairs(SamBamReadPairGenerator(LAMBDA_SAM1, LAMBDA_SAM2), threads=1)
        assert sorted(p.ix for p in merged.pairs()) == list(range(132))

    def test_regular_merge_with_different_partitions(self):
        other = ReadPairs(partition_strategy=[0, 20])
        other.add_regions(list(self.a.regions(lazy=False)), preserve_attributes=False)
        other.add_read_pairs_from_sam(LAMBDA_SAM1, LAMBDA_SAM2, threads=1)
        self.merged.append(other)
        merged = self._merge([self.a, other])
        assert sorted(p.ix for p in merged.pairs()) == list(range(88))
        merged.filter_pcr_duplicates(threshold=0)
        assert len(merged) == 44

    def test_only_unfiltered_pairs_are_merged(self):
        self.b.filter_inward(1000)
        visible_b = len(self.b)
        assert 0 < visible_b < 44
        merged = self._merge([self.a, self.b])
        assert len(merged) == 44 + visible_b
        assert sorted(p.ix for p in merged.pairs()) == list(range(44 + visible_b))
        assert _pair_keys(merged) == _pair_keys(self.a) + _pair_keys(self.b)

    def test_read_filter_stats_summed(self):
        merged = self._merge(p for p in [self.a, self.b])  # any iterable
        stats_a = self.a.meta.read_filter_stats
        assert len(merged) == 88
        assert dict(merged.meta.read_filter_stats) == {k: 2 * v for k, v in stats_a.items()}

    def test_inputs_without_read_stats(self):
        single = _small_read_pairs()
        single.add_read_pair((MinimalRead('chr1', 10, '+'), MinimalRead('chr1', 2500, '-')))
        self.merged.append(single)
        merged = self._merge([single, single])
        assert len(merged) == 2
        assert dict(merged.meta.read_filter_stats) == {}

    def test_merge_to_file(self, tmp_path):
        file_name = str(tmp_path / 'merged.pairs')
        merged = self._merge([self.a, self.b], file_name=file_name)
        merged.close()
        self.merged.remove(merged)
        with fanc.load(file_name) as reloaded:
            assert len(reloaded) == 88
            assert sorted(p.ix for p in reloaded.pairs()) == list(range(88))


# ---------------------------------------------------------------------------
# Convenience loaders
# ---------------------------------------------------------------------------

class TestConvenienceLoaders:
    def test_generate_pairs_and_split_agree(self, tmp_path):
        out1, out2 = str(tmp_path / 'a.pairs'), str(tmp_path / 'b.pairs')
        filters = [QualityFilter(30, mask=Mask('map quality', 'map quality', ix=0))]
        pairs1 = generate_pairs(LAMBDA_SAM1, LAMBDA_SAM2, LAMBDA_FASTA, 'HindIII',
                                output_file=out1, read_filters=filters)
        pairs2 = generate_pairs_split(LAMBDA_SAM1, LAMBDA_SAM2, LAMBDA_FASTA, 'HindIII',
                                      output_file=out2, read_filters=filters)
        try:
            assert len(pairs1) > 0
            assert _pair_keys(pairs1) == _pair_keys(pairs2)
            assert len(pairs1.regions) == len(pairs2.regions)
            stats1, stats2 = pairs1.meta.read_filter_stats, pairs2.meta.read_filter_stats
            assert stats1['valid'] == stats2['valid'] == len(pairs1)
            assert stats1['map quality'] == stats2['map quality'] > 0
        finally:
            pairs1.close()
            pairs2.close()

        with fanc.load(out1) as reloaded:
            assert isinstance(reloaded, ReadPairs)

    def test_generate_pairs_from_regions_object(self):
        genome = fanc.Genome.from_string(LAMBDA_FASTA)
        regions = genome.get_regions('HindIII')
        try:
            pairs = generate_pairs(LAMBDA_SAM1, LAMBDA_SAM2, regions)
            try:
                assert len(pairs.regions) == len(regions.regions)
                assert len(pairs) > 0
            finally:
                pairs.close()
        finally:
            regions.close()
            genome.close()


# ---------------------------------------------------------------------------
# Input validation of the generators
# ---------------------------------------------------------------------------

class TestGeneratorInputs:
    @pytest.mark.parametrize('missing', [0, 1])
    def test_sam_files_must_exist(self, tmp_path, missing):
        files = [LAMBDA_SAM1, LAMBDA_SAM2]
        files[missing] = str(tmp_path / 'missing.sam')
        with pytest.raises(ValueError, match='does not exist'):
            SamBamReadPairGenerator(*files)

    @staticmethod
    def _sam_pair(tmp_path, names1, names2):
        sam1, sam2 = str(tmp_path / 'r1.sam'), str(tmp_path / 'r2.sam')
        _write_sam(sam1, [(n, 0, 1000 * i, 0) for i, n in enumerate(names1)], SAM_HEADER)
        _write_sam(sam2, [(n, 0, 50000 + 1000 * i, 16) for i, n in enumerate(names2)], SAM_HEADER)
        return sam1, sam2

    @pytest.mark.parametrize('unsorted_file', [1, 2])
    def test_unsorted_sam(self, tmp_path, unsorted_file):
        # the order is checked when a file advances while the other one has reads left
        names = ['q1', 'q2', 'q3', 'q4']
        shuffled = ['q1', 'q3', 'q2', 'q4']
        names1, names2 = (shuffled, names) if unsorted_file == 1 else (names, shuffled)
        sam1, sam2 = self._sam_pair(tmp_path, names1, names2)
        message = 'First' if unsorted_file == 1 else 'Second'
        with pytest.raises(ValueError, match='{} SAM file is not sorted'.format(message)):
            list(SamBamReadPairGenerator(sam1, sam2))
        # without the check, the out-of-order read is skipped
        pairs = list(SamBamReadPairGenerator(sam1, sam2, check_sorted=False))
        assert [r1.query_name for r1, _ in pairs] == ['q1', 'q3', 'q4']

    def test_txt_file_must_exist(self, tmp_path):
        with pytest.raises(ValueError, match='does not exist'):
            TxtReadPairGenerator(str(tmp_path / 'missing.txt'))

    @pytest.mark.parametrize('line,message', [
        ('r1\tchr1\t100\tx\tchr1\t200\t-\n', 'strand1'),
        ('r1\tchr1\t100\t+\tchr1\t200\tminus\n', 'strand2'),
    ])
    def test_txt_invalid_strand(self, tmp_path, line, message):
        file_name = str(tmp_path / 'pairs.txt')
        with open(file_name, 'w') as f:
            f.write('# comment\n\n' + line)
        with pytest.raises(ValueError, match=message):
            TxtReadPairGenerator(file_name)

    def test_txt_without_strands(self, tmp_path):
        file_name = str(tmp_path / 'pairs.txt')
        with open(file_name, 'w') as f:
            f.write('r1 chr1 100 chr1 200\n\nr2 chr1 300 chr1 400\n')
        generator = TxtReadPairGenerator(file_name, chr1_field=1, pos1_field=2, strand1_field=None,
                                         chr2_field=3, pos2_field=4, strand2_field=None)
        reads = [(r1.pos, r1.flag, r2.pos, r2.flag) for r1, r2 in generator]
        assert reads == [(100, 0, 200, 0), (300, 0, 400, 0)]

    def test_4dn_without_columns_line(self, tmp_path):
        file_name = str(tmp_path / 'test.pairs')
        with open(file_name, 'w') as f:
            f.write('## pairs format v1.0\n#sorted: none\nr1\tchr1\t100\tchr1\t200\t+\t-\n')
        with pytest.raises(ValueError, match='#columns'):
            FourDNucleomePairGenerator(file_name)

    def test_base_generator_needs_iterator(self):
        with pytest.raises(NotImplementedError):
            list(ReadPairGenerator())


# ---------------------------------------------------------------------------
# End of the SAM files in SamBamReadPairGenerator (AUDIT PAIRS-21)
# ---------------------------------------------------------------------------

class TestSamBamLastReadGroup:
    """The last read group of the files must be resolved exactly once."""

    @staticmethod
    def _pairs(tmp_path, reads1, reads2):
        sam1, sam2 = str(tmp_path / 'r1.sam'), str(tmp_path / 'r2.sam')
        _write_sam(sam1, reads1, SAM_HEADER)
        _write_sam(sam2, reads2, SAM_HEADER)
        generator = SamBamReadPairGenerator(sam1, sam2)
        pairs = [(r1.query_name, r1.reference_start, r2.reference_start) for r1, r2 in generator]
        return pairs, generator.stats()

    def test_unmapped_group_before_last(self, tmp_path):
        pairs, stats = self._pairs(
            tmp_path,
            [('q1', 0, 100, 0), ('q2', 0, 0, 4), ('q3', 0, 300, 0)],
            [('q1', 0, 5000, 16), ('q2', 0, 0, 4), ('q3', 0, 7000, 16)])
        assert pairs == [('q1', 100, 5000), ('q3', 300, 7000)]
        assert stats['valid'] == 2
        assert stats['unmappable'] == 2  # one unmapped read in each file

    def test_last_group_unresolvable(self, tmp_path):
        # both mates chimeric: no pair, and no pair from the supplementary alignments
        pairs, _ = self._pairs(
            tmp_path,
            [('q1', 0, 100, 0), ('q2', 0, 200, 0), ('q2', 0, 30000, 2048)],
            [('q1', 0, 5000, 16), ('q2', 0, 6000, 16), ('q2', 0, 60000, 2048)])
        assert pairs == [('q1', 100, 5000)]

    def test_last_group_chimeric(self, tmp_path):
        pairs, _ = self._pairs(
            tmp_path,
            [('q1', 0, 100, 0), ('q2', 0, 200, 0), ('q2', 0, 6100, 2048)],
            [('q1', 0, 5000, 16), ('q2', 0, 6000, 16)])
        assert pairs == [('q1', 100, 5000), ('q2', 200, 6000)]

    def test_trailing_unmapped_read_counted_once(self, tmp_path):
        _, stats = self._pairs(
            tmp_path,
            [('q1', 0, 100, 0), ('q2', 0, 0, 4)],
            [('q1', 0, 5000, 16), ('q2', 0, 6000, 16)])
        assert stats['unmappable'] == 1

    def test_lambda_pairs_unique(self):
        names = [r1.query_name for r1, _ in SamBamReadPairGenerator(LAMBDA_SAM1, LAMBDA_SAM2)]
        assert len(names) == len(set(names)) == 44


# ---------------------------------------------------------------------------
# Chimeric resolution without mate flags
# ---------------------------------------------------------------------------

class _Read(object):
    def __init__(self, reference_id, pos, alen=50):
        self.reference_id = reference_id
        self.pos = pos
        self.alen = alen


class TestResolveChimericFallback:
    resolve = staticmethod(PairedSamBamReadPairGenerator.resolve_chimeric)

    @pytest.mark.parametrize('refs', [(0, 0, 1), (0, 1, 1), (0, 1, 0)])
    def test_inter_chromosomal_far(self, refs):
        # the two reads on the same chromosome are far apart
        reads = [_Read(ref, pos) for ref, pos in zip(refs, (100000, 200000, 300000))]
        assert self.resolve(reads) == (None, None, False)

    @pytest.mark.parametrize('positions,expected', [
        ((10000, 10100, 50000), (0, 2)),   # 0 and 1 at the same locus
        ((10000, 50000, 10100), (1, 2)),   # 0 and 2 at the same locus
        ((50000, 10000, 10100), (0, 1)),   # 1 and 2 at the same locus
    ])
    def test_intra_chromosomal(self, positions, expected):
        reads = [_Read(0, pos) for pos in positions]
        read1, read2, is_chimeric = self.resolve(reads)
        assert (read1, read2) == (reads[expected[0]], reads[expected[1]])
        assert is_chimeric

    @pytest.mark.parametrize('positions', [(10000, 50000, 90000), (10000, 10100, 10200)])
    def test_intra_chromosomal_ambiguous(self, positions):
        read1, read2, _ = self.resolve([_Read(0, pos) for pos in positions])
        assert read1 is None and read2 is None

    def test_more_than_three_alignments(self):
        assert self.resolve([_Read(0, i * 100000) for i in range(4)]) == (None, None, False)

    def test_sam_file_without_mate_flags(self, tmp_path):
        # no read1/read2 flags: resolve by position, also from an open file
        sam = str(tmp_path / 'paired.sam')
        _write_sam(sam, [('q1', 0, 100, 0), ('q1', 0, 5000, 16),
                         ('q2', 0, 10000, 0), ('q2', 0, 10100, 2048), ('q2', 0, 60000, 16)],
                   SAM_HEADER)
        with pysam.AlignmentFile(sam) as f:
            generator = PairedSamBamReadPairGenerator(f)
            pairs = [(r1.query_name, r1.reference_start, r2.reference_start) for r1, r2 in generator]
        assert pairs == [('q1', 100, 5000), ('q2', 10000, 60000)]


# ---------------------------------------------------------------------------
# Loader workers and edge cases of storing pairs
# ---------------------------------------------------------------------------

class TestSamLoaderEdgeCases:
    def test_partitions_and_unknown_positions(self, tmp_path):
        # fragments 0 and 1 in partition 1, fragment 2 in partition 2
        pairs = ReadPairs(partition_strategy=[0, 2])
        pairs.add_regions([GenomicRegion(chromosome='chr1', start=i * 1000 + 1, end=(i + 1) * 1000)
                           for i in range(3)])
        sam1, sam2 = str(tmp_path / 'r1.sam'), str(tmp_path / 'r2.sam')
        _write_sam(sam1, [('q1', 0, 2500, 0),    # mate 1 in the later partition
                          ('q2', 1, 100, 0),     # chromosome without fragments
                          ('q3', 0, 50000, 0)],  # beyond the last fragment
                   SAM_HEADER)
        _write_sam(sam2, [('q1', 0, 10, 0), ('q2', 0, 100, 0), ('q3', 0, 100, 0)], SAM_HEADER)
        try:
            pairs.add_read_pairs_from_sam(sam1, sam2, threads=1)
            assert len(pairs) == 1
            pair = pairs[0]
            assert (pair.left.position, pair.left.fragment.ix) == (10, 0)
            assert (pair.right.position, pair.right.fragment.ix) == (2500, 2)
        finally:
            pairs.close()

    def test_tmpdir_is_cleaned_up(self, tmp_path):
        pairs = _lambda_read_pairs()
        try:
            pairs.add_read_pairs_from_sam(LAMBDA_SAM1, LAMBDA_SAM2, threads=1, tmpdir=str(tmp_path))
            assert len(pairs) == 44
            assert os.listdir(str(tmp_path)) == []
        finally:
            pairs.close()

    def test_read_stats_accumulate_sam(self):
        pairs = _lambda_read_pairs()
        try:
            pairs.add_read_pairs_from_sam(LAMBDA_SAM1, LAMBDA_SAM2, threads=1)
            first = dict(pairs.meta.read_filter_stats)
            pairs.add_read_pairs_from_sam(LAMBDA_SAM1, LAMBDA_SAM2, threads=1)
            assert len(pairs) == 88
            assert dict(pairs.meta.read_filter_stats) == {k: 2 * v for k, v in first.items()}
        finally:
            pairs.close()

    def test_read_stats_accumulate_generator(self):
        pairs = _lambda_read_pairs()
        try:
            for _ in range(2):
                pairs.add_read_pairs(SamBamReadPairGenerator(LAMBDA_SAM1, LAMBDA_SAM2), threads=1)
            assert len(pairs) == 88
            assert pairs.meta.read_filter_stats['valid'] == 88
            assert sorted(p.ix for p in pairs.pairs()) == list(range(88))
        finally:
            pairs.close()

    def test_fragment_info_file_blank_lines(self, tmp_path):
        file_name = str(tmp_path / 'info.txt')
        with open(file_name, 'w') as f:
            f.write('\n0\t10\t1\t0\t0\t1\t1000\t0\t2500\t-1\t2\t0\t2001\t3000\n\n')
        pairs = _small_read_pairs()
        try:
            pairs.load_read_pairs_fragment_info_file(file_name)
            pairs.flush()
            assert len(pairs) == 1
        finally:
            pairs.close()


class TestTxtLoaderEdgeCases:
    def test_unknown_positions_are_skipped(self):
        read_pairs = [(MinimalRead('chr1', 10, '+'), MinimalRead('chr1', 2500, '-')),
                      (MinimalRead('chrX', 10, '+'), MinimalRead('chr1', 2500, '-')),
                      (MinimalRead('chr1', 10, '+'), MinimalRead('chr1', 99999, '-'))]
        pairs = _small_read_pairs()
        try:
            pairs.add_read_pairs(read_pairs, threads=1)
            assert len(pairs) == 1
        finally:
            pairs.close()

    def test_no_output_warning(self, caplog):
        read_pairs = [(MinimalRead(LAMBDA_CHROMOSOME, 1000, '+'),
                       MinimalRead(LAMBDA_CHROMOSOME, 20000, '-'))]
        pairs = _lambda_read_pairs()
        try:
            with caplog.at_level(logging.WARNING, logger='fanc.pairs'):
                infos = list(pairs._read_pairs_fragment_info(_SlowIterable(read_pairs, delay=3),
                                                             threads=1, timeout=1))
            assert len(infos) == 1
            assert 'No read pairs received for 1s' in caplog.text
        finally:
            pairs.close()

    def test_add_read_pair_outside_regions(self):
        pairs = _small_read_pairs()
        try:
            with pytest.raises(ValueError, match='No matching region'):
                pairs.add_read_pair((MinimalRead('chr1', 10, '+'), MinimalRead('chr1', 99999, '+')))
        finally:
            pairs.close()


class _FakeMonitor(object):
    def __init__(self):
        self.count = 0
        self.generating = True

    def increment(self):
        self.count += 1

    def set_generating_pairs(self, value):
        self.generating = value


class TestProducerThreads:
    def test_read_pairs_worker_raises_without_error_list(self):
        def broken():
            yield MinimalRead('chr1', 10, '+'), MinimalRead('chr1', 20, '+')
            raise OSError('read error')

        monitor = _FakeMonitor()
        with pytest.raises(OSError, match='read error'):
            _read_pairs_worker(broken(), queue.Queue(), monitor, batch_size=10)
        assert not monitor.generating

    def test_read_pairs_worker_stops_on_last_batch(self):
        stop = threading.Event()
        stop.set()
        monitor = _FakeMonitor()
        input_queue = queue.Queue(maxsize=1)
        input_queue.put('full')
        _read_pairs_worker([(MinimalRead('chr1', 10, '+'), MinimalRead('chr1', 20, '+'))],
                           input_queue, monitor, batch_size=10, stop_event=stop)
        assert monitor.count == 0
        assert not monitor.generating

    def test_split_sam_worker_raises_without_error_list(self, tmp_path):
        monitor = _FakeMonitor()
        missing = str(tmp_path / 'missing.sam')
        with pytest.raises(Exception):
            _split_sam_worker(missing, missing, queue.Queue(), monitor)
        assert not monitor.generating

    def test_monitor_with_own_manager(self):
        monitor = Monitor()
        assert monitor.is_generating_pairs()
        monitor.set_generating_pairs(False)
        assert not monitor.is_generating_pairs()
        monitor.increment()
        assert monitor.value() == 1


# ---------------------------------------------------------------------------
# Small API pieces
# ---------------------------------------------------------------------------

class TestReadPairsApi:
    def setup_method(self, method):
        self.pairs = _lambda_read_pairs()
        self.pairs.add_read_pairs(SamBamReadPairGenerator(LAMBDA_SAM1, LAMBDA_SAM2), threads=1)

    def teardown_method(self, method):
        self.pairs.close()

    def test_index_out_of_range(self):
        with pytest.raises(IndexError):
            self.pairs.get_edge(44)
        with pytest.raises(IndexError):
            self.pairs[-45]

    def test_invalid_index_type(self):
        with pytest.raises(TypeError, match='integers or slices'):
            self.pairs['0']

    def test_pairs_by_chromosomes(self):
        by_chromosomes = list(self.pairs.pairs_by_chromosomes(LAMBDA_CHROMOSOME, LAMBDA_CHROMOSOME))
        assert len(by_chromosomes) == 44

    def test_filter_statistics_without_read_stats(self):
        pairs = _small_read_pairs()
        try:
            pairs.add_read_pair((MinimalRead('chr1', 10, '+'), MinimalRead('chr1', 2500, '-')))
            stats = pairs.filter_statistics()
            assert stats['valid'] == 1
            assert stats['total'] == 1
        finally:
            pairs.close()

    def test_filter_outward_automatic_threshold(self, monkeypatch):
        # outward pairs are over-represented below 1000 bp
        biases = ([100, 1000, 5000], [0.5, 0.5, 0.5], [0.9, 0.5, 0.5], [1000, 1000, 1000])
        monkeypatch.setattr(ReadPairs, 'get_ligation_structure_biases', lambda self, **kwargs: biases)
        applied = []
        monkeypatch.setattr(ReadPairs, 'filter', lambda self, f, queue=False: applied.append(f))
        self.pairs.filter_outward()
        assert isinstance(applied[0], OutwardPairsFilter)
        assert applied[0].minimum_distance == 1000

    def test_filter_outward_no_automatic_threshold(self, monkeypatch):
        biases = ([100, 1000], [0.5, 0.5], [0.9, 0.9], [1000, 1000])
        monkeypatch.setattr(ReadPairs, 'get_ligation_structure_biases', lambda self, **kwargs: biases)
        with pytest.raises(Exception, match='Could not automatically detect'):
            self.pairs.filter_outward()

    def test_filter_ligation_products(self, monkeypatch):
        applied = []
        monkeypatch.setattr(ReadPairs, 'filter', lambda self, f, queue=False: applied.append((f, queue)))
        self.pairs.filter_ligation_products(inward_threshold=1000, outward_threshold=2000, queue=True)
        assert [(type(f).__name__, f.minimum_distance, q) for f, q in applied] == [
            ('InwardPairsFilter', 1000, True), ('OutwardPairsFilter', 2000, True)]


class TestFragmentReadPieces:
    fragment = GenomicRegion(chromosome='chr1', start=1001, end=2000, ix=1)

    @pytest.mark.parametrize('strand,distance', [(1, 700), (-1, 299), (0, 299)])
    def test_re_distance(self, strand, distance):
        assert FragmentRead(self.fragment, position=1300, strand=strand).re_distance() == distance

    def test_unknown_strand_nearest_end(self):
        assert FragmentRead(self.fragment, position=1900, strand=0).re_distance() == 100

    def test_repr(self):
        assert repr(FragmentRead(self.fragment, position=1300, strand=-1)) == 'chr1: 1001-(1300[-1])-2000'

    def test_pair_indexing_and_repr(self):
        left = FragmentRead(self.fragment, position=1300, strand=1)
        right = FragmentRead(GenomicRegion(chromosome='chr1', start=5001, end=6000, ix=5),
                             position=5500, strand=-1)
        pair = FragmentReadPair(left, right)
        assert pair[0] is left and pair[1] is right
        with pytest.raises(KeyError):
            pair[2]
        assert repr(pair) == '{} -- {}'.format(repr(left), repr(right))

    def test_lazy_fragment_static_index(self):
        pairs = _small_read_pairs()
        try:
            assert LazyFragment({}, pairs, ix=7).ix == 7
        finally:
            pairs.close()
