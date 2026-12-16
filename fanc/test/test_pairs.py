import os.path
import pytest
from fanc.pairs import SamBamReadPairGenerator, ReadPairs, UnmappedFilter, FragmentReadPair, \
    FragmentRead, InwardPairsFilter, OutwardPairsFilter, ContaminantFilter, QualityFilter, \
    BwaMemQualityFilter, ReDistanceFilter, SelfLigationFilter, LazyFragment, LazyFragmentRead, \
    PCRDuplicateFilter, PairedSamBamReadPairGenerator, MinimalRead
from genomic_regions import GenomicRegion
from fanc.regions import Genome, Chromosome
from fanc.general import Mask
import numpy as np


class TestReadPairs:
    @classmethod
    def setup_method(self, method):
        self.dir = os.path.dirname(os.path.realpath(__file__))
        sam1_file = os.path.join(self.dir, "test_pairs", "lambda_reads1_sort.sam")
        sam2_file = os.path.join(self.dir, "test_pairs", "lambda_reads2_sort.sam")
        pair_generator = SamBamReadPairGenerator(sam1_file, sam2_file)
        self.pairs = ReadPairs()
        self.genome = Genome.from_folder(os.path.join(self.dir, "test_pairs", "lambda_genome"))
        regions = self.genome.get_regions(1000)
        self.pairs.add_regions(regions.regions)
        regions.close()
        self.pairs.add_read_pairs(pair_generator)
        self.pairs_class = ReadPairs

    def teardown_method(self, method):
        self.genome.close()
        self.pairs.close()

    def test_select(self):
        # read positions are 5' ends: reverse strand reads report their
        # rightmost aligned base (e.g. 41038 + 76M -> 41113)
        pair = self.pairs[11]
        assert isinstance(pair, FragmentReadPair)
        assert pair.left.position == 40883
        assert pair.right.position == 41113
        assert pair.left.strand == 1
        assert pair.right.strand == -1
        assert isinstance(pair.left.fragment, GenomicRegion)
        assert isinstance(pair.right.fragment, GenomicRegion)
        assert pair.left.fragment.start == 40001
        assert pair.left.fragment.end == 41000
        assert pair.left.fragment.chromosome == 'gi|9626243|ref|NC_001416.1|'
        assert pair.right.fragment.start == 41001
        assert pair.right.fragment.end == 42000
        assert pair.right.fragment.chromosome == 'gi|9626243|ref|NC_001416.1|'

        pair = self.pairs[21]
        assert isinstance(pair, FragmentReadPair)
        assert pair.left.position == 19616
        assert pair.right.position == 19925
        assert pair.left.strand == 1
        assert pair.right.strand == -1
        assert isinstance(pair.left.fragment, GenomicRegion)
        assert isinstance(pair.right.fragment, GenomicRegion)
        assert pair.left.fragment.start == 19001
        assert pair.left.fragment.end == 20000
        assert pair.left.fragment.chromosome == 'gi|9626243|ref|NC_001416.1|'
        assert pair.right.fragment.start == 19001
        assert pair.right.fragment.end == 20000
        assert pair.right.fragment.chromosome == 'gi|9626243|ref|NC_001416.1|'

        pair = self.pairs[-1]
        assert isinstance(pair, FragmentReadPair)
        assert pair.left.position == 5066
        assert pair.right.position == 5308
        assert pair.left.strand == 1
        assert pair.right.strand == -1
        assert isinstance(pair.left.fragment, GenomicRegion)
        assert isinstance(pair.right.fragment, GenomicRegion)
        assert pair.left.fragment.start == 5001
        assert pair.left.fragment.end == 6000
        assert pair.left.fragment.chromosome == 'gi|9626243|ref|NC_001416.1|'
        assert pair.right.fragment.start == 5001
        assert pair.right.fragment.end == 6000
        assert pair.right.fragment.chromosome == 'gi|9626243|ref|NC_001416.1|'

    def test_iter(self):
        for pair in self.pairs:
            assert isinstance(pair, FragmentReadPair)
            assert isinstance(pair.left, FragmentRead)
            assert isinstance(pair.right, FragmentRead)
            assert isinstance(pair.left.fragment, GenomicRegion)
            assert isinstance(pair.right.fragment, GenomicRegion)
            assert pair.left.position > 0 or pair.left.position == -1
            assert pair.right.position > 0 or pair.right.position == -1
            assert pair.left.strand == -1 or pair.left.strand == 1
            assert pair.right.strand == -1 or pair.right.strand == 1

            assert 0 < pair.left.fragment.start <= pair.left.fragment.end
            assert 0 < pair.right.fragment.start <= pair.right.fragment.end
            if pair.left.position > 0:
                assert pair.left.fragment.start <= pair.left.position <= pair.left.fragment.end
            if pair.right.position > 0:
                assert pair.right.fragment.start <= pair.right.position <= pair.right.fragment.end

    def test_len(self):
        assert len(self.pairs) == 44

    def test_auto_mindist(self):
        ad = self.pairs_class._auto_dist
        np.random.seed(101)
        x = np.linspace(1, 100, 10)
        i = [4.0, 3.0, 1.0, 1.2, 0.4, 0.8, 0.5, 0.4, 0.6, 0.5, 0.6, 0.5, 0.5, 0.5]
        o = [0.2, 0.4, 0.3, 0.6, 0.5, 0.4, 0.5, 0.5, 0.6, 0.5, 0.5, 0.4, 0.5, 0.5]
        b = np.random.normal(500, 200, 14).astype(int)
        assert ad(x, i, b, 0.05) == 67
        assert ad(x, o, b, 0.05) == 45

    def test_filter_inward(self):
        mask = self.pairs.add_mask_description('inwards', 'Mask read pairs that are inward '
                                                          'facing and closer than 100bp')
        in_filter = InwardPairsFilter(minimum_distance=100, mask=mask)

        assert len(self.pairs) == 44
        self.pairs.filter(in_filter)

        # all close pairs in this data set face inward in genomic order (18 when
        # reads on the same fragment were classified in mate order, AUDIT PAIRS-12)
        assert len(self.pairs) == 2

    def test_filter_outward(self):
        mask = self.pairs.add_mask_description('outwards', 'Mask read pairs that are outward '
                                                           'facing and closer than 100bp')
        out_filter = OutwardPairsFilter(minimum_distance=100, mask=mask)

        assert len(self.pairs) == 44
        self.pairs.filter(out_filter)
        # no outward pairs (28 with mate-order classification, AUDIT PAIRS-12)
        assert len(self.pairs) == 44

    def test_filter_redist(self):
        mask = self.pairs.add_mask_description('re-dist',
                                               'Mask read pairs where one half maps more '
                                               'than 100bp away from both RE sites')
        re_filter = ReDistanceFilter(maximum_distance=300, mask=mask)

        assert len(self.pairs) == 44
        self.pairs.filter(re_filter)
        # strand-aware distance from 5' ends (10 with the old nearest-site distance)
        assert len(self.pairs) == 4

    def test_filter_re_dist_convenience(self):
        self.pairs.filter_re_dist(300)
        assert len(self.pairs) == 4
        description = self.pairs.get_mask('restriction site distance').description
        assert 'nearest' not in description
        assert "5' ends to the RE site they point towards exceeds 300" in description

    def test_filter_self_ligated(self):
        mask = self.pairs.add_mask_description('self_ligated', 'Mask read pairs that represent self-ligated fragments')
        self_ligation_filter = SelfLigationFilter(mask=mask)

        assert len(self.pairs) == 44
        self.pairs.filter(self_ligation_filter)
        assert len(self.pairs) == 7

    def test_get_ligation_structure_biases(self):
        sam_file1 = os.path.join(self.dir, "test_matrix", "yeast.sample.chrI.1_sorted.sam")
        sam_file2 = os.path.join(self.dir, "test_matrix", "yeast.sample.chrI.2_sorted.sam")

        chrI = Chromosome.from_fasta(os.path.join(self.dir, "test_matrix", "chrI.fa"))
        genome = Genome(chromosomes=[chrI])
        pairs = self.pairs_class()
        regions = genome.get_regions('HindIII')
        pairs.add_regions(regions.regions)
        pair_generator = SamBamReadPairGenerator(sam_file1, sam_file2)
        pairs.add_read_pairs(pair_generator)
        genome.close()
        regions.close()

        x, i, o, b = pairs.get_ligation_structure_biases(sampling=200, skip_self_ligations=False)
        assert len(x) == len(i) == len(o) == len(b) == 3
        # fragments end before the cut site (A^AGCTT), reads at the cut start the next fragment
        assert x.tolist() == [494, 4487, 19399]
        assert i.tolist() == [2.616915422885572, 0.8059701492537313, 0.6417910447761194]
        assert o.tolist() == [0.2537313432835821, 0.24378109452736318, 0.46766169154228854]
        assert b.tolist() == [778, 412, 424]
        pairs.close()

    def test_re_dist(self):
        read1 = FragmentRead(GenomicRegion(chromosome='chr1', start=1, end=1000), position=200, strand=-1)
        assert read1.re_distance() == 199
        # reverse strand read points towards the fragment start, not the nearer end
        read2 = FragmentRead(GenomicRegion(chromosome='chr1', start=1, end=1000), position=990, strand=-1)
        assert read2.re_distance() == 989

    def test_iterate_exclude_filters(self):
        mask = self.pairs.add_mask_description('inwards', 'Mask read pairs that are inward '
                                                          'facing and closer than 100bp')
        in_filter = InwardPairsFilter(minimum_distance=100, mask=mask)
        self.pairs.filter(in_filter)
        mask = self.pairs.add_mask_description('outwards', 'Mask read pairs that are outward '
                                                           'facing and closer than 100bp')
        out_filter = OutwardPairsFilter(minimum_distance=100, mask=mask)
        self.pairs.filter(out_filter)
        mask = self.pairs.add_mask_description('re-dist',
                                               'Mask read pairs where one half maps more '
                                               'than 300bp away from both RE sites')
        re_filter = ReDistanceFilter(maximum_distance=300, mask=mask)
        self.pairs.filter(re_filter)
        assert len(self.pairs) == 0
        assert len(list(self.pairs.pairs(excluded_filters=['inwards', 'outwards', 're-dist']))) == 44
        assert len(list(self.pairs.pairs(excluded_filters=['inwards', 'outwards']))) == 4
        # values verified from the raw SAM files with genomic-order classification
        assert len(list(self.pairs.pairs(excluded_filters=['inwards', 're-dist']))) == 44
        assert len(list(self.pairs.pairs(excluded_filters=['outwards', 're-dist']))) == 2
        assert len(list(self.pairs.pairs(excluded_filters=['inwards']))) == 4
        assert len(list(self.pairs.pairs(excluded_filters=['outwards']))) == 0
        assert len(list(self.pairs.pairs(excluded_filters=['re-dist']))) == 2
        assert len(list(self.pairs.pairs(excluded_filters=[in_filter, re_filter]))) == 44
        assert len(list(self.pairs.pairs(excluded_filters=[in_filter, mask]))) == 44
        assert len(list(self.pairs.pairs(excluded_filters=[in_filter, 3]))) == 44


class TestFragmentRead:
    def setup_method(self, method):
        fragment1 = GenomicRegion(start=1, end=1000, chromosome='chr1', strand=1, ix=0)
        fragment2 = GenomicRegion(start=1001, end=2000, chromosome='chr2', strand=-1, ix=1)
        self.read1 = FragmentRead(fragment1, position=500, strand=1)
        self.read2 = FragmentRead(fragment2, position=1200, strand=1)

        class DummyPairs(object):
            def __init__(self):
                self._ix_to_chromosome = {
                    0: 'chr1',
                    1: 'chr2'
                }

        row = dict()
        row['ix'] = 0
        row['left_read_position'] = 500
        row['left_read_strand'] = 1
        row['left_fragment'] = 0
        row['left_fragment_start'] = 1
        row['left_fragment_end'] = 1000
        row['left_fragment_chromosome'] = 0
        row['right_read_position'] = 1200
        row['right_read_strand'] = -1
        row['right_fragment'] = 1
        row['right_fragment_start'] = 1001
        row['right_fragment_end'] = 2000
        row['right_fragment_chromosome'] = 1
        dummy_pairs = DummyPairs()
        self.lazy_read1 = LazyFragmentRead(row, dummy_pairs, side='left')
        self.lazy_read2 = LazyFragmentRead(row, dummy_pairs, side='right')

    def test_attributes(self):
        assert isinstance(self.read1.fragment, GenomicRegion)
        assert self.read1.fragment.chromosome == 'chr1'
        assert self.read1.fragment.start == 1
        assert self.read1.fragment.end == 1000
        assert self.read1.fragment.strand == 1
        assert self.read1.position == 500
        assert self.read1.strand == 1

    def test_lazy_attributes(self):
        assert isinstance(self.lazy_read1.fragment, GenomicRegion)
        assert self.lazy_read1.fragment.chromosome == 'chr1'
        assert self.lazy_read1.fragment.start == 1
        assert self.lazy_read1.fragment.end == 1000
        assert self.lazy_read1.fragment.strand == 1
        assert self.lazy_read1.position == 500
        assert self.lazy_read1.strand == 1

        assert isinstance(self.lazy_read2.fragment, GenomicRegion)
        assert self.lazy_read2.fragment.chromosome == 'chr2'
        assert self.lazy_read2.fragment.start == 1001
        assert self.lazy_read2.fragment.end == 2000
        assert self.lazy_read2.fragment.strand == 1
        assert self.lazy_read2.position == 1200
        assert self.lazy_read2.strand == -1


class TestFragmentReadPair:

    def test_convenience_functions(self):
        pair = FragmentReadPair(
            FragmentRead(
                GenomicRegion(start=1, end=1000, chromosome='chr1'),
                position=500, strand=1
            ),
            FragmentRead(
                GenomicRegion(start=10001, end=11000, chromosome='chr1'),
                position=10500, strand=-1
            )
        )
        assert pair.is_same_chromosome()
        assert pair.get_gap_size() == 9001
        assert pair.is_inward_pair()
        assert not pair.is_outward_pair()
        assert not pair.is_same_fragment()
        assert not pair.is_same_pair()

        pair = FragmentReadPair(
            FragmentRead(
                GenomicRegion(start=1, end=1000, chromosome='chr1'),
                position=500, strand=1
            ),
            FragmentRead(
                GenomicRegion(start=1, end=1000, chromosome='chr1'),
                position=600, strand=1
            )
        )
        assert pair.is_same_chromosome()
        assert pair.get_gap_size() == 0
        assert not pair.is_inward_pair()
        assert not pair.is_outward_pair()
        assert pair.is_same_fragment()
        assert pair.is_same_pair()

        pair = FragmentReadPair(
            FragmentRead(
                GenomicRegion(start=1, end=1000, chromosome='chr1'),
                position=500, strand=-1
            ),
            FragmentRead(
                GenomicRegion(start=1, end=1000, chromosome='chr2'),
                position=600, strand=1
            )
        )
        assert not pair.is_same_chromosome()
        assert pair.get_gap_size() is None
        assert not pair.is_inward_pair()
        assert not pair.is_outward_pair()
        assert not pair.is_same_fragment()
        assert not pair.is_same_pair()

        pair = FragmentReadPair(
            FragmentRead(
                GenomicRegion(start=1, end=1000, chromosome='chr1'),
                position=500, strand=-1
            ),
            FragmentRead(
                GenomicRegion(start=1001, end=2000, chromosome='chr1'),
                position=1200, strand=1
            )
        )
        assert pair.is_same_chromosome()
        assert pair.get_gap_size() == 0
        assert not pair.is_inward_pair()
        assert pair.is_outward_pair()
        assert not pair.is_same_fragment()
        assert not pair.is_same_pair()


class TestFileOpsFragmentMappedReadPairs:
    def test_tmp_with(self, tmpdir):
        filename = str(tmpdir) + "/test.file"
        with ReadPairs(file_name=filename, mode='a', tmpdir='/tmp') as f:
            assert not os.path.isfile(filename)
            assert os.path.isfile(f.tmp_file_name)
        assert os.path.isfile(filename)
        assert not os.path.isfile(f.tmp_file_name)

    def test_tmp_with_exception(self, tmpdir):
        filename = str(tmpdir) + "/test.file"
        with pytest.raises(Exception):
            with ReadPairs(file_name=filename, mode='a', tmpdir='/tmp') as f:
                assert not os.path.isfile(filename)
                assert os.path.isfile(f.tmp_file_name)
                try:
                    raise Exception
                except Exception:
                    assert not os.path.isfile(filename)
                    assert not os.path.isfile(f.tmp_file_name)




# ---------------------------------------------------------------------------
# Regression tests for bugs found in the code audit (finding IDs in docstrings)
# ---------------------------------------------------------------------------

def _synthetic_pairs(pair_specs, n_fragments=10, fragment_size=1000):
    """
    Build an in-memory ReadPairs object on a single chromosome 'chr1' with
    equally sized fragments. pair_specs is a list of tuples
    (fragment1, position1, strand1, fragment2, position2, strand2).
    """
    regions = [GenomicRegion(chromosome='chr1', start=i * fragment_size + 1,
                             end=(i + 1) * fragment_size)
               for i in range(n_fragments)]
    pairs = ReadPairs()
    pairs.add_regions(regions, preserve_attributes=False)
    for f1, p1, s1, f2, p2, s2 in pair_specs:
        r1, r2 = regions[f1], regions[f2]
        pairs._add_infos((p1, s1, f1, 0, r1.start, r1.end),
                         (p2, s2, f2, 0, r2.start, r2.end))
    pairs.flush()
    return pairs


class TestPCRDuplicateFilterRegression:
    """AUDIT FILT-1: duplicates must be found regardless of interleaved pairs."""

    def test_exact_duplicate_with_interleaved_pair(self):
        # A and C are exact duplicates, B shares only the left position
        pairs = _synthetic_pairs([(0, 100, 1, 5, 5100, -1),   # A
                                  (0, 100, 1, 8, 8100, -1),   # B
                                  (0, 100, 1, 5, 5100, -1)])  # C
        try:
            f = PCRDuplicateFilter(pairs=pairs, threshold=0)
            assert f.duplicates_set == {2}
        finally:
            pairs.close()

    def test_near_duplicate_within_threshold(self):
        pairs = _synthetic_pairs([(0, 100, 1, 5, 5100, -1),   # A
                                  (0, 100, 1, 8, 8100, -1),   # B
                                  (0, 101, 1, 5, 5102, -1),   # C: within 2bp of A
                                  (0, 104, 1, 5, 5100, -1)])  # D: left 4bp from A -> not dup
        try:
            f = PCRDuplicateFilter(pairs=pairs, threshold=2)
            assert f.duplicates_set == {2}
        finally:
            pairs.close()

    def test_unsorted_input_order(self):
        # duplicates far apart in table order, separated by many other pairs
        specs = [(0, 100, 1, 5, 5100, -1)]
        specs += [(0, 100, 1, 6, 6000 + i * 10, -1) for i in range(20)]
        specs += [(0, 100, 1, 5, 5100, -1)]
        pairs = _synthetic_pairs(specs)
        try:
            f = PCRDuplicateFilter(pairs=pairs, threshold=0)
            assert f.duplicates_set == {21}
        finally:
            pairs.close()

    def test_empty_pairs_object(self):
        pairs = _synthetic_pairs([])
        try:
            f = PCRDuplicateFilter(pairs=pairs, threshold=2)
            assert len(f.duplicates_set) == 0
        finally:
            pairs.close()


class _MockRead(object):
    def __init__(self, reference_id, pos, alen=50):
        self.reference_id = reference_id
        self.pos = pos
        self.alen = alen


class TestResolveChimeric:
    """AUDIT PAIRS-3: chained comparison in resolve_chimeric."""

    def test_two_reads(self):
        r1, r2 = _MockRead(0, 100), _MockRead(1, 500)
        assert PairedSamBamReadPairGenerator.resolve_chimeric([r1, r2]) == (r1, r2, False)

    @pytest.mark.parametrize("refs,near,expected", [
        # (chromosomes of reads 0, 1, 2), which two reads are close together,
        # indices of the expected returned pair
        ((0, 0, 1), (0, 1), (0, 2)),
        ((0, 1, 1), (1, 2), (0, 1)),
        ((0, 1, 0), (0, 2), (1, 2)),  # previously unreachable branch
    ])
    def test_three_reads_inter_chromosomal(self, refs, near, expected):
        positions = [100000, 200000, 300000]
        positions[near[1]] = positions[near[0]] + 100
        reads = [_MockRead(ref, pos) for ref, pos in zip(refs, positions)]
        read1, read2, is_chimeric = PairedSamBamReadPairGenerator.resolve_chimeric(reads)
        assert (read1, read2) == (reads[expected[0]], reads[expected[1]])
        assert is_chimeric

    def test_three_reads_three_chromosomes(self):
        reads = [_MockRead(0, 100), _MockRead(1, 100), _MockRead(2, 100)]
        read1, read2, _ = PairedSamBamReadPairGenerator.resolve_chimeric(reads)
        assert read1 is None and read2 is None


def _write_sam(file_name, reads, header):
    import pysam
    with pysam.AlignmentFile(file_name, 'w', header=header) as f:
        for qname, ref, pos, flag in reads:
            a = pysam.AlignedSegment()
            a.query_name = qname
            a.flag = flag
            a.query_sequence = 'A' * 30
            a.query_qualities = pysam.qualitystring_to_array('I' * 30)
            if flag & 4:
                a.reference_id = -1
                a.reference_start = -1
            else:
                a.reference_id = ref
                a.reference_start = pos
                a.cigarstring = '30M'
                a.mapping_quality = 60
            f.write(a)


class TestSplitSamPairs:
    """AUDIT PAIRS-2: a mate without mapped alignments must not produce a pair."""

    header = {'HD': {'VN': '1.0', 'SO': 'queryname'},
              'SQ': [{'LN': 100000, 'SN': 'chr1'}, {'LN': 100000, 'SN': 'chr2'}]}

    def _pairs_from(self, tmpdir, reads1, reads2):
        import pysam
        from fanc.tools.files import split_sam_pairs
        sam1, sam2 = os.path.join(str(tmpdir), 'r1.sam'), os.path.join(str(tmpdir), 'r2.sam')
        _write_sam(sam1, reads1, self.header)
        _write_sam(sam2, reads2, self.header)
        names = []
        total, unmappable = 0, 0
        for chunk, n, u in split_sam_pairs(sam1, sam2, os.path.join(str(tmpdir), 'split')):
            total += n
            unmappable += u
            for read1, read2 in PairedSamBamReadPairGenerator(chunk):
                names.append((read1.query_name, read1.reference_name, read2.reference_name))
        return names, total, unmappable

    def test_chimeric_mate_with_unmapped_partner(self, tmpdir):
        names, total, unmappable = self._pairs_from(
            tmpdir,
            [('q1', 0, 1000, 0), ('q1', 1, 5000, 2048), ('q2', 0, 20000, 0)],
            [('q1', -1, -1, 4), ('q2', 0, 30000, 16)])
        assert names == [('q2', 'chr1', 'chr1')]
        assert total == 1
        assert unmappable == 1

    def test_secondary_alignments_with_unmapped_partner(self, tmpdir):
        names, _, _ = self._pairs_from(
            tmpdir,
            [('q1', 0, 1000, 0), ('q1', 1, 5000, 256), ('q2', 0, 20000, 0)],
            [('q1', -1, -1, 4), ('q2', 0, 30000, 16)])
        assert [n[0] for n in names] == ['q2']

    def test_regular_chimeric_pair_kept(self, tmpdir):
        # mate 1 split: chr1 part and a chr2 part next to mate 2
        names, _, _ = self._pairs_from(
            tmpdir,
            [('q1', 0, 1000, 0), ('q1', 1, 5000, 2048)],
            [('q1', 1, 5100, 16)])
        assert len(names) == 1
        assert set(names[0][1:]) == {'chr1', 'chr2'}


class TestMinimalReadStrand:
    """AUDIT PAIRS-4: strand strings must be parsed correctly."""

    @pytest.mark.parametrize("strand,expected", [
        ('+', 1), ('-', -1), ('1', 1), ('+1', 1), ('-1', -1), ('.', 1), (1, 1), (-1, -1),
    ])
    def test_strand(self, strand, expected):
        read = MinimalRead('chr1', 100, strand)
        assert (-1 if read.flag & 16 else 1) == expected
        assert not read.flag & 4  # must never look unmapped


class TestReadPairErrorPropagation:
    """AUDIT PAIRS-1: errors while reading input must not be swallowed."""

    lambda_chromosome = 'gi|9626243|ref|NC_001416.1|'

    def _lambda_pairs(self):
        pairs = ReadPairs()
        pairs.add_regions([GenomicRegion(chromosome=self.lambda_chromosome,
                                         start=i * 1000 + 1, end=min((i + 1) * 1000, 48502))
                           for i in range(49)], preserve_attributes=False)
        return pairs

    def test_malformed_txt_line(self, tmpdir):
        from fanc.pairs import FourDNucleomePairGenerator
        file_name = os.path.join(str(tmpdir), 'bad.pairs.txt')
        with open(file_name, 'w') as f:
            f.write('## pairs format v1.0\n')
            f.write('#columns: readID chr1 pos1 chr2 pos2 strand1 strand2\n')
            for i in range(10):
                f.write('r{0}\t{1}\t{2}\t{1}\t{3}\t+\t-\n'.format(i, self.lambda_chromosome,
                                                                 1000 + i, 20000 + i))
            f.write('bad\t{0}\tNOTANINT\t{0}\t5\t+\t-\n'.format(self.lambda_chromosome))
        pairs = self._lambda_pairs()
        try:
            with pytest.raises(ValueError):
                pairs.add_read_pairs(FourDNucleomePairGenerator(file_name), threads=1)
        finally:
            pairs.close()

    def test_truncated_bam(self, tmpdir):
        import pysam
        test_dir = os.path.dirname(os.path.realpath(__file__))
        bams = []
        for i in (1, 2):
            sam = os.path.join(test_dir, 'test_pairs', 'lambda_reads{}_sort.sam'.format(i))
            bam = os.path.join(str(tmpdir), 'reads{}.bam'.format(i))
            with pysam.AlignmentFile(sam) as s, pysam.AlignmentFile(bam, 'wb', template=s) as b:
                for read in s:
                    b.write(read)
            bams.append(bam)
        truncated = os.path.join(str(tmpdir), 'reads1_truncated.bam')
        with open(bams[0], 'rb') as f:
            data = f.read()
        with open(truncated, 'wb') as f:
            f.write(data[:len(data) // 2])

        pairs = self._lambda_pairs()
        try:
            with pytest.raises((OSError, ValueError)):
                pairs.add_read_pairs_from_sam(truncated, bams[1], threads=1, check_sorted=False)
        finally:
            pairs.close()


class TestStrandAwareReDistance:
    """
    AUDIT FILT-2: the restriction site distance is measured from the read's
    5' end to the restriction site the read points towards (fragment end for
    reads on the + strand, fragment start for reads on the - strand).
    """
    fragment = GenomicRegion(chromosome='chr1', start=1, end=1000)

    @pytest.mark.parametrize("position,strand,expected", [
        (990, 1, 10),    # + strand, pointing towards the near site
        (200, 1, 800),   # + strand, pointing away from the near site
        (200, -1, 199),  # - strand, pointing towards the near site
        (990, -1, 989),  # - strand, pointing away from the near site
    ])
    def test_fragment_read(self, position, strand, expected):
        read = FragmentRead(self.fragment, position=position, strand=strand)
        assert read.re_distance() == expected

    def test_filter_reads_pointing_away(self):
        pairs = _synthetic_pairs([(0, 990, 1, 5, 5010, -1),   # both point at near sites: 10 + 9
                                  (0, 50, 1, 5, 5010, -1),    # left points away: 950 + 9
                                  (0, 990, 1, 5, 5950, -1)])  # right points away: 10 + 949
        try:
            mask = pairs.add_mask_description('re-dist', 'test')
            pairs.filter(ReDistanceFilter(maximum_distance=500, mask=mask))
            assert [pair.ix for pair in pairs.pairs()] == [0]
        finally:
            pairs.close()


class TestFivePrimePositions:
    """
    AUDIT FILT-2: read positions loaded from SAM/BAM are the 5' end of the
    alignment (leftmost base for + strand, rightmost base for - strand).
    """
    header = {'HD': {'VN': '1.0', 'SO': 'queryname'}, 'SQ': [{'LN': 20000, 'SN': 'chr1'}]}

    def _sam_files(self, tmpdir):
        sam1 = os.path.join(str(tmpdir), 'r1.sam')
        sam2 = os.path.join(str(tmpdir), 'r2.sam')
        # q1: mate1 + strand at 1000, mate2 - strand with leftmost base 5980,
        #     30M alignment -> 5' end at 6009, in the next 1kb fragment
        # q2: mate1 - strand at 2000 (5' end 2029), mate2 + strand at 8000
        _write_sam(sam1, [('q1', 0, 1000, 0), ('q2', 0, 2000, 16)], self.header)
        _write_sam(sam2, [('q1', 0, 5980, 16), ('q2', 0, 8000, 0)], self.header)
        return sam1, sam2

    def _pairs(self):
        pairs = ReadPairs()
        pairs.add_regions([GenomicRegion(chromosome='chr1', start=i * 1000 + 1, end=(i + 1) * 1000)
                           for i in range(20)], preserve_attributes=False)
        return pairs

    def _check(self, pairs):
        observed = sorted((p.left.position, p.left.strand, p.left.fragment.ix,
                           p.right.position, p.right.strand, p.right.fragment.ix)
                          for p in pairs.pairs())
        assert observed == [(1000, 1, 1, 6009, -1, 6),
                            (2029, -1, 2, 8000, 1, 8)]

    def test_sam_generator(self, tmpdir):
        sam1, sam2 = self._sam_files(tmpdir)
        pairs = self._pairs()
        try:
            pairs.add_read_pairs(SamBamReadPairGenerator(sam1, sam2), threads=1)
            self._check(pairs)
        finally:
            pairs.close()

    def test_split_sam(self, tmpdir):
        sam1, sam2 = self._sam_files(tmpdir)
        pairs = self._pairs()
        try:
            pairs.add_read_pairs_from_sam(sam1, sam2, threads=1)
            self._check(pairs)
        finally:
            pairs.close()


# ---------------------------------------------------------------------------
# Second audit pass of pairs.py (AUDIT.md section 3)
# ---------------------------------------------------------------------------

import gzip
import threading
import time

from fanc.pairs import ReadFilter, generate_pairs_split

TEST_DIR = os.path.dirname(os.path.realpath(__file__))
LAMBDA_CHROMOSOME = 'gi|9626243|ref|NC_001416.1|'
LAMBDA_SAM1 = os.path.join(TEST_DIR, 'test_pairs', 'lambda_reads1_sort.sam')
LAMBDA_SAM2 = os.path.join(TEST_DIR, 'test_pairs', 'lambda_reads2_sort.sam')


def _lambda_read_pairs():
    pairs = ReadPairs()
    pairs.add_regions([GenomicRegion(chromosome=LAMBDA_CHROMOSOME,
                                     start=i * 1000 + 1, end=min((i + 1) * 1000, 48502))
                       for i in range(49)], preserve_attributes=False)
    return pairs


def _small_read_pairs():
    pairs = ReadPairs()
    pairs.add_regions([GenomicRegion(chromosome='chr1', start=i * 1000 + 1, end=(i + 1) * 1000)
                       for i in range(3)])
    return pairs


def _run_with_timeout(fn, timeout=60):
    """
    Run fn in a daemon thread. Returns ('ok', result) or ('error', exception),
    and fails the test if fn is still running after timeout seconds (hang).
    """
    outcome = {}

    def target():
        try:
            outcome['ok'] = fn()
        except BaseException as e:
            outcome['error'] = e

    thread = threading.Thread(target=target, daemon=True)
    thread.start()
    thread.join(timeout)
    assert not thread.is_alive(), "hangs: still running after {}s".format(timeout)
    return ('ok', outcome['ok']) if 'ok' in outcome else ('error', outcome['error'])


class _SlowIterable(object):
    """Yields the given items after a delay, so the consumer loop starts first."""

    def __init__(self, items, delay=0.5):
        self.items = items
        self.delay = delay

    def __iter__(self):
        time.sleep(self.delay)
        for item in self.items:
            yield item


@pytest.fixture
def racy_monitor(monkeypatch):
    """
    Force the interleaving that loses batches (AUDIT PAIRS-8): the consumer
    reads the batch counter, then the producer submits its batch and finishes,
    then the consumer reads the 'generating' flag.
    """
    from fanc.tools.general import WorkerMonitor
    original_value = WorkerMonitor.value

    def racy_value(self):
        value = original_value(self)
        deadline = time.time() + 20
        while getattr(self, 'is_generating_pairs', lambda: False)() and time.time() < deadline:
            time.sleep(0.01)
        return value

    monkeypatch.setattr(WorkerMonitor, 'value', racy_value)


class TestPairCollectionRace:
    """AUDIT PAIRS-8: no batch may be lost when the producer finishes."""

    def test_txt_path(self, racy_monitor):
        read_pairs = [(MinimalRead(LAMBDA_CHROMOSOME, 1000 + i, '+'),
                       MinimalRead(LAMBDA_CHROMOSOME, 20000 + i, '-')) for i in range(20)]
        pairs = _lambda_read_pairs()
        try:
            status, _ = _run_with_timeout(
                lambda: pairs.add_read_pairs(_SlowIterable(read_pairs), threads=1))
            assert status == 'ok'
            assert len(pairs) == 20
        finally:
            pairs.close()

    def test_sam_path(self, racy_monitor, monkeypatch):
        import fanc.pairs
        original_split = fanc.pairs.split_sam_pairs

        def slow_split(*args, **kwargs):
            time.sleep(0.5)
            for chunk in original_split(*args, **kwargs):
                yield chunk

        monkeypatch.setattr(fanc.pairs, 'split_sam_pairs', slow_split)
        pairs = _lambda_read_pairs()
        try:
            status, _ = _run_with_timeout(
                lambda: pairs.add_read_pairs_from_sam(LAMBDA_SAM1, LAMBDA_SAM2, threads=1))
            assert status == 'ok'
            assert len(pairs) == 44
            # strands are stored as integers
            assert {p.left.strand for p in pairs.pairs()} | {p.right.strand for p in pairs.pairs()} <= {-1, 1}
        finally:
            pairs.close()


SAM_HEADER = {'HD': {'VN': '1.0', 'SO': 'queryname'},
              'SQ': [{'LN': 100000, 'SN': 'chr1'}, {'LN': 100000, 'SN': 'chr2'}]}


class TestMateAwareChimeras:
    """
    AUDIT PAIRS-9: a chimeric mate must be paired with the *other* mate, not
    with its own supplementary alignment.
    """

    def _split_pairs(self, tmpdir, reads1, reads2):
        from fanc.tools.files import split_sam_pairs
        sam1, sam2 = os.path.join(str(tmpdir), 'r1.sam'), os.path.join(str(tmpdir), 'r2.sam')
        _write_sam(sam1, reads1, SAM_HEADER)
        _write_sam(sam2, reads2, SAM_HEADER)
        result = []
        for chunk, _, _ in split_sam_pairs(sam1, sam2, os.path.join(str(tmpdir), 'split')):
            for read1, read2 in PairedSamBamReadPairGenerator(chunk):
                result.append(((read1.reference_name, read1.reference_start, read1.is_reverse),
                               (read2.reference_name, read2.reference_start, read2.is_reverse)))
        return result

    @pytest.mark.parametrize("reads1,reads2,expected", [
        # mate 1 split, primary (5' part) first
        ([('q1', 0, 10000, 0), ('q1', 0, 50000, 2048)], [('q1', 0, 50200, 16)],
         (('chr1', 10000, False), ('chr1', 50200, True))),
        # mate 1 split, supplementary first
        ([('q1', 0, 50000, 2048), ('q1', 0, 10000, 0)], [('q1', 0, 50200, 16)],
         (('chr1', 10000, False), ('chr1', 50200, True))),
        # mate 2 split
        ([('q1', 0, 10000, 0)], [('q1', 0, 50000, 16), ('q1', 0, 10100, 2048 + 16)],
         (('chr1', 10000, False), ('chr1', 50000, True))),
        # inter-chromosomal, mate 1 split
        ([('q1', 0, 10000, 0), ('q1', 1, 50000, 2048)], [('q1', 1, 50200, 16)],
         (('chr1', 10000, False), ('chr2', 50200, True))),
    ], ids=['mate1-primary-first', 'mate1-supplementary-first', 'mate2', 'inter-chromosomal'])
    def test_split_path(self, tmpdir, reads1, reads2, expected):
        assert self._split_pairs(tmpdir, reads1, reads2) == [expected]

    @pytest.mark.parametrize("reads1,reads2", [
        # both alignments of the chimeric mate are far from the other mate
        ([('q1', 0, 10000, 0), ('q1', 0, 30000, 2048)], [('q1', 0, 60000, 16)]),
        # both mates chimeric
        ([('q1', 0, 10000, 0), ('q1', 0, 50000, 2048)], [('q1', 0, 50200, 16), ('q1', 0, 10100, 2048)]),
    ])
    def test_unresolvable(self, tmpdir, reads1, reads2):
        assert self._split_pairs(tmpdir, reads1, reads2) == []

    def test_split_path_matches_two_file_path(self, tmpdir):
        # real bwa mem output with chimeric reads (D. melanogaster chr4)
        import pysam
        sams = []
        for i in (1, 2):
            sorted_sam = os.path.join(str(tmpdir), 'bwa{}.sam'.format(i))
            pysam.sort('-n', '-o', sorted_sam, os.path.join(TEST_DIR, 'test_pairs', 'test_bwa{}.sam'.format(i)))
            sams.append(sorted_sam)

        mates = {}
        for mate, sam in enumerate(sams, 1):
            with pysam.AlignmentFile(sam) as f:
                for read in f:
                    if not read.is_unmapped:
                        mates[(read.query_name, read.reference_id, read.reference_start, read.cigarstring)] = mate

        def key(read):
            return read.query_name, read.reference_id, read.reference_start, read.cigarstring

        two_file = {r1.query_name: {key(r1), key(r2)} for r1, r2 in SamBamReadPairGenerator(*sams)}

        from fanc.tools.files import split_sam_pairs
        split = {}
        for chunk, _, _ in split_sam_pairs(sams[0], sams[1], os.path.join(str(tmpdir), 'split')):
            for read1, read2 in PairedSamBamReadPairGenerator(chunk):
                assert mates[key(read1)] == 1 and mates[key(read2)] == 2, read1.query_name
                split[read1.query_name] = {key(read1), key(read2)}

        assert len(split) > 400
        assert split == two_file


class _BrokenReadFilter(ReadFilter):
    def valid_read(self, read):
        raise RuntimeError('broken read filter')

    def __reduce__(self):
        return _BrokenReadFilter, ()


class TestWorkerErrors:
    """AUDIT PAIRS-10: an exception in a worker process must fail, not hang."""

    def test_sam_path(self):
        pairs = _lambda_read_pairs()
        try:
            status, error = _run_with_timeout(lambda: pairs.add_read_pairs_from_sam(
                LAMBDA_SAM1, LAMBDA_SAM2, threads=1, read_filters=[_BrokenReadFilter()]))
            assert status == 'error'
            assert 'broken read filter' in str(error)
        finally:
            pairs.close()

    def test_txt_path(self):
        # a non-integer position makes the fragment lookup in the worker fail
        read_pairs = [(MinimalRead(LAMBDA_CHROMOSOME, 'not a position', '+'),
                       MinimalRead(LAMBDA_CHROMOSOME, 20000, '-'))]
        pairs = _lambda_read_pairs()
        try:
            status, error = _run_with_timeout(lambda: pairs.add_read_pairs(read_pairs, threads=1))
            assert status == 'error'
            assert 'TypeError' in str(error)
        finally:
            pairs.close()


class TestEarlyConsumerExit:
    """AUDIT PAIRS-11: stopping the consumer early must not hang the clean-up."""

    def test_close_fragment_info_generator(self):
        pairs = _lambda_read_pairs()
        try:
            generator = pairs._read_pairs_fragment_info(
                SamBamReadPairGenerator(LAMBDA_SAM1, LAMBDA_SAM2), threads=1, batch_size=1)

            def first_then_close():
                first = next(generator)
                generator.close()
                return first

            status, _ = _run_with_timeout(first_then_close)
            assert status == 'ok'
        finally:
            pairs.close()

    def test_error_while_storing_sam_chunks(self, monkeypatch):
        def fail(self, read_pairs_file):
            raise OSError('disk full')

        monkeypatch.setattr(ReadPairs, 'load_read_pairs_fragment_info_file', fail)
        pairs = _lambda_read_pairs()
        try:
            status, error = _run_with_timeout(lambda: pairs.add_read_pairs_from_sam(
                LAMBDA_SAM1, LAMBDA_SAM2, threads=1, batch_size=1))
            assert status == 'error'
            assert isinstance(error, OSError)
        finally:
            pairs.close()


class TestSameFragmentOrder:
    """
    AUDIT PAIRS-12: reads on the same fragment must be ordered by position,
    so that inward/outward classification does not depend on mate order.
    """

    # mate 1 is downstream of mate 2 on the same fragment, reads face each
    # other: a dangling end (inward)
    mate1 = (LAMBDA_CHROMOSOME, 900, '-')
    mate2 = (LAMBDA_CHROMOSOME, 100, '+')

    def test_txt_path(self):
        pairs = _lambda_read_pairs()
        try:
            pairs.add_read_pairs([(MinimalRead(*self.mate1), MinimalRead(*self.mate2))], threads=1)
            pair = pairs[0]
            assert (pair.left.position, pair.right.position) == (100, 900)
            assert pair.is_inward_pair() and not pair.is_outward_pair()
        finally:
            pairs.close()

    def test_fragment_info_file(self, tmpdir):
        file_name = str(tmpdir.join('info.txt'))
        with open(file_name, 'w') as f:
            f.write('0\t900\t-1\t0\t0\t1\t1000\t0\t100\t1\t0\t0\t1\t1000\n')
        pairs = _lambda_read_pairs()
        try:
            pairs.load_read_pairs_fragment_info_file(file_name)
            pairs.flush()
            pair = pairs[0]
            assert (pair.left.position, pair.right.position) == (100, 900)
            assert pair.is_inward_pair()
        finally:
            pairs.close()

    def test_classification_of_existing_files(self):
        # files written before the fix can store same-fragment reads in mate order
        fragment = GenomicRegion(chromosome='chr1', start=1, end=1000, ix=0)
        downstream = FragmentRead(fragment, position=900, strand=-1)
        upstream = FragmentRead(fragment, position=100, strand=1)
        assert FragmentReadPair(downstream, upstream).is_inward_pair()
        assert not FragmentReadPair(downstream, upstream).is_outward_pair()
        assert FragmentReadPair(FragmentRead(fragment, 900, 1), FragmentRead(fragment, 100, -1)).is_outward_pair()


class TestAddSingleReadPair:
    """AUDIT PAIRS-13: add_read_pair must agree with the bulk loaders."""

    def test_fragment_boundary(self):
        # 0-based position 1000 is the first base of fragment 1001-2000
        pairs = _small_read_pairs()
        try:
            pairs.add_read_pair((MinimalRead('chr1', 1000, '+'), MinimalRead('chr1', 2500, '+')))
            assert (pairs[0].left.fragment.start, pairs[0].left.fragment.end) == (1001, 2000)
        finally:
            pairs.close()

    def test_position_zero(self):
        pairs = _small_read_pairs()
        try:
            pairs.add_read_pair((MinimalRead('chr1', 0, '+'), MinimalRead('chr1', 2500, '+')))
            assert pairs[0].left.fragment.start == 1
        finally:
            pairs.close()

    def test_order(self):
        pairs = _small_read_pairs()
        try:
            pairs.add_read_pair((MinimalRead('chr1', 2500, '-'), MinimalRead('chr1', 10, '+')))
            edge = list(pairs.edges(lazy=False))[0]
            assert (edge.source, edge.sink) == (0, 2)
            pair = pairs[0]
            assert (pair.left.position, pair.left.strand) == (10, 1)
            assert (pair.right.position, pair.right.strand) == (2500, -1)
        finally:
            pairs.close()


class TestReadPairsAccess:
    def setup_method(self, method):
        self.pairs = _lambda_read_pairs()
        self.pairs.add_read_pairs(SamBamReadPairGenerator(LAMBDA_SAM1, LAMBDA_SAM2), threads=1)

    def teardown_method(self, method):
        self.pairs.close()

    def test_slice(self):
        # AUDIT PAIRS-14
        all_ix = [p.ix for p in self.pairs.pairs()]
        assert [p.ix for p in self.pairs[0:3]] == all_ix[0:3]
        assert [p.ix for p in self.pairs[-2:]] == all_ix[-2:]
        assert self.pairs[np.int64(1)].ix == all_ix[1]

    def test_inward_outward_zero_threshold(self):
        # AUDIT PAIRS-16: 0 is a valid threshold, not "detect automatically"
        self.pairs.filter_inward(0)
        self.pairs.filter_outward(0)
        assert 'inward ligation error' in self.pairs.filter_statistics()

    def test_non_queued_filter_updates_mappability(self):
        # AUDIT PAIRS-19
        self.pairs.filter(SelfLigationFilter(mask=self.pairs.add_mask_description('self', 'self')))
        expected = [False] * len(self.pairs.regions)
        for pair in self.pairs.pairs():
            expected[pair.left.fragment.ix] = expected[pair.right.fragment.ix] = True
        assert list(self.pairs.region_data('valid')) == expected


class TestLigationBiasesWithoutIntraChromosomalPairs:
    """AUDIT PAIRS-15"""

    def setup_method(self, method):
        self.pairs = ReadPairs()
        self.pairs.add_regions([GenomicRegion(chromosome='chr1', start=1, end=1000),
                                GenomicRegion(chromosome='chr2', start=1, end=1000)])
        self.pairs.add_read_pairs([(MinimalRead('chr1', 10, '+'), MinimalRead('chr2', 10, '+'))], threads=1)

    def teardown_method(self, method):
        self.pairs.close()

    def test_biases_empty(self):
        dists, inward, outward, sizes = self.pairs.get_ligation_structure_biases()
        assert len(dists) == len(inward) == len(outward) == len(sizes) == 0

    def test_auto_threshold_reports(self):
        with pytest.raises(Exception, match='Could not automatically detect'):
            self.pairs.filter_inward()


def test_gzipped_fragment_info_file(tmpdir):
    # AUDIT PAIRS-17
    file_name = str(tmpdir.join('info.txt.gz'))
    with gzip.open(file_name, 'wt') as f:
        f.write('0\t10\t1\t0\t0\t1\t1000\t0\t2500\t-1\t2\t0\t2001\t3000\n')
    pairs = _small_read_pairs()
    try:
        pairs.load_read_pairs_fragment_info_file(file_name)
        pairs.flush()
        assert len(pairs) == 1
        assert (pairs[0].right.position, pairs[0].right.strand) == (2500, -1)
    finally:
        pairs.close()


@pytest.mark.parametrize('read_filter', [QualityFilter(30), BwaMemQualityFilter(0.9)],
                         ids=['mapq', 'alignment-score'])
def test_sam_read_filters_on_text_reads(read_filter):
    # AUDIT PAIRS-18: clear error instead of AttributeError
    with pytest.raises(ValueError, match='SAM/BAM'):
        read_filter.valid_read(MinimalRead('chr1', 10, '+'))


# ---------------------------------------------------------------------------
# PERF-2: vectorised ReadPairs.to_hic
# ---------------------------------------------------------------------------

from collections import Counter
from functools import partial

from fanc.hic import Hic, LegacyHic
from fanc.pairs import FragmentReadPairFilter, MinimalRead


def _random_read_pairs(partition_strategy=20, n_pairs=3000, seed=0, strands=False):
    """ReadPairs on unequal fragments of three chromosomes, with repeated fragment pairs."""
    rng = np.random.default_rng(seed)
    regions = []
    for chromosome, n in (('chr1', 60), ('chr2', 45), ('chr3', 25)):
        ends = np.cumsum(rng.integers(50, 400, n))
        starts = np.concatenate([[1], ends[:-1] + 1])
        for i, (start, end) in enumerate(zip(starts, ends)):
            strand = [1, -1][i % 2] if strands and i % 3 else None
            regions.append(GenomicRegion(chromosome, int(start), int(end), strand=strand))
    lengths = {c: max(r.end for r in regions if r.chromosome == c) for c in ('chr1', 'chr2', 'chr3')}

    pairs = ReadPairs(partition_strategy=partition_strategy)
    pairs.add_regions(regions, preserve_attributes=False)
    chromosomes = list(lengths)
    for _ in range(n_pairs):
        c1, c2 = (str(c) for c in rng.choice(chromosomes, 2))
        # 0-based read positions
        p1 = int(rng.integers(0, lengths[c1]))
        # mostly close pairs on the same chromosome
        if rng.random() < 0.6:
            c2, p2 = c1, min(lengths[c1] - 1, p1 + int(rng.integers(0, 2000)))
        else:
            p2 = int(rng.integers(0, lengths[c2]))
        pairs.add_read_pair((MinimalRead(c1, p1, '+'), MinimalRead(c2, p2, '+')), flush=False)
    pairs.flush()
    return pairs


class _DropEveryFourth(FragmentReadPairFilter):
    def valid_pair(self, fr_pair):
        return True

    def valid(self, row):
        return row['ix'] % 4 != 0


def _reference_contacts(pairs):
    """Contacts of the previous to_hic: valid read pairs counted per (source, sink)."""
    counts = Counter()
    for _, table in pairs._iter_edge_tables():
        for row in table:
            counts[(int(row['source']), int(row['sink']))] += 1
    return counts


def _stored_contacts(hic):
    contacts = {}
    for _, table in hic._iter_edge_tables():
        rows = table.read()
        for s, t, w, m in zip(rows['source'], rows['sink'], rows['weight'], rows['_mask']):
            assert m == 0
            assert (int(s), int(t)) not in contacts
            contacts[(int(s), int(t))] = float(w)
    return contacts


class TestToHic:
    @pytest.mark.parametrize("pairs_partitions, hic_partitions",
                             [(20, 20), (20, 'auto'), (17, 20), ('chromosome', 'chromosome'), ('auto', 'auto')])
    def test_contacts(self, pairs_partitions, hic_partitions):
        pairs = _random_read_pairs(partition_strategy=pairs_partitions)
        try:
            n_all = len(pairs.edges)
            pairs.filter(_DropEveryFourth())
            reference = _reference_contacts(pairs)
            assert max(reference.values()) > 1 and 0 < sum(reference.values()) < n_all
            hic = pairs.to_hic(_hic_class=partial(Hic, partition_strategy=hic_partitions))
            try:
                assert _stored_contacts(hic) == {k: float(v) for k, v in reference.items()}
                m = np.asarray(hic.matrix(norm=False))
                # the matrix (queried by region) sees every contact
                assert np.triu(m).sum() == sum(reference.values())
                # every row is in the edge table of its partitions
                for (i, j), table in hic._iter_edge_tables():
                    rows = table.read()
                    assert all(hic._get_partition_ix(int(s)) == i and hic._get_partition_ix(int(t)) == j
                               for s, t in zip(rows['source'], rows['sink']))
            finally:
                hic.close()
        finally:
            pairs.close()

    def test_regions(self):
        pairs = _random_read_pairs(strands=True)
        reference = Hic()
        try:
            reference.add_regions(pairs.regions(), preserve_attributes=False)
            hic = pairs.to_hic()
            try:
                a, b = reference._regions.read(), hic._regions.read()
                assert a.dtype == b.dtype
                for name in a.dtype.names:
                    np.testing.assert_array_equal(a[name], b[name])
                assert set(b['strand'].tolist()) == {0, 1, -1}
                np.testing.assert_array_equal(reference._chromosomes_info.read(), hic._chromosomes_info.read())
                assert hic.chromosomes() == ['chr1', 'chr2', 'chr3']
            finally:
                hic.close()
        finally:
            reference.close()
            pairs.close()

    def test_mask_index_and_indexes(self):
        """The previous to_hic left the mask index at 0, so table[k] failed for k > 0."""
        pairs = _random_read_pairs()
        try:
            hic = pairs.to_hic(_hic_class=partial(Hic, partition_strategy=20))
            try:
                n_tables = 0
                for _, table in hic._iter_edge_tables():
                    n = table._original_len()
                    np.testing.assert_array_equal(table.col('_mask_ix'), np.arange(n))
                    assert table.attrs['masked_length'] == n == len(table)
                    assert table[n - 1]['source'] == table.read(n - 1, n)['source'][0]
                    assert all(table.colindexed[c] for c in ('source', 'sink', '_mask_ix'))
                    n_tables += 1
                assert n_tables > 10
            finally:
                hic.close()
        finally:
            pairs.close()

    def test_different_partitions(self):
        # LegacyHic partitions by chromosome, the pairs in blocks of 20 fragments
        pairs = _random_read_pairs(partition_strategy=20)
        try:
            reference = _reference_contacts(pairs)
            hic = pairs.to_hic(_hic_class=LegacyHic)
            try:
                assert type(hic) is LegacyHic
                assert hic._partition_breaks != pairs._partition_breaks
                assert _stored_contacts(hic) == {k: float(v) for k, v in reference.items()}
                for c1, c2 in (('chr1', 'chr1'), ('chr1', 'chr3'), ('chr2', 'chr3')):
                    s1, e1 = hic.chromosome_bins[c1]
                    s2, e2 = hic.chromosome_bins[c2]
                    expected = sum(v for (s, t), v in reference.items()
                                   if (s1 <= s < e1 and s2 <= t < e2) or (s2 <= s < e2 and s1 <= t < e1))
                    assert sum(e.weight for e in hic.edges((c1, c2), lazy=True, norm=False)) == expected
                for _, table in hic._iter_edge_tables():
                    assert table.attrs['masked_length'] == table._original_len()
                    assert all(table.colindexed[c] for c in ('source', 'sink', '_mask_ix'))
            finally:
                hic.close()
        finally:
            pairs.close()

    def test_file_output(self, tmpdir):
        pairs = _random_read_pairs()
        file_name = str(tmpdir.join('out.hic'))
        try:
            reference = _reference_contacts(pairs)
            pairs.to_hic(file_name=file_name).close()
        finally:
            pairs.close()
        import fanc
        with fanc.load(file_name, mode='r') as hic:
            assert type(hic) is Hic
            assert len(hic.edges) == len(reference)
            assert _stored_contacts(hic) == {k: float(v) for k, v in reference.items()}

    def test_empty_and_fully_masked(self):
        pairs = _random_read_pairs(n_pairs=0)
        try:
            hic = pairs.to_hic()
            try:
                assert len(hic.regions) == len(pairs.regions)
                assert len(hic.edges) == 0
            finally:
                hic.close()
        finally:
            pairs.close()

        class DropAll(FragmentReadPairFilter):
            def valid_pair(self, fr_pair):
                return False

            def valid(self, row):
                return False
        pairs = _random_read_pairs(n_pairs=200)
        try:
            pairs.filter(DropAll())
            hic = pairs.to_hic()
            try:
                assert len(hic.edges) == 0
            finally:
                hic.close()
        finally:
            pairs.close()


class TestReadPairsMappability:
    """PERF-3: valid regions of read pairs after loading and filtering."""

    def test_same_as_reference(self):
        from fanc.test.test_matrix_core import _reference_mappability
        pairs = _random_read_pairs(n_pairs=400)
        try:
            pairs.filter(_DropEveryFourth())
            valid = [bool(v) for v in pairs.region_data('valid')]
            assert valid == _reference_mappability(pairs)
            assert 0 < sum(valid) < len(valid)
        finally:
            pairs.close()
