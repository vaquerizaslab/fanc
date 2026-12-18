from __future__ import division
import numpy as np
from fanc.regions import Chromosome, Genome, RegionsTable
from genomic_regions import GenomicRegion
import pytest

import os.path

import tables as t


class TestChromosome:
    @classmethod
    def setup_method(self, method):
        self.chromosome = Chromosome(name='chr1', length=10000, sequence='agcgctgctgaagcttcgatcgtaagcttc')

    def test_attributes(self):
        assert self.chromosome.name == 'chr1'
        assert self.chromosome.length == 10000
        assert len(self.chromosome) == 10000
        assert self.chromosome.sequence == 'agcgctgctgaagcttcgatcgtaagcttc'

    def test_re_sites(self):
        res = self.chromosome.get_restriction_sites('HindIII')
        assert len(res) == 2
        assert np.array_equal(res, [12, 25])


class TestGenome:
    def setup_method(self, method):
        chr1 = Chromosome(name='chr1', length=10000, sequence='agcgctgctgaagcttcgatcgtaagcttc')
        chr2 = Chromosome(name='chr2', length=5000, sequence='gcgctgctgaagcttcgatcgtaagcttc')
        self.genome = Genome(chromosomes=[chr1, chr2])

    def teardown_method(self, method):
        self.genome.close()

    def test_iter(self):
        i = 0
        for chromosome in self.genome:
            if i == 0:
                assert chromosome.name == 'chr1'
                assert chromosome.length == 10000
                assert chromosome.sequence == 'agcgctgctgaagcttcgatcgtaagcttc'
            if i == 1:
                assert chromosome.name == 'chr2'
                assert chromosome.length == 5000
                assert chromosome.sequence == 'gcgctgctgaagcttcgatcgtaagcttc'
            i += 1

    def test_node_list(self):
        regions = self.genome.get_regions('HindIII')

        assert len(regions) == 6
        for i in range(0, len(regions)):
            region = regions[i]
            if i == 0:
                assert region.chromosome == 'chr1'
                assert region.start == 1
                assert region.end == 11
            if i == 5:
                assert region.chromosome == 'chr2'
                assert region.start == 24
                assert region.end == 5000
            i += 1

        regions.close()

        nl = self.genome.get_regions(4000)

        assert len(nl) == 5
        for i in range(0, len(nl)):
            node = nl[i]
            if i == 0:
                assert node.chromosome == 'chr1'
                assert node.start == 1
                assert node.end == 4000
            if i == 5:
                assert node.chromosome == 'chr2'
                assert node.start == 4001
                assert node.end == 5000
            i += 1

        nl.close()

    def test_from_string(self):
        dir = os.path.dirname(os.path.realpath(__file__))
        genome = Genome.from_string(dir + '/test_regions/chromosomes.fa')
        chr1 = genome[0]
        assert len(chr1) == 5
        chr2 = genome[1]
        assert len(chr2) == 3
        chr3 = genome[2]
        assert len(chr3) == 4
        chr4 = genome[3]
        assert len(chr4) == 2
        genome.close()


class RegionBasedTestFactory:
    def setup_method(self, method):
        self.regions = None
        self.empty_regions = None

    def test_get_item(self):
        region = self.regions.regions[0]
        assert isinstance(region, GenomicRegion)
        assert region.chromosome == 'chr1'
        assert region.start == 1
        assert region.end == 1000
        assert region.strand is None

    def test_len(self):
        assert len(self.regions.regions) == 29

    @pytest.mark.parametrize("lazy", [True, False])
    def test_iter(self, lazy):
        region_iter = self.regions.regions(lazy=lazy)

        for i, region in enumerate(region_iter):
            start = 1 + i * 1000
            chromosome = 'chr1'
            if i > 22:
                start -= 23000
                chromosome = 'chr3'
            elif i > 8:
                start -= 9000
                chromosome = 'chr2'

            assert region.chromosome == chromosome
            assert region.start == start

    @pytest.mark.parametrize("lazy", [True, False])
    def test_region_subset(self, lazy):
        region_iter = self.regions.regions('chr1', lazy=lazy)

        for i, region in enumerate(region_iter):
            start = 1 + i * 1000

            assert region.chromosome == 'chr1'
            assert region.start == start

    def test_region_bins(self):
        bins = self.regions.region_bins(GenomicRegion(chromosome='chr1', start=3400, end=8100))
        assert bins.start == 3
        assert bins.stop == 9

        bins = self.regions.region_bins('chr2:1-5000')
        assert bins.start == 9
        assert bins.stop == 14

        bins = self.regions.region_bins('chr2:1-5001')
        assert bins.start == 9
        assert bins.stop == 15

    def test_subset(self):
        # this is essentially the same as region_bins
        intersect = self.regions.subset(GenomicRegion(chromosome='chr1', start=3400, end=8100))
        assert len(list(intersect)) == 6


class TestRegionsTable(RegionBasedTestFactory):
    def setup_method(self, method):
        chromosomes = [
            {'name': 'chr1', 'end': 10000},
            {'name': 'chr2', 'end': 15000},
            {'name': 'chr3', 'end': 7000}
        ]

        regions = []
        for chromosome in chromosomes:
            for start in range(1, chromosome["end"] - 1000, 1000):
                regions.append(GenomicRegion(start=start, end=start + 999, chromosome=chromosome["name"]))
        self.regions = RegionsTable()
        self.regions.add_regions(regions)
        self.empty_regions = RegionsTable(additional_fields={'a': t.Int32Col(), 'b': t.StringCol(10)})

    def teardown_method(self, method):
        self.regions.close()
        self.empty_regions.close()

    def test_add_additional_fields(self):
        # GenomicRegion
        self.empty_regions.add_region(GenomicRegion(start=1, end=1000, chromosome='chr1', a=10, b='ten'))
        self.empty_regions.flush()
        assert self.empty_regions[0].start == 1
        assert self.empty_regions[0].end == 1000
        assert self.empty_regions[0].chromosome == 'chr1'
        assert self.empty_regions[0].a == 10
        assert self.empty_regions[0].b == 'ten'

        # dict
        self.empty_regions.add_region({'start': 1001, 'end': 2000, 'chromosome': 'chr1', 'a': 11, 'b': 'eleven'})
        self.empty_regions.flush()
        assert self.empty_regions[1].start == 1001
        assert self.empty_regions[1].end == 2000
        assert self.empty_regions[1].chromosome == 'chr1'
        assert self.empty_regions[1].a == 11
        assert self.empty_regions[1].b == 'eleven'

        # list
        self.empty_regions.add_region(['chr1', 2001, 3000])
        self.empty_regions.flush()
        assert self.empty_regions[2].start == 2001
        assert self.empty_regions[2].end == 3000
        assert self.empty_regions[2].chromosome == 'chr1'
        assert self.empty_regions[2].a == 0
        assert self.empty_regions[2].b == ''

    def test_add_region(self):
        # GenomicRegion
        self.empty_regions.add_region(GenomicRegion(start=1, end=1000, chromosome='chr1'))
        self.empty_regions.flush()
        assert self.empty_regions[0].start == 1
        assert self.empty_regions[0].end == 1000
        assert self.empty_regions[0].chromosome == 'chr1'

        # dict
        self.empty_regions.add_region({'start': 1001, 'end': 2000, 'chromosome': 'chr1'})
        self.empty_regions.flush()
        assert self.empty_regions[1].start == 1001
        assert self.empty_regions[1].end == 2000
        assert self.empty_regions[1].chromosome == 'chr1'

        # list
        self.empty_regions.add_region(['chr1', 2001, 3000])
        self.empty_regions.flush()
        assert self.empty_regions[2].start == 2001
        assert self.empty_regions[2].end == 3000
        assert self.empty_regions[2].chromosome == 'chr1'



# --------------------------------------------------------------------------
# Audit of fanc/regions.py: chromosomes, genomes, region tables.
# --------------------------------------------------------------------------

import gzip
import warnings

from Bio import Restriction, Seq

from fanc.regions import LazyGenomicRegion, genome_regions


def write_fasta(path, records, compress=False):
    open_ = gzip.open if compress else open
    with open_(str(path), 'wt') as f:
        for name, sequence in records:
            f.write('>{}\n{}\n'.format(name, sequence))
    return str(path)


def make_table(regions=None, **kwargs):
    rt = RegionsTable(**kwargs)
    if regions is None:
        regions = [GenomicRegion('chr1', i * 10 + 1, (i + 1) * 10) for i in range(5)] + \
                  [GenomicRegion('chr2', i * 10 + 1, (i + 1) * 10) for i in range(3)]
    rt.add_regions(regions)
    return rt


def three_chromosome_genome():
    return Genome(chromosomes=[Chromosome('chr1', sequence='A' * 25), Chromosome('chr2', sequence='C' * 10),
                               Chromosome('chr3', sequence='G' * 7)])


class TestChromosomeAudit:
    def test_attributes(self):
        c = Chromosome(b'chr1', sequence=b'ACGT')
        assert (c.name, c.length, c.sequence) == ('chr1', 4, 'ACGT')
        assert (c['name'], c['length'], c['sequence'], c['foo']) == ('chr1', 4, 'ACGT', None)
        assert 'chr1' in repr(c) and 'ACGT' in repr(c)
        assert Chromosome('chr2', length=100).length == 100
        assert 'Length: -1' in repr(Chromosome())

    @pytest.mark.parametrize("compress", [False, True])
    def test_from_fasta(self, tmpdir, compress):
        single = write_fasta(tmpdir.join('a.fa' + ('.gz' if compress else '')), [('chrA', 'ACGT' * 3)], compress)
        c = Chromosome.from_fasta(single)
        assert (c.name, len(c), c.sequence) == ('chrA', 12, 'ACGT' * 3)
        c = Chromosome.from_fasta(single, name='renamed', include_sequence=False)
        assert (c.name, c.length, c.sequence) == ('renamed', 12, None)

        multi = write_fasta(tmpdir.join('m.fa'), [('chrB', 'AC'), ('chrC', 'GTA')])
        assert [(c.name, len(c)) for c in Chromosome.from_fasta(multi)] == [('chrB', 2), ('chrC', 3)]

    def test_from_fasta_not_fasta(self, tmpdir):
        path = tmpdir.join('x.txt')
        path.write('hello\n')
        with pytest.raises(ValueError):
            Chromosome.from_fasta(str(path))

    def test_restriction_sites(self):
        c = Chromosome('chr1', sequence='AAGATCAAGATC')
        assert c.get_restriction_sites('MboI') == Restriction.MboI.search(Seq.Seq('AAGATCAAGATC'))
        with pytest.raises(ValueError):
            c.get_restriction_sites('FooI')

    def test_restriction_sites_not_an_enzyme(self):
        with pytest.raises(ValueError):
            Chromosome('chr1', sequence='AAGATCAA').get_restriction_sites('Analysis')

    def test_from_fasta_name_multi(self, tmpdir):
        multi = write_fasta(tmpdir.join('m.fa'), [('chrB', 'AC'), ('chrC', 'GTA')])
        try:
            chromosomes = Chromosome.from_fasta(multi, name='x')
        except ValueError:
            return
        assert len({c.name for c in chromosomes}) == 2

    def test_len_without_length(self):
        assert len(Chromosome('chrX')) == 0


class TestLazyGenomicRegion:
    def test_access_and_update(self):
        rt = make_table(additional_fields={'score': t.Float32Col()})
        try:
            region = next(rt.regions(lazy=True))
            assert (region.chromosome, region.start, region.end, region.ix) == ('chr1', 1, 10, 0)
            assert region.strand is None   # unknown
            assert 'score' in region.attributes
            with pytest.raises(AttributeError):
                region.foo
            for r in rt.regions(lazy=True):
                r.score = r.ix * 2
            assert list(rt.region_data('score')) == [i * 2 for i in range(8)]

            for r in rt.regions(lazy=True, auto_update=False):
                r.score = -1.
                r.update()
            assert list(rt.region_data('score')) == [-1.] * 8
        finally:
            rt.close()

    def test_static_ix(self):
        rt = make_table()
        try:
            row = rt._regions[3]
            region = LazyGenomicRegion(row, ix=42)
            assert region.ix == 42 and region.start == 31
        finally:
            rt.close()

    def test_unbound(self):
        assert not hasattr(LazyGenomicRegion(None), 'foo')


class TestRegionsTableAudit:
    def test_chromosome_info(self):
        rt = make_table()
        try:
            assert rt.chromosomes() == ['chr1', 'chr2']
            assert rt.chromosome_bins == {'chr1': [0, 5], 'chr2': [5, 8]}
            assert rt.chromosome_lengths == {'chr1': 50, 'chr2': 30}
            rt.add_regions([GenomicRegion('chr3', 1, 5)])
            assert rt.chromosomes() == ['chr1', 'chr2', 'chr3']
            assert rt.chromosome_bins['chr3'] == [8, 9]
        finally:
            rt.close()

    def test_old_file_without_chromosome_table(self, tmpdir):
        file_name = str(tmpdir.join('regions.h5'))
        rt = make_table(file_name=file_name, mode='w')
        rt.file.remove_node(rt._group, 'chromosomes')
        rt.close()
        with RegionsTable(file_name, mode='r') as rt:
            assert rt._chromosomes_info is None
            assert rt.chromosomes() == ['chr1', 'chr2']
            assert rt.chromosome_bins == {'chr1': [0, 5], 'chr2': [5, 8]}
            assert rt.chromosome_lengths == {'chr1': 50, 'chr2': 30}
        with RegionsTable(file_name, mode='a') as rt:
            rt.add_regions([GenomicRegion('chr3', 1, 5)])
            assert rt._chromosomes_info is not None
            assert rt.chromosomes() == ['chr1', 'chr2', 'chr3']

    def test_reopen(self, tmpdir):
        file_name = str(tmpdir.join('regions.h5'))
        make_table(file_name=file_name, mode='w', additional_fields={'score': t.Float32Col()}).close()
        with RegionsTable(file_name, mode='r') as rt:
            assert len(rt.regions) == 8
            assert 'score' in rt._regions.colnames

    def test_additional_fields_description(self):
        class Fields(t.IsDescription):
            score = t.Float32Col(pos=0)
            name = t.StringCol(10, pos=1)

        rt = make_table(additional_fields=Fields)
        try:
            assert rt._regions.colnames[:7] == ['ix', 'chromosome', 'start', 'end', 'strand', 'score', 'name']
            assert rt._regions.colnames[-1] == '_mask_ix'
        finally:
            rt.close()

    def test_region_access(self):
        rt = make_table()
        try:
            assert str(rt.regions[2]) == 'chr1:21-30'
            assert [r.ix for r in rt.regions[1:3]] == [1, 2]
            assert [r.ix for r in rt.regions(slice(5, 7))] == [5, 6]
            assert [r.ix for r in rt.regions('chr1:15-35')] == [1, 2, 3]
            assert [r.ix for r in rt.regions(GenomicRegion('chr2', 1, 10))] == [5]
            assert [r.ix for r in rt.regions('chr2', lazy=True)] == [5, 6, 7]
            assert list(rt.regions('chr9')) == []
            assert rt._get_region_ix(GenomicRegion('chr2', 11, 20)) == 6
            assert rt._get_region_ix(GenomicRegion('chr2', 12, 20)) is None
        finally:
            rt.close()

    def test_region_data(self):
        rt = make_table(additional_fields={'score': t.Float32Col()})
        try:
            rt.region_data('score', np.arange(8))
            assert list(rt.region_data('score')) == list(range(8))
            with pytest.raises(KeyError):
                rt.region_data('foo')
        finally:
            rt.close()

    def test_bin_helpers(self):
        rt = make_table()
        try:
            assert rt.bin_size == 10
            assert rt.distance_to_bins(25) == 3 and rt.distance_to_bins(20) == 2
            assert rt.bins_to_distance(2.5) == 25
            assert rt.region_bins('chr1:15-35') == slice(1, 4, 1)
            assert rt.region_bins() == slice(0, 8, 1)
        finally:
            rt.close()

    def test_preserve_attributes(self):
        rt = RegionsTable(additional_fields={'score': t.Float32Col()})
        try:
            rt.add_regions([GenomicRegion('chr1', 1, 10, score=5.)])
            rt.add_regions([GenomicRegion('chr1', 11, 20, score=6.)], preserve_attributes=False)
            assert list(rt.region_data('score')) == [5., 0.]
        finally:
            rt.close()

    def test_strand(self):
        rt = make_table([GenomicRegion('chr1', 1, 10, strand=-1), GenomicRegion('chr1', 11, 20, strand=1),
                         GenomicRegion('chr1', 21, 30)])
        try:
            assert [r.strand for r in rt.regions] == [-1, 1, None]
            assert rt.regions[0].strand == -1
            assert [r.strand for r in rt.regions(lazy=True)] == [-1, 1, None]
        finally:
            rt.close()

    def test_add_region_visible_without_flush(self):
        rt = RegionsTable()
        try:
            rt.add_region(GenomicRegion('chr1', 1, 10))
            assert len(rt.regions) == 1
            assert [str(r) for r in rt.regions] == ['chr1:1-10']
            assert rt.chromosomes() == ['chr1']
        finally:
            rt.close()

    def test_long_chromosome(self):
        rt = make_table([GenomicRegion('chr1', 1, 1000000000), GenomicRegion('chr1', 1000000001, 3000000000)])
        try:
            assert rt.chromosome_lengths == {'chr1': 3000000000}
        finally:
            rt.close()

    @pytest.mark.parametrize("n", [2, 12])
    def test_region_data_length(self, n):
        rt = make_table(additional_fields={'score': t.Float32Col()})
        try:
            with pytest.raises(ValueError):
                rt.region_data('score', np.ones(n))
        finally:
            rt.close()

    def test_quote_in_chromosome_name(self):
        rt = make_table([GenomicRegion("chr'1", 1, 10)])
        try:
            assert [r.ix for r in rt.regions("chr'1")] == [0]
            assert rt._get_region_ix(GenomicRegion("chr'1", 1, 10)) == 0
        finally:
            rt.close()

    def test_non_contiguous_chromosomes(self):
        rt = RegionsTable()
        with pytest.raises(ValueError, match='chr1'):
            rt.add_regions([GenomicRegion('chr1', 1, 10), GenomicRegion('chr2', 1, 10),
                            GenomicRegion('chr1', 11, 20)])
        rt.close()   # still closable


class TestGenomeAudit:
    def test_access(self):
        genome = three_chromosome_genome()
        try:
            assert len(genome) == 3 and genome.chromosomes() == ['chr1', 'chr2', 'chr3']
            assert genome['chr2'].sequence == 'C' * 10
            assert genome[2].length == 7
            assert [c.name for c in genome[['chr3', 0]]] == ['chr3', 'chr1']
            assert [c.name for c in genome] == ['chr1', 'chr2', 'chr3']
        finally:
            genome.close()

    def test_add_chromosome_defaults(self):
        genome = Genome()
        try:
            genome.add_chromosome(Chromosome(sequence='ACGT'))
            genome.add_chromosome(Chromosome('chrX', length=100))
            assert genome.chromosomes() == ['0', 'chrX']
            assert [len(c) for c in genome] == [4, 100]
            assert genome['chrX'].sequence == ''
        finally:
            genome.close()

    def test_from_folder_and_string(self, tmpdir):
        folder = tmpdir.mkdir('genome')
        write_fasta(folder.join('a.fa'), [('chrA', 'ACGT' * 5)])
        write_fasta(folder.join('b.fa'), [('chrB', 'ACGT' * 2)])
        folder.join('README.txt').write('not a fasta\n')
        assert sorted(Genome.from_folder(str(folder)).chromosomes()) == ['chrA', 'chrB']
        assert Genome.from_folder(str(folder), exclude={'chrB'}).chromosomes() == ['chrA']
        assert sorted(Genome.from_string(str(folder)).chromosomes()) == ['chrA', 'chrB']

        single = write_fasta(tmpdir.join('s.fa.gz'), [('chrS', 'AC'), ('chrT', 'G')], compress=True)
        assert Genome.from_string(single).chromosomes() == ['chrS', 'chrT']
        listed = Genome.from_string(str(folder.join('a.fa')) + ',' + str(folder.join('b.fa')))
        assert listed.chromosomes() == ['chrA', 'chrB']

        file_name = str(tmpdir.join('genome.h5'))
        Genome.from_string(single, file_name=file_name).close()
        with Genome.from_string(file_name, mode='r') as genome:
            assert genome.chromosomes() == ['chrS', 'chrT']
            assert genome['chrT'].sequence == 'G'

    def test_get_regions(self):
        genome = three_chromosome_genome()
        try:
            bins = genome.get_regions(10)
            assert [(r.chromosome, r.start, r.end) for r in bins.regions] == \
                [('chr1', 1, 10), ('chr1', 11, 20), ('chr1', 21, 25), ('chr2', 1, 10), ('chr3', 1, 7)]
            assert [str(r) for r in genome.get_regions('10', chromosomes=['chr3']).regions] == ['chr3:1-7']
            assert len(genome.get_regions('1kb').regions) == 3
        finally:
            genome.close()

    def test_get_regions_invalid_split(self):
        genome = three_chromosome_genome()
        try:
            with pytest.raises(ValueError):
                genome.get_regions(1.5)
        finally:
            genome.close()

    def test_get_regions_mixed(self):
        genome = Genome(chromosomes=[Chromosome('chr1', sequence='AAAAAAGATCAAAAAAAAA')])
        try:
            regions = genome.get_regions(['MboI', 5])
            assert [(r.start, r.end) for r in regions.regions][0] == (1, 5)
            assert len(regions.regions) == 5
        finally:
            genome.close()

    def test_sub_sequence(self):
        genome = Genome(chromosomes=[Chromosome('chr1', sequence='ACGTACGTAC')])
        try:
            assert genome.sub_sequence('chr1', 2, 4) == 'CGT'
            assert genome.sub_sequence('chr1:2-4') == 'CGT'
            assert genome.sub_sequence(GenomicRegion('chr1', 2, 4)) == 'CGT'
            assert genome.sub_sequence('chr1') == 'ACGTACGTAC'
            assert genome.sub_sequence('chr1', 8) == 'T'  # start only: a single base
        finally:
            genome.close()

    def test_slices(self):
        genome = three_chromosome_genome()
        try:
            assert [c.name for c in genome[0:2]] == ['chr1', 'chr2']
            assert [c.name for c in genome[::2]] == ['chr1', 'chr3']
            assert [c.name for c in genome[-2:]] == ['chr2', 'chr3']
        finally:
            genome.close()

    def test_numpy_index(self):
        genome = three_chromosome_genome()
        try:
            assert genome[np.int64(1)].name == 'chr2'
        finally:
            genome.close()

    def test_multi_fasta_inputs(self, tmpdir):
        folder = tmpdir.mkdir('genome')
        a = write_fasta(folder.join('a.fa'), [('chrA', 'ACGT')])
        m = write_fasta(folder.join('m.fa'), [('chrB', 'AC'), ('chrC', 'GT')])
        assert sorted(Genome.from_folder(str(folder)).chromosomes()) == ['chrA', 'chrB', 'chrC']
        assert Genome.from_string(a + ',' + m).chromosomes() == ['chrA', 'chrB', 'chrC']

    def test_get_regions_existing_file(self, tmpdir):
        file_name = str(tmpdir.join('regions.h5'))
        genome = three_chromosome_genome()
        try:
            genome.get_regions(10, file_name=file_name).close()
            regions = genome.get_regions(10, file_name=file_name)
            assert len(regions.regions) == 5
            regions.close()
        finally:
            genome.close()

    def test_digest_without_sequence(self):
        genome = Genome(chromosomes=[Chromosome('chr1', length=100)])
        try:
            with pytest.raises(ValueError):
                genome.get_regions('MboI')
        finally:
            genome.close()

    def test_split_not_an_enzyme(self):
        genome = three_chromosome_genome()
        try:
            with pytest.raises(ValueError):
                genome.get_regions('Analysis')
        finally:
            genome.close()

    def test_sub_sequence_end_only(self):
        genome = Genome(chromosomes=[Chromosome('chr1', sequence='ACGTACGTAC')])
        try:
            assert genome.sub_sequence('chr1', end=4) == 'ACGT'
        finally:
            genome.close()

    @pytest.mark.parametrize("enzyme, sequence, first_fragment", [
        ('MboI', 'AAGTCCGTGCTGTCGATCATAGCTA', 'AAGTCCGTGCTGTC'),     # ^GATC
        ('EcoRI', 'TTTGAATTCTTT', 'TTTG'),                          # G^AATTC
        ('HindIII', 'agcgctgctgaagcttcgatcg', 'agcgctgctga'),       # A^AGCTT
    ])
    def test_restriction_fragment_boundaries(self, enzyme, sequence, first_fragment):
        genome = Genome(chromosomes=[Chromosome('chr1', sequence=sequence)])
        try:
            first = genome.get_regions(enzyme)[0]
            assert sequence[first.start - 1:first.end] == first_fragment
        finally:
            genome.close()


class TestGenomeRegions:
    def test_sources(self, tmpdir):
        fasta = write_fasta(tmpdir.join('g.fa'), [('chr1', 'A' * 25)])
        bins = genome_regions(fasta, 10)
        assert [(r.start, r.end) for r in bins.regions] == [(1, 10), (11, 20), (21, 25)]
        assert genome_regions(bins) is bins
        with pytest.raises(ValueError):
            genome_regions(fasta)
        bed = tmpdir.join('r.bed')
        bed.write('chr1\t0\t10\nchr1\t10\t25\n')
        assert [(r.start, r.end) for r in genome_regions(str(bed)).regions] == [(1, 10), (11, 25)]

    @pytest.mark.parametrize('re_or_bin_size', ['HindIII', '7'])
    def test_fragments_bed_round_trip(self, tmpdir, re_or_bin_size):
        # Fragments read back from the BED written by 'fanc fragments' must
        # equal the fragments obtained from the FASTA directly
        from fanc.commands import fanc_commands
        fasta = write_fasta(tmpdir.join('g.fa'), [('chr1', 'CCAAGCTTGGAAAGCTTTT' * 3),
                                                  ('chr2', 'GGGAAGCTTA')])
        bed = str(tmpdir.join('f.bed'))
        fanc_commands.fragments(['fanc', 'fragments', fasta, re_or_bin_size, bed])
        rs = re_or_bin_size if re_or_bin_size == 'HindIII' else int(re_or_bin_size)
        from_fasta = genome_regions(fasta, rs)
        expected = [(r.chromosome, r.start, r.end) for r in from_fasta.regions]
        from_fasta.close()
        assert expected[0][1] == 1
        assert [(r.chromosome, r.start, r.end) for r in genome_regions(bed).regions] == expected


class TestRegionsAuditRegressions:
    def test_docstring_example(self):
        genome = Genome()
        genome.add_chromosome(Chromosome(name='chr1', sequence='AAGTCCGTGCTGTCGATCATAGCTAGCTAGCTA'))
        genome.add_chromosome(Chromosome(name='chr2', sequence='GTGTCGATCAAATCGAAA'))
        try:
            assert [str(r) for r in genome.get_regions('MboI').regions] == \
                ['chr1:1-14', 'chr1:15-33', 'chr2:1-5', 'chr2:6-18']
            assert [str(r) for r in genome.get_regions(10).regions] == \
                ['chr1:1-10', 'chr1:11-20', 'chr1:21-30', 'chr1:31-33', 'chr2:1-10', 'chr2:11-18']
        finally:
            genome.close()

    def test_old_32_bit_chromosome_sizes(self, tmpdir):
        file_name = str(tmpdir.join('old.h5'))
        rt = make_table([GenomicRegion('chr1', 1, 1000000000), GenomicRegion('chr1', 1000000001, 3000000000)],
                        file_name=file_name, mode='w')

        class OldChromosomeDescription(t.IsDescription):
            ix = t.Int32Col(pos=0)
            name = t.StringCol(100, pos=1)
            start_bin = t.Int32Col(pos=2)
            end_bin = t.Int32Col(pos=3)
            size = t.Int32Col(pos=4)

        rt.file.remove_node(rt._group, 'chromosomes')
        old = t.Table(rt._group, 'chromosomes', OldChromosomeDescription)
        old.append([(0, b'chr1', 0, 1, 3000000000 - 2 ** 32)])
        old.flush()
        rt.close()
        with RegionsTable(file_name, mode='r') as rt:
            assert rt.chromosome_lengths == {'chr1': 3000000000}

    def test_column_definitions_not_modified(self):
        positions = {k: v._v_pos for k, v in RegionsTable.RegionDescription.columns.items()}
        fields = {'score': t.Float32Col(), 'name': t.StringCol(10)}
        RegionsTable(additional_fields=fields).close()
        assert {k: v._v_pos for k, v in RegionsTable.RegionDescription.columns.items()} == positions
        assert all(v._v_pos is None for v in fields.values())

    def test_region_list_query(self):
        rt = make_table()
        try:
            # rows are reused by PyTables: read them inside the loop
            ixs = [r['ix'] for r in rt._subset_rows(['chr1:1-10', GenomicRegion('chr2', 15, 25)])]
            assert ixs == [0, 6, 7]
            assert len(list(rt._subset_rows(GenomicRegion(chromosome=None)))) == 8
        finally:
            rt.close()

    def test_copy_lazy_region(self):
        rt = make_table([GenomicRegion('chr1', 1, 10, strand=-1)])
        try:
            region = next(rt.regions(lazy=True)).copy()
            assert (region.chromosome, region.start, region.end, region.strand) == ('chr1', 1, 10, -1)
        finally:
            rt.close()

    def test_split_validation(self):
        genome = three_chromosome_genome()
        try:
            with pytest.raises(ValueError):
                genome.get_regions('notanumber')
            with pytest.raises(ValueError):
                genome.get_regions(['MboI', 2.5])
        finally:
            genome.close()


class TestRegionExportCoordinates:
    """DOM-20: FAN-C regions are 1-based and closed; BED/BEDPE are 0-based
    and half-open, GFF is 1-based. Exports must convert the start."""

    @staticmethod
    def _regions():
        return [GenomicRegion(chromosome='chr1', start=1, end=100, score=1.5, name='a', strand=1),
                GenomicRegion(chromosome='chr1', start=101, end=200, score=2., name='b'),
                GenomicRegion(chromosome='chr2', start=1, end=50, score=-1.)]

    @staticmethod
    def _read(file_name):
        with open(file_name) as f:
            return [line.split('\t') for line in f.read().splitlines()]

    def test_write_bed(self, tmpdir):
        from fanc.tools.files import write_bed
        file_name = str(tmpdir.join('r.bed'))
        write_bed(file_name, self._regions())
        lines = self._read(file_name)
        assert [l[:3] for l in lines] == [['chr1', '0', '100'], ['chr1', '100', '200'],
                                          ['chr2', '0', '50']]
        assert [l[3] for l in lines] == ['a', 'b', '.']
        assert [float(l[4]) for l in lines] == [1.5, 2., -1.]
        assert lines[0][5] == '+'

    def test_write_bed_file_object(self, tmpdir):
        from fanc.tools.files import write_bed
        file_name = str(tmpdir.join('r.bed'))
        with open(file_name, 'w') as f:
            write_bed(f, self._regions()[:1])
        assert self._read(file_name)[0][:3] == ['chr1', '0', '100']

    def test_write_gff(self, tmpdir):
        from fanc.tools.files import write_gff
        file_name = str(tmpdir.join('r.gff'))
        write_gff(file_name, self._regions())
        lines = self._read(file_name)
        assert [(l[0], l[3], l[4]) for l in lines] == [('chr1', '1', '100'),
                                                      ('chr1', '101', '200'),
                                                      ('chr2', '1', '50')]
        assert [float(l[5]) for l in lines] == [1.5, 2., -1.]

    def test_regions_table_to_bed_gff(self, tmpdir):
        regions = RegionsTable()
        regions.add_regions(self._regions())
        bed = str(tmpdir.join('t.bed'))
        gff = str(tmpdir.join('t.gff'))
        regions.to_bed(bed)
        regions.to_gff(gff, subset='chr2')
        assert [l[:3] for l in self._read(bed)] == [['chr1', '0', '100'], ['chr1', '100', '200'],
                                                    ['chr2', '0', '50']]
        assert [(l[0], l[3], l[4]) for l in self._read(gff)] == [('chr2', '1', '50')]
        regions.close()

    def test_hic_to_bed_matches_bigwig(self, tmpdir):
        import pyBigWig
        from fanc.hic import Hic
        hic = Hic()
        hic.add_regions([GenomicRegion(chromosome='chr1', start=i * 100 + 1, end=(i + 1) * 100)
                         for i in range(3)])
        bed = str(tmpdir.join('h.bed'))
        bw = str(tmpdir.join('h.bw'))
        hic.to_bed(bed)
        hic.to_bigwig(bw, score_field='ix')
        bed_intervals = [(int(l[1]), int(l[2])) for l in self._read(bed)]
        f = pyBigWig.open(bw)
        try:
            bw_intervals = [(start, end) for start, end, _ in f.intervals('chr1')]
        finally:
            f.close()
        assert bed_intervals == bw_intervals == [(0, 100), (100, 200), (200, 300)]
        hic.close()

    @staticmethod
    def _hic_file(tmpdir, n=60, bin_size=1000):
        from fanc.hic import Hic
        from fanc.matrix import Edge
        file_name = str(tmpdir.join('agg.hic'))
        hic = Hic(file_name=file_name, mode='w')
        hic.add_regions([GenomicRegion(chromosome='chr1', start=i * bin_size + 1,
                                       end=(i + 1) * bin_size) for i in range(n)])
        hic.add_edges([Edge(i, j, weight=100. / (1 + j - i))
                       for i in range(n) for j in range(i, n)])
        hic.close()
        return file_name

    def test_aggregate_tad_strength_keeps_bed_coordinates(self, tmpdir):
        # Regions are read 1-based (genomic_regions >= 0.1.0) and written
        # back as BED, so the start column must equal the input
        from fanc.commands import fanc_commands
        hic_file = self._hic_file(tmpdir)
        bed = str(tmpdir.join('tads.bed'))
        with open(bed, 'w') as f:
            f.write('chr1\t10000\t20000\nchr1\t30000\t45000\n')
        out = str(tmpdir.join('tad_strength.bed'))
        fanc_commands.aggregate(['fanc', 'aggregate', hic_file, bed, str(tmpdir.join('t.agg')),
                                 '--tads', '--pixels', '10', '--tad-strength', out])
        assert [l[:3] for l in self._read(out)] == [['chr1', '10000', '20000'],
                                                    ['chr1', '30000', '45000']]

    def test_aggregate_loop_strength_keeps_bedpe_coordinates(self, tmpdir):
        # Loops whose control regions fall outside the chromosome are dropped,
        # so keep both loops away from the ends
        from fanc.commands import fanc_commands
        hic_file = self._hic_file(tmpdir, n=100)
        bedpe = str(tmpdir.join('loops.bedpe'))
        with open(bedpe, 'w') as f:
            f.write('chr1\t10000\t11000\tchr1\t30000\t31000\n'
                    'chr1\t20000\t21000\tchr1\t40000\t41000\n')
        out = str(tmpdir.join('loop_strength.bedpe'))
        fanc_commands.aggregate(['fanc', 'aggregate', hic_file, bedpe, str(tmpdir.join('l.agg')),
                                 '--loops', '--pixels', '5', '--loop-strength', out])
        assert [l[:6] for l in self._read(out)] == [
            ['chr1', '10000', '11000', 'chr1', '30000', '31000'],
            ['chr1', '20000', '21000', 'chr1', '40000', '41000']]


# ---------------------------------------------------------------------------
# PERF-4: add_regions copies the regions of another RegionsTable column by column
# ---------------------------------------------------------------------------

from fanc.regions import all_regions


def _source_table(n=50, extra=True, seed=0):
    rng = np.random.default_rng(seed)
    fields = {'score': t.Float32Col(), 'name': t.StringCol(10), 'valid': t.BoolCol(dflt=True)} if extra else None
    table = RegionsTable(additional_fields=fields)
    regions = []
    for i in range(n):
        chromosome = 'chr1' if i < n // 2 else 'chrX'
        start = (i % (n // 2)) * 100 + 1
        kwargs = {'score': float(rng.uniform(-1, 1)), 'name': 'r{}'.format(i), 'valid': bool(i % 3)} if extra else {}
        regions.append(GenomicRegion(chromosome, start, start + 99, strand=[None, 1, -1][i % 3], **kwargs))
    table.add_regions(regions)
    # non-zero mask indices
    table._regions.modify_column(colname='_mask_ix', column=np.arange(n) * 2)
    return table


def _target_table(kind, existing=0):
    if kind == 'plain':
        table = RegionsTable()
    elif kind == 'shared':
        table = RegionsTable(additional_fields={'score': t.Float64Col(), 'valid': t.BoolCol(),
                                                'other': t.Int32Col(dflt=7)})
    else:  # a Hic matrix: bias and valid columns
        from fanc.hic import Hic
        table = Hic()
    if existing:
        table.add_regions([GenomicRegion('chr0', i * 10 + 1, i * 10 + 10) for i in range(existing)],
                          preserve_attributes=False)
    return table


class TestAddRegionsFromTable:
    @pytest.mark.parametrize("kind", ['plain', 'shared', 'hic'])
    @pytest.mark.parametrize("preserve_attributes", [True, False])
    @pytest.mark.parametrize("existing", [0, 4])
    @pytest.mark.parametrize("extra", [True, False])
    def test_same_as_region_by_region(self, kind, preserve_attributes, existing, extra):
        source = _source_table(extra=extra)
        targets = [_target_table(kind, existing) for _ in range(4)]
        try:
            # column by column (RegionIter / all_regions), and region by region from generators
            targets[0].add_regions(source.regions, preserve_attributes=preserve_attributes)
            targets[1].add_regions(source.regions(), preserve_attributes=preserve_attributes)
            targets[2].add_regions(all_regions(source), preserve_attributes=preserve_attributes)
            targets[3].add_regions(source.regions(lazy=True), preserve_attributes=preserve_attributes)
            fast, by_region, fast_lazy, lazy = (tg._regions.read() for tg in targets)
            for a, b in ((fast, by_region), (fast_lazy, lazy)):
                assert a.dtype == b.dtype
                for name in a.dtype.names:
                    np.testing.assert_array_equal(a[name], b[name], err_msg=name)
            np.testing.assert_array_equal(targets[0]._chromosomes_info.read(), targets[1]._chromosomes_info.read())
            assert len(targets[0].regions) == existing + len(source.regions)
            assert targets[0].chromosomes() == (['chr0'] if existing else []) + ['chr1', 'chrX']
            if preserve_attributes and kind == 'shared' and extra:
                np.testing.assert_allclose(fast['score'][existing:], source._regions.col('score'), rtol=1e-6)
            # lazy regions also carry the mask index
            assert (fast_lazy['_mask_ix'][existing:] != 0).any() == preserve_attributes
            assert not fast['_mask_ix'].any()
        finally:
            source.close()
            for tg in targets:
                tg.close()

    def test_table_itself_and_positional_argument(self):
        source = _source_table()
        a, b = _target_table('shared'), _target_table('shared')
        try:
            a.add_regions(source, False)
            b.add_regions(list(source.regions()), False)
            np.testing.assert_array_equal(a._regions.read(), b._regions.read())
        finally:
            for x in (source, a, b):
                x.close()

    def test_attribute_column_falls_back(self, monkeypatch):
        """A column only in the target with the name of a GenomicRegion attribute is filled from it."""
        source = _source_table()
        fast = RegionsTable(additional_fields={'center': t.Float64Col()})
        slow = RegionsTable(additional_fields={'center': t.Float64Col()})
        calls = []
        original = RegionsTable.add_region

        def spy(self, *args, **kwargs):
            calls.append(1)
            return original(self, *args, **kwargs)
        try:
            monkeypatch.setattr(RegionsTable, 'add_region', spy)
            fast.add_regions(source.regions)
            assert len(calls) == len(source.regions)
            monkeypatch.undo()
            slow.add_regions(source.regions())
            np.testing.assert_array_equal(fast._regions.read(), slow._regions.read())
            assert fast._regions.col('center')[0] == source.regions[0].center
        finally:
            for x in (source, fast, slow):
                x.close()

    def test_one_region_object(self, monkeypatch):
        """Only one sample region is created, not one per row."""
        source = _source_table(n=200)
        target = _target_table('hic')
        calls = []
        original = RegionsTable._row_to_region

        def spy(self, *args, **kwargs):
            calls.append(1)
            return original(self, *args, **kwargs)
        monkeypatch.setattr(RegionsTable, '_row_to_region', spy)
        try:
            target.add_regions(source.regions, preserve_attributes=True)
            assert len(target.regions) == 200
            assert len(calls) == 1
        finally:
            monkeypatch.undo()
            source.close()
            target.close()

    def test_empty_source(self):
        source = RegionsTable()
        target = _target_table('plain', existing=3)
        try:
            target.add_regions(source.regions)
            assert len(target.regions) == 3
            assert target.chromosomes() == ['chr0']
        finally:
            source.close()
            target.close()

    def test_chunks(self):
        source = _source_table(n=50)
        a, b = _target_table('shared'), _target_table('shared')
        try:
            a._add_regions_from_table(source, preserve_attributes=True, chunk_size=7)
            b.add_regions(source.regions(), preserve_attributes=True)
            np.testing.assert_array_equal(a._regions.read(), b._regions.read())
        finally:
            for x in (source, a, b):
                x.close()

    def test_all_regions(self):
        source = _source_table()
        try:
            regions = all_regions(source)
            assert regions._region_based is source and regions._lazy
            assert len(regions) == 50
            assert [r.start for r in regions] == [r.start for r in source.regions]
        finally:
            source.close()

        class NotATable(object):
            def regions(self, lazy=False):
                return iter(['lazy' if lazy else 'not lazy'])
        assert list(all_regions(NotATable())) == ['lazy']
