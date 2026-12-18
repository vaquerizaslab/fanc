"""
Tests for the ``fanc pairs`` and ``fanc hic`` commands
(fanc/commands/fanc_commands.py, audit batch 1).

The command functions are called in-process with an argv list, so that
coverage is measured and library calls can be intercepted (spies that
record the arguments and call the original). Read pairs come from the
lambda phage SAM files of the pairs tests; Hi-C commands mostly use small
synthetic fragment-level matrices with two chromosomes.

Regression tests for bugs found in the audit are marked with
'# Regression CMD-n' (see AUDIT.md).
"""
import os
import shutil
import tempfile
import warnings

import numpy as np
import pytest
from genomic_regions import GenomicRegion

import fanc
import fanc.pairs
from fanc.commands.fanc_commands import hic as hic_command
from fanc.commands.fanc_commands import pairs as pairs_command
from fanc.hic import Hic
from fanc.matrix import Edge
from fanc.pairs import ReadPairs

TEST_DIR = os.path.dirname(os.path.realpath(__file__))
PAIRS_DIR = os.path.join(TEST_DIR, 'test_pairs')
SAM1 = os.path.join(PAIRS_DIR, 'lambda_reads1_sort.sam')
SAM2 = os.path.join(PAIRS_DIR, 'lambda_reads2_sort.sam')
CONTAMINANT = os.path.join(PAIRS_DIR, 'lambda_reads1_contaminant.sam')
BWA_SAM1 = os.path.join(PAIRS_DIR, 'test_bwa1.sam')
BWA_SAM2 = os.path.join(PAIRS_DIR, 'test_bwa2.sam')
GENOME_DIR = os.path.join(PAIRS_DIR, 'lambda_genome')
FASTA = os.path.join(GENOME_DIR, 'lambda_virus.fa')
LAMBDA = 'gi|9626243|ref|NC_001416.1|'

pytestmark = pytest.mark.filterwarnings("ignore::DeprecationWarning",
                                        "ignore::FutureWarning",
                                        "ignore::UserWarning")


def run_pairs(*args):
    pairs_command(['fanc', 'pairs'] + [str(a) for a in args])


def run_hic(*args):
    hic_command(['fanc', 'hic'] + [str(a) for a in args])


def read_stats(path):
    stats = {}
    with open(str(path)) as f:
        for line in f:
            name, value = line.rstrip('\n').split('\t')
            stats[name] = int(value)
    return stats


class _Closable(object):
    def close(self):
        pass


class Spy(object):
    """
    Replace attribute ``name`` of ``owner`` with a recording wrapper.

    Without call_original, the wrapper returns an object with a no-op close().
    """

    def __init__(self, monkeypatch, owner, name, call_original=True):
        self.calls = []
        original = getattr(owner, name)

        def spy(*args, **kwargs):
            self.calls.append((args, kwargs))
            if call_original:
                return original(*args, **kwargs)
            return _Closable()
        monkeypatch.setattr(owner, name, spy)


def n_edges(path, **kwargs):
    with fanc.load(str(path)) as m:
        return len(list(m.edges(**kwargs)))


@pytest.fixture
def private_tmp(tmpdir, monkeypatch):
    """Temporary files of the command (tempfile module) go into this directory."""
    directory = tmpdir.mkdir('private_tmp')
    monkeypatch.setattr(tempfile, 'tempdir', str(directory))
    return directory


# ---------------------------------------------------------------------------
# fixtures
# ---------------------------------------------------------------------------

@pytest.fixture(scope='module')
def lambda_pairs(tmpdir_factory):
    """Read pairs from the lambda SAM files (HindIII fragments), via the command."""
    path = str(tmpdir_factory.mktemp('lambda').join('lambda.pairs'))
    run_pairs(SAM1, SAM2, path, '-g', FASTA, '-r', 'HindIII')
    return path


@pytest.fixture
def pairs_copy(lambda_pairs, tmpdir):
    path = str(tmpdir.join('copy.pairs'))
    shutil.copy(lambda_pairs, path)
    return path


CHROMOSOMES = (('chr1', 20), ('chr2', 10))  # number of 500 bp fragments


def _fragments():
    return [GenomicRegion(chromosome=c, start=i * 500 + 1, end=(i + 1) * 500)
            for c, n in CHROMOSOMES for i in range(n)]


def write_hic(path, seed=1, scale=1):
    """Fragment-level Hic: distance decay plus noise, a few empty fragments."""
    rng = np.random.default_rng(seed)
    regions = _fragments()
    hic = Hic(file_name=str(path), mode='w')
    hic.add_regions(regions)
    edges = []
    for i in range(len(regions)):
        for j in range(i, len(regions)):
            if i in (5, 26) or j in (5, 26):
                continue
            same = regions[i].chromosome == regions[j].chromosome
            weight = int(rng.poisson((50. / (1 + j - i) if same else 1.) * scale))
            if weight > 0:
                edges.append(Edge(source=i, sink=j, weight=weight))
    hic.add_edges(edges)
    hic.close()
    return str(path)


@pytest.fixture
def frag_hic(tmpdir):
    return write_hic(tmpdir.join('frag.hic'))


@pytest.fixture
def binned_hic(tmpdir, frag_hic):
    path = str(tmpdir.join('binned.hic'))
    run_hic(frag_hic, path, '-b', '1kb')
    return path


def raw_matrix(path, key=None):
    with fanc.load(str(path)) as m:
        return np.asarray(m.matrix(key, norm=False, mask=False, check_valid=False))


# ---------------------------------------------------------------------------
# fanc pairs: loading
# ---------------------------------------------------------------------------

class TestPairsLoading:
    def test_sam(self, lambda_pairs):
        with fanc.load(lambda_pairs) as p:
            assert isinstance(p, ReadPairs)
            assert len(p) == 44
            regions = fanc.regions.genome_regions(FASTA, restriction_enzyme='HindIII')
            assert [(r.chromosome, r.start, r.end) for r in p.regions] == \
                [(r.chromosome, r.start, r.end) for r in regions.regions]

    def test_sam_options_reach_library(self, tmpdir, monkeypatch):
        spy = Spy(monkeypatch, fanc.pairs, 'generate_pairs_split')
        out = tmpdir.join('o.pairs')
        run_pairs(SAM1, SAM2, out, '-g', FASTA, '-r', 'HindIII,DpnII', '-m', '-u', '-q', '30',
                  '-c', CONTAMINANT, '-t', 2, '-b', 7, '-S', '-s', tmpdir.join('s.txt'))
        (sam1, sam2, regions), kwargs = spy.calls[0]
        assert (sam1, sam2) == (SAM1, SAM2)
        assert kwargs['restriction_enzyme'] == ['HindIII', 'DpnII']
        assert kwargs['output_file'] == str(out)
        assert (kwargs['threads'], kwargs['batch_size'], kwargs['check_sorted']) == (2, 7, False)
        filters = {type(f).__name__: f for f in kwargs['read_filters']}
        assert set(filters) == {'UnmappedFilter', 'UniquenessFilter', 'QualityFilter', 'ContaminantFilter'}
        assert not filters['UniquenessFilter'].strict
        assert filters['QualityFilter'].cutoff == 30
        names = {f.mask.name for f in kwargs['read_filters']}
        assert names == {'unmappable', 'multi-mapping', 'MAPQ', 'contaminant'}
        stats = read_stats(tmpdir.join('s.txt'))
        assert stats['unmappable'] == 6 and stats['contaminant'] > 0

    def test_bwa_filters(self, tmpdir, monkeypatch):
        spy = Spy(monkeypatch, fanc.pairs, 'generate_pairs_split', call_original=False)
        # strict uniqueness and alignment score fraction with BWA input
        run_pairs(BWA_SAM1, BWA_SAM2, tmpdir.join('o.pairs'), '-g', FASTA, '-r', 'HindIII',
                  '-us', '-q', '0.8')
        filters = {type(f).__name__: f for f in spy.calls[0][1]['read_filters']}
        assert set(filters) == {'BwaMemUniquenessFilter', 'BwaMemQualityFilter'}
        assert filters['BwaMemUniquenessFilter'].strict
        assert filters['BwaMemQualityFilter'].cutoff == 0.8

    def test_bwa_flag(self, tmpdir, monkeypatch):
        spy = Spy(monkeypatch, fanc.pairs, 'generate_pairs_split', call_original=False)
        run_pairs(SAM1, SAM2, tmpdir.join('o.pairs'), '-g', FASTA, '-r', 'HindIII', '-u', '--bwa')
        assert [type(f).__name__ for f in spy.calls[0][1]['read_filters']] == ['BwaMemUniquenessFilter']

    def test_fragments_bed(self, tmpdir, lambda_pairs):
        bed = str(tmpdir.join('fragments.bed'))
        with fanc.load(lambda_pairs) as p, open(bed, 'w') as f:
            for r in p.regions:
                f.write("{}\t{}\t{}\n".format(r.chromosome, r.start - 1, r.end))
        out = str(tmpdir.join('o.pairs'))
        run_pairs(SAM1, SAM2, out, '-g', bed)
        with fanc.load(out) as p, fanc.load(lambda_pairs) as q:
            assert len(p) == len(q)
            assert [(r.start, r.end) for r in p.regions] == [(r.start, r.end) for r in q.regions]

    def test_hicpro_text(self, tmpdir):
        txt = tmpdir.join('reads.txt')
        txt.write('r1\t{c}\t100\t+\t{c}\t30000\t-\nr2\t{c}\t5000\t-\t{c}\t20000\t+\n'.format(c=LAMBDA))
        out = str(tmpdir.join('o.pairs'))
        run_pairs(txt, out, '-g', FASTA, '-r', 'HindIII')
        with fanc.load(out) as p:
            assert len(p) == 2
            positions = sorted((pair.left.position, pair.right.position) for pair in p.pairs())
            assert positions == [(100, 30000), (5000, 20000)]

    def test_4dn_text(self, tmpdir):
        txt = tmpdir.join('reads.pairs')
        txt.write('## pairs format v1.0\n#columns: readID chr1 pos1 chr2 pos2 strand1 strand2\n'
                  'r1\t{c}\t100\t{c}\t30000\t+\t-\n'.format(c=LAMBDA))
        out = str(tmpdir.join('o.pairs'))
        run_pairs(txt, out, '-g', FASTA, '-r', 'HindIII', '-tmp')
        with fanc.load(out) as p:
            assert len(p) == 1

    def test_tmp(self, tmpdir, private_tmp):
        out = str(tmpdir.join('o.pairs'))
        run_pairs(SAM1, SAM2, out, '-g', FASTA, '-r', 'HindIII', '-tmp')
        with fanc.load(out) as p:
            assert len(p) == 44
        assert private_tmp.listdir() == []

    def test_errors(self, tmpdir, lambda_pairs):
        out = tmpdir.join('o.pairs')
        with pytest.raises(SystemExit):  # no genome
            run_pairs(SAM1, SAM2, out)
        with pytest.raises(SystemExit):  # FASTA without enzyme
            run_pairs(SAM1, SAM2, out, '-g', FASTA)
        with pytest.raises(SystemExit):  # output exists
            run_pairs(SAM1, SAM2, lambda_pairs, '-g', FASTA, '-r', 'HindIII')
        with pytest.raises(SystemExit):  # too many inputs
            run_pairs(SAM1, SAM2, SAM1, out, '-g', FASTA, '-r', 'HindIII')
        with pytest.raises(ValueError):  # unknown enzyme
            run_pairs(SAM1, SAM2, out, '-g', FASTA, '-r', 'NoSuchEnzyme')

    def test_force_overwrite(self, tmpdir):
        out = tmpdir.join('o.pairs')
        out.write('old')
        run_pairs(SAM1, SAM2, out, '-g', FASTA, '-r', 'HindIII', '-f')
        with fanc.load(str(out)) as p:
            assert len(p) == 44

    # Regression CMD-6: a folder of FASTA files (documented --genome input) raises IsADirectoryError
    def test_genome_folder(self, tmpdir):
        out = str(tmpdir.join('o.pairs'))
        run_pairs(SAM1, SAM2, out, '-g', GENOME_DIR, '-r', 'HindIII')
        with fanc.load(out) as p:
            assert len(p) == 44

    # Regression CMD-7: an alignment score fraction with Bowtie2 input silently removes all reads
    def test_score_fraction_with_bowtie2(self, tmpdir):
        with pytest.raises(SystemExit):
            run_pairs(SAM1, SAM2, tmpdir.join('o.pairs'), '-g', FASTA, '-r', 'HindIII', '-q', '0.5')

    # Regression CMD-9: the error message names --restriction-enzyme, which is not accepted
    def test_restriction_enzyme_spelling(self, tmpdir):
        out = str(tmpdir.join('o.pairs'))
        run_pairs(SAM1, SAM2, out, '-g', FASTA, '--restriction-enzyme', 'HindIII')
        assert os.path.exists(out)

    # Regression CMD-3: -tmp: a failed run leaves an empty output file at the destination
    def test_tmp_failure_leaves_no_output(self, tmpdir):
        out = tmpdir.join('o.pairs')
        with pytest.raises(Exception):
            run_pairs(SAM1, SAM2, out, '-g', FASTA, '-r', 'HindIII', '-c',
                      tmpdir.join('missing.sam'), '-tmp')
        assert not out.exists()

    # Regression CMD-3: -tmp: an early error is hidden by a TypeError
    def test_tmp_early_error(self, tmpdir):
        with pytest.raises(SystemExit):
            run_pairs(SAM1, SAM2, tmpdir.join('o.pairs'), '-g', FASTA, '-tmp')

    # Regression CMD-11: -tmp with text input leaks the temporary genome copy
    def test_tmp_text_input_cleanup(self, tmpdir, private_tmp):
        txt = tmpdir.join('reads.txt')
        txt.write('r1\t{c}\t100\t+\t{c}\t30000\t-\n'.format(c=LAMBDA))
        run_pairs(txt, tmpdir.join('o.pairs'), '-g', FASTA, '-r', 'HindIII', '-tmp')
        assert private_tmp.listdir() == []


# ---------------------------------------------------------------------------
# fanc pairs: filtering, statistics and plots
# ---------------------------------------------------------------------------

class TestPairsFiltering:
    def test_filters_reach_library(self, pairs_copy, monkeypatch, tmpdir):
        spies = {name: Spy(monkeypatch, ReadPairs, name)
                 for name in ('filter_inward', 'filter_outward', 'filter_re_dist',
                              'filter_self_ligated', 'filter_pcr_duplicates')}
        run_pairs(pairs_copy, '-i', 1000, '-o', 2000, '-d', 5000, '-l', '-p', 2,
                  '-s', tmpdir.join('s.txt'))
        assert spies['filter_inward'].calls[0][1]['minimum_distance'] == 1000
        assert spies['filter_outward'].calls[0][1]['minimum_distance'] == 2000
        assert spies['filter_re_dist'].calls[0][0][1:] == (5000,)
        assert len(spies['filter_self_ligated'].calls) == 1
        assert spies['filter_pcr_duplicates'].calls[0][1]['threshold'] == 2
        stats = read_stats(tmpdir.join('s.txt'))
        assert stats['total'] == 44
        assert stats['valid'] + sum(v for k, v in stats.items() if k not in ('total', 'valid')) >= 44

    def test_filter_results_match_library(self, pairs_copy, lambda_pairs, tmpdir):
        run_pairs(pairs_copy, '-i', 1000, '-o', 1000, '-d', 5000)
        reference = str(tmpdir.join('reference.pairs'))
        shutil.copy(lambda_pairs, reference)
        with fanc.load(reference, mode='a') as p:
            p.filter_inward(minimum_distance=1000, queue=True)
            p.filter_outward(minimum_distance=1000, queue=True)
            p.filter_re_dist(5000, queue=True)
            p.run_queued_filters()
            expected = sorted((e.source, e.sink) for e in p.edges(norm=False))
        with fanc.load(pairs_copy) as p:
            assert sorted((e.source, e.sink) for e in p.edges(norm=False)) == expected

    def test_ligation_auto_fails(self, pairs_copy):
        # too few pairs to estimate thresholds: a clear error instead of a traceback
        with pytest.raises(SystemExit):
            run_pairs(pairs_copy, '--filter-ligation-auto')

    def test_ligation_auto_other_errors(self, pairs_copy, monkeypatch):
        def fail(self, *args, **kwargs):
            raise RuntimeError("unexpected")
        monkeypatch.setattr(ReadPairs, 'filter_ligation_products', fail)
        with pytest.raises(RuntimeError, match="unexpected"):
            run_pairs(pairs_copy, '--filter-ligation-auto')

    def test_ligation_auto(self, pairs_copy, monkeypatch):
        spy = Spy(monkeypatch, ReadPairs, 'filter_ligation_products', call_original=False)
        inward = Spy(monkeypatch, ReadPairs, 'filter_inward', call_original=False)
        run_pairs(pairs_copy, '--filter-ligation-auto', '-i', 1000)
        assert len(spy.calls) == 1
        assert inward.calls == []  # overridden by --filter-ligation-auto

    def test_reset_filters(self, pairs_copy, tmpdir):
        run_pairs(pairs_copy, '-d', 1000)
        run_pairs(pairs_copy, '--reset-filters', '-s', tmpdir.join('s.txt'))
        stats = read_stats(tmpdir.join('s.txt'))
        assert stats['valid'] == stats['total'] == 44

    def test_in_place_tmp(self, pairs_copy, private_tmp, tmpdir):
        run_pairs(pairs_copy, '-d', 1000, '-tmp', '-s', tmpdir.join('s.txt'))
        stats = read_stats(tmpdir.join('s.txt'))
        assert stats['valid'] < 44
        with fanc.load(pairs_copy) as p:
            assert len(list(p.edges(norm=False))) == stats['valid']
        assert private_tmp.listdir() == []

    def test_plots(self, pairs_copy, tmpdir):
        files = [tmpdir.join(name) for name in ('stats.pdf', 're.pdf', 'ligation.pdf')]
        run_pairs(pairs_copy, '--statistics-plot', files[0], '--re-dist-plot', files[1],
                  '--ligation-error-plot', files[2])
        for f in files:
            assert f.size() > 0

    # Regression CMD-8: -p 0 (duplicates at identical positions) is ignored
    def test_zero_pcr_threshold(self, pairs_copy, monkeypatch):
        spy = Spy(monkeypatch, ReadPairs, 'filter_pcr_duplicates')
        run_pairs(pairs_copy, '-p', 0)
        assert spy.calls[0][1]['threshold'] == 0

    # Regression CMD-12: --re-dist-plot crashes when no valid pairs are left
    def test_re_dist_plot_without_pairs(self, pairs_copy, tmpdir):
        run_pairs(pairs_copy, '-d', 1, '--re-dist-plot', tmpdir.join('re.pdf'))
        assert tmpdir.join('re.pdf').size() > 0


# ---------------------------------------------------------------------------
# fanc hic: conversion, merging, binning
# ---------------------------------------------------------------------------

class TestHicMatrix:
    def test_pairs_to_hic(self, lambda_pairs, tmpdir):
        out = str(tmpdir.join('o.hic'))
        run_hic(lambda_pairs, out)
        with fanc.load(lambda_pairs) as p:
            expected = p.to_hic()
            assert np.array_equal(raw_matrix(out), np.asarray(expected.matrix(norm=False)))
            expected.close()

    def test_bin(self, frag_hic, tmpdir):
        out = str(tmpdir.join('o.hic'))
        run_hic(frag_hic, out, '-b', '1kb', '-t', 2)
        with fanc.load(frag_hic) as h:
            expected = h.bin(1000)
            assert np.array_equal(raw_matrix(out), np.asarray(expected.matrix(norm=False)))
            expected.close()
        with fanc.load(out) as h:
            assert h.bin_size == 1000

    # CMD-29 (fixed): intermediate objects are closed twice
    def test_no_double_close(self, frag_hic, tmpdir):
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter('always')
            run_hic(frag_hic, tmpdir.join('o.hic'), '-b', '1kb', '--downsample', '0.5', '-tmp')
        assert not [x for x in w if 'already closed' in str(x.message)]

    def test_bin_chromosomes(self, frag_hic, tmpdir):
        out = str(tmpdir.join('o.hic'))
        run_hic(frag_hic, out, '-b', '2kb', '--chromosomes', 'chr2')
        with fanc.load(out) as h:
            assert h.chromosomes() == ['chr2']

    def test_merge(self, tmpdir):
        a = write_hic(tmpdir.join('a.hic'), seed=1)
        b = write_hic(tmpdir.join('b.hic'), seed=2)
        out = str(tmpdir.join('o.hic'))
        run_hic(a, b, out)
        assert np.array_equal(raw_matrix(out), raw_matrix(a) + raw_matrix(b))

    def test_merge_pairs(self, lambda_pairs, tmpdir, private_tmp):
        out = str(tmpdir.join('o.hic'))
        run_hic(lambda_pairs, lambda_pairs, out, '-tmp')
        single = str(tmpdir.join('single.hic'))
        run_hic(lambda_pairs, single)
        assert np.array_equal(raw_matrix(out), 2 * raw_matrix(single))
        assert private_tmp.listdir() == []

    def test_copy_without_binning(self, frag_hic, tmpdir):
        out = str(tmpdir.join('o.hic'))
        run_hic(frag_hic, out)
        assert np.array_equal(raw_matrix(out), raw_matrix(frag_hic))

    def test_downsample(self, binned_hic, tmpdir):
        out = str(tmpdir.join('o.hic'))
        total = np.triu(raw_matrix(binned_hic)).sum()
        source = str(tmpdir.join('source.hic'))
        shutil.copy(binned_hic, source)
        run_hic(source, out, '--downsample', '0.5')
        assert np.triu(raw_matrix(out)).sum() == int(0.5 * total)
        out2 = str(tmpdir.join('o2.hic'))
        run_hic(binned_hic, out2, '--downsample', out)  # reference object
        assert np.triu(raw_matrix(out2)).sum() == int(0.5 * total)

    # Regression CMD-13: --downsample/--subset open the input in append mode and never close it
    def test_downsample_closes_input(self, binned_hic, tmpdir):
        run_hic(binned_hic, tmpdir.join('o.hic'), '--downsample', '0.5')
        with fanc.load(binned_hic, mode='a') as h:
            assert len(h.regions) == 15

    def test_subset(self, binned_hic, tmpdir):
        out = str(tmpdir.join('o.hic'))
        run_hic(binned_hic, out, '--subset', 'chr2,chr1:1-4000')
        with fanc.load(out) as h:
            # regions in the order given
            assert [(r.chromosome, r.start) for r in h.regions] == \
                [('chr2', 1), ('chr2', 1001), ('chr2', 2001), ('chr2', 3001), ('chr2', 4001),
                 ('chr1', 1), ('chr1', 1001), ('chr1', 2001), ('chr1', 3001)]

    def test_bin_and_subset(self, frag_hic, tmpdir, private_tmp):
        out = str(tmpdir.join('o.hic'))
        run_hic(frag_hic, out, '-b', '2kb', '--subset', 'chr2')
        with fanc.load(out) as h:
            assert h.chromosomes() == ['chr2'] and h.bin_size == 2000
        with fanc.load(frag_hic) as h:
            expected = h.bin(2000)
            assert np.array_equal(raw_matrix(out), np.asarray(expected.matrix(('chr2', 'chr2'), norm=False)))
            expected.close()
        assert private_tmp.listdir() == []

    def test_deepcopy(self, binned_hic, tmpdir):
        from fanc.compatibility.cooler import to_cooler
        cool = str(tmpdir.join('m.cool'))
        with fanc.load(binned_hic) as h:
            to_cooler(h, cool, multires=False, balance=False).close()
        out = str(tmpdir.join('o.hic'))
        run_hic(cool, out, '--deepcopy')
        with fanc.load(out) as h:
            assert isinstance(h, Hic)
        assert np.array_equal(raw_matrix(out), raw_matrix(binned_hic))

    def test_errors(self, binned_hic, frag_hic, tmpdir):
        from fanc.compatibility.cooler import to_cooler
        cool = str(tmpdir.join('m.cool'))
        with fanc.load(binned_hic) as h:
            to_cooler(h, cool, multires=False, balance=False).close()
        out = tmpdir.join('o.hic')
        with pytest.raises(SystemExit):  # Cooler without --deepcopy
            run_hic(cool, out)
        with pytest.raises(SystemExit):  # deepcopy of several files
            run_hic(binned_hic, binned_hic, out, '--deepcopy')
        bed = tmpdir.join('r.bed')
        bed.write('chr1\t0\t100\n')
        with pytest.raises(SystemExit):  # unsupported input type
            run_hic(str(bed), out)
        with pytest.raises(SystemExit):  # output exists
            run_hic(frag_hic, binned_hic, '-b', '1kb')
        with pytest.raises(SystemExit):
            run_hic(binned_hic, out, '-l', 1, '-a')
        with pytest.raises(SystemExit):
            run_hic(binned_hic, out, '-k', '-i')
        with pytest.raises(SystemExit):
            run_hic(binned_hic, out, '-k', '-n')

    def test_force_overwrite(self, frag_hic, binned_hic):
        run_hic(frag_hic, binned_hic, '-b', '2kb', '-f')
        with fanc.load(binned_hic) as h:
            assert h.bin_size == 2000

    # Regression CMD-1: binning a single input without output file silently discards the result
    def test_bin_without_output(self, frag_hic):
        with pytest.raises(SystemExit):
            run_hic(frag_hic, '-b', '1kb')

    # Regression CMD-1: downsampling a single input without output file silently discards the result
    def test_downsample_without_output(self, binned_hic):
        with pytest.raises(SystemExit):
            run_hic(binned_hic, '--downsample', '0.5')

    # Regression CMD-1: converting a single pairs file without output file silently discards the result
    def test_pairs_without_output(self, pairs_copy):
        with pytest.raises(SystemExit):
            run_hic(pairs_copy, '-n')

    # Regression CMD-2: --downsample and --subset both write to the output file
    def test_downsample_and_subset(self, binned_hic, tmpdir):
        out = str(tmpdir.join('o.hic'))
        run_hic(binned_hic, out, '--downsample', '0.5', '--subset', 'chr2')
        with fanc.load(out) as h:
            assert h.chromosomes() == ['chr2']
            total = np.triu(raw_matrix(binned_hic, ('chr2', 'chr2'))).sum()
            assert 0 < np.triu(raw_matrix(out)).sum() < total

    # Regression CMD-5: merged matrices keep the biases of the first input
    def test_merge_normalised(self, binned_hic, tmpdir):
        run_hic(binned_hic, '-n', '-m', 'vc')
        out = str(tmpdir.join('o.hic'))
        with pytest.warns(UserWarning, match="not normalised"):
            run_hic(binned_hic, binned_hic, out)
        with fanc.load(out) as h:
            assert np.all(h.bias_vector() == 1)
            assert np.array_equal(np.asarray(h.matrix(mask=False)), raw_matrix(out))

    # Regression CMD-10: --chromosomes without -b is ignored
    def test_chromosomes_without_binning(self, binned_hic, tmpdir):
        with pytest.raises(SystemExit):
            run_hic(binned_hic, tmpdir.join('o.hic'), '--chromosomes', 'chr1')

    # Regression CMD-11: -tmp fails for '@' notation and Cooler URIs
    def test_tmp_at_notation(self, binned_hic, tmpdir):
        from fanc.compatibility.cooler import to_cooler
        cool = str(tmpdir.join('m.cool'))
        with fanc.load(binned_hic) as h:
            to_cooler(h, cool, multires=False, balance=False).close()
        out = str(tmpdir.join('o.hic'))
        run_hic(cool + '@1kb@NONE', out, '--deepcopy', '-tmp')
        assert np.array_equal(raw_matrix(out), raw_matrix(binned_hic))

    def test_tmp_cooler_uri(self, binned_hic, tmpdir, private_tmp):
        from fanc.compatibility.cooler import to_cooler
        mcool = str(tmpdir.join('m.mcool'))
        with fanc.load(binned_hic) as h:
            to_cooler(h, mcool, resolutions=[1000, 2000], balance=False).close()
        out = str(tmpdir.join('o.hic'))
        run_hic(mcool + '::/resolutions/1000', out, '--deepcopy', '-tmp')
        assert np.array_equal(raw_matrix(out), raw_matrix(binned_hic))
        assert private_tmp.listdir() == []


# ---------------------------------------------------------------------------
# fanc hic: filters, normalisation, statistics
# ---------------------------------------------------------------------------

class TestHicFiltering:
    @pytest.mark.parametrize('args', [['-l', 'half'], ['-r', 0.8], ['-a'], ['-d', 0], ['-d', 2]])
    def test_filters_match_library(self, binned_hic, tmpdir, args):
        with fanc.load(binned_hic) as h:
            marginals = np.asarray(h.marginals(norm=False))
        if args[1:] == ['half']:
            # bins 2 and 13 contain an empty fragment: about half the median coverage
            args = ['-l', 0.75 * np.median(marginals)]
        reference = str(tmpdir.join('reference.hic'))
        shutil.copy(binned_hic, reference)
        out = str(tmpdir.join('o.hic'))
        run_hic(binned_hic, out, *args)
        with fanc.load(reference, mode='a') as h:
            option, value = args[0], args[1] if len(args) > 1 else None
            if option == '-l':
                h.filter_low_coverage_regions(cutoff=value)
            elif option == '-r':
                h.filter_low_coverage_regions(rel_cutoff=value)
            elif option == '-a':
                h.filter_low_coverage_regions(rel_cutoff=0.1)
            else:
                h.filter_diagonal(distance=value)
            expected = sorted((e.source, e.sink) for e in h.edges(norm=False))
        with fanc.load(out) as h:
            observed = sorted((e.source, e.sink) for e in h.edges(norm=False))
        assert observed == expected
        if option != '-a':  # nothing below 10% of the median here
            assert len(observed) < n_edges(binned_hic, norm=False)

    @pytest.mark.parametrize('args,method,kwargs', [
        (['-n'], 'kr', dict(whole_matrix=False, intra_chromosomal=True, restore_coverage=False)),
        (['-n', '-m', 'ICE', '-w'], 'ICE', dict(whole_matrix=True, intra_chromosomal=True, restore_coverage=False)),
        (['-n', '-m', 'vc', '-c'], 'vc', dict(whole_matrix=False, intra_chromosomal=True, restore_coverage=True)),
        (['-n', '-m', 'vc-sqrt', '--only-inter'], 'vc-sqrt',
         dict(whole_matrix=True, intra_chromosomal=False, restore_coverage=False)),
        (['-k'], 'kr', dict(whole_matrix=False, intra_chromosomal=True, restore_coverage=False)),
        (['-i'], 'ice', dict(whole_matrix=False, intra_chromosomal=True, restore_coverage=False)),
    ])
    def test_normalisation_options(self, binned_hic, tmpdir, monkeypatch, args, method, kwargs):
        spy = Spy(monkeypatch, Hic, 'normalise')
        out = str(tmpdir.join('o.hic'))
        run_hic(binned_hic, out, *args)
        (_, observed_method), observed_kwargs = spy.calls[0][0], spy.calls[0][1]
        assert observed_method == method
        assert observed_kwargs == kwargs
        with fanc.load(out) as h:
            assert not np.all(h.bias_vector() == 1)

    def test_deprecated_flags_warn(self, binned_hic, tmpdir):
        with pytest.warns(UserWarning, match="deprecated"):
            run_hic(binned_hic, tmpdir.join('o.hic'), '-i')

    def test_in_place(self, binned_hic):
        run_hic(binned_hic, '-d', 0, '-n', '-m', 'vc')
        with fanc.load(binned_hic) as h:
            assert 'diagonal' in h.filter_statistics()
            assert all(e.source != e.sink for e in h.edges(norm=False))
            assert not np.all(h.bias_vector() == 1)

    def test_in_place_tmp(self, binned_hic, private_tmp):
        run_hic(binned_hic, '-d', 0, '-tmp')
        with fanc.load(binned_hic) as h:
            assert all(e.source != e.sink for e in h.edges(norm=False))
        assert private_tmp.listdir() == []

    def test_reset_filters(self, binned_hic):
        n = n_edges(binned_hic, norm=False)
        run_hic(binned_hic, '-d', 0)
        run_hic(binned_hic, '--reset-filters')
        with fanc.load(binned_hic) as h:
            assert len(list(h.edges(norm=False))) == n

    def test_statistics_and_plots(self, binned_hic, tmpdir):
        out = str(tmpdir.join('o.hic'))
        run_hic(binned_hic, out, '-r', 0.5, '-d', 0, '-s', tmpdir.join('s.txt'),
                '--statistics-plot', tmpdir.join('s.pdf'), '--marginals-plot', tmpdir.join('m.pdf'))
        stats = read_stats(tmpdir.join('s.txt'))
        assert set(stats) == {'valid', 'low_coverage', 'diagonal'}
        with fanc.load(out) as h:
            assert stats['valid'] == len(list(h.edges(norm=False, check_valid=False)))
        assert tmpdir.join('s.pdf').size() > 0 and tmpdir.join('m.pdf').size() > 0

    # Regression CMD-4: --reset-filters keeps the biases and validity of the old normalisation
    def test_reset_filters_normalised(self, binned_hic):
        run_hic(binned_hic, '-r', 0.8, '-n', '-m', 'vc')
        with pytest.warns(UserWarning, match="normalise the matrix again"):
            run_hic(binned_hic, '--reset-filters')
        with fanc.load(binned_hic) as h:
            # no contact is hidden by biases computed on the filtered matrix
            assert len(list(h.edges())) == len(list(h.edges(check_valid=False)))
            assert all(r.valid for r in h.regions)
            assert np.all(h.bias_vector() == 1)

    def test_reset_filters_and_normalise(self, binned_hic):
        run_hic(binned_hic, '-r', 0.8, '-n', '-m', 'vc')
        with warnings.catch_warnings():
            warnings.simplefilter('error', UserWarning)
            run_hic(binned_hic, '--reset-filters', '-n', '-m', 'vc')
        with fanc.load(binned_hic) as h:
            assert len(list(h.edges())) == len(list(h.edges(check_valid=False)))
            assert not np.all(h.bias_vector() == 1)

    # Regression CMD-3: -tmp: a failed run copies its partial output to the destination
    def test_tmp_failure_leaves_no_output(self, binned_hic, tmpdir):
        out = tmpdir.join('o.hic')
        with pytest.raises(ValueError, match="Unknown normalisation method"):
            run_hic(binned_hic, out, '-d', 0, '-n', '-m', 'foo', '-tmp')
        assert not out.exists()
