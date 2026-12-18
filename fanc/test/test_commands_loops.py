"""
Tests for the ``fanc loops`` and ``fanc overlap-peaks`` commands (audit
batch 3).

Commands are called in-process with an argv list, on the Rao et al. (2014)
chr11 test region (121 bins of 10 kb). Peak calling on it takes ~2 s.
Results are compared with the same steps done through the library.

Regression tests for bugs found in the audit are marked with their audit
ID (CMD-n, see AUDIT.md).
"""
import os
import shutil
import tempfile

import pytest
import tables

import fanc
import fanc.peaks
from fanc.commands.fanc_commands import loops, overlap_peaks
from fanc.peaks import (RaoPeakCaller, RaoPeakInfo, PeakInfo, FdrPeakFilter, MappabilityPeakFilter,
                        EnrichmentPeakFilter, DistancePeakFilter, ObservedPeakFilter, RaoPeakFilter,
                        RaoMergedPeakFilter, FdrSumFilter)

TEST_DIR = os.path.dirname(os.path.realpath(__file__))
DATA = os.path.join(TEST_DIR, 'test_peaks')
HIC = os.path.join(DATA, 'rao2014.chr11_77400000_78600000.hic')
PIXELS = os.path.join(DATA, 'rao2014.chr11_77400000_78600000.peaks')
PIXELS_FILTERED = os.path.join(DATA, 'rao2014.chr11_77400000_78600000.peaks_filtered')

pytestmark = pytest.mark.filterwarnings("ignore::DeprecationWarning",
                                        "ignore::FutureWarning",
                                        "ignore::UserWarning",
                                        "ignore::tables.NaturalNameWarning")


def run_loops(*args):
    loops(['fanc', 'loops'] + [str(a) for a in args])


def run_overlap(*args):
    overlap_peaks(['fanc', 'overlap-peaks'] + [str(a) for a in args])


def n_peaks(path):
    with fanc.load(str(path)) as p:
        return sum(1 for _ in p.edges(lazy=True))


def mask_names(path):
    with fanc.load(str(path)) as p:
        return [m.name for m in p.masks()]


def peak_type(path):
    with fanc.load(str(path)) as p:
        return type(p)


def is_open(path):
    return str(path) in tables.file._open_files.filenames


@pytest.fixture
def private_tmp(tmpdir, monkeypatch):
    """Temporary files of the command (tempfile module) go into this directory."""
    directory = tmpdir.mkdir('private_tmp')
    monkeypatch.setattr(tempfile, 'tempdir', str(directory))
    return directory


@pytest.fixture
def pixels(tmpdir):
    """A copy of the pixel peaks (RaoPeakInfo) that tests may modify."""
    path = str(tmpdir.join('pixels.peaks'))
    shutil.copy(PIXELS, path)
    return path


@pytest.fixture(scope='module')
def merged_files(tmpdir_factory):
    """
    Merged peaks (PeakInfo): a from the filtered pixel peaks (24 peaks), and
    b, the half of a with the lowest q-value sums.
    (Merging the unfiltered pixels gives a single peak.)
    """
    import numpy as np
    directory = tmpdir_factory.mktemp('merged')
    a, b = str(directory.join('a.peaks')), str(directory.join('b.peaks'))
    with fanc.load(PIXELS_FILTERED) as p:
        p.merged_peaks(a).close()
    shutil.copy(a, b)
    with fanc.load(b, mode='a') as p:
        cutoff = float(np.median([peak.q_value_sum for peak in p.peaks()]))
        p.filter(FdrSumFilter(cutoff=cutoff, mask=p.add_mask_description('fdr_sum', 'test')))
    assert 0 < n_peaks(b) < n_peaks(a)
    return a, b


@pytest.fixture
def merged(merged_files, tmpdir):
    path = str(tmpdir.join('merged.peaks'))
    shutil.copy(merged_files[0], path)
    return path


@pytest.fixture
def caller_calls(monkeypatch):
    """Record the RaoPeakCaller parameters and call_peaks arguments of the command."""
    calls = []
    original_init, original_call = RaoPeakCaller.__init__, RaoPeakCaller.call_peaks

    def init(self, **kwargs):
        calls.append(dict(init=kwargs))
        original_init(self, **kwargs)

    def call_peaks(self, hic, chromosome_pairs=None, file_name=None, **kwargs):
        calls[-1].update(chromosome_pairs=chromosome_pairs, file_name=file_name)
        return original_call(self, hic, chromosome_pairs=chromosome_pairs, file_name=file_name, **kwargs)

    monkeypatch.setattr(RaoPeakCaller, '__init__', init)
    monkeypatch.setattr(RaoPeakCaller, 'call_peaks', call_peaks)
    return calls


def library_filtered(source, tmpdir, *filters):
    """Number of peaks after applying (mask name, filter) pairs with the library."""
    path = str(tmpdir.join('library.peaks'))
    shutil.copy(source, path)
    with fanc.load(path, mode='a') as p:
        for name, make_filter in filters:
            p.filter(make_filter(p.add_mask_description(name, name)), queue=True)
        p.run_queued_filters()
    return n_peaks(path)


# ---------------------------------------------------------------------------
# fanc loops: peak calling
# ---------------------------------------------------------------------------

class TestLoopsCalling:
    def test_call(self, tmpdir, caller_calls):
        out = tmpdir.join('o.peaks')
        run_loops(HIC, out)
        assert caller_calls[0]['init'] == dict(p=None, w_init=None, min_locus_dist=None, n_processes=1,
                                               slice_size=200, cluster=False, min_mappable_fraction=0.0,
                                               max_locus_dist=None)
        assert caller_calls[0]['chromosome_pairs'] is None
        assert peak_type(out) is RaoPeakInfo
        with fanc.load(HIC) as hic:
            expected = RaoPeakCaller(n_processes=1, slice_size=200, min_mappable_fraction=0.0).call_peaks(hic)
            n = sum(1 for _ in expected.edges(lazy=True))
            expected.close()
        assert n_peaks(out) == n > 0

    def test_options(self, tmpdir, caller_calls):
        out = tmpdir.join('o.peaks')
        run_loops(HIC, out, '-p', 2, '-w', 4, '-t', 2, '--batch-size', 50, '--max-distance', 40,
                  '-c', 'chr11')
        assert caller_calls[0]['init'] == dict(p=2, w_init=4, min_locus_dist=2, n_processes=2,
                                               slice_size=50, cluster=False, min_mappable_fraction=0.0,
                                               max_locus_dist=40)
        assert caller_calls[0]['chromosome_pairs'] == [('chr11', 'chr11')]
        with fanc.load(str(out)) as p:
            assert all(abs(e.sink - e.source) <= 40 for e in p.edges(lazy=True))

    def test_call_and_filter(self, tmpdir):
        out = tmpdir.join('o.peaks')
        run_loops(HIC, out, '-q', 0.1, '-o', 5)
        assert mask_names(out)[-2:] == ['fdr', 'observed']
        unfiltered = tmpdir.join('u.peaks')
        run_loops(HIC, unfiltered)
        expected = library_filtered(str(unfiltered), tmpdir,
                                    ('fdr', lambda m: FdrPeakFilter(fdr_cutoff=0.1, mask=m)),
                                    ('observed', lambda m: ObservedPeakFilter(5, mask=m)))
        assert n_peaks(out) == expected < n_peaks(unfiltered)

    def test_call_merge_bedpe(self, tmpdir, private_tmp, caller_calls):
        out, bedpe = tmpdir.join('o.peaks'), tmpdir.join('o.bedpe')
        run_loops(HIC, out, '-j', '-b', bedpe, '--rh-filter', '-tmp')
        assert caller_calls[0]['file_name'] != str(out)  # pixels go to a temporary file
        assert peak_type(out) is PeakInfo
        n = n_peaks(out)
        assert 0 < n == len(bedpe.readlines())
        assert private_tmp.listdir() == []

    def test_tmp(self, tmpdir, private_tmp):
        out = tmpdir.join('o.peaks')
        run_loops(HIC, out, '-tmp')
        assert peak_type(out) is RaoPeakInfo and n_peaks(out) > 0
        assert private_tmp.listdir() == []

    def test_errors(self, tmpdir, pixels):
        with pytest.raises(SystemExit):  # no output for peak calling
            run_loops(HIC)
        with pytest.raises(SystemExit):  # no output for merging
            run_loops(pixels, '-j')
        existing = tmpdir.join('exists.peaks')
        existing.write('')
        with pytest.raises(SystemExit):
            run_loops(HIC, existing)
        assert existing.read() == ''

    def test_unsupported_input(self, tmpdir):
        # a FAN-C file that is not a matrix
        genome = str(tmpdir.join('genome.h5'))
        fanc.Genome.from_string(os.path.join(TEST_DIR, 'test_pairs', 'lambda_genome', 'lambda_virus.fa'),
                                file_name=genome).close()
        with pytest.raises(SystemExit):
            run_loops(genome, tmpdir.join('o.peaks'))

    # CMD-33 (fixed): an unknown input file type raises ValueError
    def test_unknown_input(self, tmpdir):
        bed = tmpdir.join('x.bed')
        bed.write('chr1\t1\t10\n')
        with pytest.raises(SystemExit):
            run_loops(bed, tmpdir.join('o.peaks'))
        garbage = tmpdir.join('x.txt')
        garbage.write('garbage\n')
        with pytest.raises(SystemExit):
            run_loops(garbage, tmpdir.join('o.peaks'))

    # CMD-33 (fixed): an unknown chromosome raises KeyError after creating the output
    def test_unknown_chromosome(self, tmpdir):
        out = tmpdir.join('o.peaks')
        with pytest.raises(SystemExit):
            run_loops(HIC, out, '-c', 'chrX')
        assert not out.exists()

    # CMD-33 (fixed): a neighborhood width <= peak size raises ValueError
    def test_width_not_larger_than_peak_size(self, tmpdir):
        with pytest.raises(SystemExit):
            run_loops(HIC, tmpdir.join('o.peaks'), '-p', 3, '-w', 3)

    # CMD-33 (fixed): call_peaks leaves its output file open when it fails
    def test_call_peaks_closes_output_on_error(self, tmpdir):
        out = str(tmpdir.join('o.peaks'))
        with fanc.load(HIC) as hic:
            with pytest.raises(KeyError):
                RaoPeakCaller(n_processes=1).call_peaks(hic, chromosome_pairs=[('chrX', 'chrX')],
                                                        file_name=out)
        assert not is_open(out)

    # CMD-32 (fixed): -tmp: a failure leaves the empty temporary output at the destination
    def test_tmp_failure_leaves_no_output(self, tmpdir, private_tmp, monkeypatch):
        def fail(*args, **kwargs):
            raise RuntimeError("peak calling failed")
        monkeypatch.setattr(RaoPeakCaller, 'call_peaks', fail)
        out = tmpdir.join('o.peaks')
        with pytest.raises(RuntimeError, match="peak calling failed"):
            run_loops(HIC, out, '-tmp')
        assert not out.exists()
        assert private_tmp.listdir() == []

    # CMD-34 (fixed): -b is silently ignored without merged peaks
    def test_bedpe_requires_merged_peaks(self, tmpdir):
        with pytest.raises(SystemExit):
            run_loops(PIXELS, tmpdir.join('o.peaks'), '-b', tmpdir.join('o.bedpe'))


# ---------------------------------------------------------------------------
# fanc loops: filtering and merging existing peaks
# ---------------------------------------------------------------------------

PIXEL_FILTERS = [
    (['-q', 0.1], 'fdr', lambda m: FdrPeakFilter(fdr_cutoff=0.1, mask=m)),
    (['--fdr-donut', 0.05, '--fdr-horizontal', 0.2, '--fdr-vertical', 0.2, '--fdr-lower-left', 0.1],
     'fdr', lambda m: FdrPeakFilter(fdr_d_cutoff=0.05, fdr_h_cutoff=0.2, fdr_v_cutoff=0.2,
                                    fdr_ll_cutoff=0.1, mask=m)),
    (['-m', 0.9], 'mappability', lambda m: MappabilityPeakFilter(mappability_cutoff=0.9, mask=m)),
    (['--mappability-donut', 0.9, '--mappability-horizontal', 0.8, '--mappability-vertical', 0.8,
      '--mappability-lower-left', 0.95],
     'mappability', lambda m: MappabilityPeakFilter(mappability_d_cutoff=0.9, mappability_h_cutoff=0.8,
                                                    mappability_v_cutoff=0.8, mappability_ll_cutoff=0.95,
                                                    mask=m)),
    (['-e', 2], 'enrichment', lambda m: EnrichmentPeakFilter(enrichment_cutoff=2, mask=m)),
    (['--enrichment-donut', 2, '--enrichment-horizontal', 1.5, '--enrichment-vertical', 1.5,
      '--enrichment-lower-left', 2],
     'enrichment', lambda m: EnrichmentPeakFilter(enrichment_d_cutoff=2, enrichment_h_cutoff=1.5,
                                                  enrichment_v_cutoff=1.5, enrichment_ll_cutoff=2, mask=m)),
    (['-d', 10], 'distance', lambda m: DistancePeakFilter(10, mask=m)),
    (['-o', 10], 'observed', lambda m: ObservedPeakFilter(10, mask=m)),
    (['--rh-filter'], 'rao_huntley', lambda m: RaoPeakFilter(mask=m)),
]


class TestLoopsFiltering:
    @pytest.mark.parametrize('args,mask,make_filter', PIXEL_FILTERS)
    def test_pixel_filters(self, tmpdir, pixels, args, mask, make_filter):
        out = tmpdir.join('o.peaks')
        run_loops(pixels, out, *args)
        assert mask_names(out)[-1] == mask
        n = library_filtered(PIXELS, tmpdir, (mask, make_filter))
        assert n_peaks(out) == n
        if mask != 'mappability':  # all test pixels are fully mappable
            assert n < n_peaks(PIXELS)
        assert n_peaks(pixels) == n_peaks(PIXELS)  # input unchanged

    def test_distance_filter_skipped(self, tmpdir, pixels):
        # pixels closer than the peak size are never tested
        out = tmpdir.join('o.peaks')
        run_loops(pixels, out, '-d', 2, '-p', 2)
        assert 'distance' not in mask_names(out)
        assert n_peaks(out) == n_peaks(PIXELS)

    def test_copy(self, tmpdir, pixels):
        out = tmpdir.join('o.peaks')
        run_loops(pixels, out)
        assert peak_type(out) is RaoPeakInfo and n_peaks(out) == n_peaks(PIXELS)

    def test_no_op_in_place(self, pixels):
        run_loops(pixels)
        assert n_peaks(pixels) == n_peaks(PIXELS)

    def test_merge(self, tmpdir, pixels):
        out = tmpdir.join('o.peaks')
        run_loops(pixels, out, '-j', '--merge-distance', 30000)
        assert peak_type(out) is PeakInfo
        with fanc.load(PIXELS) as p:
            expected = p.merged_peaks(euclidian_distance=30000)
            n = sum(1 for _ in expected.edges(lazy=True))
            expected.close()
        assert n_peaks(out) == n

    def test_merged_bedpe(self, tmpdir, merged):
        bedpe = tmpdir.join('o.bedpe')
        run_loops(merged, '-b', bedpe)
        assert len(bedpe.readlines()) == n_peaks(merged) > 0

    # CMD-31 (fixed): merged peaks input: the output file is not written
    def test_merged_copy(self, tmpdir, merged):
        out = tmpdir.join('o.peaks')
        run_loops(merged, out, '-j')  # -j is ignored for merged peaks
        assert peak_type(out) is PeakInfo and n_peaks(out) == n_peaks(merged)

    # CMD-31 (fixed): filtering pixel peaks in place fails (read-only)
    def test_pixel_filters_in_place(self, tmpdir, pixels):
        run_loops(pixels, '-q', 0.1)
        assert mask_names(pixels)[-1] == 'fdr'
        assert n_peaks(pixels) == library_filtered(PIXELS, tmpdir,
                                                   ('fdr', lambda m: FdrPeakFilter(fdr_cutoff=0.1, mask=m)))

    # CMD-31 (fixed): filtering pixel peaks before merging them fails (read-only)
    def test_filter_and_merge(self, tmpdir, pixels):
        out = tmpdir.join('o.peaks')
        run_loops(pixels, out, '-j', '-q', 0.1)
        assert n_peaks(pixels) == n_peaks(PIXELS)  # input unchanged
        filtered = tmpdir.join('filtered.peaks')
        run_loops(pixels, filtered, '-q', 0.1)
        with fanc.load(str(filtered)) as p:
            expected = p.merged_peaks()
            n = sum(1 for _ in expected.edges(lazy=True))
            expected.close()
        assert n_peaks(out) == n

    @pytest.mark.parametrize('args,mask,make_filter', [
        (['-s'], 'rao', lambda m: RaoMergedPeakFilter(mask=m)),
        (['--fdr-sum', 0.05], 'fdr_sum', lambda m: FdrSumFilter(cutoff=0.05, mask=m)),
    ])
    # CMD-31 (fixed): filtering merged peaks fails (read-only)
    def test_merged_filters(self, tmpdir, merged, args, mask, make_filter):
        out = tmpdir.join('o.peaks')
        run_loops(merged, out, *args)
        assert n_peaks(out) == library_filtered(merged, tmpdir, (mask, make_filter)) < n_peaks(merged)
        assert 'rao' not in mask_names(merged) and 'fdr_sum' not in mask_names(merged)

    # CMD-31 (fixed): filtering merged peaks in place fails (read-only)
    def test_merged_filters_in_place(self, tmpdir, merged):
        n = n_peaks(merged)
        run_loops(merged, '--fdr-sum', 0.05)
        assert n_peaks(merged) < n

    def test_in_place_tmp(self, tmpdir, pixels, private_tmp):
        run_loops(pixels, '-q', 0.1, '-tmp')
        assert n_peaks(pixels) == library_filtered(PIXELS, tmpdir,
                                                   ('fdr', lambda m: FdrPeakFilter(fdr_cutoff=0.1, mask=m)))
        assert private_tmp.listdir() == []

    def test_in_place_tmp_failure(self, pixels, private_tmp, monkeypatch):
        # the input is only replaced after successful filtering
        def fail(self, peak):
            raise RuntimeError("filter failed")
        monkeypatch.setattr(FdrPeakFilter, 'valid_peak', fail)
        with pytest.raises(RuntimeError, match="filter failed"):
            run_loops(pixels, '-q', 0.1, '-tmp')
        assert 'fdr' not in mask_names(pixels) and n_peaks(pixels) == n_peaks(PIXELS)
        assert private_tmp.listdir() == []

    def test_merged_filters_tmp_bedpe(self, tmpdir, merged, private_tmp):
        out, bedpe = tmpdir.join('o.peaks'), tmpdir.join('o.bedpe')
        run_loops(merged, out, '--fdr-sum', 0.05, '-tmp', '-b', bedpe)
        assert len(bedpe.readlines()) == n_peaks(out) < n_peaks(merged)
        assert private_tmp.listdir() == []

    # CMD-32 (fixed): -tmp: filtering pixel peaks into an output file fails
    def test_pixel_filters_tmp(self, tmpdir, pixels, private_tmp):
        out = tmpdir.join('o.peaks')
        run_loops(pixels, out, '-q', 0.1, '-tmp')
        assert n_peaks(out) == library_filtered(PIXELS, tmpdir,
                                                ('fdr', lambda m: FdrPeakFilter(fdr_cutoff=0.1, mask=m)))
        assert private_tmp.listdir() == []

    # CMD-32 (fixed): -tmp: an unsupported input leaves an empty output file
    def test_tmp_bad_input(self, tmpdir, private_tmp):
        bed = tmpdir.join('x.bed')
        bed.write('chr1\t1\t10\n')
        out = tmpdir.join('o.peaks')
        with pytest.raises((SystemExit, ValueError)):
            run_loops(bed, out, '-tmp')
        assert not out.exists()
        assert private_tmp.listdir() == []


# ---------------------------------------------------------------------------
# fanc overlap-peaks
# ---------------------------------------------------------------------------

def read_stats(path):
    with open(str(path)) as f:
        header = f.readline().rstrip('\n').split('\t')
        return [dict(zip(header, line.rstrip('\n').split('\t'))) for line in f]


class TestOverlapPeaks:
    def test_overlap(self, tmpdir, merged_files, private_tmp, monkeypatch):
        calls = []
        original = fanc.peaks.overlap_peaks

        def spy(peaks, max_distance=6000):
            calls.append((sorted(peaks), max_distance))
            return original(peaks, max_distance=max_distance)
        monkeypatch.setattr(fanc.peaks, 'overlap_peaks', spy)

        out = tmpdir.join('out')
        run_overlap(merged_files[0], merged_files[1], out, '-tmp')
        assert calls == [(['a', 'b'], 30000)]  # default: 3 bins
        # b is a subset of a
        assert sorted(os.listdir(str(out))) == ['a.peaks', 'a_b.peaks', 'stats_a_b.tsv']
        stats = read_stats(out.join('stats_a_b.tsv'))
        counts = {}
        for row in stats:
            name = '_'.join(n for n in ('a', 'b') if row[n] == 'True')
            assert n_peaks(out.join(name + '.peaks')) == int(row['n'])
            counts[name] = int(row['n'])
        n_a, n_b = n_peaks(merged_files[0]), n_peaks(merged_files[1])
        # at 3 bins, close peaks of one sample can also form a cluster
        assert counts['a_b'] <= n_b and sum(counts.values()) <= n_a
        assert private_tmp.listdir() == []

        # only identical centroids overlap
        out = tmpdir.join('out2')
        run_overlap(merged_files[0], merged_files[1], out, '-d', 1)
        stats = read_stats(out.join('stats_a_b.tsv'))
        counts = {'_'.join(n for n in ('a', 'b') if row[n] == 'True'): int(row['n']) for row in stats}
        assert counts == {'a_b': n_b, 'a': n_a - n_b}

    def test_names_and_distance(self, tmpdir, merged_files, monkeypatch):
        calls = []
        original = fanc.peaks.overlap_peaks
        monkeypatch.setattr(fanc.peaks, 'overlap_peaks',
                            lambda peaks, max_distance=6000: calls.append(max_distance) or
                            original(peaks, max_distance=max_distance))
        out = tmpdir.join('out')
        run_overlap(merged_files[0], merged_files[0], out, '-n', 'x', 'y', '-d', 5000)
        assert calls == [5000]
        assert sorted(os.listdir(str(out))) == ['stats_x_y.tsv', 'x_y.peaks']
        assert n_peaks(out.join('x_y.peaks')) == n_peaks(merged_files[0])

    # CMD-35 (fixed): pixel peaks (not merged) raise AttributeError
    def test_pixel_peaks_input(self, tmpdir, merged_files):
        with pytest.raises(SystemExit):
            run_overlap(PIXELS, merged_files[0], tmpdir.join('out'))

    @pytest.mark.parametrize('args', [
        ['a.peaks', 'out'],  # one input
        ['a.peaks', 'b.peaks', 'out', '-n', 'x'],  # names
        ['a.peaks', 'a.peaks', 'out'],  # duplicate names
    ])
    # CMD-35 (fixed): argument errors raise ValueError instead of a usage error
    def test_argument_errors(self, tmpdir, merged_files, args):
        shutil.copy(merged_files[0], str(tmpdir.join('a.peaks')))
        shutil.copy(merged_files[1], str(tmpdir.join('b.peaks')))
        with pytest.raises(SystemExit):
            run_overlap(*[str(tmpdir.join(a)) if a != '-n' and a != 'x' else a for a in args])

    def test_negative_distance(self, tmpdir, merged_files):
        with pytest.raises(SystemExit):
            run_overlap(merged_files[0], merged_files[1], tmpdir.join('out'), '-d', -1)

    # CMD-35 (fixed): -d 0 is replaced by the default distance
    def test_zero_distance(self, tmpdir, merged_files, monkeypatch):
        calls = []
        original = fanc.peaks.overlap_peaks
        monkeypatch.setattr(fanc.peaks, 'overlap_peaks',
                            lambda peaks, max_distance=6000: calls.append(max_distance) or
                            original(peaks, max_distance=max_distance))
        run_overlap(merged_files[0], merged_files[1], tmpdir.join('out'), '-d', 0)
        assert calls == [0]

    # CMD-35 (fixed): input files stay open, -tmp copies are left behind on failure
    def test_cleanup(self, tmpdir, merged_files, private_tmp, monkeypatch):
        run_overlap(merged_files[0], merged_files[1], tmpdir.join('out'))
        assert not is_open(merged_files[0]) and not is_open(merged_files[1])

        def fail(*args, **kwargs):
            raise RuntimeError("overlap failed")
        monkeypatch.setattr(fanc.peaks, 'overlap_peaks', fail)
        with pytest.raises(RuntimeError):
            run_overlap(merged_files[0], merged_files[1], tmpdir.join('out2'), '-tmp')
        assert private_tmp.listdir() == []
