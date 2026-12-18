"""
Tests for fanc/architecture/stats.py (``cis_trans_ratio``) and the
``fanc cis-trans`` command.

Synthetic Hi-C matrices have a distance-decay intra-chromosomal part
(``10 / (1 + d)``) and a constant inter-chromosomal weight, so cis and
trans sums are known exactly and are checked against brute-force sums
over the dense matrix.

Regression tests for bugs found in the stats/helpers audit carry a
``# Regression STAT-n`` comment (see AUDIT.md, section 8).
"""
import os

import numpy as np
import pytest
from genomic_regions import GenomicRegion

import fanc
from fanc.architecture import stats
from fanc.architecture.stats import cis_trans_ratio
from fanc.hic import Hic
from fanc.matrix import Edge

B = 1000
TEST_MATRIX_DIR = os.path.join(os.path.dirname(os.path.realpath(__file__)), 'test_matrix')


def decay(d):
    return 10.0 / (1 + d)


def make_hic(spec=(('chr1', 4), ('chr2', 3)), inter=1.0, intra=True, skip=(),
             bias=None, file_name=None, **kwargs):
    """
    Hic with distance-decay intra- and constant inter-chromosomal contacts.

    :param spec: (chromosome, number of bins) tuples
    :param inter: inter-chromosomal weight, or None for no trans contacts
    :param intra: add intra-chromosomal contacts
    :param skip: global bin indices without any contact (unmappable)
    :param bias: optional bias vector
    """
    hic = Hic(file_name=file_name, mode='w', **kwargs)
    regions = []
    blocks = []
    offset = 0
    for chromosome, n in spec:
        regions += [GenomicRegion(chromosome=chromosome, start=i * B + 1, end=(i + 1) * B)
                    for i in range(n)]
        blocks.append((offset, n))
        offset += n
    hic.add_regions(regions)

    edges = []
    if intra:
        for o, n in blocks:
            for i in range(o, o + n):
                for j in range(i, o + n):
                    if i in skip or j in skip:
                        continue
                    edges.append(Edge(i, j, weight=decay(j - i)))
    if inter is not None:
        for a in range(len(blocks)):
            for b in range(a + 1, len(blocks)):
                oa, na = blocks[a]
                ob, nb = blocks[b]
                for i in range(oa, oa + na):
                    for j in range(ob, ob + nb):
                        if i in skip or j in skip:
                            continue
                        edges.append(Edge(i, j, weight=inter))
    if edges:
        hic.add_edges(edges)
    if bias is not None:
        hic.region_data('bias', bias)
    return hic


def ref_cis_trans(hic):
    """Raw cis / trans sums from the dense upper triangle."""
    m = np.array(np.ma.getdata(hic.matrix(norm=False, mask=False)), dtype=float)
    chromosomes = np.array([r.chromosome for r in hic.regions])
    upper = np.triu(np.ones(m.shape, dtype=bool))
    same = chromosomes[:, None] == chromosomes[None, :]
    return m[upper & same].sum(), m[upper & ~same].sum()


def ref_possible(hic):
    """Possible intra (upper triangle incl. diagonal) and inter pairs of mappable bins."""
    mappable = np.array(hic.mappable(), dtype=bool)
    counts = []
    for chromosome, (start, end) in hic.chromosome_bins.items():
        counts.append(int(mappable[start:end].sum()))
    intra = sum(c * (c + 1) // 2 for c in counts)
    inter = sum(counts[a] * counts[b] for a in range(len(counts))
                for b in range(a + 1, len(counts)))
    return intra, inter


SPECS = [
    (('chr1', 4), ('chr2', 3)),
    (('chr1', 5), ('chr2', 2), ('chr3', 3)),
    (('chr1', 1), ('chr2', 1)),
]


# ---------------------------------------------------------------------------
# cis_trans_ratio, unnormalised
# ---------------------------------------------------------------------------

class TestCisTransRatio:
    @pytest.mark.parametrize('spec', SPECS)
    @pytest.mark.parametrize('inter', [0.5, 3.0])
    def test_against_dense_reference(self, spec, inter):
        with make_hic(spec=spec, inter=inter) as hic:
            ratio, cis, trans, factor = cis_trans_ratio(hic)
            ref_cis, ref_trans = ref_cis_trans(hic)
        assert cis == pytest.approx(ref_cis)
        assert trans == pytest.approx(ref_trans)
        assert ratio == pytest.approx(ref_cis / (ref_cis + ref_trans))
        assert factor == 1.0

    def test_exact_values(self):
        # chr1 (4 bins): 4*10 + 3*5 + 2*10/3 + 10/4; chr2 (3 bins): 3*10 + 2*5 + 10/3
        # trans: 4 * 3 pixels of weight 1
        with make_hic() as hic:
            ratio, cis, trans, factor = cis_trans_ratio(hic)
        expected_cis = (40 + 15 + 20 / 3. + 2.5) + (30 + 10 + 10 / 3.)
        assert cis == pytest.approx(expected_cis)
        assert trans == pytest.approx(12.)
        assert ratio == pytest.approx(expected_cis / (expected_cis + 12.))

    def test_unmappable_bins(self):
        with make_hic(spec=(('chr1', 5), ('chr2', 4)), skip={1, 6}) as hic:
            ratio, cis, trans, _ = cis_trans_ratio(hic)
            ref_cis, ref_trans = ref_cis_trans(hic)
        assert cis == pytest.approx(ref_cis)
        assert trans == pytest.approx(ref_trans)
        assert trans == pytest.approx(4 * 3)

    def test_no_trans_contacts(self):
        with make_hic(inter=None) as hic:
            ratio, cis, trans, _ = cis_trans_ratio(hic)
        assert trans == 0
        assert cis > 0
        assert ratio == 1.0

    def test_only_trans_contacts(self):
        with make_hic(intra=False, inter=2.0) as hic:
            ratio, cis, trans, _ = cis_trans_ratio(hic)
        assert cis == 0
        assert trans == pytest.approx(24.)
        assert ratio == 0.0

    def test_single_chromosome(self):
        with make_hic(spec=(('chr1', 4),)) as hic:
            ratio, cis, trans, factor = cis_trans_ratio(hic)
        assert ratio == 1.0
        assert trans == 0
        assert factor == 1.0

    def test_uses_raw_weights(self):
        # a bias changes the normalised matrix, but not the raw cis/trans sums
        with make_hic() as plain:
            expected = cis_trans_ratio(plain)
        bias = [0.5, 2., 1., 3., 0.25, 1., 4.]
        with make_hic(bias=bias) as hic:
            normed = np.array(np.ma.getdata(hic.matrix(norm=True, mask=False)))
            raw = np.array(np.ma.getdata(hic.matrix(norm=False, mask=False)))
            assert not np.allclose(normed, raw)
            result = cis_trans_ratio(hic)
        assert result == pytest.approx(expected)

    def test_masked_edges_are_excluded(self):
        with make_hic() as hic:
            ratio_all, cis_all, trans_all, _ = cis_trans_ratio(hic)
            hic.filter_diagonal(distance=0)
            ratio, cis, trans, _ = cis_trans_ratio(hic)
        # the 7 diagonal pixels have weight 10 each
        assert cis == pytest.approx(cis_all - 70.)
        assert trans == pytest.approx(trans_all)
        assert ratio < ratio_all

    def test_file_round_trip(self, tmp_path):
        file_name = str(tmp_path / 'x.hic')
        make_hic(file_name=file_name).close()
        with make_hic() as hic:
            expected = cis_trans_ratio(hic)
        with fanc.load(file_name, mode='r') as hic:
            assert cis_trans_ratio(hic) == pytest.approx(expected)


class TestCisTransCompatibility:
    """Cooler and Juicer files through the same container interface."""

    @staticmethod
    def chromosome_pair_sums(hic):
        chromosomes = hic.chromosomes()
        cis = trans = 0.
        for a, chromosome1 in enumerate(chromosomes):
            for chromosome2 in chromosomes[a:]:
                s = sum(e.weight for e in hic.edges((chromosome1, chromosome2),
                                                    lazy=True, norm=False))
                if chromosome1 == chromosome2:
                    cis += s
                else:
                    trans += s
        return cis, trans

    @pytest.mark.parametrize('file_name', ['test_fanc.hic', 'test_cooler.hic',
                                           'test_juicer.hic'])
    def test_against_chromosome_pair_sums(self, file_name):
        hic = fanc.load(os.path.join(TEST_MATRIX_DIR, file_name), mode='r')
        try:
            ratio, cis, trans, factor = cis_trans_ratio(hic)
            ref_cis, ref_trans = self.chromosome_pair_sums(hic)
        finally:
            hic.close()
        assert cis == pytest.approx(ref_cis)
        assert trans == pytest.approx(ref_trans)
        assert ratio == pytest.approx(cis / (cis + trans))
        assert trans > 0

    def test_cooler_equals_native(self):
        results = []
        for file_name in ['test_fanc.hic', 'test_cooler.hic']:
            hic = fanc.load(os.path.join(TEST_MATRIX_DIR, file_name), mode='r')
            try:
                results.append(cis_trans_ratio(hic))
            finally:
                hic.close()
        assert results[0] == pytest.approx(results[1])


# ---------------------------------------------------------------------------
# cis_trans_ratio, normalised
# ---------------------------------------------------------------------------

class TestCisTransRatioNormalised:
    # Regression STAT-1
    @pytest.mark.parametrize('spec', SPECS)
    def test_against_reference(self, spec):
        with make_hic(spec=spec, inter=0.5) as hic:
            ratio, cis, trans, factor = cis_trans_ratio(hic, normalise=True)
            ref_cis, ref_trans = ref_cis_trans(hic)
            intra, inter = ref_possible(hic)
        f = intra / inter
        assert np.ndim(ratio) == 0 and np.ndim(factor) == 0
        assert factor == pytest.approx(f)
        assert ratio == pytest.approx(ref_cis / (ref_cis + ref_trans * f))
        assert cis == pytest.approx(ref_cis)
        assert trans == pytest.approx(ref_trans)

    # Regression STAT-1
    def test_uniform_matrix_is_one_half(self):
        # every bin pair (cis and trans) has the same weight: the normalised
        # ratio (cis per possible cis pair vs. trans per possible trans pair) is 0.5
        hic = Hic()
        regions = [GenomicRegion(chromosome=c, start=i * B + 1, end=(i + 1) * B)
                   for c, n in (('chr1', 4), ('chr2', 3), ('chr3', 2)) for i in range(n)]
        hic.add_regions(regions)
        hic.add_edges([Edge(i, j, weight=2.) for i in range(len(regions))
                       for j in range(i, len(regions))])
        try:
            ratio, _, _, _ = cis_trans_ratio(hic, normalise=True)
        finally:
            hic.close()
        assert ratio == pytest.approx(0.5)

    # Regression STAT-1
    def test_unmappable_bins(self):
        with make_hic(spec=(('chr1', 5), ('chr2', 4)), skip={1, 6}) as hic:
            ratio, cis, trans, factor = cis_trans_ratio(hic, normalise=True)
            intra, inter = ref_possible(hic)
        # 4 + 3 mappable bins: 10 + 6 intra pairs, 12 inter pairs
        assert (intra, inter) == (16, 12)
        assert factor == pytest.approx(16 / 12.)
        assert ratio == pytest.approx(cis / (cis + trans * 16 / 12.))

    # Regression STAT-2
    def test_single_chromosome(self):
        with make_hic(spec=(('chr1', 4),)) as hic:
            ratio, cis, trans, factor = cis_trans_ratio(hic, normalise=True)
        assert trans == 0
        assert ratio == 1.0


class TestCisTransEmpty:
    # Regression STAT-3
    @pytest.mark.parametrize('normalise', [False, True])
    def test_no_contacts(self, normalise):
        with make_hic(intra=False, inter=None) as hic:
            ratio, cis, trans, _ = cis_trans_ratio(hic, normalise=normalise)
        assert cis == 0 and trans == 0
        assert np.isnan(ratio)


# ---------------------------------------------------------------------------
# fanc cis-trans
# ---------------------------------------------------------------------------

def run_cis_trans(*args):
    from fanc.commands.fanc_commands import cis_trans
    cis_trans(['fanc', 'cis-trans'] + [str(a) for a in args])


@pytest.fixture
def hic_files(tmp_path):
    p1, p2 = str(tmp_path / 'a.hic'), str(tmp_path / 'b.hic')
    make_hic(file_name=p1).close()
    make_hic(spec=(('chr1', 5), ('chr2', 2), ('chr3', 3)), inter=3.0, file_name=p2).close()
    return p1, p2


def expected_rows(paths, normalise=False):
    rows = []
    for p in paths:
        with fanc.load(p, mode='r') as hic:
            ref_cis, ref_trans = ref_cis_trans(hic)
            if normalise:
                intra, inter = ref_possible(hic)
                f = intra / inter
            else:
                f = 1.0
        rows.append((p, ref_cis, ref_trans, ref_cis / (ref_cis + ref_trans * f), f))
    return rows


def parse_output(path):
    with open(path) as f:
        lines = f.read().splitlines()
    assert lines[0].split('\t') == ['file', 'cis', 'trans', 'ratio', 'factor']
    rows = []
    for line in lines[1:]:
        fields = line.split('\t')
        rows.append((fields[0],) + tuple(float(x) for x in fields[1:]))
    return rows


def assert_rows(rows, expected):
    assert len(rows) == len(expected)
    for row, exp in zip(rows, expected):
        assert row[0] == exp[0]
        assert row[1] == pytest.approx(exp[1])
        assert row[2] == pytest.approx(exp[2])
        assert row[3] == pytest.approx(exp[3], abs=5e-4)  # written with 3 decimals
        assert row[4] == pytest.approx(exp[4], abs=5e-4)


class TestCisTransCommand:
    def test_output_file(self, hic_files, tmp_path, capsys):
        out = str(tmp_path / 'ct.txt')
        run_cis_trans(*hic_files, '-o', out)
        assert_rows(parse_output(out), expected_rows(hic_files))
        stdout = capsys.readouterr().out
        for p in hic_files:
            assert p in stdout
        assert stdout.count('ratio:') == 2
        assert stdout.count('factor: 1.000') == 2

    def test_stdout_only(self, hic_files, capsys):
        run_cis_trans(hic_files[0])
        stdout = capsys.readouterr().out
        _, cis, trans, ratio, _ = expected_rows(hic_files[:1])[0]
        assert 'ratio: {:.3f}'.format(ratio) in stdout
        assert 'cis: ' in stdout and 'trans: ' in stdout

    def test_output_overwritten(self, hic_files, tmp_path):
        out = str(tmp_path / 'ct.txt')
        with open(out, 'w') as f:
            f.write('old content\n')
        run_cis_trans(hic_files[0], '-o', out)
        assert_rows(parse_output(out), expected_rows(hic_files[:1]))

    # Regression STAT-1
    def test_normalised(self, hic_files, tmp_path):
        out = str(tmp_path / 'ct.txt')
        run_cis_trans(*hic_files, '-n', '-o', out)
        assert_rows(parse_output(out), expected_rows(hic_files, normalise=True))

    # Regression STAT-5
    def test_prog_name(self):
        from fanc.commands.fanc_commands import cis_trans_parser
        assert cis_trans_parser().prog == 'fanc cis-trans'

    def test_parser_defaults(self):
        from fanc.commands.fanc_commands import cis_trans_parser
        args = cis_trans_parser().parse_args(['a.hic'])
        assert args.hic == ['a.hic']
        assert args.output is None
        assert args.normalise is False
        assert cis_trans_parser().parse_args(['a.hic', '--norm']).normalise is True


# ---------------------------------------------------------------------------
# edge-table fast path (STAT-4)
# ---------------------------------------------------------------------------

class TestCisTransSums:
    @staticmethod
    def loop_sums(hic):
        cis = trans = 0.
        chromosomes = {i: r.chromosome for i, r in enumerate(hic.regions)}
        for e in hic.edges(lazy=False, norm=False):
            if chromosomes[e.source] == chromosomes[e.sink]:
                cis += e.weight
            else:
                trans += e.weight
        return cis, trans

    # Regression STAT-4
    def test_fast_path_is_used(self, monkeypatch):
        results = []
        fast_path = stats._cis_trans_sums_tables

        def spy(*args):
            results.append(fast_path(*args))
            return results[-1]

        monkeypatch.setattr(stats, '_cis_trans_sums_tables', spy)
        with make_hic() as hic:
            ratio, cis, trans, _ = cis_trans_ratio(hic)
        assert len(results) == 1 and results[0] is not None
        assert trans == pytest.approx(12.)

    def test_fast_path_equals_edge_loop(self, monkeypatch):
        with make_hic(spec=(('chr1', 5), ('chr2', 2), ('chr3', 3)), skip={2}) as hic:
            hic.filter_diagonal(distance=1)
            fast = stats._cis_trans_sums(hic)
            monkeypatch.setattr(stats, '_cis_trans_sums_tables', lambda *args: None)
            slow = stats._cis_trans_sums(hic)
            reference = self.loop_sums(hic)
        assert fast == pytest.approx(slow)
        assert fast == pytest.approx(reference)

    def test_chunks(self, monkeypatch):
        with make_hic(spec=(('chr1', 5), ('chr2', 4))) as hic:
            expected = stats._cis_trans_sums(hic)
            monkeypatch.setattr(stats, '_CHUNK_SIZE', 3)
            assert stats._cis_trans_sums(hic) == pytest.approx(expected)
            assert expected == pytest.approx(self.loop_sums(hic))

    @pytest.mark.parametrize('partition_strategy', [2, 3, 'chromosome'])
    def test_partitions_across_chromosomes(self, partition_strategy):
        with make_hic(spec=(('chr1', 5), ('chr2', 2), ('chr3', 3)),
                      partition_strategy=partition_strategy) as hic:
            sums = stats._cis_trans_sums(hic)
            assert sums == pytest.approx(ref_cis_trans(hic))

    def test_no_weight_column_falls_back(self):
        with make_hic() as hic:
            hic._default_score_field = 'no_such_field'
            assert stats._cis_trans_sums_tables(hic, stats._bin_chromosome_ids(hic)) is None

    def test_bin_chromosome_ids(self):
        with make_hic(spec=(('chr1', 2), ('chr2', 3))) as hic:
            assert stats._bin_chromosome_ids(hic).tolist() == [0, 0, 1, 1, 1]

    def test_sums_are_floats(self):
        with make_hic(inter=None) as hic:
            _, cis, trans, _ = cis_trans_ratio(hic)
        assert isinstance(cis, float) and isinstance(trans, float)


class TestCisTransNormalisedCompatibility:
    @pytest.mark.parametrize('file_name', ['test_fanc.hic', 'test_cooler.hic'])
    def test_fixture(self, file_name):
        hic = fanc.load(os.path.join(TEST_MATRIX_DIR, file_name), mode='r')
        try:
            ratio, cis, trans, factor = cis_trans_ratio(hic, normalise=True)
            intra, inter = ref_possible(hic)
        finally:
            hic.close()
        assert factor == pytest.approx(intra / inter)
        assert ratio == pytest.approx(cis / (cis + trans * intra / inter))
        assert 0 < ratio < 1
