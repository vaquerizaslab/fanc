"""
Tests for fanc/architecture/compartments.py: the O/E correlation matrix
(ABCompartmentMatrix.from_hic), eigenvector calculation and GC orientation,
A/B domains, compartment enrichment profiles (including
fanc.architecture.helpers.vector_enrichment_profile) and the
``fanc compartments`` command.

Synthetic Hi-C matrices have a distance decay multiplied by a compartment
factor (contacts within the same compartment are enriched), with
compartments alternating every ``PERIOD`` bins. Correlation matrices and
enrichment profiles are checked against brute-force references.

Tests marked xfail document bugs found in the compartments audit. Their
reason names the audit ID (COMP-n, see AUDIT.md).
"""
import os
import warnings
from bisect import bisect_left

import numpy as np
import pytest
from genomic_regions import GenomicRegion

import fanc
import fanc.architecture.compartments as compartments_module
from fanc.architecture.compartments import (ABCompartmentMatrix, calculate_gc_content,
                                            gc_content_vector, pairwise_correlation_rows)
from fanc.architecture.helpers import vector_enrichment_profile
from fanc.hic import Hic
from fanc.matrix import Edge
from fanc.regions import Genome

B = 1000
PERIOD = 10

# GC-rich (0.5) and GC-poor (0.4) repeat units for synthetic genomes
GC_RICH = 'GCAT'
GC_POOR = 'GCATA'


def xfail(audit_id, reason):
    return pytest.mark.xfail(strict=True, reason='{}: {}'.format(audit_id, reason))


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def compartment_labels(n, period=PERIOD):
    """+1 for bins in the first, third, ... block of `period` bins, else -1."""
    return np.array([1 if (i // period) % 2 == 0 else -1 for i in range(n)])


def compartment_weight(i, j, ci, cj):
    """Distance decay times compartment enrichment, with deterministic noise."""
    noise = 1 + 0.1 * (((i * 7 + j * 13) % 17) / 17.)
    return 100.0 / (1 + j - i) * (2.0 if ci == cj else 0.5) * noise


def make_hic(spec=(('chr1', 40),), skip=(), zero=(), inter=None, period=PERIOD,
             file_name=None, **kwargs):
    """
    Hic with bin size B and an alternating A/B compartment pattern.

    :param spec: (chromosome, number of bins) tuples
    :param skip: global bin indices without any contacts (unmappable)
    :param zero: (i, j) global index pairs without a contact
    :param inter: if not None, function (i, j, ci, cj) giving the weight of
                  inter-chromosomal contacts
    """
    hic = Hic(file_name=file_name, mode='w', **kwargs)
    regions = []
    for chromosome, n in spec:
        regions += [GenomicRegion(chromosome=chromosome, start=i * B + 1, end=(i + 1) * B)
                    for i in range(n)]
    hic.add_regions(regions)

    labels = []
    for _, n in spec:
        labels += list(compartment_labels(n, period))

    edges = []
    offset = 0
    offsets = []
    for _, n in spec:
        offsets.append((offset, n))
        for i in range(n):
            for j in range(i, n):
                gi, gj = offset + i, offset + j
                if gi in skip or gj in skip or (gi, gj) in zero:
                    continue
                edges.append(Edge(gi, gj, weight=compartment_weight(i, j, labels[gi], labels[gj])))
        offset += n

    if inter is not None:
        for a in range(len(offsets)):
            for b in range(a + 1, len(offsets)):
                oa, na = offsets[a]
                ob, nb = offsets[b]
                for i in range(oa, oa + na):
                    for j in range(ob, ob + nb):
                        if i not in skip and j not in skip:
                            edges.append(Edge(i, j, weight=inter(i, j, labels[i], labels[j])))
    hic.add_edges(edges)
    return hic


def make_ab(blocks):
    """
    ABCompartmentMatrix built directly from per-chromosome matrices.

    :param blocks: list of (chromosome, square matrix) tuples
    """
    ab = ABCompartmentMatrix()
    regions = []
    for chromosome, m in blocks:
        regions += [GenomicRegion(chromosome=chromosome, start=i * B + 1, end=(i + 1) * B)
                    for i in range(m.shape[0])]
    ab.add_regions(regions)
    edges = []
    offset = 0
    for _, m in blocks:
        n = m.shape[0]
        for i in range(n):
            for j in range(i, n):
                if not np.isnan(m[i, j]) and m[i, j] != 0:
                    edges.append(Edge(offset + i, offset + j, weight=m[i, j]))
        offset += n
    ab.add_edges(edges)
    return ab


def write_fasta(path, chromosomes, period=PERIOD, n_bins=(), flip=False):
    """
    FASTA with GC-rich sequence in the bins labelled +1 by
    compartment_labels (or -1 if flip), GC-poor sequence elsewhere and
    pure N in n_bins (local bin indices).

    :param chromosomes: (name, number of bins) tuples
    """
    with open(path, 'w') as f:
        for name, n in chromosomes:
            f.write('>{}\n'.format(name))
            seq = []
            for i, label in enumerate(compartment_labels(n, period)):
                if i in n_bins:
                    seq.append('N' * B)
                elif (label > 0) != flip:
                    seq.append(GC_RICH * (B // len(GC_RICH)))
                else:
                    seq.append(GC_POOR * (B // len(GC_POOR)))
            seq = ''.join(seq)
            for k in range(0, len(seq), 60):
                f.write(seq[k:k + 60] + '\n')
    return str(path)


def gc_rich_bins(n, flip=False, exclude=()):
    labels = compartment_labels(n)
    return [i for i in range(n) if ((labels[i] > 0) != flip) and i not in exclude]


def ref_oe(hic, chromosome, zero_oe=0.0):
    """O/E matrix of a chromosome computed from scratch (pixels without
    contacts get zero_oe)."""
    m = np.array(hic.matrix((chromosome, chromosome), mask=False), dtype=float)
    _, intra, _ = hic.expected_values()
    e = np.asarray(intra[chromosome])
    n = m.shape[0]
    oe = np.empty((n, n))
    for i in range(n):
        for j in range(n):
            oe[i, j] = m[i, j] / e[abs(i - j)] if m[i, j] != 0 else zero_oe
    return oe


def ref_pairwise_corr(x):
    """Pearson correlation of each pair of rows over the columns where
    both are finite (NaN with fewer than two such columns or no variance)."""
    n = x.shape[0]
    out = np.full((n, n), np.nan)
    for i in range(n):
        for j in range(n):
            both = np.isfinite(x[i]) & np.isfinite(x[j])
            a, b = x[i, both], x[j, both]
            if both.sum() >= 2 and np.std(a) > 0 and np.std(b) > 0:
                out[i, j] = np.corrcoef(a, b)[0, 1]
    return out


def ref_corr(hic, chromosome):
    """Pearson correlation between rows of the O/E matrix, using mappable
    bins only and, for each pair, only pixels where both have contacts.
    Entries of unmappable bins are NaN."""
    oe = ref_oe(hic, chromosome, zero_oe=np.nan)
    regions = list(hic.regions(chromosome))
    valid = np.array([r.valid for r in regions])
    out = np.full(oe.shape, np.nan)
    out[np.ix_(valid, valid)] = ref_pairwise_corr(oe[np.ix_(valid, valid)])
    return out


def stored_corr(ab, chromosome):
    """Correlation values stored in the AB matrix (NaN where no edge)."""
    m = np.array(ab.matrix((chromosome, chromosome), mask=False), dtype=float)
    present = np.zeros(m.shape, dtype=bool)
    offset = ab.chromosome_bins[chromosome][0]
    for edge in ab.edges((chromosome, chromosome), lazy=True, check_valid=False):
        present[edge.source - offset, edge.sink - offset] = True
        present[edge.sink - offset, edge.source - offset] = True
    m[~present] = np.nan
    return m


def top_eigenvectors(m):
    """Eigenvectors of a symmetric matrix sorted by decreasing eigenvalue."""
    w, v = np.linalg.eigh(m)
    order = np.argsort(-w)
    return w[order], v[:, order]


def ref_profile(hic, vector, percentiles=(20.0, 40.0, 60.0, 80.0, 100.0),
                exclude_chromosomes=(), inter_chromosomal=False,
                min_distance=0, symmetric_at=None, intra_chromosomal=True):
    """
    Brute-force enrichment profile: mean O/E of all pixels in the full
    (symmetric) matrix between mappable bins of each pair of vector
    categories, log2. Category cutoffs are percentiles of the vector over
    mappable, non-NaN bins of the included chromosomes. Rows/columns are
    ordered from the highest category to the lowest.
    """
    vector = np.asarray(vector, dtype=float)
    mappable = hic.mappable()
    chromosomes = [c for c in hic.chromosomes() if c not in exclude_chromosomes]
    cb = hic.chromosome_bins
    used = np.zeros(len(vector), dtype=bool)
    for c in chromosomes:
        used[cb[c][0]:cb[c][1]] = True
    used &= mappable & ~np.isnan(vector)
    values = vector[used]
    if symmetric_at is None:
        cutoffs = np.percentile(values, percentiles)
    else:
        cutoffs = np.concatenate((np.percentile(values[values <= symmetric_at], percentiles),
                                  np.percentile(values[values > symmetric_at], percentiles)))
    s = len(cutoffs)
    category = np.array([s - 1 - bisect_left(cutoffs, v) if bisect_left(cutoffs, v) < s else -1
                         for v in vector])

    total = np.zeros((s, s))
    count = np.zeros((s, s))
    for c1 in chromosomes:
        for c2 in chromosomes:
            if c1 != c2 and not inter_chromosomal:
                continue
            if c1 == c2 and not intra_chromosomal:
                continue
            oem = hic.matrix((c1, c2), oe=True, oe_per_chromosome=True)
            o1, o2 = cb[c1][0], cb[c2][0]
            for i in range(oem.shape[0]):
                for j in range(oem.shape[1]):
                    gi, gj = o1 + i, o2 + j
                    if not used[gi] or not used[gj] or category[gi] < 0 or category[gj] < 0:
                        continue
                    if c1 == c2 and abs(i - j) * hic.bin_size < min_distance:
                        continue
                    total[category[gi], category[gj]] += oem[i, j]
                    count[category[gi], category[gj]] += 1
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.log2(total / count), cutoffs[::-1]


@pytest.fixture
def hic():
    h = make_hic()
    yield h
    h.close()


@pytest.fixture
def hic2():
    """Two chromosomes with the same compartment pattern."""
    h = make_hic(spec=(('chr1', 40), ('chr2', 30)))
    yield h
    h.close()


@pytest.fixture
def ab(hic):
    a = ABCompartmentMatrix.from_hic(hic)
    yield a
    a.close()


@pytest.fixture
def ab2(hic2):
    a = ABCompartmentMatrix.from_hic(hic2)
    yield a
    a.close()


def assert_compartment_pattern(ev, n=40, period=PERIOD):
    """EV sign follows the compartment labels (up to a global sign)."""
    labels = compartment_labels(n, period)
    signs = np.sign(ev)
    assert np.all(signs == labels) or np.all(signs == -labels), signs


# ---------------------------------------------------------------------------
# from_hic: the O/E correlation matrix
# ---------------------------------------------------------------------------

class TestFromHic:
    def test_regions_and_class(self, hic, ab):
        assert isinstance(ab, ABCompartmentMatrix)
        assert len(ab.regions) == len(hic.regions)
        for r1, r2 in zip(ab.regions, hic.regions):
            assert (r1.chromosome, r1.start, r1.end) == (r2.chromosome, r2.start, r2.end)

    def test_correlation_matches_reference(self, hic, ab):
        np.testing.assert_allclose(stored_corr(ab, 'chr1'), ref_corr(hic, 'chr1'), atol=1e-5)

    def test_matrix_is_symmetric_with_unit_diagonal(self, ab):
        m = np.array(ab.matrix(), dtype=float)
        np.testing.assert_allclose(m, m.T, atol=1e-6)
        np.testing.assert_allclose(np.diag(m), 1.0, atol=1e-5)

    def test_no_inter_chromosomal_entries(self, ab2):
        assert sum(1 for _ in ab2.edges(('chr1', 'chr2'), lazy=True)) == 0

    def test_each_chromosome_matches_reference(self, hic2, ab2):
        for c in ('chr1', 'chr2'):
            np.testing.assert_allclose(stored_corr(ab2, c), ref_corr(hic2, c), atol=1e-5)

    def test_mappability_copied(self):
        h = make_hic(skip={5, 6})
        a = ABCompartmentMatrix.from_hic(h)
        np.testing.assert_array_equal(a.mappable(), h.mappable())
        assert not a.mappable()[5] and not a.mappable()[6]
        a.close()
        h.close()

    def test_unmappable_bins_have_no_correlation(self):
        h = make_hic(skip={5})
        a = ABCompartmentMatrix.from_hic(h)
        corr = stored_corr(a, 'chr1')
        assert np.all(np.isnan(corr[5, :]))
        assert np.all(np.isnan(corr[:, 5]))
        a.close()
        h.close()

    # Regression COMP-12: unmappable columns (O/E 1.0 under the mask) entered the correlation
    def test_correlation_ignores_unmappable_columns(self):
        h = make_hic(skip={5, 6})
        a = ABCompartmentMatrix.from_hic(h)
        np.testing.assert_allclose(stored_corr(a, 'chr1'), ref_corr(h, 'chr1'), atol=1e-5)
        a.close()
        h.close()

    # Regression COMP-13: pixels without contacts had O/E 1 (matrix.py); the
    # correlation now leaves them out pair by pair
    def test_correlation_ignores_missing_contacts(self):
        labels = compartment_labels(40)
        zero = {(i, j) for i in range(40) for j in range(i + 16, 40) if labels[i] != labels[j]}
        h = make_hic(zero=zero)
        a = ABCompartmentMatrix.from_hic(h)
        np.testing.assert_allclose(stored_corr(a, 'chr1'), ref_corr(h, 'chr1'), atol=1e-5)
        # differs from both filling options
        oe = ref_oe(h, 'chr1')
        for fill in (0., 1.):
            filled = np.where(np.isfinite(ref_oe(h, 'chr1', zero_oe=np.nan)), oe, fill)
            assert not np.allclose(stored_corr(a, 'chr1'), np.corrcoef(filled), atol=1e-3)
        a.close()
        h.close()

    def test_block_size_does_not_matter(self, monkeypatch):
        labels = compartment_labels(40)
        zero = {(i, j) for i in range(40) for j in range(i + 16, 40) if labels[i] != labels[j]}
        h = make_hic(zero=zero, skip={7})
        a = ABCompartmentMatrix.from_hic(h)
        expected = stored_corr(a, 'chr1')
        a.close()
        # 3 rows per block
        monkeypatch.setattr(compartments_module, 'CORRELATION_BLOCK_BYTES', 3 * 6 * 8 * 39)
        a = ABCompartmentMatrix.from_hic(h)
        np.testing.assert_allclose(stored_corr(a, 'chr1'), expected, atol=1e-12, equal_nan=True)
        a.close()
        h.close()

    def test_exclude_chromosomes_per_chromosome(self, hic2):
        a = ABCompartmentMatrix.from_hic(hic2, exclude_chromosomes=['chr2'])
        assert sum(1 for _ in a.edges(('chr2', 'chr2'), lazy=True)) == 0
        np.testing.assert_allclose(stored_corr(a, 'chr1'), ref_corr(hic2, 'chr1'), atol=1e-5)
        a.close()

    def test_single_bin_chromosome(self):
        h = make_hic(spec=(('chr1', 40), ('chr2', 1)))
        a = ABCompartmentMatrix.from_hic(h)
        assert sum(1 for _ in a.edges(('chr2', 'chr2'), lazy=True)) == 0
        a.close()
        h.close()

    def test_whole_genome(self):
        h = make_hic(spec=(('chr1', 20), ('chr2', 20)),
                     inter=lambda i, j, ci, cj: 2.0 if ci == cj else 1.0)
        a = ABCompartmentMatrix.from_hic(h, per_chromosome=False)
        assert not a.meta.per_chromosome
        m = np.array(h.matrix(oe=True, oe_per_chromosome=False).data, dtype=float)
        ref = np.corrcoef(m)
        np.testing.assert_allclose(np.array(a.matrix(), dtype=float), ref, atol=1e-5)
        assert sum(1 for _ in a.edges(('chr1', 'chr2'), lazy=True)) == 400
        a.close()
        h.close()

    # Regression COMP-10: whole-genome from_hic ignored exclude_chromosomes
    def test_whole_genome_exclude_chromosomes(self):
        h = make_hic(spec=(('chr1', 20), ('chr2', 20)),
                     inter=lambda i, j, ci, cj: 2.0 if ci == cj else 1.0)
        a = ABCompartmentMatrix.from_hic(h, per_chromosome=False, exclude_chromosomes=['chr2'])
        n = sum(1 for e in a.edges(lazy=True) if e.source >= 20 or e.sink >= 20)
        a.close()
        h.close()
        assert n == 0

    def test_explicit_oe_per_chromosome(self, hic):
        a = ABCompartmentMatrix.from_hic(hic, oe_per_chromosome=True)
        np.testing.assert_allclose(stored_corr(a, 'chr1'), ref_corr(hic, 'chr1'), atol=1e-5)
        a.close()

    def test_whole_genome_oe_per_chromosome(self):
        h = make_hic(spec=(('chr1', 20), ('chr2', 20)),
                     inter=lambda i, j, ci, cj: 2.0 if ci == cj else 1.0)
        a = ABCompartmentMatrix.from_hic(h, per_chromosome=False, oe_per_chromosome=True)
        m = np.array(h.matrix(oe=True, oe_per_chromosome=True).data, dtype=float)
        np.testing.assert_allclose(np.array(a.matrix(), dtype=float), np.corrcoef(m), atol=1e-5)
        a.close()
        h.close()

    def test_meta_defaults(self, ab):
        assert ab.meta.per_chromosome
        assert not ab.meta.has_ev
        assert ab.meta.eigenvector == 0
        assert not ab.meta.gc

    # Regression COMP-11: from_hic stored oe_per_chromosome before replacing the None default
    def test_meta_oe_per_chromosome(self, ab):
        assert ab.meta.oe_per_chromosome is not None and ab.meta.oe_per_chromosome

    def test_file_round_trip(self, hic, tmp_path):
        file_name = str(tmp_path / 'test.ab')
        a = ABCompartmentMatrix.from_hic(hic, file_name=file_name)
        ev = a.eigenvector()
        a.close()

        loaded = fanc.load(file_name)
        assert isinstance(loaded, ABCompartmentMatrix)
        assert loaded.meta.has_ev
        np.testing.assert_allclose(stored_corr(loaded, 'chr1'), ref_corr(hic, 'chr1'), atol=1e-5)
        np.testing.assert_allclose(loaded.eigenvector(), ev, atol=1e-6)
        assert [r.name for r in loaded.regions] == ['A' if v >= 0 else 'B' for v in ev]
        loaded.close()

    def test_tmpdir(self, hic, tmp_path):
        file_name = str(tmp_path / 'test.ab')
        a = ABCompartmentMatrix.from_hic(hic, file_name=file_name, tmpdir=str(tmp_path))
        a.close()
        loaded = fanc.load(file_name)
        np.testing.assert_allclose(stored_corr(loaded, 'chr1'), ref_corr(hic, 'chr1'), atol=1e-5)
        loaded.close()


# ---------------------------------------------------------------------------
# eigenvector
# ---------------------------------------------------------------------------

class TestEigenvector:
    def test_follows_compartments(self, ab):
        ev = ab.eigenvector()
        assert ev.shape == (40,)
        assert_compartment_pattern(ev)

    def test_matches_top_eigenvector(self, ab):
        ev = ab.eigenvector()
        m = np.array(ab.matrix(), dtype=float)
        _, v = top_eigenvectors(m)
        assert abs(abs(np.dot(ev, v[:, 0])) - 1) < 1e-6

    def test_second_eigenvector(self, ab):
        ev = ab.eigenvector(eigenvector=1)
        m = np.array(ab.matrix(), dtype=float)
        _, v = top_eigenvectors(m)
        assert abs(abs(np.dot(ev, v[:, 1])) - 1) < 1e-6
        assert ab.meta.eigenvector == 1

    def test_per_chromosome(self, ab2):
        ev = ab2.eigenvector()
        assert_compartment_pattern(ev[:40], 40)
        assert_compartment_pattern(ev[40:], 30)
        # each chromosome's EV is a unit eigenvector of its own block
        assert np.isclose(np.linalg.norm(ev[:40]), 1)
        assert np.isclose(np.linalg.norm(ev[40:]), 1)

    def test_whole_matrix_equals_per_chromosome_for_one_chromosome(self, ab):
        ev = ab.eigenvector(force=True)
        ev_whole = ab.eigenvector(per_chromosome=False, force=True)
        assert np.allclose(ev, ev_whole, atol=1e-6) or np.allclose(ev, -ev_whole, atol=1e-6)

    def test_whole_genome_matrix(self):
        h = make_hic(spec=(('chr1', 20), ('chr2', 20)),
                     inter=lambda i, j, ci, cj: 2.0 if ci == cj else 1.0)
        a = ABCompartmentMatrix.from_hic(h, per_chromosome=False)
        ev = a.eigenvector()
        _, v = top_eigenvectors(np.array(a.matrix(), dtype=float))
        assert abs(abs(np.dot(ev, v[:, 0])) - 1) < 1e-6
        assert_compartment_pattern(ev[:20], 20)
        a.close()
        h.close()

    def test_sub_region(self, ab2):
        ev = ab2.eigenvector()
        np.testing.assert_allclose(ab2.eigenvector(sub_region='chr2'), ev[40:], atol=1e-6)
        np.testing.assert_allclose(ab2.eigenvector(sub_region='chr1:5001-10000'), ev[5:10], atol=1e-6)

    def test_stores_scores_and_names(self, ab):
        ev = ab.eigenvector()
        np.testing.assert_allclose([r.score for r in ab.regions], ev, atol=1e-6)
        assert [r.name for r in ab.regions] == ['A' if v >= 0 else 'B' for v in ev]
        assert ab.meta.has_ev

    def test_cached(self, ab, monkeypatch):
        ev = ab.eigenvector()

        def fail(*args, **kwargs):
            raise AssertionError("eigenvector recalculated")
        monkeypatch.setattr(np.linalg, 'eigh', fail)
        np.testing.assert_allclose(ab.eigenvector(), ev, atol=1e-6)

    def test_force_recalculates(self, ab, monkeypatch):
        ab.eigenvector()
        calls = []
        eigh = np.linalg.eigh

        def counting(m):
            calls.append(1)
            return eigh(m)
        monkeypatch.setattr(np.linalg, 'eigh', counting)
        ab.eigenvector(force=True)
        assert len(calls) == 1
        ab.eigenvector(eigenvector=1)
        assert len(calls) == 2

    # Regression COMP-18: cached eigenvector was read back from a Float32 column
    def test_cached_full_precision(self, ab):
        ev = ab.eigenvector()
        np.testing.assert_array_equal(ab.eigenvector(), ev)

    def test_too_small_chromosome_is_nan(self):
        h = make_hic(spec=(('chr1', 40), ('chr2', 1)))
        a = ABCompartmentMatrix.from_hic(h)
        with pytest.warns(UserWarning, match='Cannot extract EV 1'):
            ev = a.eigenvector(eigenvector=1)
        assert np.isnan(ev[40])
        assert not np.any(np.isnan(ev[:40]))
        a.close()
        h.close()

    def test_read_only_file(self, hic, tmp_path):
        file_name = str(tmp_path / 'test.ab')
        a = ABCompartmentMatrix.from_hic(hic, file_name=file_name)
        a.close()
        ro = fanc.load(file_name)
        ev = ro.eigenvector()
        assert_compartment_pattern(ev)
        ro.close()
        ro = fanc.load(file_name)
        assert not ro.meta.has_ev
        ro.close()

    # Regression COMP-2: np.linalg.eig does not sort eigenvalues
    def test_leading_eigenvector_is_selected(self):
        # two uncorrelated arms with compartments; the longer arm has the
        # larger eigenvalue (9.8 vs 5.0 vs 0.2)
        def arm(n):
            s = compartment_labels(n, 3)
            return np.outer(s, s) * 0.8 + np.eye(n) * 0.2
        m = np.zeros((18, 18))
        m[:6, :6] = arm(6)
        m[6:, 6:] = arm(12)
        a = make_ab([('chr1', m)])
        _, v = top_eigenvectors(m)
        ev0 = a.eigenvector(force=True)
        ev1 = a.eigenvector(eigenvector=1, force=True)
        a.close()
        assert abs(abs(np.dot(ev0, v[:, 0])) - 1) < 1e-6
        assert abs(abs(np.dot(ev1, v[:, 1])) - 1) < 1e-6

    # Regression COMP-3: unmappable bins got EV 0 and were labelled A
    def test_unmappable_bins_are_nan(self):
        h = make_hic(skip={5, 6})
        a = ABCompartmentMatrix.from_hic(h)
        ev = a.eigenvector()
        names = [r.name for r in a.regions]
        a.close()
        h.close()
        assert np.all(np.isnan(ev[[5, 6]]))
        assert names[5] != 'A' and names[6] != 'A'

    # Regression COMP-3: chromosomes without correlations got the unit vector e_0 as EV
    def test_excluded_chromosome_is_nan(self, hic2):
        a = ABCompartmentMatrix.from_hic(hic2, exclude_chromosomes=['chr2'])
        ev = a.eigenvector()
        a.close()
        assert np.all(np.isnan(ev[40:]))

    # Regression COMP-3: single-bin chromosome got EV 1 without any correlation
    def test_single_bin_chromosome_is_nan(self):
        h = make_hic(spec=(('chr1', 40), ('chr2', 1)))
        a = ABCompartmentMatrix.from_hic(h)
        ev = a.eigenvector()
        a.close()
        h.close()
        assert np.isnan(ev[40])

    # Regression COMP-10: exclude_chromosomes only skipped GC orientation, not the EV calculation
    def test_exclude_chromosomes_in_eigenvector(self, ab2):
        ev = ab2.eigenvector(exclude_chromosomes=['chr2'], force=True)
        assert np.all(np.isnan(ev[40:]))

    # Regression COMP-11: cache ignored exclude_chromosomes
    def test_cache_respects_exclude_chromosomes(self, ab2, tmp_path):
        raw = ab2.eigenvector(force=True)
        # orient chr2 against its raw sign, so excluding it makes a difference
        flip = bool(raw[40] > 0)
        fasta = write_fasta(tmp_path / 'g.fa', [('chr1', 40)])
        with open(fasta, 'a') as f, open(write_fasta(tmp_path / 'g2.fa', [('chr2', 30)],
                                                     flip=flip)) as f2:
            f.write(f2.read())
        ab2.eigenvector(genome=fasta, force=True)
        ev = ab2.eigenvector(genome=fasta, exclude_chromosomes=['chr2'])
        expected = ab2.eigenvector(genome=fasta, exclude_chromosomes=['chr2'], force=True)
        np.testing.assert_allclose(ev, expected, atol=1e-6)

    # Regression COMP-11: eigenvector() overwrote meta.per_chromosome, which describes the matrix
    def test_whole_matrix_ev_keeps_matrix_meta(self, ab):
        ab.eigenvector(per_chromosome=False)
        assert ab.meta.per_chromosome

    # Regression COMP-11: oe_per_chromosome had no effect on the EV but overwrote the matrix meta
    def test_oe_per_chromosome_does_not_affect_ev(self, ab):
        ab.eigenvector()
        ab.eigenvector(oe_per_chromosome=False)
        assert ab.meta.oe_per_chromosome is not None and ab.meta.oe_per_chromosome


# ---------------------------------------------------------------------------
# GC orientation
# ---------------------------------------------------------------------------

class TestGCOrientation:
    @pytest.mark.parametrize('flip', [False, True])
    def test_gc_rich_bins_positive(self, ab, tmp_path, flip):
        fasta = write_fasta(tmp_path / 'g.fa', [('chr1', 40)], flip=flip)
        ev = ab.eigenvector(genome=fasta, force=True)
        assert_compartment_pattern(ev)
        assert np.all(ev[gc_rich_bins(40, flip)] > 0)
        assert ab.meta.gc

    def test_genome_object_not_cached(self, ab, tmp_path, monkeypatch):
        fasta = write_fasta(tmp_path / 'g.fa', [('chr1', 40)])
        genome = Genome.from_string(fasta)
        ab.eigenvector(genome=genome, force=True)
        calls = []
        eigh = np.linalg.eigh

        def counting(m):
            calls.append(1)
            return eigh(m)
        monkeypatch.setattr(np.linalg, 'eigh', counting)
        ab.eigenvector(genome=genome)
        genome.close()
        assert len(calls) == 1

    @pytest.mark.parametrize('flip', [False, True])
    def test_genome_object(self, ab, tmp_path, flip):
        fasta = write_fasta(tmp_path / 'g.fa', [('chr1', 40)], flip=flip)
        genome = Genome.from_string(fasta)
        ev = ab.eigenvector(genome=genome, force=True)
        assert np.all(ev[gc_rich_bins(40, flip)] > 0)
        # a Genome object passed in is not closed
        assert genome.chromosomes() == ['chr1']
        genome.close()

    def test_per_chromosome_orientation(self, ab2, tmp_path):
        fasta = write_fasta(tmp_path / 'g.fa', [('chr1', 40), ('chr2', 30)], flip=False)
        fasta_flip_chr2 = write_fasta(tmp_path / 'g2.fa', [('chr1', 40)], flip=False)
        with open(fasta_flip_chr2, 'a') as f, open(write_fasta(tmp_path / 'g3.fa', [('chr2', 30)],
                                                               flip=True)) as f2:
            f.write(f2.read())
        ev = ab2.eigenvector(genome=fasta, force=True)
        assert np.all(ev[gc_rich_bins(40)] > 0)
        assert np.all(ev[40 + np.array(gc_rich_bins(30))] > 0)
        ev = ab2.eigenvector(genome=fasta_flip_chr2, force=True)
        assert np.all(ev[gc_rich_bins(40)] > 0)
        assert np.all(ev[40 + np.array(gc_rich_bins(30, True))] > 0)

    def test_cache_with_genome(self, ab, tmp_path, monkeypatch):
        fasta = write_fasta(tmp_path / 'g.fa', [('chr1', 40)])
        ev = ab.eigenvector(genome=fasta, force=True)

        def fail(*args, **kwargs):
            raise AssertionError("eigenvector recalculated")
        monkeypatch.setattr(np.linalg, 'eigh', fail)
        np.testing.assert_allclose(ab.eigenvector(genome=fasta), ev, atol=1e-6)
        monkeypatch.undo()
        # no genome: not the cached (oriented) EV
        ab.eigenvector()
        assert not ab.meta.gc

    def test_chromosome_missing_from_genome(self, ab2, tmp_path):
        fasta = write_fasta(tmp_path / 'g.fa', [('chr1', 40)], flip=True)
        with pytest.warns(UserWarning, match='chr2'):
            ev = ab2.eigenvector(genome=fasta, force=True)
        assert np.all(ev[gc_rich_bins(40, True)] > 0)
        # chr2 not oriented, but still has an EV
        assert_compartment_pattern(ev[40:], 30)

    def test_excluded_chromosome(self, ab2, tmp_path):
        fasta = write_fasta(tmp_path / 'g.fa', [('chr1', 40), ('chr2', 30)], flip=True)
        ev = ab2.eigenvector(genome=fasta, exclude_chromosomes=['chr2'], force=True)
        assert np.all(ev[gc_rich_bins(40, True)] > 0)
        assert np.all(np.isnan(ev[40:]))

    # Regression COMP-1: unmappable N bins (EV 0, GC 0) were counted in A and could flip the EV
    def test_unmappable_gap_does_not_flip(self, tmp_path):
        gap = set(range(20, 32))
        h = make_hic(spec=(('chr1', 60),), skip=gap)
        a = ABCompartmentMatrix.from_hic(h)
        results = []
        for flip in (False, True):
            fasta = write_fasta(tmp_path / 'g{}.fa'.format(flip), [('chr1', 60)],
                                n_bins=gap, flip=flip)
            ev = a.eigenvector(genome=fasta, force=True)
            results.append(np.all(ev[gc_rich_bins(60, flip, exclude=gap)] > 0))
        a.close()
        h.close()
        assert all(results)

    # Regression COMP-4: "chr" prefix fallback looked up matrix regions under the genome name
    def test_genome_without_chr_prefix(self, ab, tmp_path):
        results = []
        for flip in (False, True):
            fasta = write_fasta(tmp_path / 'g{}.fa'.format(flip), [('1', 40)], flip=flip)
            ev = ab.eigenvector(genome=fasta, force=True)
            results.append(np.all(ev[gc_rich_bins(40, flip)] > 0))
        assert all(results)

    # Regression COMP-4: "chr" prefix fallback looked up matrix regions under the genome name
    def test_genome_with_chr_prefix(self, tmp_path):
        h = make_hic(spec=(('1', 40),))
        a = ABCompartmentMatrix.from_hic(h)
        results = []
        for flip in (False, True):
            fasta = write_fasta(tmp_path / 'g{}.fa'.format(flip), [('chr1', 40)], flip=flip)
            ev = a.eigenvector(genome=fasta, force=True)
            results.append(np.all(ev[gc_rich_bins(40, flip)] > 0))
        a.close()
        h.close()
        assert all(results)

    # Regression COMP-11: cache treated every genome as the same
    def test_cache_respects_genome(self, ab, tmp_path):
        fasta = write_fasta(tmp_path / 'g.fa', [('chr1', 40)], flip=False)
        fasta_flip = write_fasta(tmp_path / 'g2.fa', [('chr1', 40)], flip=True)
        ab.eigenvector(genome=fasta, force=True)
        ev = ab.eigenvector(genome=fasta_flip)
        assert np.all(ev[gc_rich_bins(40, True)] > 0)


class TestPairwiseCorrelation:
    def collect(self, x, block_rows=None):
        out = np.full((x.shape[0], x.shape[0]), np.nan)
        for start, block in pairwise_correlation_rows(x, block_rows=block_rows):
            out[start:start + block.shape[0]] = block
        return out

    def test_without_missing_values_equals_corrcoef(self):
        x = np.random.default_rng(1).normal(size=(12, 20))
        np.testing.assert_allclose(self.collect(x), np.corrcoef(x), atol=1e-12)

    @pytest.mark.parametrize('block_rows', [None, 1, 5, 100])
    def test_missing_values(self, block_rows):
        rng = np.random.default_rng(2)
        x = rng.normal(size=(15, 25))
        x[rng.random(x.shape) < 0.3] = np.nan
        np.testing.assert_allclose(self.collect(x, block_rows), ref_pairwise_corr(x),
                                   atol=1e-10, equal_nan=True)

    def test_too_few_shared_values(self):
        x = np.array([[1., 2., np.nan, np.nan],
                      [np.nan, np.nan, 3., 4.],
                      [1., 2., 3., 5.],
                      [2., 2., 2., 2.]])
        c = self.collect(x)
        assert np.isnan(c[0, 1]) and np.isnan(c[1, 0])  # no shared column
        assert np.isclose(c[0, 2], 1) and np.isclose(c[1, 2], 1)
        assert np.all(np.isnan(c[3]))  # no variance
        assert np.all(np.abs(c[np.isfinite(c)]) <= 1)


class TestGCContent:
    def test_fraction(self):
        assert calculate_gc_content('GGCC') == 1.0
        assert calculate_gc_content('GCAT') == 0.5
        assert calculate_gc_content('gcat') == 0.5

    def test_ambiguous_bases_ignored(self):
        assert calculate_gc_content('GCNN') == 1.0
        assert calculate_gc_content('GCATNNNN') == 0.5

    def test_gap_is_nan(self):
        # regression COMP-1: pure N (assembly gap) had GC content 0
        assert np.isnan(calculate_gc_content('NNNN'))
        assert np.isnan(calculate_gc_content('nnnn'))

    def test_vector(self, ab2, tmp_path):
        fasta = write_fasta(tmp_path / 'g.fa', [('chr1', 40)], n_bins={3})
        gc, missing = gc_content_vector(ab2, fasta)
        assert missing == ['chr2']
        assert gc.shape == (70,)
        assert np.isnan(gc[3]) and np.all(np.isnan(gc[40:]))
        np.testing.assert_allclose(gc[gc_rich_bins(40, exclude={3})], 0.5)
        np.testing.assert_allclose(gc[[i for i in range(40) if i not in gc_rich_bins(40) and i != 3]], 0.4)

    def test_vector_exclude(self, ab2, tmp_path):
        fasta = write_fasta(tmp_path / 'g.fa', [('chr1', 40), ('chr2', 30)])
        gc, missing = gc_content_vector(ab2, fasta, exclude_chromosomes=['chr1'])
        assert missing == []
        assert np.all(np.isnan(gc[:40])) and np.all(np.isfinite(gc[40:]))

    def test_vector_closes_genome_from_string(self, ab, tmp_path, monkeypatch):
        fasta = write_fasta(tmp_path / 'g.fa', [('chr1', 40)])
        opened = []
        from_string = Genome.from_string

        def recording(*args, **kwargs):
            g = from_string(*args, **kwargs)
            opened.append(g)
            return g
        monkeypatch.setattr(Genome, 'from_string', recording)
        gc_content_vector(ab, fasta)
        assert len(opened) == 1 and not opened[0].file.isopen


# ---------------------------------------------------------------------------
# domains
# ---------------------------------------------------------------------------

def domain_tuples(domains):
    return [(d.chromosome, d.start, d.end, d.name) for d in domains.regions]


class TestDomains:
    def test_domains(self, ab, tmp_path):
        fasta = write_fasta(tmp_path / 'g.fa', [('chr1', 40)])
        domains = ab.domains(genome=fasta)
        assert domain_tuples(domains) == [
            ('chr1', 1, 10000, 'A'), ('chr1', 10001, 20000, 'B'),
            ('chr1', 20001, 30000, 'A'), ('chr1', 30001, 40000, 'B'),
        ]

    def test_scores_are_mean_ev(self, ab):
        ev = ab.eigenvector()
        domains = list(ab.domains().regions)
        for k, d in enumerate(domains):
            assert np.isclose(d.score, np.mean(ev[k * 10:(k + 1) * 10]))
            assert d.name == ('A' if d.score >= 0 else 'B')

    def test_split_at_chromosome_boundary(self, tmp_path):
        # chr1 ends in B, chr2 starts in A; with a matching chr2 orientation
        # the two would still be separate domains on different chromosomes
        h = make_hic(spec=(('chr1', 35), ('chr2', 30)))
        a = ABCompartmentMatrix.from_hic(h)
        fasta = write_fasta(tmp_path / 'g.fa', [('chr1', 35), ('chr2', 30)])
        domains = domain_tuples(a.domains(genome=fasta))
        a.close()
        h.close()
        assert domains == [
            ('chr1', 1, 10000, 'A'), ('chr1', 10001, 20000, 'B'),
            ('chr1', 20001, 30000, 'A'), ('chr1', 30001, 35000, 'B'),
            ('chr2', 1, 10000, 'A'), ('chr2', 10001, 20000, 'B'),
            ('chr2', 20001, 30000, 'A'),
        ]

    def test_partial_sub_region(self, ab):
        all_domains = list(ab.domains().regions)
        domains = domain_tuples(ab.domains(sub_region='chr1:5001-25000'))
        assert [d[3] for d in domains] == [all_domains[0].name, all_domains[1].name,
                                           all_domains[2].name]
        assert (domains[0][1], domains[-1][2]) == (5001, 25000)

    def test_positional_sub_region(self, ab2):
        assert domain_tuples(ab2.domains('chr2')) == domain_tuples(ab2.domains(sub_region='chr2'))

    def test_unmappable_bins_split_domains(self):
        h = make_hic(skip={5, 6})
        a = ABCompartmentMatrix.from_hic(h)
        domains = domain_tuples(a.domains())
        a.close()
        h.close()
        assert [(d[1], d[2]) for d in domains[:3]] == [(1, 5000), (7001, 10000), (10001, 20000)]
        assert domains[0][3] == domains[1][3]

    def test_eigenvector_arguments_passed(self, ab):
        ev = ab.eigenvector(eigenvector=1, force=True)
        domains = list(ab.domains(eigenvector=1).regions)
        assert ab.meta.eigenvector == 1
        n_changes = int(np.sum(np.sign(ev[1:]) != np.sign(ev[:-1])))
        assert len(domains) == n_changes + 1

    def test_empty_matrix(self):
        a = ABCompartmentMatrix()
        assert len(list(a.domains().regions)) == 0
        a.close()

    # Regression COMP-5: domains(sub_region=...) indexed the sub-region EV with genome-wide indices
    def test_sub_region(self, ab2):
        all_domains = domain_tuples(ab2.domains())
        domains = domain_tuples(ab2.domains(sub_region='chr2'))
        assert domains == [d for d in all_domains if d[0] == 'chr2']

    # Regression COMP-5: domains() read a "region" kwarg that eigenvector() rejected
    def test_region_kwarg(self, ab2):
        domains = domain_tuples(ab2.domains(region='chr2'))
        assert all(d[0] == 'chr2' for d in domains)

    # Regression COMP-16: NaN EV bins were labelled B
    def test_nan_bins_not_labelled_b(self):
        h = make_hic(spec=(('chr1', 40), ('chr2', 1)))
        a = ABCompartmentMatrix.from_hic(h)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            domains = domain_tuples(a.domains(eigenvector=1))
            names = [r.name for r in a.regions]
        a.close()
        h.close()
        assert all(d[0] != 'chr2' for d in domains)
        assert names[40] != 'B'


# ---------------------------------------------------------------------------
# enrichment profile
# ---------------------------------------------------------------------------

class TestEnrichmentProfile:
    def test_matches_reference(self, hic, ab):
        ev = ab.eigenvector()
        m, cutoffs = ab.enrichment_profile(hic)
        ref_m, ref_cutoffs = ref_profile(hic, ev)
        np.testing.assert_allclose(m, ref_m, atol=1e-6)
        np.testing.assert_allclose(cutoffs, ref_cutoffs, atol=1e-6)
        assert m.shape == (5, 5)

    def test_compartment_enrichment(self, hic, ab):
        m, cutoffs = ab.enrichment_profile(hic)
        assert np.all(np.diff(cutoffs) < 0)
        # strongest A-A and B-B contacts enriched, A-B depleted
        assert m[0, 0] > 0 and m[-1, -1] > 0 and m[0, -1] < 0
        np.testing.assert_allclose(m, m.T)

    def test_two_chromosomes_matches_reference(self, hic2, ab2):
        ev = ab2.eigenvector()
        m, cutoffs = ab2.enrichment_profile(hic2)
        ref_m, ref_cutoffs = ref_profile(hic2, ev)
        np.testing.assert_allclose(m, ref_m, atol=1e-6)
        np.testing.assert_allclose(cutoffs, ref_cutoffs, atol=1e-6)

    def test_custom_percentiles(self, hic, ab):
        ev = ab.eigenvector()
        m, cutoffs = ab.enrichment_profile(hic, percentiles=(10, 50, 90, 100))
        ref_m, ref_cutoffs = ref_profile(hic, ev, percentiles=(10, 50, 90, 100))
        np.testing.assert_allclose(m, ref_m, atol=1e-6)
        np.testing.assert_allclose(cutoffs, ref_cutoffs, atol=1e-6)

    def test_percentiles_below_100(self, hic, ab):
        # values above the highest cutoff are in no category
        vector = np.sin(np.arange(40) / 3.)
        m, cutoffs = ab.enrichment_profile(hic, eigenvector=vector, percentiles=(25, 50, 75))
        ref_m, ref_cutoffs = ref_profile(hic, vector, percentiles=(25, 50, 75))
        np.testing.assert_allclose(cutoffs, ref_cutoffs, atol=1e-6)
        np.testing.assert_allclose(m, ref_m, atol=1e-6)

    def test_no_values(self, hic, ab):
        with pytest.raises(ValueError, match='No mappable region'):
            ab.enrichment_profile(hic, eigenvector=np.full(40, np.nan))

    def test_symmetric_at_without_split(self, hic, ab):
        with pytest.raises(ValueError, match='symmetric_at'):
            ab.enrichment_profile(hic, eigenvector=np.arange(40.), symmetric_at=100)

    def test_custom_eigenvector(self, hic, ab):
        vector = np.sin(np.arange(40) / 3.)
        m, cutoffs = ab.enrichment_profile(hic, eigenvector=vector)
        ref_m, ref_cutoffs = ref_profile(hic, vector)
        np.testing.assert_allclose(m, ref_m, atol=1e-6)
        np.testing.assert_allclose(cutoffs, ref_cutoffs, atol=1e-6)
        assert not ab.meta.has_ev

    def test_custom_eigenvector_wrong_length(self, hic, ab):
        with pytest.raises(ValueError, match='same number'):
            ab.enrichment_profile(hic, eigenvector=[1, 2, 3])

    def test_symmetric_at(self, hic, ab):
        vector = np.sin(np.arange(40) / 3.)
        m, cutoffs = ab.enrichment_profile(hic, eigenvector=vector, symmetric_at=0)
        ref_m, ref_cutoffs = ref_profile(hic, vector, symmetric_at=0)
        assert m.shape == (10, 10)
        np.testing.assert_allclose(cutoffs, ref_cutoffs, atol=1e-6)
        np.testing.assert_allclose(m, ref_m, atol=1e-6)

    def test_min_distance(self, hic, ab):
        ev = ab.eigenvector()
        m, _ = ab.enrichment_profile(hic, intra_chromosomal=3 * B)
        ref_m, _ = ref_profile(hic, ev, min_distance=3 * B)
        np.testing.assert_allclose(m, ref_m, atol=1e-6)

    # Regression COMP-19: intra_chromosomal=False was ignored
    def test_no_contacts(self, hic, ab):
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            m, _ = ab.enrichment_profile(hic, intra_chromosomal=False)
        assert np.all(np.isnan(m))

    def test_exclude_chromosomes(self, hic2, ab2):
        ev = ab2.eigenvector()
        m, cutoffs = ab2.enrichment_profile(hic2, exclude_chromosomes=['chr2'])
        ref_m, ref_cutoffs = ref_profile(hic2, ev, exclude_chromosomes=['chr2'])
        np.testing.assert_allclose(cutoffs, ref_cutoffs, atol=1e-6)
        np.testing.assert_allclose(m, ref_m, atol=1e-6)

    def test_passes_eigenvector_arguments(self, hic, ab, tmp_path):
        fasta = write_fasta(tmp_path / 'g.fa', [('chr1', 40)], flip=True)
        m, _ = ab.enrichment_profile(hic, genome=fasta)
        assert ab.meta.gc
        ev = ab.eigenvector(genome=fasta)
        assert np.all(ev[gc_rich_bins(40, True)] > 0)

    def test_only_gc(self, hic, ab, tmp_path):
        fasta = write_fasta(tmp_path / 'g.fa', [('chr1', 40)])
        m, cutoffs = ab.enrichment_profile(hic, only_gc=True, genome=fasta)
        genome = Genome.from_string(fasta)
        seq = genome['chr1'].sequence
        gc = [calculate_gc_content(seq[r.start - 1:r.end]) for r in hic.regions]
        genome.close()
        assert sorted(set(np.round(gc, 6))) == [0.4, 0.5]
        ref_m, ref_cutoffs = ab.enrichment_profile(hic, eigenvector=gc)
        np.testing.assert_allclose(cutoffs, ref_cutoffs)
        np.testing.assert_allclose(m, ref_m)
        assert not ab.meta.has_ev

    def test_only_gc_genome_object(self, hic, ab, tmp_path):
        fasta = write_fasta(tmp_path / 'g.fa', [('chr1', 40)])
        m1, c1 = ab.enrichment_profile(hic, only_gc=True, genome=fasta)
        genome = Genome.from_string(fasta)
        m2, c2 = ab.enrichment_profile(hic, only_gc=True, genome=genome)
        genome.close()
        np.testing.assert_allclose(c1, c2)
        np.testing.assert_allclose(m1, m2)

    def test_only_gc_missing_chromosome(self, hic2, ab2, tmp_path):
        fasta = write_fasta(tmp_path / 'g.fa', [('chr1', 40)])
        with pytest.warns(UserWarning, match='chr2'):
            m, _ = ab2.enrichment_profile(hic2, only_gc=True, genome=fasta)
        assert m.shape == (5, 5)

    def test_only_gc_requires_genome(self, hic, ab):
        with pytest.raises(ValueError, match='genome'):
            ab.enrichment_profile(hic, only_gc=True)

    # Regression COMP-17: only_gc never closed the Genome it opened
    def test_only_gc_closes_genome(self, hic, ab, tmp_path, monkeypatch):
        fasta = write_fasta(tmp_path / 'g.fa', [('chr1', 40)])
        opened = []
        from_string = Genome.from_string

        def recording(*args, **kwargs):
            g = from_string(*args, **kwargs)
            opened.append(g)
            return g
        monkeypatch.setattr(Genome, 'from_string', recording)
        ab.enrichment_profile(hic, only_gc=True, genome=fasta)
        assert opened and all(not g.file.isopen for g in opened)

    # Regression COMP-4: only_gc had no "chr" prefix fallback (KeyError)
    def test_only_gc_genome_without_chr_prefix(self, hic, ab, tmp_path):
        fasta = write_fasta(tmp_path / 'g.fa', [('1', 40)])
        ab.enrichment_profile(hic, only_gc=True, genome=fasta)

    # Regression COMP-6: percentile cutoffs included unmappable bins (EV 0)
    def test_unmappable_bins_not_in_percentiles(self):
        skip = set(range(20, 30))
        h = make_hic(skip=skip)
        a = ABCompartmentMatrix.from_hic(h)
        vector = np.sin(np.arange(40) / 3.)
        vector[list(skip)] = 0
        m, cutoffs = a.enrichment_profile(h, eigenvector=vector)
        ref_m, ref_cutoffs = ref_profile(h, vector)
        a.close()
        h.close()
        np.testing.assert_allclose(cutoffs, ref_cutoffs, atol=1e-6)
        np.testing.assert_allclose(m, ref_m, atol=1e-6)

    # Regression COMP-6: NaN vector values went into the lowest category
    def test_nan_values_ignored(self, hic, ab):
        vector = np.sin(np.arange(40) / 3.)
        vector[[3, 4, 5]] = np.nan
        m, cutoffs = ab.enrichment_profile(hic, eigenvector=vector)
        ref_m, ref_cutoffs = ref_profile(hic, vector)
        np.testing.assert_allclose(cutoffs, ref_cutoffs, atol=1e-6)
        np.testing.assert_allclose(m, ref_m, atol=1e-6)

    # Regression COMP-15: inter-chromosomal pixels had half the weight of intra-chromosomal ones
    def test_inter_chromosomal(self):
        h = make_hic(spec=(('chr1', 20), ('chr2', 20)),
                     inter=lambda i, j, ci, cj: 2.0 if ci == cj else 1.0)
        a = ABCompartmentMatrix.from_hic(h)
        vector = np.sin(np.arange(40) / 3.)
        m, _ = a.enrichment_profile(h, eigenvector=vector, inter_chromosomal=True)
        ref_m, _ = ref_profile(h, vector, inter_chromosomal=True)
        a.close()
        h.close()
        np.testing.assert_allclose(m, ref_m, atol=1e-6)

    # Regression COMP-19: intra_chromosomal=False was ignored
    def test_inter_chromosomal_only(self):
        h = make_hic(spec=(('chr1', 20), ('chr2', 20)),
                     inter=lambda i, j, ci, cj: 2.0 if ci == cj else 1.0)
        a = ABCompartmentMatrix.from_hic(h)
        vector = np.sin(np.arange(40) / 3.)
        m, _ = a.enrichment_profile(h, eigenvector=vector, intra_chromosomal=False,
                                    inter_chromosomal=True)
        ref_m, _ = ref_profile(h, vector, intra_chromosomal=False, inter_chromosomal=True)
        a.close()
        h.close()
        np.testing.assert_allclose(m, ref_m, atol=1e-6)

    # Regression COMP-15: whole-genome profile gave the diagonal twice the weight
    def test_whole_genome_equals_per_chromosome(self, hic, ab):
        vector = np.sin(np.arange(40) / 3.)
        m1, c1 = ab.enrichment_profile(hic, eigenvector=vector, per_chromosome=True)
        m2, c2 = ab.enrichment_profile(hic, eigenvector=vector, per_chromosome=False)
        np.testing.assert_allclose(c1, c2)
        np.testing.assert_allclose(m1, m2, atol=1e-6)

    def test_whole_genome_mode_skips_unmappable_and_inter(self):
        h = make_hic(spec=(('chr1', 20), ('chr2', 20)), skip={3, 25},
                     inter=lambda i, j, ci, cj: 2.0 if ci == cj else 1.0)
        a = ABCompartmentMatrix.from_hic(h)
        vector = np.sin(np.arange(40) / 3.)
        m1, _ = a.enrichment_profile(h, eigenvector=vector, per_chromosome=False)
        m_inter, _ = a.enrichment_profile(h, eigenvector=vector, per_chromosome=False,
                                          inter_chromosomal=True)
        a.close()
        h.close()
        assert np.all(np.isfinite(m1))
        np.testing.assert_allclose(m1, m1.T)
        # inter-chromosomal O/E (2 within, 1 between compartments) changes the profile
        assert not np.allclose(m1, m_inter)

    def test_whole_genome_mode_runs(self, hic, ab):
        vector = np.sin(np.arange(40) / 3.)
        m, cutoffs = ab.enrichment_profile(hic, eigenvector=vector, per_chromosome=False)
        assert m.shape == (5, 5)
        np.testing.assert_allclose(m, m.T)

    # Regression COMP-10: whole-genome profile ignored exclude_chromosomes
    def test_whole_genome_exclude_chromosomes(self, hic2, ab2):
        vector = np.sin(np.arange(70) / 3.)
        vector[40:] = 10.  # above every cutoff
        m, _ = ab2.enrichment_profile(hic2, eigenvector=vector, per_chromosome=False,
                                      exclude_chromosomes=['chr2'])
        ref_m, _ = ref_profile(hic2, vector, exclude_chromosomes=['chr2'])
        np.testing.assert_allclose(m, ref_m, atol=1e-6)

    # Regression COMP-11: enrichment_profile defaulted to per_chromosome=True whatever the meta said
    def test_default_per_chromosome_from_meta(self, monkeypatch):
        h = make_hic()
        a = ABCompartmentMatrix.from_hic(h, per_chromosome=False)
        captured = {}

        def fake(*args, **kwargs):
            captured.update(kwargs)
            return None, None
        monkeypatch.setattr(compartments_module, 'vector_enrichment_profile', fake)
        a.enrichment_profile(h)
        a.close()
        h.close()
        assert not captured['per_chromosome']


class TestVectorEnrichmentProfile:
    def test_mappable_default(self, hic):
        vector = np.sin(np.arange(40) / 3.)
        m1, c1 = vector_enrichment_profile(hic, vector)
        m2, c2 = vector_enrichment_profile(hic, vector, mappable=hic.mappable())
        np.testing.assert_allclose(m1, m2)
        np.testing.assert_allclose(c1, c2)

    def test_identical_breakpoints_copied(self, hic):
        # 70% of values identical: the 20/40/60% cutoffs coincide, the empty
        # categories take the values of their neighbour
        vector = np.concatenate([np.zeros(28), np.linspace(1, 2, 12)])
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            m, cutoffs = vector_enrichment_profile(hic, vector)
        assert np.all(np.isfinite(m))
        rev = list(cutoffs)
        assert sum(np.isclose(rev[i - 1], rev[i]) for i in range(1, len(rev))) == 2
        for i in range(len(rev) - 1, 0, -1):
            if np.isclose(rev[i - 1], rev[i]):
                np.testing.assert_allclose(m[:, i - 1], m[:, i])

    def test_collapse_identical_breakpoints(self, hic):
        vector = np.concatenate([np.zeros(24), np.linspace(1, 2, 16)])
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            m, cutoffs = vector_enrichment_profile(hic, vector, collapse_identical_breakpoints=True)
        # three identical cutoffs at 0 collapse into one
        assert len(cutoffs) == len(set(np.round(cutoffs, 9)))
        assert m.shape == (len(cutoffs), len(cutoffs))

    # Regression COMP-14: collapse_identical_breakpoints dropped the first cutoff
    def test_collapse_keeps_distinct_breakpoints(self, hic):
        vector = np.sin(np.arange(40) / 3.)
        m1, c1 = vector_enrichment_profile(hic, vector)
        m2, c2 = vector_enrichment_profile(hic, vector, collapse_identical_breakpoints=True)
        np.testing.assert_allclose(c1, c2)
        np.testing.assert_allclose(m1, m2)

    # Regression COMP-14: collapse_identical_breakpoints dropped the first cutoff
    def test_collapse_keeps_one_of_identical_breakpoints(self, hic):
        vector = np.concatenate([np.zeros(24), np.linspace(1, 2, 16)])
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            _, cutoffs = vector_enrichment_profile(hic, vector, collapse_identical_breakpoints=True)
        assert np.isclose(min(cutoffs), 0)


# ---------------------------------------------------------------------------
# fanc compartments
# ---------------------------------------------------------------------------

def run_compartments(*args):
    from fanc.commands.fanc_commands import compartments
    compartments(['fanc', 'compartments'] + [str(a) for a in args])


def read_bed(path):
    rows = []
    with open(path) as f:
        for line in f:
            fields = line.rstrip('\n').split('\t')
            score = np.nan if fields[4] == '.' else float(fields[4])
            rows.append((fields[0], int(fields[1]), int(fields[2]), fields[3], score))
    return rows


@pytest.fixture
def hic_file(tmp_path):
    path = str(tmp_path / 'test.hic')
    h = make_hic(spec=(('chr1', 40), ('chr2', 30)), file_name=path)
    h.close()
    return path


@pytest.fixture
def genome_file(tmp_path):
    return write_fasta(tmp_path / 'genome.fa', [('chr1', 40), ('chr2', 30)])


class TestCompartmentsCommand:
    def test_eigenvector_and_domains(self, hic_file, genome_file, tmp_path):
        ab_file, ev_file, domains_file = (tmp_path / 'ab', tmp_path / 'ev.bed', tmp_path / 'd.bed')
        run_compartments(hic_file, ab_file, '-v', ev_file, '-d', domains_file, '-g', genome_file)
        ev = read_bed(ev_file)
        assert len(ev) == 70
        assert ev[0][:3] == ('chr1', 0, 1000)
        for name, score in [(r[3], r[4]) for r in ev]:
            assert name == ('A' if score >= 0 else 'B')
        assert [r[3] for r in ev[:40]] == ['A' if c > 0 else 'B' for c in compartment_labels(40)]
        domains = read_bed(domains_file)
        assert [(d[0], d[1], d[2], d[3]) for d in domains] == [
            ('chr1', 0, 10000, 'A'), ('chr1', 10000, 20000, 'B'),
            ('chr1', 20000, 30000, 'A'), ('chr1', 30000, 40000, 'B'),
            ('chr2', 0, 10000, 'A'), ('chr2', 10000, 20000, 'B'),
            ('chr2', 20000, 30000, 'A'),
        ]
        ab = fanc.load(str(ab_file))
        assert isinstance(ab, ABCompartmentMatrix)
        assert ab.meta.has_ev and ab.meta.gc
        ab.close()

    def test_eigenvector_region(self, hic_file, tmp_path):
        ev_file = tmp_path / 'ev.bed'
        run_compartments(hic_file, tmp_path / 'ab', '-v', ev_file, '-r', 'chr2')
        ev = read_bed(ev_file)
        assert len(ev) == 30 and all(r[0] == 'chr2' for r in ev)

    def test_eigenvector_index(self, hic_file, tmp_path):
        ab_file = tmp_path / 'ab'
        run_compartments(hic_file, ab_file, '-v', tmp_path / 'ev.bed', '-i', '2')
        ab = fanc.load(str(ab_file))
        assert ab.meta.eigenvector == 1
        ab.close()

    def test_ab_matrix_as_input(self, hic_file, tmp_path):
        ab_file = tmp_path / 'ab'
        run_compartments(hic_file, ab_file)
        run_compartments(ab_file, '-v', tmp_path / 'ev.bed')
        assert len(read_bed(tmp_path / 'ev.bed')) == 70

    def test_existing_ab_matrix_reused(self, hic_file, tmp_path, monkeypatch):
        ab_file = tmp_path / 'ab'
        run_compartments(hic_file, ab_file)

        def fail(*args, **kwargs):
            raise AssertionError("AB matrix recalculated")
        monkeypatch.setattr(ABCompartmentMatrix, 'from_hic', fail)
        run_compartments(hic_file, ab_file, '-v', tmp_path / 'ev.bed')
        assert len(read_bed(tmp_path / 'ev.bed')) == 70

    def test_recalculate(self, hic_file, tmp_path):
        ab_file = tmp_path / 'ab'
        run_compartments(hic_file, ab_file, '-v', tmp_path / 'ev.bed')
        run_compartments(hic_file, ab_file, '-v', tmp_path / 'ev2.bed', '--recalculate')
        ev1 = [r[4] for r in read_bed(tmp_path / 'ev.bed')]
        ev2 = [r[4] for r in read_bed(tmp_path / 'ev2.bed')]
        np.testing.assert_allclose(np.abs(ev1), np.abs(ev2), atol=1e-6)

    def test_output_exists(self, hic_file, tmp_path):
        domains_file = tmp_path / 'd.bed'
        domains_file.write_text('')
        with pytest.raises(SystemExit):
            run_compartments(hic_file, tmp_path / 'ab', '-d', domains_file)
        run_compartments(hic_file, tmp_path / 'ab', '-d', domains_file, '-f')
        assert len(read_bed(domains_file)) > 0

    def test_ab_output_required(self, hic_file):
        with pytest.raises(SystemExit):
            run_compartments(hic_file, '-v', 'ev.bed')

    def test_enrichment_requires_ab_output(self, hic_file, tmp_path):
        with pytest.raises(SystemExit):
            run_compartments(hic_file, '-m', tmp_path / 'm.txt')

    def test_enrichment_matrix_and_plot(self, hic_file, tmp_path):
        ab_file, m_file, png = tmp_path / 'ab', tmp_path / 'm.txt', tmp_path / 'e.png'
        run_compartments(hic_file, ab_file, '-m', m_file, '-e', png)
        m = np.loadtxt(str(m_file))
        assert m.shape == (5, 5)
        assert os.path.getsize(str(png)) > 0
        h = fanc.load(hic_file)
        ab = fanc.load(str(ab_file))
        ref_m, _ = ref_profile(h, ab.eigenvector())
        ab.close()
        h.close()
        np.testing.assert_allclose(m, ref_m, atol=1e-6)

    def test_enrichment_options(self, hic_file, genome_file, tmp_path):
        m_file = tmp_path / 'm.txt'
        run_compartments(hic_file, tmp_path / 'ab', '-m', m_file, '-p', '25', '50', '75', '100',
                         '-x', 'chr2', '-G', '-g', genome_file)
        assert np.loadtxt(str(m_file)).shape == (4, 4)

    def test_existing_eigenvector_file_used_for_profile(self, hic_file, tmp_path):
        ab_file, ev_file = tmp_path / 'ab', tmp_path / 'ev.bed'
        run_compartments(hic_file, ab_file, '-v', ev_file)
        run_compartments(hic_file, ab_file, '-v', ev_file, '-m', tmp_path / 'm.txt')
        assert np.loadtxt(str(tmp_path / 'm.txt')).shape == (5, 5)

    def test_existing_eigenvector_file_without_profile(self, hic_file, tmp_path):
        ab_file, ev_file = tmp_path / 'ab', tmp_path / 'ev.bed'
        run_compartments(hic_file, ab_file, '-v', ev_file)
        with pytest.raises(SystemExit):
            run_compartments(hic_file, ab_file, '-v', ev_file)

    def test_only_gc_with_eigenvector_file(self, hic_file, genome_file, tmp_path):
        # -G uses GC content even when -v provides an eigenvector
        m1, m2 = tmp_path / 'm1.txt', tmp_path / 'm2.txt'
        run_compartments(hic_file, tmp_path / 'ab', '-G', '-g', genome_file, '-m', m1)
        run_compartments(hic_file, tmp_path / 'ab', '-G', '-g', genome_file, '-m', m2,
                         '-v', tmp_path / 'ev.bed')
        np.testing.assert_allclose(np.loadtxt(str(m1)), np.loadtxt(str(m2)))

    def test_eigenvector_index_in_profile(self, hic_file, tmp_path):
        ab_file, m_file = tmp_path / 'ab', tmp_path / 'm.txt'
        run_compartments(hic_file, ab_file, '-i', '2', '-m', m_file)
        h = fanc.load(hic_file)
        ab = fanc.load(str(ab_file))
        ref_m, _ = ref_profile(h, ab.eigenvector(eigenvector=1))
        ab.close()
        h.close()
        np.testing.assert_allclose(np.loadtxt(str(m_file)), ref_m, atol=1e-6)

    def test_existing_partial_eigenvector_file(self, hic_file, tmp_path):
        ab_file, ev_file = tmp_path / 'ab', tmp_path / 'ev.bed'
        run_compartments(hic_file, ab_file, '-v', ev_file, '-r', 'chr2')
        run_compartments(hic_file, ab_file, '-v', ev_file, '-m', tmp_path / 'm.txt')
        assert np.loadtxt(str(tmp_path / 'm.txt')).shape == (5, 5)

    def test_whole_genome(self, hic_file, tmp_path):
        ab_file = tmp_path / 'ab'
        run_compartments(hic_file, ab_file, '-w', '-v', tmp_path / 'ev.bed')
        ab = fanc.load(str(ab_file))
        assert not ab.meta.per_chromosome
        assert sum(1 for _ in ab.edges(('chr1', 'chr1'), lazy=True)) > 0
        # no inter-chromosomal contacts: rows of different chromosomes share
        # no pixel with contacts, so they have no correlation
        assert sum(1 for _ in ab.edges(('chr1', 'chr2'), lazy=True)) == 0
        ab.close()

    def test_compartment_strength(self, hic_file, tmp_path):
        ab_file, s_file = tmp_path / 'ab', tmp_path / 's.txt'
        run_compartments(hic_file, ab_file, '--compartment-strength', s_file)
        values = dict(line.split('\t') for line in s_file.read_text().splitlines())
        aa, bb, ab_value = float(values['AA']), float(values['BB']), float(values['AB'])
        assert np.isclose(float(values['AB-strength']), np.log(aa * bb / ab_value ** 2))
        assert aa > 1 and bb > 1 and ab_value < 1
        # AA: top 20%, BB: bottom 20% (including the lowest bin; regression
        # COMP-7), AB: between the two
        h = fanc.load(hic_file)
        ab = fanc.load(str(ab_file))
        ref_m, _ = ref_profile(h, ab.eigenvector(), percentiles=(20, 40, 60, 80, 100))
        ab.close()
        h.close()
        assert np.isclose(np.log2(aa), ref_m[0, 0], atol=1e-6)
        assert np.isclose(np.log2(bb), ref_m[4, 4], atol=1e-6)
        assert np.isclose(np.log2(ab_value), ref_m[0, 4], atol=1e-6)

    # Regression COMP-7: --compartment-strength with -s read the wrong profile cells
    def test_compartment_strength_symmetric(self, hic_file, tmp_path):
        s1, s2 = tmp_path / 's1.txt', tmp_path / 's2.txt'
        run_compartments(hic_file, tmp_path / 'ab', '--compartment-strength', s1)
        run_compartments(hic_file, tmp_path / 'ab', '--compartment-strength', s2, '-s', '0')
        v1 = dict(line.split('\t') for line in s1.read_text().splitlines())
        v2 = dict(line.split('\t') for line in s2.read_text().splitlines())
        # strength does not depend on -s (regression COMP-7)
        assert np.isclose(float(v1['AB-strength']), float(v2['AB-strength']))

    # Regression COMP-8: AB matrix input with --compartment-strength: Hi-C matrix was None
    def test_compartment_strength_ab_input(self, hic_file, tmp_path):
        ab_file = tmp_path / 'ab'
        run_compartments(hic_file, ab_file)
        try:
            run_compartments(ab_file, '--compartment-strength', tmp_path / 's.txt')
        except SystemExit:
            pass  # a usage error is acceptable

    # Regression COMP-8: AB matrix input with -m: Hi-C matrix was None
    def test_enrichment_ab_input(self, hic_file, tmp_path):
        ab_file = tmp_path / 'ab'
        run_compartments(hic_file, ab_file)
        try:
            run_compartments(ab_file, tmp_path / 'other', '-m', tmp_path / 'm.txt')
        except SystemExit:
            pass  # a usage error is acceptable

    # Regression COMP-5: -d with -r crashed (domains sub_region)
    def test_domains_region(self, hic_file, tmp_path):
        domains_file = tmp_path / 'd.bed'
        run_compartments(hic_file, tmp_path / 'ab', '-d', domains_file, '-r', 'chr2')
        domains = read_bed(domains_file)
        assert domains and all(d[0] == 'chr2' for d in domains)

    # Regression COMP-9: -v with -r passed the sub-region EV to the enrichment profile
    def test_eigenvector_region_with_profile(self, hic_file, tmp_path):
        m_file = tmp_path / 'm.txt'
        run_compartments(hic_file, tmp_path / 'ab', '-v', tmp_path / 'ev.bed', '-r', 'chr1',
                         '-m', m_file)
        assert np.loadtxt(str(m_file)).shape == (5, 5)

    # Regression COMP-3: -x chromosomes got EV values and A/B labels
    def test_exclude_eigenvector(self, hic_file, tmp_path):
        ev_file = tmp_path / 'ev.bed'
        run_compartments(hic_file, tmp_path / 'ab', '-v', ev_file, '-x', 'chr2')
        ev = read_bed(ev_file)
        assert all(np.isnan(r[4]) for r in ev if r[0] == 'chr2')
        assert all(r[3] == '.' for r in ev if r[0] == 'chr2')
