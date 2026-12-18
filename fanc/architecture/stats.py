import numpy as np


_CHUNK_SIZE = 1000000


def _bin_chromosome_ids(matrix):
    """Chromosome index of every bin."""
    chromosome_ids = np.zeros(len(matrix.regions), dtype=int)
    for i, (start, end) in enumerate(matrix.chromosome_bins.values()):
        chromosome_ids[start:end] = i
    return chromosome_ids


def _cis_trans_sums_tables(matrix, chromosome_ids):
    """
    Raw cis and trans sums read column-wise from the edge tables of a
    :class:`~fanc.matrix.RegionPairsTable`, or None if that is not possible.
    """
    weight_field = getattr(matrix, '_default_score_field', None) or 'weight'
    cis = trans = 0.
    for _, edge_table in matrix._iter_edge_tables():
        mask_field = getattr(edge_table, '_mask_field', '_mask')
        names = edge_table.colnames
        if weight_field not in names or mask_field not in names:
            return None
        for start in range(0, edge_table.nrows, _CHUNK_SIZE):
            stop = min(edge_table.nrows, start + _CHUNK_SIZE)
            rows = edge_table.read(start, stop)
            # masked (filtered) edges have a non-zero mask
            visible = rows[mask_field] == 0
            source = rows['source'][visible]
            sink = rows['sink'][visible]
            weight = rows[weight_field][visible]
            same = chromosome_ids[source] == chromosome_ids[sink]
            cis += float(np.sum(weight[same]))
            trans += float(np.sum(weight[~same]))
    return cis, trans


def _cis_trans_sums(matrix):
    """Raw (unnormalised) cis and trans contact sums of a matrix."""
    chromosome_ids = _bin_chromosome_ids(matrix)

    from ..matrix import RegionPairsTable
    if isinstance(matrix, RegionPairsTable):
        sums = _cis_trans_sums_tables(matrix, chromosome_ids)
        if sums is not None:
            return sums

    cis = trans = 0.
    for edge in matrix.edges(lazy=True, norm=False):
        if chromosome_ids[edge.source] == chromosome_ids[edge.sink]:
            cis += edge.weight
        else:
            trans += edge.weight
    return float(cis), float(trans)


def cis_trans_ratio(hic, normalise=False):
    """
    Calculate the cis/trans ratio for a Hic object.

    The ratio is calculated from raw (unnormalised) contacts: the sum of
    intra-chromosomal (cis) contacts divided by the sum of all contacts.

    With ``normalise=True``, trans contacts are weighted by the factor
    f = (possible cis pairs) / (possible trans pairs) of mappable regions,
    i.e. the ratio compares the average number of contacts per possible
    cis and trans region pair. A matrix with uniform contacts then has a
    ratio of 0.5. For a genome with a single chromosome (no possible trans
    pairs), f is NaN and the ratio is 1.0.

    :param hic: :class:`~fanc.Hic` object (or any
                :class:`~fanc.matrix.RegionMatrixContainer`)
    :param normalise: If True, will normalise ratio to the possible number of cis/trans contacts
                      in this genome. Makes ratio comparable across different genomes
    :return: tuple (ratio, cis, trans, factor). The ratio is NaN for a
             matrix without contacts.
    """
    cis, trans = _cis_trans_sums(hic)

    if not normalise:
        f = 1.0
    else:
        intra_by_distance, _, inter_total = hic.possible_contacts()
        intra_total = float(np.sum(intra_by_distance))
        f = intra_total / float(inter_total) if inter_total > 0 else float('nan')

    if cis + trans == 0:
        return float('nan'), cis, trans, f
    if trans == 0:
        # all contacts are cis, whatever the factor
        return 1.0, cis, trans, f
    return cis / (cis + trans * f), cis, trans, f
