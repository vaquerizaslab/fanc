import numpy as np
from collections import defaultdict
import intervaltree
from genomic_regions import GenomicRegion
from future.utils import string_types


def vector_enrichment_profile(matrix, vector, mappable=None, per_chromosome=True,
                              percentiles=(20.0, 40.0, 60.0, 80.0, 100.0),
                              symmetric_at=None, exclude_chromosomes=(),
                              intra_chromosomal=True, inter_chromosomal=False,
                              collapse_identical_breakpoints=False):
    """
    Enrichment profile (saddle) of O/E contacts between regions binned by a vector.

    Regions are put into categories by the percentiles of the vector
    values. Each profile entry is the log2 of the mean O/E of all pixels
    of the full (symmetric) matrix between regions of two categories.
    Rows and columns go from the highest to the lowest category.

    Only mappable regions with finite vector values on chromosomes that
    are not excluded are used, both for the percentiles and for the profile.
    Regions with values above the highest cutoff (if the percentiles do not
    end at 100) are not part of any category.

    :param matrix: A :class:`~fanc.matrix.RegionMatrixContainer`
    :param vector: One value per region of the matrix
    :param mappable: Boolean mappability vector. Default: ``matrix.mappable()``
    :param per_chromosome: Fetch the O/E matrix per chromosome (pair) instead of
                           as a whole. Both give the same result; the whole
                           matrix needs more memory.
    :param percentiles: Percentiles of the vector values used as category cutoffs
    :param symmetric_at: Split the values at this value and calculate the
                         percentiles on each side separately
    :param exclude_chromosomes: Chromosomes to leave out
    :param intra_chromosomal: Include intra-chromosomal contacts (bool), or
                              the minimum distance in base pairs of included
                              intra-chromosomal contacts (int)
    :param inter_chromosomal: Include inter-chromosomal contacts
    :param collapse_identical_breakpoints: Merge identical cutoffs into one
    :return: profile matrix (log2 mean O/E), cutoffs from high to low
    """
    vector = np.array(vector, dtype=float)
    if mappable is None:
        mappable = matrix.mappable()
    mappable = np.array(mappable, dtype=bool)
    exclude_chromosomes = set(exclude_chromosomes)

    chromosomes = [c for c in matrix.chromosomes() if c not in exclude_chromosomes]
    chromosome_bins = matrix.chromosome_bins
    chromosome_ids = np.full(len(vector), -1, dtype=int)
    for i, chromosome in enumerate(matrix.chromosomes()):
        start, end = chromosome_bins[chromosome]
        chromosome_ids[start:end] = i

    used = np.zeros(len(vector), dtype=bool)
    for chromosome in chromosomes:
        start, end = chromosome_bins[chromosome]
        used[start:end] = True
    used &= mappable & np.isfinite(vector)
    values = vector[used]
    if len(values) == 0:
        raise ValueError("No mappable region with a finite value to "
                         "calculate an enrichment profile on.")

    if symmetric_at is not None:
        lv = values[values <= symmetric_at]
        gv = values[values > symmetric_at]
        if len(lv) == 0 or len(gv) == 0:
            raise ValueError("symmetric_at={} does not split the values into two "
                             "non-empty groups.".format(symmetric_at))
        bin_cutoffs = np.concatenate((np.percentile(lv, percentiles),
                                      np.percentile(gv, percentiles)))
    else:
        bin_cutoffs = np.percentile(values, percentiles)

    if collapse_identical_breakpoints:
        new_bin_cutoffs = [bin_cutoffs[0]]
        for i in range(1, len(bin_cutoffs)):
            if not np.isclose(bin_cutoffs[i], bin_cutoffs[i - 1]):
                new_bin_cutoffs.append(bin_cutoffs[i])
        bin_cutoffs = np.array(new_bin_cutoffs)

    if isinstance(intra_chromosomal, (bool, np.bool_)):
        include_intra = bool(intra_chromosomal)
        min_distance = 0
    else:
        include_intra = True
        min_distance = intra_chromosomal

    s = len(bin_cutoffs)
    categories = np.full(len(vector), -1, dtype=int)
    bins = np.searchsorted(bin_cutoffs, vector[used], side='left')
    categories[used] = np.where(bins < s, s - 1 - bins, -1)

    total = np.zeros(s * s)
    count = np.zeros(s * s)
    bin_size = matrix.bin_size

    def _add(oem, mirror):
        """Add the pixels of an O/E matrix block (and its mirror image)."""
        row_ix = np.array([r.ix for r in oem.row_regions], dtype=int)
        col_ix = np.array([r.ix for r in oem.col_regions], dtype=int)
        row_used = categories[row_ix] >= 0
        col_used = categories[col_ix] >= 0
        if not row_used.any() or not col_used.any():
            return
        data = np.array(oem.data, dtype=float)[np.ix_(row_used, col_used)]
        row_ix = row_ix[row_used]
        col_ix = col_ix[col_used]

        same = chromosome_ids[row_ix][:, None] == chromosome_ids[col_ix][None, :]
        if include_intra:
            distance = np.abs(row_ix[:, None] - col_ix[None, :]) * bin_size
            keep = np.where(same, distance >= min_distance, inter_chromosomal)
        else:
            keep = ~same & inter_chromosomal

        row_categories = np.broadcast_to(categories[row_ix][:, None], data.shape)[keep]
        col_categories = np.broadcast_to(categories[col_ix][None, :], data.shape)[keep]
        pixel_values = data[keep]

        for a, b in ((row_categories, col_categories), (col_categories, row_categories)):
            flat = a * s + b
            total[:] += np.bincount(flat, weights=pixel_values, minlength=s * s)
            count[:] += np.bincount(flat, minlength=s * s)
            if not mirror:
                break

    if per_chromosome:
        for chr1_ix in range(len(chromosomes)):
            chromosome1 = chromosomes[chr1_ix]
            for chr2_ix in range(chr1_ix, len(chromosomes)):
                chromosome2 = chromosomes[chr2_ix]
                is_intra_chromosomal = chromosome1 == chromosome2
                if is_intra_chromosomal and not include_intra:
                    continue
                if not is_intra_chromosomal and not inter_chromosomal:
                    continue

                oem = matrix.matrix((chromosome1, chromosome2),
                                    oe=True, oe_per_chromosome=True)
                # an intra-chromosomal block is the full symmetric matrix,
                # an inter-chromosomal block also stands for its mirror image
                _add(oem, mirror=not is_intra_chromosomal)
    else:
        oem = matrix.matrix(oe=True, oe_per_chromosome=True)
        _add(oem, mirror=False)

    with np.errstate(divide='ignore', invalid='ignore'):
        m = (total / count).reshape((s, s))

    rev_cutoffs = bin_cutoffs[::-1]
    for i in range(len(rev_cutoffs) - 1, 0, -1):
        if np.isclose(rev_cutoffs[i - 1], rev_cutoffs[i]):
            m[:, i - 1] = m[:, i]
            m[i - 1, :] = m[i, :]

    with np.errstate(divide='ignore', invalid='ignore'):
        return np.log2(m), rev_cutoffs


class RegionScoreMatrix(np.ma.MaskedArray):
    def __new__(cls, input_matrix, row_regions=None, columns=None,
                mask=None, *args, **kwargs):
        obj = np.asarray(input_matrix).view(cls, *args, **kwargs)
        obj._row_region_trees = None
        obj.row_regions = None
        obj.columns = columns
        obj.set_row_regions(row_regions)
        obj.mask = mask
        return obj

    def _interval_tree_regions(self, regions):
        intervals = defaultdict(list)
        for i, region in enumerate(regions):
            interval = intervaltree.Interval(region.start - 1, region.end,
                                             data=i)
            intervals[region.chromosome].append(interval)

        interval_trees = {chromosome: intervaltree.IntervalTree(intervals)
                          for chromosome, intervals in intervals.items()}
        return interval_trees

    def set_row_regions(self, regions):
        self.row_regions = regions
        if regions is not None:
            self._row_region_trees = self._interval_tree_regions(regions)
        else:
            self._row_region_trees = None

    def __array_finalize__(self, obj):
        if isinstance(self, np.ma.core.MaskedArray):
            np.ma.MaskedArray.__array_finalize__(self, obj)

        if obj is None:
            return

        self.set_row_regions(getattr(obj, 'row_regions', None))
        self.columns = getattr(obj, 'columns', None)

    def __setitem__(self, key, item):
        self._setitem = True
        try:
            if isinstance(self, np.ma.core.MaskedArray):
                np.ma.MaskedArray.__setitem__(self, key, item)
            else:
                np.ndarray.__setitem__(self, key, item)
        finally:
            self._setitem = False

    def __getitem__(self, index):
        self._getitem = True

        try:
            all_cols = slice(0, len(self.columns), 1)
        except (AttributeError, TypeError):
            try:
                all_cols = slice(0, self.shape[1], 1)
            except IndexError:
                all_cols = None

        # convert string types into region indexes
        if isinstance(index, tuple):
            if len(index) == 2:
                row_key = self._convert_key(
                    index[0],
                    self._row_region_trees if hasattr(self, '_row_region_trees') else None
                )
                col_key = index[1]
                index = (row_key, col_key)
            elif len(index) == 1:
                row_key = self._convert_key(index[0],
                                            self._row_region_trees
                                            if hasattr(self, '_row_region_trees') else None)

                col_key = all_cols
                index = (row_key, )
            else:
                col_key = all_cols
                row_key = index
                index = row_key
        else:
            row_key = self._convert_key(index,
                                        self._row_region_trees
                                        if hasattr(self, '_row_region_trees') else None)

            col_key = all_cols
            index = row_key

        try:
            if isinstance(self, np.ma.core.MaskedArray):
                out = np.ma.MaskedArray.__getitem__(self, index)
            else:
                out = np.ndarray.__getitem__(self, index)
        finally:
            self._getitem = False

        if not isinstance(out, np.ndarray):
            return out

        # get regions
        try:
            row_regions = self.row_regions[row_key]
        except TypeError:
            row_regions = None

        try:
            columns = self.columns[col_key]
        except TypeError:
            columns = None

        if isinstance(row_regions, GenomicRegion):
            out.row_regions = [row_regions]
        else:
            out.row_regions = row_regions

        if not isinstance(columns, list):
            out.columns = [columns]
        else:
            out.columns = columns

        return out

    def __getslice__(self, start, stop):
        return self.__getitem__(slice(start, stop))

    def _convert_key(self, key, region_trees):
        if isinstance(key, string_types):
            key = GenomicRegion.from_string(key)

        if isinstance(key, GenomicRegion):
            start = None
            stop = None
            try:
                key_start = 0 if key.start is None else max(0, key.start - 1)
                key_end = key.end
                for interval in region_trees[key.chromosome][key_start:key_end]:
                    i = interval.data
                    start = min(i, start) if start is not None else i
                    stop = max(i + 1, stop) if stop is not None else i + 1
            except KeyError:
                raise ValueError("Requested chromosome {} was not "
                                 "found in this matrix.".format(key.chromosome))

            if start is None or stop is None:
                raise ValueError("Requested region {} was not found in this matrix.".format(key))

            return slice(start, stop, 1)
        return key