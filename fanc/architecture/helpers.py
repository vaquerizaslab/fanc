import numpy as np
from collections import defaultdict
import intervaltree
from genomic_regions import GenomicRegion
from future.utils import string_types

from ..matrix import _select_regions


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
    """
    Masked matrix of scores with one row per genomic region and one column
    per parameter (e.g. insulation window sizes), as returned by
    :func:`~fanc.architecture.domains.RegionScoreParameterTable.score_matrix`.

    Rows can be selected (and set) by region, e.g. ``m['chr1:1-5mb']`` or
    ``m['chr1', 0]``, in addition to the usual numpy indexing. Row regions
    and column names carry over to slices, copies and the results of
    element-wise operations.

    .. attribute:: row_regions

        A list of regions matching the first matrix dimension

    .. attribute:: columns

        A list of column names (parameters) matching the second dimension
    """
    def __new__(cls, input_matrix, row_regions=None, columns=None,
                mask=None, dtype=None, **kwargs):
        # keep the mask of a masked input (and combine it with mask)
        obj = np.ma.MaskedArray.__new__(cls, input_matrix, dtype=dtype,
                                        mask=np.ma.nomask if mask is None else mask,
                                        keep_mask=True, **kwargs)
        obj.set_row_regions(row_regions)
        obj.set_columns(columns)
        return obj

    def __reduce__(self):
        return (_rebuild_region_score_matrix,
                (np.asarray(self.data), np.ma.getmaskarray(self).copy(),
                 self.row_regions, self.columns))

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
        self.row_regions = None if regions is None else list(regions)
        self._row_trees = None  # built on first use

    def set_columns(self, columns):
        self.columns = None if columns is None else list(columns)

    @property
    def _row_region_trees(self):
        """Interval trees of the row regions, built on demand."""
        if self.row_regions is None:
            return None
        if getattr(self, '_row_trees', None) is None:
            self._row_trees = self._interval_tree_regions(self.row_regions)
        return self._row_trees

    def _metadata_from(self, obj):
        """
        Row regions and columns of obj, if it has the shape of this matrix
        (indexing keeps them consistent with the shape, so arrays of the same
        shape, such as copies and results of element-wise operations, share them).
        """
        if self.ndim == 0 or self.shape != getattr(obj, 'shape', None):
            return None, None
        return getattr(obj, 'row_regions', None), getattr(obj, 'columns', None)

    def _set_metadata_from(self, obj):
        row_regions, columns = self._metadata_from(obj)
        self.row_regions = row_regions
        self.columns = columns
        # share the trees of identical regions
        self._row_trees = getattr(obj, '_row_trees', None) if row_regions is not None else None

    def __array_finalize__(self, obj):
        np.ma.MaskedArray.__array_finalize__(self, obj)
        # regions and columns only carry over to arrays of the same shape
        # (copies, views, element-wise operations); indexing sets them itself
        if getattr(self, 'row_regions', None) is None and getattr(self, 'columns', None) is None:
            self._set_metadata_from(obj)

    def _update_from(self, obj):
        np.ma.MaskedArray._update_from(self, obj)
        if getattr(self, 'row_regions', None) is None and getattr(self, 'columns', None) is None:
            self._set_metadata_from(obj)

    def transpose(self, *axes):
        out = np.ma.MaskedArray.transpose(self, *axes)
        if isinstance(out, RegionScoreMatrix) and self.ndim == 2:
            # rows are no longer regions
            out.set_row_regions(None)
            out.set_columns(None)
        return out

    @property
    def T(self):
        return self.transpose()

    def _convert_index(self, index):
        """
        Convert region keys in index to row slices.

        :return: row key, column key (None if the index does not
                 select rows and columns), converted index
        """
        if not isinstance(index, tuple):
            row_key = self._convert_key(index)
            return row_key, slice(None), row_key
        if len(index) == 1:
            row_key = self._convert_key(index[0])
            return row_key, slice(None), (row_key,)
        if len(index) == 2:
            row_key = self._convert_key(index[0])
            if row_key is Ellipsis:
                row_key = slice(None)
            return row_key, index[1], (row_key, index[1])
        return None, None, index

    def _vector_axis(self):
        """
        For a 1D matrix (a single row or column): 0 if its entries correspond
        to the row regions, 1 if to the columns, None if unknown.
        """
        rows, columns = self.row_regions, self.columns
        if columns is not None and len(columns) == self.shape[0] and (rows is None or len(rows) == 1):
            return 1
        if rows is not None and len(rows) == self.shape[0]:
            return 0
        return None

    def _convert_vector_key(self, index):
        key = index[0] if isinstance(index, tuple) and len(index) == 1 else index
        if self._vector_axis() == 0:
            return self._convert_key(key)
        if isinstance(key, string_types + (GenomicRegion,)):
            raise ValueError("Cannot select region {}: the entries of this "
                             "vector are not regions".format(key))
        return key

    def _getitem_vector(self, index):
        axis = self._vector_axis()
        key = self._convert_vector_key(index)
        out = np.ma.MaskedArray.__getitem__(self, key)
        if not isinstance(out, RegionScoreMatrix):
            return out

        rows, columns = self.row_regions, self.columns
        if axis is None or isinstance(key, tuple) or out.ndim != 1:
            rows, columns = None, None
        elif axis == 0:
            rows = _fit(_select_regions(rows, key), out.shape[0])
        else:
            columns = _fit(_select_regions(columns, key), out.shape[0])
        out.set_row_regions(rows)
        out.set_columns(columns)
        return out

    def __getitem__(self, index):
        if self.ndim == 1:
            return self._getitem_vector(index)

        row_key, col_key, index = self._convert_index(index)
        out = np.ma.MaskedArray.__getitem__(self, index)
        if not isinstance(out, RegionScoreMatrix):
            return out

        row_regions = _select_regions(self.row_regions, row_key) if row_key is not None else None
        columns = _select_regions(self.columns, col_key) if col_key is not None else None
        if row_regions is not None and not isinstance(row_regions, list):
            row_regions = [row_regions]  # integer row key
        if columns is not None and not isinstance(columns, list):
            columns = [columns]  # integer column key

        # only keep regions and columns that match the result
        if out.ndim == 2:
            row_regions = _fit(row_regions, out.shape[0])
            columns = _fit(columns, out.shape[1])
        elif out.ndim == 1 and _is_integer(row_key):
            # a single row: row regions [region], columns along the result
            row_regions = _fit(row_regions, 1)
            columns = _fit(columns, out.shape[0])
        elif out.ndim == 1 and _is_integer(col_key):
            # a single column: row regions along the result, columns [column]
            row_regions = _fit(row_regions, out.shape[0])
            columns = _fit(columns, 1)
        else:
            row_regions, columns = None, None

        out.set_row_regions(row_regions)
        out.set_columns(columns)
        return out

    def __setitem__(self, index, value):
        if self.ndim == 1:
            index = self._convert_vector_key(index)
        else:
            _, _, index = self._convert_index(index)
        np.ma.MaskedArray.__setitem__(self, index, value)

    def _convert_key(self, key):
        if isinstance(key, string_types):
            key = GenomicRegion.from_string(key)

        if isinstance(key, GenomicRegion):
            region_trees = self._row_region_trees
            if region_trees is None:
                raise ValueError("Cannot select region {}: this matrix has "
                                 "no row regions".format(key))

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


def _fit(sequence, length):
    """sequence if it has the given length, otherwise None."""
    return sequence if sequence is not None and len(sequence) == length else None


def _is_integer(key):
    return isinstance(key, (int, np.integer)) and not isinstance(key, (bool, np.bool_))


def _rebuild_region_score_matrix(data, mask, row_regions, columns):
    """Unpickle a :class:`~RegionScoreMatrix`."""
    return RegionScoreMatrix(data, row_regions=row_regions, columns=columns, mask=mask)
