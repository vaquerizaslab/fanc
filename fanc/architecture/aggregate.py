from genomic_regions import GenomicRegion, Bedpe
from collections import defaultdict
import numpy as np
from ..tools.general import RareUpdateProgressBar, str_to_int
from ..general import FileGroup
from skimage.transform import resize
import warnings
import tables

import logging

logger = logging.getLogger(__name__)


class AggregateMatrix(FileGroup):
    """
    Construct and store aggregate matrices from matrix-based objects.

    Methods in this class can be used to generate various kinds of aggregate
    matrices, constructed from averaging the signal from different regions
    of a Hi-C (or similar) matrix. Particularly useful is the creation of
    aggregate matrices from observed/expected data.

    Class methods control how exactly an aggregate matrix is constructed:

    - :func:`AggregateMatrix.from_center` will aggregate Hi-C matrix regions along the diagonal
      in a fixed window around the region center. This is useful, for example,
      to observe the signal around TAD boundaries or other local features,
      such as the start of genes, enhancer locations, ...

    - :func:`AggregateMatrix.from_regions` will extract sub-matrices using
      regions of variable size - such as TADs - and interpolate them to the
      same number of pixels before aggregating them.

    - :func:`AggregateMatrix.from_center_pairs` will extract arbitrary Hi-C
      submatrices from a list of region pairs (representing row and column
      of the matrix). Each submatrix is centered on each region,
      and a fixed number of pixels around the center is extracted. This is
      used, for example, to plot aggregate matrices around loops, using the
      loop anchors as input.

    """

    _classid = 'AGGREGATEMATRIX'

    def __init__(self, file_name=None, mode='r', tmpdir=None, x=None, y=None):
        FileGroup.__init__(self, 'aggregate', file_name=file_name, mode=mode, tmpdir=tmpdir)

        self.x = x
        self.y = y

    def matrix(self, m=None):
        """
        Retrieve or set the aggregate matrix in this object.

        :param m: Numpy matrix
        :return: aggregate matrix
        """
        if m is not None:
            try:
                self.file.remove_node(self._group, 'aggregate_matrix')
            except tables.NoSuchNodeError:
                pass
            am = self.file.create_carray(self._group, 'aggregate_matrix', tables.Float32Atom(), m.shape)
            am[:] = m

        return self._group.aggregate_matrix[:]

    def region_pairs(self, pairs=None):
        """
        Retrieve or set the regions used to generate the aggregate matrix.

        :param pairs: Iterable of region tuples of the form
                      [(region1, region2), (region3, region4), ...].
                      If None, simply return the region pairs in this object.
        :return: List of region pairs [(region1, region2), (region3, region4), ...].
        """
        if pairs is not None:
            try:
                self.file.remove_node(self._group, 'region_pairs')
            except tables.NoSuchNodeError:
                pass

            pairs_table = self.file.create_table(self._group, 'region_pairs',
                                                 description={
                                                     'chromosome1': tables.StringCol(50, pos=0),
                                                     'start1': tables.Int32Col(pos=1),
                                                     'end1': tables.Int32Col(pos=2),
                                                     'strand1': tables.Int32Col(pos=3),
                                                     'chromosome2': tables.StringCol(50, pos=4),
                                                     'start2': tables.Int32Col(pos=5),
                                                     'end2': tables.Int32Col(pos=6),
                                                     'strand2': tables.Int32Col(pos=7)
                                                 })

            row = pairs_table.row
            for r1, r2 in pairs:
                for suffix, r in (('1', r1), ('2', r2)):
                    # invalid regions (None) are stored with an empty chromosome name
                    if r is None:
                        row['chromosome' + suffix] = ''
                        row['start' + suffix] = 0
                        row['end' + suffix] = 0
                        row['strand' + suffix] = 0
                    else:
                        row['chromosome' + suffix] = r.chromosome
                        row['start' + suffix] = r.start
                        row['end' + suffix] = r.end
                        row['strand' + suffix] = r.strand if r.strand is not None else 0
                row.append()

            pairs_table.flush()

        pairs = []
        pairs_table = self.file.get_node(self._group, 'region_pairs')
        for row in pairs_table.iterrows():
            pair = []
            for suffix in ('1', '2'):
                chromosome = row['chromosome' + suffix]
                if chromosome == b'':
                    pair.append(None)
                else:
                    pair.append(GenomicRegion(chromosome=chromosome, start=row['start' + suffix],
                                              end=row['end' + suffix], strand=row['strand' + suffix]))
            pairs.append(tuple(pair))
        return pairs

    def components(self, components=None):
        """
        Retrieve or store each individual submatrix composing the aggregate matrix.

        :param components: List of (masked) numpy arrays
        :return: List of (masked) numpy arrays
        """
        if components is not None:
            try:
                self.file.remove_node(self._group, 'components', recursive=True)
            except tables.NoSuchNodeError:
                pass

            component_group = self.file.create_group(self._group, 'components')
            # invalid components are marked with a node attribute. Files without
            # this group attribute store them as a single NaN
            component_group._v_attrs.invalid_marker = True

            for i, m in enumerate(components):
                invalid = m is None
                if invalid:
                    m = np.array([np.nan])
                cm = self.file.create_carray(component_group, 'component_{}'.format(i),
                                             tables.Float32Atom(), m.shape)
                cm[:] = m
                cm._v_attrs.invalid = invalid

                if hasattr(m, 'mask'):
                    mm = self.file.create_carray(component_group, 'mask_{}'.format(i),
                                                 tables.BoolAtom(), m.shape)
                    mm[:] = m.mask
            self.file.flush()

        max_ix = -1
        masks = dict()
        components = dict()
        component_group = self.file.get_node(self._group, 'components')
        has_marker = 'invalid_marker' in component_group._v_attrs
        for node in self.file.iter_nodes(component_group):
            if node.name.startswith('mask_'):
                ix = int(node.name[5:])
                masks[ix] = node[:]
                max_ix = max(ix, max_ix)
            elif node.name.startswith('component_'):
                ix = int(node.name[10:])
                m = node[:]
                if has_marker:
                    invalid = bool(node._v_attrs.invalid)
                else:
                    invalid = m.shape == (1,) and np.isnan(m[0])
                if invalid:
                    components[ix] = None
                else:
                    components[ix] = m
                max_ix = max(ix, max_ix)

        sorted_components = []
        for ix in range(max_ix + 1):
            component = components[ix]
            if component is not None:
                if ix in masks:
                    mask = masks[ix]
                else:
                    mask = None

                sorted_components.append(np.ma.masked_array(component, mask=mask))
            else:
                sorted_components.append(None)
        return sorted_components

    @classmethod
    def from_center(cls, matrix, regions, window=200000,
                    rescale=False, scaling_exponent=-0.25,
                    keep_components=True,
                    file_name=None, tmpdir=None, region_viewpoint='center',
                    **kwargs):
        """
        Construct an aggregate matrix from square regions along
        the diagonal with a fixed window size.

        By default, the submatrix that is extracted from :code:`matrix` is
        centred on the bin containing the region centre and extends by
        :code:`int(window / 2 / bin_size)` bins on either side, so it is
        always an odd number of bins wide (:code:`window / bin_size + 1`
        if :code:`window` is a multiple of twice the bin size). You can change where the window will be centered using
        :code:`region_viewpoint`, which can be any of "center", "start", "end",
        "five_prime", or "three_prime". The latter two may be particularly useful
        for genomic features such as genes.

        Example for TAD boundaries:

        .. code::

            import fanc
            hic = fanc.load("/path/to/matrix.hic")
            tad_boundaries = fanc.load("/path/to/tad_boundaries.bed")

            # run aggregate analysis
            am = fanc.AggregateMatrix.from_center(hic, tad_boundaries.regions,
                                                  window=500000)
            # extract matrix when done
            m = am.matrix()

        :param matrix: An object of type :class:`RegionMatrixContainer`, such as a
                       Hic matrix
        :param regions: A list of :class:`GenomicRegion` objects
        :param window: A window size in base pairs
        :param rescale: If True, will use :code:`scaling_exponent` to artificially rescale
                        the aggregate matrix values using a power law
        :param scaling_exponent: The power law exponent used if :code:`rescale` is True
        :param keep_components: If True (default) will store each submatrix used
                                to generate the aggregate matrix in the
                                :class:`AggregateMatrix` object, which can be retrieved
                                using :func:`AggregateMatrix.components`
        :param file_name: If provided, stores the aggregate matrix object at this location.
        :param tmpdir: If True will work in temporary directory until the object is closed
        :param region_viewpoint: point on which window is centred. any of "center", "start", "end",
                                 "five_prime", or "three_prime"
        :param kwargs: Keyword arguments passed to :func:`extract_submatrices`
        :return: aggregate matrix
        :raises ValueError: if no region yields a valid submatrix
        """
        kwargs.setdefault('oe', True)
        kwargs.setdefault('keep_invalid', False)
        kwargs.setdefault('log', True)

        # the window is centred on the bin containing the viewpoint and
        # extends by the same number of whole bins on either side
        bin_size = matrix.bin_size
        half_bins = int(str_to_int(window) / 2 / bin_size)
        region_pairs = []
        bin_locator = _BinLocator(matrix)
        for region in regions:
            r = _viewpoint_window(bin_locator, region, region_viewpoint, half_bins, half_bins, bin_size)
            region_pairs.append((r, r))

        shape = (2 * half_bins + 1, 2 * half_bins + 1)
        am, component_regions, component_matrices = _aggregate(
            extract_submatrices(matrix, region_pairs, **kwargs), shape,
            keep_components=keep_components)

        if rescale:
            am = _rescale_oe_matrix(am, bin_size, scaling_exponent=scaling_exponent)

        aggregate_object = cls(file_name=file_name, mode='w', tmpdir=tmpdir)
        aggregate_object.matrix(am)
        aggregate_object.region_pairs(component_regions)
        aggregate_object.components(component_matrices)

        return aggregate_object

    @classmethod
    def from_regions(cls, hic, tad_regions, pixels=90,
                     rescale=False, scaling_exponent=-0.25,
                     interpolation=0,
                     boundary_mode='reflect', keep_mask=True,
                     absolute_extension=0, relative_extension=1.0,
                     keep_components=True, anti_aliasing=True,
                     file_name=None, tmpdir=None,
                     **kwargs):
        """
        Construct aggregate matrix from variable regions along the diagonal.

        For each region in :code:`tad_regions`, a submatrix is extracted and
        interpolated so that it is exactly :code:`pixels` x :code:`pixels` big.
        You can expand each region by a relative amount using :code:`relative_extension`.

        Example for aggregate TADs:

        .. code::

            import fanc
            hic = fanc.load("/path/to/matrix.hic")
            tads = fanc.load("/path/to/tads.bed")

            # run aggregate analysis
            am = fanc.AggregateMatrix.from_regions(hic, tads.regions,
                                                   relative_extension=3.)
            # extract matrix when done
            m = am.matrix()  # 90x90 matrix with aggregate TAD in the centre


        :param hic: An object of type :class:`RegionMatrixContainer`, such as a
                       Hic matrix
        :param tad_regions: A list of :class:`GenomicRegion` objects
        :param pixels: Number of pixels along each dimension of the aggregate matrix
        :param rescale: If True, will use :code:`scaling_exponent` to artificially rescale
                        the aggregate matrix values using a power law
        :param scaling_exponent: The power law exponent used if :code:`rescale` is True
        :param interpolation: Type of interpolation used on each submatrix in range 0-5.
                              0: Nearest-neighbor (default), 1: Bi-linear, 2: Bi-quadratic,
                              3: Bi-cubic, 4: Bi-quartic, 5: Bi-quintic
        :param boundary_mode: Points outside the boundaries of the input are filled
                              according to the given mode. Options are constant, edge,
                              symmetrix, reflect, and warp. Affects submatrix interpolation.
        :param keep_mask: If True (default) the mask of each submatrix is interpolated
                          as well, and output pixels that are mostly masked are not
                          used. If False, every output pixel with any unmasked
                          contribution is used. Masked values never enter the
                          interpolation.
        :param absolute_extension: Absolute number of base pairs by which to expand each
                                   region on either side
        :param relative_extension: Amount by which to expand each region on either side
                                   as a fraction of its length. Regions whose expanded
                                   window leaves the chromosome are invalid
        :param keep_components: If True (default) will store each submatrix used
                                to generate the aggregate matrix in the
                                :class:`AggregateMatrix` object, which can be retrieved
                                using :func:`AggregateMatrix.components`
        :param file_name: If provided, stores the aggregate matrix object at this location.
        :param tmpdir: If True will work in temporary directory until the object is closed
        :param kwargs: Keyword argumnts passed to :func:`extract_submatrices`

        :return: aggregate matrix
        :raises ValueError: if no region yields a valid submatrix
        """
        kwargs.setdefault('oe', True)
        kwargs.setdefault('keep_invalid', False)
        kwargs.setdefault('log', True)

        shape = (pixels, pixels)

        def resized():
            for pair, m in _tad_matrix_iterator(hic, tad_regions,
                                                absolute_extension=absolute_extension,
                                                relative_extension=relative_extension,
                                                **kwargs):
                if m is None:
                    yield pair, m, None
                else:
                    yield pair, m, _resize_component(m, shape, order=interpolation,
                                                     mode=boundary_mode,
                                                     anti_aliasing=anti_aliasing,
                                                     keep_mask=keep_mask)

        am, component_regions, component_matrices = _aggregate(
            resized(), shape, keep_components=keep_components)

        if rescale:
            am = _rescale_oe_matrix(am, hic.bin_size, scaling_exponent=scaling_exponent)

        aggregate_object = cls(file_name=file_name, mode='w', tmpdir=tmpdir)
        aggregate_object.matrix(am)
        aggregate_object.region_pairs(component_regions)
        aggregate_object.components(component_matrices)

        return aggregate_object

    @classmethod
    def from_center_pairs(cls, hic, pair_regions, window=None, pixels=16,
                          keep_components=True, file_name=None, tmpdir=None,
                          region_viewpoint='center',
                          **kwargs):
        """
        Construct an aggregate matrix from pairs of regions.

        :param hic: A compatible Hi-C matrix
        :param pair_regions: A list of region pairs
        :param window: A window size in base pairs
        :param pixels: The dimension (in pixels) of the output matrix
        :param keep_components: Keep all submatrices that make up the aggregate matrix
        :param file_name: Optional path to an output file
        :param tmpdir: Optional. If ``True``, will work in temporary
                       directory until file is closed
        :param region_viewpoint: Location in each region that is used as
                                 anchor for the extracted matrix. 'center' by default,
                                 also valid are 'start', 'end', 'five_prime', and
                                 'three_prime'
        :param kwargs: Keyword arguments passed on to
                       :func:`~fanc.architecture.aggregate.extract_submatrices`
        :return: :class:`~fanc.architecture.aggregate.AggregateMatrix`
        """
        kwargs.setdefault('oe', True)
        kwargs.setdefault('keep_invalid', False)
        kwargs.setdefault('log', True)

        if window is not None:
            pixels = int(np.round(str_to_int(window) / hic.bin_size))

        shape = (pixels, pixels)
        am, component_regions, component_matrices = _aggregate(
            _loop_matrix_iterator(hic, pair_regions, pixels=pixels,
                                  region_viewpoint=region_viewpoint, **kwargs),
            shape, keep_components=keep_components)

        aggregate_object = cls(file_name=file_name, mode='w', tmpdir=tmpdir)
        aggregate_object.matrix(am)
        aggregate_object.region_pairs(component_regions)
        aggregate_object.components(component_matrices)

        return aggregate_object


def _add_component(matrix_sum, counter_matrix, m, valid=None):
    """
    Add a submatrix to a running aggregate sum.

    Masked and non-finite pixels neither contribute to the sum nor to the
    count. Masked arrays keep arbitrary data under their mask (e.g. 1.0 for
    log O/E pixels without contacts), so this must not be added.
    """
    data = np.asarray(np.ma.getdata(m), dtype=float)
    if valid is None:
        valid = ~np.ma.getmaskarray(m)
    valid = valid & np.isfinite(data)
    matrix_sum += np.where(valid, data, 0.)
    counter_matrix += valid


def _aggregate(components, shape, keep_components=True):
    """
    Average (pair, matrix) or (pair, matrix, (values, valid)) tuples.

    :return: aggregate matrix (NaN where no component has a valid pixel),
             list of region pairs, list of kept components
    """
    counter_matrix = np.zeros(shape)
    matrix_sum = np.zeros(shape)
    component_regions = []
    component_matrices = []
    n_valid = 0
    for item in components:
        if len(item) == 3:
            (r1, r2), m, resized = item
        else:
            (r1, r2), m = item
            resized = None if m is None else (m, None)

        if resized is not None:
            values, valid = resized
            try:
                _add_component(matrix_sum, counter_matrix, values, valid=valid)
            except ValueError:
                warnings.warn("Regions {} vs {} did not produce a valid matrix for aggregation!"
                              .format(r1, r2))
                continue
            n_valid += 1

        component_regions.append((r1, r2))
        if keep_components:
            component_matrices.append(m)

    if n_valid == 0:
        raise ValueError("None of the regions produced a valid matrix for aggregation. "
                         "Check that region chromosomes are in the matrix and that the "
                         "windows do not extend past chromosome ends.")

    with np.errstate(divide='ignore', invalid='ignore'):
        am = matrix_sum / counter_matrix
    return am, component_regions, component_matrices


def _resize_component(m, shape, order=0, mode='reflect', anti_aliasing=True, keep_mask=True):
    """
    Interpolate a (masked) submatrix to a fixed shape.

    Masked values are left out of the interpolation (normalised
    convolution: the zero-filled data and the valid-pixel weights are
    resized alike, and divided).

    :return: interpolated values, boolean array of usable pixels
    """
    data = np.asarray(np.ma.getdata(m), dtype=float)
    weights = (~np.ma.getmaskarray(m) & np.isfinite(data)).astype(float)
    resize_kwargs = dict(mode=mode, anti_aliasing=anti_aliasing, preserve_range=True,
                         clip=False, order=order)
    data_resized = resize(np.where(weights > 0, data, 0.), shape, **resize_kwargs)
    weights_resized = resize(weights, shape, **resize_kwargs)
    with np.errstate(divide='ignore', invalid='ignore'):
        values = data_resized / weights_resized
    if keep_mask:
        valid = weights_resized >= 0.5
    else:
        valid = weights_resized > 1e-6
    return values, valid & np.isfinite(values)


class _BinLocator(object):
    """
    Find the bin containing a position, reading the bins of each
    chromosome once (instead of one region query per position).
    """
    def __init__(self, hic):
        self._hic = hic
        self._chromosome_names = set(hic.chromosomes())
        self._chromosomes = {}

    def _bins(self, chromosome):
        if chromosome not in self._chromosomes:
            bins = list(self._hic.regions(chromosome)) if chromosome in self._chromosome_names else []
            starts = np.array([int(b.start) for b in bins], dtype=np.int64)
            ends = np.array([int(b.end) for b in bins], dtype=np.int64)
            self._chromosomes[chromosome] = (bins, starts, ends)
        return self._chromosomes[chromosome]

    def window(self, chromosome, position, left, right, bin_size):
        """
        (start, end, ix) of the window from `left` bins before to `right`
        bins after the bin containing position, or None if no bin contains
        it. Windows that leave the chromosome extend past its ends by
        whole bin sizes, so that they are recognised as invalid.
        """
        bins, starts, ends = self._bins(chromosome)
        k = int(np.searchsorted(starts, position, side='right')) - 1
        if k < 0 or position > ends[k]:
            return None
        first, last = k - left, k + right
        start = starts[first] if first >= 0 else starts[k] - left * bin_size
        end = ends[last] if last < len(bins) else ends[k] + right * bin_size
        return int(start), int(end), bins[k].ix


def _viewpoint_window(bin_locator, region, region_viewpoint, left, right, bin_size):
    """
    Region spanning `left` bins before and `right` bins after the bin that
    contains the viewpoint of `region`, or None if no bin contains it.
    The window keeps the strand of `region`.
    """
    position = int(getattr(region, region_viewpoint))
    window = bin_locator.window(region.chromosome, position, left, right, bin_size)
    if window is None:
        return None
    start, end, ix = window
    return GenomicRegion(chromosome=region.chromosome, start=start, end=end,
                         strand=region.strand, ix=ix)


def _aggregate_region_bins(hic, region, offset=0):
    region_slice = hic.region_bins(region)
    return region_slice.start-offset, region_slice.stop-offset


def extract_submatrices(matrix, region_pairs, oe=False,
                        log=False, cache=True, mask_inf=True,
                        keep_invalid=False, orient_strand=False,
                        **kwargs):
    """
    Extract the submatrices spanned by pairs of regions.

    A region pair is invalid if either region is None, lies on a chromosome
    that is not in the matrix, or extends past a chromosome end.

    :param matrix: A :class:`~fanc.matrix.RegionMatrixContainer`
    :param region_pairs: List of (row region, column region) tuples
    :param oe: If True, divide by the expected values of the matrix
               (calculated with the same ``norm`` setting as the matrix)
    :param log: If True, log2-transform the (O/E) values
    :param cache: If True, load the matrix of each chromosome pair once
    :param mask_inf: Mask infinite values (e.g. log2 of 0)
    :param keep_invalid: If True, return None for invalid region pairs,
                         otherwise leave them out
    :param orient_strand: If both regions are on the reverse strand, flip
                          the submatrix along both axes
    :param kwargs: Keyword arguments passed to
                   :func:`~fanc.matrix.RegionMatrixContainer.matrix`
    :return: iterator over ((region1, region2), matrix) tuples, in the
             order of region_pairs
    """
    cl = matrix.chromosome_lengths
    cb = matrix.chromosome_bins

    valid_region_pairs = defaultdict(list)
    invalid_region_pairs = list()
    logger.info("Checking region pair validity...")
    valid, invalid = 0, 0
    for ix, (region1, region2) in enumerate(region_pairs):
        is_invalid = False
        if region1 is None or region2 is None:
            is_invalid = True
        elif region1.start < 1 or region1.chromosome not in cl or region1.end > cl[region1.chromosome]:
            is_invalid = True
        elif region2.start < 1 or region2.chromosome not in cl or region2.end > cl[region2.chromosome]:
            is_invalid = True
        if is_invalid:
            invalid += 1
            invalid_region_pairs.append((ix, region1, region2))
        else:
            valid += 1
            valid_region_pairs[(region1.chromosome, region2.chromosome)].append((ix, region1, region2))
    logger.info("{}/{} region pairs are invalid".format(invalid, valid + invalid))

    intra_expected, inter_expected = dict(), None
    if oe:
        logger.debug("Calculating expected values...")
        _, intra_expected, inter_expected = matrix.expected_values(norm=kwargs.get('norm', True))

    order = []
    matrices = []
    final_regions = []
    with RareUpdateProgressBar(max_value=valid, prefix='Matrices') as pb:
        current_matrix = 0
        for (chromosome1, chromosome2), regions_pairs_by_chromosome in valid_region_pairs.items():
            if cache:
                sub_matrix = matrix.matrix((chromosome1, chromosome2), **kwargs)
                offset1 = cb[chromosome1][0]
                offset2 = cb[chromosome2][0]
            else:
                sub_matrix = matrix
                offset1 = 0
                offset2 = 0

            chromosome_expected = None
            if oe and chromosome1 == chromosome2:
                chromosome_expected = np.asarray(intra_expected[chromosome1], dtype=float)

            for (region_ix, region1, region2) in regions_pairs_by_chromosome:
                final_regions.append((region1, region2))
                current_matrix += 1
                region1_bins = _aggregate_region_bins(matrix, region1, offset1)
                region2_bins = _aggregate_region_bins(matrix, region2, offset2)

                if cache:
                    ms = sub_matrix[region1_bins[0]:region1_bins[1], region2_bins[0]: region2_bins[1]]
                    m = ms.copy()
                    del ms
                else:
                    s1 = slice(region1_bins[0], region1_bins[1])
                    s2 = slice(region2_bins[0], region2_bins[1])
                    m = matrix.matrix((s1, s2), **kwargs)

                with np.errstate(divide='ignore', invalid='ignore'):
                    if oe:
                        if chromosome1 != chromosome2:
                            e = np.full(m.shape, inter_expected, dtype=float)
                        else:
                            # bin indices are both chromosome-local or both global
                            rows = np.arange(region1_bins[0], region1_bins[1])
                            cols = np.arange(region2_bins[0], region2_bins[1])
                            e = chromosome_expected[np.abs(np.subtract.outer(rows, cols))]

                        if log:
                            m = np.log2(m/e)
                            m[np.isnan(m)] = 0.
                        else:
                            m = m/e
                            m[np.isnan(m)] = 1
                    elif log:
                        m = np.log2(m)

                if mask_inf:
                    m_mask = np.isinf(m)
                    if not hasattr(m, 'mask'):
                        m = np.ma.masked_where(m_mask, m)
                    m.mask += m_mask

                if orient_strand and region1.is_reverse() and region2.is_reverse():
                    m = np.flip(np.flip(m, 0), 1)

                pb.update(current_matrix)
                matrices.append(m)
                order.append(region_ix)

            if cache:
                del sub_matrix

    if keep_invalid:
        for region_ix, r1, r2 in invalid_region_pairs:
            matrices.append(None)
            order.append(region_ix)
            final_regions.append((r1, r2))

    final_regions = [final_regions[ix] for ix in np.argsort(order)]
    matrices = [matrices[ix] for ix in np.argsort(order)]

    return zip(final_regions, matrices)


def _rescale_oe_matrix(matrix, bin_size, scaling_exponent=-0.25):
    rm = np.zeros(matrix.shape)
    b = bin_size
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            v = (abs(i - j) * b + b) ** scaling_exponent
            try:
                if matrix.mask[i, j]:
                    continue
            except AttributeError:
                pass
            rm[i, j] = v * matrix[i, j]
            rm[j, i] = v * matrix[j, i]
    return rm


def _deprecated(name, replacement):
    warnings.warn("{} is deprecated and will be removed in a future version. "
                  "Use {} instead.".format(name, replacement),
                  DeprecationWarning, stacklevel=3)


def _aggregate_matrix_values(aggregate_object):
    try:
        return aggregate_object.matrix()
    finally:
        aggregate_object.close()


def aggregate_boundaries(hic, boundary_regions, window=200000,
                         rescale=False, scaling_exponent=-0.25,
                         **kwargs):
    """
    Deprecated: use :func:`AggregateMatrix.from_center`.

    Unlike :func:`AggregateMatrix.from_center`, aggregates the plain
    (not O/E, not log) matrix by default.
    """
    _deprecated('aggregate_boundaries', 'AggregateMatrix.from_center')
    kwargs.setdefault('oe', False)
    kwargs.setdefault('log', False)
    kwargs.setdefault('keep_components', False)
    return _aggregate_matrix_values(AggregateMatrix.from_center(
        hic, boundary_regions, window=window, rescale=rescale,
        scaling_exponent=scaling_exponent, **kwargs))


def _tad_matrix_iterator(hic, tad_regions, absolute_extension=0, relative_extension=1., **kwargs):
    """
    Submatrices of regions expanded on either side by an absolute amount
    plus a fraction of their length. Expanded regions are not clipped at
    chromosome boundaries, so ones that leave a chromosome are invalid.
    """
    absolute_extension = str_to_int(absolute_extension) if absolute_extension is not None else 0
    relative_extension = relative_extension if relative_extension is not None else 0.
    region_pairs = []
    for region in tad_regions:
        extension = absolute_extension + int(relative_extension * (region.end - region.start + 1))
        new_region = GenomicRegion(chromosome=region.chromosome,
                                   start=int(region.start) - extension,
                                   end=int(region.end) + extension,
                                   strand=region.strand)
        region_pairs.append((new_region, new_region))

    for pair, m in extract_submatrices(hic, region_pairs, **kwargs):
        yield pair, m


def aggregate_tads(hic, tad_regions, pixels=90, rescale=False, scaling_exponent=-0.25,
                   boundary_mode='reflect', keep_mask=True,
                   absolute_extension=0, relative_extension=1.0,
                   anti_aliasing=True,
                   **kwargs):
    """
    Deprecated: use :func:`AggregateMatrix.from_regions`.

    Unlike :func:`AggregateMatrix.from_regions`, aggregates the plain
    (not O/E, not log) matrix and uses bi-linear interpolation by default.
    """
    _deprecated('aggregate_tads', 'AggregateMatrix.from_regions')
    kwargs.setdefault('oe', False)
    kwargs.setdefault('log', False)
    kwargs.setdefault('interpolation', 1)
    kwargs.setdefault('keep_components', False)
    return _aggregate_matrix_values(AggregateMatrix.from_regions(
        hic, tad_regions, pixels=pixels, rescale=rescale, scaling_exponent=scaling_exponent,
        boundary_mode=boundary_mode, keep_mask=keep_mask,
        absolute_extension=absolute_extension, relative_extension=relative_extension,
        anti_aliasing=anti_aliasing, **kwargs))


def _masked_mean(m):
    """Mean of the unmasked, finite values of m, NaN if there are none."""
    m = np.ma.masked_invalid(np.ma.asarray(m, dtype=float))
    if m.count() == 0:
        return np.nan
    return float(m.mean())


def _tad_strength(m):
    """
    log2 ratio of the mean O/E inside the TAD (middle third of m) over the
    mean O/E between the TAD and its up- and downstream flanks.
    """
    tl = int(m.shape[0] / 3)
    upper_third = slice(0, tl)
    middle_third = slice(tl, 2 * tl)
    lower_third = slice(2 * tl, m.shape[0])
    tad = _masked_mean(m[middle_third, middle_third])
    upstream = _masked_mean(m[upper_third, middle_third])
    downstream = _masked_mean(m[lower_third, middle_third])
    flanks = (upstream + downstream) / 2
    if not flanks > 0 or not np.isfinite(tad):
        return np.nan
    with np.errstate(divide='ignore'):
        return float(np.log2(tad / flanks))


# AggregateMatrix.from_regions arguments that tad_strength does not pass on
_FROM_REGIONS_ONLY = ('pixels', 'rescale', 'scaling_exponent', 'interpolation',
                      'boundary_mode', 'keep_mask', 'keep_components', 'anti_aliasing',
                      'file_name', 'tmpdir', 'relative_extension', 'absolute_extension')


def tad_strength(hic, tad_regions=None, **kwargs):
    """
    TAD strength of each region: the log2 ratio of the mean O/E inside the
    region over the mean O/E between the region and its up- and downstream
    flanks of the same size.

    :param hic: A :class:`~fanc.matrix.RegionMatrixContainer`, or an
                :class:`AggregateMatrix` created with
                :func:`AggregateMatrix.from_regions` (relative extension 1,
                linear O/E) whose components are used
    :param tad_regions: List of regions (required for matrix input)
    :param kwargs: ``keep_invalid`` (default True) returns NaN for regions
                   whose flanks leave the chromosome, so that the result has
                   one value per region; if False they are left out. Other
                   keyword arguments are passed to :func:`extract_submatrices`
    :return: list of TAD strengths
    """
    keep_invalid = kwargs.pop('keep_invalid', True)
    kwargs.setdefault('norm', True)
    kwargs.setdefault('log', False)
    kwargs['oe'] = True

    if isinstance(hic, AggregateMatrix):
        components = hic.components()
    else:
        if tad_regions is None:
            raise ValueError("tad_regions cannot be None when providing matrix as input!")
        for key in _FROM_REGIONS_ONLY:
            kwargs.pop(key, None)
        components = [m for _, m in _tad_matrix_iterator(hic, tad_regions,
                                                         absolute_extension=0,
                                                         relative_extension=1.,
                                                         keep_invalid=True, **kwargs)]

    tad_strengths = []
    for m in components:
        if m is None:
            if keep_invalid:
                tad_strengths.append(np.nan)
            continue
        tad_strengths.append(_tad_strength(m))
    return tad_strengths


def _loop_regions_from_bedpe(bedpe):
    anchors = []
    for region in bedpe.regions:
        a1 = GenomicRegion(chromosome=region.chromosome1, start=region.start1, end=region.end1)
        a2 = GenomicRegion(chromosome=region.chromosome2, start=region.start2, end=region.end2)
        anchors.append((a1, a2))
    return anchors


def _loop_matrix_iterator(hic, loop_regions, pixels=16,
                          region_viewpoint='center', **kwargs):
    left = int(pixels / 2)
    right = left if pixels % 2 == 1 else left - 1

    if isinstance(loop_regions, Bedpe):
        loop_regions = _loop_regions_from_bedpe(loop_regions)

    bin_size = hic.bin_size
    region_pairs = []
    invalid = 0
    bin_locator = _BinLocator(hic)
    for (anchor1, anchor2) in loop_regions:
        r1 = _viewpoint_window(bin_locator, anchor1, region_viewpoint, left, right, bin_size)
        r2 = _viewpoint_window(bin_locator, anchor2, region_viewpoint, left, right, bin_size)

        if r1 is None or r2 is None:
            invalid += 1
            region_pairs.append((None, None))
        elif r1.ix <= r2.ix:
            region_pairs.append((r1, r2))
        else:
            region_pairs.append((r2, r1))

    if invalid > 0:
        logger.warning("{} region pairs invalid, most likely due to missing chromosome data".format(invalid))

    for pair, m in extract_submatrices(hic, region_pairs, **kwargs):
        yield pair, m


def aggregate_loops(hic, loop_regions, pixels=16, **kwargs):
    """
    Deprecated: use :func:`AggregateMatrix.from_center_pairs`.

    Unlike :func:`AggregateMatrix.from_center_pairs`, aggregates the plain
    (not O/E, not log) matrix by default.
    """
    _deprecated('aggregate_loops', 'AggregateMatrix.from_center_pairs')
    kwargs.setdefault('oe', False)
    kwargs.setdefault('log', False)
    kwargs.setdefault('keep_components', False)
    return _aggregate_matrix_values(AggregateMatrix.from_center_pairs(
        hic, loop_regions, pixels=pixels, **kwargs))


def loop_strength_by_region_pair(hic, loop_regions, pixels=16, **kwargs):
    """
    Loop strength of each region pair: the log2 ratio of the mean O/E in a
    window of ``pixels`` x ``pixels`` around the loop over the mean of the
    same window at two control positions, shifted along the diagonal by the
    loop size up- and downstream. If one control is invalid (outside the
    chromosome) or has no data, the other is used.

    :param hic: A :class:`~fanc.matrix.RegionMatrixContainer`
    :param loop_regions: List of anchor pairs or :class:`~genomic_regions.Bedpe`
    :param pixels: Window size in bins
    :param kwargs: ``keep_invalid`` (default True) yields NaN for loops
                   without a valid window or control, so that there is one
                   value per loop; if False they are left out. Other keyword
                   arguments are passed to :func:`extract_submatrices`
    :return: iterator over ((anchor1, anchor2), strength) tuples
    """
    kwargs.setdefault('log', False)
    kwargs.setdefault('norm', True)
    kwargs.setdefault('oe', True)
    include_nan = kwargs.pop('keep_invalid', True)

    if isinstance(loop_regions, Bedpe):
        loop_regions = _loop_regions_from_bedpe(loop_regions)

    # generating new regions
    new_region_pairs = []  # 0: original, 1: control left, 2: control right
    for (region1, region2) in loop_regions:
        d = int(abs(region1.center - region2.center))
        new_left = GenomicRegion(chromosome=region1.chromosome, start=region1.start - d, end=region1.end - d)
        new_right = GenomicRegion(chromosome=region2.chromosome, start=region2.start + d, end=region2.end + d)
        new_region_pairs.append((region1, region2))
        new_region_pairs.append((new_left, region1))
        new_region_pairs.append((region2, new_right))

    original, left, right = [], [], []
    for i, (pair, m) in enumerate(_loop_matrix_iterator(hic, new_region_pairs, pixels=pixels,
                                                        keep_invalid=True, **kwargs)):
        value = np.nan if m is None else _masked_mean(m)

        if i % 3 == 0:
            original.append(value)
        elif i % 3 == 1:
            left.append(value)
        else:
            right.append(value)

    for i in range(len(original)):
        pair = loop_regions[i]
        controls = [v for v in (left[i], right[i]) if np.isfinite(v)]
        control = np.mean(controls) if len(controls) > 0 else np.nan

        if not np.isfinite(original[i]) or not control > 0:
            if include_nan:
                yield pair, np.nan
            continue

        with np.errstate(divide='ignore'):
            yield pair, float(np.log2(original[i] / control))


def loop_strength(hic, loop_regions, pixels=16, **kwargs):
    """
    List of loop strengths, see :func:`loop_strength_by_region_pair`.
    """
    loop_strengths = loop_strength_by_region_pair(hic, loop_regions, pixels=pixels, **kwargs)
    v = [x[1] for x in loop_strengths]
    return v


def contact_directionality_bias(hic, regions, distance=1000000, region_anchor='center', **kwargs):
    """
    Deprecated.

    Ratio of the average contacts downstream over upstream of each region
    anchor, by distance, separately for forward and reverse strand regions.
    Uses the plain (not O/E, not log) matrix by default.

    :return: list of distances, list of forward ratios, list of reverse ratios
    """
    _deprecated('contact_directionality_bias', 'extract_submatrices')
    kwargs.setdefault('log', False)
    distance = str_to_int(distance)

    forward_region_pairs = []
    reverse_region_pairs = []
    for region in regions:
        pos = int(getattr(region, region_anchor))
        new_region = GenomicRegion(chromosome=region.chromosome, start=pos, end=pos, strand=region.strand)
        window = GenomicRegion(chromosome=region.chromosome, start=pos - distance,
                               end=pos + distance, strand=region.strand)
        if region.is_forward():
            forward_region_pairs.append((new_region, window))
        else:
            reverse_region_pairs.append((new_region, window))

    size = int(distance / hic.bin_size) * 2 + 1

    def average_profile(region_pairs):
        total = np.zeros(size)
        count = np.zeros(size)
        for _, m in extract_submatrices(hic, region_pairs, **kwargs):
            if m is not None:
                _add_component(total, count, m[0, :])
        with np.errstate(divide='ignore', invalid='ignore'):
            return total / count

    avg_forward = average_profile(forward_region_pairs)
    avg_reverse = average_profile(reverse_region_pairs)

    bin_size = hic.bin_size
    d = []
    ratio_forward = []
    ratio_reverse = []
    center = int(len(avg_forward)/2)
    with np.errstate(divide='ignore', invalid='ignore'):
        for ix in range(center + 1):
            d.append(ix * bin_size)
            ratio_forward.append(avg_forward[center + ix] / avg_forward[center - ix])
            ratio_reverse.append(avg_reverse[center + ix] / avg_reverse[center - ix])

    return d, ratio_forward, ratio_reverse
