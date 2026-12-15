"""
Read-only access to Cooler (.cool, .mcool) and Juicer (.hic) files through
`hictkpy <https://github.com/paulsengroup/hictkpy>`_.

:class:`~HictkHic` implements the :class:`~fanc.matrix.RegionMatrixContainer`
interface on top of a :class:`hictkpy.File`, so that all FAN-C analysis and
plotting functions work on Cooler and Juicer files without conversion.
:class:`~fanc.compatibility.cooler.CoolerHic` and
:class:`~fanc.compatibility.juicer.JuicerHic` are thin subclasses that only
choose the default normalisation for their format.

Conventions:

- Regions are 1-based and closed (FAN-C convention), so a Cooler/Juicer bin
  ``[start, end)`` becomes the region ``start + 1`` to ``end``.
- Region biases are multiplicative, as in FAN-C :class:`~fanc.Hic` objects:
  the normalised weight of a pixel is ``count * bias[i] * bias[j]``.
  Regions whose balancing weight is missing, not finite or zero are invalid
  (``valid=False``) and have bias 0.
- Without normalisation (``'NONE'``) all regions are valid and have bias 1.
"""

import logging
import os
import shutil
import tempfile
import warnings

import numpy as np
from genomic_regions import GenomicRegion

from ..matrix import RegionMatrixContainer, Edge, _is_index
from ..tools.files import tmp_file_name
from ..tools.general import str_to_int

logger = logging.getLogger(__name__)


def _hictkpy():
    import hictkpy
    return hictkpy


def split_at_notation(file_name):
    """
    Split FAN-C's ``<file>@<resolution>[@<normalisation>]`` notation.

    The notation is only parsed if ``file_name`` is not an existing path.
    The resolution may be empty to only choose a normalisation
    (``<file>@@<normalisation>``), and ``<file>`` may be a Cooler URI
    (``<path>::<group>``). If ``<file>`` itself contains '@' (e.g. in a
    directory name), the split whose file part is an existing file is used.

    :return: tuple (file name, resolution or None, normalisation or None)
    """
    if '@' not in file_name or os.path.exists(file_name):
        return file_name, None, None

    fields = file_name.split('@')
    n_spec = None
    for n in (2, 1):
        if len(fields) > n and os.path.isfile(split_uri('@'.join(fields[:-n]))[0]):
            n_spec = n
            break
    if n_spec is None:
        if len(fields) > 3:
            raise ValueError("Too many fields for '@' notation in {} "
                             "(expected <file>@<resolution>[@<normalisation>])".format(file_name))
        n_spec = len(fields) - 1

    spec = fields[-n_spec:]
    resolution = str_to_int(spec[0]) if spec[0] else None
    norm = (spec[1] or None) if len(spec) > 1 else None
    return '@'.join(fields[:-n_spec]), resolution, norm


def split_uri(file_name):
    """
    Split a Cooler URI ``<path>::<group>`` into path and group.

    :return: tuple (path, group or None)
    """
    if '::' in file_name:
        path, group = file_name.split('::', 1)
        return path, group
    return file_name, None


_HDF5_SIGNATURE = b'\x89HDF\r\n\x1a\n'


def _file_kind(path):
    """'hic', 'mcool', 'cool' or None for the file at path (no URI group)."""
    if not os.path.isfile(path):
        return None

    # only import hictkpy for candidate files: once imported, hictkpy
    # warns on every fork() of the process
    try:
        with open(path, 'rb') as f:
            magic = f.read(8)
    except OSError:
        return None
    if not (magic.startswith(b'HIC') or magic == _HDF5_SIGNATURE):
        return None

    hictkpy = _hictkpy()
    try:
        if hictkpy.is_hic(path):
            return 'hic'
        if hictkpy.is_mcool_file(path):
            return 'mcool'
        if hictkpy.is_cooler(path):
            return 'cool'
    except RuntimeError:
        pass
    return None


def is_hictk_file(file_name, kinds=('hic', 'mcool', 'cool')):
    """
    Check if file_name can be opened by :class:`~HictkHic`.

    :param file_name: Path, Cooler URI, or FAN-C '@' notation
    :param kinds: Accepted file kinds ('hic', 'mcool', 'cool')
    """
    file_name, _, _ = split_at_notation(file_name)
    path, group = split_uri(file_name)
    kind = _file_kind(path)
    if kind is None or kind not in kinds:
        return False
    if group is not None:
        if kind == 'hic':
            # .hic files have no groups
            return False
        try:
            return bool(_hictkpy().is_cooler(file_name))
        except RuntimeError:
            return False
    return True


class LazyHictkRegion(GenomicRegion):
    """
    Region of a :class:`~HictkHic` matrix that reads its data on access.

    Lazy region iterators reuse a single object and only change its index.
    """
    def __init__(self, matrix, ix=None):
        self._matrix = matrix
        self.ix = ix

    @property
    def chromosome(self):
        return self._matrix._bin_chromosomes[self.ix]

    @property
    def start(self):
        return int(self._matrix._bin_starts[self.ix])

    @property
    def end(self):
        return int(self._matrix._bin_ends[self.ix])

    @property
    def bias(self):
        return float(self._matrix._bias[self.ix])

    @property
    def valid(self):
        return bool(self._matrix._valid[self.ix])

    @property
    def strand(self):
        return None

    @property
    def attributes(self):
        return ['chromosome', 'start', 'end', 'strand', 'ix', 'bias', 'valid']


class LazyHictkEdge(object):
    """
    Edge of a :class:`~HictkHic` matrix for lazy iteration.

    Lazy edge iterators reuse a single object and overwrite source, sink and
    the raw contact count in every iteration.
    """
    def __init__(self, matrix, source=0, sink=0, count=0.):
        self._matrix = matrix
        self.source = source
        self.sink = sink
        self.count = count
        self.bias = 1.
        self.expected = None

    @property
    def weight(self):
        if self.expected is None:
            return self.count * self.bias
        return (self.count * self.bias) / self.expected

    def __getitem__(self, item):
        try:
            return getattr(self, item)
        except AttributeError:
            raise KeyError("No such key: {}".format(item))

    @property
    def source_node(self):
        return self._matrix._region(self.source)

    @property
    def sink_node(self):
        return self._matrix._region(self.sink)

    @property
    def source_region(self):
        return self.source_node

    @property
    def sink_region(self):
        return self.sink_node

    @property
    def field_names(self):
        return ['weight']

    def __repr__(self):
        return "{}--{}; count: {}".format(self.source, self.sink, self.count)


class HictkHic(RegionMatrixContainer):
    """
    Read-only Hi-C matrix from a Cooler (.cool, .mcool) or Juicer (.hic) file.

    The file is accessed with :mod:`hictkpy`. Edges are the non-zero pixels of
    the upper triangle (``source <= sink``), and their raw weight is the
    contact count stored in the file. Normalisation is applied by FAN-C
    through the region biases (see :func:`~HictkHic.bias_vector`).

    You can specify the resolution and normalisation in the file name using
    FAN-C's '@' notation: ``<file>@<resolution>[@<normalisation>]``, e.g.
    ``matrix.mcool@100kb`` or ``matrix.hic@1mb@VC``. Cooler URIs
    (``matrix.mcool::/resolutions/100000``) are also accepted.
    """
    #: file kinds this class can open ('hic', 'mcool', 'cool')
    _kinds = ('hic', 'mcool', 'cool')

    def __init__(self, file_name, resolution=None, mode='r', tmpdir=None, norm=None):
        """
        :param file_name: Path to a .cool, .mcool or .hic file, a Cooler URI,
                          or a path in '@' notation (see class docs)
        :param resolution: Resolution in base pairs. Required for multi-resolution
                           files (otherwise the coarsest resolution is used, with a
                           warning); ignored for single-resolution Cooler files.
        :param mode: Only 'r' is supported. Other modes open the file read-only,
                     with a warning.
        :param tmpdir: If set, work on a copy of the file in this temporary
                       directory (True: system default temporary directory)
        :param norm: Normalisation (balancing weights) to use, e.g. 'weight' for
                     Cooler or 'KR', 'VC', 'SCALE' for Juicer files. 'NONE'
                     disables normalisation. Default: format specific, see
                     :func:`~HictkHic._default_normalisation`.
        """
        RegionMatrixContainer.__init__(self)

        file_name = os.path.expanduser(file_name)
        file_name, at_resolution, at_norm = split_at_notation(file_name)
        if at_resolution is not None:
            if resolution is not None and str_to_int(str(resolution)) != at_resolution:
                raise ValueError("Conflicting resolution specifications: "
                                 "{} and {}".format(at_resolution, resolution))
            resolution = at_resolution
        elif resolution is not None:
            resolution = str_to_int(str(resolution))
        if at_norm is not None:
            if norm is not None and norm != at_norm:
                raise ValueError("Conflicting normalisation specifications: "
                                 "{} and {}".format(at_norm, norm))
            norm = at_norm

        if mode != 'r':
            warnings.warn("Mode {} not compatible with {}. File will be opened in "
                          "read-only mode and changes will not be saved to "
                          "file!".format(mode, self.__class__.__name__))

        path, group = split_uri(file_name)
        if not os.path.isfile(path):
            raise ValueError("File {} does not exist".format(path))

        self.tmp_file_name = None
        self._file = None
        if tmpdir is not None and not (isinstance(tmpdir, bool) and not tmpdir):
            logger.info("Working in temporary directory...")
            if isinstance(tmpdir, bool):
                tmpdir = tempfile.gettempdir()
            else:
                tmpdir = os.path.expanduser(tmpdir)
            extension = os.path.splitext(path)[1]
            self.tmp_file_name = tmp_file_name(tmpdir, prefix='tmp_fanc', extension=extension)
            logger.info("Temporary file: {}".format(self.tmp_file_name))
            shutil.copyfile(path, self.tmp_file_name)
            path = self.tmp_file_name

        self._path = path
        try:
            self._open(path, group, file_name, resolution, norm)
        except BaseException:
            # do not leave the hictk file open or the temporary copy behind
            self.close()
            raise

        self._mappability = None
        self._edges_length_cache = None
        self._expected_cache = dict()

    def _open(self, path, group, file_name, resolution, norm):
        """Open the hictk file, read bins and biases (see __init__)."""
        hictkpy = _hictkpy()
        kind = _file_kind(path)
        if kind not in self._kinds:
            expected = {'hic': 'Juicer .hic', 'mcool': 'Cooler', 'cool': 'Cooler'}
            raise ValueError("File {} is not a {} file".format(
                file_name, " or ".join(sorted({expected[k] for k in self._kinds}))))
        if kind == 'hic' and group is not None:
            raise ValueError("Juicer .hic files have no groups: {}".format(file_name))
        self._kind = kind

        uri = path if group is None else '{}::{}'.format(path, group)
        if kind in ('hic', 'mcool') and group is None:
            resolutions = sorted(int(r) for r in hictkpy.MultiResFile(path).resolutions())
            if resolution is None:
                resolution = resolutions[-1]
                if len(resolutions) > 1:
                    warnings.warn("No resolution chosen for {} - using {}bp. "
                                  "Specify a custom resolution using "
                                  "<file>@<resolution>".format(file_name, resolution))
            if resolution not in resolutions:
                raise ValueError("Resolution {} not supported ({})".format(resolution, resolutions))
            self._file = hictkpy.File(path, resolution)
        else:
            self._file = hictkpy.File(uri)
            if int(self._file.resolution()) <= 0:
                raise ValueError("{} has bins of variable size, which FAN-C does not "
                                 "support".format(file_name))
            if resolution is not None and self._file.resolution() != resolution:
                raise ValueError("Resolution {} not supported by {} "
                                 "({})".format(resolution, file_name, self._file.resolution()))

        self._resolution = int(self._file.resolution())
        self._load_bins()
        self._normalisation = self._resolve_normalisation(norm)
        self._load_biases()

    # ------------------------------------------------------------------
    # file handling
    # ------------------------------------------------------------------

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()

    def _remove_tmp(self):
        if self.tmp_file_name is not None and os.path.exists(self.tmp_file_name):
            os.remove(self.tmp_file_name)

    def close(self, remove_tmp=True):
        """
        Close the file.

        If the file was opened with tmpdir, the temporary copy is deleted.

        :param remove_tmp: If False, do not delete the temporary copy of the file.
        """
        f = getattr(self, '_file', None)
        if f is not None:
            try:
                f.close()
            except RuntimeError:
                pass
        if remove_tmp:
            self._remove_tmp()

    @property
    def file(self):
        """The underlying :class:`hictkpy.File`."""
        return self._file

    @property
    def file_name(self):
        """Path of the (possibly temporary) file being read."""
        return self._path

    def attributes(self):
        """File attributes (metadata) as reported by hictkpy."""
        return self._file.attributes()

    # ------------------------------------------------------------------
    # normalisation
    # ------------------------------------------------------------------

    def _default_normalisation(self):
        """Normalisation used when none is specified. Override in subclasses."""
        return 'NONE'

    def normalisations(self):
        """List of normalisations (balancing weights) available in this file."""
        return list(self._file.avail_normalizations())

    def _resolve_normalisation(self, norm):
        if norm is not None:
            if norm.upper() == 'NONE':
                return 'NONE'
            if not self._file.has_normalization(norm):
                raise ValueError("Cannot find normalisation '{}' in {} (available: "
                                 "{})".format(norm, self._path, ", ".join(self.normalisations()) or 'none'))
            return norm

        norm = self._default_normalisation()
        if norm != 'NONE' and not self._file.has_normalization(norm):
            available = self.normalisations()
            warnings.warn("Default normalisation '{}' not found in {} (available: {}). "
                          "Using unnormalised data. Specify a normalisation using "
                          "<file>@<resolution>@<normalisation>.".format(norm, self._path,
                                                                        ", ".join(available) or 'none'))
            return 'NONE'
        return norm

    @property
    def normalisation(self):
        """Name of the normalisation applied to edge weights ('NONE' if none)."""
        return self._normalisation

    def _load_biases(self):
        n = len(self._bin_starts)
        if self._normalisation == 'NONE':
            self._bias = np.ones(n)
            self._valid = np.ones(n, dtype=bool)
            return

        weights = np.asarray(self._file.weights(self._normalisation, divisive=False), dtype=float)
        if len(weights) != n:
            raise ValueError("Normalisation vector '{}' has {} entries, but the matrix "
                             "has {} bins".format(self._normalisation, len(weights), n))
        with np.errstate(invalid='ignore'):
            valid = np.isfinite(weights) & (weights != 0)
        self._valid = valid
        self._bias = np.where(valid, weights, 0.)

        for chromosome, (start, end) in self._chromosome_bin_ranges.items():
            if end > start and not valid[start:end].any():
                warnings.warn("No valid {} normalisation weights for chromosome {} "
                              "({}bp): all of its regions are masked. If this is unexpected, "
                              "try choosing another normalisation.".format(
                                  self._normalisation, chromosome, self._resolution))

    def bias_vector(self):
        """
        Multiplicative bias of each region (0 for invalid regions).

        :return: numpy array
        """
        return self._bias.copy()

    def normalisation_vector(self, chromosome=None, normalisation=None, divisive=True):
        """
        Balancing weights as stored in the file.

        :param chromosome: (optional) only return the weights of this chromosome
        :param normalisation: Name of the normalisation. Default: the
                              normalisation of this object
        :param divisive: If True (default), return divisive weights
                         (normalised = count / (w[i] * w[j]), Juicer convention),
                         otherwise multiplicative weights (Cooler convention)
        :return: numpy array, NaN for regions without weight
        """
        if normalisation is None:
            normalisation = self._normalisation
        if normalisation.upper() == 'NONE':
            weights = np.ones(len(self._bin_starts))
        else:
            if not self._file.has_normalization(normalisation):
                raise ValueError("Cannot find normalisation '{}'".format(normalisation))
            weights = np.asarray(self._file.weights(normalisation, divisive=divisive), dtype=float)
        if chromosome is not None:
            start, end = self._chromosome_bin_ranges[chromosome]
            weights = weights[start:end]
        return weights

    # ------------------------------------------------------------------
    # regions
    # ------------------------------------------------------------------

    def _load_bins(self):
        bins = self._file.bins().to_df()
        self._bin_chromosomes = np.asarray(bins['chrom'].astype(str), dtype=object)
        self._bin_starts = bins['start'].to_numpy(dtype=np.int64) + 1
        self._bin_ends = bins['end'].to_numpy(dtype=np.int64)

        self._chromosome_lengths = {str(k): int(v) for k, v in self._file.chromosomes().items()}
        self._chromosomes = list(self._chromosome_lengths.keys())

        ranges = dict()
        boundaries = np.flatnonzero(self._bin_chromosomes[1:] != self._bin_chromosomes[:-1]) + 1
        starts = np.concatenate([[0], boundaries]) if len(self._bin_chromosomes) > 0 else []
        ends = np.concatenate([boundaries, [len(self._bin_chromosomes)]]) if len(self._bin_chromosomes) > 0 else []
        for start, end in zip(starts, ends):
            ranges[self._bin_chromosomes[start]] = (int(start), int(end))
        self._chromosome_bin_ranges = {c: ranges.get(c, (0, 0)) for c in self._chromosomes}

    def _region(self, ix):
        ix = int(ix)
        return GenomicRegion(chromosome=self._bin_chromosomes[ix],
                             start=int(self._bin_starts[ix]),
                             end=int(self._bin_ends[ix]),
                             bias=float(self._bias[ix]),
                             valid=bool(self._valid[ix]),
                             ix=ix)

    def _regions_from_ixs(self, ixs, lazy=False):
        if lazy:
            region = LazyHictkRegion(self)
            for ix in ixs:
                region.ix = int(ix)
                yield region
        else:
            for ix in ixs:
                yield self._region(ix)

    def _region_iter(self, lazy=False, *args, **kwargs):
        return self._regions_from_ixs(range(len(self._bin_starts)), lazy=lazy)

    def _region_ix_range(self, region):
        """First and last + 1 index of the bins overlapping region."""
        region = self._convert_region(region)
        if region.chromosome not in self._chromosome_bin_ranges:
            return 0, 0
        start_ix, end_ix = self._chromosome_bin_ranges[region.chromosome]
        starts = self._bin_starts[start_ix:end_ix]
        ends = self._bin_ends[start_ix:end_ix]
        first, last = 0, end_ix - start_ix
        if region.start is not None:
            first = int(np.searchsorted(ends, region.start, side='left'))
        if region.end is not None:
            last = int(np.searchsorted(starts, region.end, side='right'))
        if last <= first:
            return 0, 0
        return start_ix + first, start_ix + last

    def _region_subset(self, region, lazy=False, *args, **kwargs):
        start, end = self._region_ix_range(region)
        return self._regions_from_ixs(range(start, end), lazy=lazy)

    def region_bins(self, region):
        start, end = self._region_ix_range(region)
        return slice(start, end)

    def _get_regions(self, item, *args, **kwargs):
        n = len(self._bin_starts)
        if isinstance(item, (int, np.integer)):
            ix = int(item)
            if ix < 0:
                ix += n
            if not 0 <= ix < n:
                raise IndexError("Region index {} out of range".format(item))
            return self._region(ix)
        if isinstance(item, slice):
            return [self._region(ix) for ix in range(*item.indices(n))]
        return [self._get_regions(ix) for ix in item]

    def _region_len(self):
        return len(self._bin_starts)

    def chromosomes(self):
        return list(self._chromosomes)

    @property
    def chromosome_lengths(self):
        return dict(self._chromosome_lengths)

    def _chromosome_bins(self, *args, **kwargs):
        return {c: [start, end] for c, (start, end) in self._chromosome_bin_ranges.items()}

    @property
    def bin_size(self):
        return self._resolution

    @property
    def resolution(self):
        return self._resolution

    # ------------------------------------------------------------------
    # pixels / edges
    # ------------------------------------------------------------------

    def _ucsc(self, start_ix, end_ix):
        """hictk query (0-based, half-open) covering bins start_ix to end_ix - 1."""
        return "{}:{}-{}".format(self._bin_chromosomes[start_ix],
                                 int(self._bin_starts[start_ix]) - 1,
                                 int(self._bin_ends[end_ix - 1]))

    def _fetch(self, start1, end1, start2, end2):
        """
        Raw counts of non-zero pixels with bin1 in [start1, end1) and bin2 in
        [start2, end2), with start1 <= start2 (upper triangle query).

        :return: three numpy arrays: bin1, bin2, count
        """
        if self._kind != 'hic' and end1 - start1 == 1:
            chromosome_start, chromosome_end = self._chromosome_bin_ranges[self._bin_chromosomes[start1]]
            if chromosome_end - chromosome_start == 1:
                return self._fetch_cooler_bin1(start1, start2, end2)

        df = self._file.fetch(self._ucsc(start1, end1), self._ucsc(start2, end2),
                              normalization='NONE', count_type='float').to_df()
        counts = df['count'].to_numpy(dtype=np.float64)
        # Cooler files may store explicit zeros: they are not contacts
        keep = counts != 0
        return (df['bin1_id'].to_numpy(dtype=np.int64)[keep],
                df['bin2_id'].to_numpy(dtype=np.int64)[keep],
                counts[keep])

    def _fetch_cooler_bin1(self, bin1, start2, end2):
        """
        Raw counts of the pixels (bin1, bin2) with bin2 in [start2, end2), read
        directly from the Cooler pixel table.

        Works around a hictk bug (hictkpy 1.4.0): Cooler queries whose first
        range lies on a chromosome with a single bin return no pixels.
        """
        import h5py
        path, group = split_uri(self._file.uri())
        with h5py.File(path, 'r') as h5:
            grp = h5[group or '/']
            lo, hi = (int(x) for x in grp['indexes/bin1_offset'][bin1:bin1 + 2])
            sinks = grp['pixels/bin2_id'][lo:hi].astype(np.int64)
            counts = grp['pixels/count'][lo:hi].astype(np.float64)
        keep = (sinks >= start2) & (sinks < end2) & (counts != 0)
        sinks, counts = sinks[keep], counts[keep]
        return np.full(len(sinks), bin1, dtype=np.int64), sinks, counts

    def _chromosome_of_ix(self, ix):
        return self._bin_chromosomes[ix]

    def _pixels(self, row_start, row_end, col_start, col_end):
        """
        Non-zero upper triangle pixels (source <= sink) with one bin in the
        row range and the other bin in the column range (end exclusive).
        Each range must lie on one chromosome.

        :return: three numpy arrays: source, sink, count
        """
        empty = (np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64), np.zeros(0))
        if row_end <= row_start or col_end <= col_start:
            return empty

        # order the ranges so that the query lies (mostly) in the upper triangle
        if col_start < row_start:
            row_start, row_end, col_start, col_end = col_start, col_end, row_start, row_end

        if self._chromosome_of_ix(row_start) != self._chromosome_of_ix(col_start) or \
                (row_start, row_end) == (col_start, col_end):
            return self._fetch(row_start, row_end, col_start, col_end)

        # intra-chromosomal, row range starts before column range:
        # upper triangle pixels in rows x cols, plus pixels whose bin1 is in
        # the columns and bin2 in the rows (only where the ranges overlap and
        # the rows extend beyond the columns)
        parts = [self._fetch(row_start, row_end, col_start, col_end)]
        if row_end > col_start and row_end > col_end:
            # bin1 in [col_start, col_end), bin2 in [col_end, row_end): not in part 1
            parts.append(self._fetch(col_start, col_end, col_end, row_end))
        sources = np.concatenate([p[0] for p in parts])
        sinks = np.concatenate([p[1] for p in parts])
        counts = np.concatenate([p[2] for p in parts])
        if len(parts) > 1:
            order = np.lexsort((sinks, sources))
            sources, sinks, counts = sources[order], sinks[order], counts[order]
        return sources, sinks, counts

    def _edge_iter_from_pixels(self, pixels, lazy=False, region_cache=None):
        sources, sinks, counts = pixels
        if lazy:
            edge = LazyHictkEdge(self)
            for source, sink, count in zip(sources.tolist(), sinks.tolist(), counts.tolist()):
                edge.source, edge.sink, edge.count = source, sink, count
                edge.bias = 1.
                edge.expected = None
                yield edge
        else:
            if region_cache is None:
                region_cache = dict()

            def region(ix):
                r = region_cache.get(ix)
                if r is None:
                    r = self._region(ix)
                    region_cache[ix] = r
                return r

            for source, sink, count in zip(sources.tolist(), sinks.tolist(), counts.tolist()):
                yield Edge(source=region(source), sink=region(sink), weight=count)

    def _edges_subset(self, key=None, row_regions=None, col_regions=None,
                      lazy=False, *args, **kwargs):
        row_start, row_end = self._min_max_region_ix(row_regions)
        col_start, col_end = self._min_max_region_ix(col_regions)
        pixels = self._pixels(row_start, row_end + 1, col_start, col_end + 1)
        return self._edge_iter_from_pixels(pixels, lazy=lazy)

    def _chromosome_pair_pixels(self, chromosome1, chromosome2):
        start1, end1 = self._chromosome_bin_ranges[chromosome1]
        start2, end2 = self._chromosome_bin_ranges[chromosome2]
        return self._pixels(start1, end1, start2, end2)

    def _chromosome_pairs(self):
        chromosomes = [c for c in self._chromosomes
                       if self._chromosome_bin_ranges[c][1] > self._chromosome_bin_ranges[c][0]]
        for i in range(len(chromosomes)):
            for j in range(i, len(chromosomes)):
                yield chromosomes[i], chromosomes[j]

    def _edges_iter(self, lazy=False, *args, **kwargs):
        region_cache = None if lazy else dict()
        for chromosome1, chromosome2 in self._chromosome_pairs():
            pixels = self._chromosome_pair_pixels(chromosome1, chromosome2)
            for edge in self._edge_iter_from_pixels(pixels, lazy=lazy, region_cache=region_cache):
                yield edge

    def _edges_length(self):
        """
        Number of non-zero pixels. For Cooler files, this is the 'nnz'
        attribute, which also counts explicitly stored zero pixels (these
        are not returned as edges).
        """
        if self._edges_length_cache is None:
            n = None
            if self._kind != 'hic':
                try:
                    n = int(self._file.attributes()['nnz'])
                except (KeyError, TypeError, ValueError):
                    n = None
            if n is None:
                n = sum(len(self._chromosome_pair_pixels(c1, c2)[0])
                        for c1, c2 in self._chromosome_pairs())
            self._edges_length_cache = n
        return self._edges_length_cache

    def _edges_getitem(self, item, *args, **kwargs):
        """
        Bracket access to edges, using region keys as in
        :func:`~fanc.matrix.RegionPairsContainer.edges` (same semantics as
        native FAN-C matrices).

        :code:`edges[i, j]` returns the edge between regions i and j,
        :code:`edges[i]` the first edge of region i, and any other key a list
        of the selected edges.
        """
        result = list(self.edges(item))
        if isinstance(item, tuple) and len(item) == 2 and _is_index(item[0]) and _is_index(item[1]):
            return result[0]
        if _is_index(item):
            return result[0]
        return result

    # ------------------------------------------------------------------
    # mappability, marginals and expected values
    # ------------------------------------------------------------------

    def _contact_sums(self, norm=True):
        """
        Sums of all (normalised) pixel weights in one vectorised pass over the file.

        :return: dict with the same entries as
                 :func:`~fanc.matrix.RegionMatrixContainer._expected_value_sums`,
                 plus 'has_contacts' (regions with at least one raw contact)
        """
        n = len(self._bin_starts)
        bias = self._bias if norm else np.ones(n)

        chromosome_max_distance = {c: end - start for c, (start, end) in self._chromosome_bin_ranges.items()}
        max_distance = max(chromosome_max_distance.values()) if chromosome_max_distance else 0
        chromosome_intra_sums = {c: np.zeros(d) for c, d in chromosome_max_distance.items()}
        intra_sums = np.zeros(max_distance)
        inter_sums = 0.
        marginals = np.zeros(n)
        valid = np.zeros(n, dtype=bool)
        has_contacts = np.zeros(n, dtype=bool)

        for chromosome1, chromosome2 in self._chromosome_pairs():
            sources, sinks, counts = self._chromosome_pair_pixels(chromosome1, chromosome2)
            if len(sources) == 0:
                continue
            weights = counts * bias[sources] * bias[sinks]

            marginals += np.bincount(sources, weights=weights, minlength=n)
            off_diagonal = sources != sinks
            marginals += np.bincount(sinks[off_diagonal], weights=weights[off_diagonal], minlength=n)

            nonzero = weights != 0
            valid[sources[nonzero]] = True
            valid[sinks[nonzero]] = True
            raw_nonzero = counts != 0
            has_contacts[sources[raw_nonzero]] = True
            has_contacts[sinks[raw_nonzero]] = True

            if chromosome1 == chromosome2:
                distances = sinks - sources
                s = np.bincount(distances, weights=weights, minlength=chromosome_max_distance[chromosome1])
                chromosome_intra_sums[chromosome1] += s
                intra_sums[:len(s)] += s
            else:
                inter_sums += weights.sum()

        return dict(intra_sums=intra_sums.tolist(),
                    chromosome_intra_sums={c: s.tolist() for c, s in chromosome_intra_sums.items()},
                    inter_sums=float(inter_sums), marginals=marginals.tolist(),
                    valid=valid.tolist(), max_distance=max_distance,
                    chromosome_max_distance=chromosome_max_distance,
                    has_contacts=has_contacts)

    def mappable(self, region=None):
        """
        Mappability of each region.

        With a normalisation, regions are mappable if they have a valid
        balancing weight. Without normalisation ('NONE'), regions are mappable
        if they have at least one contact.

        :param region: (optional) only return the mappability of regions
                       overlapping this region
        :return: boolean numpy array
        """
        if self._mappability is None:
            if self._normalisation != 'NONE':
                self._mappability = self._valid.copy()
            else:
                self._mappability = np.asarray(self._contact_sums(norm=False)['has_contacts'])

        if region is None:
            return self._mappability.copy()
        start, end = self._region_ix_range(region)
        return self._mappability[start:end].copy()

    def expected_values_and_marginals(self, selected_chromosome=None, norm=True,
                                      *args, **kwargs):
        """
        Expected values and marginals, see
        :func:`~fanc.matrix.RegionMatrixContainer.expected_values_and_marginals`.

        Calculated in a single vectorised pass over the file and cached.
        """
        norm = bool(norm)
        if norm not in self._expected_cache:
            sums = self._contact_sums(norm=norm)
            intra_expected, chromosome_intra_expected, inter_expected = self._expected_values_from_sums(sums)
            self._expected_cache[norm] = (intra_expected, chromosome_intra_expected,
                                          inter_expected, sums['marginals'], sums['valid'])
        else:
            logger.debug("Using cached expected values")

        intra_expected, chromosome_intra_expected, inter_expected, marginals, valid = self._expected_cache[norm]
        if selected_chromosome is not None:
            return chromosome_intra_expected[selected_chromosome], marginals, valid
        return intra_expected, chromosome_intra_expected, inter_expected, marginals, valid
