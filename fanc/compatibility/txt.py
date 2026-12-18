"""
Import of Hi-C matrices from text (and NumPy) files, used by
``fanc from-txt``.

Contacts can be given in sparse format (one ``<bin1> <bin2> <weight>``
line per contact) or as a square, symmetric matrix (text or ``.npy``).
Regions are read from a BED file (0-based starts, as in the BED
specification), optionally with a 4th column of bin names that the sparse
contact file refers to (e.g. HiC-Pro ``_abs.bed`` files).
"""
import logging

import genomic_regions as gr
import numpy as np

logger = logging.getLogger(__name__)

_NPY_MAGIC = b'\x93NUMPY'


def _data_lines(file_name, sep=None):
    """Fields of all lines that are not empty or comments ('#')."""
    with open(file_name, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            yield line.split(sep)


def _is_int(value):
    try:
        int(value)
    except ValueError:
        return False
    return True


def _detect_format(contacts_file_name, sep=None, ix_converter=None):
    for fields in _data_lines(contacts_file_name, sep=sep):
        if len(fields) != 3:
            return 'square'
        if ix_converter is not None:
            return 'sparse' if fields[0] in ix_converter and fields[1] in ix_converter else 'square'
        return 'sparse' if _is_int(fields[0]) and _is_int(fields[1]) else 'square'
    return 'sparse'  # empty file


def _square_contacts(m):
    m = np.asarray(m, dtype=float)
    if m.ndim != 2 or m.shape[0] != m.shape[1]:
        raise ValueError("Matrix must be square, but has shape {}".format(m.shape))
    if not np.allclose(m, m.T, equal_nan=True):
        raise ValueError("Matrix must be symmetric")
    rows, cols = np.nonzero(np.triu(np.where(np.isfinite(m), m, 0)))
    for i, j in zip(rows.tolist(), cols.tolist()):
        yield i, j, float(m[i, j])


def load_contacts(contacts_file_name, sep=None, ix_converter=None, matrix_format=None):
    """
    Read contacts from a sparse or square matrix file.

    Formats:

    - ``sparse``: one contact per line, ``<bin1><sep><bin2><sep><weight>``.
      Bins are 0-based region indices, or region names if ix_converter is
      given. Each region pair must occur only once (lower triangle entries
      are flipped to the upper triangle).
    - ``square``: a square, symmetric matrix as text (one row per line) or
      NumPy ``.npy`` file. Only the upper triangle is used; zero and
      non-finite entries are not contacts.

    Empty lines and lines starting with '#' are ignored.

    :param contacts_file_name: Path to the contacts file
    :param sep: Field separator (default: any whitespace)
    :param ix_converter: dict mapping bin names to region indices (sparse format)
    :param matrix_format: 'sparse', 'square', or None to detect the format:
                          lines with three fields whose first two fields are
                          integers (or names in ix_converter) are sparse.
                          .npy files are always square.
    :return: iterator over (source, sink, weight) tuples with source <= sink
    """
    with open(contacts_file_name, 'rb') as f:
        is_npy = f.read(len(_NPY_MAGIC)) == _NPY_MAGIC
    if is_npy:
        for contact in _square_contacts(np.load(contacts_file_name, allow_pickle=False)):
            yield contact
        return

    if matrix_format is None:
        matrix_format = _detect_format(contacts_file_name, sep=sep, ix_converter=ix_converter)
    if matrix_format == 'square':
        rows = [[float(x) for x in fields] for fields in _data_lines(contacts_file_name, sep=sep)]
        if len(rows) == 0:
            return
        if len({len(row) for row in rows}) > 1:
            raise ValueError("Rows of the square matrix in {} have different "
                             "lengths".format(contacts_file_name))
        for contact in _square_contacts(rows):
            yield contact
    elif matrix_format == 'sparse':
        for fields in _data_lines(contacts_file_name, sep=sep):
            if len(fields) < 3:
                raise ValueError("Sparse contact lines must have three fields "
                                 "(<bin1> <bin2> <weight>): {}".format(fields))
            if ix_converter is None:
                source, sink = int(fields[0]), int(fields[1])
            else:
                source, sink = ix_converter[fields[0]], ix_converter[fields[1]]
            if sink < source:
                source, sink = sink, source
            yield source, sink, float(fields[2])
    else:
        raise ValueError("Unknown matrix format '{}' (use 'sparse' or "
                         "'square')".format(matrix_format))


def load_regions(file_name, sep=None):
    """
    Read regions from a BED file.

    BED starts are 0-based; the returned regions are 1-based and closed
    (FAN-C convention). Empty lines, comments ('#') and 'track'/'browser'
    lines are ignored. If the BED file has a 4th (name) column, a dict
    mapping names to region indices is returned as well ('.' means no
    name).

    :param file_name: Path to the BED file
    :param sep: Field separator (default: any whitespace)
    :return: tuple (list of :class:`~genomic_regions.GenomicRegion`,
             dict name -> region index or None)
    """
    regions = []
    ix_converter = None
    with open(file_name, 'r') as f:
        for line in f:
            stripped = line.strip()
            if not stripped or stripped.startswith(('#', 'track', 'browser')):
                continue
            fields = stripped.split(sep)
            if len(fields) < 3:
                raise ValueError("BED lines must have at least three fields "
                                 "(<chromosome> <start> <end>): {}".format(stripped))
            ix = len(regions)
            if len(fields) > 3 and fields[3] != '.':  # HicPro
                if ix_converter is None:
                    ix_converter = dict()
                if fields[3] in ix_converter:
                    raise ValueError("Name column in region BED must "
                                     "only contain unique values! ({})".format(fields[3]))
                ix_converter[fields[3]] = ix
            regions.append(gr.GenomicRegion(chromosome=fields[0], start=int(fields[1]) + 1,
                                            end=int(fields[2]), ix=ix))
    return regions, ix_converter
