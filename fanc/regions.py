"""
Module for handling genomic regions such as chromosomes, bins, and restriction fragments.

The class :class:`~RegionsTable` is an implementation of the :class:`~RegionBased`
interface from the :mod:`genomic_regions` package. More details on how to use the
:class:`~genomic_regions.RegionBased` interface can be found in the :mod:`genomic_regions`
documentation, but here is an example to get you started:

.. code::

    import fanc
    rt = fanc.RegionsTable()

    # demo how to add regions
    regions = []
    for chromosome in ['chr1', 'chr2']:
        for start in range(1, 10000, 1000):
            r = fanc.GenomicRegion(chromosome=chromosome, start=start, end=start+999)
            regions.append(r)
    rt.add_regions(regions)

    # query regions on chromosome 1
    for r in rt.regions('chr1'):
        print(r)  # chr1:1-1000, chr1:1001-2000, ..., chr1:9001-10000

The class :class:`~Chromosome` holds chromosome information, specifically the
chromosome name in the reference genome, its length in base pairs, and its DNA
sequence. Multiple :class:`~Chromosome` objects can be grouped into a :class:`~Genome`,
which provides convenient access to its chromosomes and has useful functions for
in silico digestion and genome binning.

.. code::

    import fanc

    # create chromosomes
    chromosome1 = fanc.Chromosome(name='chr1', sequence='AAGTCCGTGCTGTCGATCATAGCTAGCTAGCTA')
    chromosome2 = fanc.Chromosome(name='chr2', sequence='GTGTCGATCAAATCGAAA')
    len(chromosome1)  # 33

    # create genome
    genome = fanc.Genome()
    genome.add_chromosome(chromosome1)
    genome.add_chromosome(chromosome2)

    # in silico digestion
    restriction_fragments = genome.get_regions('MboI')  # cuts before 'GATC'
    for r in restriction_fragments.regions:
        print(r)  # chr1:1-14, chr1:15-33, chr2:1-5, chr2:6-18

    # binning
    bins = genome.get_regions(10)  # bins of 10bp
    for r in bins.regions:
        print(r)  # chr1:1-10, chr1:11-20, chr1:21-30, chr1:31-33, chr2:1-10, chr2:11-18

    # load genome from file
    genome_from_file = Genome.from_string("hg19_chr18_19.fa")
    genome_from_file.chromosomes() # ['chr18', 'chr19']

"""

from __future__ import division, print_function

import copy
import numbers
import os.path
import gzip

import numpy as np
import tables as t
from Bio import SeqIO, Restriction, Seq
from genomic_regions import RegionBased, GenomicRegion, load as gr_load
from .general import FileGroup
from .tools.files import is_fasta_file
from .tools.general import create_col_index, str_to_int

try:
    from itertools import izip as zip
except ImportError:
    pass

from future.utils import string_types
from builtins import object
import logging
logger = logging.getLogger(__name__)


__all__ = ['Chromosome', 'Genome', 'RegionsTable', 'LazyGenomicRegion', 'genome_regions']


def _restriction_enzyme(name):
    """
    The Biopython restriction enzyme with this name, or None if there is none.
    """
    if not isinstance(name, string_types):
        return None
    enzyme = getattr(Restriction, name, None)
    if isinstance(enzyme, Restriction.Restriction.RestrictionType):
        return enzyme
    return None


def genome_regions(re_or_file, restriction_enzyme=None):
    """
    Obtain RE fragments or bins of equal size from a reference genome.

    :param re_or_file: Path to or :class:`~RegionBased` file with regions corresponding
                       to restriction fragments, or path to FASTA file with chromosomes
    :param restriction_enzyme: If the first argument is a FASTA file, you must
                               provide the name of a restriction enzyme here
                               for in silico genome digestion. You can also provide
                               an integer, in which case the genome will be binned into
                               regions of this size in bp.
    :return: :class:`~RegionsTable` of restriction fragments
    """
    if isinstance(re_or_file, RegionBased):
        return re_or_file

    logger.info("Getting regions")
    # a folder can only be a genome (FASTA files)
    is_folder = isinstance(re_or_file, str) and os.path.isdir(os.path.expanduser(re_or_file))
    if not is_folder:
        try:
            regions = gr_load(re_or_file)
            if isinstance(regions, RegionBased):
                return regions
        except (ValueError, TypeError):
            pass

    if restriction_enzyme is None:
        raise ValueError("Cannot calculate Hi-C regions. You must supply "
                         "either a restriction enzyme name or bin size")
    genome = Genome.from_string(re_or_file)
    regions = genome.get_regions(restriction_enzyme)
    genome.close()

    return regions


class Chromosome(object):
    """
    Chromosome data type.

    .. attribute:: name

        Name of the chromosome

    .. attribute:: length

        Length of the chromosome in base-pairs

    .. attribute:: sequence

        Base-pair sequence of DNA in the chromosome
    """

    def __init__(self, name=None, length=None, sequence=None):
        """
        Initialize chromosome

        :param name: Name of the chromosome
        :param length: Length of the chromosome in base-pairs
        :param sequence: Base-pair sequence of DNA in the chromosome
        """
        self.name = name.decode() if isinstance(name, bytes) else name
        self.length = length
        self.sequence = sequence.decode() if isinstance(sequence, bytes) else sequence
        if length is None and sequence is not None:
            self.length = len(sequence)

    def __repr__(self):
        return "Name: %s\nLength: %d\nSequence: %s" % (self.name if self.name else '',
                                                       self.length if self.length else -1,
                                                       self.sequence[:20] + "..." if self.sequence else '')

    def __len__(self):
        """
        Get length of the chromosome (0 if unknown).
        """
        return self.length if self.length is not None else 0

    def __getitem__(self, key):
        """
        Get object attributes by name
        """
        if key == 'name':
            return self.name
        if key == 'length':
            return self.length
        if key == 'sequence':
            return self.sequence

    @classmethod
    def from_fasta(cls, file_name, name=None, include_sequence=True):
        """
        Create a :class:`~Chromosome` from a FASTA file.

        This class method will load a FASTA file and convert it into
        a :class:`~Chromosome` object. If the FASTA file contains multiple
        sequences, the output will be a list of :class:`~Chromosome` objects.

        :param file_name: Path to the FASTA file
        :param name: Chromosome name. If None (default), will be read
                     from the FASTA file header. Can only be used for
                     FASTA files with a single sequence
        :param include_sequence: If True (default), stores the chromosome
                                 sequence in memory. Else, the sequence
                                 attribute will be set to None.
        :return: :class:`~Chromosome` if there is only a single FASTA
                 sequence in the file, list(:class:`~Chromosome`) if
                 there are multiple sequences.
        """
        open_ = gzip.open if file_name.endswith('.gz') or file_name.endswith('.gzip') else open

        with open_(file_name, 'rt') as fasta_file:
            fastas = SeqIO.parse(fasta_file, 'fasta')

            chromosomes = []
            for fasta in fastas:
                if include_sequence:
                    chromosome = cls(name if name else fasta.id, length=len(fasta),
                                     sequence=str(fasta.seq))
                else:
                    chromosome = cls(name if name else fasta.id, length=len(fasta))
                chromosomes.append(chromosome)

        if len(chromosomes) == 0:
            raise ValueError("File {} does not appear to be a FASTA file".format(file_name))
        if name is not None and len(chromosomes) > 1:
            raise ValueError("Cannot give the name {} to the {} sequences in {}".format(
                name, len(chromosomes), file_name))
        if len(chromosomes) == 1:
            return chromosomes[0]
        return chromosomes

    def get_restriction_sites(self, restriction_enzyme):
        """
        Find the restriction sites of a provided enzyme in this chromosome.

        Internally uses Biopython to find RE sites.

        :param restriction_enzyme: The name of the restriction enzyme
                                   (e.g. HindIII)
        :return: List of RE sites in base-pairs (1-based): the position of
                 the first base after each cut
        """
        logger.debug("Calculating RE sites")
        re = _restriction_enzyme(restriction_enzyme)
        if re is None:
            raise ValueError("restriction_enzyme string is not recognized: %s" % restriction_enzyme)

        return re.search(Seq.Seq(self.sequence))


class LazyGenomicRegion(GenomicRegion):
    """
    A :class:`~GenomicRegion` object with lazy attribute loading.

    This class is central to an efficient retrieval of regions from
    objects subclassing :class:`~RegionsTable`. Its handling should
    be mostly identical to :class:`~GenomicRegion`, but attributes
    will only be loaded on demand. Changes to attributes will change
    the underlying row in the HDF5 regions table if the auto_update
    parameter is set to True (default). Else you can manually call
    :func:`~LazyGenomicRegion.update`.
    """
    def __init__(self, row, ix=None, auto_update=True):
        """
        Initialise this LazyGenomicRegion.

        :param row: Pytables row from a :class:`~RegionsTable`
        :param ix: (optional) region index. Overrides "ix" set in row.
        :param auto_update: Write changed attribute data to underlying table
                            if True (default). If False, call
                            :func:`~LazyGenomicRegion.update` manually after
                            making changes.
        """
        self._row = row
        self._static_ix = ix
        self._auto_update = auto_update

    def __getattr__(self, item):
        if item in ('_row', '_static_ix', '_auto_update'):
            # not set yet: never read these from the row (avoids recursion)
            raise AttributeError("No such attribute: {}".format(item))
        try:
            value = self._row[item]
        except (KeyError, TypeError):  # no such column / no row
            raise AttributeError("No such attribute: {}".format(item))
        return value.decode() if isinstance(value, bytes) else value

    def __setattr__(self, key, value):
        if not key.startswith('_'):
            self._row[key] = value
            if self._auto_update:
                self._row.update()
        else:
            object.__setattr__(self, key, value)

    def update(self):
        self._row.update()

    @property
    def strand(self):
        """
        Strand this region is located on as int.

        :return: 1: forward strand, -1 reverse strand,
                 None: unknown.
        """
        try:
            strand = self._row["strand"]
        except (KeyError, TypeError):
            return None
        return int(strand) if strand != 0 else None

    @property
    def ix(self):
        """
        Region index.

        Location in underlying list of regions.
        """
        if self._static_ix is None:
            return self._row["ix"]
        return self._static_ix

    @property
    def attributes(self):
        """
        List of all attributes in this region.
        """
        return self._row.table.colnames


class RegionBasedWithBins(RegionBased):
    """
    Extension of :class:`~RegionBased` with support for genomic bins.

    Provides a few convenience functions for dealing with genomic bins.
    """
    def __init__(self):
        super(RegionBasedWithBins, self).__init__()

    def to_bed(self, file_name, subset=None, **kwargs):
        """
        Export regions as BED file.

        FAN-C regions are 1-based, so starts are converted to the 0-based
        BED convention.

        :param file_name: Path of file to write regions to
        :param subset: optional :class:`~GenomicRegion` or str to
                       write only regions overlapping this region
        :param kwargs: Passed to :func:`~fanc.tools.files.write_bed`
        """
        from .tools.files import write_bed
        return write_bed(file_name, self.regions(subset, lazy=True), **kwargs)

    def to_gff(self, file_name, subset=None, **kwargs):
        """
        Export regions as GFF file.

        :param file_name: Path of file to write regions to
        :param subset: optional :class:`~GenomicRegion` or str to
                       write only regions overlapping this region
        :param kwargs: Passed to :func:`~fanc.tools.files.write_gff`
        """
        from .tools.files import write_gff
        return write_gff(file_name, self.regions(subset, lazy=True), **kwargs)

    @property
    def chromosome_bins(self):
        """
        Returns a dictionary of chromosomes and the start
        and end index of the bins they cover.

        Returned list is range-compatible, i.e. chromosome
        bins [0,5] cover chromosomes 1, 2, 3, and 4, not 5.
        """
        return self._chromosome_bins()

    def _chromosome_bins(self, *args, **kwargs):
        chr_bins = {}
        for r in self.regions(*args, **kwargs):
            if chr_bins.get(r.chromosome) is None:
                chr_bins[r.chromosome] = [r.ix, r.ix + 1]
            else:
                chr_bins[r.chromosome][1] = r.ix + 1
        return chr_bins

    @property
    def bin_size(self):
        """
        Return the length of the first region in the dataset.

        Assumes all bins have equal size.

        :return: int
        """
        # Regions are closed intervals. Computed explicitly, because
        # GenomicRegion.__len__ returned end - start before genomic_regions 0.1.0
        region = self.regions[0]
        return int(region.end) - int(region.start) + 1

    def distance_to_bins(self, distance):
        """
        Convert base pairs to fraction of bins.

        :param distance: distance in base pairs
        :return: float, distance as fraction of bin size
        """
        bin_size = self.bin_size
        bin_distance = int(distance / bin_size)
        if distance % bin_size > 0:
            bin_distance += 1
        return bin_distance

    def bins_to_distance(self, bins):
        """
        Convert fraction of bins to base pairs

        :param bins: float, fraction of bins
        :return: int, base pairs
        """
        return int(self.bin_size * bins)

    def region_bins(self, *args, **kwargs):
        """
        Return slice of start and end indices spanned by a region.

        :param args: provide a :class:`~GenomicRegion` here to get
                     the slice of start and end bins of onlythis region.
                     To get the slice over all regions leave this blank.
        :return:
        """
        start_ix = None
        end_ix = None
        for i, r in enumerate(self.regions(*args, **kwargs)):
            ix = getattr(r, 'ix', i)
            if start_ix is None:
                start_ix = ix
            end_ix = ix + 1
        return slice(start_ix, end_ix, 1)


class RegionsTable(RegionBasedWithBins, FileGroup):
    """
    PyTables Table wrapper for storing genomic regions.

    This class is inherited by objects working with lists of genomic
    regions, such as equidistant bins along chromosomes in a genome
    (:class:`~fanc.hic.Hic`) or restriction fragments of genomic DNA
    (:class:`~fanc.pairs.ReadPairs`)

    Internally, each genomic region is encoded in a PyTables Table and
    the following region attributes are represented as table columns:
    ix, chromosome, start, end, and strand. To add additional region
    attributes, such as a score, use the "additional_fields" parameter
    of the __init__ method. This must be a dict where the keys are str
    and values are PyTables column descriptors, such as
    :class:`~tables.StringCol`. Example for adding a score field:

    .. code::

        import fanc
        import tables
        rt = fanc.RegionsTable(
                additional_fields={'score': tables.Float32Col()}
             )

    """

    _classid = 'REGIONSTABLE'

    class RegionDescription(t.IsDescription):
        """
        Description of a genomic region for PyTables Table
        """
        ix = t.Int32Col(pos=0)
        chromosome = t.StringCol(100, pos=1)
        start = t.Int64Col(pos=2)
        end = t.Int64Col(pos=3)
        strand = t.Int8Col(pos=4)
        _mask_ix = t.Int32Col(pos=5)

    class ChromosomeDescription(t.IsDescription):
        """
        Description of the chromosomes in this object.
        """
        ix = t.Int32Col(pos=0)
        name = t.StringCol(100, pos=1)
        start_bin = t.Int32Col(pos=2)
        end_bin = t.Int32Col(pos=3)
        size = t.Int64Col(pos=4)

    # columns of RegionDescription, which are not passed as extra region attributes
    _region_description_fields = frozenset(RegionDescription.columns.keys())

    def __init__(self, file_name=None, mode='a', tmpdir=None,
                 additional_fields=None, _table_name_regions='regions'):
        """
        Initialize region table.

        :param file_name: Path to file or None for in-memory file
        :param mode: File mode. Defaults to 'a' (append). Use 'r' for read-only
                     access, and 'w' for write mode that will overwrite any
                     previous file content.
        :param tmpdir: If True, will copy an existing or create a new file to a
                       temporary directory. You can also pass the path to a folder
                       here directly. The file is copied to the location given by
                       file_name when calling :func:`~RegionsTable.close`
        :param additional_fields: Dictionary of additional columns to be appended
                                  to the PyTables table holding the genomic regions.
                                  By default, the columns are: ix, chromosome, start,
                                  end, strand, and _mask_ix. This must be a dict
                                  where the keys are str and values are PyTables
                                  column descriptors
        :param _table_name_regions: (Internal) name of the HDF5
                                    node that stores data for this
                                    object
        """
        self._regions_dirty = False

        file_exists = False
        if file_name is not None and os.path.exists(os.path.expanduser(file_name)):
            file_exists = True

        FileGroup.__init__(self, _table_name_regions, file_name, mode=mode, tmpdir=tmpdir)

        if file_exists and mode != 'w':
            self._regions = self._group.regions
            try:
                self._chromosomes_info = self._group.chromosomes
            except t.NoSuchNodeError:
                self._chromosomes_info = None
        else:
            # column positions are assigned below: work on copies of the definitions
            basic_fields = dict()
            hidden_fields = dict()
            for field, description in RegionsTable.RegionDescription.columns.items():
                if field.startswith('_'):
                    hidden_fields[field] = copy.copy(description)
                else:
                    basic_fields[field] = copy.copy(description)

            current = len(basic_fields)
            if additional_fields is not None:
                if (not isinstance(additional_fields, dict) and
                        issubclass(additional_fields, t.IsDescription)):
                    # IsDescription subclass case
                    additional_fields = additional_fields.columns
                additional_fields = {key: copy.copy(value) for key, value in additional_fields.items()}

                # add additional user-defined fields
                for key, value in sorted(additional_fields.items(),
                                         key=lambda x: x[1]._v_pos if x[1]._v_pos is not None else 1):
                    if key not in basic_fields:
                        value._v_pos = current
                        current += 1
                        basic_fields[key] = value
            # add hidden fields
            for key, value in sorted(hidden_fields.items(),
                                     key=lambda x: x[1]._v_pos if x[1]._v_pos is not None else 1):
                value._v_pos = current
                current += 1
                basic_fields[key] = value

            self._regions = t.Table(self._group, 'regions', basic_fields, expectedrows=1000000)
            self._chromosomes_info = t.Table(self._group, 'chromosomes',
                                             RegionsTable.ChromosomeDescription,
                                             expectedrows=100)

            # create indexes
            create_col_index(self._regions.cols.ix)
            create_col_index(self._regions.cols.start)
            create_col_index(self._regions.cols.end)

        self._max_region_ix = None

    def _update_chromosomes_info(self):
        try:
            self._chromosomes_info = self._group.chromosomes
        except t.NoSuchNodeError:
            try:
                self._chromosomes_info = t.Table(self._group, 'chromosomes',
                                                 RegionsTable.ChromosomeDescription,
                                                 expectedrows=100)
            except (t.FileModeError, t.HDF5ExtError):
                self._chromosomes_info = None

        if self._chromosomes_info is not None:
            try:
                self._chromosomes_info.remove_rows(0)
                self._chromosomes_info.flush()
            except t.HDF5ExtError:
                logger.error("File not open for writing, cannot update chromosome table!")
                return

            chromosomes_info = []
            seen = set()
            for row in self._regions.iterrows():
                if len(chromosomes_info) == 0 or row['chromosome'] != chromosomes_info[-1][1]:
                    if row['chromosome'] in seen:
                        raise ValueError("The regions of chromosome {} are not consecutive: regions "
                                         "must be grouped by chromosome".format(row['chromosome'].decode()))
                    seen.add(row['chromosome'])
                    chromosomes_info.append([len(chromosomes_info), row['chromosome'],
                                             row['ix'], row['ix'], row['end']])
                else:
                    chromosomes_info[-1][3] = row['ix']
                    chromosomes_info[-1][4] = row['end']

            row = self._chromosomes_info.row
            for info in chromosomes_info:
                row['ix'] = info[0]
                row['name'] = info[1]
                row['start_bin'] = info[2]
                row['end_bin'] = info[3]
                row['size'] = info[4]
                row.append()
            self._chromosomes_info.flush()

    def _flush_regions(self):
        """
        Write buffered regions to PyTables Table.
        """
        if self._regions_dirty:
            self._regions.flush()
            # not dirty before updating the chromosome information, which may raise
            # an error for invalid regions (the file must still be closable)
            self._regions_dirty = False
            self._update_chromosomes_info()

    def flush(self):
        """
        Write buffered data to file.
        """
        self._flush_regions()

    def _add_region(self, region, preserve_attributes=True, *args, **kwargs):
        """
        Basic function to add a region to this object.

        :param region: :class:`~GenomicRegion`
        :param preserve_attributes: If True, will attempt to copy all region
                                    attributes to this region table. If False,
                                    will only use chromosome, start, end, and
                                    strand
        :param args: Currently not used
        :param kwargs: Currently not used
        :return: Region index of the added region.
        """
        self._regions_dirty = True
        if self._max_region_ix is None:
            self._max_region_ix = len(self._regions) - 1
        ix = self._max_region_ix + 1

        # actually append
        row = self._regions.row
        row['ix'] = ix
        row['chromosome'] = region.chromosome
        row['start'] = region.start
        row['end'] = region.end
        if hasattr(region, 'strand') and region.strand is not None:
            row['strand'] = region.strand

        if preserve_attributes:
            for name in self._regions.colnames[5:]:
                if hasattr(region, name):
                    row[name] = getattr(region, name)

        row.append()

        # if ix > getattr(self.meta, 'max_region_ix', -1):
        #     self.meta['max_region_ix'] = ix
        self._max_region_ix += 1

        return ix

    def chromosomes(self):
        """
        List all chromosomes in this regions table.
        :return: list of chromosome names.
        """
        self._flush_regions()
        if self._chromosomes_info is not None:
            return [name.decode() for name in self._chromosomes_info.col("name")]

        chromosomes_set = set()
        chromosomes = []
        for region in self.regions(lazy=True):
            if region.chromosome not in chromosomes_set:
                chromosomes_set.add(region.chromosome)
                chromosomes.append(region.chromosome)
        return chromosomes

    @property
    def chromosome_lengths(self):
        self._flush_regions()
        if self._chromosomes_info is not None:
            # the end of the last region of each chromosome, read from the regions
            # table (older files store the size as 32 bit integer, which overflows)
            cr = {}
            for row in self._chromosomes_info.iterrows():
                cr[row['name'].decode()] = int(self._regions[row['end_bin']]['end'])
            return cr
        else:
            return super(RegionsTable, self).chromosome_lengths

    def _chromosome_bins(self, *args, **kwargs):
        self._flush_regions()
        if self._chromosomes_info is not None:
            cb = {}
            for row in self._chromosomes_info.iterrows():
                cb[row['name'].decode()] = [row['start_bin'], row['end_bin'] + 1]
            return cb
        else:
            return RegionBasedWithBins._chromosome_bins(self, *args, **kwargs)

    def add_regions(self, regions, *args, **kwargs):
        """
        Bulk insert multiple genomic regions.

        :param regions: List (or any iterator) with objects that
                        describe a genomic region. See
                        :class:`~RegionsTable.add_region` for options.
                        All regions of another :class:`~RegionsTable`
                        (the table itself or its :code:`regions`) are
                        copied column by column, which is much faster.
        """
        other = regions if isinstance(regions, RegionsTable) else getattr(regions, '_region_based', None)
        if isinstance(other, RegionsTable) and other is not self and len(args) <= 1 and \
                set(kwargs) <= {'preserve_attributes'}:
            preserve_attributes = args[0] if args else kwargs.get('preserve_attributes', True)
            if self._add_regions_from_table(other, preserve_attributes=preserve_attributes,
                                            lazy=getattr(regions, '_lazy', False)):
                return

        self._regions_dirty = True
        for i, region in enumerate(regions):
            self.add_region(region, *args, **kwargs)

        self._flush_regions()

    def _region_copy_columns(self, other, preserve_attributes, lazy=False):
        """
        Columns of this regions table that :func:`~RegionsTable._add_region`
        would fill from the regions of other (besides ix, chromosome, start,
        end and strand), or None if this cannot be done column by column.

        :param lazy: The regions of other would be iterated lazily
        """
        if type(self)._add_region is not RegionsTable._add_region or \
                type(self).add_region is not RegionBased.add_region or \
                type(other)._row_to_region is not RegionsTable._row_to_region or \
                type(other)._region_iter is not RegionsTable._region_iter:
            return None
        if not preserve_attributes or len(other._regions) == 0:
            return []

        # what add_region stores is a copy of each region: its attributes
        # are the same for every row of other (lazy regions copy all columns
        # of other, others all but the region description fields)
        sample = next(iter(other.regions(lazy=lazy))).copy()
        columns = []
        for name in self._regions.colnames[5:]:
            if not hasattr(sample, name):
                continue
            if name in other._regions.colnames and name not in ('ix', 'chromosome', 'start', 'end', 'strand'):
                columns.append(name)
            else:
                # filled from a GenomicRegion attribute of that name
                return None
        return columns

    def _add_regions_from_table(self, other, preserve_attributes=False, lazy=False, chunk_size=1000000):
        """
        Append all regions of another :class:`~RegionsTable` in one write.

        Same result as :code:`add_regions(list(other.regions), preserve_attributes=...)`:
        regions get consecutive indices after the existing ones; chromosome,
        start, end and (non-zero) strand are copied. With preserve_attributes,
        the other fields that both tables have (and the mask index) are
        copied as well; all other fields get their default values.

        :param other: :class:`~RegionsTable`
        :param preserve_attributes: Copy the fields both tables have
        :param lazy: Same result as adding :code:`other.regions(lazy=True)`
                     (lazy regions also carry the mask index)
        :param chunk_size: Number of regions copied at a time
        :return: False if the regions cannot be copied column by column
                 (nothing was added), True otherwise
        """
        columns = self._region_copy_columns(other, preserve_attributes, lazy=lazy)
        if columns is None:
            return False

        self._flush_regions()
        other._flush_regions()
        n = len(other._regions)
        offset = len(self._regions)

        for chunk_start in range(0, n, chunk_size):
            source = other._regions.read(chunk_start, min(n, chunk_start + chunk_size))
            rows = np.empty(len(source), dtype=self._regions.dtype)
            for name in rows.dtype.names:
                rows[name] = self._regions.coldflts[name]
            rows['ix'] = np.arange(offset + chunk_start, offset + chunk_start + len(source))
            for name in ('chromosome', 'start', 'end'):
                rows[name] = source[name]
            # strand 0 means "no strand": the field keeps its default
            stranded = source['strand'] != 0
            rows['strand'][stranded] = source['strand'][stranded]
            for name in columns:
                rows[name] = source[name]
            self._regions.append(rows)

        if n > 0:
            self._max_region_ix = offset + n - 1
        self._regions_dirty = True
        self._flush_regions()
        return True

    def region_data(self, key, value=None):
        """
        Retrieve or add vector-data to this object. If there is existing data in this
        object with the same name, it will be replaced

        :param key: Name of the data column
        :param value: vector with region-based data (one entry per region)
        """
        if key not in self._regions.colnames:
            raise KeyError("{} is unknown region attribute".format(key))

        self._flush_regions()
        if value is not None:
            if not hasattr(value, '__len__'):
                value = list(value)
            if len(value) != len(self._regions):
                raise ValueError("Number of values ({}) does not match number of "
                                 "regions ({})".format(len(value), len(self._regions)))
            for i, row in enumerate(self._regions):
                row[key] = value[i]
                row.update()
            self._flush_regions()

        return (row[key] for row in self._regions)

    def _get_region_ix(self, region):
        """
        Get index from other region properties (chromosome, start, end)
        """
        self._flush_regions()
        condition = "(start == region_start) & (end == region_end) & (chromosome == region_chromosome)"
        condvars = {'region_start': region.start, 'region_end': region.end,
                    'region_chromosome': region.chromosome.encode()}
        for res in self._regions.where(condition, condvars=condvars):
            return res["ix"]
        return None

    def _row_to_region(self, row, lazy_region=None):
        """
        Convert a PyTables row to :class:`~GenomicRegion`.

        :param row: PyTables row object
        :param lazy_region: (optional) :class:`~LazyGenomicRegion` that is
                            used for loading attributes.
        :return: :class:`~GenomicRegion` or :class:`~LazyGenomicRegion`
        """
        if lazy_region is not None:
            lazy_region._row = row
            return lazy_region

        kwargs = {}
        for name in self._regions.colnames:
            if name not in RegionsTable._region_description_fields:
                value = row[name]
                value = value.decode() if isinstance(value, bytes) else value
                kwargs[name] = value

        try:
            mask_ix = row['_mask_ix']
        except (KeyError, ValueError):
            mask_ix = 0

        strand = int(row["strand"])
        return GenomicRegion(chromosome=row["chromosome"].decode(), start=row["start"],
                             end=row["end"], ix=row["ix"], strand=strand if strand != 0 else None,
                             _mask_ix=mask_ix, **kwargs)

    def _region_iter(self, lazy=False, auto_update=True, *args, **kwargs):
        """
        Iterate over all genomic regions.
        """
        self._flush_regions()
        if lazy:
            lazy_region = LazyGenomicRegion(row=None, auto_update=auto_update)
        else:
            lazy_region = None

        for row in self._regions:
            yield self._row_to_region(row, lazy_region=lazy_region)

    def _region_subset(self, region, lazy=False, auto_update=True, *args, **kwargs):
        """
        Iterate over a range of genomic regions.
        """
        self._flush_regions()
        if lazy:
            lazy_region = LazyGenomicRegion(row=None, auto_update=auto_update)
        else:
            lazy_region = None

        for row in self._subset_rows(region):
            sub_region = self._row_to_region(row, lazy_region=lazy_region)
            yield sub_region

    def _get_regions(self, key, *args, **kwargs):
        """
        Get specific regions by key.
        """
        self._flush_regions()
        res = self._regions[key]

        if isinstance(res, np.ndarray):
            regions = []
            for region in res:
                regions.append(self._row_to_region(region))
            return regions
        else:
            return self._row_to_region(res)

    def _region_len(self):
        """
        Get the number of regions in this object.
        """
        self._flush_regions()
        return len(self._regions)

    def _subset_rows(self, key):
        """
        Iterate over the rows of regions overlapping the specified region(s).

        :param key: A :class:`~GenomicRegion` object or region string,
                    or a list of the former
        :return: Iterator over the specified subset of regions
        """
        if isinstance(key, (string_types, GenomicRegion)):
            keys = [key]
        else:
            keys = key

        for k in keys:
            if isinstance(k, string_types):
                k = GenomicRegion.from_string(k)

            conditions = []
            condvars = {}
            if k.chromosome is not None:
                conditions.append("(chromosome == query_chromosome)")
                condvars['query_chromosome'] = k.chromosome.encode()
            if k.end is not None:
                conditions.append("(start <= query_end)")
                condvars['query_end'] = k.end
            if k.start is not None:
                conditions.append("(end >= query_start)")
                condvars['query_start'] = k.start

            if len(conditions) == 0:
                for row in self._regions:
                    yield row
            else:
                for row in self._regions.where(" & ".join(conditions), condvars=condvars):
                    yield row


class Genome(FileGroup):
    """
    Class representing a collection of chromosomes.

    Provides some convenience batch
    methods that call :class:`~Chromosome` methods for every
    chromosome in this object.
    """

    _classid = 'GENOME'

    class ChromosomeDefinition(t.IsDescription):
        name = t.StringCol(255, pos=0)
        length = t.Int64Col(pos=1)

    def __init__(self, file_name=None, chromosomes=None, mode='a', tmpdir=None,
                 _table_name_chromosomes='chromosomes'):
        """
        Build :class:`~Genome` from a list of chromosomes or load
        previously saved object.

        :param file_name: Path of the file to load or to save to.
        :param chromosomes: List of chromosomes to load into this
                            object.
        """
        FileGroup.__init__(self, _table_name_chromosomes, file_name, mode=mode, tmpdir=tmpdir)

        # check if this is an existing regions file
        try:
            self._sequences = self._group.sequences
        except t.NoSuchNodeError:
            self._sequences = self.file.create_vlarray(self._group, 'sequences', t.VLStringAtom())

        try:
            self._chromosome_table = self._group.chromosomes
        except t.NoSuchNodeError:
            try:
                self._chromosome_table = self.file.create_table(self._group, 'chromosomes',
                                                                Genome.ChromosomeDefinition)
            except t.FileModeError:
                self._chromosome_table = None
                pass

        if chromosomes is not None:
            if isinstance(chromosomes, Chromosome):
                chromosomes = [chromosomes]

            for chromosome in chromosomes:
                self.add_chromosome(chromosome)

    def chromosomes(self):
        """
        Get list of chromosomes in this object
        """
        return self._names

    @property
    def _names(self):
        if self._chromosome_table is None:
            try:
                return self.meta['chromosome_names']
            except KeyError:
                return []
        else:
            return [row['name'].decode() if isinstance(row['name'], bytes) else row['name']
                    for row in self._chromosome_table]

    @property
    def _lengths(self):
        if self._chromosome_table is None:
            try:
                return self.meta['chromosome_lengths']
            except KeyError:
                return []
        else:
            return [row['length'] for row in self._chromosome_table]

    @classmethod
    def from_folder(cls, folder_name, file_name=None, exclude=None,
                    include_sequence=True, tmpdir=None):
        """
        Load every FASTA file from a folder as a chromosome.

        :param folder_name: Path to the folder to load
        :param file_name: File to save Genome object to
        :param exclude: List or set of chromosome names that
                        should NOT be loaded
        :param include_sequence: If True, will save the
                                 chromosome sequences in the
                                 Genome object
        """
        chromosomes = []
        folder_name = os.path.expanduser(folder_name)
        for f in os.listdir(folder_name):
            try:
                file_chromosomes = Chromosome.from_fasta(folder_name + "/" + f,
                                                         include_sequence=include_sequence)
            except (ValueError, IOError):
                continue

            # a FASTA file can hold several chromosomes
            if isinstance(file_chromosomes, Chromosome):
                file_chromosomes = [file_chromosomes]
            for chromosome in file_chromosomes:
                if exclude is not None and chromosome.name in exclude:
                    continue
                logger.info("Adding chromosome %s" % chromosome.name)
                chromosomes.append(chromosome)

        return cls(chromosomes=chromosomes, file_name=file_name, tmpdir=tmpdir)

    @classmethod
    def from_string(cls, genome_string, file_name=None, tmpdir=None, mode='a'):
        """
        Convenience function to load a :class:`~Genome` from a string.

        :param genome_string: Path to FASTA file, path to folder with
                              FASTA files, comma-separated list of
                              paths to FASTA files, path to HDF5 file
        :param file_name: Path to save file
        :return: A :class:`~Genome` object
        """
        # case 1: FASTA file = Chromosome
        if is_fasta_file(genome_string):
            chromosomes = Chromosome.from_fasta(genome_string)
            genome = cls(chromosomes=chromosomes, file_name=file_name, tmpdir=tmpdir)
        # case 2: Folder with FASTA files
        elif os.path.isdir(genome_string):
            genome = cls.from_folder(genome_string, file_name=file_name, tmpdir=tmpdir)
        # case 3: path to HDF5 file
        elif os.path.isfile(genome_string):
            genome = cls(genome_string, tmpdir=tmpdir, mode=mode)
        # case 4: List of FASTA files
        else:
            chromosome_files = genome_string.split(',')
            chromosomes = []
            for chromosome_file in chromosome_files:
                file_chromosomes = Chromosome.from_fasta(os.path.expanduser(chromosome_file))
                if isinstance(file_chromosomes, Chromosome):
                    chromosomes.append(file_chromosomes)
                else:
                    chromosomes += file_chromosomes
            genome = cls(chromosomes=chromosomes, file_name=file_name, tmpdir=tmpdir)

        return genome

    def __getitem__(self, key):
        """
        Get Genome table subsets.

        If the result is one or more rows, they will be converted to
        :class:`~Chromosome` objects, if the result is a column, it
        will be returned without conversion.
        """
        names = self._names
        lengths = self._lengths

        def chromosome(i):
            if isinstance(i, string_types):
                i = names.index(i)
            i = int(i)
            return Chromosome(name=names[i], length=lengths[i], sequence=self._sequences[i])

        if isinstance(key, (string_types, numbers.Integral)):
            return chromosome(key)
        elif isinstance(key, slice):
            return [chromosome(i) for i in range(*key.indices(len(names)))]
        else:
            return [chromosome(i) for i in key]

    def __len__(self):
        return len(self._names)

    def __iter__(self):
        """
        Get iterator over :class:`~Chromosome` objects.
        """
        this = self

        class Iter(object):
            def __init__(self):
                self.current = 0

            def __iter__(self):
                self.current = 0
                return self

            def __next__(self):
                if self.current >= len(this):
                    raise StopIteration
                self.current += 1
                return this[self.current - 1]

        return Iter()

    def add_chromosome(self, chromosome):
        """
        Add a :class:`~Chromosome` to this object.

        Will choose suitable defaults for missing attributes.

        :param chromosome: :class:`~Chromosome` object or similar
                           object with name, length and sequence attributes
        """
        i = len(self._names)

        n = str(i)
        if chromosome.name is not None:
            n = chromosome.name

        l = 0
        if chromosome.length is not None:
            l = chromosome.length

        s = ''
        if chromosome.sequence is not None:
            s = chromosome.sequence
            if l == 0:
                l = len(s)

        self._chromosome_table.row['name'] = n
        self._chromosome_table.row['length'] = l
        self._chromosome_table.row.append()

        # self._names = self._names + [n]
        # self._lengths = self._lengths + [l]
        self._sequences.append(s.encode('utf-8'))
        self._sequences.flush()
        self._chromosome_table.flush()

    def get_regions(self, split, file_name=None, chromosomes=None):
        """
        Extract genomic regions from genome.

        Provides two options:

        - Splits chromosomes at restriction sites if the split
          parameter is the name of a restriction enzyme.

        - Splits chromosomes at equi-distant points if split
          is an integer

        :param split: Name of a restriction enzyme or positive
                      integer
        :param file_name: Name of a file if the result of this
                          method should be saved to file
        :param chromosomes: List of chromosome names to include. Default: all
        :return: :class:`~GenomicRegions`
        """
        if isinstance(split, (string_types, numbers.Integral)):
            splits = [split]
        elif isinstance(split, (list, tuple)):
            splits = split
        else:
            raise ValueError("split argument {} not supported".format(split))

        for s in splits:
            if not isinstance(s, (string_types, numbers.Integral)):
                raise ValueError("split argument {} not supported".format(s))

        regions = RegionsTable(file_name=file_name, mode='w')

        region_list = []
        for chromosome in self:
            if chromosomes is not None and chromosome.name not in chromosomes:
                continue
            # region end positions
            split_locations = []
            for split in splits:
                if _restriction_enzyme(split) is not None:
                    if not chromosome.sequence:
                        raise ValueError("Chromosome {} has no sequence, cannot find {} "
                                         "restriction sites".format(chromosome.name, split))
                    # sites are the first base after each cut: fragments end before it
                    split_locations += [site - 1 for site in chromosome.get_restriction_sites(split)]
                else:
                    try:
                        split = str_to_int(split)
                    except ValueError:
                        raise ValueError("split argument {} is neither a restriction enzyme "
                                         "nor a bin size".format(split))
                    for i in range(split, len(chromosome) - 1, split):
                        split_locations.append(i)

            split_locations = sorted(set(i for i in split_locations if 0 < i < len(chromosome)))

            for i in range(0, len(split_locations)):
                if i == 0:
                    region = GenomicRegion(start=1, end=int(split_locations[i]), chromosome=chromosome.name)
                else:
                    region = GenomicRegion(start=int(split_locations[i - 1] + 1),
                                           end=int(split_locations[i]), chromosome=chromosome.name)

                region_list.append(region)

            # add last node
            if len(split_locations) > 0:
                region = GenomicRegion(start=int(split_locations[len(split_locations) - 1] + 1),
                                       end=int(chromosome.length), chromosome=chromosome.name)
            else:
                region = GenomicRegion(start=1, end=int(chromosome.length), chromosome=chromosome.name)
            region_list.append(region)

        regions.add_regions(region_list)

        return regions

    def sub_sequence(self, chromosome, start=None, end=None):
        """
        Extract the chromosome DNA sequence between start and end.

        :param chromosome: Name of chromosome
        :param start: start position in bp (1-based, inclusive). If only start is
                      given, a single base is returned
        :param end: end position in bp (1-based, inclusive). If only end is given,
                    the sequence starts at the beginning of the chromosome
        :return: str
        """
        if start is not None or end is not None:
            selection_region = GenomicRegion(chromosome=chromosome, start=start if start is not None else 1,
                                             end=end)
        elif isinstance(chromosome, GenomicRegion):
            selection_region = chromosome
        else:
            selection_region = GenomicRegion.from_string(chromosome)

        res_chromosome = self[selection_region.chromosome]
        if selection_region.start is None:
            return res_chromosome.sequence
        return res_chromosome.sequence[selection_region.start - 1:selection_region.end]


class _LazyTableRegions(object):
    """
    All regions of a :class:`~RegionsTable`, iterated lazily, which
    :func:`~RegionsTable.add_regions` copies column by column.
    """
    _lazy = True

    def __init__(self, regions_table):
        self._region_based = regions_table

    def __len__(self):
        return len(self._region_based.regions)

    def __iter__(self):
        return self._region_based.regions(lazy=True)


def all_regions(region_based):
    """
    All regions of an object, iterated lazily, as an argument for
    :func:`~RegionsTable.add_regions`.

    Same result as :code:`region_based.regions(lazy=True)`, but the regions of
    a :class:`~RegionsTable` are copied column by column.
    """
    if isinstance(region_based, RegionsTable):
        return _LazyTableRegions(region_based)
    return region_based.regions(lazy=True)
