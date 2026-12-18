"""



"""

import copy
import inspect
import logging
import numbers
import os
import warnings
from bisect import bisect_right
from collections import defaultdict, ChainMap

import intervaltree
import numpy as np
import tables
from future.utils import string_types

from genomic_regions import RegionBased, GenomicRegion
from .config import config
from .general import Maskable, MaskedTable
from .regions import LazyGenomicRegion, RegionsTable, RegionBasedWithBins, all_regions
from .tools.general import RareUpdateProgressBar, create_col_index, range_overlap, str_to_int
from .tools.load import load

logger = logging.getLogger(__name__)


def mappable_pairs_by_distance(mappable):
    """
    Number of region pairs in which both regions are mappable, by distance.

    :param mappable: boolean vector, one entry per region of a chromosome
    :return: float array c with c[k] = number of regions i with both i and
             i + k mappable, for k = 0 .. len(mappable) - 1
    """
    m = np.asarray(mappable).astype(bool).astype(np.float64)
    d = len(m)
    if d == 0:
        return np.zeros(0)
    if d <= 2048:
        counts = np.correlate(m, m, mode='full')[d - 1:]
    else:
        # autocorrelation by FFT; the counts are integers far below the
        # float64 precision, so rounding gives them exactly
        n = 1 << int(np.ceil(np.log2(2 * d)))
        f = np.fft.rfft(m, n)
        counts = np.rint(np.fft.irfft(f * np.conj(f), n)[:d])
    return counts + 0.0  # no negative zeros


def _is_index(key):
    """True for a single integer index (including numpy integers), not for bool."""
    return isinstance(key, numbers.Integral) and not isinstance(key, (bool, np.bool_))


class Edge(object):
    """
    A contact / an Edge between two genomic regions.

    .. attribute:: source

        The index of the "source" genomic region. By convention,
        source <= sink.

    .. attribute:: sink

        The index of the "sink" genomic region.

    .. attribute:: bias

        Bias factor obtained via normalisation of the Hi-C matrix

    .. attribute:: source_node

        The first :class:`~fanc.GenomicRegion` in this contact

    .. attribute:: sink_node

        The second :class:`~fanc.GenomicRegion` in this contact
    """
    def __init__(self, source, sink, _weight_field='weight', **kwargs):
        """
        :param source: The index of the "source" genomic region
                       or :class:`~fanc.GenomicRegion` object.
        :param sink: The index of the "sink" genomic region
                     or :class:`~fanc.GenomicRegion` object.
        :param kwargs: Other key, value pairs to be stored as
                       :class:`~Edge` attributes
        """
        object.__setattr__(self, '_source', source)
        object.__setattr__(self, '_sink', sink)
        object.__setattr__(self, 'bias', 1.)
        object.__setattr__(self, 'expected', None)
        object.__setattr__(self, '_weight_field', _weight_field)
        object.__setattr__(self, '_weight', None)

        for key, value in kwargs.items():
            setattr(self, key, value)

    def __getattr__(self, item):
        if item == '_weight_field' or item != self._weight_field:
            return object.__getattribute__(self, item)

        weight = object.__getattribute__(self, '_weight')
        if weight is None:
            raise AttributeError("Edge has no {}".format(item))

        if self.expected is None:
            return weight * self.bias
        else:
            return (weight * self.bias) / self.expected

    def __setattr__(self, key, value):
        if key == object.__getattribute__(self, '_weight_field'):
            object.__setattr__(self, '_weight', value)
        else:
            object.__setattr__(self, key, value)

    def __getitem__(self, item):
        try:
            return getattr(self, item)
        except AttributeError:
            raise KeyError("No such key: {}".format(item))

    @property
    def source(self):
        try:
            return self._source.ix
        except AttributeError:
            return self._source

    @property
    def sink(self):
        try:
            return self._sink.ix
        except AttributeError:
            return self._sink

    @property
    def source_node(self):
        if isinstance(self._source, GenomicRegion):
            return self._source
        raise ValueError("Source not not provided during object initialization!")

    @source_node.setter
    def source_node(self, value):
        self._source = value

    @property
    def source_region(self):
        return self.source_node

    @property
    def sink_node(self):
        if isinstance(self._sink, GenomicRegion):
            return self._sink
        raise ValueError("Sink not not provided during object initialization!")

    @sink_node.setter
    def sink_node(self, value):
        self._sink = value

    @property
    def sink_region(self):
        return self.sink_node

    def __repr__(self):
        base_info = "{}--{}".format(self.source, self.sink)
        for field in dir(self):
            if not field.startswith('_') and not field == 'source' and not field == 'sink':
                try:
                    value = getattr(self, field)
                    base_info += "; {}: {}".format(field, value)
                except ValueError:
                    pass
        return base_info


class LazyEdge(object):
    """
    An :class:`~Edge` equivalent supporting lazy loading.

    .. attribute:: source

        The index of the "source" genomic region. By convention,
        source <= sink.

    .. attribute:: sink

        The index of the "sink" genomic region.

    .. attribute:: bias

        Bias factor obtained via normalisation of the Hi-C matrix

    .. attribute:: source_node

        The first :class:`~fanc.GenomicRegion` in this contact

    .. attribute:: sink_node

        The second :class:`~fanc.GenomicRegion` in this contact
    """
    def __init__(self, row, regions_table=None, _weight_field='weight'):
        self._row = row
        self._regions_table = regions_table
        self.bias = 1.
        self.expected = None
        self._weight_field = _weight_field

    def __getattr__(self, item):
        try:
            return self._row[item]
        except KeyError:
            raise AttributeError("{} does not exist in edge".format(item))

    @property
    def weight(self):
        if self.expected is None:
            return self._row[self._weight_field] * self.bias
        else:
            return (self._row[self._weight_field] * self.bias) / self.expected

    @property
    def source_node(self):
        if self._regions_table is None:
            raise RuntimeError("Must set the _regions_table attribute before calling this method!")

        source_row = self._regions_table[self.source]
        return LazyGenomicRegion(source_row)

    @property
    def sink_node(self):
        if self._regions_table is None:
            raise RuntimeError("Must set the _regions_table attribute before calling this method!")

        sink_row = self._regions_table[self.sink]
        return LazyGenomicRegion(sink_row)

    @property
    def source_region(self):
        return self.source_node

    @property
    def sink_region(self):
        return self.sink_node

    def __repr__(self):
        return "<{}.{} for row {}>".format(self.__module__, self.__class__.__name__, self._row)


class MutableLazyEdge(LazyEdge):
    def __init__(self, row, regions_table=None, _weight_field='weight'):
        self.__dict__['_row'] = row
        self.__dict__['_regions_table'] = regions_table
        self.__dict__['bias'] = 1.
        self.__dict__['expected'] = None
        self.__dict__['_weight_field'] = _weight_field

    def __setattr__(self, key, value):
        if not key.startswith('_'):
            try:
                self._row[key] = value
                return
            except KeyError:
                pass
        object.__setattr__(self, key, value)

    def update(self):
        """
        Write changes to PyTables row to file.
        """
        self._row.update()


def as_edge(edge):
    """
    Convert input to :class:`~Edge`.

    :param edge: Can be :class:`~Edge`,
                 tuple or list of the form (source, sink, weight),
                 tuple of the form (:class:`~fanc.GenomicRegion`, :class:`~fanc.GenomicRegion`),
                 dict, or :class:`~Edge` equivalent
    :return: :class:`~Edge`
    """
    if isinstance(edge, Edge):
        return edge

    try:
        return Edge(**edge)
    except TypeError:
        pass

    if isinstance(edge, tuple) and len(edge) > 1 and \
            isinstance(edge[0], GenomicRegion) and isinstance(edge[1], GenomicRegion):
        try:
            source, sink = edge[0].ix, edge[1].ix
            weight = edge[2] if len(edge) > 2 else 1
            return Edge(source, sink, weight=weight)
        except AttributeError:
            pass

    try:
        source, sink = edge[0], edge[1]
        try:
            weight = edge[2]
        except IndexError:
            weight = 1

        return Edge(source, sink, weight=weight)
    except (TypeError, IndexError):
        pass

    try:
        weight = getattr(edge, 'weight', None)
        if weight is not None:
            return Edge(edge.source, edge.sink, weight=weight)
        return Edge(edge.source, edge.sink)
    except AttributeError:
        pass

    raise ValueError("{} of type {} not recognised as edge "
                     "/ contact!".format(edge, type(edge)))


class RegionPairsContainer(RegionBased):
    """
    Class representing pairs of genomic regions.

    This is the basic interface for all pair and matrix classes in this module.
    It inherits all methods from :class:`~genomic_regions.RegionBased`, and is
    therefore based on a list of genomic regions (:class:`~fanc.GenomicRegion`)
    representing the underlying genome. You can use the
    :func:`~genomic_regions.RegionBased.regions` method to access genomic regions
    in a intuitive fashion, for example:

    .. code ::

        for region in rpc.regions('chr1'):
            # do something with region
            print(region)

    For more details on region access, see the :code:`genomic_regions`
    documentation, on which this module is built.

    :class:`~RegionPairsContainer` adds methods for *pairs* of genomic regions
    on top of the :class:`~genomic_regions.RegionBased` methods for individual
    regions. In the nomenclature of this module, which borrows from network
    analysis terminology, a pair of regions is represented by an :class:`~Edge`.

    .. code ::

        # iterate over all region pairs / edges in chr1
        for edge in rpc.edges(("chr1", "chr1")):
            # do something with edge / region pair
            region1 = edge.source_region
            region2 = edge.sink_region

    for more details see the :func:`~RegionPairsContainer.edges` method help.

    This class itself is only an interface and cannot actually be used to add
    regions and region pairs. Implementations of this interface, i.e. subclasses
    such as :class:`~RegionPairsTable` must override various hidden methods
    to give them full functionality.

    * :func:`~RegionPairsContainer._add_edge` is used to save region pairs / edges
      to the object. It receives a single :class:`~Edge` as input and should
      return the index of the added edge.

    * :func:`~RegionPairsContainer._edges_iter` is required by
      :func:`~RegionPairsContainer.edges`. It is used to iterate over all
      edges in the object in no particular order. It should return a generator
      of :class:`~Edge` objects representing all region pairs in the object.

    * :func:`~RegionPairsContainer._edges_subset` is also used by
      :func:`~RegionPairsContainer.edges`. It is used to iterate over a subset of
      edges in this object. It receives as input a :code:`key` representing the requested
      subset (further described in :func:`~RegionPairsContainer.edges`), and
      two lists of :class:`~fanc.GenomicRegion` objects, :code:`row_regions` and
      :code:`col_regions` representing the two dimensions of regions selected
      by :code:`key`. It should return an iterator over :class:`~Edge` objects.

    * :func:`~RegionPairsContainer._edges_getitem` is used by
      :func:`~RegionPairsContainer.edges` for retrieval of edges by bracket notation.
      For integer input, it should return a single :class:`~Edge`, for :class:`~slice`
      input a list of :class:`~Edge` objects.

    The above methods cover all the basic :class:`~RegionPairsContainer` functionality,
    but for speed improvements you may also want to override the following method,
    which by default iterates over all edges

    * :func:`~RegionPairsContainer._edges_length` which returns the total number of
      edges in the object

    """
    def __init__(self):
        RegionBased.__init__(self)
        self._default_value = 1.0
        self._default_score_field = None

    def _add_edge(self, edge, *args, **kwargs):
        raise NotImplementedError("Subclass must override this function")

    def _edges_iter(self, *args, **kwargs):
        raise NotImplementedError("Subclass must implement _edges_iter "
                                  "to enable iterating over edges!")

    def _edges_subset(self, key=None, row_regions=None, col_regions=None,
                      *args, **kwargs):
        raise NotImplementedError("Subclass must implement _edges_subset "
                                  "to enable iterating over edge subsets!")

    def _edges_length(self):
        return sum(1 for _ in self.edges)

    def _edges_getitem(self, item, row_regions=None, col_regions=None,
                       *args, **kwargs):
        raise NotImplementedError("Subclass must implement _edges_getitem "
                                  "to enable getting specific edges!")

    def _key_to_regions(self, key, *args, **kwargs):
        if isinstance(key, tuple):
            if len(key) == 2:
                row_key, col_key = key
            else:
                raise ValueError("Cannot retrieve edge table rows using key {}".format(key))
        else:
            row_key = key
            col_key = None

        if isinstance(row_key, list) and (len(row_key) == 0 or isinstance(row_key[0], GenomicRegion)):
            row_regions = row_key
        else:
            row_regions = self.regions(row_key, *args, **kwargs)

        if isinstance(col_key, list) and (len(col_key) == 0 or isinstance(col_key[0], GenomicRegion)):
            col_regions = col_key
        else:
            col_regions = self.regions(col_key, *args, **kwargs)

        return row_regions, col_regions

    def _min_max_region_ix(self, regions):
        min_ix = len(self.regions)
        max_ix = 0
        for region in regions:
            min_ix = min(min_ix, region.ix)
            max_ix = max(max_ix, region.ix)
        return min_ix, max_ix

    def __len__(self):
        return self._edges_length()

    def __getitem__(self, item):
        return self._edges_getitem(item)

    def __iter__(self):
        return self.edges()

    def add_contact(self, contact, *args, **kwargs):
        """
        Alias for :func:`~RegionPairsContainer.add_edge`

        :param contact: :class:`~Edge`
        :param args: Positional arguments passed to
                     :func:`~RegionPairsContainer._add_edge`
        :param kwargs: Keyword arguments passed to
                       :func:`~RegionPairsContainer._add_edge`
        """
        return self.add_edge(contact, *args, **kwargs)

    def add_edge(self, edge, check_nodes_exist=True, *args, **kwargs):
        """
        Add an edge / contact between two regions to this object.

        :param edge: :class:`~Edge`, dict with at least the
                     attributes source and sink, optionally weight,
                     or a list of length 2 (source, sink) or 3
                     (source, sink, weight).
        :param check_nodes_exist: Make sure that there are nodes
                                  that match source and sink indexes
        :param args: Positional arguments passed to
                     :func:`~RegionPairsContainer._add_edge`
        :param kwargs: Keyword arguments passed to
                       :func:`~RegionPairsContainer._add_edge`
        """
        if isinstance(edge, Edge):
            if check_nodes_exist:
                n_regions = len(self.regions)
                if edge.source >= n_regions or edge.sink >= n_regions:
                    raise ValueError("Node index ({}/{}) exceeds number of nodes ({}) in object".format(
                        edge.source, edge.sink, n_regions
                    ))

            self._add_edge(edge, *args, **kwargs)
        elif isinstance(edge, list) or isinstance(edge, tuple):
            self.add_edge_from_list(edge)
        elif isinstance(edge, dict):
            self.add_edge_from_dict(edge)
        else:
            edge = as_edge(edge)
            self.add_edge_from_edge(edge)

    def add_edge_from_list(self, edge, *args, **kwargs):
        """
        Direct method to add an edge from list or tuple input.

        :param edge: List or tuple. Should be of length 2
                     (source, sink) or 3 (source, sink, weight)
        """
        return self.add_edge(as_edge(edge), *args, **kwargs)

    def add_edge_from_dict(self, edge, *args, **kwargs):
        """
        Direct method to add an edge from dict input.

        :param edge: dict with at least the keys "source"
                     and "sink". Additional keys will be loaded
                     as edge attributes
        """
        return self.add_edge(as_edge(edge), *args, **kwargs)

    def add_edge_from_edge(self, edge, *args, **kwargs):
        """
        Direct method to add an edge from :class:`~Edge` input.

        :param edge: :class:`~Edge`
        """
        return self.add_edge(as_edge(edge), *args, **kwargs)

    def add_edge_simple(self, source, sink, weight=None, *args, **kwargs):
        """
        Direct method to add an edge from :class:`~Edge` input.

        :param source: Source region index
        :param sink: Sink region index
        :param weight: Weight of the edge
        """
        return self.add_edge(Edge(source=source, sink=sink, weight=weight), *args, **kwargs)

    def add_edges(self, edges, *args, **kwargs):
        """
        Bulk-add edges from a list.

        List items can be any of the supported edge types,
        list, tuple, dict, or :class:`~Edge`. Repeatedly
        calls :func:`~RegionPairsContainer.add_edge`, so
        may be inefficient for large amounts of data.

        :param edges: List (or iterator) of edges. See
                      :func:`~RegionMatrixTable.add_edge`
                      for details
        """
        for edge in edges:
            self.add_edge(edge, *args, **kwargs)

    def add_contacts(self, contacts, *args, **kwargs):
        """
        Alias for :func:`~RegionPairsTable.add_edges`
        """
        return self.add_edges(contacts, *args, **kwargs)

    @property
    def edges(self):
        """
        Iterate over contacts / edges.

        :func:`~RegionPairsContainer.edges` is the central function of
        :class:`~RegionPairsContainer`. Here, we will use the
        :class:`~fanc.Hic` implementation for demonstration purposes,
        but the usage is exactly the same for all compatible
        objects implementing :class:`~RegionPairsContainer`, including
        :class:`~fanc.compatibility.juicer.JuicerHic` and
        :class:`~fanc.compatibility.cooler.CoolerHic`.

        .. code ::

            import fanc

            # file from FAN-C examples
            hic = fanc.load("output/hic/binned/fanc_example_1mb.hic")

        We can easily find the number of edges in the sample
        :class:`~fanc.Hic` object:

        .. code ::

            len(hic.edges)  # 8695

        When used in an iterator context, :func:`~RegionPairsContainer.edges`
        iterates over all edges in the :class:`~RegionPairsContainer`:

        .. code ::

            for edge in hic.edges:
                # do something with edge
                print(edge)
                # 42--42; bias: 5.797788472650082e-05; sink_node: chr18:42000001-43000000; source_node: chr18:42000001-43000000; weight: 0.12291311562018173
                # 24--28; bias: 6.496381719803623e-05; sink_node: chr18:28000001-29000000; source_node: chr18:24000001-25000000; weight: 0.025205961072838057
                # 5--76; bias: 0.00010230955745211447; sink_node: chr18:76000001-77000000; source_node: chr18:5000001-6000000; weight: 0.00961709840049876
                # 66--68; bias: 8.248432587969082e-05; sink_node: chr18:68000001-69000000; source_node: chr18:66000001-67000000; weight: 0.03876763316345468
                # ...

        Calling :func:`~RegionPairsContainer.edges` as a method has the
        same effect:

        .. code ::

            # note the '()'
            for edge in hic.edges():
                # do something with edge
                print(edge)
                # 42--42; bias: 5.797788472650082e-05; sink_node: chr18:42000001-43000000; source_node: chr18:42000001-43000000; weight: 0.12291311562018173
                # 24--28; bias: 6.496381719803623e-05; sink_node: chr18:28000001-29000000; source_node: chr18:24000001-25000000; weight: 0.025205961072838057
                # 5--76; bias: 0.00010230955745211447; sink_node: chr18:76000001-77000000; source_node: chr18:5000001-6000000; weight: 0.00961709840049876
                # 66--68; bias: 8.248432587969082e-05; sink_node: chr18:68000001-69000000; source_node: chr18:66000001-67000000; weight: 0.03876763316345468
                # ...

        Rather than iterate over all edges in the object, we can select only a subset.
        If the key is a string or a :class:`~fanc.GenomicRegion`, all non-zero edges connecting
        the region described by the key to any other region are returned. If the key is a
        tuple of strings or :class:`~fanc.GenomicRegion`, only edges between the two regions
        are returned.

        .. code ::

            # select all edges between chromosome 19
            # and any other region:
            for edge in hic.edges("chr19"):
                print(edge)
                # 49--106; bias: 0.00026372303696871666; sink_node: chr19:27000001-28000000; source_node: chr18:49000001-50000000; weight: 0.003692122517562033
                # 6--82; bias: 0.00021923129703834945; sink_node: chr19:3000001-4000000; source_node: chr18:6000001-7000000; weight: 0.0008769251881533978
                # 47--107; bias: 0.00012820949175399097; sink_node: chr19:28000001-29000000; source_node: chr18:47000001-48000000; weight: 0.0015385139010478917
                # 38--112; bias: 0.0001493344481069762; sink_node: chr19:33000001-34000000; source_node: chr18:38000001-39000000; weight: 0.0005973377924279048
                # ...

            # select all edges that are only on
            # chromosome 19
            for edge in hic.edges(('chr19', 'chr19')):
                print(edge)
                # 90--116; bias: 0.00021173151730025176; sink_node: chr19:37000001-38000000; source_node: chr19:11000001-12000000; weight: 0.009104455243910825
                # 135--135; bias: 0.00018003890596887822; sink_node: chr19:56000001-57000000; source_node: chr19:56000001-57000000; weight: 0.10028167062466517
                # 123--123; bias: 0.00011063368998965993; sink_node: chr19:44000001-45000000; source_node: chr19:44000001-45000000; weight: 0.1386240135570439
                # 92--93; bias: 0.00040851066434864896; sink_node: chr19:14000001-15000000; source_node: chr19:13000001-14000000; weight: 0.10090213409411629
                # ...

            # select inter-chromosomal edges
            # between chromosomes 18 and 19
            for edge in hic.edges(('chr18', 'chr19')):
                print(edge)
                # 49--106; bias: 0.00026372303696871666; sink_node: chr19:27000001-28000000; source_node: chr18:49000001-50000000; weight: 0.003692122517562033
                # 6--82; bias: 0.00021923129703834945; sink_node: chr19:3000001-4000000; source_node: chr18:6000001-7000000; weight: 0.0008769251881533978
                # 47--107; bias: 0.00012820949175399097; sink_node: chr19:28000001-29000000; source_node: chr18:47000001-48000000; weight: 0.0015385139010478917
                # 38--112; bias: 0.0001493344481069762; sink_node: chr19:33000001-34000000; source_node: chr18:38000001-39000000; weight: 0.0005973377924279048
                # ...

        By default, :func:`~RegionPairsContainer.edges` will retrieve all edge attributes,
        which can be slow when iterating over a lot of edges. This is why all file-based FAN-C
        :class:`~RegionPairsContainer` objects support lazy loading, where attributes
        are only read on demand.

        .. code ::

            for edge in hic.edges('chr18', lazy=True):
                print(edge.source, edge.sink, edge.weight, edge)
                # 42 42 0.12291311562018173 <fanc.matrix.LazyEdge for row /edges/chrpair_0_0.row (Row), pointing to row #0>
                # 24 28 0.025205961072838057 <fanc.matrix.LazyEdge for row /edges/chrpair_0_0.row (Row), pointing to row #1>
                # 5 76 0.00961709840049876 <fanc.matrix.LazyEdge for row /edges/chrpair_0_0.row (Row), pointing to row #2>
                # 66 68 0.03876763316345468 <fanc.matrix.LazyEdge for row /edges/chrpair_0_0.row (Row), pointing to row #3>
                # ...

        .. warning :: The lazy iterator reuses the :class:`~LazyEdge` object in every iteration,
                      and overwrites the :class:`~LazyEdge` attributes. Therefore **do not** use
                      lazy iterators if you need to store edge objects for later access.
                      For example, the following code works as expected
                      :code:`list(hic.edges())`, with all :class:`~Edge` objects stored in the
                      list, while this code :code:`list(hic.edges(lazy=True))`
                      will result in a list of identical :class:`~LazyEdge` objects. Always ensure
                      you do all edge processing in the loop when working with lazy iterators!

        When working with normalised contact frequencies, such as obtained through
        matrix balancing in the example above, :func:`~RegionPairsContainer.edges`
        automatically returns normalised edge weights. In addition, the :code:`bias`
        attribute will (typically) have a value different from 1.

        When you are interested in the raw contact frequency, use the :code:`norm=False`
        parameter:

        .. code ::

            for edge in hic.edges('chr18', lazy=True, norm=False):
                print(edge.source, edge.sink, edge.weight)
                # 42 42 2120.0
                # 24 28 388.0
                # 5 76 94.0
                # 66 68 470.0
                # ...

        You can also choose to omit all intra- or inter-chromosomal edges using
        :code:`intra_chromosomal=False` or :code:`inter_chromosomal=False`, respectively.

        :return: Iterator over :class:`~Edge` or equivalent.
        """

        class EdgeIter(object):
            def __init__(self, this):
                self._regions_pairs = this

            def __getitem__(self, item):
                return self._regions_pairs._edges_getitem(item)

            def __iter__(self):
                return self()

            def __call__(self, key=None, *args, **kwargs):
                norm = kwargs.pop("norm", True)
                intra_chromosomal = kwargs.pop("intra_chromosomal", True)
                inter_chromosomal = kwargs.pop("inter_chromosomal", True)
                check_valid = kwargs.pop('check_valid', True)
                oe = kwargs.pop('oe', False)
                oe_per_chromosome = kwargs.pop('oe_per_chromosome', True)

                if norm and hasattr(self._regions_pairs, 'bias_vector'):
                    bias = self._regions_pairs.bias_vector()
                else:
                    bias = np.repeat(1., len(self._regions_pairs.regions))

                if oe:
                    if not hasattr(self._regions_pairs, 'expected_values'):
                        raise ValueError("Cannot perform O/E transformation because this object does not "
                                         "support the expected_values function!")
                    expected_genome, expected_intra, expected_inter = self._regions_pairs.expected_values(norm=norm)
                    if not oe_per_chromosome and expected_genome is None:
                        raise ValueError("Expected values were not calculated for the whole genome. "
                                         "Please note that this option "
                                         "is only supported for FAN-C Hi-C files. If this is a FAN-C file, "
                                         "please report this as a bug.")
                else:
                    expected_genome, expected_intra, expected_inter = None, None, None

                valid = [getattr(r, 'valid', True) for r in self._regions_pairs.regions(lazy=True)]

                # getting regions
                row_regions, col_regions = self._regions_pairs._key_to_regions(key)
                if isinstance(row_regions, GenomicRegion):
                    row_regions = [row_regions]
                if isinstance(col_regions, GenomicRegion):
                    col_regions = [col_regions]

                row_regions_by_chromosome = defaultdict(list)
                for r in row_regions:
                    row_regions_by_chromosome[r.chromosome].append(r)

                col_regions_by_chromosome = defaultdict(list)
                for r in col_regions:
                    col_regions_by_chromosome[r.chromosome].append(r)

                def _ix(regions):
                    return {r.ix for r in regions}

                # Edges are undirected: the block (A, B) returns edges between rows on A
                # and columns on B in either orientation. The mirrored block (B, A) is
                # therefore redundant when rows and columns select the same regions on
                # both chromosomes. Otherwise it is queried as well, skipping the edges
                # the (A, B) block already returned.
                chromosome_pairs = set()
                for row_chromosome, row_chromosome_regions in row_regions_by_chromosome.items():
                    for col_chromosome, col_chromosome_regions in col_regions_by_chromosome.items():
                        already_returned = None
                        if (col_chromosome, row_chromosome) in chromosome_pairs:
                            previous_rows = _ix(row_regions_by_chromosome[col_chromosome])
                            previous_cols = _ix(col_regions_by_chromosome[row_chromosome])
                            if previous_rows == _ix(col_chromosome_regions) and \
                                    previous_cols == _ix(row_chromosome_regions):
                                continue
                            already_returned = previous_rows, previous_cols
                        chromosome_pairs.add((row_chromosome, col_chromosome))

                        if row_chromosome == col_chromosome:
                            if not intra_chromosomal:
                                continue
                            if oe:
                                ex = expected_intra[row_chromosome] if oe_per_chromosome else expected_genome
                            else:
                                ex = np.repeat(None, len(self._regions_pairs.regions))
                        else:
                            if not inter_chromosomal and row_chromosome != col_chromosome:
                                continue
                            ex = np.repeat(expected_inter, len(self._regions_pairs.regions))

                        for edge in self._regions_pairs._edges_subset(
                                (GenomicRegion(row_chromosome,
                                               start=row_chromosome_regions[0].start,
                                               end=row_chromosome_regions[-1].end),
                                 GenomicRegion(col_chromosome,
                                               start=col_chromosome_regions[0].start,
                                               end=col_chromosome_regions[-1].end)),
                                row_chromosome_regions, col_chromosome_regions,
                                *args, **kwargs):
                            source, sink = edge.source, edge.sink
                            if check_valid and (not valid[source] or not valid[sink]):
                                continue
                            if already_returned is not None:
                                a, b = already_returned
                                if (source in a and sink in b) or (sink in a and source in b):
                                    continue
                            edge.bias = bias[source] * bias[sink]
                            edge.expected = ex[abs(sink - source)]
                            yield edge

            def __len__(self):
                return self._regions_pairs._edges_length()

        return EdgeIter(self)

    def edges_dict(self, *args, **kwargs):
        """
        Edges iterator with access by bracket notation.

        This iterator **always** returns unnormalised edges.

        :return: dict or dict-like iterator
        """
        kwargs['norm'] = False
        return self.edges(*args, **kwargs)

    def edge_subset(self, key=None, *args, **kwargs):
        """
        Get a subset of edges.

        This is an alias for :func:`~RegionPairsContainer.edges`.

        :return: generator (:class:`~Edge`)
        """
        return self.edges(key, *args, **kwargs)

    @staticmethod
    def regions_identical(pairs):
        """
        Check if the regions in all objects in the list are identical.

        :param pairs: :class:`~list` of :class:`~genomic_regions.RegionBased`
                      objects
        :return: True if chromosome, start, and end are identical between
                 all regions in the same list positions.
        """
        logger.info("Checking if regions are identical")
        regions = list(pairs[0].regions)
        for matrix_object in pairs[1:]:
            if len(matrix_object.regions) != len(regions):
                return False
            try:
                for r1, r2 in zip(regions, matrix_object.regions):
                    assert r1.chromosome == r2.chromosome
                    assert r1.start == r2.start
                    assert r1.end == r2.end
            except AssertionError:
                return False
        return True

    @classmethod
    def merge(cls, pairs, *args, **kwargs):
        """
        Merge two or more :class:`~RegionPairsContainer` objects.

        :param pairs: :class:`~list` of :class:`~RegionPairsContainer`
        :param args: Positional arguments passed to constructor of this
                     class
        :param kwargs: Keyword arguments passed to constructor of this
                       class
        """
        if 'mode' not in kwargs:
            kwargs['mode'] = 'w'
        merged_pairs = cls(*args, **kwargs)

        pairs = [pair_object for pair_object in pairs]

        if not RegionPairsContainer.regions_identical(pairs):
            raise ValueError("Regions in pair objects are not identical, cannot perform merge!")

        merged_pairs.add_regions(all_regions(pairs[0]))

        # non-lazy, unnormalised edges, so that all edge attributes are copied as stored
        for pair_object in pairs:
            merged_pairs.add_edges(pair_object.edges(lazy=False, norm=False, check_valid=False))

        return merged_pairs

    def edge_data(self, attribute, *args, **kwargs):
        """
        Iterate over specific edge attribute.

        :param attribute: Name of the attribute, e.g. "weight"
        :param args: Positional arguments passed to :func:`~RegionPairsContainer.edges`
        :param kwargs: Keyword arguments passed to :func:`~RegionPairsContainer.edges`
        :return: iterator over edge attribute
        """
        kwargs.setdefault('lazy', True)
        for edge in self.edges(*args, **kwargs):
            yield getattr(edge, attribute)

    def regions_and_edges(self, key, *args, **kwargs):
        """
        Convenient access to regions and edges selected by key.

        :param key: Edge selector, see :func:`~RegionPairsContainer.edges`
        :param args: Positional arguments passed to :func:`~RegionPairsContainer.edges`
        :param kwargs: Keyword arguments passed to :func:`~RegionPairsContainer.edges`
        :return: list of row regions, list of col regions, iterator over edges
        """
        row_regions, col_regions = self._key_to_regions(key)
        if isinstance(row_regions, GenomicRegion):
            row_regions = [row_regions]
        else:
            row_regions = list(row_regions)

        if isinstance(col_regions, GenomicRegion):
            col_regions = [col_regions]
        else:
            col_regions = list(col_regions)

        edges = self.edges((row_regions, col_regions), *args, **kwargs)

        return row_regions, col_regions, edges

    def mappable(self, region=None):
        """
        Get the mappability of regions in this object.

        A "mappable" region has at least one contact to another region
        in the genome.

        :return: :class:`~np.array` where True means mappable
                 and False unmappable
        """
        return np.array([True if getattr(r, 'valid', True) else False
                         for r in self.regions(region, lazy=True)])


class RegionMatrixContainer(RegionPairsContainer, RegionBasedWithBins):
    """
    Class representing matrices where pixels correspond to genomic region pairs.

    This is the common interface for all matrix-based classes, such as
    :class:`~fanc.Hic` or :class:`~fanc.FoldChangeMatrix`. It provides
    access to specialised matrix methods, most importantly
    :func:`~RegionMatrixContainer.matrix`, which assembles :mod:`numpy`
    arrays from the list of pairwise contacts stored in each object.

    It inherits all region methods from :class:`~genomic_regions.RegionBased`,
    and all edge/contact methods from :class:`~RegionPairsContainer`.
    You can use the same type of keys for :func:`~RegionMatrixContainer.matrix`
    that you would use for :func:`~RegionPairsContainer.edges`, and additionally
    have the option to retrieve the observed/expected matrix.

    .. code ::

        import fanc
        hic = fanc.load("output/hic/binned/fanc_example_1mb.hic")

        # get the whole-genome matrix
        m = hic.matrix()
        type(m)  # fanc.matrix.RegionMatrix
        isinstance(m, np.ndarray)  # True
        m.shape  # 139, 139

        # get just the chromosome 18 intra-chromosomal matrix
        m = hic.matrix(('chr18', 'chr18'))
        m.shape  # 79, 79

        # get all rows of the whole-genome matrix
        # corresponding to chromosome 18
        m = hic.matrix('chr18')
        m.shape  # 79, 139

        # get unnormalised chromosome 18 matrix
        m = hic.matrix(('chr18', 'chr18'), norm=False)

        # get chromosome 18 O/E matrix
        m = hic.matrix(('chr18', 'chr18'), oe=True)

        # get log2-transformed chromosome 18 O/E matrix
        m = hic.matrix(('chr18', 'chr18'), oe=True, log=True)

    """
    def __init__(self):
        RegionPairsContainer.__init__(self)
        self._default_value = 0.0
        self._default_score_field = 'weight'

    def regions_and_matrix_entries(self, key=None, score_field=None, *args, **kwargs):
        """
        Convenient access to non-zero matrix entries and associated regions.

        :param key: Edge key, see :func:`~RegionPairsContainer.edges`
        :param oe: If True, will divide observed values by their expected value
                   at the given distance. False by default
        :param oe_per_chromosome: If True (default), will do a per-chromosome O/E
                                  calculation rather than using the whole matrix
                                  to obtain expected values
        :param score_field: (optional) any edge attribute that returns a number
                            can be specified here for filling the matrix. Usually
                            this is defined by the :code:`_default_score_field`
                            attribute of the matrix class.
        :param args: Positional arguments passed to :func:`~RegionPairsContainer.edges`
        :param kwargs: Keyword arguments passed to :func:`~RegionPairsContainer.edges`
        :return: list of row regions, list of col regions, iterator over (i, j, weight) tuples
        """
        row_regions, col_regions, edges_iter = self.regions_and_edges(key, *args, **kwargs)

        if len(row_regions) == 0 or len(col_regions) == 0:
            return row_regions, col_regions, []

        if score_field is None:
            score_field = self._default_score_field

        def is_contiguous(regions):
            first = regions[0].ix
            return all(region.ix == first + i for i, region in enumerate(regions))

        n_rows, n_cols = len(row_regions), len(col_regions)

        def offset_iter(edge_iter):
            # contiguous regions: matrix position is the region index minus an offset
            row_offset = row_regions[0].ix
            col_offset = col_regions[0].ix
            for edge in edge_iter:
                source, sink, weight = edge.source, edge.sink, getattr(edge, score_field, self._default_value)

                i = source - row_offset
                j = sink - col_offset
                if 0 <= i < n_rows and 0 <= j < n_cols:
                    yield i, j, weight

                k = sink - row_offset
                l = source - col_offset
                if (i, j) != (k, l) and 0 <= k < n_rows and 0 <= l < n_cols:
                    yield k, l, weight

        def lookup_iter(edge_iter):
            # arbitrary region lists: look up the matrix position of each region index
            row_positions = {region.ix: i for i, region in enumerate(row_regions)}
            col_positions = {region.ix: i for i, region in enumerate(col_regions)}
            for edge in edge_iter:
                source, sink, weight = edge.source, edge.sink, getattr(edge, score_field, self._default_value)

                i = row_positions.get(source)
                j = col_positions.get(sink)
                if i is not None and j is not None:
                    yield i, j, weight

                k = row_positions.get(sink)
                l = col_positions.get(source)
                if k is not None and l is not None and (i, j) != (k, l):
                    yield k, l, weight

        if is_contiguous(row_regions) and is_contiguous(col_regions):
            return row_regions, col_regions, offset_iter(edges_iter)
        return row_regions, col_regions, lookup_iter(edges_iter)

    def matrix(self, key=None,
               log=False,
               default_value=None, mask=True, log_base=2,
               *args, **kwargs):
        """
        Assemble a :class:`~RegionMatrix` from region pairs.

        :param key: Matrix selector. See :func:`~fanc.matrix.RegionPairsContainer.edges`
                    for all supported key types
        :param log: If True, log-transform the matrix entries. Also see log_base
        :param log_base: Base of the log transformation. Default: 2; only used when
                         log=True
        :param default_value: (optional) set the default value of matrix entries
                              that have no associated edge/contact. Pixels without
                              contacts have an observed count of 0, so their O/E
                              (``oe=True``) is 0 by default. In log O/E matrices they
                              are -inf and masked (unless ``mask=False``).
        :param mask: If False, do not mask unmappable regions
        :param args: Positional arguments passed to
                     :func:`~fanc.matrix.RegionMatrixContainer.regions_and_matrix_entries`
        :param kwargs: Keyword arguments passed to
                       :func:`~fanc.matrix.RegionMatrixContainer.regions_and_matrix_entries`
        :return: :class:`~fanc.matrix.RegionMatrix`
        """
        oe = kwargs.get('oe', False)
        # observed zero in O/E: log O/E is -inf (masked), not the log of a default
        mask_log_zero = log and oe and default_value is None

        if default_value is None:
            default_value = 0.0 if oe else self._default_value

        kwargs['lazy'] = True
        row_regions, col_regions, matrix_entries = self.regions_and_matrix_entries(key,
                                                                                   *args,
                                                                                   **kwargs)

        m = np.full((len(row_regions), len(col_regions)), default_value)

        for i, j, weight in matrix_entries:
            m[i, j] = weight

        log_zero = None
        if log:
            with np.errstate(divide='ignore', invalid='ignore'):
                m = np.log(m) / np.log(log_base)
            if mask_log_zero:
                log_zero = np.isneginf(m)
            else:
                # zero or missing entries get the log of the default value,
                # or the default itself if that has no log
                with np.errstate(divide='ignore', invalid='ignore'):
                    log_default = np.log(default_value) / np.log(log_base) \
                        if default_value > 0 else default_value
                m[~np.isfinite(m)] = log_default

        m = RegionMatrix(m, row_regions=row_regions, col_regions=col_regions, mask=mask)
        if mask and log_zero is not None and log_zero.any():
            m.mask = np.ma.getmaskarray(m) | log_zero

        if isinstance(key, tuple) and len(key) == 2:
            row_int, col_int = (_is_index(k) for k in key)
            if row_int and col_int:
                return m.data[0, 0]
            elif row_int:
                return m[0, :]
            elif col_int:
                return m[:, 0]

        return m

    def __getitem__(self, item):
        return self.matrix(item)

    def possible_contacts(self, mappability=None):
        """
        Calculate the possible number of contacts in the genome.

        This calculates the number of potential region pairs in
        a genome for any possible separation distance, taking into
        account the existence of unmappable regions.

        It will calculate one number for inter-chromosomal pairs,
        return a list with the number of possible pairs where the
        list index corresponds to the number of bins separating two regions,
        and a dictionary of lists for each chromosome.

        :param mappability: (optional) boolean vector with one entry per region.
                            Default: :func:`~RegionPairsContainer.mappable`
        :return: possible intra-chromosomal pairs,
                 possible intra-chromosomal pairs by chromosome,
                 possible inter-chromosomal pairs
        """
        logger.debug("Calculating possible counts")

        logger.debug("Setup for possible counts")
        chromosomes = self.chromosomes()
        if mappability is None:
            mappability = self.mappable()
        cb = self.chromosome_bins

        max_distance = 0
        chromosome_intra_total = dict()
        chromosome_mappable_counts = dict()
        for chromosome in chromosomes:
            logger.debug("Possible counts for {}".format(chromosome))
            chromosome_start_bin, chromosome_end_bin = cb[chromosome]
            mappable_chromosome = np.array(mappability[chromosome_start_bin:chromosome_end_bin])
            max_distance = max(max_distance, chromosome_end_bin - chromosome_start_bin)

            chromosome_intra_total[chromosome] = mappable_pairs_by_distance(mappable_chromosome)
            chromosome_mappable_counts[chromosome] = np.sum(mappable_chromosome)

        # whole genome: sum over chromosomes (exact, the counts are integers)
        intra_total = np.zeros(max_distance)
        for possible_by_distance in chromosome_intra_total.values():
            intra_total[:len(possible_by_distance)] += possible_by_distance
        intra_total = list(intra_total)

        inter_total = 0
        for i in range(len(chromosomes)):
            chromosome1 = chromosomes[i]
            for j in range(i + 1, len(chromosomes)):
                chromosome2 = chromosomes[j]
                inter_total += chromosome_mappable_counts[chromosome1] * chromosome_mappable_counts[chromosome2]

        return intra_total, chromosome_intra_total, inter_total

    def _expected_value_sums(self, norm=True):
        """
        Sum up edge weights by distance and region in a single pass over all edges.

        :return: dict with intra-chromosomal sums by distance (genome-wide and
                 per chromosome), the inter-chromosomal sum, the marginals and a
                 list of regions that have at least one non-default edge weight.
        """
        weight_field = getattr(self, '_default_score_field', None)
        default_value = getattr(self, '_default_value', 1.)

        # get all the bins of the different chromosomes
        chromosome_bins = self.chromosome_bins
        chromosome_dict = dict()

        chromosome_max_distance = defaultdict(int)
        max_distance = 0
        for chromosome, (start, stop) in chromosome_bins.items():
            max_distance = max(max_distance, stop - start)
            chromosome_max_distance[chromosome] = max(chromosome_max_distance[chromosome], stop - start)

            for i in range(start, stop):
                chromosome_dict[i] = chromosome

        chromosome_intra_sums = dict()
        for chromosome, d in chromosome_max_distance.items():
            chromosome_intra_sums[chromosome] = [0.0] * d

        # get the sums of edges at any given distance
        marginals = [0.0] * len(self.regions)
        valid = [False] * len(self.regions)
        inter_sums = 0.0
        intra_sums = [0.0] * max_distance
        with RareUpdateProgressBar(max_value=len(self.edges), prefix='Expected') as pb:
            for i, edge in enumerate(self.edges(lazy=True, norm=norm, check_valid=False)):
                source, sink = edge.source, edge.sink
                try:
                    weight = getattr(edge, weight_field)
                except (AttributeError, TypeError):
                    weight = default_value

                source_chromosome = chromosome_dict[source]
                sink_chromosome = chromosome_dict[sink]

                marginals[source] += weight
                if source != sink:
                    marginals[sink] += weight
                if weight != self._default_value:
                    valid[source] = True
                    valid[sink] = True

                if sink_chromosome != source_chromosome:
                    inter_sums += weight
                else:
                    distance = abs(sink - source)
                    intra_sums[distance] += weight
                    chromosome_intra_sums[source_chromosome][distance] += weight
                pb.update(i)

        return dict(intra_sums=intra_sums, chromosome_intra_sums=chromosome_intra_sums,
                    inter_sums=inter_sums, marginals=marginals, valid=valid,
                    max_distance=max_distance, chromosome_max_distance=chromosome_max_distance)

    def _expected_values_from_sums(self, sums, mappability=None):
        """
        Divide the sums from :func:`~RegionMatrixContainer._expected_value_sums`
        by the number of possible contacts.

        :param mappability: region mappability used to count possible contacts.
                            Default: :func:`~RegionPairsContainer.mappable`
        :return: intra-chromosomal expected values, dict of intra-chromosomal
                 expected values by chromosome, inter-chromosomal expected value
        """
        intra_total, chromosome_intra_total, inter_total = self.possible_contacts(mappability=mappability)

        inter_sums = sums['inter_sums']
        inter_expected = 0 if inter_total == 0 else inter_sums / inter_total

        # whole genome
        intra_sums = sums['intra_sums']
        intra_expected = [0.0] * sums['max_distance']
        for d in range(sums['max_distance']):
            count = intra_total[d]
            if count > 0:
                intra_expected[d] = intra_sums[d] / count

        # chromosomes
        chromosome_intra_expected = dict()
        for chromosome, d_max in sums['chromosome_max_distance'].items():
            chromosome_sums = sums['chromosome_intra_sums'][chromosome]
            chromosome_intra_expected[chromosome] = [0.0] * d_max
            for d in range(d_max):
                chromosome_count = chromosome_intra_total[chromosome][d]
                if chromosome_count > 0:
                    chromosome_intra_expected[chromosome][d] = chromosome_sums[d] / chromosome_count

        return intra_expected, chromosome_intra_expected, inter_expected

    def expected_values_and_marginals(self, selected_chromosome=None, norm=True,
                                      *args, **kwargs):
        """
        Calculate the expected values for genomic contacts at all distances
        and the whole matrix marginals.

        This calculates the expected values between genomic regions
        separated by a specific distance. Expected values are calculated
        as the average weight of edges between region pairs with the same
        genomic separation, taking into account unmappable regions.

        It will return a tuple with five values: a list of genome-wide
        intra-chromosomal expected values (list index corresponds to number
        of separating bins), a dict with chromosome names as keys and
        intra-chromosomal expected values specific to each chromosome,
        a float for inter-chromosomal expected value, the marginals, and a
        list with the mappability (non-zero marginals) of each region.

        :param selected_chromosome: (optional) Chromosome name. If provided,
                                    will return the expected values for this
                                    chromosome, the marginals and the mappability
                                    (three values).
        :param norm: If False, will calculate the expected values on the
                     unnormalised matrix.
        :param args: Not used in this context
        :param kwargs: Not used in this context
        :return: list of intra-chromosomal expected values,
                 dict of intra-chromosomal expected values by chromosome,
                 inter-chromosomal expected value,
                 marginals, mappability
        """
        sums = self._expected_value_sums(norm=norm)
        intra_expected, chromosome_intra_expected, inter_expected = self._expected_values_from_sums(sums)
        marginals, valid = sums['marginals'], sums['valid']

        if selected_chromosome is not None:
            return chromosome_intra_expected[selected_chromosome], marginals, valid

        return intra_expected, chromosome_intra_expected, inter_expected, marginals, valid

    def expected_values(self, selected_chromosome=None, norm=True, *args, **kwargs):
        """
        Calculate the expected values for genomic contacts at all distances.

        This calculates the expected values between genomic regions
        separated by a specific distance. Expected values are calculated
        as the average weight of edges between region pairs with the same
        genomic separation, taking into account unmappable regions.

        It will return a tuple with three values: a list of genome-wide
        intra-chromosomal expected values (list index corresponds to number
        of separating bins), a dict with chromosome names as keys and
        intra-chromosomal expected values specific to each chromosome, and
        a float for inter-chromosomal expected value.

        :param selected_chromosome: (optional) Chromosome name. If provided,
                                    will only return expected values for this
                                    chromosome.
        :param norm: If False, will calculate the expected values on the
                     unnormalised matrix.
        :param args: Not used in this context
        :param kwargs: Not used in this context
        :return: list of intra-chromosomal expected values,
                 dict of intra-chromosomal expected values by chromosome,
                 inter-chromosomal expected value; or only the expected
                 values of the selected chromosome

        """
        result = self.expected_values_and_marginals(selected_chromosome=selected_chromosome,
                                                    norm=norm, *args, **kwargs)
        if selected_chromosome is not None:
            return result[0]
        return result[:-2]

    def marginals(self, key=None, masked=True, *args, **kwargs):
        """
        Get the marginals vector of this Hic matrix.

        Sums up all contacts for each bin (row) of the Hi-C matrix, or of
        the sub-matrix selected by :code:`key`, i.e. the row sums of
        :code:`matrix(key)`. Unmappable regions will be masked in the returned
        vector unless the :code:`masked` parameter is set to :code:`False`.

        By default, corrected matrix entries are summed up.
        To get uncorrected matrix marginals use :code:`norm=False`.
        Generally, all parameters accepted by :func:`~RegionMatrixContainer.edges`
        are supported.

        :param key: Matrix selector, see :func:`~RegionMatrixContainer.matrix`.
                    Default: the whole matrix
        :param masked: Use a numpy masked array to mask entries
                       corresponding to unmappable regions
        :param kwargs: Keyword arguments passed to :func:`~RegionPairsContainer.edges`
        """
        kwargs.setdefault('lazy', True)
        row_regions, col_regions, entries = self.regions_and_matrix_entries(key, *args, **kwargs)

        marginals = np.zeros(len(row_regions))

        logger.debug("Calculating marginals...")
        for i, j, weight in entries:
            marginals[i] += weight

        if masked:
            mask = np.array([not getattr(r, 'valid', True) for r in row_regions], dtype=bool)
            marginals = np.ma.masked_where(mask, marginals)

        return marginals

    def scaling_factor(self, matrix, weight_column=None, norm=True):
        """
        Compute the scaling factor to another matrix.

        Calculates the ratio between the number of contacts in
        this Hic object to the number of contacts in another
        Hic object. Multiply the other matrix by this factor to
        scale it to the sequencing depth of this one.

        :param matrix: A :class:`~Hic` object
        :param weight_column: Name of the column to calculate the scaling factor on
        :param norm: If False, use unnormalised contacts
        :return: float
        """
        if weight_column is None:
            weight_column = self._default_score_field

        logger.info("Calculating scaling factor...")
        m1_sum = 0
        for v1 in self.edge_data(weight_column, lazy=True, norm=norm):
            if np.isfinite(v1):
                m1_sum += v1

        m2_sum = 0
        for v2 in matrix.edge_data(weight_column, lazy=True, norm=norm):
            if np.isfinite(v2):
                m2_sum += v2

        scaling_factor = m1_sum / m2_sum
        logger.debug("Scaling factor: {}/{} = {}".format(m1_sum, m2_sum, scaling_factor))
        return scaling_factor

    def deepcopy(self, target_class=None, bias=True, inter_chromosomal=True, **kwargs):
        cls = self.__class__ if target_class is None else target_class

        copy = cls(**kwargs)
        copy.add_regions(all_regions(self))

        total = len(self.edges)
        with RareUpdateProgressBar(max_value=total) as pb:
            # all raw contacts, including those of invalid regions: validity
            # is copied with the regions
            for i, edge in enumerate(self.edges(lazy=True, norm=False, oe=False, check_valid=False,
                                                inter_chromosomal=inter_chromosomal)):
                copy.add_edge_simple(edge.source, edge.sink, edge.weight)
                pb.update(i)
        copy.flush(update_mappability=False)

        needs_update = True
        try:
            if bias and hasattr(self, 'bias_vector') and hasattr(copy, 'bias_vector'):
                copy.bias_vector(self.bias_vector())
                needs_update = False
            copy.flush(update_mappability=False)
        except IndexError:
            warnings.warn("Could not copy index vector. Hic version may be too old. "
                          "Please run matrix balancing again after deepcopy!")

        if needs_update:
            copy._update_mappability()

        return copy


class TableBuffer(object):
    def __init__(self, matrix, buffer_size='3G', large_distance=3, large_fraction=0.5):
        self._matrix = matrix
        self._buffer_size = buffer_size
        self._template_row = None
        self._buffer = dict()
        self._counter = dict()
        self._large_distance = large_distance
        self._large_fraction = large_fraction
        self._colnames = None
        self._colindices = None
        self._small_buffer_size = None
        self._large_buffer_size = None
        self._is_initialised = False
        self._source_field = None
        self._sink_field = None
        self._weight_field = None

    def initialise_buffers(self):
        logger.debug("Initialising edge buffer!")
        matrix_table = self._matrix._edge_table(0, 0)
        self._colnames = matrix_table.colnames
        self._colindices = {name: ix for ix, name in enumerate(self._colnames)}
        self._source_field = self._colindices['source']
        self._sink_field = self._colindices['sink']
        if self._matrix._default_score_field is not None:
            self._weight_field = self._colindices[self._matrix._default_score_field]
        else:
            try:
                self._weight_field = self._colnames.index('weight')
            except ValueError:
                pass

        dtypes = [(name, matrix_table.coldtypes[name]) for name in self._colnames]
        self._template_row = np.empty(1, dtype=dtypes)[0]

        for i, name in enumerate(self._colnames):
            self._template_row[i] = matrix_table.coldflts[name]
        # an edge added without a weight counts as one contact
        if self._weight_field is not None:
            self._template_row[self._weight_field] = 1

        n_partitions = int(len(self._matrix._partition_breaks) ** 2 / 2 +
                           len(self._matrix._partition_breaks))
        n_large_partitions = max(1, self._large_distance * len(self._matrix._partition_breaks))
        buffer_size_bytes = str_to_int(self._buffer_size)

        self._large_buffer_size = int(buffer_size_bytes * self._large_fraction /
                                      n_large_partitions / self._template_row.nbytes)
        self._small_buffer_size = int(buffer_size_bytes * (1 - self._large_fraction) /
                                      max(1, n_partitions - n_large_partitions) /
                                      self._template_row.nbytes)

        logger.debug("Partitions: {} ({})".format(n_partitions, n_large_partitions))
        logger.debug("Buffer sizes ({}): {}/{}".format(self._buffer_size, self._large_buffer_size,
                                                       self._small_buffer_size))

        self._is_initialised = True

    def _reset_buffer_table(self, partition):
        self._counter[partition] = 0
        if partition[1] - partition[0] < self._large_distance:
            self._buffer[partition] = np.repeat(self._template_row, max(500, self._large_buffer_size))
        else:
            self._buffer[partition] = np.repeat(self._template_row, max(500, self._small_buffer_size))

    def flush(self, partition=None):
        if not self._is_initialised:
            return

        if partition is None:
            logger.debug("Flushing all buffers")
            partitions = list(self._buffer.keys())
        else:
            logger.debug("Flushing buffer partition {}".format(partition))
            partitions = [partition]

        with RareUpdateProgressBar(max_value=len(partitions),
                                   silent=config.hide_progressbars or partition is not None,
                                   prefix="Buffers") as pb:
            for i, partition in enumerate(partitions):
                edge_table = self._matrix._edge_table(partition[0], partition[1], create_index=False)
                buffer_table = self._buffer[partition]
                ix = self._counter[partition]
                flush = False
                if ix == buffer_table.shape[0]:
                    edge_table.append(buffer_table)
                    flush = True
                elif ix > 0:
                    edge_table.append(buffer_table[:ix])
                    flush = True
                if flush:
                    edge_table.flush(update_index=False)
                del self._buffer[partition]
                del self._counter[partition]
                pb.update(i)

    def _current_buffer_row(self, partition):
        if not self._matrix._edges_dirty:
            logger.debug("Disabling edge indexes")
            self._matrix._edges_dirty = True
            self._matrix._disable_edge_indexes()

        try:
            ix = self._counter[partition]
        except KeyError:
            if not self._is_initialised:
                self.initialise_buffers()
            self._reset_buffer_table(partition)
            ix = 0

        try:
            row = self._buffer[partition][ix]
        except IndexError:
            self.flush(partition=partition)
            self._reset_buffer_table(partition)
            ix = 0
            row = self._buffer[partition][ix]

        self._counter[partition] += 1

        return row

    def add(self, edge):
        if isinstance(edge, Edge):
            self.add_edge(edge)
        elif isinstance(edge, dict):
            self.add_dict(edge)
        elif isinstance(edge, list) or isinstance(edge, tuple) or isinstance(edge, np.ndarray):
            self.add_list(edge)
        else:
            raise ValueError("Edge format ({}) not supported!".format(type(edge)))

    def add_edge(self, edge, partition=None):
        if partition is None:
            partition = self._matrix._get_edge_table_tuple(edge.source, edge.sink)

        row = self._current_buffer_row(partition)
        for i, name in enumerate(self._colnames):
            try:
                row[i] = getattr(edge, name)
            except AttributeError:
                pass

    def add_list(self, edge_list, partition=None):
        if partition is None:
            partition = self._matrix._get_edge_table_tuple(edge_list[self._colindices['source']],
                                                           edge_list[self._colindices['sink']])

        row = self._current_buffer_row(partition)
        for i, value in enumerate(edge_list):
            row[i] = value

    def add_dict(self, edge_dict, partition=None):
        if partition is None:
            partition = self._matrix._get_edge_table_tuple(edge_dict['source'],
                                                           edge_dict['sink'])

        row = self._current_buffer_row(partition)
        for name in edge_dict.keys():
            try:
                ix = self._colindices[name]
                row[ix] = edge_dict[name]
            except KeyError:
                continue

    def add_weight(self, source, sink, weight=None, partition=None):
        if partition is None:
            partition = self._matrix._get_edge_table_tuple(source, sink)

        if weight is not None:
            if not self._is_initialised:
                self.initialise_buffers()
            if self._weight_field is None:
                raise ValueError("Cannot add an edge weight: this object has no weight field")

        row = self._current_buffer_row(partition)
        row[self._source_field] = source
        row[self._sink_field] = sink
        if weight is not None:
            row[self._weight_field] = weight


class RegionPairsTable(RegionPairsContainer, Maskable, RegionsTable):
    """
    HDF5 implementation of the :class:`~RegionPairsContainer` interface.
    """

    _classid = 'REGIONPAIRSTABLE'

    def __init__(self, file_name=None, mode='a', tmpdir=None,
                 additional_region_fields=None, additional_edge_fields=None,
                 partition_strategy='auto',
                 _table_name_regions='regions', _table_name_edges='edges',
                 _edge_buffer_size=config.edge_buffer_size, _edge_table_prefix='chrpair_'):
        """
        Initialize a :class:`~RegionPairsTable` object.

        :param file_name: Path to a save file
        :param mode: File mode to open underlying file
        :param additional_region_fields: Additional fields (in PyTables notation) associated with
                                         edge data, e.g. {'weight': tables.Float32Col()}
        :param _table_name_regions: (Internal) name of the HDF5 node for regions
        :param _table_name_edges: (Internal) name of the HDF5 node for edges
        :param _edge_buffer_size: (Internal) size of edge / contact buffer
        """

        # private variables
        self._edges_dirty = False
        self._mappability_dirty = False
        self._partition_strategy = partition_strategy
        self._edge_table_prefix = _edge_table_prefix

        file_exists = False
        if file_name is not None:
            file_name = os.path.expanduser(file_name)
            if os.path.exists(file_name):
                file_exists = True

        # initialise inherited objects
        RegionPairsContainer.__init__(self)

        additional_region_fields = dict(additional_region_fields or {})
        additional_region_fields['valid'] = tables.BoolCol(dflt=True)

        RegionsTable.__init__(self, file_name=file_name, _table_name_regions=_table_name_regions,
                              mode=mode, tmpdir=tmpdir, additional_fields=additional_region_fields)
        Maskable.__init__(self, self.file)

        if file_exists and mode != 'w':
            # retrieve edge tables and partitions
            self._edges = self.file.get_node('/', _table_name_edges)
            self._partition_breaks = getattr(self.meta, 'partition_breaks', None)
            self._partition_strategy = getattr(self.meta, 'partition_strategy', 'chromosome')
            if self._partition_breaks is None:
                self._update_partitions()
        else:
            self._edges = self.file.create_group('/', _table_name_edges)

            basic_fields = {
                'source': tables.Int32Col(pos=0),
                'sink': tables.Int32Col(pos=1),
            }
            if additional_edge_fields is not None:
                if not isinstance(additional_edge_fields, dict) and issubclass(additional_edge_fields,
                                                                               tables.IsDescription):
                    # IsDescription subclass case
                    additional_edge_fields = additional_edge_fields.columns

                # positions are assigned below: work on copies of the column definitions
                additional_edge_fields = {key: copy.copy(value)
                                          for key, value in additional_edge_fields.items()}
                for field in additional_edge_fields.values():
                    if field._v_pos is None:
                        field._v_pos = len(additional_edge_fields)

                current = len(basic_fields)
                for key, value in sorted(additional_edge_fields.items(), key=lambda x: x[1]._v_pos):
                    if key not in basic_fields:
                        if value._v_pos is not None:
                            value._v_pos = current
                            current += 1
                        basic_fields[key] = value

            self._partition_breaks = None

            self._edge_table(0, 0, fields=basic_fields)

        # update field names
        self._source_field_ix = 0
        self._sink_field_ix = 0
        self.field_names = []
        self._field_names_dict = dict()
        self._edge_field_defaults = dict()
        self._update_field_names()

        # set up edge buffer
        self._edge_buffer = TableBuffer(self, buffer_size=_edge_buffer_size)

    def _edge_table(self, source_partition, sink_partition, fields=None, create_if_missing=True, create_index=True):
        """
        Create and register an edge table for a partition combination.
        """
        edge_table_name = self._edge_table_prefix + str(source_partition) + '_' + str(sink_partition)
        try:
            return getattr(self._edges, edge_table_name)
        except tables.NoSuchNodeError:
            if not create_if_missing:
                raise ValueError("The edge table {}/{} cannot be found!".format(source_partition,
                                                                                sink_partition))

        if fields is None:
            fields = self._edge_table(0, 0).coldescrs

        edge_table = MaskedTable(self._edges,
                                 edge_table_name,
                                 fields, ignore_reserved_fields=True,
                                 expectedrows=10000000,
                                 create_mask_index=create_index)
        edge_table.attrs['source_partition'] = source_partition
        edge_table.attrs['sink_partition'] = sink_partition

        # index
        if create_index:
            create_col_index(edge_table.cols.source)
            create_col_index(edge_table.cols.sink)

        return edge_table

    def _has_edge_table(self, source_partition, sink_partition):
        edge_table_name = self._edge_table_prefix + str(source_partition) + '_' + str(sink_partition)
        try:
            getattr(self._edges, edge_table_name)
        except tables.NoSuchNodeError:
            return False
        return True

    def _iter_edge_tables(self):
        if self._partition_breaks is None:
            return

        for source_partition in range(len(self._partition_breaks) + 1):
            for sink_partition in range(source_partition, len(self._partition_breaks) + 1):
                try:
                    yield (source_partition, sink_partition), self._edge_table(source_partition,
                                                                               sink_partition,
                                                                               create_if_missing=False)
                except ValueError:
                    pass

    def _flush_regions(self):
        if self._regions_dirty:
            RegionsTable._flush_regions(self)
            self._update_partitions()

    def _flush_edges(self, silent=config.hide_progressbars, update_mappability=True):
        if self._edges_dirty:
            logger.debug("Flushing edge buffer")
            self._edge_buffer.flush()

            logger.debug("Flushing all edge tables and updating index")
            for _, edge_table in self._iter_edge_tables():
                edge_table.flush(update_index=True, log_progress=False)
            logger.debug("Done updating index")

            self._enable_edge_indexes()
            self._edges_dirty = False

            if update_mappability:
                self._update_mappability()

    def flush(self, silent=config.hide_progressbars, update_mappability=True):
        """
        Write data to file and flush buffers.

        :param silent: do not print flush progress
        :param update_mappability: After writing data, update mappability and expected values
        """
        self._flush_regions()
        self._flush_edges(silent=silent, update_mappability=update_mappability)

    def _disable_edge_indexes(self):
        logger.debug("Disabling edge indexes")
        for ix, edge_table in self._iter_edge_tables():
            logger.debug("Disabling {}".format(ix))
            if edge_table.cols.source.is_indexed:
                edge_table.cols.source.remove_index()
            if edge_table.cols.sink.is_indexed:
                edge_table.cols.sink.remove_index()
            edge_table.disable_mask_index()
            edge_table.flush()

    def _enable_edge_indexes(self):
        logger.debug("Enabling edge indexes")
        for _, edge_table in self._iter_edge_tables():
            if not edge_table.cols.source.is_indexed:
                create_col_index(edge_table.cols.source)
            if not edge_table.cols.sink.is_indexed:
                create_col_index(edge_table.cols.sink)
            edge_table.enable_mask_index()
            edge_table.flush()

    def _update_partitions(self):
        logger.debug("Updating partitions!")
        n_regions = len(self.regions)
        if n_regions == 0:
            return

        logger.debug("Partition strategy: {}".format(self._partition_strategy))
        logger.debug("Regions: {}".format(n_regions))

        partition_breaks = []
        if self._partition_strategy == 'auto':
            size = max(1000, int(n_regions / 100))
            self._partition_strategy = size

        if self._partition_strategy == 'chromosome':
            previous_chromosome = None
            for i, region in enumerate(self.regions(lazy=True)):
                if region.chromosome != previous_chromosome and previous_chromosome is not None:
                    partition_breaks.append(i)
                previous_chromosome = region.chromosome
        elif _is_index(self._partition_strategy):
            for i in range(int(self._partition_strategy), n_regions, int(self._partition_strategy)):
                partition_breaks.append(i)
        elif isinstance(self._partition_strategy, (list, tuple, np.ndarray)):
            # explicit breaks, e.g. read back from a file as a numpy array
            partition_breaks = [int(b) for b in self._partition_strategy]
            self._partition_strategy = partition_breaks
        else:
            raise ValueError("{} is not a valid partition strategy!".format(self._partition_strategy))

        logger.debug("Partition breaks: {}".format(partition_breaks))
        self._partition_breaks = partition_breaks
        try:
            self.meta['partition_strategy'] = self._partition_strategy
            self.meta['partition_breaks'] = partition_breaks
        except tables.FileModeError:
            pass

    def _update_field_names(self):
        """
        Set internal object variables related to edge table field names.
        """
        edge_table = self._edge_table(0, 0)

        # update field names
        self._source_field_ix = 0
        self._sink_field_ix = 0
        self.field_names = []
        self._field_names_dict = dict()
        self._edge_field_defaults = dict()
        for i, name in enumerate(edge_table.colnames):
            if not name.startswith("_"):
                self.field_names.append(name)
            if name == 'source':
                self._source_field_ix = i
            if name == 'sink':
                self._sink_field_ix = i
            self._field_names_dict[name] = i
            self._edge_field_defaults[name] = edge_table.coldescrs[name].dflt

    def _get_edge_table_tuple(self, source, sink):
        if self._regions_dirty:
            # partitions are only defined once the regions are written
            self._flush_regions()

        if source > sink:
            source, sink = sink, source

        source_partition = self._get_partition_ix(source)
        sink_partition = self._get_partition_ix(sink)

        return source_partition, sink_partition

    def _add_edge(self, edge, *args, **kwargs):
        """
        Add an edge to the edge buffer.

        Additional arguments are accepted for compatibility and ignored.
        """
        self._edge_buffer.add_edge(edge)

    def add_edge(self, edge, check_nodes_exist=True, *args, **kwargs):
        if self._regions_dirty:
            # regions must be written before node indices can be checked
            self._flush_regions()
        return RegionPairsContainer.add_edge(self, edge, check_nodes_exist, *args, **kwargs)

    add_edge.__doc__ = RegionPairsContainer.add_edge.__doc__

    def add_edge_from_dict(self, edge, *args, **kwargs):
        self._edge_buffer.add_dict(edge, **kwargs)

    def add_edge_from_list(self, edge, *args, **kwargs):
        if len(edge) < 3:
            self._edge_buffer.add_weight(edge[0], edge[1], **kwargs)
        else:
            self._edge_buffer.add_weight(edge[0], edge[1], weight=edge[2], **kwargs)

    def add_edge_simple(self, source, sink, weight=None, *args, **kwargs):
        self._edge_buffer.add_weight(source, sink, weight=weight, **kwargs)

    def add_edge_from_edge(self, edge, *args, **kwargs):
        self._edge_buffer.add_edge(edge, **kwargs)

    def _add_edge_arrays(self, sources, sinks, weights=None):
        """
        Add many edges given as arrays of region indices (and weights).

        Equivalent to :func:`~RegionPairsTable.add_edge_simple` for each
        edge (other edge fields get their default values), but each edge
        table is written once. Source and sink are stored as given; the
        edge table is chosen by the smaller index, as for single edges.

        :param sources: source region indices
        :param sinks: sink region indices
        :param weights: edge weights, or None for the default weight
        """
        sources = np.asarray(sources, dtype=np.int64)
        sinks = np.asarray(sinks, dtype=np.int64)
        if len(sources) == 0:
            return

        if self._regions_dirty:
            # partitions are only defined once the regions are written
            self._flush_regions()

        edge_buffer = self._edge_buffer
        if not edge_buffer._is_initialised:
            edge_buffer.initialise_buffers()
        if weights is not None and edge_buffer._weight_field is None:
            raise ValueError("Cannot add an edge weight: this object has no weight field")

        if not self._edges_dirty:
            self._edges_dirty = True
            self._disable_edge_indexes()

        for _ in self._append_edge_arrays(sources, sinks, weights):
            pass

    def _append_edge_arrays(self, sources, sinks, weights=None, finished=False):
        """
        Append edges given as arrays to the edge tables, grouped by table.

        Low-level part of :func:`~RegionPairsTable._add_edge_arrays`: it does
        not mark the edges as changed. Yields each edge table after appending
        its rows, so the caller can finish it while it is open.

        :param sources: source region indices (int64 array)
        :param sinks: sink region indices (int64 array)
        :param weights: edge weights, or None for the default weight
        :param finished: If False, new edge tables are created without
                         indexes (for many appends; see
                         :func:`~RegionPairsTable._enable_edge_indexes`).
                         If True, each table must receive all its rows in
                         this call: new tables are created with their
                         indexes, which are updated when the rows are
                         flushed, and the mask index and mask attributes
                         are set for unmasked rows
        """
        sources = np.asarray(sources, dtype=np.int64)
        sinks = np.asarray(sinks, dtype=np.int64)
        if len(sources) == 0:
            return

        if self._regions_dirty:
            self._flush_regions()
        edge_buffer = self._edge_buffer
        if not edge_buffer._is_initialised:
            edge_buffer.initialise_buffers()

        breaks = np.asarray(self._partition_breaks, dtype=np.int64)
        source_partitions = np.searchsorted(breaks, np.minimum(sources, sinks), side='right')
        sink_partitions = np.searchsorted(breaks, np.maximum(sources, sinks), side='right')
        order = np.lexsort((sink_partitions, source_partitions))
        source_partitions, sink_partitions = source_partitions[order], sink_partitions[order]
        run_starts = np.flatnonzero((np.diff(source_partitions) != 0) | (np.diff(sink_partitions) != 0)) + 1
        run_starts = np.concatenate([[0], run_starts, [len(order)]])

        colnames = edge_buffer._colnames
        for start, end in zip(run_starts[:-1], run_starts[1:]):
            ix = order[start:end]
            rows = np.repeat(edge_buffer._template_row, end - start)
            rows[colnames[edge_buffer._source_field]] = sources[ix]
            rows[colnames[edge_buffer._sink_field]] = sinks[ix]
            if weights is not None:
                rows[colnames[edge_buffer._weight_field]] = np.asarray(weights)[ix]
            edge_table = self._edge_table(int(source_partitions[start]), int(sink_partitions[start]),
                                          create_index=finished)
            if finished:
                if edge_table._original_len() > 0:
                    raise ValueError("Edge table {} already has rows".format(edge_table._v_name))
                # what MaskedTable._update_ix sets for unmasked rows
                mask_ixs, masked_length, stats = edge_table._mask_ixs_and_stats_from_masks(
                    rows[edge_table._mask_field])
                rows[edge_table._mask_index_field] = mask_ixs
                edge_table.append(rows)
                edge_table.attrs['masked_length'] = masked_length
                edge_table.attrs['mask_stats'] = stats
            else:
                edge_table.append(rows)
            edge_table.flush(update_index=False)
            yield edge_table

    def add_edges(self, edges, flush=True, *args, **kwargs):
        if self._regions_dirty:
            self._flush_regions()

        for edge in edges:
            self.add_edge(edge)

        if flush:
            self._edge_buffer.flush()
            self._enable_edge_indexes()
            self._flush_edges()

    def _get_partition_ix(self, region_ix):
        """
        Bisect the partition table to get the partition index for a region index.
        """
        return bisect_right(self._partition_breaks, region_ix)

    def _is_partition_covered(self, partition_ix, region_ix_start, region_ix_end):
        """
        True if the (inclusive) region index range covers the whole partition.
        """
        try:
            partition_end = self._partition_breaks[partition_ix] - 1
        except IndexError:
            partition_end = len(self.regions) - 1

        if partition_ix > 0:
            partition_start = self._partition_breaks[partition_ix - 1]
        else:
            partition_start = 0

        if region_ix_start <= partition_start and region_ix_end >= partition_end:
            return True
        return False

    def _edge_subset_rows(self, key=None, *args, **kwargs):
        row_regions, col_regions = self._key_to_regions(key, lazy=False)

        return self._edge_subset_rows_from_regions(
            row_regions, col_regions, *args, **kwargs
        )

    def _edge_subset_rows_from_regions(self, row_regions, col_regions, excluded_filters=0,
                                       *args, **kwargs):
        row_start, row_end = self._min_max_region_ix(row_regions)
        col_start, col_end = self._min_max_region_ix(col_regions)

        row_partition_start = self._get_partition_ix(row_start)
        row_partition_end = self._get_partition_ix(row_end)
        col_partition_start = self._get_partition_ix(col_start)
        col_partition_end = self._get_partition_ix(col_end)

        partition_extracted = set()
        for a in range(row_partition_start, row_partition_end + 1):
            for b in range(col_partition_start, col_partition_end + 1):
                if b < a:
                    i, j = b, a
                else:
                    i, j = a, b

                if (i, j) in partition_extracted:
                    continue
                else:
                    partition_extracted.add((i, j))

                row_covered = self._is_partition_covered(a, row_start, row_end)
                col_covered = self._is_partition_covered(b, col_start, col_end)

                try:
                    edge_table = self._edge_table(i, j, create_if_missing=False)
                except ValueError:
                    continue

                # if we need to get all regions in a table, return the whole thing
                if row_covered and col_covered:
                    for row in edge_table.iterrows(excluded_filters=excluded_filters,
                                                   maskable=self):
                        yield row

                # otherwise only return the subset defined by the respective indices
                else:
                    condition = "(%d < source) & (source < %d) & (% d < sink) & (sink < %d)"
                    condition1 = condition % (row_start - 1, row_end + 1, col_start - 1, col_end + 1)
                    condition2 = condition % (col_start - 1, col_end + 1, row_start - 1, row_end + 1)

                    if row_start > col_start:
                        condition1, condition2 = condition2, condition1

                    overlap = range_overlap(row_start, row_end, col_start, col_end)

                    for edge_row in edge_table.where(condition1, excluded_filters=excluded_filters,
                                                     maskable=self):
                        yield edge_row

                    for edge_row in edge_table.where(condition2, excluded_filters=excluded_filters,
                                                     maskable=self):
                        if overlap is not None:
                            if (overlap[0] <= edge_row['source'] <= overlap[1]) and (
                                    overlap[0] <= edge_row['sink'] <= overlap[1]):
                                continue

                        yield edge_row

    def _row_to_edge(self, row, lazy_edge=None, region_lookup=None, **kwargs):
        """
        Convert an edge table row to an edge.

        :param lazy_edge: If provided, this lazy edge object is pointed to the
                          row and returned instead of creating a new :class:`~Edge`
        :param region_lookup: mapping of region index -> region. If provided,
                              source and sink nodes of non-lazy edges are taken from
                              here instead of being read from file for each edge
                              (see :func:`~RegionPairsTable._region_lookup`)
        """
        if lazy_edge is None:
            source = row["source"]
            sink = row["sink"]
            d = dict()
            for field in self.field_names:
                if field != 'source' and field != 'sink':
                    value = row[field]
                    value = value.decode() if isinstance(value, bytes) else value
                    d[field] = value

            if region_lookup is not None:
                source_node = region_lookup[source]
                sink_node = region_lookup[sink]
            else:
                source_node = self.regions[source]
                sink_node = self.regions[sink]
            return Edge(source_node, sink_node, **d)

        lazy_edge._row = row
        return lazy_edge

    def _region_lookup(self, *ix_ranges):
        """
        Read the regions in the given index ranges with one table read per range.

        :param ix_ranges: tuples (start, end) of region indices, end exclusive
        :return: dict region index -> :class:`~genomic_regions.GenomicRegion`
        """
        lookup = {}
        for start, end in ix_ranges:
            if end <= start:
                continue
            for offset, region in enumerate(self._get_regions(slice(start, end))):
                lookup.setdefault(start + offset, region)
        return lookup

    def _partition_region_range(self, partition_ix):
        """
        Region index range (start, end exclusive) covered by a partition.
        """
        start = self._partition_breaks[partition_ix - 1] if partition_ix > 0 else 0
        if partition_ix < len(self._partition_breaks):
            end = self._partition_breaks[partition_ix]
        else:
            end = len(self._regions)
        return start, end

    def _edges_subset(self, key=None, row_regions=None, col_regions=None,
                      lazy=False, lazy_edge=None, weight_field='weight',
                      writable=False, *args, **kwargs):
        region_lookup = None
        if lazy:
            if lazy_edge is None:
                if writable:
                    lazy_edge = MutableLazyEdge(None, self._regions, _weight_field=weight_field)
                else:
                    lazy_edge = LazyEdge(None, self._regions, _weight_field=weight_field)
        else:
            lazy_edge = None
            row_regions = list(row_regions)
            col_regions = list(col_regions)
            row_start, row_end = self._min_max_region_ix(row_regions)
            col_start, col_end = self._min_max_region_ix(col_regions)
            region_lookup = self._region_lookup((row_start, row_end + 1), (col_start, col_end + 1))

        excluded_filters = kwargs.get('excluded_filters', 0)

        for row in self._edge_subset_rows_from_regions(row_regions, col_regions,
                                                       excluded_filters=excluded_filters):
            yield self._row_to_edge(row, lazy_edge=lazy_edge, region_lookup=region_lookup, **kwargs)

    def _edges_iter(self, lazy=False, lazy_edge=None, weight_field='weight', *args, **kwargs):
        if lazy:
            if lazy_edge is None:
                lazy_edge = LazyEdge(None, self._regions, _weight_field=weight_field)
        else:
            lazy_edge = None

        excluded_filters = kwargs.get('excluded_filters', 0)

        # for non-lazy edges, keep regions of the current source partition and
        # read those of each sink partition once per edge table
        source_partition, source_lookup = None, None
        for (i, j), edge_table in self._iter_edge_tables():
            region_lookup = None
            if not lazy:
                if i != source_partition:
                    source_partition = i
                    source_lookup = self._region_lookup(self._partition_region_range(i))
                if j == i:
                    region_lookup = source_lookup
                else:
                    region_lookup = ChainMap(source_lookup,
                                             self._region_lookup(self._partition_region_range(j)))

            for row in edge_table.iterrows(maskable=self, excluded_filters=excluded_filters):
                yield self._row_to_edge(row, lazy_edge=lazy_edge, region_lookup=region_lookup, **kwargs)

    def edges_dict(self, *args, **kwargs):
        return self._edge_subset_rows(*args, **kwargs)

    def _edges_length(self):
        s = 0
        for _, edge_table in self._iter_edge_tables():
            s += len(edge_table)
        return s

    def _edges_getitem(self, item, *args, **kwargs):
        """
        Bracket access to edges, using region keys as in :func:`~RegionPairsContainer.edges`.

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

    def _update_mappability(self):
        """
        Mark regions with at least one unmasked edge of non-zero weight as
        valid (region field 'valid').

        Edges without a weight field count with the default value.
        """
        logger.info("Updating region mappability")
        mappable = np.zeros(len(self.regions), dtype=bool)
        weight_field = getattr(self, '_default_score_field', None)
        default_value = getattr(self, '_default_value', 1.)

        n_partitions = len(self._partition_breaks or []) + 1
        with RareUpdateProgressBar(max_value=n_partitions * (n_partitions + 1) // 2, prefix='Mappability',
                                   silent=config.hide_progressbars) as pb:
            for (i, j), edge_table in self._iter_edge_tables():
                pb.update(i * n_partitions - i * (i - 1) // 2 + j - i)
                valid = edge_table.col(edge_table._mask_field) == 0
                if weight_field is not None and weight_field in edge_table.colnames:
                    valid &= edge_table.col(weight_field) != 0
                elif default_value == 0:
                    continue
                mappable[edge_table.col('source')[valid]] = True
                mappable[edge_table.col('sink')[valid]] = True

        self.region_data('valid', mappable)

    def filter(self, edge_filter, queue=False, log_progress=not config.hide_progressbars):
        """
        Filter edges in this object by using a
        :class:`~fanc.general.MaskFilter`.

        :param edge_filter: Class implementing :class:`~fanc.general.MaskFilter`.
        :param queue: If True, filter will be queued and can be executed
                      along with other queued filters using
                      :func:`~RegionPairsTable.run_queued_filters`
        :param log_progress: If true, process iterating through all edges
                             will be continuously reported.
        """
        total = 0
        filtered = 0
        if not queue:
            with RareUpdateProgressBar(max_value=sum(1 for _ in self._edges),
                                       silent=not log_progress,
                                       prefix="Filter") as pb:
                for i, (_, edge_table) in enumerate(self._iter_edge_tables()):
                    stats = edge_table.filter(edge_filter, _logging=False)
                    for key, value in stats.items():
                        if key != 0:
                            filtered += stats[key]
                        total += stats[key]
                    pb.update(i)
            if log_progress:
                logger.info("Total: {}. Filtered: {}".format(total, filtered))
            self._update_mappability()
        else:
            self._queued_filters.append(edge_filter)

    def run_queued_filters(self, log_progress=not config.hide_progressbars):
        """
        Run queued filters.

        :param log_progress: If true, process iterating through all edges
                             will be continuously reported.
        """
        total = 0
        filtered = 0
        with RareUpdateProgressBar(max_value=sum(1 for _ in self._edges),
                                   silent=not log_progress,
                                   prefix="Filter") as pb:
            for i, (_, edge_table) in enumerate(self._iter_edge_tables()):
                for f in self._queued_filters:
                    edge_table.queue_filter(f)

                stats = edge_table.run_queued_filters(_logging=False)
                for key, value in stats.items():
                    if key != 0:
                        filtered += stats[key]
                    total += stats[key]
                pb.update(i)
        if log_progress:
            logger.info("Total: {}. Filtered: {}".format(total, filtered))

        self._queued_filters = []
        self._update_mappability()

    def reset_filters(self, log_progress=not config.hide_progressbars):
        with RareUpdateProgressBar(max_value=sum(1 for _ in self._edges),
                                   silent=not log_progress,
                                   prefix="Reset") as pb:
            for i, (_, edge_table) in enumerate(self._iter_edge_tables()):
                edge_table.reset_all_masks(silent=True)
                pb.update(i)
        self._update_mappability()

    def downsample(self, n, file_name=None):
        """
        Sample edges from this object.

        Sampling is always done on uncorrected Hi-C matrices.

        :param n: Sample size or reference object. If n < 1 will be interpreted as
                  a fraction of total reads in this object.
        :param file_name: Output file name for down-sampled object.
        :return: :class:`~RegionPairsTable`
        """
        logger.info("Collecting valid pairs")
        total = sum(int(e.weight) for e in self.edges(lazy=True, norm=False))

        if isinstance(n, string_types) and os.path.exists(os.path.expanduser(n)):
            with load(n) as ref:
                n = sum(e.weight for e in ref.edges(lazy=True, norm=False))
        elif isinstance(n, RegionPairsContainer):
            logger.info("Using reference Hi-C object to downsample")
            n = sum(e.weight for e in n.edges(lazy=True, norm=False))
        else:
            n = float(n)
            if n < 1:
                logger.info("Using fraction of valid pairs to downsample")
                n = n * total
            else:
                logger.info("Using specific number to downsample")
        n = int(n)
        logger.info("Final n: {}/{}".format(n, total))

        logger.info("Determining random sample")
        choice = np.random.choice(total, size=n, replace=False)
        choice.sort()

        logger.info("Adding sampled pairs to new object...")
        new_pairs = self.__class__._new_with_fields_of(self, file_name=file_name, mode='w')
        new_pairs.add_regions(self.regions, preserve_attributes=False)

        # pairs are numbered consecutively, edge by edge: an edge with weight w
        # covers the pair numbers [pairs_counter, pairs_counter + w)
        with RareUpdateProgressBar(max_value=total) as pb:
            choice_counter = 0
            pairs_counter = 0
            for edge in self.edges(lazy=True, norm=False):
                if choice_counter >= n:
                    break

                end = pairs_counter + int(edge.weight)
                new_weight = 0
                while choice_counter < n and choice[choice_counter] < end:
                    new_weight += 1
                    choice_counter += 1
                pairs_counter = end

                if new_weight > 0:
                    new_pairs.add_edge_simple(edge.source, edge.sink, new_weight)
                pb.update(pairs_counter)

        new_pairs.flush()
        return new_pairs

    @classmethod
    def _new_with_fields_of(cls, template, *args, **kwargs):
        """
        Create a new object of this class with the same edge fields as template.

        The edge fields of template are passed as :code:`additional_edge_fields`
        unless that is given explicitly or not supported by the constructor
        (classes that define their own fields).
        """
        if 'additional_edge_fields' not in kwargs:
            try:
                accepts_fields = 'additional_edge_fields' in inspect.signature(cls.__init__).parameters
            except (TypeError, ValueError):
                accepts_fields = False
            if accepts_fields:
                descriptions = template._edge_table(0, 0).coldescrs
                kwargs['additional_edge_fields'] = {name: copy.copy(descriptions[name])
                                                    for name in template.field_names
                                                    if name not in ('source', 'sink')}

        new_object = cls(*args, **kwargs)
        missing = [name for name in template.field_names if name not in new_object.field_names]
        if len(missing) > 0:
            warnings.warn("Edge fields {} are not supported by {} and will not "
                          "be copied".format(missing, cls.__name__))
        return new_object

    @classmethod
    def merge_region_pairs_tables(cls, pairs, check_regions_identical=True,
                                  *args, **kwargs):
        """
        Fast merge of :class:`~RegionPairsTable` objects with identical partitioning
        by copying their edge tables.

        :raises ValueError: if objects are not :class:`~RegionPairsTable` with
                            identical partitions, or regions are not identical
        """
        pairs = list(pairs)
        try:
            for pair in pairs:
                assert isinstance(pair, RegionPairsTable)

            # check partitions are identical
            breaks = [p._partition_breaks for p in pairs]
            for i in range(1, len(breaks)):
                assert np.array_equal(breaks[0], breaks[i])
        except (AttributeError, AssertionError):
            raise ValueError("Partitioning is not identical, cannot "
                             "perform region pairs table merge")

        if check_regions_identical:
            if not RegionPairsContainer.regions_identical(pairs):
                raise ValueError("Regions in pair objects are not identical, cannot perform merge!")
            else:
                logger.info("Regions identical")

        logger.info("Creating merged pairs object")
        kwargs = dict(kwargs)
        kwargs['mode'] = 'w'
        kwargs['partition_strategy'] = [int(b) for b in breaks[0]]
        new_pairs = cls._new_with_fields_of(pairs[0], *args, **kwargs)

        new_pairs.add_regions(all_regions(pairs[0]))
        new_pairs._disable_edge_indexes()

        # create edge tables
        partition_pairs = set()
        for pair in pairs:
            for (source_partition, sink_partition), _ in pair._iter_edge_tables():
                new_pairs._edge_table(source_partition, sink_partition)
                partition_pairs.add((source_partition, sink_partition))

        logger.info("Starting fast pair merge")
        with RareUpdateProgressBar(max_value=len(partition_pairs), prefix='Merge') as pb:
            for i, (source_partition, sink_partition) in enumerate(sorted(partition_pairs)):
                edge_table = new_pairs._edge_table(source_partition, sink_partition)
                fields = [name for name in edge_table.colnames if name in new_pairs.field_names]
                new_row = edge_table.row
                for pair in pairs:
                    if not pair._has_edge_table(source_partition, sink_partition):
                        continue
                    pair_fields = [name for name in fields
                                   if name in pair._edge_table(source_partition, sink_partition).colnames]
                    for row in pair._edge_table(source_partition, sink_partition).iterrows():
                        for field in pair_fields:
                            new_row[field] = row[field]
                        new_row.append()
                edge_table.flush()
                pb.update(i)
        new_pairs._edges_dirty = True

        new_pairs.flush()
        return new_pairs

    @classmethod
    def merge(cls, pairs, *args, **kwargs):
        """
        Merge two or more :class:`~RegionPairsTable` objects.

        :param pairs: list of :class:`~RegionPairsTable`
        :return: merged :class:`~RegionPairsTable`
        """
        pairs = [pair for pair in pairs]
        if not RegionPairsContainer.regions_identical(pairs):
            raise ValueError("Regions in pair objects are not identical, "
                             "cannot perform merge!")

        try:
            return cls.merge_region_pairs_tables(pairs, False, *args, **kwargs)
        except ValueError:
            logger.info("Pair objects not compatible with fast merge, "
                        "performing regular merge")

        kwargs = dict(kwargs)
        kwargs['mode'] = 'w'
        merged_pairs = cls._new_with_fields_of(pairs[0], *args, **kwargs)
        merged_pairs.add_regions(all_regions(pairs[0]))

        # non-lazy, unnormalised edges, so that all edge attributes are copied as stored
        for pair_object in pairs:
            merged_pairs.add_edges(pair_object.edges(lazy=False, norm=False, check_valid=False),
                                   flush=False)
        merged_pairs.flush()

        return merged_pairs

    def subset(self, *regions, **kwargs):
        """
        Subset a Hic object by specifying one or more subset regions.

        :param regions: string or GenomicRegion object(s)
        :param kwargs: Supports
                       file_name: destination file name of subset Hic object;
                       tmpdir: if True works in tmp until object is closed;
                       norm: if True, store normalised edge weights (with
                       unit biases) instead of raw weights and the original biases;
                       additional parameters are passed to
                       :func:`~RegionMatrixTable.edges`
        :return: :class:`~fanc.Hic`
        """
        logger.debug("Subsetting matrix")
        file_name = kwargs.pop("file_name", None)
        tmpdir = kwargs.pop('tmpdir', None)
        norm = kwargs.pop('norm', False)

        new_pairs = self.__class__._new_with_fields_of(self, file_name=file_name, mode='w', tmpdir=tmpdir)

        logger.debug("Adding subset regions")
        ix_converter = {}
        ix = 0
        new_regions = []
        for region_string in regions:
            for region in self.regions(region_string):
                ix_converter[region.ix] = ix
                ix += 1
                new_regions.append(region)
        new_pairs.add_regions(new_regions, preserve_attributes=False)

        logger.debug("Adding subset edges")
        for i, region_string1 in enumerate(regions):
            for j in range(i, len(regions)):
                region_string2 = regions[j]
                for edge in self.edges((region_string1, region_string2), lazy=True, norm=norm, **kwargs):
                    source = ix_converter[edge.source]
                    sink = ix_converter[edge.sink]
                    if source > sink:
                        # regions may be given in any order: keep source <= sink
                        source, sink = sink, source
                    new_pairs.add_edge([source, sink, edge.weight])

        has_biases = hasattr(new_pairs, 'bias_vector')
        new_pairs.flush(update_mappability=not has_biases)

        if has_biases:
            logger.debug("Adding subset bias vector")
            if norm:
                new_pairs.bias_vector(np.ones(len(new_regions)))
            else:
                new_pairs.bias_vector([getattr(r, 'bias', 1.) for r in new_regions])

        return new_pairs


class RegionMatrixTable(RegionMatrixContainer, RegionPairsTable):
    """
    HDF5 implementation of the :class:`~RegionMatrixContainer` interface.
    """

    _classid = 'REGIONMATRIXTABLE'

    def __init__(self, file_name=None, mode='a', tmpdir=None,
                 partition_strategy='auto',
                 additional_region_fields=None, additional_edge_fields=None,
                 default_score_field='weight', default_value=0.0,
                 _table_name_regions='regions', _table_name_edges='edges',
                 _table_name_expected_values='expected_values',
                 _edge_buffer_size=config.edge_buffer_size):

        self._default_score_field = default_score_field
        self._default_value = default_value

        # copies: the caller's field definitions are not modified
        if additional_edge_fields is None:
            additional_edge_fields = {}
        elif not isinstance(additional_edge_fields, dict) and issubclass(additional_edge_fields,
                                                                         tables.IsDescription):
            additional_edge_fields = additional_edge_fields.columns
        additional_edge_fields = dict(additional_edge_fields)
        additional_edge_fields['weight'] = tables.Float64Col(pos=0)

        additional_region_fields = dict(additional_region_fields or {})
        additional_region_fields['valid'] = tables.BoolCol(dflt=True)
        additional_region_fields['bias'] = tables.Float64Col(dflt=1.0)

        RegionPairsTable.__init__(self,
                                  file_name=file_name, mode=mode, tmpdir=tmpdir,
                                  additional_region_fields=additional_region_fields,
                                  additional_edge_fields=additional_edge_fields,
                                  partition_strategy=partition_strategy,
                                  _table_name_regions=_table_name_regions,
                                  _table_name_edges=_table_name_edges,
                                  _edge_buffer_size=_edge_buffer_size)
        RegionMatrixContainer.__init__(self)

        file_exists = False
        if file_name is not None and os.path.exists(os.path.expanduser(file_name)):
            file_exists = True

        # create expected value group
        if file_exists and mode != 'w':
            try:
                self._expected_value_group = self.file.get_node('/', _table_name_expected_values)
            except tables.NoSuchNodeError:
                if mode in ['a', 'r+']:
                    self._expected_value_group = self.file.create_group('/', _table_name_expected_values)
                else:
                    self._expected_value_group = None
        else:
            self._expected_value_group = self.file.create_group('/', _table_name_expected_values)

    def _remove_expected_values(self):
        if self._expected_value_group is not None:
            try:
                self.file.remove_node(self._expected_value_group, 'corrected', recursive=True)
            except tables.NoSuchNodeError:
                pass

            try:
                self.file.remove_node(self._expected_value_group, 'uncorrected', recursive=True)
            except tables.NoSuchNodeError:
                pass

    def _edge_arrays_in_query_order(self, weight_field):
        """
        Source, sink and stored weight of all unmasked edges, in the order in
        which :code:`edges()` (without a key) returns them: chromosome pairs
        in upper-triangle order and, for each pair, the edge tables of the
        pair's partitions, read whole or with the conditions of
        :func:`~RegionPairsTable._edge_subset_rows_from_regions`.

        :return: tuple of arrays (sources, sinks, weights), or None if an edge
                 table has no float64 weight column
        """
        tables_rows = {}
        for key, edge_table in self._iter_edge_tables():
            if weight_field not in edge_table.colnames or \
                    edge_table.coldtypes[weight_field] != np.float64:
                return None
            unmasked = edge_table.col(edge_table._mask_field) == 0
            tables_rows[key] = (edge_table.col('source')[unmasked].astype(np.int64),
                                edge_table.col('sink')[unmasked].astype(np.int64),
                                edge_table.col(weight_field)[unmasked])

        pieces = []
        chromosome_bins = self.chromosome_bins
        chromosomes = list(chromosome_bins)
        for a in range(len(chromosomes)):
            row_start, row_end = chromosome_bins[chromosomes[a]][0], chromosome_bins[chromosomes[a]][1] - 1
            for b in range(a, len(chromosomes)):
                col_start, col_end = chromosome_bins[chromosomes[b]][0], chromosome_bins[chromosomes[b]][1] - 1
                overlap = range_overlap(row_start, row_end, col_start, col_end)

                extracted = set()
                for pa in range(self._get_partition_ix(row_start), self._get_partition_ix(row_end) + 1):
                    for pb in range(self._get_partition_ix(col_start), self._get_partition_ix(col_end) + 1):
                        key = (pb, pa) if pb < pa else (pa, pb)
                        if key in extracted:
                            continue
                        extracted.add(key)
                        rows = tables_rows.get(key)
                        if rows is None:
                            continue
                        sources, sinks, _ = rows

                        if self._is_partition_covered(pa, row_start, row_end) and \
                                self._is_partition_covered(pb, col_start, col_end):
                            pieces.append((key, slice(None)))
                            continue

                        in_rows = lambda x: (row_start - 1 < x) & (x < row_end + 1)
                        in_cols = lambda x: (col_start - 1 < x) & (x < col_end + 1)
                        condition1 = in_rows(sources) & in_cols(sinks)
                        condition2 = in_cols(sources) & in_rows(sinks)
                        if row_start > col_start:
                            condition1, condition2 = condition2, condition1
                        if overlap is not None:
                            condition2 &= ~((overlap[0] <= sources) & (sources <= overlap[1]) &
                                            (overlap[0] <= sinks) & (sinks <= overlap[1]))
                        pieces.append((key, np.flatnonzero(condition1)))
                        pieces.append((key, np.flatnonzero(condition2)))

        if not pieces:
            empty = np.zeros(0, dtype=np.int64)
            return empty, empty, np.zeros(0, dtype=np.float64)
        return tuple(np.concatenate([tables_rows[key][k][ix] for key, ix in pieces]) for k in range(3))

    def _expected_value_sums(self, norm=True):
        """
        Vectorised :func:`~RegionMatrixContainer._expected_value_sums`.

        Edges are read from the edge tables and summed in the same order as
        the edge iterator, so the sums are identical (floating point
        additions in the same order). Falls back to the edge iterator for
        tables without a float64 weight column.
        """
        weight_field = getattr(self, '_default_score_field', None)
        edges = self._edge_arrays_in_query_order(weight_field) if weight_field is not None else None
        if edges is None:
            return RegionMatrixContainer._expected_value_sums(self, norm=norm)
        sources, sinks, weights = edges

        n_regions = len(self.regions)
        if weight_field == 'weight':
            # LazyEdge.weight applies the bias of both regions (other fields are raw)
            if norm and hasattr(self, 'bias_vector'):
                bias = np.asarray(self.bias_vector(), dtype=np.float64)
            else:
                bias = np.ones(n_regions)
            weights = weights * (bias[sources] * bias[sinks])

        chromosome_bins = self.chromosome_bins
        chromosome_of = np.zeros(n_regions, dtype=np.int64)
        chromosome_max_distance = defaultdict(int)
        max_distance = 0
        offsets = {}
        offset = 0
        for c, (chromosome, (start, stop)) in enumerate(chromosome_bins.items()):
            chromosome_of[start:stop] = c
            max_distance = max(max_distance, stop - start)
            chromosome_max_distance[chromosome] = max(chromosome_max_distance[chromosome], stop - start)
            offsets[chromosome] = offset
            offset += stop - start

        # marginals: source, then sink (unless the same region), edge by edge
        marginal_ix = np.column_stack([sources, sinks]).ravel()
        marginal_weights = np.repeat(weights, 2)
        keep = np.ones(len(marginal_ix), dtype=bool)
        keep[1::2] = sources != sinks
        marginals = np.zeros(n_regions)
        np.add.at(marginals, marginal_ix[keep], marginal_weights[keep])

        valid = np.zeros(n_regions, dtype=bool)
        non_default = weights != self._default_value
        valid[sources[non_default]] = True
        valid[sinks[non_default]] = True

        source_chromosomes = chromosome_of[sources]
        intra = source_chromosomes == chromosome_of[sinks]
        inter_weights = weights[~intra]
        # sequential sum starting at 0.0, as in the edge loop
        inter_sums = float(np.cumsum(np.concatenate([[0.0], inter_weights]))[-1])

        distances = np.abs(sinks[intra] - sources[intra])
        intra_weights = weights[intra]
        intra_sums = np.zeros(max_distance)
        np.add.at(intra_sums, distances, intra_weights)

        chromosome_offsets = np.array([offsets[c] for c in chromosome_bins], dtype=np.int64)
        flat_sums = np.zeros(offset)
        np.add.at(flat_sums, chromosome_offsets[source_chromosomes[intra]] + distances, intra_weights)
        chromosome_intra_sums = {chromosome: flat_sums[offsets[chromosome]:offsets[chromosome] + d].tolist()
                                 for chromosome, d in chromosome_max_distance.items()}

        return dict(intra_sums=intra_sums.tolist(), chromosome_intra_sums=chromosome_intra_sums,
                    inter_sums=inter_sums, marginals=marginals.tolist(), valid=valid.tolist(),
                    max_distance=max_distance, chromosome_max_distance=chromosome_max_distance)

    def _flush_edges(self, **kwargs):
        if self._edges_dirty:
           self._remove_expected_values()

        RegionPairsTable._flush_edges(self, **kwargs)

    def set_biases(self, biases):
        # region_data recalculates mappability and expected values
        self.region_data('bias', biases)

    def _cached_expected_values(self, group_name, selected_chromosome=None):
        """
        Expected values and marginals stored in the file, or None if not (fully) available.
        """
        if getattr(self, '_expected_value_group', None) is None:
            return None
        try:
            group = self.file.get_node(self._expected_value_group, group_name)
            marginals = self.file.get_node(group, '__marginals__')[:]
            if selected_chromosome is not None:
                chromosome_expected = self.file.get_node(group, '_' + selected_chromosome)[:]
                return chromosome_expected, marginals, list(self.region_data('valid'))
            intra_expected = self.file.get_node(group, '__intra__')[:]
            inter_expected = self.file.get_node(group, '__inter__')[0]
        except tables.NoSuchNodeError:
            return None

        chromosome_intra_expected = {}
        for node in self.file.iter_nodes(group, classname='Array'):
            if node.name.startswith('_') and not node.name.startswith('__'):
                chromosome_intra_expected[node.name[1:]] = node[:]
        if len(chromosome_intra_expected) == 0:
            return None

        return (intra_expected, chromosome_intra_expected, inter_expected,
                marginals, list(self.region_data('valid')))

    def _save_expected_values(self, group_name, intra_expected, chromosome_intra_expected,
                              inter_expected, marginals):
        if getattr(self, '_expected_value_group', None) is None:
            return

        logger.debug("Attempting to save expected values and marginals to file")
        try:
            try:
                logger.debug("Removing old expected value vectors")
                self.file.remove_node(self._expected_value_group, group_name, recursive=True)
            except tables.NoSuchNodeError:
                pass

            logger.debug("Creating expected value group")
            group = self.file.create_group(self._expected_value_group, group_name)

            logger.debug("Saving intra-chromosomal expected values")
            self.file.create_array(group, '__intra__',
                                   np.array(intra_expected), "Intra-chromosomal expected values")
            logger.debug("Saving inter-chromosomal expected values")
            self.file.create_array(group, '__inter__',
                                   np.array([inter_expected]), "Inter-chromosomal expected value")
            logger.debug("Saving marginals")
            self.file.create_array(group, '__marginals__',
                                   np.array(marginals), "Marginals")

            for chromosome, values in chromosome_intra_expected.items():
                logger.debug("Saving intra-chromosomal expected values {}".format(chromosome))
                self.file.create_array(group, '_' + chromosome,
                                       np.array(values), "Intra-chromosomal expected "
                                                         "value {}".format(chromosome))
        except tables.FileModeError:
            warnings.warn("Matrix file opened in read-only mode, "
                          "cannot save expected values to object. "
                          "Run 'fanc expected <matrix_file>' on the "
                          "command line or in Python "
                          "use mode 'a' to add expected values to "
                          "an existing object. The results of the current "
                          "computation are not affected if you don't "
                          "do this, but it will speed things up in the future.")

    def expected_values_and_marginals(self, selected_chromosome=None, norm=True,
                                      force=False, *args, **kwargs):
        group_name = 'corrected' if norm else 'uncorrected'

        if not force:
            cached = self._cached_expected_values(group_name, selected_chromosome=selected_chromosome)
            if cached is not None:
                return cached

        sums = self._expected_value_sums(norm=norm)
        valid = sums['valid']
        if norm:
            # The edge pass determines the current mappability of the (normalised)
            # matrix. Use it for counting possible contacts, since the stored region
            # flags may be outdated (e.g. after filtering), and store it.
            mappability = valid
            try:
                self.region_data('valid', valid)
            except (OSError, KeyError, tables.FileModeError):  # older Hic versions, read-only files
                pass
        else:
            # Region mappability is defined on the normalised matrix (e.g. rows
            # removed by matrix balancing); keep it rather than overwriting it with
            # the mappability of the raw counts.
            mappability = None
            valid = list(self.region_data('valid'))

        intra_expected, chromosome_intra_expected, inter_expected = \
            self._expected_values_from_sums(sums, mappability=mappability)
        marginals = sums['marginals']

        self._save_expected_values(group_name, intra_expected, chromosome_intra_expected,
                                   inter_expected, marginals)

        if selected_chromosome is not None:
            return chromosome_intra_expected[selected_chromosome], marginals, valid

        return intra_expected, chromosome_intra_expected, inter_expected, marginals, valid

    def _update_mappability(self):
        # edges or biases changed: all stored expected values are outdated
        self._remove_expected_values()
        _ = self.expected_values_and_marginals(force=True)

    def region_data(self, key, value=None):
        data = RegionPairsTable.region_data(self, key, value)

        if key == 'bias' and value is not None:
            logger.debug("Recalculating mappability and expected values after bias vector change!")
            self._update_mappability()

        return data

    @classmethod
    def merge_region_matrix_tables(cls, matrices, check_regions_identical=True,
                                   *args, **kwargs):
        matrices = list(matrices)
        try:
            for matrix in matrices:
                assert isinstance(matrix, RegionMatrixTable)

            # check partitions are identical
            breaks = [m._partition_breaks for m in matrices]
            for i in range(1, len(breaks)):
                assert np.array_equal(breaks[0], breaks[i])

            if check_regions_identical:
                if not RegionPairsContainer.regions_identical(matrices):
                    raise ValueError("Regions in matrix objects are not "
                                     "identical, cannot perform merge!")
                else:
                    logger.info("Regions identical")
        except (AttributeError, AssertionError) as e:
            logger.error(e)
            raise ValueError("Partitioning is not identical, cannot "
                             "perform region pairs table merge")

        logger.info("Creating merged matrix object")
        kwargs = dict(kwargs)
        kwargs['mode'] = 'w'
        kwargs['partition_strategy'] = [int(b) for b in breaks[0]]

        new_matrix = cls(*args, **kwargs)

        logger.info("Adding regions to merged matrix")
        new_matrix.add_regions(all_regions(matrices[0]))

        if hasattr(new_matrix, 'bias_vector'):
            # the merged contacts are raw counts: the biases of the inputs do
            # not apply to them (validity is recalculated when flushing)
            if any(hasattr(m, 'bias_vector') and not np.all(np.asarray(m.bias_vector()) == 1)
                   for m in matrices):
                warnings.warn("The merged matrix is not normalised: the biases of the input "
                              "matrices do not apply to the merged contacts. Please normalise "
                              "the merged matrix again.")
            new_matrix.region_data('bias', np.ones(len(new_matrix.regions)))

        logger.info("Preparing internal file structure")
        # create edge tables
        partition_pairs = set()
        for matrix in matrices:
            for (source_partition, sink_partition), _ in matrix._iter_edge_tables():
                new_matrix._edge_table(source_partition, sink_partition)
                partition_pairs.add((source_partition, sink_partition))

        new_matrix._disable_edge_indexes()

        default_field = getattr(new_matrix, '_default_score_field', 'weight')
        logger.info("Starting fast matrix merge")
        with RareUpdateProgressBar(max_value=len(partition_pairs), prefix="Merge") as pb:
            for i, (source_partition, sink_partition) in enumerate(partition_pairs):
                edges = defaultdict(int)
                for matrix in matrices:
                    if not matrix._has_edge_table(source_partition, sink_partition):
                        continue

                    for row in matrix._edge_table(source_partition, sink_partition).iterrows():
                        edges[(row['source'], row['sink'])] += row[default_field]

                edge_table = new_matrix._edge_table(source_partition, sink_partition)
                new_row = edge_table.row
                for (source, sink), weight in edges.items():
                    new_row['source'] = source
                    new_row['sink'] = sink
                    new_row[default_field] = weight
                    new_row.append()
                edge_table.flush()
                pb.update(i)
        logger.info("Done merging matrices")
        new_matrix._edges_dirty = True

        logger.debug("Flushing changes to file")
        new_matrix.flush()
        logger.debug("Done flushing changes to file")

        return new_matrix

    @classmethod
    def merge(cls, matrices, *args, **kwargs):
        """
        Merge multiple :class:`~RegionMatrixContainer` objects.

        Merging is done by adding the weight of edges in each object.

        :param matrices: list of :class:`~RegionMatrixContainer`
        :return: merged :class:`~RegionMatrixContainer`
        """
        matrices = [matrix for matrix in matrices]
        if not RegionPairsContainer.regions_identical(matrices):
            raise ValueError("Regions in matrix objects are not identical, "
                             "cannot perform merge!")

        try:
            return cls.merge_region_matrix_tables(matrices, check_regions_identical=False,
                                                  *args, **kwargs)
        except ValueError:
            logger.info("Pair objects not compatible with fast merge, "
                        "performing regular merge")

        logger.info("Adding {} regions to merged matrix".format(len(matrices[0].regions)))
        kwargs = dict(kwargs)
        kwargs['mode'] = 'w'
        merged_matrix = cls(*args, **kwargs)
        merged_matrix.add_regions(all_regions(matrices[0]), preserve_attributes=False)

        default_field = getattr(merged_matrix, '_default_score_field', 'weight')

        logger.info("Adding edges to merged matrix")
        chromosomes = merged_matrix.chromosomes()
        lc = len(chromosomes)
        with RareUpdateProgressBar(max_value=int((lc ** 2 + lc) / 2), prefix="Merge") as pb:
            chromosome_pair_ix = 0
            for i in range(len(chromosomes)):
                chromosome1 = chromosomes[i]
                for j in range(i, len(chromosomes)):
                    chromosome2 = chromosomes[j]
                    logger.debug("Adding edges from {} vs {}".format(chromosome1, chromosome2))
                    chromosome_pair_ix += 1

                    edges = defaultdict(int)
                    for matrix_object in matrices:
                        for edge in matrix_object.edges((chromosome1, chromosome2),
                                                        lazy=True, norm=False, check_valid=False):
                            source, sink = edge.source, edge.sink
                            if source > sink:
                                source, sink = sink, source
                            edges[source, sink] += getattr(edge, default_field)

                    merged_matrix.add_edges(([source, sink, weight]
                                             for (source, sink), weight in edges.items()),
                                            flush=False)
                    pb.update(chromosome_pair_ix)

        merged_matrix.flush()
        return merged_matrix


class RegionMatrix(np.ma.MaskedArray):
    """
    Subclass of :class:`~np.ma.masked_array` with genomic region support.

    Objects of this type are returned by :class:`~RegionMatrixContainer.matrix`.
    :class:`~RegionMatrix` supports subsetting by :class:`~fanc.GenomicRegion`
    and region strings of the form :code:`<chromosome>[:<start>-<end>]`.

    .. code::

        import fanc
        hic = fanc.load("output/hic/binned/fanc_example_1mb.hic")

        m = hic.matrix(('chr18', 'chr18'))
        type(m)  # fanc.matrix.RegionMatrix

        m_sub = m['chr18:1-5mb', 'chr18:1-10mb']
        type(m_sub)  # fanc.matrix.RegionMatrix
        m.shape  # 5, 10
        m_sub.row_regions  # [chr18:1-1000000, chr18:1000001-2000000,
                           #  chr18:2000001-3000000, chr18:3000001-4000000,
                           #  chr18:4000001-5000000]

    If the associated row or col regions have a :code:`False` :code:`valid`
    attribute, the rows/cols of the ::class:`~RegionMatrix` will be masked.

    .. attribute:: row_regions

        A list of regions matching the first matrix dimension

    .. attribute:: col_regions

        A list of regions matching the second matrix dimension
    """
    def __new__(cls, input_matrix, row_regions=None, col_regions=None,
                mask=True, *args, **kwargs):
        obj = np.asarray(input_matrix).view(cls, *args, **kwargs)
        obj.set_row_regions(row_regions)
        obj.set_col_regions(col_regions)
        obj._do_mask = mask
        if mask:
            obj._apply_mask()
        return obj

    def __reduce__(self):
        return (_rebuild_region_matrix,
                (np.asarray(self.data), np.ma.getmaskarray(self).copy(),
                 self.row_regions, self.col_regions, getattr(self, '_do_mask', True)))

    def _apply_mask(self):
        if self.row_regions is None or self.col_regions is None or self.ndim != 2:
            return

        mask = np.zeros(self.shape, dtype=bool)

        try:
            row_offset = self.row_regions[0].ix
            col_offset = self.col_regions[0].ix
        except IndexError:
            return

        for regions in (self.row_regions, self.col_regions):
            for region in regions:
                valid = getattr(region, 'valid', True)
                if not valid:
                    row_ix = region.ix - row_offset
                    if 0 <= row_ix < self.shape[0]:
                        mask[row_ix] = True

                    col_ix = region.ix - col_offset
                    if 0 <= col_ix < self.shape[1]:
                        mask[:, col_ix] = True

        self.mask = mask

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
        self._row_trees = None  # built on first use

    def set_col_regions(self, regions):
        self.col_regions = regions
        self._col_trees = None  # built on first use

    @property
    def _row_region_trees(self):
        return self._region_trees(0)

    @property
    def _col_region_trees(self):
        return self._region_trees(1)

    def _region_trees(self, axis):
        """
        Interval trees for the row (axis=0) or column (axis=1) regions, built on demand.
        """
        regions = self.row_regions if axis == 0 else self.col_regions
        if regions is None:
            return None
        tree_attribute = '_row_trees' if axis == 0 else '_col_trees'
        trees = getattr(self, tree_attribute, None)
        if trees is None:
            trees = self._interval_tree_regions(regions)
            setattr(self, tree_attribute, trees)
        return trees

    def _regions_from(self, obj):
        """
        Row and column regions of obj, if they match the shape of this matrix.
        """
        row_regions = getattr(obj, 'row_regions', None)
        col_regions = getattr(obj, 'col_regions', None)
        if row_regions is not None and col_regions is not None and self.ndim == 2 and \
                self.shape == (len(row_regions), len(col_regions)):
            return row_regions, col_regions
        return None, None

    def __array_finalize__(self, obj):
        np.ma.MaskedArray.__array_finalize__(self, obj)

        # regions only carry over to arrays of the same shape (e.g. copies and
        # element-wise operations); indexing sets the regions of the result itself.
        # The mask is inherited through numpy's masked array machinery.
        row_regions, col_regions = self._regions_from(obj)
        self.set_row_regions(row_regions)
        self.set_col_regions(col_regions)
        self._do_mask = getattr(obj, '_do_mask', True)

    def _update_from(self, obj):
        np.ma.MaskedArray._update_from(self, obj)
        if getattr(self, 'row_regions', None) is None:
            row_regions, col_regions = self._regions_from(obj)
            self.set_row_regions(row_regions)
            self.set_col_regions(col_regions)

    def transpose(self, *axes):
        out = np.ma.MaskedArray.transpose(self, *axes)
        if isinstance(out, RegionMatrix) and self.ndim == 2 and \
                (len(axes) == 0 or tuple(np.ravel(axes)) == (1, 0)):
            out.set_row_regions(self.col_regions)
            out.set_col_regions(self.row_regions)
        return out

    @property
    def T(self):
        return self.transpose()

    def _vector_axis(self):
        """
        For a 1D matrix (a single row or column): 0 if its entries correspond
        to the row regions, 1 if to the column regions, None if unknown.
        """
        rows, cols = self.row_regions, self.col_regions
        if cols is not None and len(cols) == self.shape[0] and (rows is None or len(rows) == 1):
            return 1
        if rows is not None and len(rows) == self.shape[0]:
            return 0
        return None

    def _getitem_vector(self, index):
        axis = self._vector_axis()
        if isinstance(index, tuple) and len(index) == 1:
            index = index[0]
        if axis is not None and not isinstance(index, tuple):
            index = self._convert_key(index, self._region_trees(axis))

        out = np.ma.MaskedArray.__getitem__(self, index)
        if not isinstance(out, RegionMatrix):
            return out

        rows, cols = self.row_regions, self.col_regions
        if axis is None or isinstance(index, tuple):
            rows, cols = None, None
        elif axis == 0:
            rows = _select_regions(rows, index)
        else:
            cols = _select_regions(cols, index)
        out.set_row_regions(rows)
        out.set_col_regions(cols)
        return out

    def __getitem__(self, index):
        if self.ndim == 1:
            return self._getitem_vector(index)

        try:
            all_cols = slice(0, len(self.col_regions), 1)
        except (AttributeError, TypeError):
            try:
                all_cols = slice(0, self.shape[1], 1)
            except IndexError:
                all_cols = None

        # convert string types into region indexes
        if isinstance(index, tuple):
            if len(index) == 2:
                row_key = self._convert_key(index[0], self._region_trees(0))
                col_key = self._convert_key(index[1], self._region_trees(1))
                index = (row_key, col_key)
            elif len(index) == 1:
                row_key = self._convert_key(index[0], self._region_trees(0))
                col_key = all_cols
                index = (row_key, )
            else:
                col_key = all_cols
                row_key = index
                index = row_key
        else:
            row_key = self._convert_key(index, self._region_trees(0))
            col_key = all_cols
            index = row_key

        out = np.ma.MaskedArray.__getitem__(self, index)

        if not isinstance(out, np.ndarray):
            return out

        # get regions
        row_regions = _select_regions(self.row_regions, row_key)
        col_regions = _select_regions(self.col_regions, col_key)

        if isinstance(row_regions, GenomicRegion):
            row_regions = [row_regions]
        if isinstance(col_regions, GenomicRegion):
            col_regions = [col_regions]

        if isinstance(out, RegionMatrix):
            out.set_row_regions(row_regions)
            out.set_col_regions(col_regions)

        return out

    def __getslice__(self, start, stop):
        return self.__getitem__(slice(start, stop))

    def _convert_key(self, key, region_trees):
        if isinstance(key, string_types):
            key = GenomicRegion.from_string(key)

        if isinstance(key, GenomicRegion):
            if region_trees is None:
                raise ValueError("Cannot select region {}: this matrix has no regions".format(key))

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


def _select_regions(regions, key):
    """
    Regions selected by a numpy index (int, slice, integer or boolean array),
    or None if the key does not select regions.
    """
    if regions is None:
        return None
    try:
        return regions[key]
    except TypeError:
        pass
    try:
        key = np.asarray(key)
    except Exception:
        return None
    if key.ndim != 1:
        return None
    if key.dtype == bool and len(key) == len(regions):
        return [region for region, selected in zip(regions, key) if selected]
    if np.issubdtype(key.dtype, np.integer):
        return [regions[i] for i in key]
    return None


def _rebuild_region_matrix(data, mask, row_regions, col_regions, do_mask):
    """Unpickle a :class:`~RegionMatrix`."""
    m = RegionMatrix(data, row_regions=row_regions, col_regions=col_regions, mask=False)
    m.mask = mask
    m._do_mask = do_mask
    return m
