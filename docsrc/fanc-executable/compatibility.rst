.. _compatibility:


*******************************************
Working with Cooler, Juicer, and text files
*******************************************

FAN-C is fully compatible with Hi-C files from Cooler (``.cool`` and ``.mcool``) and Juicer (``.hic``).
There is no need to convert them to FAN-C format, you can use them directly in any ``fanc`` command.
Both formats are read with `hictkpy <https://github.com/paulsengroup/hictkpy>`_.
Text files, such as HiC-Pro output or 4D Nucleome pairs files must be converted to FAN-C format
before they can be used in any commands


###############################
Cooler ``.cool`` and ``.mcool``
###############################


``.mcool`` files are multi-resolution, i.e. they contain matrices for not just
one, but multiple resolutions. Therefore there is a special ``@`` syntax for using these files,
which allow you to set the resolution which should be used for this analysis:

.. code::

   /path/to/cooler.mcool@<resolution>

For example, to load matrices at one megabase resolution

.. code::

   /path/to/cooler.mcool@1mb

Both human-readable resolutions such as ``100kb``, ``1mb``, etc, and integers like ``100000`` and ``1000000``
are supported. Note that the resolution of your choice must be available in the object, which is
generated outside of FAN-C.

Cooler URIs such as ``/path/to/cooler.mcool::/resolutions/1000000`` are also supported.
If you do not specify a resolution for a multi-resolution file, FAN-C uses the coarsest
resolution in the file and warns you about it.

By default, FAN-C normalises Cooler matrices with the balancing weights in the ``weight``
column of the bin table (as written by ``cooler balance``). If the file has no ``weight``
column, raw counts are used. To use other balancing weights stored in the file, or raw
counts (``NONE``), add ``@<norm>`` after the resolution:

.. code::

   /path/to/cooler.mcool@1mb@weight

.. note::

   Cooler files do not store expected values. FAN-C functions that need them calculate them
   the first time they are needed, in one pass over the file, and keep them for the lifetime
   of the loaded object.


#####################
Juicer ``.hic`` files
#####################


``.hic`` files are multi-resolution, i.e. they contain matrices for not just
one, but multiple resolutions. Therefore there is a special ``@`` syntax for using these files,
which allow you to set the resolution which should be used for this analysis:

.. code::

   /path/to/juicer.hic@<resolution>

For example, to load matrices at one megabase resolution

.. code::

   /path/to/juicer.hic@1mb

Both human-readable resolutions such as ``100kb``, ``1mb``, etc, and integers like ``100000`` and ``1000000``
are supported. Note that the resolution of your choice must be available in the object, which is
generated outside of FAN-C.


~~~~~~~~~~~~~~~~~~~~~~~~
Choosing a normalisation
~~~~~~~~~~~~~~~~~~~~~~~~

Juicer files can store several normalisations, such as ``KR`` (Knight-Ruiz matrix balancing),
``SCALE``, ``VC`` (vanilla coverage) and ``VC_SQRT`` (square root vanilla coverage). You can choose
the normalisation by adding another ``@<norm>`` to the file name like this:

.. code::

   /path/to/juicer.hic@1mb@VC

This is optional. If you do not specify a normalisation, ``KR`` is used for ``.hic`` files up to
version 8 and ``SCALE`` for version 9 files. If that normalisation is missing from the file,
FAN-C warns and uses raw counts. Use ``@NONE`` to work with raw counts. The same syntax works
for Cooler files.

FAN-C calculates expected values for Juicer files itself, in the same way as for FAN-C and
Cooler files, rather than using the expected values stored in the ``.hic`` file.


##########
Text files
##########

Text files from HiC-Pro or a similar format can be loaded with ``fanc from-txt`` (see :ref:`fanc_from_txt`).
4D nucleome files, which contain read pair entries, can be loaded with ``fanc pairs`` (see :ref:`fanc-pairs`).