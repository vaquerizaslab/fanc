# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project

FAN-C (Framework for the ANalysis of C-like data) is a Python library plus two CLIs (`fanc`, `fancplot`) for processing and visualising Hi-C data, from FASTQ/SAM through filtered read pairs to binned, normalised matrices and downstream analyses such as compartments, insulation/TADs, loops, aggregate plots and comparisons. User documentation: https://fan-c.readthedocs.io.

## Commands

```bash
# Install for development. This builds the Cython extension fanc.tools.sambam (needs cython + a C compiler)
pip install -e .

# Rebuild only the extension in place (e.g. after editing sambam.pyx or natural_cmp.c without installing)
python -c "from setuptools import setup; setup()" build_ext --inplace

# Run the tests (pyproject.toml sets testpaths = fanc/test)
pytest
pytest fanc/test/test_matrix.py
pytest fanc/test/test_matrix.py::TestRegionMatrix::test_foo   # a single test
pytest -k "insulation"

# Clean build artifacts
rm -rf build dist *.egg-info

# Build docs (Sphinx sources in docsrc/; docs/ holds pre-built HTML output)
cd docsrc && make html
```

The repo has no linter configuration or CI config. Mapping and SAM handling need external tools on PATH (bowtie2, bwa, bwa-mem2, samtools/sambamba), and their paths can be set in the config file.

`fanc/legacy/` is an older code tree with its own tests. Nothing in the main package imports it, and the default `pytest` run (`fanc/test`) does not collect it.

## Architecture

### On-disk objects: PyTables HDF5 + class registry
Nearly every persistent FAN-C object (`Hic`, `ReadPairs`, `Genome`, `ABCompartmentMatrix`, `InsulationScores`, `FoldChangeMatrix`, …) is an HDF5 file accessed through PyTables:

- `fanc/general.py` holds `FileBased`, the base class for every HDF5 file. It handles open modes, context-manager use, `tmpdir=` (copy the file to a temp directory, work there, copy it back), and `meta` attributes. `Maskable`, `MaskedTable` and `MaskFilter` implement **non-destructive filtering**: rows are masked with a mask ID instead of being deleted, and filter statistics are recorded.
- `MetaFileBased` (the metaclass of `FileBased`) registers every subclass that defines a new `_classid` in `fanc/registry.py:class_id_dict`. The `_classid` is written into the file's `meta_information` node. **A new persistent class must define a unique `_classid`**, and the module that defines it must be imported somewhere, because `fanc/__init__.py` does those imports. Without both, `fanc.load()` cannot find the class.
- `fanc.load()` (`fanc/tools/load.py`) is the universal loader. It tries these in order: a FAN-C HDF5 file (via `_classid`), a Cooler file (`compatibility/cooler.py`), a Juicer `.hic` file (`compatibility/juicer.py`), and finally `genomic_regions.load` for BED, GFF, BigWig, Tabix and similar formats.

### Core class hierarchy
Genomic regions come from the external `genomic_regions` package (`GenomicRegion`, `RegionBased`). FAN-C builds on it in layers:

- `regions.py` defines `RegionBasedWithBins` and `RegionsTable` (regions stored in HDF5), plus `Genome` and `Chromosome`.
- `matrix.py` holds the central abstractions:
  - `RegionPairsContainer` and `RegionMatrixContainer` are abstract, storage-agnostic interfaces (`edges()`, `matrix()`, expected values, O/E and similar).
  - `RegionPairsTable` and `RegionMatrixTable` are the HDF5 implementations. They store edges partitioned by chromosome pair and write through `TableBuffer`.
  - `RegionMatrix` is a subclass of `np.ma.MaskedArray` that carries row and column regions.
- `pairs.py` defines `ReadPairs`, which subclasses `RegionPairsTable` and holds fragment-level read pairs. It also contains the read-pair generators (SAM/BAM, HiC-Pro, 4DN pairs, txt) and the read filters and pair filters.
- `hic.py` defines `Hic`, which subclasses `RegionMatrixTable` and holds the binned matrix, along with the `HicEdgeFilter` classes and normalisation (ICE, KR, vanilla coverage).
- `compatibility/` implements the same container interfaces over Cooler and Juicer files, so analysis and plotting code works on any of the three formats.

Because analysis code is written against the container interfaces, new analyses should accept any `RegionMatrixContainer` and should not assume a `Hic`.

### Pipeline stages
`map.py` (iterative mapping with bowtie2/bwa, multiprocess) → `pairs.py` (`ReadPairs`: load SAM/BAM, filter) → `hic.py` (`Hic`: bin, filter, balance) → `architecture/` (compartments, domains/insulation, aggregate, comparisons) and `peaks.py` (Rao-style loop calling).

Heavy steps use `multiprocessing` worker/queue patterns with a `WorkerMonitor` (see `map.py`, `pairs.py`, `hic.py`).

### CLIs
- Packaging is configured entirely in `pyproject.toml` (setuptools backend; there is no `setup.py`). The `fanc` and `fancplot` executables are `[project.scripts]` entry points to `main()` in `fanc/commands/fanc_cli.py` and `fanc/commands/fancplot_cli.py`. Without installing, run them as `python -m fanc` and `python -m fanc.commands.fancplot_cli`.
- `fanc_cli.py` parses global options and then dispatches by name: `fanc <subcommand>` calls `fanc.commands.fanc_commands.<subcommand>(argv)`, with `-` replaced by `_`. Each subcommand is a pair of functions, `<name>_parser()` and `<name>(argv, **kwargs)`, and the heavy imports happen inside the command function to keep CLI startup fast. **To add a subcommand, add both functions.** No other registration is needed, but also add the name to the help text in `fanc_parser()`.
- `fanc auto` (`commands/auto.py`) builds and runs a whole pipeline of `fanc` subcommands, with task dependencies and parallelism.
- `fancplot_cli.py` follows the same pattern, using `commands/fancplot_commands.py` and `fancplot_command_parsers.py`. Plot classes are in `fanc/plotting/`: `base_plotter.py` and `plotter.py` (`GenomicFigure` stacks plots that share genomic coordinates), and `hic_plotter.py`.

### Configuration
`fanc/config.py` merges the YAML file `fanc.conf` from several locations: CWD, `$FANC_CONF`, `~/fanc.conf`, `~/.fanc.conf`, `~/.config/fanc.conf` (or `~/.config/fanc/fanc.conf`) and `/etc/fanc/fanc.conf`. It covers edge buffer size, HDF5 compression, mapper paths and plotting defaults. Access it with `from fanc.config import config`.

## Conventions

- Test data lives next to the tests in `fanc/test/test_<module>/` and is located via `os.path.dirname(os.path.realpath(__file__))`.
- The version is defined only in `pyproject.toml` (`[project] version`). `fanc.__version__` reads it from there in a source checkout and from the installed package metadata otherwise. On release, bump it there and add an entry at the top of `CHANGELOG`. Commits usually read "Version bump and changelog update".
