"""
Track plots in fanc/plotting/plotter.py, the fancplot plot commands
(fanc/commands/fancplot_commands.py) and the fancplot launcher (fanc/commands/fancplot_cli.py).

Regression tests name their finding ID (AUDIT.md section 18).
"""
import contextlib
import logging
import os
import subprocess
import sys
import warnings

import matplotlib
matplotlib.use('Agg')
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pytest

import fanc
import fanc.plotting as fancplot
from fanc.architecture.domains import InsulationScores
from fanc.commands import fancplot_cli, fancplot_commands

TEST_DIR = os.path.dirname(os.path.realpath(__file__))
HIC_FILE = os.path.join(TEST_DIR, 'test_matrix', 'cerevisiae.chrI.HindIII_upgrade.hic')
REGION = 'chrI:20000-120000'
WINDOWS = [10000, 20000, 30000]


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close('all')


@pytest.fixture(scope='module')
def data(tmp_path_factory):
    """BED (scores, strands), GTF (3 genes x 3 exons), BigWig and insulation scores."""
    d = tmp_path_factory.mktemp('tracks')
    files = {}

    files['bed'] = str(d / 'scores.bed')
    with open(files['bed'], 'w') as f:
        for i, start in enumerate(range(0, 200000, 10000)):
            f.write('chrI\t{}\t{}\tr{}\t{}\t{}\n'.format(start, start + 10000, i, i + 1,
                                                       '+' if i % 2 else '-'))

    files['gtf'] = str(d / 'genes.gtf')
    with open(files['gtf'], 'w') as f:
        for g, (start, strand) in enumerate([(30000, '+'), (60000, '-'), (90000, '+')]):
            for e in range(3):
                s = start + e * 3000 + 1
                f.write('chrI\ttest\texon\t{}\t{}\t.\t{}\t.\tgene_id "g{}"; '
                        'transcript_id "t{}";\n'.format(s, s + 999, strand, g, g))
            f.write('chrI\ttest\tgene\t{}\t{}\t.\t{}\t.\tgene_id "g{}"; '
                    'transcript_id "t{}";\n'.format(start + 1, start + 8000, strand, g, g))

    import pyBigWig
    files['bw'] = str(d / 'signal.bw')
    bw = pyBigWig.open(files['bw'], 'w')
    bw.addHeader([('chrI', 230218)])
    starts = list(range(0, 230000, 5000))
    bw.addEntries(['chrI'] * len(starts), starts, ends=[s + 5000 for s in starts],
                  values=[float(i) for i in range(len(starts))])
    bw.close()

    files['ins'] = str(d / 'scores.ins')
    with fanc.load(HIC_FILE, mode='r') as hic:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            ins = InsulationScores.from_hic(hic, WINDOWS, file_name=files['ins'])
        ins.close()
    return files


@pytest.fixture
def ins(data):
    scores = fanc.load(data['ins'], mode='r')
    yield scores
    scores.close()


def draw(plots, region=REGION, **kwargs):
    if not isinstance(plots, list):
        plots = [plots]
    figure = fancplot.GenomicFigure(plots, **kwargs)
    fig, axes = figure.plot(region)
    fig.canvas.draw()
    return fig, axes


def rgba(color):
    return tuple(np.round(mcolors.to_rgba(color), 4))


# -- GenomicVectorArrayPlot (fancplot scores) ---------------------------------

class TestGenomicVectorArrayPlot:
    def test_cells_match_regions_plot2(self, ins):
        """PLOT-2: cells span their regions (were shifted half a bin left)."""
        plot = fancplot.GenomicVectorArrayPlot(ins)
        draw(plot)
        coordinates = plot.collection.get_coordinates()
        rows = plot.hm.row_regions
        assert coordinates.shape == (len(WINDOWS) + 1, len(rows) + 1, 2)
        expected = [r.start for r in rows] + [rows[-1].end]
        assert np.array_equal(coordinates[0, :, 0], expected)
        # one colour per cell
        assert len(plot.collection.get_facecolor()) == len(rows) * len(WINDOWS)

    def test_bands_centred_on_parameters_plot2(self, ins):
        """PLOT-2: one full band per parameter, centred on its value."""
        plot = fancplot.GenomicVectorArrayPlot(ins)
        draw(plot)
        edges = plot.collection.get_coordinates()[:, 0, 1]
        assert np.allclose(edges, [5000, 15000, 25000, 35000])
        assert plot.ax.get_ylim() == (5000, 35000)

    def test_log_bands_plot2(self, ins):
        plot = fancplot.GenomicVectorArrayPlot(ins, y_scale='log')
        draw(plot)
        edges = plot.collection.get_coordinates()[:, 0, 1]
        # inner edges at geometric midpoints, outer bands mirrored in log space
        inner = np.sqrt(np.array(WINDOWS[1:]) * WINDOWS[:-1])
        assert np.allclose(edges[1:-1], inner)
        assert np.isclose(edges[0], WINDOWS[0] ** 2 / inner[0])
        assert np.isclose(edges[-1], WINDOWS[-1] ** 2 / inner[-1])
        assert plot.ax.get_yscale() == 'log'

    def test_colors_match_values(self, ins):
        plot = fancplot.GenomicVectorArrayPlot(ins, colormap='viridis')
        draw(plot)
        facecolors = plot.collection.get_facecolor()
        # cells are ordered row (parameter) by row
        expected = plot.get_color_matrix(np.ma.masked_invalid(plot.hm)).transpose((1, 0, 2))
        assert np.allclose(facecolors, expected.reshape(-1, 4))

    def test_parameter_subset_and_order(self, ins):
        plot = fancplot.GenomicVectorArrayPlot(ins, parameters=[30000, 10000])
        draw(plot)
        assert plot.parameters == [10000, 30000]
        assert plot.hm.shape[1] == 2
        assert np.allclose(plot.hm[:, 0], ins.score_matrix(REGION, [10000])[:, 0], equal_nan=True)

    def test_single_parameter(self, ins):
        plot = fancplot.GenomicVectorArrayPlot(ins, parameters=[20000])
        draw(plot)
        low, high = plot.ax.get_ylim()
        assert low < 20000 < high

    def test_y_coords(self, ins):
        plot = fancplot.GenomicVectorArrayPlot(ins, y_coords=[0, 1, 2, 3])
        draw(plot)
        assert np.allclose(plot.collection.get_coordinates()[:, 0, 1], [0, 1, 2, 3])
        with pytest.raises(ValueError):
            fancplot.GenomicVectorArrayPlot(ins, y_coords=[0, 1])

    def test_refresh_changes_number_of_regions(self, ins):
        plot = fancplot.GenomicVectorArrayPlot(ins)
        draw(plot)
        n = plot.hm.shape[0]
        plot.refresh(fanc.GenomicRegion(chromosome='chrI', start=20000, end=200000))
        assert plot.hm.shape[0] > n
        assert len(plot.collection.get_facecolor()) == plot.hm.shape[0] * len(WINDOWS)

    @pytest.mark.filterwarnings('error')
    def test_genomic_format_plot13(self, ins):
        """PLOT-13: tick labels from a formatter, not fixed labels (UserWarning)."""
        plot = fancplot.GenomicVectorArrayPlot(ins, genomic_format=True)
        draw(plot)
        labels = [t.get_text() for t in plot.ax.get_yticklabels() if t.get_text()]
        assert '10k' in labels and '20k' in labels


# -- LinePlot / BarPlot / RegionPlotBase --------------------------------------

class TestRegionPlots:
    def test_bar_attribute_plot3(self, data):
        """PLOT-3: bar heights come from `attribute`, not always from score."""
        plot = fancplot.BarPlot(data['bed'], attribute='strand')
        draw(plot)
        heights = {p.get_height() for p in plot.ax.patches}
        assert heights == {1.0, -1.0}

    def test_bar_dict_labels_plot3(self, data):
        """PLOT-3 (follow-up): labels of dict data were lost."""
        plot = fancplot.BarPlot({'A': data['bed'], 'B': data['bw']}, colors={'A': 'red', 'B': 'blue'})
        assert plot.labels == ['A', 'B']
        draw(plot)
        legend = plot.ax.get_legend()
        assert [t.get_text() for t in legend.get_texts()] == ['A', 'B']

    def test_bar_geometry(self, data):
        plot = fancplot.BarPlot(data['bed'])
        draw(plot)
        bars = sorted((p.get_x(), p.get_width(), p.get_height()) for p in plot.ax.patches)
        # BED 10000-20000 (score 2) is the 1-based region 10001-20000
        assert (10001, 10000, 2.0) in bars

    @pytest.mark.parametrize('make_plot', [
        lambda d: fancplot.LinePlot([d['bed'], d['bw']], labels=['a', 'b'], fill=False),
        lambda d: fancplot.BarPlot([d['bed'], d['bw']], labels=['a', 'b']),
    ], ids=['line', 'bar'])
    def test_reuse_keeps_colors_plot4(self, data, make_plot):
        """PLOT-4: a plot drawn for a second region (fancplot with several
        regions) kept cycling colours and kept the old figure's lines."""
        plot = make_plot(data)
        legends = []
        for region in [REGION, 'chrI:50000-150000']:
            with fancplot.GenomicFigure([plot]) as figure:
                figure.plot(region)
                legend = plot.ax.get_legend()
                colors = []
                for handle in legend.legend_handles:
                    color = handle.get_color() if hasattr(handle, 'get_xdata') else handle.get_facecolor()
                    colors.append(rgba(mcolors.to_rgb(color)))
                legends.append(colors)
        assert legends[0] == legends[1] == [rgba('red'), rgba('blue')]
        if isinstance(plot, fancplot.LinePlot):
            assert len(plot.lines) == 2
            assert [rgba(line.get_color()) for line in plot.ax.get_lines()] == legends[1]

    def test_reuse_keeps_legend_plot4(self, data):
        """PLOT-4: add_legend() drew a legend only on the first figure."""
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            plot = fancplot.BigWigPlot([data['bw']], names=['signal'])
        for region in [REGION, 'chrI:50000-150000']:
            with fancplot.GenomicFigure([plot]) as figure:
                figure.plot(region)
                assert plot.ax.get_legend() is not None

    def test_exclude_string_plot5(self, data):
        """PLOT-5: exclude with a string value was ignored."""
        plot = fancplot.BarPlot(data['bed'], exclude={'name': 'r3'})
        draw(plot)
        xs = {p.get_x() for p in plot.ax.patches}
        assert 30001 not in xs and 40001 in xs

    def test_include_string_plot5(self, data):
        """PLOT-5: include with a string value dropped every region."""
        plot = fancplot.LinePlot(data['bed'], include={'name': 'r3'}, fill=False)
        draw(plot)
        x = plot.lines[0].get_xdata()
        assert list(x) == [30001, 40000]

    def test_include_exclude_lists(self, data):
        plot = fancplot.BarPlot(data['bed'], include={'name': ['r3', 'r4']},
                                exclude={'name': {'r4'}})
        draw(plot)
        assert [p.get_x() for p in plot.ax.patches] == [30001]

    def test_line_empty_region_plot6(self, data):
        """PLOT-6: LinePlot crashed (IndexError) for a region without data."""
        plot = fancplot.LinePlot(data['bed'])
        draw(plot, region='chrI:210001-220000')
        assert len(plot.lines[0].get_xdata()) == 0
        assert plot.ax.get_xlim() == (210001, 220000)

    def test_line_values(self, data):
        plot = fancplot.LinePlot(data['bed'], style='mid', fill=True)
        draw(plot)
        x, y = plot.lines[0].get_data()
        assert x[0] == 15000 and y[0] == 2.0
        assert len(plot.fills) == 1

    def test_line_bin_size(self, data):
        plot = fancplot.LinePlot(data['bw'], bin_size=20000, fill=False)
        draw(plot)
        x, y = plot.lines[0].get_data()
        assert np.allclose(np.diff(x[::2]), 20000)


class TestBigWigPlot:
    def test_draws_plot7(self, data):
        """PLOT-7: BigWigPlot always crashed (fanc.data does not exist)."""
        with pytest.warns(UserWarning, match='deprecated'):
            plot = fancplot.BigWigPlot(data['bw'])
        draw(plot)
        x, y = plot.lines[0].get_data()
        # step style: 5 kb intervals 1-based, value = interval index
        assert x[0] == 15001 and y[0] == 3.0

    def test_bin_size_plot7(self, data):
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            plot = fancplot.BigWigPlot(fanc.load(data['bw']), bin_size=10000)
        draw(plot, region='chrI:1-40000')
        x, y = plot.lines[0].get_data()
        assert list(x[:4]) == [1, 10000, 10001, 20000]
        assert np.allclose(y[::2], [0.5, 2.5, 4.5, 6.5])


# -- Feature plots ------------------------------------------------------------

class TestFeaturePlots:
    def test_layer_dot_names_plot8(self, tmp_path):
        """PLOT-8: a BED name '.' made the tick labels and ticks differ (ValueError)."""
        bed = str(tmp_path / 'dots.bed')
        with open(bed, 'w') as f:
            f.write('chrI\t30000\t31000\t.\t1\t+\nchrI\t40000\t41000\tA\t1\t-\n')
        plot = fancplot.FeatureLayerPlot(bed)
        draw(plot)
        assert [t.get_text() for t in plot.ax.get_yticklabels()] == ['', 'A']

    def test_layer_geometry(self, data):
        plot = fancplot.FeatureLayerPlot(data['bed'], shadow=False)
        draw(plot)
        xs = sorted((p.get_x(), p.get_width()) for p in plot.ax.patches)
        assert (20001, 10000) in xs

    def test_feature_plot_coordinates_plot18(self, data):
        """PLOT-18: pybedtools features were drawn from their 0-based start."""
        plot = fancplot.GenomicFeaturePlot(data['bed'], label_field=None)
        draw(plot)
        xs = sorted((p.get_x(), p.get_width()) for p in plot.ax.patches)
        assert (20001, 10000) in xs

    def test_highlight_coordinates_plot18(self, data, tmp_path):
        bed = str(tmp_path / 'hl.bed')
        with open(bed, 'w') as f:
            f.write('chrI\t30000\t31000\nchrI\t50000\t50001\n')
        line = fancplot.LinePlot(data['bed'])
        highlight = fancplot.HighlightAnnotation(bed)
        draw([line, highlight])
        assert [(p.get_x(), p.get_width()) for p in highlight.patches] == [(30001, 1000)]
        assert [l.get_xdata()[0] for l in highlight.lines] == [50001]

    def test_feature_score_plot_types_plot14(self, data):
        """PLOT-14: feature_types on a GTF raised TypeError; bars 1 bp too narrow."""
        plot = fancplot.GenomicFeatureScorePlot(data['gtf'], feature_types='exon')
        draw(plot)
        widths = {p.get_width() for p in plot.ax.patches}
        assert widths == {1000}
        assert len(plot.ax.patches) == 9

    def test_feature_score_plot_bed(self, data):
        plot = fancplot.GenomicFeatureScorePlot(data['bed'], annotation_field='strand')
        draw(plot)
        bars = sorted((p.get_x(), p.get_width(), p.get_height()) for p in plot.ax.patches)
        assert (10001, 10000, 2.0) in bars


class TestGenePlot:
    def test_color_score_plot9(self, tmp_path):
        """PLOT-9: the colour scale used max(min, max) instead of the largest
        absolute score, and genes without a score made it NaN (all black)."""
        bed = str(tmp_path / 'genes.bed')
        with open(bed, 'w') as f:
            f.write('chrI\t30000\t31000\tA\t-5\t+\n'
                    'chrI\t60000\t61000\tB\t2\t-\n'
                    'chrI\t90000\t91000\tC\t.\t+\n')
        plot = fancplot.GenePlot(bed, color_score=True, score_colormap='RdBu')
        assert plot.abs_max_score == 5
        draw(plot)
        colors = [rgba(p.get_facecolor()[:3] + (1,)) for p in plot.patches]
        cmap = plt.get_cmap('RdBu')
        assert colors[0] == rgba(cmap(0.0)[:3] + (1,))
        assert colors[1] == rgba(cmap(0.7)[:3] + (1,))
        assert colors[2] == rgba(mcolors.to_rgb(plot.color_neutral) + (1,))

    def test_tiny_region_plot10(self, data):
        """PLOT-10: regions shorter than ~34 bp raised (range() step 0)."""
        plot = fancplot.GenePlot(data['gtf'])
        draw(plot, region='chrI:30001-30020')

    def test_gene_line_spans_all_exons_plot10(self, tmp_path):
        """PLOT-10: the gene line ended at the end of the last-starting exon."""
        gtf = str(tmp_path / 'ov.gtf')
        with open(gtf, 'w') as f:
            f.write('chrI\tt\texon\t30001\t40000\t.\t+\t.\tgene_id "g"; transcript_id "t";\n')
            f.write('chrI\tt\texon\t31001\t32000\t.\t+\t.\tgene_id "g"; transcript_id "t";\n')
        plot = fancplot.GenePlot(gtf)
        draw(plot)
        x = plot.lines[0].get_xdata()
        assert (x[0], x[-1]) == (30001, 40000)

    def test_strand_colors_and_reuse_plot4(self, data):
        plot = fancplot.GenePlot(data['gtf'])
        for region in [REGION, 'chrI:50000-150000']:
            with fancplot.GenomicFigure([plot]) as figure:
                figure.plot(region)
                # only this figure's artists are tracked
                assert all(p.axes is plot.ax for p in plot.patches)
        colors = {rgba(p.get_facecolor()[:3] + (1,)) for p in plot.patches}
        assert colors == {rgba(mcolors.to_rgb('orangered') + (1,)),
                          rgba(mcolors.to_rgb('darkturquoise') + (1,))}

    def test_min_gene_size(self, data):
        plot = fancplot.GenePlot(data['gtf'], min_gene_size=5000)
        draw(plot)
        assert {p.get_width() for p in plot.patches} == {5000}


class TestRepairedPlots:
    def test_regions_values_plot_plot15(self, data):
        """PLOT-15: RegionsValuesPlot called a method that no longer existed."""
        regions = list(fanc.load(data['bed']).regions)
        plot = fancplot.RegionsValuesPlot(regions, {'score': [r.score for r in regions],
                                                    'double': [2 * r.score for r in regions]})
        draw(plot)
        assert len(plot.lines) == 2
        x, y = plot.lines[0].get_data()
        assert x[0] == 10001 and y[0] == 2.0

    def test_genomic_regions_plot_plot15(self, data, ins):
        """PLOT-15: GenomicRegionsPlot used a removed genomic_regions API."""
        plot = fancplot.GenomicRegionsPlot(ins, attributes=['insulation_1*', 'insulation_2*'])
        draw(plot)
        assert [l.get_label() for l in plot.lines] == ['insulation_10000', 'insulation_20000']
        values = ins.score_matrix(REGION, [10000])[:, 0]
        assert np.allclose(plot.lines[0].get_ydata()[::2], values, equal_nan=True)

    def test_genomic_regions_plot_bed(self, data):
        plot = fancplot.GenomicRegionsPlot(data['bed'], names=['bed score'])
        draw(plot)
        assert [l.get_label() for l in plot.lines] == ['bed score']

    def test_old_gene_plot_removed_plot15(self):
        assert not hasattr(fancplot.plotter, 'OldGenePlot')

    def test_virtual4c_refresh_plot16(self):
        """PLOT-16: Virtual4CPlot stored lists of lines; refresh() crashed."""
        with fanc.load(HIC_FILE, mode='r') as hic:
            plot = fancplot.Virtual4CPlot(hic, 'chrI:60000-62000')
            draw(plot)
            assert len(plot.ax.get_lines()) == 1
            plot.refresh(fanc.GenomicRegion(chromosome='chrI', start=30000, end=90000))
            assert len(plot.ax.get_lines()) == 1
            x = plot.lines[0].get_xdata()
            assert x.min() >= 30000 - 5000 and x.max() <= 90000 + 5000

    def test_genomic_data_frame_plot(self):
        import pandas as pd
        import genomic_regions as gr
        df = gr.GenomicDataFrame(pd.DataFrame({'chromosome': ['chrI'] * 3,
                                               'start': [1, 10001, 20001],
                                               'end': [10000, 20000, 30000],
                                               'v': [1., 2., 3.]}))
        plot = fancplot.GenomicDataFramePlot(df, names='v')
        draw(plot, region='chrI:1-30000')
        assert list(plot.lines[0].get_ydata()) == [1., 2., 3.]


# -- fancplot plot commands ---------------------------------------------------

class TestPlotCommands:
    @pytest.fixture(autouse=True)
    def close(self):
        yield
        fancplot_commands.close_files()

    def test_gene_min_gene_size_plot11(self, data):
        """PLOT-11: fancplot gene -m was parsed but not used."""
        plot, args = fancplot_commands.gene(['-m', '5000', data['gtf']])
        assert plot.min_gene_size == 5000

    @pytest.mark.parametrize('values, expected', [
        (['10000', '30000'], [10000, 30000]),
        (['10kb', '20kb'], [10000, 20000]),
        (['20000.0'], [20000]),
    ])
    def test_scores_parameters_plot12(self, data, values, expected):
        """PLOT-12: --parameters passed strings to the plot (TypeError)."""
        plot, args = fancplot_commands.scores([data['ins'], '--parameters'] + values)
        assert plot.parameters == expected
        draw(plot)

    def test_scores_unknown_parameter_plot12(self, data, capsys):
        with pytest.raises(SystemExit):
            fancplot_commands.scores([data['ins'], '--parameters', '15000'])
        assert 'Available parameters: 10000, 20000, 30000' in capsys.readouterr().err

    def test_scores_no_short_parameters_option_plot12(self):
        parser = fancplot_commands.parsers.scores_parser()
        assert '-p' not in parser._option_string_actions

    def test_scores_empty_range(self, data):
        with pytest.raises(SystemExit):
            fancplot_commands.scores(['-r', '1', '5', data['ins']])
        plot, args = fancplot_commands.scores(['-r', '15000', '40000', data['ins']])
        assert plot.parameters == [20000, 30000]

    def test_bar_attribute_command(self, data):
        plot, args = fancplot_commands.bar(['-a', 'strand', data['bed']])
        draw(plot)
        assert {p.get_height() for p in plot.ax.patches} == {1.0, -1.0}

    def test_invalid_bin_size(self, data):
        with pytest.raises(SystemExit):
            fancplot_commands.line(['-b', 'abc', data['bed']])

    def test_close_files(self, data):
        plot, args = fancplot_commands.triangular([HIC_FILE])
        matrix = plot.hic_data
        assert matrix.file.isopen
        fancplot_commands.close_files()
        assert not matrix.file.isopen


# -- fancplot launcher ----------------------------------------------------------

@pytest.fixture
def fancplot_main(monkeypatch):
    """Run the fancplot CLI in-process: main(*argv). Restores the root logger."""
    root = logging.getLogger('')
    handlers, level = list(root.handlers), root.level

    def main(*argv):
        monkeypatch.setattr(sys, 'argv', ['fancplot'] + [str(a) for a in argv])
        try:
            fancplot_cli.FancPlot()
        finally:
            fancplot_commands.close_files()

    yield main
    for handler in root.handlers:
        if handler not in handlers:
            handler.close()
    root.handlers[:] = handlers
    root.setLevel(level)


class TestParseArgumentVector:
    """Splitting of the fancplot argument vector into global and plot arguments.

    Since Python 3.12, parse_known_args assigns the positionals after an unknown
    option to a nargs='*' argument, which reordered "-p gene -m 2000 genes.gtf"
    into "2000 genes.gtf -m" for the plot parser.
    """
    @staticmethod
    def parse(*argv):
        cli = fancplot_cli.FancPlot.__new__(fancplot_cli.FancPlot)
        cli.global_parser = fancplot_cli.fancplot_parsers.fancplot_parser()
        cli.subplot_parser = fancplot_cli.fancplot_parsers.type_parser()
        return cli._parse_argument_vector(list(argv))

    @pytest.mark.parametrize('plot_args', [
        ['-m', '2000', 'genes.gtf'],                 # option with value before the data
        ['genes.gtf', '-m', '2000'],                 # data first
        ['-vmax', '0.1', 'a.hic', '-l', 'b.hic'],    # data between options
        ['--title', 'x y', '-l', 'a.hic'],
        [],
    ])
    def test_plot_arguments_keep_order(self, plot_args):
        global_args, subplots = self.parse('-o', 'out.png', REGION, '-p', 'gene', *plot_args)
        assert subplots == [('gene', plot_args)]
        assert global_args.regions == [REGION]

    def test_several_plots(self):
        _, subplots = self.parse(REGION, '-p', 'triangular', '-m', '1mb', 'a.hic',
                                 '--plot', 'line', '-a', '0.5', 'b.bed', 'c.bed')
        assert subplots == [('triangular', ['-m', '1mb', 'a.hic']),
                            ('line', ['-a', '0.5', 'b.bed', 'c.bed'])]

    def test_missing_plot_type(self, capsys):
        with pytest.raises(SystemExit) as e:
            self.parse(REGION, '-p', '-m', '2000', 'genes.gtf')
        assert e.value.code == 2


class TestFancplotLauncher:
    def test_failed_region_exit_status_plot17(self, fancplot_main, data, tmp_path, caplog):
        """PLOT-17: a failing region was only warned about; exit status 0."""
        out = tmp_path / 'out'
        with pytest.raises(SystemExit) as e:
            fancplot_main('-o', out, REGION, 'chrIX:1-1000', '-p', 'triangular', HIC_FILE)
        assert e.value.code == 1
        # the other region is still plotted
        assert os.listdir(str(out)) == ['0_chrI_20000-120000.pdf']
        assert 'Plotting failed for 1 of 2 regions' in caplog.text

    def test_success(self, fancplot_main, data, tmp_path):
        out = tmp_path / 'out.png'
        fancplot_main('-o', out, REGION, '-p', 'scores', data['ins'], '--parameters', '10kb',
                      '-p', 'line', data['bed'], '-p', 'gene', '-m', '2000', data['gtf'])
        with open(str(out), 'rb') as f:
            assert f.read(8) == b'\x89PNG\r\n\x1a\n'

    def test_missing_script_plot17(self, fancplot_main, tmp_path, capsys):
        with pytest.raises(SystemExit) as e:
            fancplot_main('-s', tmp_path / 'missing.txt')
        assert e.value.code == 2
        assert 'This is not a script file' in capsys.readouterr().err

    def test_no_region_plot17(self, fancplot_main, data, capsys):
        with pytest.raises(SystemExit) as e:
            fancplot_main('-o', 'x.png', '-p', 'line', data['bed'])
        assert e.value.code == 2
        assert 'at least one region' in capsys.readouterr().err

    def test_invalid_window_size(self, fancplot_main, data):
        with pytest.raises(SystemExit) as e:
            fancplot_main('-o', 'x.png', '-w', 'abc', REGION, '-p', 'line', data['bed'])
        assert e.value.code == 2

    def test_script(self, fancplot_main, data, tmp_path):
        out = tmp_path / 'script.png'
        script = tmp_path / 'script.txt'
        script.write_text('# comment\nregions = {}\noutput = {}\nplot\ndata = line {}\n'
                          'plot\ndata = bar {}\n'.format(REGION, out, data['bed'], data['bed']))
        fancplot_main('-s', script)
        assert out.exists()

    def test_window_and_tick_locations(self, fancplot_main, data, tmp_path):
        out = tmp_path / 'w.png'
        fancplot_main('-o', out, '-w', '20kb', 'chrI:50000-50000', '--tick-locations', '45kb', '55000',
                      '-p', 'line', data['bed'])
        assert out.exists()


def test_fancplot_closes_files(data, tmp_path):
    """PLOT-17: input files were left open at exit (PyTables UnclosedFileWarning)."""
    out = str(tmp_path / 'c.png')
    env = dict(os.environ, MPLBACKEND='Agg')
    result = subprocess.run(
        [sys.executable, '-m', 'fanc.commands.fancplot_cli', '-o', out, REGION, '-p', 'triangular', HIC_FILE,
         '-p', 'scores', data['ins']],
        env=env, capture_output=True, text=True, timeout=300,
    )
    assert result.returncode == 0, result.stderr
    assert 'UnclosedFileWarning' not in result.stderr


# -- coverage of the remaining options -----------------------------------------

class TestPlotOptions:
    @pytest.mark.parametrize('kwargs', [
        dict(squash=True, group_by='gene_id'),
        dict(collapse=True),
        dict(show_labels=False),
        dict(show_labels={'gene_id': 'g1'}),
        dict(include={'gene_id': ['g0', 'g1']}),
        dict(exclude={'gene_id': 'g1'}),
        dict(show_arrows=False, no_labels_outside_plot=True),
        dict(feature_types=None, font_size=None),
    ], ids=['squash', 'collapse', 'no-labels', 'label-subset', 'include', 'exclude',
            'no-arrows', 'all-features'])
    def test_gene_plot_options(self, data, kwargs):
        plot = fancplot.GenePlot(data['gtf'], **kwargs)
        draw(plot)
        if 'include' in kwargs:
            assert len(plot.patches) == 6
        if 'exclude' in kwargs:
            assert len(plot.patches) == 6
        if 'squash' in kwargs:
            assert len(plot.patches) == 9
        if kwargs.get('show_labels') is False:
            assert all(t.get_text() == '' for t in plot.texts)
        if isinstance(kwargs.get('show_labels'), dict):
            assert [t.get_text() != '' for t in plot.texts] == [False, True, False]
        if 'collapse' in kwargs:
            # PLOT-19: the collapsed row sat on the upper border (ylim 0, -1)
            assert plot.ax.get_ylim() == (1, -1)

    @pytest.mark.parametrize('kwargs, n_rows', [
        # the region overlaps the 11 BED regions r1-r11
        (dict(), 11),
        (dict(collapse=True), 1),
        (dict(include=['r3', 'r4']), 2),
        (dict(exclude=['r3']), 10),
        (dict(colors=None), 11),
        (dict(gff_grouping_attribute='strand'), 2),
    ])
    def test_layer_plot_options(self, data, kwargs, n_rows):
        plot = fancplot.FeatureLayerPlot(data['bed'], **kwargs)
        draw(plot)
        assert len(plot.ax.get_yticks()) == n_rows

    def test_layer_collapse_with_include_plot8(self, data):
        """PLOT-8: with collapse, include/exclude compared the collapsed group
        name ' ', so collapse + include drew nothing."""
        plot = fancplot.FeatureLayerPlot(data['gtf'], collapse=True, include=['exon'])
        draw(plot)
        assert len(plot.ax.patches) == 9
        assert len(plot.ax.get_yticks()) == 1

    def test_layer_plot_gtf_groups_by_feature(self, data):
        plot = fancplot.FeatureLayerPlot(data['gtf'])
        draw(plot)
        assert [t.get_text() for t in plot.ax.get_yticklabels()] == ['exon', 'gene']

    def test_shadow_for_small_elements(self, tmp_path):
        bed = str(tmp_path / 'small.bed')
        with open(bed, 'w') as f:
            f.write('chrI\t30000\t30010\tA\t1\t+\n')
        plot = fancplot.FeatureLayerPlot(bed, shadow_width=0.05)
        draw(plot)
        widths = sorted(p.get_width() for p in plot.ax.patches)
        assert np.allclose(widths, [10, 0.05 * 100001])

    def test_line_plot_dict_and_colors(self, data):
        plot = fancplot.LinePlot({'a': data['bed'], 'b': data['bw']}, colors={'a': 'green', 'b': 'black'},
                                 fill=False)
        draw(plot)
        assert [rgba(l.get_color()) for l in plot.lines] == [rgba('green'), rgba('black')]
        assert [t.get_text() for t in plot.ax.get_legend().get_texts()] == ['a', 'b']
        with pytest.raises(ValueError):
            fancplot.LinePlot({'a': data['bed']}, labels=['x'])
        with pytest.raises(ValueError):
            fancplot.LinePlot(data['bed'], colors={'a': 'red'})

    def test_bar_min_score_and_width(self, data):
        plot = fancplot.BarPlot(data['bed'], min_score=5, min_bar_width=0.2)
        draw(plot)
        assert min(p.get_height() for p in plot.ax.patches) == 5
        assert np.allclose([p.get_width() for p in plot.ax.patches], 0.2 * 100001)

    def test_limit_group(self, data):
        group = fancplot.LimitGroup(limit=(None, 20))
        p1 = fancplot.LinePlot(data['bed'], ylim=group)
        p2 = fancplot.LinePlot(data['bw'], ylim=group)
        draw([p1, p2])
        assert p1.ax.get_ylim() == p2.ax.get_ylim()
        assert p1.ax.get_ylim()[1] == 20

    def test_independent_x_and_ticks_last(self, data):
        p1 = fancplot.LinePlot(data['bed'], invert_x=True)
        p2 = fancplot.BarPlot(data['bed'])
        figure = fancplot.GenomicFigure([p1, p2], independent_x=True, ticks_last=True)
        figure.plot([REGION, 'chrI:50000-150000'])
        assert p1.ax.get_xlim() == (120000, 20000)
        assert p2.ax.get_xlim() == (50000, 150000)
        assert not p1._draw_tick_labels and p2._draw_tick_labels
        with pytest.raises(ValueError):
            figure.plot([REGION])

    @pytest.mark.parametrize('make_plot', [
        lambda d: fancplot.LinePlot(d['bed']),
        lambda d: fancplot.BarPlot(d['bed']),
        lambda d: fancplot.GenePlot(d['gtf']),
        lambda d: fancplot.FeatureLayerPlot(d['bed']),
        lambda d: fancplot.GenomicFeaturePlot(d['gtf'], label_field='gene_id'),
        lambda d: fancplot.GenomicFeatureScorePlot(d['bed']),
        lambda d: fancplot.GenomicRegionsPlot(d['bed']),
    ], ids=['line', 'bar', 'gene', 'layer', 'feature', 'feature-score', 'regions'])
    def test_refresh(self, data, make_plot):
        plot = make_plot(data)
        draw(plot)
        plot.refresh(fanc.GenomicRegion(chromosome='chrI', start=50000, end=150000))
        plot.fig.canvas.draw()

    def test_highlight_refresh_and_errors(self, data, tmp_path):
        bed = str(tmp_path / 'hl.bed')
        with open(bed, 'w') as f:
            f.write('chrI\t30000\t31000\n')
        p1, p2 = fancplot.LinePlot(data['bed']), fancplot.BarPlot(data['bed'])
        highlight = fancplot.HighlightAnnotation(bed, plot1=p2, plot2=p1)
        draw([p1, p2, highlight])
        assert highlight._plot1 is p1
        highlight._refresh(fanc.GenomicRegion(chromosome='chrI', start=1, end=100000))
        assert len(highlight.patches) == 1
        other = fancplot.LinePlot(data['bed'])
        with pytest.raises(ValueError):
            fancplot.GenomicFigure([p1, fancplot.HighlightAnnotation(bed, plot1=other)])

    def test_fix_chromosome(self, data):
        plot = fancplot.LinePlot(data['bed'], fix_chromosome=True)
        draw(plot, region='I:20000-120000')
        assert len(plot.lines[0].get_xdata()) > 0


class TestHelpers:
    def test_get_region_field(self, data):
        import pybedtools
        bed = pybedtools.BedTool(data['bed'])
        interval = next(iter(bed))
        assert fancplot.helpers.get_region_field(interval, 3) == 'r0'
        assert fancplot.helpers.get_region_field(interval, 'name') == 'r0'
        assert fancplot.helpers.get_region_field(interval, 'nope', return_default='x') == 'x'
        with pytest.raises(ValueError):
            fancplot.helpers.get_region_field(interval, 'nope')
        gtf = next(iter(pybedtools.BedTool(data['gtf'])))
        assert fancplot.helpers.get_region_field(gtf, 'gene_id') == 'g0'

    @pytest.mark.parametrize('side', ['top', 'bottom', 'left', 'right'])
    def test_append_axes(self, side):
        fig = plt.figure(figsize=(4, 4))
        ax = fig.add_axes([.25, .25, .5, .5])
        new = fancplot.append_axes(ax, side, thickness=.4, padding=.2)
        box, parent = new.get_position(), ax.get_position()
        if side == 'top':
            assert np.isclose(box.y0, parent.y1 + .05) and np.isclose(box.height, .1)
        elif side == 'bottom':
            assert np.isclose(box.y1, parent.y0 - .05)
        elif side == 'left':
            assert np.isclose(box.x1, parent.x0 - .05) and np.isclose(box.height, parent.height)
        else:
            assert np.isclose(box.x0, parent.x1 + .05) and np.isclose(box.width, .1)
        with pytest.raises(ValueError):
            fancplot.append_axes(ax, 'middle', .4, .2)

    def test_absolute_wspace_hspace(self):
        import matplotlib.gridspec as gridspec
        fig = plt.figure(figsize=(4, 4))
        gs = gridspec.GridSpec(2, 2)
        wspace, hspace = fancplot.absolute_wspace_hspace(fig, gs, .4, .4)
        assert wspace > 0 and hspace > 0 and gs.wspace == wspace
        with pytest.raises(ValueError):
            fancplot.absolute_wspace_hspace(fig, gs, 10, 10)

    def test_symmetric_norm(self):
        norm = fancplot.SymmetricNorm()
        norm.autoscale(np.array([-1., 3., np.nan]))
        assert (norm.vmin, norm.vmax) == (-3, 3)
        norm = fancplot.SymmetricNorm(percentile=90)
        norm.autoscale_None(np.arange(-10., 5.))
        assert norm.vmin == -norm.vmax

    def test_limit_group_and_round_sig(self):
        assert fancplot.helpers.round_sig(0) == 0
        assert fancplot.helpers.round_sig(0.012345, 2) == 0.012
        group = fancplot.LimitGroup(limit=(0, None))
        assert group.get_limit() == (0, None)
        group.add_limit((-1.234, 5.678))
        group.add_limit((-0.5, 9.87))
        assert group.get_limit() == (0, 9.9)
        group.reset_limit()
        assert group.limit_list == []


class TestPlotCommandsAll:
    @pytest.fixture(autouse=True)
    def close(self):
        yield
        fancplot_commands.close_files()

    @pytest.mark.parametrize('command, argv', [
        ('triangular', ['-m', '50kb', '-e', HIC_FILE]),
        ('triangular', ['-l', '-u', '-vmin', '1', HIC_FILE]),
        ('square', ['-e', '-f', HIC_FILE]),
        ('split', ['-e', HIC_FILE, HIC_FILE]),
        ('mirror', ['-d', '50kb', '-ue', '-ll', HIC_FILE, HIC_FILE]),
        ('scores', ['-l', '-g', '-S', 'INS']),
        ('line', ['-l', 'a', 'b', '-c', 'red', 'blue', '-f', '-s', 'step', '-y', '0', '50',
                  '--', 'BED', 'BW']),
        ('bar', ['-l', 'a', '--', 'BED']),
        ('gene', ['-cs', '-sq', '-C', '-L', 'GTF']),
        ('layer', ['--no-colors', '-C', '-i', 'exon', '--', 'GTF']),
    ])
    def test_command(self, data, command, argv):
        files = {'INS': data['ins'], 'BED': data['bed'], 'BW': data['bw'], 'GTF': data['gtf']}
        argv = [files.get(a, a) for a in argv]
        plot, args = getattr(fancplot_commands, command)(argv)
        draw(plot)

    @pytest.mark.parametrize('command', ['line', 'bar'])
    def test_label_count(self, data, command):
        with pytest.raises(SystemExit):
            getattr(fancplot_commands, command)(['-l', 'a', 'b', '--', data['bed']])

    @pytest.mark.parametrize('command, argv', [
        ('triangular', ['-e', '-l', HIC_FILE]),
        ('square', ['-e', '-l', HIC_FILE]),
        ('split', ['-e', '-l', HIC_FILE, HIC_FILE]),
        ('mirror', ['-ue', '-ul', HIC_FILE, HIC_FILE]),
        ('mirror', ['-le', '-ll', HIC_FILE, HIC_FILE]),
    ])
    def test_log_oe_with_log_scale_plot20(self, command, argv):
        """PLOT-20: -e with -l crashed in matplotlib (log of negative log2 O/E)."""
        with pytest.raises(SystemExit):
            getattr(fancplot_commands, command)(argv)

    def test_invalid_max_distance(self):
        with pytest.raises(SystemExit):
            fancplot_commands.triangular(['-m', 'far', HIC_FILE])
