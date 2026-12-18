"""
Matrix plots (fanc/plotting/hic_plotter.py) and the shared plot machinery in
fanc/plotting/base_plotter.py: genome axis ticks, colour scales, colour bars,
sliders, region handling and peak overlays.

Regression tests name their finding ID (AUDIT.md section 19).
"""
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pytest

import fanc
import fanc.plotting as fancplot
from fanc.plotting.base_plotter import GenomeCoordLocator, MinorGenomeCoordLocator

TEST_DIR = os.path.dirname(os.path.realpath(__file__))
HIC_FILE = os.path.join(TEST_DIR, 'test_matrix', 'cerevisiae.chrI.HindIII_upgrade.hic')
LOOP_HIC = os.path.join(TEST_DIR, 'test_peaks', 'rao2014.chr11_77400000_78600000.hic')
LOOP_PEAKS = os.path.join(TEST_DIR, 'test_peaks', 'rao2014.chr11_77400000_78600000.peaks')
LOOP_REGION = 'chr11:77400000-78600000'
REGION = 'chrI:20000-120000'


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close('all')


@pytest.fixture(scope='module')
def hic():
    with fanc.load(HIC_FILE, mode='r') as h:
        yield h


@pytest.fixture(scope='module')
def loops():
    hic = fanc.load(LOOP_HIC, mode='r')
    peaks = fanc.load(LOOP_PEAKS, mode='r')
    yield hic, peaks
    peaks.close()
    hic.close()


def draw(plots, region=REGION, **kwargs):
    if not isinstance(plots, list):
        plots = [plots]
    figure = fancplot.GenomicFigure(plots, **kwargs)
    fig, axes = figure.plot(region)
    fig.canvas.draw()
    return fig, axes


def bed_plot():
    import tempfile
    d = tempfile.mkdtemp(dir=os.environ.get('TMPDIR'))
    path = os.path.join(d, 'scores.bed')
    with open(path, 'w') as f:
        for i, start in enumerate(range(0, 200000, 10000)):
            f.write('chrI\t{}\t{}\tr{}\t{}\n'.format(start, start + 10000, i, i + 1))
    return fancplot.LinePlot(path)


# -- genome axis --------------------------------------------------------------

class TestGenomeAxis:
    def test_minor_ticks_on_major_grid_plot25(self, hic):
        """PLOT-25: minor ticks started at the view start and used the
        distance from the view start to the next major tick as step."""
        fig, axes = draw(fancplot.TriangularMatrixPlot(hic))
        major = axes[0].xaxis.get_majorticklocs()
        minor = axes[0].xaxis.get_minorticklocs()
        assert list(major) == [20000, 50000, 75000, 100000, 120000]
        assert np.allclose(np.diff(minor[:4]), 5000)
        # inner major ticks lie on the minor grid
        assert np.allclose((major[1:-1] - minor[0]) % 5000, 0)
        assert not set(minor) & set(major)

    def test_scale_legend_plot25(self, hic):
        """PLOT-25: the scale legend reported the distance from the view
        start to the second tick (30 kb) instead of the tick spacing (25 kb)."""
        fig, axes = draw(fancplot.TriangularMatrixPlot(hic))
        assert axes[0].xaxis.get_major_formatter().get_offset() == '5.0kb|25.0kb|100.0kb'

    @pytest.mark.parametrize('ticks', [[50000], [30000, 45000, 90000], []])
    def test_fixed_ticks_plot25(self, ticks):
        """PLOT-25: a single major tick (fancplot --tick-locations 50kb) crashed."""
        plot = bed_plot()
        fig, axes = draw(plot)
        axes[0].set_xticks(ticks)
        fig.canvas.draw()
        minor = axes[0].xaxis.get_minorticklocs()
        if len(ticks) < 2:
            assert len(minor) == 0
        else:
            assert np.allclose(np.diff(minor[:3]), 3000)

    def test_inverted_axis(self, hic):
        fig, axes = draw(fancplot.TriangularMatrixPlot(hic, invert_x=True))
        assert axes[0].get_xlim() == (120000, 20000)
        assert list(axes[0].xaxis.get_majorticklocs()) == [20000, 50000, 75000, 100000, 120000]

    def test_square_y_scale_uses_y_range_plot25(self, hic):
        plot = fancplot.SquareMatrixPlot(hic)
        fig, ax = plot.plot(('chrI:20000-60000', 'chrI:20000-220000'))
        fig.canvas.draw()
        x_offset = ax.xaxis.get_major_formatter().get_offset()
        y_offset = ax.yaxis.get_major_formatter().get_offset()
        # each axis reports its own view range (y used the x range before)
        y_low, y_high = sorted(ax.get_ylim())
        assert x_offset.endswith('|{:.1f}kb'.format(abs(np.diff(ax.get_xlim())[0]) / 1000))
        assert y_offset.endswith('|{:.1f}kb'.format((y_high - y_low) / 1000))
        assert x_offset != y_offset

    def test_hide_major_ticks_one_panel_plot26(self):
        """PLOT-26: removing the major ticks of one panel removed them from
        every panel (shared x locator)."""
        p1, p2 = bed_plot(), bed_plot()
        fig, axes = draw([p1, p2])
        p1.remove_genome_ticks(major=True, minor=False)
        fig.canvas.draw()
        assert len(axes[1].get_xticks()) == 5
        assert all(t.get_visible() for t in axes[1].xaxis.get_major_ticks()
                   if t.tick1line.get_visible())
        assert all(t.tick1line.get_markersize() == 0 for t in axes[0].xaxis.get_major_ticks())
        assert not any(t.label1.get_visible() for t in axes[0].xaxis.get_major_ticks())
        assert any(t.label1.get_visible() for t in axes[1].xaxis.get_major_ticks())

    def test_hide_square_ticks_shared_y_plot26(self, hic):
        p1, p2 = fancplot.SquareMatrixPlot(hic), fancplot.SquareMatrixPlot(hic)
        fig, axes = draw([p1, p2])
        p1.remove_genome_ticks()
        fig.canvas.draw()
        assert any(t.label1.get_visible() for t in axes[1].yaxis.get_major_ticks())
        assert not any(t.label1.get_visible() for t in axes[0].yaxis.get_major_ticks())


# -- colour scales, sliders, colour bars ----------------------------------------

class TestColourScale:
    @pytest.mark.parametrize('make_plot', [
        lambda h: fancplot.TriangularMatrixPlot(h),
        lambda h: fancplot.SquareMatrixPlot(h),
    ], ids=['triangular', 'square'])
    def test_scale_per_region_plot21(self, hic, make_plot):
        """PLOT-21: a plot drawn for a second region (fancplot with several
        regions) kept the first region's automatic colour limits."""
        plot = make_plot(hic)
        limits = []
        for region in ['chrI:20000-60000', 'chrI:100000-200000']:
            with fancplot.GenomicFigure([plot]) as figure:
                figure.plot(region)
                data = plot.hm if hasattr(plot, 'hm') and plot.hm is not None else plot.current_matrix
                limits.append((plot.vmax, float(np.nanmax(data))))
        assert limits[0][0] == limits[0][1]
        assert limits[1][0] == limits[1][1] != limits[0][0]

    def test_fixed_limits_kept(self, hic):
        plot = fancplot.TriangularMatrixPlot(hic, vmin=1, vmax=50)
        for region in ['chrI:20000-60000', 'chrI:100000-200000']:
            with fancplot.GenomicFigure([plot]) as figure:
                figure.plot(region)
                assert plot.colorbar.mappable.get_clim() == (1, 50)

    def test_scores_scale_per_region_plot21(self, tmp_path, hic):
        from fanc.architecture.domains import InsulationScores
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            ins = InsulationScores.from_hic(hic, [10000, 20000], file_name=str(tmp_path / 'i.ins'))
        try:
            plot = fancplot.GenomicVectorArrayPlot(ins, colormap='viridis')
            limits = []
            for region in ['chrI:20000-60000', 'chrI:100000-200000']:
                with fancplot.GenomicFigure([plot]) as figure:
                    figure.plot(region)
                    limits.append((plot.vmin, plot.vmax))
            assert limits[0] != limits[1]
        finally:
            ins.close()

    @pytest.mark.parametrize('make_plot', [
        lambda h: fancplot.TriangularMatrixPlot(h, adjust_range=True),
        lambda h: fancplot.SquareMatrixPlot(h, adjust_range=True),
    ], ids=['triangular', 'square'])
    def test_slider_moves_vmax_only_plot27(self, hic, make_plot):
        """PLOT-27: the square plot's slider also set vmin to the smallest
        non-zero value (colours of all pixels shifted)."""
        plot = make_plot(hic)
        fig, axes = draw(plot)
        vmin = plot.vmin
        before = plot.get_color_matrix(np.ma.masked_invalid(
            plot.hm if hasattr(plot, 'hm') else plot.current_matrix)).copy()
        plot.vmax_slider.set_val(10)
        assert plot.colorbar.mappable.get_clim() == (vmin, 10)
        assert plot._map_norm.vmin == vmin and plot._map_norm.vmax == 10
        after = plot.get_color_matrix(np.ma.masked_invalid(
            plot.hm if hasattr(plot, 'hm') else plot.current_matrix))
        assert not np.allclose(before, after)

    def test_slider_symmetric(self, hic):
        plot = fancplot.SquareMatrixPlot(hic, adjust_range=True, oe=True, log=True,
                                         colorbar_symmetry=0, colormap='bwr')
        draw(plot)
        plot.vmax_slider.set_val(1)
        assert plot._map_norm.vmin == -1 and plot._map_norm.vmax == 1

    @pytest.mark.parametrize('make_plot', [
        lambda h: fancplot.TriangularMatrixPlot(h),
        lambda h: fancplot.SquareMatrixPlot(h),
    ], ids=['triangular', 'square'])
    def test_standalone_plot_plot28(self, hic, make_plot):
        """PLOT-28: plots drawn without a GenomicFigure (documented with
        ax=...) crashed when adding the colour bar."""
        fig, ax = plt.subplots()
        plot = make_plot(hic)
        plot.ax = ax
        result = plot.plot(REGION)
        assert result == (fig, ax)
        assert plot.colorbar is not None and plot.cax in fig.axes
        fig.canvas.draw()

    def test_square_plot_returns_figure_and_axes_plot28(self, hic):
        fig, ax = plt.subplots()
        plot = fancplot.SquareMatrixPlot(hic, ax=ax, show_colorbar=False)
        assert plot.plot(REGION) == (fig, ax)


class TestLogNorm:
    """Found in the audit run: with matplotlib >= 3.10, square and split matrix
    plots with a log colour scale (fancplot -l) failed ("Input values must have
    shape (N, 1) or (1,)"): the norm was passed to imshow with RGBA colours."""

    @pytest.mark.parametrize('make_plot', [
        lambda h: fancplot.SquareMatrixPlot(h, norm='log'),
        lambda h: fancplot.SquareMatrixPlot(h, norm='log', vmin=0.5, vmax=50),
        lambda h: fancplot.SquareMatrixPlot(h, norm='log', flip=True),
        lambda h: fancplot.SplitMatrixPlot(h, h, norm='log'),
        lambda h: fancplot.TriangularMatrixPlot(h, norm='log'),
    ], ids=['square', 'square-limits', 'square-flip', 'split', 'triangular'])
    def test_log_colour_scale(self, hic, make_plot):
        plot = make_plot(hic)
        draw(plot)
        assert isinstance(plot.colorbar.mappable.norm, matplotlib.colors.LogNorm)
        if hasattr(plot, 'im'):
            # the image shows the colours of the log-scaled matrix
            m = np.transpose(plot.current_matrix)
            if plot.flip:
                m = np.flipud(m)
            np.testing.assert_allclose(plot.im.get_array(), plot.get_color_matrix(m))

    def test_log_slider(self, hic):
        plot = fancplot.SquareMatrixPlot(hic, norm='log', adjust_range=True)
        draw(plot)
        plot.vmax_slider.set_val(10)
        assert plot._map_norm.vmax == 10 and isinstance(plot._map_norm, matplotlib.colors.LogNorm)


# -- regions --------------------------------------------------------------------

class TestRegions:
    def test_whole_chromosome_triangle_plot23(self, hic):
        """PLOT-23: a whole chromosome (fancplot chrI -p triangular) gave an
        empty plot with x limits 0-1."""
        fig, axes = draw(fancplot.TriangularMatrixPlot(hic), region='chrI')
        assert axes[0].get_xlim() == (1, 230218)
        mesh = axes[0].collections[0].get_coordinates()
        assert mesh[..., 0].min() <= 1 and mesh[..., 0].max() >= 230000

    def test_whole_chromosome_with_track(self, hic):
        fig, axes = draw([fancplot.TriangularMatrixPlot(hic), bed_plot()], region='chrI')
        assert axes[1].get_xlim() == (1, 230218)

    def test_unknown_chromosome(self, hic):
        with pytest.raises(ValueError, match='chrX'):
            draw(fancplot.TriangularMatrixPlot(hic), region='chrX')

    def test_triangle_aspect_per_region_plot24(self, hic):
        """PLOT-24: with max_dist, the aspect ratio of the first region was
        kept for all regions, distorting the triangle."""
        plot = fancplot.TriangularMatrixPlot(hic, max_dist=20000)
        aspects = []
        for region in ['chrI:20001-60000', 'chrI:20001-220000']:
            with fancplot.GenomicFigure([plot]) as figure:
                fig, axes = figure.plot(region)
                aspects.append(plot.aspect)
                box = axes[0].get_position()
                width, height = fig.get_size_inches()
                ratio = (box.height * height) / (box.width * width)
                assert np.isclose(ratio, plot.aspect)
        assert np.allclose(aspects, [.25, .05], atol=1e-3)

    def test_user_aspect_kept_plot24(self, hic):
        plot = fancplot.TriangularMatrixPlot(hic, max_dist=20000)
        plot.aspect = .3
        for region in ['chrI:20001-60000', 'chrI:20001-220000']:
            with fancplot.GenomicFigure([plot]) as figure:
                figure.plot(region)
                assert plot.aspect == .3

    def test_empty_scores_region_plot29(self, tmp_path, hic):
        """PLOT-29: a scores plot of a region without scores failed with an
        AttributeError deep in the colour bar code."""
        from fanc.architecture.domains import InsulationScores
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            ins = InsulationScores.from_hic(hic, [10000], file_name=str(tmp_path / 'i.ins'))
        try:
            with pytest.raises(ValueError, match='No scores'):
                draw(fancplot.GenomicVectorArrayPlot(ins), region='chrI:240000-250000')
        finally:
            ins.close()

    @pytest.mark.parametrize('make_plot', [
        lambda h: fancplot.TriangularMatrixPlot(h),
        lambda h: fancplot.SquareMatrixPlot(h),
        lambda h: fancplot.SplitMatrixPlot(h, h),
        lambda h: fancplot.HicSlicePlot([h, h], 'chrI:60000-62000', names=['a', 'b'], fill=True),
        lambda h: fancplot.MirrorMatrixPlot(fancplot.TriangularMatrixPlot(h),
                                            fancplot.TriangularMatrixPlot(h)),
    ], ids=['triangular', 'square', 'split', 'slice', 'mirror'])
    def test_reuse_and_refresh_plot29(self, hic, make_plot):
        """PLOT-29: drawing again removed artists of the previous figure;
        HicSlicePlot.refresh() left the old fills behind."""
        plot = make_plot(hic)
        for region in [REGION, 'chrI:50000-150000']:
            with fancplot.GenomicFigure([plot]) as figure:
                fig, axes = figure.plot(region)
                fig.canvas.draw()
        if isinstance(plot, fancplot.HicSlicePlot):
            n = len(plot.ax.collections)
            plot.refresh(fanc.GenomicRegion(chromosome='chrI', start=30000, end=100000))
            assert len(plot.ax.collections) == n == 2
            assert len(plot.ax.get_lines()) == 2


# -- peak overlays ----------------------------------------------------------------

class TestPeakOverlay:
    @pytest.mark.parametrize('make_plot, per_peak', [
        (lambda h: fancplot.TriangularMatrixPlot(h, max_dist=500000), 1),
        (lambda h: fancplot.SquareMatrixPlot(h), 2),
        (lambda h: fancplot.HicPlot(h), 1),
        (lambda h: fancplot.HicPlot2D(h), 2),
    ], ids=['triangular', 'square', 'HicPlot', 'HicPlot2D'])
    def test_overlay_plot22(self, loops, make_plot, per_peak):
        """PLOT-22: HicPeakPlot could not be added to any plot (it checked
        the alias names HicPlot/HicPlot2D, not the class names); on square
        plots it then failed on the (x, y) region pair."""
        hic, peaks = loops
        plot = make_plot(hic)
        plot.add_overlay(fancplot.HicPeakPlot(peaks, radius=20000))
        draw(plot, region='chr11:77800000-78200000')
        circles = [p for p in plot.ax.patches if isinstance(p, matplotlib.patches.Circle)]
        n = sum(1 for _ in peaks.edges(('chr11:77800000-78200000', 'chr11:77800000-78200000')))
        assert n > 0 and len(circles) == per_peak * n
        # circle centre in a triangle: x = mean of the anchors, y = distance / 2
        if per_peak == 1:
            p = next(iter(peaks.edges(('chr11:77800000-78200000', 'chr11:77800000-78200000'),
                                      lazy=False)))
            a = (p.source_node.start + p.source_node.end) / 2
            b = (p.sink_node.start + p.sink_node.end) / 2
            centres = {tuple(np.round(c.center, 3)) for c in circles}
            assert tuple(np.round(((a + b) / 2, (b - a) / 2), 3)) in centres

    def test_incompatible_overlay(self, loops):
        hic, peaks = loops
        with pytest.raises(ValueError, match='not compatible'):
            bed_plot().add_overlay(fancplot.HicPeakPlot(peaks))


class TestPeakParameterPlot:
    def test_plot_and_sliders(self, loops):
        hic, peaks = loops
        plot = fancplot.hic_plotter.PeakParameterPlot(peaks)
        fig = plot.plot('chr11:77400000-78000000', ('chr11:77400000-78000000', 50))
        plot.oe_sliders['d'].set_val(2)
        plot.fdr_sliders['h'].set_val(.05)
        plot.mappability_sliders['v'].set_val(.5)
        plot.observed_slider.set_val(5)
        plot.button.set_active(0)
        assert plot.oe_filter.enrichment_d_cutoff == 2
        assert plot.observed_filter.cutoff == 5
        assert len(plot.filtered_plots) == 2
        plt.rcParams.update(plt.rcParamsDefault)
