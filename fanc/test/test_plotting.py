import importlib
import os
import subprocess
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pytest

import fanc
import fanc.plotting as fancplot

TEST_DIR = os.path.dirname(os.path.realpath(__file__))
HIC_FILE = os.path.join(TEST_DIR, 'test_matrix', 'cerevisiae.chrI.HindIII_upgrade.hic')
FANCPLOT = os.path.join(TEST_DIR, '..', '..', 'bin', 'fancplot')
REGION = 'chrI:20000-120000'
CUSTOM_CMAPS = ('RdBuWhitespace_r', 'germany', 'germany_r', 'white_red', 'white_red_r')


@pytest.fixture(scope='module')
def hic():
    with fanc.load(HIC_FILE, mode='r') as h:
        yield h


def _draw(plot):
    figure = fancplot.GenomicFigure([plot])
    fig, axes = figure.plot(REGION)
    fig.canvas.draw()
    return fig, axes


class TestPlottingImport:
    def test_custom_colormaps_registered(self):
        for name in CUSTOM_CMAPS:
            assert plt.get_cmap(name).name == name

    def test_reimport_does_not_fail(self):
        # registering an existing colormap name raises in matplotlib >= 3.5
        importlib.reload(fancplot)
        for name in CUSTOM_CMAPS:
            assert plt.get_cmap(name).name == name


# Turn deprecations from matplotlib into errors, so API removals show up
# here before they break fancplot.
@pytest.mark.filterwarnings('error::matplotlib.MatplotlibDeprecationWarning')
class TestPlottingSmoke:
    @pytest.mark.parametrize('make_plot', [
        lambda h: fancplot.TriangularMatrixPlot(h, vmax=50, max_dist=50000),
        lambda h: fancplot.SquareMatrixPlot(h, vmax=50),
        lambda h: fancplot.SquareMatrixPlot(h, flip=True, colormap='germany'),
        lambda h: fancplot.SplitMatrixPlot(h, h),
        lambda h: fancplot.MirrorMatrixPlot(fancplot.TriangularMatrixPlot(h),
                                            fancplot.TriangularMatrixPlot(h)),
        lambda h: fancplot.HicSlicePlot(h, 'chrI:60000-61000'),
    ], ids=['triangular', 'square', 'square-flip-custom-cmap', 'split', 'mirror', 'slice'])
    def test_draw(self, hic, make_plot):
        fig, axes = _draw(make_plot(hic))
        try:
            assert len(axes) == 1
            assert len(axes[0].get_children()) > 0
        finally:
            plt.close(fig)

    def test_string_colormap_resolved(self, hic):
        plot = fancplot.SquareMatrixPlot(hic, colormap='white_red')
        assert plot.colormap.name == 'white_red'

    def test_genome_coordinate_scale(self, hic):
        fig, axes = _draw(fancplot.TriangularMatrixPlot(hic, max_dist=50000))
        try:
            formatter = axes[0].xaxis.get_major_formatter()
            assert isinstance(formatter, fancplot.base_plotter.GenomeCoordFormatter)
            # minor tick distance | major tick distance | view width
            scale = formatter.get_offset()
            assert scale.count('|') == 2
            assert scale.endswith('kb')
        finally:
            plt.close(fig)


class TestLogOEPlots:
    """Log O/E matrices mask pixels without contacts (-inf); plots must keep
    the mask (regression COMP-13 follow-up)."""

    @pytest.mark.filterwarnings('error::RuntimeWarning')
    @pytest.mark.parametrize('make_plot', [
        lambda h: fancplot.TriangularMatrixPlot(h, oe=True, log=True, colormap='bwr'),
        lambda h: fancplot.SquareMatrixPlot(h, oe=True, log=True, colormap='bwr'),
        lambda h: fancplot.TriangularMatrixPlot(h, oe=True, log=True, smooth_sigma=1),
    ], ids=['triangular', 'square', 'triangular-smooth'])
    def test_draw(self, hic, make_plot):
        import numpy as np
        m = hic.matrix((REGION, REGION), oe=True, log=True)
        assert (np.ma.getmaskarray(m) & np.isneginf(np.ma.getdata(m))).any()

        plot = make_plot(hic)
        fig, axes = _draw(plot)
        assert np.isfinite(plot.vmin) and np.isfinite(plot.vmax)
        if hasattr(plot, 'hm'):
            hm = plot.hm
            # no unmasked -inf (e.g. smeared by smoothing)
            assert np.all(np.isfinite(np.ma.getdata(hm)[~np.ma.getmaskarray(hm)]))
            assert np.all(np.isfinite(plot.get_color_matrix(hm)))
        plt.close(fig)


def test_fancplot_cli(tmpdir):
    out = str(tmpdir.join('triangular.png'))
    env = dict(os.environ, MPLBACKEND='Agg')
    result = subprocess.run(
        [sys.executable, FANCPLOT, '-o', out, REGION, '-p', 'triangular', HIC_FILE],
        env=env, capture_output=True, text=True, timeout=300,
    )
    assert result.returncode == 0, result.stderr
    with open(out, 'rb') as f:
        assert f.read(8) == b'\x89PNG\r\n\x1a\n'
