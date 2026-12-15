"""
Statistics plots (fanc/plotting/statistics.py) and configuration files
(fanc/config.py).

Regression tests name their finding ID (AUDIT.md section 20).
"""
import os
import subprocess
import sys
import warnings

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pytest
import yaml

import fanc
import importlib
fanc_config = importlib.import_module('fanc.config')
from fanc.plotting import statistics

TEST_DIR = os.path.dirname(os.path.realpath(__file__))
REPO_DIR = os.path.dirname(os.path.dirname(TEST_DIR))
HIC_FILE = os.path.join(TEST_DIR, 'test_matrix', 'cerevisiae.chrI.HindIII_upgrade.hic')


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close('all')


@pytest.fixture(scope='module')
def binned_hic(tmp_path_factory):
    path = str(tmp_path_factory.mktemp('stats') / 'binned.hic')
    with fanc.load(HIC_FILE, mode='r') as hic:
        binned = hic.bin(10000, file_name=path)
        binned.close()
    with fanc.load(path, mode='r') as hic:
        yield hic


# -- statistics plots -------------------------------------------------------------

class TestSummaryStatistics:
    @pytest.mark.filterwarnings('error')
    def test_bars_plot32(self):
        """PLOT-32: seaborn barplot with palette but no hue (FutureWarning,
        removed in seaborn 0.14)."""
        stats = {'self-ligation': 3, 'total': 10, 'mapq': 2, 'valid': 5}
        fig, ax = plt.subplots()
        statistics.summary_statistics_plot(stats, ax=ax)
        assert [t.get_text() for t in ax.get_xticklabels()] == ['total', 'valid', 'mapq', 'self-ligation']
        assert [p.get_height() for p in ax.patches] == [10, 5, 2, 3]

    def test_include_exclude(self):
        stats = {'total': 10, 'valid': 5, 'a': 1, 'b': 2, 'c': 3}
        fig, ax = plt.subplots()
        statistics.summary_statistics_plot(stats, ax=ax, include=['a', 'c'], exclude=['total', 'valid'])
        assert [t.get_text() for t in ax.get_xticklabels()] == ['a', 'c']

    def test_only_own_axes_despined(self):
        fig, (a1, a2) = plt.subplots(1, 2)
        statistics.summary_statistics_plot({'total': 1}, ax=a1)
        assert not a1.spines['top'].get_visible()
        assert a2.spines['top'].get_visible()


class FakeRead(object):
    def __init__(self, d):
        self.d = d

    def re_distance(self):
        return self.d


class FakePair(object):
    def __init__(self, left, right):
        self.left, self.right = FakeRead(left), FakeRead(right)


class FakePairs(object):
    def __init__(self, distances):
        self.distances = distances
        self.read = 0

    def pairs(self, lazy=False):
        for d in self.distances:
            self.read += 1
            yield FakePair(d, 0)


class TestRestrictionSiteDistance:
    @pytest.mark.filterwarnings('error')
    def test_histogram_plot32(self):
        """PLOT-32: seaborn.distplot is deprecated (removed in seaborn 0.14)."""
        fig, ax = plt.subplots()
        statistics.restriction_site_distance_plot(FakePairs(np.arange(1000)), ax=ax)
        assert len(ax.patches) > 0
        assert ax.get_xlim()[1] == np.percentile(np.arange(1000), 95)
        assert ax.get_ylabel() == 'Density'

    def test_sample_size_plot35(self):
        """PLOT-35: `sample` read one pair more than requested."""
        pairs = FakePairs(np.arange(1000))
        fig, ax = plt.subplots()
        statistics.restriction_site_distance_plot(pairs, ax=ax, sample=100, max_percentile=None)
        assert pairs.read == 100
        # the median line is drawn last (after the KDE)
        assert ax.lines[-1].get_xdata()[0] == 49.5

    def test_max_distance_and_empty(self):
        fig, ax = plt.subplots()
        statistics.restriction_site_distance_plot(FakePairs([10, 20, 5000]), ax=ax,
                                                  max_distance=100, max_percentile=None)
        assert ax.lines[-1].get_xdata()[0] == 15
        fig, ax = plt.subplots()
        statistics.restriction_site_distance_plot(FakePairs([]), ax=ax)
        assert ax.texts[0].get_text() == 'No valid read pairs'


class TestOtherPlots:
    def test_ligation_bias(self):
        x = np.array([100, 1000, 10000])
        ratios = np.array([0.5, 1., 2.])
        ax = statistics.ligation_bias_plot((x, ratios, ratios, None), log=True)
        assert list(ax.get_lines()[0].get_ydata()) == [0, 1, 2]
        ax = statistics.ligation_bias_plot((x, ratios, ratios, None))
        assert ax.get_ylim() == (0, 3)

    def test_marginals(self, binned_hic):
        fig, ax = plt.subplots()
        statistics.marginals_plot(binned_hic, 'chrI', ax=ax)
        x, y = ax.lines[0].get_data()
        marginals = binned_hic.marginals(key=('chrI', 'chrI'))
        assert np.allclose(y, marginals)
        assert x[1] - x[0] == 10000
        assert np.isclose(ax.lines[1].get_ydata()[0], 0.1 * np.median(marginals[marginals > 0]))

    def test_distance_decay(self, binned_hic):
        fig, ax = plt.subplots()
        statistics.distance_decay_plot(binned_hic, binned_hic, ax=ax, chromosome='chrI',
                                       labels=['a', 'b'])
        assert [l.get_label() for l in ax.lines] == ['a', 'b']
        assert ax.get_xscale() == 'log'
        fig, ax = plt.subplots()
        statistics.distance_decay_plot(binned_hic, ax=ax)
        with pytest.raises(ValueError):
            statistics.distance_decay_plot(binned_hic, labels=['a', 'b'])

    def test_pca(self):
        from sklearn.decomposition import PCA
        data = np.random.RandomState(1).rand(4, 6)
        pca = PCA().fit(data)
        fig, ax = statistics.pca_plot(pca.transform(data), variance=pca, names=list('abcd'),
                                      eigenvectors=(1, 2))
        assert ax.get_xlabel().startswith('PC2 (') and ax.get_ylabel().startswith('PC3 (')
        assert len(ax.lines) == 4 and ax.get_legend() is not None

    def test_aggregate_ticks_plot34(self):
        """PLOT-34: the middle label sat half a pixel off the central pixel."""
        class Aggregate(object):
            def matrix(self):
                return np.arange(21 * 21, dtype=float).reshape(21, 21) - 200
        ax = statistics.aggregate_plot(Aggregate(), labels=['-', 'c', '+'], oe=True, log=True)
        assert list(ax.get_xticks()) == [0, 10, 20]
        assert list(ax.get_yticks()) == [0, 10, 20]
        image = ax.get_images()[0]
        assert image.get_clim() == (-240, 240)
        ax = statistics.aggregate_plot(Aggregate(), lower_triangular=True, plot_colorbar=False)
        assert ax.get_xlim() == (20.5, -0.5)

    def test_saddle_only_gc_ticks_plot33(self):
        """PLOT-33: with only_gc, the last tick was the second cutoff."""
        fig, axes = statistics.saddle_plot(np.zeros((5, 5)), [0.1, 0.2, 0.3, 0.4, 0.5], only_gc=True)
        assert list(axes[1].get_yticks()) == [0.1, 0.3, 0.5]

    def test_saddle(self):
        fig, axes = statistics.saddle_plot(np.zeros((5, 5)), [-0.5, -0.2, 0, 0.2, 0.4])
        assert list(axes[1].get_yticks()) == [-0.5, 0, 0.5]
        assert [t.get_text() for t in axes[0].get_xticklabels()] == ['active', 'inactive']
        fig, ax = plt.subplots()
        statistics.saddle_plot(np.zeros((5, 5)), [0] * 5, axes=(ax, None, None))


# -- configuration files -------------------------------------------------------------

class TestReadConfigFiles:
    def test_empty_and_broken_files_plot30(self, tmp_path):
        """PLOT-30: an empty, invalid or non-mapping fanc.conf stopped
        `import fanc` with an exception."""
        files = {}
        for name, content in [('empty', ''), ('invalid', 'a: [1'), ('list', '- a\n- b\n'),
                              ('valid', 'colormap_hic: viridis\n')]:
            files[name] = str(tmp_path / name)
            with open(files[name], 'w') as f:
                f.write(content)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter('always')
            configs = fanc_config.read_file_configs(
                [files[n] for n in ('empty', 'invalid', 'list', 'valid')] + [None, str(tmp_path / 'missing')])
        assert configs == [(files['valid'], {'colormap_hic': 'viridis'})]
        messages = ' '.join(str(x.message) for x in w)
        assert 'not valid YAML' in messages and "'option: value'" in messages

    def test_same_file_once(self, tmp_path):
        path = str(tmp_path / 'fanc.conf')
        with open(path, 'w') as f:
            f.write('colormap_hic: viridis\n')
        assert len(fanc_config.read_file_configs([path, os.path.join(str(tmp_path), '.', 'fanc.conf')])) == 1

    def test_documented_config_dir_plot31(self):
        """PLOT-31: ~/.config/fanc.conf (documented) was not read, only
        ~/.config/fanc/fanc.conf."""
        home = os.path.expanduser('~')
        assert os.path.join(home, '.config', 'fanc.conf') in fanc_config._config_file_locations
        assert os.path.join(home, '.config', 'fanc', 'fanc.conf') in fanc_config._config_file_locations

    def test_write_default_config(self, tmp_path):
        path = str(tmp_path / 'fanc.conf')
        fanc_config.write_default_config(path)
        with open(path) as f:
            assert yaml.safe_load(f) == fanc_config.default_config
        with pytest.raises(IOError):
            fanc_config.write_default_config(path)
        fanc_config.write_default_config(path, overwrite=True)


def _import_config(cwd, home, env=None):
    environment = dict(os.environ, HOME=str(home), PYTHONPATH=REPO_DIR)
    environment.pop('FANC_CONF', None)
    environment.update(env or {})
    return subprocess.run(
        [sys.executable, '-c', 'import fanc; from fanc.config import config; '
                               'print(config.colormap_hic, config.pad_empty_axis)'],
        cwd=str(cwd), env=environment, capture_output=True, text=True, timeout=300)


class TestConfigImport:
    @pytest.mark.parametrize('content', ['', 'a: [1', '- a\n'])
    def test_import_with_broken_file_plot30(self, tmp_path, content):
        (tmp_path / 'home').mkdir()
        (tmp_path / 'fanc.conf').write_text(content)
        result = _import_config(tmp_path, tmp_path / 'home')
        assert result.returncode == 0, result.stderr
        assert result.stdout.split()[0] == fanc_config.default_config['colormap_hic']

    def test_priority_and_locations_plot31(self, tmp_path):
        home = tmp_path / 'home'
        (home / '.config').mkdir(parents=True)
        (home / '.config' / 'fanc.conf').write_text('colormap_hic: low\npad_empty_axis: 2\nnot_an_option: 1\n')
        (tmp_path / 'env.conf').write_text('colormap_hic: env\n')
        result = _import_config(tmp_path, home, env={'FANC_CONF': str(tmp_path / 'env.conf')})
        assert result.returncode == 0, result.stderr
        assert result.stdout.split() == ['env', '2']
        assert "Config option 'not_an_option'" in result.stderr
        (tmp_path / 'fanc.conf').write_text('colormap_hic: cwd\n')
        result = _import_config(tmp_path, home, env={'FANC_CONF': str(tmp_path / 'env.conf')})
        assert result.stdout.split() == ['cwd', '2']
