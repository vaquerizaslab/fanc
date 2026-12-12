"""
Tests for 'fanc auto' task generation.

All tests use '--run-with test', which prints the generated commands
and their dependencies instead of running them.
"""
import os
import re
import shutil

import pytest

from fanc.commands.auto import auto

TEST_DIR = os.path.dirname(os.path.realpath(__file__))
GENOME = os.path.join(TEST_DIR, 'test_matrix', 'chrI.fa')
SAM1 = os.path.join(TEST_DIR, 'test_matrix', 'yeast.sample.chrI.1_sorted.sam')
SAM2 = os.path.join(TEST_DIR, 'test_matrix', 'yeast.sample.chrI.2_sorted.sam')

_task_re = re.compile(r'^(\d+) \(threads: (\d+), depends on: ([\d, ]*)\): (.*)$')


def _run_auto(capsys, inputs, output_folder, *extra):
    argv = ['fanc', 'auto'] + list(inputs) + [str(output_folder),
                                              '-g', GENOME, '-r', 'HindIII',
                                              '-b', '10kb', '-n', 'sample',
                                              '--run-with', 'test'] + list(extra)
    auto(argv)
    tasks = []
    for line in capsys.readouterr().out.splitlines():
        m = _task_re.match(line)
        if m is not None:
            tasks.append(m.group(4).split())
    return tasks


def _write_4dn_pairs(file_name, offset=0):
    with open(file_name, 'w') as f:
        f.write('## pairs format v1.0\n')
        f.write('#columns: readID chr1 pos1 chr2 pos2 strand1 strand2\n')
        for i in range(5):
            f.write('r{0}\tchrI\t{1}\tchrI\t{2}\t+\t-\n'.format(i, 1000 + offset + i * 100,
                                                               50000 + offset + i * 100))


def _subcommand(task):
    """First token after 'fanc' and its global options (-v..., -l <file>)."""
    i = 1
    while i < len(task) and task[i].startswith('-'):
        i += 2 if task[i] == '-l' else 1
    return task[i]


def _subcommand_tasks(tasks, subcommand):
    return [t for t in tasks if _subcommand(t) == subcommand]


class TestAutoPairsTxtInputs:
    """AUDIT AUTO-1: every pairs text input must be processed exactly once."""

    def test_two_pairs_txt_inputs(self, tmpdir, capsys):
        a = os.path.join(str(tmpdir), 'A.pairs.txt')
        b = os.path.join(str(tmpdir), 'B.pairs.txt')
        _write_4dn_pairs(a)
        _write_4dn_pairs(b, offset=7)
        tasks = _run_auto(capsys, [a, b], os.path.join(str(tmpdir), 'out'))

        pairs_tasks = _subcommand_tasks(tasks, "pairs")
        filter_tasks = [t for t in pairs_tasks if '-d' in t]
        filtered_files = [t[-1] for t in filter_tasks]
        assert len(filtered_files) == 2
        assert len(set(filtered_files)) == 2

        hic_tasks = _subcommand_tasks(tasks, 'hic')
        merge_tasks = [t for t in hic_tasks if '-b' not in t and t[-3].endswith('.hic')]
        assert len(merge_tasks) == 1
        merge_inputs = merge_tasks[0][-3:-1]
        assert len(set(merge_inputs)) == 2


class TestAutoSamInputs:
    def _sam_inputs(self, tmpdir, n):
        files = []
        for i in range(n):
            target = os.path.join(str(tmpdir), 's{}_{}.sam'.format(i // 2, i % 2 + 1))
            shutil.copy(SAM1 if i % 2 == 0 else SAM2, target)
            files.append(target)
        return files

    def test_sambamba_used_by_default(self, tmpdir, capsys):
        """AUDIT AUTO-2"""
        tasks = _run_auto(capsys, self._sam_inputs(tmpdir, 2), os.path.join(str(tmpdir), 'out'))
        sort_tasks = _subcommand_tasks(tasks, 'sort_sam')
        assert len(sort_tasks) == 2
        for t in sort_tasks:
            assert '--no-sambamba' not in t

    def test_no_sambamba_flag(self, tmpdir, capsys):
        """AUDIT AUTO-2"""
        tasks = _run_auto(capsys, self._sam_inputs(tmpdir, 2), os.path.join(str(tmpdir), 'out'),
                          '--no-sambamba')
        sort_tasks = _subcommand_tasks(tasks, 'sort_sam')
        assert len(sort_tasks) == 2
        for t in sort_tasks:
            assert '--no-sambamba' in t

    def test_odd_number_of_sam_files(self, tmpdir, capsys):
        """AUDIT AUTO-3: must be a usage error, not an IndexError"""
        with pytest.raises(SystemExit):
            _run_auto(capsys, self._sam_inputs(tmpdir, 3), os.path.join(str(tmpdir), 'out'))

    def test_two_sam_pairs(self, tmpdir, capsys):
        tasks = _run_auto(capsys, self._sam_inputs(tmpdir, 4), os.path.join(str(tmpdir), 'out'))
        load_tasks = [t for t in _subcommand_tasks(tasks, 'pairs') if '-us' in t]
        assert len(load_tasks) == 2
        outputs = [t[-1] for t in load_tasks]
        assert len(set(outputs)) == 2


class TestAutoBinnedFileNames:
    """AUDIT TOOL-8: binned file names must describe the bin size exactly."""

    def test_bin_size_labels(self, tmpdir, capsys):
        a = os.path.join(str(tmpdir), 'A.pairs.txt')
        _write_4dn_pairs(a)
        tasks = _run_auto(capsys, [a], os.path.join(str(tmpdir), 'out'),
                          '-b', '1500', '2500', '2.5mb', '10kb')
        binned = [os.path.basename(t[-1]) for t in _subcommand_tasks(tasks, 'hic') if '-b' in t]
        assert sorted(binned) == sorted(['sample_1.5kb.hic', 'sample_2.5kb.hic',
                                         'sample_2.5mb.hic', 'sample_10kb.hic'])
