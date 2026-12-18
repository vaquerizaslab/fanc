"""
Tests for the remaining modules in fanc/tools: load.py (fanc.load),
sambam.pyx (natural read-name comparison, C implementation of samtools'
strnum_cmp), signal_handling.py, emails.py and dummy.py.

Regression tests for bugs found in the tools audit carry a
``# Regression TOOL-n`` comment (see AUDIT.md, section 10).
"""
import os
import random
import signal
from functools import cmp_to_key
from unittest import mock

import genomic_regions as gr
import numpy as np
import pysam
import pytest
import tables

import fanc
from fanc.hic import Hic
from fanc.registry import class_id_dict
from fanc.tools.load import load
from fanc.tools.sambam import natural_cmp

TEST_DIR = os.path.dirname(os.path.realpath(__file__))
MATRIX_DIR = os.path.join(TEST_DIR, 'test_matrix')
LOAD_DIR = os.path.join(TEST_DIR, 'test_load')


# ---------------------------------------------------------------------------
# load
# ---------------------------------------------------------------------------

def _small_hic(path):
    from genomic_regions import GenomicRegion
    hic = Hic(file_name=str(path), mode='w')
    hic.add_regions([GenomicRegion('chr1', i * 1000 + 1, (i + 1) * 1000) for i in range(3)])
    hic.add_edge([0, 1, 5])
    hic.flush()
    hic.close()
    return str(path)


class TestLoad:
    def test_fanc_file(self, tmp_path):
        path = _small_hic(tmp_path / 'x.hic')
        with load(path) as hic:
            assert isinstance(hic, Hic)
            assert hic.file.mode == 'r'
            assert len(hic.regions) == 3

    def test_mode(self, tmp_path):
        path = _small_hic(tmp_path / 'x.hic')
        hic = load(path, mode='a')
        try:
            assert hic.file.mode == 'a'
        finally:
            hic.close()

    def test_expanduser(self, tmp_path, monkeypatch):
        monkeypatch.setenv('HOME', str(tmp_path))
        _small_hic(tmp_path / 'x.hic')
        with load('~/x.hic') as hic:
            assert isinstance(hic, Hic)

    def test_bytes_classid(self, tmp_path):
        path = _small_hic(tmp_path / 'x.hic')
        with tables.open_file(path, 'a') as f:
            node = f.get_node('/', 'meta_information').meta_node
            node.attrs['_classid'] = node.attrs['_classid'].encode()
        with load(path) as hic:
            assert isinstance(hic, Hic)

    def test_cooler(self):
        from fanc.compatibility.cooler import CoolerHic
        with load(os.path.join(MATRIX_DIR, 'test_cooler.hic')) as hic:
            assert isinstance(hic, CoolerHic)

    def test_juicer(self):
        from fanc.compatibility.juicer import JuicerHic
        with load(os.path.join(MATRIX_DIR, 'test_juicer.hic')) as hic:
            assert isinstance(hic, JuicerHic)

    def test_region_files(self):
        with load(os.path.join(LOAD_DIR, 'test.bed')) as bed:
            assert isinstance(bed, gr.Bed)
        sam = load(os.path.join(LOAD_DIR, 'test.sam'))
        assert isinstance(sam, pysam.AlignmentFile)
        sam.close()

    def test_cooler_check_error(self, tmp_path, monkeypatch):
        import fanc.compatibility.cooler as cooler_module

        def fail(file_name):
            raise OSError('cannot read')
        monkeypatch.setattr(cooler_module, 'is_cooler', fail)
        with load(os.path.join(LOAD_DIR, 'test.bed')) as bed:
            assert isinstance(bed, gr.Bed)

    def test_unknown_classid(self, tmp_path):
        path = _small_hic(tmp_path / 'x.hic')
        with tables.open_file(path, 'a') as f:
            f.get_node('/', 'meta_information').meta_node.attrs['_classid'] = 'NO_SUCH_CLASS'
        with pytest.raises(ValueError, match='NO_SUCH_CLASS'):
            load(path)

    def test_hdf5_without_meta(self, tmp_path):
        path = str(tmp_path / 'plain.h5')
        with tables.open_file(path, 'w') as f:
            f.create_group('/', 'g')
        with pytest.raises(ValueError):
            load(path)

    def test_missing(self, tmp_path):
        with pytest.raises((OSError, ValueError)):
            load(str(tmp_path / 'missing.hic'))

    def test_unknown(self):
        with pytest.raises(ValueError):
            load(os.path.join(LOAD_DIR, 'foo.txt'))

    def test_fanc_load_is_tools_load(self):
        assert fanc.load is load

    # Regression TOOL-14: errors in the FAN-C class constructor are swallowed, the file is then reported as an unknown type
    def test_constructor_error_propagates(self, tmp_path, monkeypatch):
        path = _small_hic(tmp_path / 'x.hic')
        with tables.open_file(path, 'r') as f:
            classid = f.get_node('/', 'meta_information').meta_node.attrs['_classid']

        def broken(*args, **kwargs):
            raise tables.NoSuchNodeError('regions table missing')
        monkeypatch.setitem(class_id_dict, classid, broken)
        with pytest.raises(tables.NoSuchNodeError):
            load(path)


# ---------------------------------------------------------------------------
# sambam.natural_cmp
# ---------------------------------------------------------------------------

def _sign(x):
    return (x > 0) - (x < 0)


class TestNaturalCmp:
    @pytest.mark.parametrize('a, b, sign', [
        (b'read1', b'read2', -1),
        (b'read10', b'read9', 1),
        (b'read10', b'read10', 0),
        (b'read10/1', b'read10/2', 0),
        (b'chr10', b'chr9', 1),
        (b'a', b'b', -1),
        (b'', b'', 0),
        (b'a', b'', 1),
        (b'', b'a', -1),
        (b'r1', b'r01', 0),
        (b'r01', b'r1', 0),
        (b'1a', b'01b', -1),
        (b'r0', b'r00', 0),
        (b'r10a', b'r010b', -1),
        (b'r1x', b'r1', 1),
        (b'r1', b'r1x', -1),
        (b'r12', b'r1x', 1),
        (b'r1x', b'r12', -1),
        (b'r123', b'r124', -1),
        (b'r124', b'r123', 1),
        (b'r1234', b'r124', 1),
        (b'r124', b'r1234', -1),
        (b'x', b'x/1', -1),
    ])
    def test_cases(self, a, b, sign):
        assert _sign(natural_cmp(a, b)) == sign
        assert _sign(natural_cmp(b, a)) == -sign

    def test_pe_suffix_option(self):
        assert natural_cmp(b'r1/1', b'r1/2') == 0
        assert natural_cmp(b'r1/1', b'r1/2', ignore_pe_suffix=False) < 0

    def test_requires_bytes(self):
        with pytest.raises(AssertionError):
            natural_cmp('a', b'b')
        with pytest.raises(AssertionError):
            natural_cmp(b'a', 'b')

    def test_matches_samtools_sort_n(self, tmp_path):
        rng = random.Random(1)
        names = set()
        while len(names) < 300:
            parts = [rng.choice(['SRR', 'r', 'HWI:', 'a_', '']) for _ in range(rng.randint(1, 3))]
            name = ''.join(p + str(rng.randint(0, 3000)) + rng.choice(['', ':', '.', 'x'])
                           for p in parts)
            names.add(name)
        names = list(names)
        sam = str(tmp_path / 'in.sam')
        with open(sam, 'w') as f:
            f.write('@SQ\tSN:chr1\tLN:1000\n')
            for n in names:
                f.write('{}\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\n'.format(n))
        out = str(tmp_path / 'out.sam')
        pysam.sort('-n', '-o', out, sam)
        with pysam.AlignmentFile(out) as f:
            samtools_order = [a.query_name for a in f]
        ours = sorted(names, key=lambda n: cmp_to_key(natural_cmp)(n.encode()))
        assert ours == samtools_order

    # Regression TOOL-29: equal numbers with different zero padding: the padding decides immediately, samtools (>= 1.x) compares the rest of the name first
    @pytest.mark.parametrize('first, second', [(b'r1a', b'r01b'), (b'HWI:400.', b'HWI:0400:a')])
    def test_zero_padding_like_samtools(self, first, second):
        # order produced by samtools 1.25 sort -n
        assert natural_cmp(first, second) < 0
        assert natural_cmp(second, first) > 0


# ---------------------------------------------------------------------------
# signal_handling
# ---------------------------------------------------------------------------

@pytest.fixture
def restore_signals():
    saved = {s: signal.getsignal(s) for s in (signal.SIGUSR1, signal.SIGUSR2, signal.SIGINT)}
    yield
    for s, h in saved.items():
        signal.signal(s, h)


class TestSignalHandling:
    def test_trap(self, restore_signals):
        from fanc.tools.signal_handling import (enable_signal_traps, disable_signal_traps,
                                                TrappedSignalException)
        enable_signal_traps()  # default: config.trap_signals
        with pytest.raises(TrappedSignalException, match='SIGUSR1'):
            os.kill(os.getpid(), signal.SIGUSR1)
        disable_signal_traps(['SIGUSR2'])
        assert signal.getsignal(signal.SIGUSR2) == signal.SIG_DFL
        disable_signal_traps()
        assert signal.getsignal(signal.SIGUSR1) == signal.SIG_DFL

    def test_enable_twice_restores_original(self, restore_signals):
        from fanc.tools.signal_handling import enable_signal_traps, disable_signal_traps

        def handler(signum, frame):
            pass
        signal.signal(signal.SIGUSR2, handler)
        enable_signal_traps(['SIGUSR2'])
        enable_signal_traps(['SIGUSR2'])
        disable_signal_traps(['SIGUSR2'])
        assert signal.getsignal(signal.SIGUSR2) is handler

    def test_handler_without_signal_name(self):
        from fanc.tools.signal_handling import _trapped_signal_handler, TrappedSignalException
        with mock.patch('signal.Signals', side_effect=AttributeError):
            with pytest.raises(TrappedSignalException, match='Trapped signal 10$'):
                _trapped_signal_handler(10, None)

    # Regression TOOL-19: disable_signal_traps sets SIG_DFL instead of restoring the previous handler
    def test_disable_restores_previous_handler(self, restore_signals):
        from fanc.tools.signal_handling import enable_signal_traps, disable_signal_traps
        previous = signal.getsignal(signal.SIGINT)
        enable_signal_traps(['SIGINT'])
        disable_signal_traps(['SIGINT'])
        assert signal.getsignal(signal.SIGINT) is previous


# ---------------------------------------------------------------------------
# emails
# ---------------------------------------------------------------------------

@pytest.fixture
def smtp():
    with mock.patch('smtplib.SMTP') as m:
        yield m


@pytest.fixture
def email_config(monkeypatch):
    from fanc.config import config
    for key, value in (('email_from_address', 'from@example.org'),
                       ('email_smtp_server', 'smtp.example.org'),
                       ('email_smtp_port', 587),
                       ('email_smtp_username', 'user'),
                       ('email_smtp_password', 'pw')):
        monkeypatch.setitem(config, key, value)
    return config


class TestEmails:
    def test_config_defaults(self, smtp, email_config):
        from fanc.tools.emails import send_email
        send_email('to@example.org', '<b>hi</b>', subject='Done')
        smtp.assert_called_once_with('smtp.example.org', port=587)
        server = smtp.return_value
        server.ehlo.assert_called_once()
        server.starttls.assert_called_once()
        server.login.assert_called_once_with('user', 'pw')
        from_, to, msg = server.sendmail.call_args[0]
        assert from_ == 'from@example.org' and to == 'to@example.org'
        assert 'Subject: [FAN-C] Done' in msg
        assert 'text/html' in msg

    def test_explicit(self, smtp, email_config):
        from fanc.tools.emails import send_email
        send_email('to@example.org', 'hi', subject=None, from_address='me@example.org',
                   server=('mail.example.org',), credentials=('u', 'p'),
                   include_default_subject=False, html=False)
        smtp.assert_called_once_with('mail.example.org')
        server = smtp.return_value
        server.login.assert_called_once_with('u', 'p')
        msg = server.sendmail.call_args[0][2]
        assert 'Subject: \n' in msg or 'Subject: ' in msg
        assert '[FAN-C]' not in msg
        assert 'text/plain' in msg

    def test_no_starttls_no_login(self, smtp, email_config, monkeypatch):
        import smtplib
        from fanc.tools.emails import send_email
        monkeypatch.setitem(email_config, 'email_smtp_username', None)
        smtp.return_value.starttls.side_effect = smtplib.SMTPException
        send_email('to@example.org', 'hi', server='mail.example.org')
        smtp.return_value.login.assert_not_called()
        smtp.return_value.sendmail.assert_called_once()

    @pytest.mark.parametrize('server, call', [
        ('mail.example.org:2525', mock.call('mail.example.org', port=2525)),
        (('mail.example.org', 25), mock.call('mail.example.org', port=25)),
        (('mail.example.org', None), mock.call('mail.example.org')),
    ])
    def test_server_and_port(self, smtp, email_config, server, call):
        from fanc.tools.emails import send_email
        send_email('to@example.org', 'hi', server=server)
        assert smtp.call_args == call

    def test_quit_fails(self, smtp, email_config):
        import smtplib
        from fanc.tools.emails import send_email
        smtp.return_value.quit.side_effect = smtplib.SMTPServerDisconnected
        send_email('to@example.org', 'hi')
        smtp.return_value.close.assert_called_once()

    def test_closed_on_error(self, smtp, email_config):
        from fanc.tools.emails import send_email
        smtp.return_value.sendmail.side_effect = RuntimeError('fail')
        with pytest.raises(RuntimeError):
            send_email('to@example.org', 'hi')
        smtp.return_value.quit.assert_called_once()

    def test_missing_config(self, smtp, email_config, monkeypatch):
        from fanc.tools.emails import send_email
        monkeypatch.setitem(email_config, 'email_from_address', None)
        with pytest.raises(ValueError, match='from_address'):
            send_email('to@example.org', 'hi')
        monkeypatch.setitem(email_config, 'email_from_address', 'a@b')
        monkeypatch.setitem(email_config, 'email_smtp_server', None)
        with pytest.raises(ValueError, match='server'):
            send_email('to@example.org', 'hi')

    # Regression TOOL-18: the port in "host:port" is never used (checks len(host) == 2)
    def test_server_port(self, smtp, email_config):
        from fanc.tools.emails import send_email
        send_email('to@example.org', 'hi', server='mail.example.org:2525')
        args, kwargs = smtp.call_args
        assert kwargs.get('port', args[1] if len(args) > 1 else None) in (2525, '2525')

    # Regression TOOL-18: the SMTP connection is never closed
    def test_connection_closed(self, smtp, email_config):
        from fanc.tools.emails import send_email
        send_email('to@example.org', 'hi')
        assert smtp.return_value.quit.called or smtp.return_value.close.called


# ---------------------------------------------------------------------------
# dummy (sample Hi-C objects)
# ---------------------------------------------------------------------------

class TestDummy:
    def test_sample_hic(self, tmp_path):
        from fanc.tools import dummy
        hic = dummy.sample_hic(file_name=str(tmp_path / 'x.hic'))
        try:
            assert len(hic.regions) == 12
            m = hic.matrix(norm=False)
            assert m[0, 0] == 1 and m[0, 11] == 12 and m[1, 1] == 13
            assert m[11, 11] == 78
            assert np.array_equal(m, m.T)
        finally:
            hic.close()

    def test_sample_hic_big(self):
        from fanc.tools import dummy
        hic = dummy.sample_hic_big()
        try:
            n = len(hic.regions)
            assert n == 120
            m = hic.matrix(norm=False)
            assert m[0, 0] == n and m[3, 5] == 3 + n - 2
        finally:
            hic.close()

    def test_sample_fa_hic(self):
        from fanc.tools import dummy
        hic = dummy.sample_fa_hic(zero_indices={1})
        try:
            m = hic.matrix(norm=False, mask=False)
            assert m.shape == (120, 120)
            assert np.all(m[1] == 0) and m[0, 0] == 1 and m[0, 2] == 3
        finally:
            hic.close()

    def test_sample_homogenous_hic(self):
        from fanc.tools import dummy
        hic = dummy.sample_homogenous_hic(fill_value=2.0, zero_indices={0})
        try:
            m = hic.matrix(norm=False, mask=False)
            assert np.all(m[0] == 0)
            assert np.all(m[1:, 1:] == 2.0)
        finally:
            hic.close()

    def test_sample_matrices(self):
        from fanc.tools import dummy
        m1 = dummy.sample_hic_matrix1()
        m2 = dummy.sample_hic_matrix2()
        try:
            a = np.array(m1.matrix(norm=False))
            b = np.array(m2.matrix(norm=False))
            assert a[0, 9] == 5 and a[5, 9] == 9 and a[4, 6] == 3
            assert a.sum() == 2 * np.triu(a, 1).sum() + np.trace(a)
            assert np.all(b[4] == 0) and np.all(b[7] == 0)
            keep = [0, 1, 2, 3, 5, 6, 8, 9]
            assert np.array_equal(a[np.ix_(keep, keep)], b[np.ix_(keep, keep)])
        finally:
            m1.close()
            m2.close()

    # Regression TOOL-28: chr3 bins overlap (step 500, length 1000)
    @pytest.mark.parametrize('name', ['sample_hic', 'sample_hic_big', 'sample_fa_hic',
                                      'sample_homogenous_hic'])
    def test_regions_do_not_overlap(self, name):
        from fanc.tools import dummy
        hic = getattr(dummy, name)()
        try:
            regions = list(hic.regions)
            for a, b in zip(regions, regions[1:]):
                if a.chromosome == b.chromosome:
                    assert b.start > a.end
        finally:
            hic.close()
