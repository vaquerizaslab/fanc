import tables as t
import numpy as np
import pytest
from fanc.general import Mask, Maskable, MaskedTable, MaskFilter, FileBased
import os
import pickle
import tempfile
from fanc.tools.files import create_or_open_pytables_file


class TestMask:
    
    def test_instantiate(self):
        mask = Mask(ix=0, name='test', description='test description')
        assert mask.ix == 0
        assert mask.name == 'test'
        assert mask.description == 'test description'
        
        mask = Mask(ix=0, name='test')
        assert mask.ix == 0
        assert mask.name == 'test'
        assert mask.description == ''


class TestMaskable:
    
    def test_instantiate(self, tmpdir):
        # no args
        maskable1 = Maskable()
        assert isinstance(maskable1._mask, t.table.Table)
        maskable1.close()
        
        # string args
        maskable2 = Maskable(str(tmpdir) + "/test1.h5")
        assert isinstance(maskable2._mask, t.table.Table)
        maskable2.close()
        
        # file args
        h5_file = create_or_open_pytables_file(str(tmpdir) + "/test2.h5")
        maskable3 = Maskable(h5_file)
        assert isinstance(maskable3._mask, t.table.Table)
        maskable3.close()
        h5_file.close()
        
        # table args
        h5_file2 = create_or_open_pytables_file(str(tmpdir) + "/test3.h5")
        table = h5_file2.create_table("/", 'mask', Maskable.MaskDescription)
        maskable4 = Maskable(table)
        assert isinstance(maskable4._mask, t.table.Table)
        maskable4.close()
        h5_file2.close()
        
        # inherited
        class MaskableContainerTest1(Maskable):
            def __init__(self):
                Maskable.__init__(self)
        
        mc1 = MaskableContainerTest1()
        assert isinstance(mc1._mask, t.table.Table)
        mc1.close()
        
        class MaskableContainerTest2(Maskable):
            def __init__(self, h5_file):
                self.file = h5_file
                Maskable.__init__(self)

        h5_file3 = create_or_open_pytables_file(str(tmpdir) + "/test4.h5")
        mc2 = MaskableContainerTest2(h5_file3)
        assert isinstance(mc2._mask, t.table.Table)
        mc2.close()
    
    def test_get_default_masks(self):
        maskable = Maskable()
        default = maskable.get_mask(0)
        assert default.ix == 0
        assert default.name == 'default'
        assert default.description == 'Default mask'
        
        default = maskable.get_mask('default')
        assert default.ix == 0
        assert default.name == 'default'
        assert default.description == 'Default mask'
        maskable.close()
    
    def test_add_description(self):
        maskable = Maskable()
        
        mask = maskable.add_mask_description('test', 'description')
        maskret = maskable.get_mask(1)
        assert maskret.ix == 1
        assert maskret.name == 'test'
        assert maskret.description == 'description'
        
        assert maskret.ix == mask.ix
        assert maskret.name == mask.name
        assert maskret.description == mask.description
        maskable.close()
        
    def test_get_masks_by_ix(self):
        
        maskable = Maskable()
        
        maskable.add_mask_description('one', '1')
        maskable.add_mask_description('two', '2')
        maskable.add_mask_description('three', '3')
        maskable.add_mask_description('four', '4')
        
        ix = 31
        masks = maskable.get_masks(ix)
        assert masks[0].name == 'default'
        assert masks[1].name == 'one'
        assert masks[2].name == 'two'
        assert masks[3].name == 'three'
        assert masks[4].name == 'four'
        
        ix = 29
        masks = maskable.get_masks(ix)
        assert masks[0].name == 'default'
        assert masks[1].name == 'two'
        assert masks[2].name == 'three'
        assert masks[3].name == 'four'
        
        ix = 16
        masks = maskable.get_masks(ix)
        assert masks[0].name == 'four'
        
        ix = -1
        masks = maskable.get_masks(ix)
        assert len(masks) == 0
        maskable.close()


class TestMaskedTable:
    class ExampleFilter(MaskFilter):
        def __init__(self, cutoff=25):
            super(TestMaskedTable.ExampleFilter, self).__init__()
            self.cutoff = cutoff
            
        def valid(self, test):
            if test['b'] < self.cutoff:
                return False
            return True
            
    def setup_method(self, method):
        f = create_or_open_pytables_file()
        test_description = {
            'a': t.StringCol(50, pos=0),
            'b': t.Int32Col(pos=1),
            'c': t.Float32Col(pos=2)
        }
        self.table = MaskedTable(f.get_node("/"), "test", test_description)
        
        row = self.table.row
        for i in range(0, 50):
            row['a'] = "test_%d" % i 
            row['b'] = 0 + i
            row['c'] = 0.0 + i
            row.append()
        
        self.table.flush(update_index=True)
        
        self.filtered_table = MaskedTable(f.get_node("/"), "test_filter", test_description)
        
        row = self.filtered_table.row
        for i in range(0, 50):
            row['a'] = "test_%d" % i 
            row['b'] = 0 + i
            row['c'] = 0.0 + i
            row.append()
        
        self.filtered_table.flush(update_index=True)
        self.filtered_table.filter(TestMaskedTable.ExampleFilter())
        self.file = f

    def teardown_method(self, method):
        self.file.close()
        
    def test_initialize(self):
        assert len(self.table) == 50
        for i in range(0,50):
            assert self.table[i][4] == i
    
    def test_len(self):
        assert len(self.filtered_table) == 25
    
    def test_select(self):
        # single positive index        
        assert self.filtered_table[0][1] == 25
        # single negative index
        assert self.filtered_table[-1][1] == 49
        # slice
        x = self.filtered_table[1:3]
        assert np.array_equal(tuple(x[0]), (b'test_26', 26, 26.0, 0, 1))
        assert np.array_equal(tuple(x[1]), (b'test_27', 27, 27.0, 0, 2))
    
    def test_filter(self):
        self.table.filter(TestMaskedTable.ExampleFilter())
        
        i = 0
        masked_i = -1
        for row in self.table:
            if row[self.table._mask_field] > 0:
                assert row[self.table._mask_index_field] == masked_i
                assert row[self.table._mask_field] == 1
                masked_i -= 1
            else:
                assert row[self.table._mask_index_field] == i
                i += 1
            
    def test_masked(self):
        assert self.filtered_table.masked_rows()[0][1] == 0
        assert self.filtered_table.masked_rows()[-1][1] == 24
        
        masked_ix = -1
        for row in self.filtered_table.masked_rows():
            assert row[self.table._mask_index_field] == masked_ix
            masked_ix -= 1

    def test_exclude_filters(self):
        t = self.filtered_table
        assert len(list(t.iterrows(excluded_filters=1))) == 50


class RegisteredTable(t.Table):
    # Class identifier. Enough for registration,
    # which is taken care of by MetaNode 
    _c_classid = 'REGISTEREDTABLE'
    
    def __init__(self, parentnode, name,
                 description=None, title="", filters=None,
                 expectedrows=None, chunkshape=None,
                 byteorder=None, _log=True):

        # normal Table init
        t.Table.__init__(self, parentnode, name, description,
                         title, filters, expectedrows, chunkshape,
                         byteorder, _log)


class TestFileBased:
    def test_read_only(self, tmpdir):
        f = FileBased(str(tmpdir) + "/test.file")
        f.file.create_table("/", "test1", {'a': t.Int32Col()})
        f.close()

        r = FileBased(str(tmpdir) + "/test.file", mode='r')
        with pytest.raises(t.FileModeError):
            r.file.create_table("/", "test2", {'b': t.Int32Col()})
        r.close()

    def test_tmp(self, tmpdir):
        filename = str(tmpdir) + "/test.file"
        f = FileBased(file_name=filename, mode='a', tmpdir=str(tmpdir))
        assert not os.path.isfile(filename)
        assert os.path.isfile(f.tmp_file_name)
        f.close()
        assert os.path.isfile(filename)
        assert not os.path.isfile(f.tmp_file_name)

    def test_tmp_with(self, tmpdir):
        filename = str(tmpdir) + "/test.file"
        with FileBased(file_name=filename, mode='a', tmpdir=str(tmpdir)) as f:
            assert not os.path.isfile(filename)
            assert os.path.isfile(f.tmp_file_name)
        assert os.path.isfile(filename)
        assert not os.path.isfile(f.tmp_file_name)

    def test_tmp_with_exception(self, tmpdir):
        # The exception must propagate, the temporary copy must be removed
        # and the (new) destination file must not be created.
        filename = str(tmpdir) + "/test.file"
        with pytest.raises(RuntimeError, match='boom'):
            with FileBased(file_name=filename, mode='a', tmpdir=str(tmpdir.mkdir('tmp'))) as f:
                assert not os.path.isfile(filename)
                assert os.path.isfile(f.tmp_file_name)
                raise RuntimeError('boom')
        assert not os.path.isfile(filename)
        assert not os.path.isfile(f.tmp_file_name)

    def test_tmp_with_existing(self, tmpdir):
        filename = str(tmpdir) + "/test.file"
        f = FileBased(str(tmpdir) + "/test.file")
        f.file.create_table("/", "test1", {'a': t.Int32Col()})
        f.close()
        assert os.path.isfile(filename)
        with FileBased(file_name=filename, mode='a', tmpdir=str(tmpdir)) as f:
            f.file.create_table("/", "test2", {'b': t.Int32Col()})
            assert os.path.isfile(f.tmp_file_name)
        assert os.path.isfile(filename)
        assert not os.path.isfile(f.tmp_file_name)
        with FileBased(file_name=filename, mode='r') as f:
            assert 'test1' in f.file.root
            assert 'test2' in f.file.root


class TestPytablesInheritance:
    class MinTable(t.Table):

        def __init__(self):
    
            f = t.open_file('bla', 'a', driver="H5FD_CORE", driver_core_backing_store=0)
    
            description = {
                'c1': t.Int32Col(),
                'c2': t.Int16Col()
            }
    
            t.Table.__init__(self, f.get_node('/'), 'test',
                             description=description)
    
            self._enable_index()
    
            row = self.row
            row['c1'] = 0
            row.append()
            self.flush()
            self.file = f
    
        def _enable_index(self):
            self.cols.c1.create_index()

    def test_table_wrapper_with_index(self):
        m = TestPytablesInheritance.MinTable()
        # next line fails in unpatched code
        [x.fetch_all_fields() for x in m.where('c1 == 0')]
        m.file.close()

    def test_no_wrapper_with_index(self):
        f = t.open_file('bla2', 'a', driver="H5FD_CORE", driver_core_backing_store=0)
        table = t.Table(f.get_node('/'), 'test', {'c1': t.Int32Col(), 'c2': t.Int16Col()}, title='test')
        table.row['c1'] = 0
        table.row.append()
        table.flush()
        table.cols.c1.create_index()
        [x.fetch_all_fields() for x in table.where('c1 == 0')]
        f.close()
        
    def test_registered_table(self, tmpdir):
        h5_file = create_or_open_pytables_file(str(tmpdir) + "/test.h5")
        table = RegisteredTable(h5_file.get_node('/'), 'test', {'c1': t.Int32Col(), 'c2': t.Int16Col()}, 'test')
        table.row['c1'] = 0
        table.row.append()
        table.flush()
        table.close()
        h5_file.close()

        h5_file_ret = create_or_open_pytables_file(str(tmpdir) + "/test.h5")
        table = h5_file_ret.get_node('/', 'test')
        assert type(table) == RegisteredTable
        h5_file_ret.close()


class TestMetaInformation:

    def test_create(self):
        with FileBased() as f:
            f.meta.test = 'test'
            assert f.meta.test == 'test'

            f.meta['test2'] = 1
            assert f.meta['test2'] == 1

            assert f.meta._classid == 'FILEBASED'

            with pytest.raises(AttributeError):
                _ = f.meta.foo

            with pytest.raises(KeyError):
                _ = f.meta['foo']

    def test_load(self, tmpdir):
        with FileBased(file_name=str(tmpdir) + '/test.h5') as f:
            f.meta.test = 'test'
            f.meta.test2 = 1

        with FileBased(file_name=str(tmpdir) + '/test.h5', mode='r') as f:
            assert f.meta.test == 'test'
            assert f.meta.test2 == 1

            with pytest.raises(t.FileModeError):
                f.meta.test = 'foo'

            with pytest.raises(t.FileModeError):
                f.meta['test'] = 'foo'


# ---------------------------------------------------------------------------
# Audit of fanc/general.py: regression tests and coverage
# ---------------------------------------------------------------------------

from fanc.general import FileGroup, MAX_MASK_IX
from fanc.registry import class_id_dict


class CutoffFilter(MaskFilter):
    def __init__(self, cutoff, mask=None):
        if mask is None:
            super(CutoffFilter, self).__init__()
        else:
            super(CutoffFilter, self).__init__(mask=mask)
        self.cutoff = cutoff

    def valid(self, row):
        return row['b'] >= self.cutoff


def _masked_table(h5_file, n=10, name='x', **kwargs):
    table = MaskedTable(h5_file.get_node('/'), name, {'b': t.Int32Col(pos=0)}, **kwargs)
    row = table.row
    for i in range(n):
        row['b'] = i
        row.append()
    table.flush(update_index=True)
    return table


@pytest.fixture
def h5():
    f = create_or_open_pytables_file()
    yield f
    f.close()


@pytest.fixture
def filtered(h5):
    """10 rows (b = 0..9), rows with b < 3 masked by the default mask."""
    table = _masked_table(h5)
    table.filter(CutoffFilter(3))
    return table


def _bs(rows):
    return [int(r['b']) for r in rows]


class TestFileBasedAudit:
    def test_tmpdir_r_plus_keeps_changes(self, tmpdir):
        # r+ is a writable mode: changes made in the temporary copy must be
        # copied back on close (they were silently discarded)
        path = str(tmpdir.join('rplus.h5'))
        with FileBased(path, mode='w') as f:
            f.meta.value = 1
        with FileBased(path, mode='r+', tmpdir=str(tmpdir.mkdir('tmp'))) as f:
            f.meta.value = 2
        with FileBased(path, mode='r') as f:
            assert f.meta.value == 2

    def test_tmpdir_read_only_leaves_original(self, tmpdir):
        path = str(tmpdir.join('ro.h5'))
        with FileBased(path, mode='w') as f:
            f.meta.value = 1
        before = os.path.getmtime(path)
        f = FileBased(path, mode='r', tmpdir=str(tmpdir.mkdir('tmp')))
        tmp_file = f.tmp_file_name
        assert os.path.isfile(tmp_file)
        assert f.meta.value == 1
        f.close()
        assert not os.path.exists(tmp_file)
        assert os.path.getmtime(path) == before

    def test_tmpdir_true_uses_default_temp_dir(self, tmpdir, monkeypatch):
        monkeypatch.setattr(tempfile, 'tempdir', str(tmpdir))
        f = FileBased(str(tmpdir.join('a.h5')), mode='a', tmpdir=True)
        assert os.path.dirname(f.tmp_file_name) == str(tmpdir)
        f.close()

    def test_tmpdir_keep_tmp(self, tmpdir):
        path = str(tmpdir.join('keep.h5'))
        f = FileBased(path, mode='w', tmpdir=str(tmpdir.mkdir('tmp')))
        tmp_file = f.tmp_file_name
        f.close(copy_tmp=False, remove_tmp=False)
        assert os.path.isfile(tmp_file)
        assert not os.path.exists(path)

    def test_close_twice_warns(self):
        f = FileBased()
        f.close()
        with pytest.warns(UserWarning, match='already closed'):
            f.close()

    def test_open_pytables_file(self, h5):
        f = FileBased(h5)
        assert f.file is h5

    def test_invalid_file_name_type(self):
        with pytest.raises(TypeError):
            FileBased(1)

    def test_existing_file_attribute_must_be_pytables_file(self):
        class Broken(FileBased):
            def __init__(self):
                self.file = 'not a file'
                FileBased.__init__(self)

        with pytest.raises(ValueError):
            Broken()

    def test_exit_does_not_swallow_exceptions(self):
        with pytest.raises(KeyError):
            with FileBased():
                raise KeyError('x')

    def test_classid_registration(self):
        class SameId(FileBased):
            pass

        class NewId(FileBased):
            _classid = 'AUDIT_TEST_NEW_ID'

        class NoId(FileBased):
            _classid = None

        assert class_id_dict['FILEBASED'] is FileBased
        assert class_id_dict['AUDIT_TEST_NEW_ID'] is NewId
        assert None not in class_id_dict

    def test_preset_attributes_are_kept(self, h5):
        # subclasses with multiple FileBased parents call __init__ repeatedly
        class Preset(FileBased):
            def __init__(self):
                self.file = h5
                self.tmp_file_name = 'preset'
                FileBased.__init__(self)
                meta = self.meta
                FileBased.__init__(self, h5)
                assert self.meta is meta

        p = Preset()
        assert p.tmp_file_name == 'preset'
        assert p.file is h5


class TestMetaAccessAudit:
    def test_keys_and_values_are_user_attributes(self):
        # keys() used to return PyTables internals such as CLASS, VERSION
        # and _v__nodefile
        with FileBased() as f:
            f.meta.foo = 'bar'
            f.meta['n'] = 2
            assert sorted(f.meta.keys()) == ['_classid', 'foo', 'n']
            assert dict(zip(f.meta.keys(), f.meta.values())) == {
                '_classid': 'FILEBASED', 'foo': 'bar', 'n': 2}

    def test_contains(self):
        with FileBased() as f:
            f.meta.foo = 1
            assert 'foo' in f.meta
            assert 'bar' not in f.meta

    @pytest.mark.parametrize('layout', ['no_group', 'no_node'])
    def test_read_only_without_meta(self, tmpdir, layout):
        path = str(tmpdir.join('plain.h5'))
        with t.open_file(path, 'w') as h:
            if layout == 'no_node':
                h.create_group('/', 'meta_information')
        with FileBased(path, mode='r') as f:
            assert list(f.meta.keys()) == []
            assert list(f.meta.values()) == []
            assert 'foo' not in f.meta
            with pytest.raises(KeyError, match='No such key: foo'):
                _ = f.meta['foo']
            with pytest.raises(AttributeError, match='No such attribute: foo'):
                _ = f.meta.foo
            with pytest.raises(t.FileModeError):
                f.meta.foo = 1
            with pytest.raises(t.FileModeError):
                f.meta['foo'] = 1


class TestFileGroup:
    def test_create_and_reopen(self, tmpdir):
        path = str(tmpdir.join('group.h5'))
        with FileGroup('things', path, mode='w') as f:
            assert f._group._v_pathname == '/things'
        with FileGroup('things', path, mode='r') as f:
            assert f._group._v_pathname == '/things'

    def test_node_is_not_a_group(self, h5):
        h5.create_table('/', 'things', {'a': t.Int32Col()})
        with pytest.raises(TypeError):
            FileGroup('things', h5)


class TestMaskableAudit:
    def test_get_mask_unknown_raises(self):
        # get_mask used to *return* a KeyError instance
        with Maskable() as m:
            with pytest.raises(KeyError):
                m.get_mask('nope')
            with pytest.raises(KeyError):
                m.get_mask(5)

    def test_get_binary_mask_unknown_name_raises_key_error(self):
        # was: AttributeError: 'KeyError' object has no attribute 'ix'
        with Maskable() as m:
            with pytest.raises(KeyError):
                m.get_binary_mask_from_masks(['nope'])

    def test_get_mask_numpy_int(self):
        with Maskable() as m:
            m.add_mask_description('one', '1')
            assert m.get_mask(np.int64(1)).name == 'one'

    def test_get_mask_name_with_quote(self):
        # names used to be pasted into a query string (SyntaxError)
        with Maskable() as m:
            m.add_mask_description("it's", 'quoted')
            assert m.get_mask("it's").description == 'quoted'

    def test_add_mask_description_reuses_identical_mask(self):
        with Maskable() as m:
            a = m.add_mask_description('a', 'first')
            b = m.add_mask_description('b', 'second')
            assert m.add_mask_description('a', 'first').ix == a.ix
            assert m.add_mask_description('a', 'other cutoff').ix == b.ix + 1
            assert len(list(m.masks())) == 4

    def test_add_mask_description_reuses_truncated(self):
        with Maskable() as m:
            long_name, long_description = 'n' * 80, 'd' * 300
            first = m.add_mask_description(long_name, long_description)
            assert m.add_mask_description(long_name, long_description).ix == first.ix

    def test_add_mask_description_limit(self):
        # masks are bits of an Int32 column: bit 31 is the sign bit and
        # higher bits used to overflow, silently masking nothing
        with Maskable() as m:
            for i in range(MAX_MASK_IX):
                m.add_mask_description('m{}'.format(i), '')
            assert max(mask.ix for mask in m.masks()) == MAX_MASK_IX
            with pytest.raises(ValueError, match='available masks'):
                m.add_mask_description('one too many', '')

    def test_masks_iterates_all(self):
        with Maskable() as m:
            m.add_mask_description('one', '1')
            assert [(mask.ix, mask.name) for mask in m.masks()] == [(0, 'default'), (1, 'one')]

    def test_get_binary_mask_from_masks(self):
        with Maskable() as m:
            one = m.add_mask_description('one', '1')
            m.add_mask_description('two', '2')
            assert m.get_binary_mask_from_masks([]) == 0
            assert m.get_binary_mask_from_masks(['one']) == 2
            assert m.get_binary_mask_from_masks([one, 2]) == 6
            assert m.get_binary_mask_from_masks([np.int32(2), CutoffFilter(0, mask=0)]) == 5
            # duplicates must not carry into the next bit
            assert m.get_binary_mask_from_masks(['one', 'one']) == 2
            with pytest.raises(ValueError):
                m.get_binary_mask_from_masks([1.5])

    def test_init_with_masked_table(self, h5):
        table = MaskedTable(h5.get_node('/'), 'mask', Maskable.MaskDescription)
        m = Maskable(table)
        assert m._mask is table

    def test_init_with_invalid_data(self):
        with pytest.raises(TypeError):
            Maskable(1.5)

    def test_init_string_with_file_name_given(self, tmpdir):
        path = str(tmpdir.join('m.h5'))
        with Maskable('ignored', file_name=path) as m:
            assert m.file.filename == path

    def test_inherited_mask_table(self, h5):
        table = h5.create_table('/', 'my_mask', Maskable.MaskDescription)

        class WithMask(Maskable):
            def __init__(self):
                self._mask = table
                Maskable.__init__(self)

        m = WithMask()
        assert m._mask is table
        m.close()

    def test_set_mask_table_invalid(self, h5):
        with Maskable() as m:
            with pytest.raises(ValueError):
                m._set_mask_table(h5.create_table('/', 'bad', {'ix': t.Int16Col()}))
            with pytest.raises(ValueError):
                m._set_mask_table('not a table')

    def test_mask_statistics(self, h5, filtered):
        m = Maskable(h5)
        assert dict(m.mask_statistics(filtered)) == {'valid': 7, 'default': 3}
        assert dict(m.mask_statistics(filtered, include_unmasked=False)) == {'default': 3}
        # without cached statistics
        del filtered.attrs['mask_stats']
        assert dict(m.mask_statistics(filtered)) == {'valid': 7, 'default': 3}
        assert 'mask_stats' in filtered.attrs

    def test_mask_statistics_multiple_masks(self, h5):
        m = Maskable(h5)
        low = m.add_mask_description('low', '')
        high = m.add_mask_description('high', '')

        class Below(MaskFilter):
            def valid(self, row):
                return row['b'] < 8

        table = _masked_table(h5)
        table.queue_filter(CutoffFilter(3, mask=low))
        table.queue_filter(Below(mask=high))
        table.queue_filter(CutoffFilter(1, mask=high))
        stats = table.run_queued_filters()
        # b=0: low+high, b=1,2: low, b=8,9: high, b=3..7: valid
        assert stats == {0: 5, 2: 2, 4: 2, 6: 1}
        assert len(table) == 5
        assert dict(m.mask_statistics(table)) == {'valid': 5, 'low': 3, 'high': 3}

    def test_mask_statistics_group(self, h5):
        m = Maskable(h5)
        group = h5.create_group('/', 'tables')
        for name, cutoff in (('a', 3), ('b', 5)):
            table = _masked_table(h5, name=name)
            h5.move_node(table, group)
            table.filter(CutoffFilter(cutoff))
        assert dict(m.mask_statistics(group)) == {'valid': 12, 'default': 8}

    def test_mask_statistics_invalid(self, h5):
        m = Maskable(h5)
        with pytest.raises(ValueError):
            m.mask_statistics(h5.create_table('/', 'plain', {'a': t.Int32Col()}))

    def test_mask_statistics_after_reset(self, h5, filtered):
        # reset_all_masks used to store empty statistics: 0 valid rows
        m = Maskable(h5)
        filtered.reset_all_masks()
        assert len(filtered) == 10
        assert dict(m.mask_statistics(filtered)) == {'valid': 10}


class TestMaskedTableAudit:
    def test_slices(self, filtered):
        # visible rows: b = 3..9
        assert _bs(filtered[:]) == list(range(3, 10))
        assert _bs(filtered[-3:]) == [7, 8, 9]
        assert _bs(filtered[5:20]) == [8, 9]
        assert _bs(filtered[::3]) == [3, 6, 9]
        assert _bs(filtered[::-1]) == list(range(9, 2, -1))
        assert _bs(filtered[-2:-1]) == [8]
        assert filtered[20:] == []

    def test_single_items(self, filtered):
        assert filtered[0]['b'] == 3
        assert filtered[np.int64(1)]['b'] == 4
        assert filtered[-1]['b'] == 9
        assert filtered[-7]['b'] == 3
        with pytest.raises(IndexError):
            filtered[7]
        with pytest.raises(KeyError):
            filtered[-8]
        with pytest.raises(KeyError):
            filtered['a']

    def test_duplicate_mask_index(self, h5):
        table = _masked_table(h5, n=3)
        table.modify_column(colname='_mask_ix', column=np.array([0, 0, 1]))
        with pytest.raises(RuntimeError):
            table[0]

    def test_original_getitem(self, filtered):
        assert filtered._original_getitem(0)['b'] == 0
        assert filtered._original_len() == 10

    def test_iteration_hides_masked(self, filtered):
        assert _bs(filtered) == list(range(3, 10))
        assert _bs(filtered.iterrows()) == list(range(3, 10))
        assert _bs(filtered.iterrows(excluded_filters=1)) == list(range(10))
        assert _bs(filtered.where('b > 1')) == list(range(3, 10))
        assert _bs(filtered.where('b > 1', excluded_filters=1)) == list(range(2, 10))

    def test_excluded_filters_by_name(self, h5, filtered):
        m = Maskable(h5)
        assert _bs(filtered.iterrows(excluded_filters=['default'], maskable=m)) == list(range(10))
        assert _bs(filtered.iterrows(excluded_filters='all', maskable=m)) == list(range(10))
        with pytest.raises(ValueError):
            filtered.iterrows(excluded_filters=['default'])

    def test_itersorted(self, h5):
        table = _masked_table(h5)
        table.filter(CutoffFilter(3))
        table.cols.b.create_csindex()
        assert _bs(table.itersorted('b')) == list(range(3, 10))
        assert _bs(table.itersorted('b', excluded_masks=1)) == list(range(10))

    def test_masked_rows(self, filtered):
        # 3 masked rows (b = 0, 1, 2) and 7 visible ones
        assert _bs(filtered.masked_rows()) == [0, 1, 2]
        assert filtered.masked_rows()[0]['b'] == 0
        assert filtered.masked_rows()[2]['b'] == 2
        # negative indices count from the last *masked* row (they used the
        # number of visible rows)
        assert filtered.masked_rows()[-1]['b'] == 2
        assert filtered.masked_rows()[-3]['b'] == 0
        with pytest.raises(IndexError):
            filtered.masked_rows()[3]
        with pytest.raises(IndexError):
            filtered.masked_rows()[-4]
        with pytest.raises(KeyError):
            filtered.masked_rows()['a']

    def test_masked_rows_duplicate_index(self, h5):
        table = _masked_table(h5, n=3)
        table.modify_column(colname='_mask', column=np.array([1, 1, 0]))
        table.modify_column(colname='_mask_ix', column=np.array([-1, -1, 0]))
        with pytest.raises(RuntimeError):
            table.masked_rows()[0]

    def test_visible_len_without_cache(self, filtered):
        filtered.attrs['masked_length'] = -1
        assert len(filtered) == 7
        del filtered.attrs['masked_length']
        assert len(filtered) == 7

    def test_reset_all_masks(self, filtered):
        filtered.reset_all_masks()
        assert len(filtered) == 10
        assert _bs(filtered) == list(range(10))
        assert filtered.attrs['mask_stats'] == {0: 10}
        assert list(filtered.col('_mask_ix')) == list(range(10))

    def test_reset_all_masks_empty(self, h5):
        table = _masked_table(h5, n=0)
        table.reset_all_masks()
        assert len(table) == 0
        assert table.attrs['mask_stats'] == {}

    def test_mask_stats(self, filtered):
        del filtered.attrs['mask_stats']
        assert filtered.mask_stats() == {0: 7, 1: 3}
        assert filtered.attrs['mask_stats'] == {0: 7, 1: 3}

    def test_row_masks(self, h5):
        table = _masked_table(h5, n=1)
        table.modify_column(colname='_mask', column=np.array([2 ** 1 + 2 ** 4]))
        row = table._original_getitem(0)
        assert table._get_masks(0) == []
        assert table._row_masks(row) == [2, 16]
        assert table._has_mask(row, 16)
        assert not table._has_mask(row, 4)

    def test_filter_read_only_raises(self, tmpdir):
        # filtering a read-only table used to return statistics as if it
        # had worked, without masking anything
        path = str(tmpdir.join('ro.h5'))
        with create_or_open_pytables_file(path, 'w') as h:
            _masked_table(h)
        with t.open_file(path, 'r') as h:
            table = h.get_node('/x')
            with pytest.raises(t.FileModeError):
                table.filter(CutoffFilter(3))
            assert len(table) == 10
            # reading statistics and refreshing indexes on a read-only file
            # still work (nothing to write)
            assert table.mask_stats() == {0: 10}
            table._update_ix()
            assert len(table) == 10

    def test_reopen_from_file(self, tmpdir):
        path = str(tmpdir.join('reopen.h5'))
        with create_or_open_pytables_file(path, 'w') as h:
            _masked_table(h).filter(CutoffFilter(3))
        with t.open_file(path, 'r') as h:
            table = h.get_node('/x')
            assert isinstance(table, MaskedTable)
            assert len(table) == 7
            assert table[0]['b'] == 3

    def test_description_types(self, h5):
        class Description(t.IsDescription):
            b = t.Int32Col(pos=0)

        table = MaskedTable(h5.get_node('/'), 'from_class', Description)
        assert set(table.colnames) == {'b', '_mask', '_mask_ix'}
        with pytest.raises(ValueError):
            MaskedTable(h5.get_node('/'), 'bad', np.dtype([('b', 'i4')]))

    def test_reserved_fields(self, h5):
        description = {'b': t.Int32Col(), '_mask': t.Int32Col(), '_mask_ix': t.Int64Col()}
        with pytest.raises(ValueError, match='_mask field is reserved'):
            MaskedTable(h5.get_node('/'), 'r1', dict(description))
        with pytest.raises(ValueError, match='_mask_ix field is reserved'):
            MaskedTable(h5.get_node('/'), 'r2', {'b': t.Int32Col(), '_mask_ix': t.Int64Col()})
        table = MaskedTable(h5.get_node('/'), 'r3', dict(description), ignore_reserved_fields=True)
        assert set(table.colnames) == set(description)

    def test_mask_index(self, h5):
        table = _masked_table(h5, create_mask_index=True)
        assert table.cols._mask_ix.is_indexed
        table.enable_mask_index()  # already indexed: no-op
        table.disable_mask_index()
        assert not table.cols._mask_ix.is_indexed
        table.disable_mask_index()  # not indexed: no-op
        table.enable_mask_index()
        assert table.cols._mask_ix.is_indexed
        table.filter(CutoffFilter(3))
        assert table[0]['b'] == 3

    def test_flush_update_index_without_autoindex(self, h5):
        table = _masked_table(h5, create_mask_index=True)
        table.autoindex = False
        table.modify_column(colname='_mask', column=np.array([1] * 3 + [0] * 7))
        table.flush(update_index=True)
        assert len(table) == 7
        assert table[0]['b'] == 3


class TestMaskFilterAudit:
    def test_mask_argument_types(self):
        mask = Mask(ix=3, name='three', description='third')
        f = CutoffFilter(0, mask=mask)
        assert (f.mask_ix, f.mask_name, f.mask_description) == (3, 'three', 'third')

        f = CutoffFilter(0, mask='named')
        assert (f.mask_ix, f.mask_name, f.mask_description) == (0, 'named', 'named')

        f = CutoffFilter(0, mask=np.int16(2))
        assert f.mask_ix == 2 and type(f.mask_ix) is int

        f = CutoffFilter(0)
        assert (f.mask_ix, f.mask_name) == (0, 'default')

    @pytest.mark.parametrize('mask', [1.5, True, -1, MAX_MASK_IX + 1])
    def test_invalid_mask_ix(self, mask):
        with pytest.raises(ValueError):
            CutoffFilter(0, mask=mask)

    def test_abstract_valid(self):
        class Passthrough(MaskFilter):
            def valid(self, row):
                return super(Passthrough, self).valid(row)

        assert Passthrough().valid(None) is None
        with pytest.raises(TypeError):
            MaskFilter()

    def test_mask_defaults(self):
        mask = Mask()
        assert (mask.ix, mask.name, mask.description) == (0, None, '')

    def test_mask_from_bytes(self):
        mask = Mask(name=b'n', description=b'd', ix=1)
        assert (mask.name, mask.description, repr(mask)) == ('n', 'd', '1. n: d')
        assert pickle.loads(pickle.dumps(mask)).name == 'n'


def test_tmp_file_name_extension(tmpdir):
    # the extension used to be appended without a dot (tmp_fancXXXXh5)
    from fanc.tools.files import tmp_file_name
    assert tmp_file_name(str(tmpdir)).endswith('.h5')
    with FileBased(str(tmpdir.join('x.h5')), mode='w', tmpdir=str(tmpdir.mkdir('tmp'))) as f:
        assert os.path.basename(f.tmp_file_name).startswith('tmp_fanc')
        assert f.tmp_file_name.endswith('.h5')
