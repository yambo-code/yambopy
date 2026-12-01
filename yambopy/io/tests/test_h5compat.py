# Test of the reading of the Lumen HDF5-only databases (hdb.*) and of the ndb/hdb name resolution
import os, tempfile, unittest
import numpy as np

try:
    import h5py
except ImportError:
    h5py = None

from yambopy.io import h5compat

@unittest.skipIf(h5py is None,'h5py not available')
class TestH5Compat(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.path = os.path.join(self.tmp.name,'hdb.test')
        names = np.array([b'BS_K_dim'.ljust(100,b'\0'),b'x'.ljust(100,b'\0')],dtype='S100')
        with h5py.File(self.path,'w') as f:
            d = f.create_dataset('DATA',data=np.arange(6,dtype='f4').reshape(2,3))
            d.attrs['dim_names'] = np.array([b'n3',b'n2'],dtype='S100')   # Fortran order
            f.create_dataset('FILL',data=np.array([1.,9.969209968386869e+36],dtype='f4'))

    def tearDown(self):
        self.tmp.cleanup()

    def test_read(self):
        db = h5compat.Dataset(self.path)
        self.assertIsInstance(db,h5compat.H5Dataset)
        self.assertEqual(db.variables['DATA'].shape,(2,3))
        self.assertEqual(db.variables['DATA'].dimensions,('n2','n3'))
        self.assertEqual(db.dimensions['n3'].size,3)
        self.assertTrue(np.allclose(db['DATA'][...].data,np.arange(6).reshape(2,3)))
        db.close()

    def test_fill_is_masked(self):
        with h5compat.Dataset(self.path) as db:
            x = db.variables['FILL'][...]
            self.assertTrue(np.ma.getmaskarray(x)[1])
            self.assertFalse(np.ma.getmaskarray(x)[0])

    def test_static_name_resolution(self):
        hs = os.path.join(self.tmp.name,'hs.db1')
        open(hs,'w').close()
        self.assertEqual(h5compat.resolve_db(os.path.join(self.tmp.name,'ns.db1')),hs)   # ns.db1 missing -> hs.db1

    def test_name_resolution(self):
        ndb = os.path.join(self.tmp.name,'ndb.test')
        self.assertTrue(h5compat.db_isfile(ndb))      # ndb.test missing -> hdb.test used
        self.assertEqual(h5compat.resolve_db(ndb),self.path)
        self.assertEqual(len(h5compat.db_glob(os.path.join(self.tmp.name,'ndb.te*'))),1)
        open(ndb,'w').close()
        self.assertEqual(h5compat.resolve_db(ndb),ndb)   # the old format is the default
        h5compat.set_db_format('hdf5')
        try:
            self.assertEqual(h5compat.resolve_db(ndb),self.path)
        finally:
            h5compat.set_db_format('netcdf')

if __name__ == '__main__':
    unittest.main()
