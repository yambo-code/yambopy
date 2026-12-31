#
# License-Identifier: GPL
#
# Copyright (C) 2024 The Yambo Team
#
# This file is part of the yambopy project
#
"""
Reading of the Lumen databases written with the HDF5-only I/O library
(code compiled with ``--with-hdf5-only``, databases named ``<name>.calc.h5``, static ones ``<name>.core.h5``).

Those databases are plain HDF5 files (no NetCDF-4 dimension scales). This module
provides a ``Dataset`` function that is a drop-in replacement of ``netCDF4.Dataset``
for reading:

  * a NetCDF file (``ndb.*``, ``ns.*``) is opened with ``netCDF4.Dataset``;
  * a plain HDF5 file (``*.calc.h5``, ``*.core.h5``) is opened with ``h5py`` and wrapped in a
    class with the same interface used by yambopy
    (``.variables[name][...]``, ``.dimensions[name].size``, ``.close()`` ...).

The variables have the same names, types and (numpy, i.e. reversed Fortran) shapes
of the NetCDF ones, so the readers of yambopy work unchanged.

If a database ``ndb.<name>`` is not found the file ``<name>.calc.h5`` is tried
(and vice versa): see :func:`resolve_db`.
"""
import os
from glob import glob
import numpy as np

try:
    import netCDF4
    _has_netcdf = True
except ImportError:
    netCDF4 = None
    _has_netcdf = False

try:
    import h5py
    _has_h5py = True
except ImportError:
    h5py = None
    _has_h5py = False

# Database file names:
#   NetCDF ndb.<name> (databases), ns.<name> (static, i.e. SAVE)
#   HDF5   <name>.calc.h5 (databases), <name>.core.h5 (static)
NC_PREFIX        = 'ndb.'
NC_STATIC_PREFIX = 'ns.'
H5_SUFFIX        = '.calc.h5'
H5_STATIC_SUFFIX = '.core.h5'

# Preferred database format when both are available (or when only the name of one is given).
#  "netcdf" (default): ndb.<name> is used if it exists, <name>.calc.h5 only if ndb.<name> is missing
#  "hdf5"            : <name>.calc.h5 is used if it exists, ndb.<name> only if it is missing
# It can be changed with the environment variable YAMBOPY_DB_FORMAT or with set_db_format().
DB_FORMAT = os.environ.get('YAMBOPY_DB_FORMAT','netcdf').lower()

def set_db_format(fmt):
    """ Set the preferred format of the databases: "netcdf" (default) or "hdf5" """
    global DB_FORMAT
    fmt = fmt.lower()
    if fmt not in ('netcdf','hdf5'):
        raise ValueError('Database format must be "netcdf" or "hdf5"')
    DB_FORMAT = fmt

def _split_name(base):
    """ (kind,root,is_h5) of the name of a database file, kind is 'db' or 'static'; None if it is not a database """
    for kind,nc,h5 in (('db',NC_PREFIX,H5_SUFFIX),('static',NC_STATIC_PREFIX,H5_STATIC_SUFFIX)):
        if base.startswith(nc): return kind,base[len(nc):],False
        if base.endswith(h5) and len(base)>len(h5): return kind,base[:-len(h5)],True
    return None

def _join_name(kind,root,is_h5):
    """ Inverse of _split_name """
    if kind=='db': return root+H5_SUFFIX if is_h5 else NC_PREFIX+root
    return root+H5_STATIC_SUFFIX if is_h5 else NC_STATIC_PREFIX+root

def resolve_db(filename):
    """
    Return the name of an existing database file, so both the NetCDF (``ndb.<name>``, ``ns.<name>``)
    and the HDF5 (``<name>.calc.h5``, ``<name>.core.h5``) databases of Lumen can be read:

      * the requested file is used if it exists (``ndb.``/``ns.`` are the default names used in yambopy);
      * if it does not exist, the file with the other format is used, when it exists;
      * if ``DB_FORMAT=="hdf5"`` and both exist, the HDF5 one is used when the NetCDF name is requested.
    """
    filename = os.fspath(filename)
    folder, base = os.path.split(filename)
    parts = _split_name(base)
    if parts is None: return filename
    kind,root,is_h5 = parts
    alt = os.path.join(folder, _join_name(kind,root,not is_h5))
    if DB_FORMAT=='hdf5' and not is_h5 and os.path.exists(alt): return alt
    if os.path.exists(filename): return filename
    if os.path.exists(alt): return alt
    return filename

def db_isfile(filename):
    """ ``os.path.isfile`` that accepts both the NetCDF and the HDF5 name """
    return os.path.isfile(resolve_db(filename))

def db_glob(pattern):
    """ ``glob`` that returns both the NetCDF and the HDF5 databases matching the pattern """
    folder, base = os.path.split(pattern)
    out = glob(pattern)
    parts = _split_name(base)
    if parts is not None:
        kind,root,is_h5 = parts
        out += glob(os.path.join(folder, _join_name(kind,root,not is_h5)))
    return sorted(set(out))

def db_fragment(filename,i):
    """
    Name of the fragment ``i`` of a database: ``ndb.<name>`` -> ``ndb.<name>_fragment_<i>``,
    ``<name>.calc.h5`` -> ``<name>_fragment_<i>.calc.h5``
    """
    folder, base = os.path.split(os.fspath(filename))
    parts = _split_name(base)
    if parts is None: return "%s_fragment_%d"%(os.fspath(filename),i)
    kind,root,is_h5 = parts
    return os.path.join(folder, _join_name(kind,"%s_fragment_%d"%(root,i),is_h5))

def copy_db(src,dst,data=None,rename=None):
    """
    Copy the database ``src`` into ``dst``, in the same format (NetCDF or Lumen HDF5).

      * ``data``   : {variable name: array}, new content of some variables (the shape may change);
      * ``rename`` : {variable name: new name}.

    The keys of both dictionaries are the names found in ``src``.
    """
    src,dst = resolve_db(src),os.fspath(dst)
    data    = {} if data is None else data
    rename  = {} if rename is None else rename
    if is_lumen_hdf5(src): _copy_h5(src,dst,data,rename)
    else:                  _copy_netcdf(src,dst,data,rename)

def _dim_name(size):
    """ Name used by Lumen for a dimension of the given size """
    return 'D_%010d'%size

def _copy_h5(src,dst,data,rename):
    with h5py.File(src,'r') as fin, h5py.File(dst,'w') as fout:
        for key,value in fin.attrs.items(): fout.attrs[key] = value
        for name,var in fin.items():
            new_name = rename.get(name,name)
            if name not in data:
                fin.copy(var,fout,name=new_name)
                continue
            array = np.asarray(data[name]).astype(var.dtype)
            out = fout.create_dataset(new_name,data=array)
            for key,value in var.attrs.items():
                # the names of the dimensions are stored in Fortran order
                if key=='dim_names': value = np.array([_dim_name(n) for n in array.shape[::-1]],dtype=value.dtype)
                out.attrs[key] = value

def _copy_netcdf(src,dst,data,rename):
    if not _has_netcdf: raise ImportError("netCDF4 is needed to copy %s"%src)
    with netCDF4.Dataset(src,'r') as fin, netCDF4.Dataset(dst,'w',format=fin.data_model) as fout:
        fin.set_auto_maskandscale(False)
        fin.set_auto_chartostring(False)
        fout.setncatts({key:fin.getncattr(key) for key in fin.ncattrs()})
        for name,var in fin.variables.items():
            if name in data:
                array = np.asarray(data[name])
                dims  = [(_dim_name(n),n) for n in array.shape]
            else:
                array = var[...]
                dims  = [(d,None if fin.dimensions[d].isunlimited() else fin.dimensions[d].size) for d in var.dimensions]
            for dname,size in dims:
                if dname not in fout.dimensions: fout.createDimension(dname,size)
            attrs = {key:var.getncattr(key) for key in var.ncattrs()}
            out = fout.createVariable(rename.get(name,name),var.dtype,tuple(d for d,_ in dims),
                                      fill_value=attrs.pop('_FillValue',None))
            out.set_auto_maskandscale(False)
            out.set_auto_chartostring(False)
            out.setncatts(attrs)
            out[...] = array

def is_lumen_hdf5(filename):
    """ True if the file is a plain HDF5 file (written by Lumen compiled with --with-hdf5-only) """
    if not _has_h5py: return False
    try:
        if not os.path.isfile(filename) or not h5py.is_hdf5(filename): return False
        with h5py.File(filename,'r') as f:
            return '_NCProperties' not in f.attrs
    except OSError:
        return False

# default NetCDF fill values (NC_FILL_*) by numpy type
_NC_DEFAULT_FILL = {'f4':9.969209968386869e+36,'f8':9.969209968386869e+36,'i4':-2147483647,'i1':-127,'i2':-32767}

class H5Dimension():
    """ Minimal equivalent of netCDF4.Dimension """
    def __init__(self,name,size,unlimited=False):
        self.name = name
        self.size = int(size)
        self._unlimited = unlimited
    def __len__(self): return self.size
    def isunlimited(self): return self._unlimited
    def __repr__(self): return "<H5Dimension '%s': size = %d>"%(self.name,self.size)

class H5Variable():
    """ Minimal equivalent of netCDF4.Variable (read only) """
    def __init__(self,dset):
        self._dset = dset
        self.name  = dset.name.strip('/')
        self.dtype = dset.dtype
        self.shape = dset.shape
        self.ndim  = len(dset.shape)
        self.size  = int(np.prod(dset.shape)) if dset.shape else 1
        names = dset.attrs.get('dim_names',None)
        if names is None:
            self.dimensions = tuple('dim_%d_%d'%(self.ndim-i,s) for i,s in enumerate(self.shape))
        else:
            # the names are stored in Fortran order, netCDF4 uses the C (numpy) order
            names = [n.decode().strip() if isinstance(n,bytes) else str(n).strip() for n in np.atleast_1d(names)]
            self.dimensions = tuple(names[::-1])
    def __getitem__(self,key):
        data = self._dset[key]
        # netCDF4 returns masked arrays (e.g. the use of ".data") where the default fill values,
        # i.e. the elements never written, are masked: keep the same behaviour
        data = np.asarray(data)
        fill = _NC_DEFAULT_FILL.get(data.dtype.str.lstrip('<>=|'))
        if fill is None: return np.ma.masked_array(data)
        return np.ma.masked_array(data,mask=(data==np.array(fill,dtype=data.dtype)))
    def __len__(self): return self.shape[0]
    def getValue(self): return self[...]
    def ncattrs(self): return [k for k in self._dset.attrs.keys() if k!='dim_names']
    def getncattr(self,name): return self._dset.attrs[name]
    def __repr__(self): return "<H5Variable '%s': dtype %s, shape %s>"%(self.name,self.dtype,self.shape)

# ---------------------------------------------------------------------------------------------
# The NetCDF databases store several parameters packed in a single array (PARS, X_PARS_1, ...);
# Lumen compiled with --with-hdf5-only writes them as separate variables. To keep the readers
# unchanged the packed array is rebuilt here, on the fly, from the separate variables.
# database name (start of the file name) -> {packed variable: [separate variables, in order]}
# ---------------------------------------------------------------------------------------------
_X_PACKED = {'X_PARS_1':['X_matrix_size','X_band_range','X_e_h_energy_range'],
             'X_PARS_3':['X_poles','RL_vectors_in_the_sum','r_Vnl_included','Field_direction',
                         'BZ_energy_Double_Grid','BZ_energy_DbGd_points','BZ_Q_point_size_factor']}
_PACKED = {
 'elph_gkkp'      : {'PARS':['ELPH_Phonon_modes','ELPH_Q_points','ELPH_K_points','ELPH_El_PH_bands',
                             'ELPH_Using_the_Q_grid','ELPH_Bare_interaction','ELPH_Debye_Waller']},
 'dipoles'        : {'PARS':['DIP_band_range','DIP_band_range_limits','DIP_e_h_energy_range','RL_vectors_in_the_sum',
                             'r_Vnl_included','Bands_ordered','Direct_v_evaluation']},
 # response functions (old HDF5 databases: the current ones use the same names of the NetCDF ones,
 # X_NG, X_BANDS, ..., so nothing is rebuilt)
 'em1s'           : _X_PACKED,
 'em1d'           : _X_PACKED,
 'pp'             : _X_PACKED,
 'Xx'             : _X_PACKED,
 'Xo'             : _X_PACKED,
 'Xmpa'           : _X_PACKED,
 'Double_Grid'    : {'PARS':['FineGd_Bands','FineGd_Number_of_pts_Energy_grid','Xk_FGbare_N',
                             'FineGd_Number_of_pts_fine_coarse_IBZ_map','FineGd_Number_of_pts_fine_coarse_BZ_map']},
 'QP'             : {'PARS':['qp_nb','qp_nk','QP_tot_states','GWo_SC_iterations','GW_SC_iterations','qp_desc_n']},
 'gops'           : {'PARS':['nsym','ng_closed','n_g_shells']},
 'kb_pp'          : {'PARS':['n_atoms_species_max','n_atomic_species','pp_n_l_times_proj_max','pp_n_l_max']},
}

class H5PackedVariable():
    """ Read only variable made by joining (rebuilt PARS-like array) separate variables of the file """
    def __init__(self,name,variables):
        self.name = name
        self._data = np.concatenate([np.ravel(np.asarray(v._dset[...])).astype('f4') for v in variables])
        self.dtype = self._data.dtype
        self.shape = self._data.shape
        self.ndim  = 1
        self.size  = self._data.size
        self.dimensions = ('D_%010d'%self.size,)
    def __getitem__(self,key): return np.ma.masked_array(self._data[key])
    def __len__(self): return self.shape[0]
    def getValue(self): return self[...]
    def ncattrs(self): return []
    def __repr__(self): return "<H5PackedVariable '%s': shape %s>"%(self.name,self.shape)

class H5Dataset():
    """ Minimal equivalent of netCDF4.Dataset (read only) for the Lumen HDF5-only databases """
    data_model = 'HDF5-LUMEN'
    def __init__(self,filename,mode='r',*args,**kwargs):
        if mode not in ('r',):
            raise ValueError("The Lumen HDF5 databases can be opened in read mode only")
        self.filepath_ = os.fspath(filename)
        self._f = h5py.File(self.filepath_,'r')
        self.variables  = {}
        self.dimensions = {}
        self.groups     = {}
        self.parent     = None
        for name in self._f.keys():
            obj = self._f[name]
            if not isinstance(obj,h5py.Dataset): continue
            var = H5Variable(obj)
            self.variables[name] = var
            names = obj.attrs.get('dim_names',None)
            if names is None: continue
            names = [n.decode().strip() if isinstance(n,bytes) else str(n).strip() for n in np.atleast_1d(names)]
            for dname,size,maxs in zip(names[::-1],obj.shape,(obj.maxshape if obj.maxshape else obj.shape)):
                unlim = maxs is None
                if dname in self.dimensions:
                    old = self.dimensions[dname]
                    old.size = max(old.size,int(size))
                    old._unlimited = old._unlimited or unlim
                else:
                    self.dimensions[dname] = H5Dimension(dname,size,unlim)
        self._rebuild_packed()
    def _rebuild_packed(self):
        base = os.path.basename(self.filepath_).split('.')[0]
        for root,packed in _PACKED.items():
            if not base.startswith(root): continue
            for pname,names in packed.items():
                if pname in self.variables: continue
                found = [self.variables[n] for n in names if n in self.variables]
                if found: self.variables[pname] = H5PackedVariable(pname,found)
            break
    def filepath(self): return self.filepath_
    def isopen(self): return bool(self._f)
    def close(self):
        if self._f: self._f.close()
    def ncattrs(self): return []
    def __enter__(self): return self
    def __exit__(self,*args): self.close()
    def __contains__(self,name): return name in self.variables
    def __getitem__(self,name): return self.variables[name]
    def __repr__(self): return "<H5Dataset '%s': %d variables>"%(self.filepath_,len(self.variables))

def Dataset(filename,mode='r',*args,**kwargs):
    """
    Drop-in replacement of ``netCDF4.Dataset``:
    opens NetCDF files with netCDF4 and the plain HDF5 databases (``*.calc.h5``, ``*.core.h5``) of Lumen with h5py.
    """
    filename = os.fspath(filename)
    if mode=='r':
        filename = resolve_db(filename)
        if is_lumen_hdf5(filename): return H5Dataset(filename,mode,*args,**kwargs)
    if not _has_netcdf:
        raise ImportError("netCDF4 is needed to read %s"%filename)
    return netCDF4.Dataset(filename,mode,*args,**kwargs)
