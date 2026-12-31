#
# License-Identifier: GPL
#
# Copyright (C) 2024 The Yambo Team
#
# Authors: HPC, FP
#
# This file is part of the yambopy project
#
import os
import shutil
import numpy as np
import matplotlib.pyplot as plt
from yambopy.io.h5compat import Dataset, db_isfile, resolve_db, db_fragment, copy_db
from yambopy.lattice import rec_lat, car_red
from yambopy.tools.string import marquee

def X_from_disk(data):
    """
    First frequency of the variable ``X_Q_<iq>`` as a complex matrix X[G1,G2]
    """
    data = np.asarray(data)
    if data.ndim==4 and data.shape[-1]==2: # (freq,G2,G1,re/im)
        return (data[0,:,:,0]+1j*data[0,:,:,1]).T
    return data[0,0]+1j*data[0,1]          # layout (freq,re/im,G,G)

def X_to_disk(data,X):
    """
    Inverse of X_from_disk: copy of ``data`` with the first frequency replaced by the matrix X[G1,G2]
    """
    data = np.array(data)
    if data.ndim==4 and data.shape[-1]==2:
        data[0,:,:,0] = X.T.real
        data[0,:,:,1] = X.T.imag
    else:
        data[0,0] = X.real
        data[0,1] = X.imag
    return data

class YamboStaticScreeningDB(object):
    """
    Class to handle static screening databases from Yambo
    
    This reads the databases ``ndb.em1s*`` or equivalently the static part of the ``ndb.pp*``.
    There :math:`√v(q,g1) \chi_{g1,g2} (q,\omega=0) √v(q,g2)` is stored.
    
    With the q-centered cutoff of Lumen (variables ``X_NCQ``, ``X_IGQ``) only the G-vectors of the sphere of each q
    are stored. ``X`` is expanded here in the full block of ``size`` G-vectors (zero outside the sphere) and the
    G-vectors of each sphere (0-based indices) are listed in ``qsphere``, which is None otherwise.

    If a Coulomb truncation is used for :math:`v(q,g)`, then the database ``ndb.cutoff`` is also read.

    We obtain the microscopic inverse dielectric function and the macroscopic dielectric function as:

    .. math::

        \epsilon^{-1}_{g1,g2}(q) = 1+v(q,g1)\chi_{g1,g2}
        \epsilon_{0,0}(q)={\epsilon^{-1}(q)}^{-1}_{0,0}
        
    """
    def __init__(self,save='.',em1s='.',filename='ndb.em1s',db1='ns.db1',do_not_read_cutoff=False):
        self.save = save
        self.em1s = em1s
        self.filename = filename
        self.no_cutoff = do_not_read_cutoff

        #read lattice parameters
        if db_isfile('%s/%s'%(self.save,db1)):
            try:
                database = Dataset("%s/%s"%(self.save,db1), 'r')
                self.alat = database.variables['LATTICE_PARAMETER'][:]
                self.lat  = database.variables['LATTICE_VECTORS'][:].T
                gvectors_full = database.variables['G-VECTORS'][:].T
                self.gvectors_full = np.array([ g/self.alat for g in gvectors_full ])
                self.volume = np.linalg.det(self.lat)
                self.rlat = rec_lat(self.lat)
            except:
                raise IOError("Error opening %s."%db1)
        else:
            raise FileNotFoundError("File %s not found."%db1)

        #read em1s database
        if not db_isfile("%s/%s"%(self.em1s,self.filename)): 
            if db_isfile("%s/%s"%(self.em1s,'ndb.pp')): self.filename = 'ndb.pp' # check for ppa instead of static screening
            else: raise FileNotFoundError("File %s not found."%self.filename)

        try:
            database = Dataset("%s/%s"%(self.em1s,self.filename), 'r')
        except:
            raise IOError("Error opening %s/%s in YamboStaticScreeningDB"%(self.save,self.filename))
        
        #read some parameters
        if 'X_NG' in database.variables: # one variable per quantity
            size           = database.variables['X_NG'][:][0]
            ng_shell       = database.variables['X_NG_SHELL'][:][0]
            band_0,band_1  = database.variables['X_BANDS'][:][:2]
        else:                            # old databases: parameters packed in X_PARS_1
            size,band_0,band_1 = database.variables['X_PARS_1'][:][:3]
            ng_shell           = size
        self.size = int(size)
        self.ng_shell = int(ng_shell)    # cutoff given in input
        self.nbands = int(band_1-band_0+1)
        self.first_band, self.last_band = int(band_0), int(band_1)

        #read gvectors used for em1s
        gvectors          = np.array(database.variables['X_RL_vecs'][:].T)
        self.gvectors     = np.array([g/self.alat for g in gvectors])
        self.red_gvectors = car_red(self.gvectors,self.rlat)
        self.ngvectors    = len(self.gvectors)
        
        #read q-points
        self.iku_qpoints = database.variables['HEAD_QPT'][:].T
        self.car_qpoints = np.array([ q/self.alat for q in self.iku_qpoints ]) #atomic units
        self.red_qpoints = car_red(self.car_qpoints,self.rlat) 
        self.nqpoints = len(self.car_qpoints)

        # q-centered cutoff: G-vectors of the sphere of each q
        self.qsphere = None
        if 'X_NCQ' in database.variables:
            ncq = np.array(database.variables['X_NCQ'][:]).astype(int)
            igq = np.array(database.variables['X_IGQ'][:]).astype(int) # (nq,max(ncq)), Fortran indices
            self.qsphere = [ igq[iq,:ncq[iq]]-1 for iq in range(self.nqpoints) ]

        try:
            database.variables['CUTOFF'][:]
            self.cutoff = str(database.variables['CUTOFF'][:][0],'UTF-8').strip()
        except: IndexError
        
        #read fragments
        read_fragments=True
        for iQ in range(self.nqpoints):
            if not db_isfile(self._fragment_name(iQ)): read_fragments=False
        if read_fragments: self.readDBs() # get sqrt(v)*X*sqrt(v)

        #get square root of Coulomb potential v(q,G) 
        self.get_Coulomb()

    def _fragment_name(self,iq):
        """ Database with the screening of the q-point iq (0-based) """
        return db_fragment("%s/%s"%(self.em1s,self.filename),iq+1)

    def readDBs(self):
        """
        Read the yambo databases
        """

        #create database to hold all the X data
        self.X = np.zeros([self.nqpoints,self.size,self.size],dtype=np.complex64)
        for nq in range(self.nqpoints):

            #open database for each k-point
            database = Dataset(self._fragment_name(nq))

            # static screening means we have only one frequency (the first one of em1d and pp)
            Xq = X_from_disk(database.variables['X_Q_%d'%(nq+1)][:])

            if self.qsphere is None:
                self.X[nq] = Xq
            else: # stored by components
                ig = self.qsphere[nq]
                self.X[nq][np.ix_(ig,ig)] = Xq

            #close database
            database.close()

    def saveDBS(self,path):
        """
        Save the database, in the same format (NetCDF or HDF5) of the one read.
        With the q-centered cutoff only the G-vectors of each q-sphere are saved.
        """
        if os.path.isdir(path): shutil.rmtree(path)
        os.mkdir(path)

        #copy the header
        filename = resolve_db("%s/%s"%(self.em1s,self.filename))
        shutil.copyfile(filename,os.path.join(path,os.path.basename(filename)))

        #copy the fragments, replacing the screening
        for nq in range(self.nqpoints):
            fname = resolve_db(self._fragment_name(nq))
            var = 'X_Q_%d'%(nq+1)
            with Dataset(fname) as database:
                data = np.array(database.variables[var][:])
            Xq = self.X[nq]
            if self.qsphere is not None: Xq = Xq[np.ix_(self.qsphere[nq],self.qsphere[nq])]
            copy_db(fname,os.path.join(path,os.path.basename(fname)),data={var:X_to_disk(data,Xq)})

    def writeeps(self,filename='em1s.dat',ng1=0,ng2=0,volume=False):
        """
        Write epsilon_{g1=0,g2=0} (q) as a function of |q| on a text file
        volume -> multiply by the volume
        """
        x,y = self._getepsq(volume=volume)
        np.savetxt(filename,np.array([x,y]).T)
    
    def get_g_index(self,g):
        """
        get the index of the gvectors.
        If the gvector is not present return None
        """
        for ng,gvec in enumerate(self.gvectors):
            if np.isclose(g,gvec).all():
                return ng
        return None

    def get_Coulomb(self):
        """
        By MZ

        If cutoff is present, look for ndb.cutoff and parse it.
        Otherwise, construct bare 3D potential.

        Returns sqrt_V[Nq,Ng]
        """  
  
        if self.cutoff!='none' and not self.no_cutoff:

            if db_isfile('%s/ndb.cutoff'%self.em1s):
                try:
                    database = Dataset("%s/ndb.cutoff"%self.em1s, 'r')
                    q_p_G_RE = np.array(database.variables["CUT_BARE_QPG"][:,:,0].T)
                    q_p_G_IM = np.array(database.variables["CUT_BARE_QPG"][:,:,1].T)
                    q_p_G = q_p_G_RE + 1j*q_p_G_IM
                    self.sqrt_V = np.sqrt(4.0*np.pi)/q_p_G
                    database.close()
                except:
                    raise IOError("Error opening ndb.cutoff.")
            else:
                print("[WARNING] Cutoff %s was used but ndb.cutoff not found in %s. Make sure this is fine for what you want!"%(self.cutoff,self.em1s))

        else:

            sqrt_V = np.zeros([self.nqpoints,self.ngvectors])
            nrm = np.linalg.norm
            for iq in range(self.nqpoints):
                for ig in range(self.ngvectors):
                        Q = 2.*np.pi*self.car_qpoints[iq]
                        G = 2.*np.pi*self.gvectors[ig]
                        QPG = nrm(Q+G)
                        if QPG==0.: QPG=1.e-5
                        sqrt_V[iq,ig] = np.sqrt(4.0*np.pi)/QPG        
            self.sqrt_V = sqrt_V

    def _getepsq(self,volume=False,use_trueX=False,indices=None): 
        """
        Get epsilon_{0,0} = [1/(1+vX)]_{0,0} as a function of |q|
        vX is a matrix with size equal to the number of local fields components
 
        In the database we find √vX√v(\omega=0) where:
        v -> coulomb interaction (truncated or not)
        X -> electronic response function

        Arguments:
            ng1, ng2  -> Choose local field components
            volume    -> Normalize with the volume of the cell
            use_trueX -> Use desymmetrised vX [testing]
            indices   -> Use a subset of the total q-points (e.g. along a certain direction)
        """
        if not use_trueX: 
            X = self.X
        if use_trueX:  
            _,_ = self.getem1s()
            X = self.trueX

        if indices is None: indices = [ iq for iq in range(self.nqpoints) ] # Use all q-points

        x = [np.linalg.norm(q) for q in self.car_qpoints[indices]]
        y = [np.linalg.inv(np.eye(self.ngvectors)+xq)[0,0] for xq in X ]
        y = np.array(y)[indices]

        #order according to the distance
        x, y = list(zip(*sorted(zip(x, y))))
        x = np.array(x)
        y = np.array(y)

        #scale by volume?
        if volume: y *= self.volume 

        return x,y
    
    def _getvq(self,ng1=0):
        """
        Get Coulomb potential v_ng1 as a function of |q|

        v -> coulomb interaction (truncated or not)

        The quantity obtained is : v(q,g1)

        Arguments:
            ng1 -> Choose local field component
        """
        x = [np.linalg.norm(q) for q in self.car_qpoints]
        y = [vq[ng1]**2. for vq in self.sqrt_V]

        #order according to the distance
        x, y = list(zip(*sorted(zip(x, y))))
        y = np.array(y)

        return x,y

    def _getvxq(self,ng1=0,ng2=0,volume=False): 
        """
        Get vX_{ng1,ng2} as a function of |q|
        vX is a matrix with size equal to the number of local fields components
 
        In the database we find √vX√v(\omega=0) where:
        v -> coulomb interaction (truncated or not)
        X -> electronic response function

        The quantity obtained is: √v(q,g1) X_{g1,g2}(q) √v(q,g2)

        Arguments:
            ng1, ng2 -> Choose local field components
            volume   -> Normalize with the volume of the cell
        """
        x = [np.linalg.norm(q) for q in self.car_qpoints]
        y = [xq[ng2,ng1] for xq in self.X ]
      
        #order according to the distance
        x, y = list(zip(*sorted(zip(x, y))))
        y = np.array(y)

        #scale by volume?
        if volume: y *= self.volume 

        return x,y
 
    def _getem1s(self,ng1=0,ng2=0,volume=False,indices=None):
        """
        Get eps^-1_{ng1,ng2} a function of |q|

        In the database we find √vX√v(\omega=0) where:
        v -> coulomb interaction (truncated or not)
        X -> electronic response function

        We need to explicitly use √v in order to obtain:

              eps^-1+{g1,g2} = 1+v(q,g1) X_{g1,g2}(q)
                             = 1 + √v_g1 √v_g1 X_g1g2 √v_g2/√v_g2

        This works for 
            - 3D bare √v
            - 2D cutoff √v positive definite (i.e., like slab z)

        Arguments:
            ng1, ng2 -> Choose local field components
            volume   -> Normalize with the volume of the cell
            indices   -> Use a subset of the total q-points (e.g. along a certain direction)
            symm     -> True:  √v(q,g1) X_{g1,g2}(q) √v(q,g2)
                        False: v(q,g1) X_{g1,g2}(q) TO BE IMPLEMENTED
        """
        # First of all store trueX (the desymmetrized form) as attribute
        trueX = np.zeros([self.nqpoints,self.size,self.size],dtype=np.complex64)

        for ig1 in range(self.ngvectors):
            for ig2 in range(self.ngvectors):
                trueX[:,ig1,ig2] = self.sqrt_V[:,ig1]*self.X[:,ig1,ig2]/self.sqrt_V[:,ig2]

        self.trueX = trueX 

        # Now compute quantities for plotting like in _getepsq (but without inversion and for the input g-indices)
        if indices is None: indices = [ iq for iq in range(self.nqpoints) ] # Use all q-points

        x = [np.linalg.norm(q) for q in self.car_qpoints[indices]]
        y = [xq[ng1,ng2] for xq in self.trueX ]
        y = np.array(y)[indices]

        #order according to the distance
        x, y = list(zip(*sorted(zip(x, y))))
        x = np.array(x)
        y = np.array(y)

        #scale by volume?
        if volume: y *= self.volume

        return x,y
   
    def plot_epsm1(self,ax,ng1=0,ng2=0,volume=False,symm=False,**kwargs):
        """
        Plot epsilon^-1_{ng1,ng2} as a function of |q|
        
        Arguments
        ax   -> Instance of the matplotlib axes or some other object with the plot method
        symm -> True:  plot symmetrized version 1 + √vX√v
        symm -> False: plot true em1s as 1+vX [Default]
        """

        #get √vX√v_{ng1,ng2}
        if symm==True:  x,vX = self._getvxq(ng1=ng1,ng2=ng2,volume=volume)
        #get vX_{ng1,ng2}
        if symm==False: x,vX = self._getem1s(ng1=ng1,ng2=ng2,volume=volume)   

        ax.plot(x,(1+vX).real,**kwargs)
        ax.set_xlabel('$|q|$')
        ax.set_ylabel(r'$\epsilon^{-1}_{%d%d}(\omega=0)$'%(ng1,ng2))

     
    def plot_eps(self,ax,ng1=0,ng2=0,volume=False,use_trueX=False,**kwargs):
        """
        Get epsilon_{0,0} = [1/(1+vX)]_{0,0} as a function of |q|
        """
        x,y = self._getepsq(volume=volume)
        ax.plot(x,y.real,**kwargs)
        ax.set_xlabel('$|q|$')
        ax.set_ylabel(r'$\epsilon_{%d%d}(\omega=0)$'%(ng1,ng2))

    def plot_v(self,ax,ng1=0,**kwargs):
        """
        Get v_{ng1} (truncated or not) as a function of |q|
        """
        x,y = self._getvq(ng1=ng1)
        ax.plot(x,y.real,**kwargs)
        ax.set_xlabel('$|q|$')
        ax.set_ylabel('$v_{%d}$'%ng1)

    def __str__(self):

        lines = []; app=lines.append
        app(marquee(self.__class__.__name__))

        app('filename:         %s'%self.filename)
        app('nqpoints (ibz):   %d'%self.nqpoints)
        app('X size (G-space): %d'%self.size) 
        if self.qsphere is not None:
            ncq = [len(ig) for ig in self.qsphere]
            app('q-centered cutoff: %d-%d G-vectors per q (input: %d)'%(min(ncq),max(ncq),self.ng_shell))
        app('cutoff:           %s'%self.cutoff) 
        app('bands:            %d (%d-%d)'%(self.nbands,self.first_band,self.last_band))

        return "\n".join(lines)


if __name__ == "__main__":

    ys = YamboStaticScreeningDB()
    print(ys)
  
    #plot static screening 
    ax = plt.gca()
    ys.plot_epsm1(ax)
    plt.show()
