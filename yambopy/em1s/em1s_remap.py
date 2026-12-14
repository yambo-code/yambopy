#
# License-Identifier: GPL
#
# Copyright (C) 2024 The Yambo Team
#
# Authors: CA
#
# This file is part of the yambopy project
#
"""
Remap (fold) the static screening of a unit cell (UC) onto a supercell (SC).

Given the static screening X_{GG'}(Q) of the primitive cell, computed on an
IBZ q-grid, this module builds the screening X_{gg'}(q) of a supercell *without*
repeating the (very expensive) supercell calculation of the response function.

Theory
------
The (inverse) dielectric function is a translation-invariant operator under the
lattice of the *unit cell*.  Its matrix elements between normalised plane waves
are therefore independent of the cell used to describe them:

    <p| eps^-1 |p'> = X(p,p')   with p = Q+G (unit cell),   p = q+g (supercell)

and they vanish unless p-p' is a reciprocal vector of the *unit cell*.
For every supercell momentum p = q+g we therefore

  1. find the unit-cell momentum Q (in the IBZ-expanded BZ) and the unit-cell
     reciprocal vector G such that  q+g = Q+G ;
  2. copy  X_SC(q)_{g,g'} = X_UC(Q)_{G,G'}  for all (g,g') in the same class Q,
     and put zero between different classes.

Nothing requires q = Gamma: any supercell q-point (including the folded
"kappa" points of the supercell Brillouin zone) is allowed, as long as the
corresponding Q classes are present in the unit-cell calculation.

Symmetries
----------
The unit-cell screening is usually computed in the IBZ.  The symmetry operations
{R|tau} (and time-reversal) are read from the ns.db1 of the unit-cell SAVE and
used to rotate the IBZ screening to any Q of the full BZ *on the fly*:

    X(Rp,Rp') = exp[-i (Rp-Rp').tau] X(p,p')            (spatial op)
    X(Rp,Rp') = exp[-i (Rp-Rp').tau] X(p,p')^*          (R includes time reversal)

The supercell database is never rotated: X is built directly for the q-points
listed in the supercell ndb.em1s (IBZ or full BZ, no matter).

Conventions
-----------
* momenta in the yambopy "cartesian" units (iku/alat, i.e. 1/bohr without 2*pi)
* the quantity stored in ndb.em1s is sqrt(v) chi sqrt(v); since q+g = Q+G the
  Coulomb factors coincide, so the same remapping applies. Coulomb cutoffs are
  not supported (the cutoff box of the supercell differs from the unit cell one).
"""
import os
import shutil
import numpy as np
from netCDF4 import Dataset
from yambopy.lattice import rec_lat

__all__ = ['ScreeningRemapper', 'YamboEm1sRemap', 'read_cell', 'remap_static_screening']

_KEY_DIGITS = 5   # decimals kept when hashing reduced coordinates
_KEY_BASE   = 10**_KEY_DIGITS


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def _pack3(n, offset, width):
    """Pack triplets of non-negative ints into one int64"""
    n = np.asarray(n, dtype=np.int64) + offset
    return (n[..., 0]*width + n[..., 1])*width + n[..., 2]


class _IntLookup:
    """Fast lookup of integer triplets (reduced coordinates of the G vectors)"""
    def __init__(self, triplets):
        triplets = np.asarray(triplets, dtype=np.int64)
        self.offset = int(np.abs(triplets).max()) + 2
        self.width  = 2*self.offset + 1
        keys = _pack3(triplets, self.offset, self.width)
        order = np.argsort(keys)
        self.keys = keys[order]
        self.order = order

    def find(self, triplets):
        """Index of every triplet in the original list, -1 if absent"""
        triplets = np.asarray(triplets, dtype=np.int64)
        out = np.full(len(triplets), -1, dtype=np.int64)
        ok = (np.abs(triplets) < self.offset - 1).all(axis=1)
        if ok.any():
            keys = _pack3(triplets[ok], self.offset, self.width)
            pos = np.searchsorted(self.keys, keys)
            pos[pos >= len(self.keys)] = len(self.keys) - 1
            hit = self.keys[pos] == keys
            res = np.where(hit, self.order[pos], -1)
            out[ok] = res
        return out


def _class_keys(red, tol=1e-4):
    """
    Hashable integer key of the class (red mod 1) of reduced coordinates.
    Two vectors that differ by an integer vector give the same key.
    """
    red = np.asarray(red, dtype=float)
    frac = np.round(red, _KEY_DIGITS) % 1.0
    ints = np.rint(frac*_KEY_BASE).astype(np.int64) % _KEY_BASE
    return (ints[..., 0]*_KEY_BASE + ints[..., 1])*_KEY_BASE + ints[..., 2]


# ---------------------------------------------------------------------------
# reading of the cell/symmetry information
# ---------------------------------------------------------------------------
def read_cell(save, db1='ns.db1', trans_sign=None, verbose=True):
    """
    Read lattice, symmetries, fractional translations and time reversal from ns.db1

    Returns a dictionary with
      lat      (3,3)  lattice vectors (rows, bohr)
      alat     (3,)   lattice parameters
      rlat     (3,3)  reciprocal lattice vectors (rows, 1/bohr, no 2 pi)
      sym      (ns,3,3) cartesian matrices M acting on momenta  p -> M p
      tau      (ns,3) cartesian translations (bohr), operation r -> R r + tau
      trev     (ns,)  bool, True if the operation includes time reversal
      nonsym   bool   True if any |tau| is not a lattice vector
    """
    path = os.path.join(save, db1)
    if not os.path.isfile(path): raise FileNotFoundError("File %s not found." % path)

    from yambopy.dbs.latticedb import YamboLatticeDB
    latdb = YamboLatticeDB.from_db_file(filename=path, Expand=False)
    lat   = np.array(latdb.lat, dtype=float)
    alat  = np.array(latdb.alat, dtype=float).ravel()
    sym   = np.array(latdb.sym_car, dtype=float)
    nsym  = len(sym)

    with Dataset(path) as db:
        if 'TRANSLATIONS' in db.variables:
            trans = np.array(db.variables['TRANSLATIONS'][:], dtype=float)
            if trans.shape != (nsym, 3): trans = np.zeros((nsym, 3))
        else:
            trans = np.zeros((nsym, 3))
        mag = int(np.array(db.variables['mag_syms'][:]).ravel()[0]) if 'mag_syms' in db.variables else 0

    if mag:
        raise NotImplementedError("[ERROR] Magnetic symmetries (mag_syms=1) are not supported.")

    # time reversal: when the db has time_rev=1 the second half of the operations
    # is  T*R  and is stored as the matrix -R (this is how yambo builds them)
    trev = np.zeros(nsym, dtype=bool)
    if int(latdb.time_rev) == 1:
        trev[nsym//2:] = True

    # fractional translations
    rlat = rec_lat(lat)
    red_t = np.linalg.solve(lat.T, trans.T).T
    is_frac = np.abs(red_t - np.rint(red_t)).max(axis=1) > 1e-4
    nonsym = bool(is_frac.any())
    tau = np.zeros_like(trans)

    if nonsym:
        # Yambo/QE: the operation is r -> R r - t. Check on the atomic positions,
        # (if both signs work the phases are identical).
        pos = np.array(latdb.car_atomic_positions, dtype=float)
        zs  = np.array(latdb.atomic_numbers)
        if trans_sign is None:
            trans_sign = _detect_trans_sign(lat, sym, trans, pos, zs)
        tau = trans_sign*trans
        if verbose:
            print("[remap] %d/%d operations with fractional translations "
                  "(operation r -> R r %s t)" % (is_frac.sum(), nsym, '+' if trans_sign > 0 else '-'))
    # the translations of a symmorphic cell are all lattice vectors -> phase=1
    return dict(lat=lat, alat=alat, rlat=rlat, sym=sym, tau=tau, trev=trev,
                nonsym=nonsym, frac=is_frac, volume=abs(np.linalg.det(lat)))


def _detect_trans_sign(lat, sym, trans, pos, zs, tol=1e-3):
    """Find the sign s such that r -> R r + s*t maps the crystal onto itself"""
    if len(pos) == 0: return -1.
    red = np.linalg.solve(lat.T, pos.T).T
    def count(sign):
        ok = 0
        for R, t in zip(sym, trans):
            new = np.linalg.solve(lat.T, ((R @ pos.T).T + sign*t).T).T
            good = True
            for i in range(len(pos)):
                d = red[zs == zs[i]] - new[i]
                d -= np.rint(d)
                if not (np.abs(d).max(axis=1) < tol).any(): good = False; break
            ok += good
        return ok
    c_m, c_p = count(-1.), count(+1.)
    return -1. if c_m >= c_p else +1.


# ---------------------------------------------------------------------------
# core: the remapper
# ---------------------------------------------------------------------------
class ScreeningRemapper:
    """
    Numerical core: rotate IBZ unit-cell screening to any momentum of the BZ and
    remap it on an arbitrary list of supercell (q,g) momenta.

    Arguments (all momenta in cartesian units without 2*pi, see module docstring):
      lat      unit-cell lattice vectors (rows, bohr)
      sym      (ns,3,3) cartesian symmetry matrices acting on momenta
      tau      (ns,3)   fractional translations (bohr), op r -> R r + tau
      trev     (ns,)    bool, operations including time reversal
      q_ibz    (nq,3)   unit-cell IBZ q-points
      g_uc     (ng,3)   unit-cell G-vectors of the screening
      X_ibz    (nq,ng,ng) unit-cell screening in the IBZ
    """

    def __init__(self, lat, sym, tau, trev, q_ibz, g_uc, X_ibz, tol=1e-4):
        self.lat   = np.array(lat, dtype=float)
        self.rlat  = rec_lat(self.lat)
        self.sym   = np.array(sym, dtype=float)
        self.symm1 = np.linalg.inv(self.sym)
        self.tau   = np.array(tau, dtype=float)
        self.trev  = np.array(trev, dtype=bool)
        self.q_ibz = np.array(q_ibz, dtype=float)
        self.g_uc  = np.array(g_uc, dtype=float)
        self.X_ibz = X_ibz
        self.tol   = tol
        self._rt_inv = np.linalg.inv(self.rlat.T)        # cartesian -> reduced

        self.g_red = np.rint(self.to_red(self.g_uc)).astype(np.int64)
        if np.abs(self.to_red(self.g_uc) - self.g_red).max() > tol:
            raise ValueError("The unit-cell G-vectors are not on the unit-cell reciprocal lattice.")
        self._glook = _IntLookup(self.g_red)
        self._build_class_table()

    # -- conversions
    def to_red(self, car):
        return np.asarray(car, dtype=float) @ self._rt_inv.T

    def to_car(self, red):
        return np.asarray(red, dtype=float) @ self.rlat

    # -- table of the Q classes of the full BZ
    def _build_class_table(self):
        """
        For every class Q (mod unit-cell reciprocal lattice) reached by rotating the IBZ
        points store all the (iq_ibz, isym) that generate it.
        """
        nq, ns = len(self.q_ibz), len(self.sym)
        red = np.zeros((nq, ns, 3))
        for iq, q in enumerate(self.q_ibz):
            red[iq] = self.to_red(self.sym @ q)
        keys = _class_keys(red)                          # (nq,ns)
        self.table = {}
        for iq in range(nq):
            for isym in range(ns):
                self.table.setdefault(int(keys[iq, isym]), []).append((iq, isym))
        self.nclass = len(self.table)
        ckeys = np.array(sorted(self.table), dtype=np.int64)
        self._tkeys = ckeys
        self._tfirst = np.array([self.table[k][0] for k in ckeys], dtype=np.int64)   # (nclass,2)

    # -- one class
    def block(self, iq, isym, P):
        """
        Unit-cell screening between the absolute momenta P (n,3) that belong to the class of
        the (iq,isym) pair (all P are equal to Q+G, with Q = R q_iq modulo G).

        Returns the (n,n) matrix and the boolean mask (n) of the P that are available
        in the unit-cell G-list. Entries of the matrix of unavailable momenta are zero.
        """
        Pt = P @ self.symm1[isym].T                       # M^-1 p
        gred = self.to_red(Pt - self.q_ibz[iq])
        gint = np.rint(gred).astype(np.int64)
        good = np.abs(gred - gint).max(axis=1) < 10*self.tol
        idx = np.full(len(P), -1, dtype=np.int64)
        if good.any(): idx[good] = self._glook.find(gint[good])
        ok = idx >= 0
        n = len(P)
        out = np.zeros((n, n), dtype=self.X_ibz.dtype)
        if ok.any():
            sel = np.nonzero(ok)[0]
            sub = self.X_ibz[iq][np.ix_(idx[sel], idx[sel])]
            if self.trev[isym]: sub = np.conj(sub)
            if np.abs(self.tau[isym]).max() > 0:
                f = np.exp(-2j*np.pi*(P[sel] @ self.tau[isym]))
                sub = sub*f[:, None]*np.conj(f)[None, :]
            out[np.ix_(sel, sel)] = sub
        return out, ok

    # -- full remapping for one supercell q
    def remap_q(self, q, g_sc):
        """
        Screening X_{g,g'}(q) of the supercell for the momentum q and the list g_sc.

        Returns
          X       (ng,ng) remapped screening
          status  (ng,) int: 0 = remapped, 1 = class Q missing in the unit-cell q-grid,
                             2 = q+g-Q outside the unit-cell G-list (cutoff)
        """
        g_sc = np.asarray(g_sc, dtype=float)
        ng = len(g_sc)
        P = np.asarray(q, dtype=float)[None, :] + g_sc
        keys = _class_keys(self.to_red(P))
        pos = np.searchsorted(self._tkeys, keys)
        pos[pos >= len(self._tkeys)] = len(self._tkeys) - 1
        found = self._tkeys[pos] == keys

        X = np.zeros((ng, ng), dtype=self.X_ibz.dtype)
        status = np.ones(ng, dtype=np.int8)
        for k in np.unique(pos[found]):
            sel = np.nonzero(found & (pos == k))[0]
            iq, isym = self._tfirst[k]
            blk, ok = self.block(iq, isym, P[sel])
            X[np.ix_(sel, sel)] = blk
            status[sel] = np.where(ok, 0, 2)
        return X, status

    # -- consistency check of the symmetry operations
    def check_symmetries(self, nmax=200, rng=None):
        """
        For the classes that can be generated by more than one (iq,isym) compare the
        screening obtained from the different operations. A large deviation signals
        a wrong symmetry (e.g. a wrong convention of the fractional translations).

        Returns (max_abs_deviation, max_abs_X, number_of_comparisons)
        """
        rng = np.random.default_rng(0) if rng is None else rng
        multi = [k for k, v in self.table.items() if len(v) > 1]
        if len(multi) > nmax: multi = list(rng.choice(multi, nmax, replace=False))
        dev, ref, ncmp = 0., 0., 0
        for k in multi:
            pairs = self.table[k]
            i0, s0 = pairs[0]
            Q = self.to_car(self._key_to_red(k))
            P = Q[None, :] + self.g_uc
            b0, ok0 = self.block(i0, s0, P)
            for (i1, s1) in pairs[1:]:
                b1, ok1 = self.block(i1, s1, P)
                both = ok0 & ok1
                if both.sum() == 0: continue
                d = np.abs(b0[np.ix_(both, both)] - b1[np.ix_(both, both)]).max()
                dev = max(dev, d); ref = max(ref, np.abs(b0[np.ix_(both, both)]).max()); ncmp += 1
        return dev, ref, ncmp

    @staticmethod
    def _key_to_red(key):
        i2 = key % _KEY_BASE; i1 = (key // _KEY_BASE) % _KEY_BASE; i0 = key // (_KEY_BASE**2)
        return np.array([i0, i1, i2], dtype=float)/_KEY_BASE


def remap_static_screening(lat_uc, sym, tau, trev, q_ibz, g_uc, X_ibz, q_sc, g_sc, tol=1e-4):
    """
    Functional interface of ScreeningRemapper.

    Returns X_sc (nq_sc,ng_sc,ng_sc) and status (nq_sc,ng_sc), see ScreeningRemapper.remap_q
    """
    rm = ScreeningRemapper(lat_uc, sym, tau, trev, q_ibz, g_uc, X_ibz, tol=tol)
    q_sc = np.asarray(q_sc, dtype=float)
    X = np.zeros((len(q_sc), len(g_sc), len(g_sc)), dtype=X_ibz.dtype)
    status = np.zeros((len(q_sc), len(g_sc)), dtype=np.int8)
    for iq, q in enumerate(q_sc):
        X[iq], status[iq] = rm.remap_q(q, g_sc)
    return X, status


# ---------------------------------------------------------------------------
# Yambo-database level interface
# ---------------------------------------------------------------------------
def _read_em1s_header(path, alat, filename='ndb.em1s'):
    """Read q-points, G-vectors and cutoff of an ndb.em1s without reading the fragments"""
    fname = os.path.join(path, filename)
    if not os.path.isfile(fname): raise FileNotFoundError("File %s not found." % fname)
    with Dataset(fname) as db:
        gvec = np.array(db.variables['X_RL_vecs'][:]).T / alat
        qpt  = np.array(db.variables['HEAD_QPT'][:]).T / alat
        try:
            cutoff = str(np.array(db.variables['CUTOFF'][:]).tobytes().decode('utf-8', 'ignore')).replace('\x00', '').strip()
        except Exception:
            cutoff = 'none'
    return qpt, gvec, cutoff


class YamboEm1sRemap:
    """
    Remap the static screening ndb.em1s of a unit cell onto a supercell.

    >> rm = YamboEm1sRemap(uc_save='uc/SAVE', uc_em1s='uc/em1s',
                           sc_save='sc/SAVE', sc_em1s='sc/em1s')
    >> rm.remap()
    >> rm.write('sc/em1s_remapped')

    :: Input
    - uc_save, uc_em1s : folders with ns.db1 and ndb.em1s* of the unit cell (em1s in the IBZ or BZ).
                         The ns.db1 must be the one used to compute the em1s (same symmetries!).
    - sc_save, sc_em1s : folders with ns.db1 and ndb.em1s (+ fragments) of a supercell calculation.
                         The *values* of the supercell em1s are not used: only its q-points, G-vectors
                         and the database layout (it is the template of the output database).
                         Run a cheap supercell em1s calculation (e.g. 1 band) with the same
                         NGsBlkXs and q-grid you are going to use in the supercell BSE/GW run.
    - allow_nonsymmorphic : use the fractional translations of the unit-cell symmetries
    - verbose

    :: Output (attributes)
    - X      (nq_sc, ng_sc, ng_sc) remapped screening, in the supercell q/G ordering
    - status (nq_sc, ng_sc): 0 remapped, 1 Q missing in the unit-cell grid, 2 G outside unit-cell cutoff
    - ng_ok  number of leading supercell G-vectors that are exactly remapped for all q
    """

    def __init__(self, uc_save, uc_em1s, sc_save, sc_em1s, uc_db1='ns.db1', sc_db1='ns.db1',
                 em1s_name='ndb.em1s', allow_nonsymmorphic=True, trans_sign=None, verbose=True):
        self.verbose = verbose
        self.uc_save, self.uc_em1s = uc_save, uc_em1s
        self.sc_save, self.sc_em1s = sc_save, sc_em1s
        self.em1s_name = em1s_name

        # ---- unit cell
        self.uc = read_cell(uc_save, uc_db1, trans_sign=trans_sign, verbose=verbose)
        if self.uc['nonsym'] and not allow_nonsymmorphic:
            raise NotImplementedError("The unit cell has fractional translations; use allow_nonsymmorphic=True.")
        from yambopy.dbs.em1sdb import YamboStaticScreeningDB
        ydb = YamboStaticScreeningDB(save=uc_save, em1s=uc_em1s, filename=em1s_name, db1=uc_db1)
        if ydb.cutoff != 'none':
            raise NotImplementedError("[ERROR] The remapping of a screening with Coulomb cutoff '%s' is not supported." % ydb.cutoff)
        if not hasattr(ydb, 'X'): raise FileNotFoundError("Fragments of the unit-cell %s not found." % em1s_name)
        self.uc_q   = ydb.car_qpoints
        self.uc_g   = ydb.gvectors
        self.uc_X   = ydb.X
        self.uc_alat = ydb.alat

        # ---- supercell
        self.sc = read_cell(sc_save, sc_db1, verbose=False)
        self.sc_q, self.sc_g, sc_cut = _read_em1s_header(sc_em1s, self.sc['alat'], em1s_name)
        if sc_cut != 'none':
            raise NotImplementedError("[ERROR] Supercell em1s with Coulomb cutoff '%s' is not supported." % sc_cut)

        # ---- supercell matrix
        M = self.sc['lat'] @ np.linalg.inv(self.uc['lat'])
        if np.abs(M - np.rint(M)).max() > 1e-3:
            raise ValueError("The supercell lattice is not an integer combination of the unit-cell one "
                             "(check that both ns.db1 use the same cartesian frame):\n%s" % np.array2string(M, precision=4))
        self.M = np.rint(M).astype(int)
        self.nrep = abs(int(round(np.linalg.det(self.M))))
        if self.verbose:
            print("[remap] supercell matrix (rows = SC vectors in UC basis):\n%s" % self.M)
            print("[remap] unit cell: %d IBZ q-points, %d G-vectors, %d symmetries" %
                  (len(self.uc_q), len(self.uc_g), len(self.uc['sym'])))
            print("[remap] supercell: %d q-points, %d G-vectors (%d unit cells)" %
                  (len(self.sc_q), len(self.sc_g), self.nrep))

        self.remapper = ScreeningRemapper(self.uc['lat'], self.uc['sym'], self.uc['tau'], self.uc['trev'],
                                          self.uc_q, self.uc_g, self.uc_X)
        if self.verbose:
            print("[remap] the IBZ rotates to %d distinct Q-classes of the full unit-cell BZ" % self.remapper.nclass)
        self.X = None
        self.status = None

    # ------------------------------------------------------------------
    def check_symmetries(self):
        """Verify that the symmetry operations (and fractional translations) are consistent with the data"""
        dev, ref, n = self.remapper.check_symmetries()
        if self.verbose:
            print("[remap] symmetry check: %d comparisons, max deviation %.3e (max |X| = %.3e)" % (n, dev, ref))
        return dev, ref, n

    def remap(self, ):
        """Compute the remapped screening for all the supercell q-points"""
        nq, ng = len(self.sc_q), len(self.sc_g)
        self.X = np.zeros((nq, ng, ng), dtype=self.uc_X.dtype)
        self.status = np.zeros((nq, ng), dtype=np.int8)
        for iq, q in enumerate(self.sc_q):
            self.X[iq], self.status[iq] = self.remapper.remap_q(q, self.sc_g)
        # leading block of G-vectors remapped for every q (G-vectors are sorted by shell)
        bad = (self.status != 0).any(axis=0)
        self.ng_ok = int(np.argmax(bad)) if bad.any() else ng
        if self.verbose: self.report()
        return self.X

    def report(self):
        st = self.status
        nq, ng = st.shape
        print("[remap] remapped X for %d q-points x %d G-vectors" % (nq, ng))
        print("        remapped            : %.1f %%" % (100.*(st == 0).mean()))
        n1, n2 = (st == 1).sum(), (st == 2).sum()
        if n1: print("        [!] %d (q,g) have the Q class missing in the unit-cell q-grid (set to zero)" % n1)
        if n2: print("        [!] %d (q,g) lie outside the unit-cell G-list (set to zero)" % n2)
        for iq in range(nq):
            bad = np.nonzero(st[iq] != 0)[0]
            first = bad[0] if len(bad) else ng
            if first < ng: print("        q#%d: first non-remapped g is #%d (|g|=%.4f)" %
                                 (iq+1, first, np.linalg.norm(self.sc_g[first])))
        print("        => the first %d G-vectors of the supercell are exactly remapped for all q" % self.ng_ok)
        if self.ng_ok < ng:
            print("           Use NGsBlkXs <= %d RL in the supercell calculation or enlarge the unit-cell NGsBlkXs." % self.ng_ok)
        if n1:
            print("           Missing classes: use a unit-cell q-grid commensurate with the supercell one.")

    # ------------------------------------------------------------------
    def compare(self, sc_em1s=None):
        """
        Compare with an existing supercell ndb.em1s (reference calculation).
        Returns max |X_remapped - X_reference| on the remapped elements.
        """
        from yambopy.dbs.em1sdb import YamboStaticScreeningDB
        if self.X is None: self.remap()
        ref = YamboStaticScreeningDB(save=self.sc_save, em1s=sc_em1s or self.sc_em1s, filename=self.em1s_name)
        if ref.X.shape != self.X.shape: raise ValueError("Different shapes: %s vs %s" % (ref.X.shape, self.X.shape))
        m = (self.status == 0)
        mask = m[:, :, None] & m[:, None, :]
        d = np.abs(self.X - ref.X)[mask]
        return d.max() if d.size else 0.

    # ------------------------------------------------------------------
    def write(self, path):
        """
        Write the remapped ndb.em1s and ndb.em1s_fragment_* in the folder path.

        The supercell em1s is used as a template (header, serial number, layout);
        only the X_Q_n variables are replaced.
        """
        if self.X is None: self.remap()
        name = self.em1s_name
        src = self.sc_em1s
        nq = len(self.sc_q)
        frag = lambda d, i: os.path.join(d, "%s_fragment_%d" % (name, i+1))
        for iq in range(nq):
            if not os.path.isfile(frag(src, iq)):
                raise FileNotFoundError("Template fragment %s not found: the supercell %s must be complete "
                                        "(header + one fragment per q-point)." % (frag(src, iq), name))
        if os.path.abspath(path) == os.path.abspath(src):
            raise ValueError("Output folder must differ from the supercell em1s folder (template).")
        if os.path.isdir(path): shutil.rmtree(path)
        os.makedirs(path)
        shutil.copyfile(os.path.join(src, name), os.path.join(path, name))
        for iq in range(nq):
            shutil.copyfile(frag(src, iq), frag(path, iq))
            with Dataset(frag(path, iq), 'r+') as db:
                var = db.variables['X_Q_%d' % (iq+1)]
                if var.shape != (1, self.X.shape[1], self.X.shape[2], 2):
                    raise ValueError("Unexpected layout %s of X_Q_%d" % (str(var.shape), iq+1))
                # the file stores the transpose of the matrix read by YamboStaticScreeningDB
                Xt = self.X[iq].T
                var[0, :, :, 0] = Xt.real
                var[0, :, :, 1] = Xt.imag
        if self.verbose: print("[remap] remapped %s written in %s" % (name, path))


# ---------------------------------------------------------------------------
def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description="Remap the static screening ndb.em1s of a unit cell onto a supercell")
    ap.add_argument('--uc-save', required=True, help="unit cell SAVE (ns.db1)")
    ap.add_argument('--uc-em1s', required=True, help="folder with the unit cell ndb.em1s*")
    ap.add_argument('--sc-save', required=True, help="supercell SAVE (ns.db1)")
    ap.add_argument('--sc-em1s', required=True, help="folder with the supercell ndb.em1s* (template)")
    ap.add_argument('-o', '--output', required=True, help="output folder for the remapped em1s")
    ap.add_argument('--check', action='store_true', help="check the consistency of the unit-cell symmetries")
    a = ap.parse_args(argv)
    rm = YamboEm1sRemap(a.uc_save, a.uc_em1s, a.sc_save, a.sc_em1s)
    if a.check: rm.check_symmetries()
    rm.remap()
    rm.write(a.output)


if __name__ == '__main__':
    main()
