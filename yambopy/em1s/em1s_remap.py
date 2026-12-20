#
# License-Identifier: GPL
#
# Copyright (C) 2024 The Yambo Team
#
# Authors: MS FP CA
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

Notation (the one of the old fold_static_screen.py)
---------------------------------------------------
    Q, G    unit-cell (UC) q-point of the full BZ and reciprocal-lattice vector
    q, g    supercell (SC) q-point and reciprocal-lattice vector
    g_Q     = Q - q, a reciprocal vector of the supercell (it is the g of the SC list that fixes the class of Q)
    q+g = Q+G   <=>   g = G + g_Q           X_{g,g'}(q) = X_{G,G'}(Q)
    UcX, X  screening of the unit cell / remapped screening (the one written in the supercell basis)

Nothing requires q = Gamma: any supercell q-point (including the folded
"kappa" points of the supercell Brillouin zone) is allowed, as long as the
corresponding Q classes are present in the unit-cell calculation.

Symmetries
----------
The unit-cell screening is usually computed in the IBZ.  The symmetry operations
{R|tau} (and time-reversal) are read from the ns.db1 of the unit-cell SAVE and
used to rotate the IBZ screening to any Q of the full BZ *on the fly*:

    X(Rp,Rp') = exp[-i (Rp-Rp').tau] X(p,p')            (spatial op)
    X(Rp,Rp') = exp[-i (Rp-Rp').tau] X(p',p)            (R includes time reversal: reciprocity)

(the matrix stored by yambo is complex-symmetric under time reversal, NOT hermitian: this was checked on
real databases, the complex conjugate relation is wrong; same relation used by lumen_pp fixsyms)

The supercell database is never rotated: X is built directly for the q-points
listed in the supercell ndb.em1s (IBZ or full BZ, no matter).

Conventions
-----------
* momenta in the yambopy "cartesian" units (iku/alat, i.e. 1/bohr without 2*pi)
* the quantity stored in ndb.em1s is sqrt(v) chi sqrt(v); since q+g = Q+G the
  Coulomb factors coincide, so the same remapping applies.
* plasmon-pole databases (ndb.pp) store the screening at two frequencies (omega=0 and
  omega=i*ppaE); both are remapped in the same way (the pole parameters are computed by
  yambo from them when the database is read).
* Coulomb cutoffs: only if the cutoff geometry is identical in the two cells (allow_cutoff=True).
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
      X_ibz    (nq,ng,ng) unit-cell screening in the IBZ, or (nw,nq,ng,ng) when more
               frequencies are stored (e.g. the two frequencies of the plasmon-pole ndb.pp:
               omega=0 and omega=i*ppaE). Every frequency is an operator with the same
               symmetry, so the same transformation applies to all of them.
      reinvert if True the operator that is rotated/remapped is the dielectric matrix
               eps = (1+X)^-1 instead of X = eps^-1 - 1, and X is recomputed by inverting the
               remapped eps on the block of g-vectors that is available in each Q-class.
               This reproduces exactly what yambo computes in the supercell for the same block
               of RL vectors (the local-field inversion is done in the supercell block), while
               the default copies the (better converged) blocks of eps^-1 of the unit cell.
    """

    def __init__(self, lat, sym, tau, trev, q_ibz, g_uc, X_ibz, tol=1e-4, reinvert=False):
        self.lat   = np.array(lat, dtype=float)
        self.rlat  = rec_lat(self.lat)
        self.sym   = np.array(sym, dtype=float)
        self.symm1 = np.linalg.inv(self.sym)
        self.tau   = np.array(tau, dtype=float)
        self.trev  = np.array(trev, dtype=bool)
        self.q_ibz = np.array(q_ibz, dtype=float)
        self.g_uc  = np.array(g_uc, dtype=float)
        X_ibz = np.asarray(X_ibz)
        self._single = (X_ibz.ndim == 3)
        self.X_ibz = X_ibz[None] if self._single else X_ibz       # (nw,nq,ng,ng)
        self.nw    = self.X_ibz.shape[0]
        self.tol   = tol
        self.reinvert = reinvert
        if reinvert:
            eye = np.eye(self.X_ibz.shape[-1])
            self.X_ibz = np.linalg.inv(eye + self.X_ibz.astype(np.complex128)).astype(self.X_ibz.dtype)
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
        Q_red = np.zeros((nq, ns, 3))
        for iq, q in enumerate(self.q_ibz):
            Q_red[iq] = self.to_red(self.sym @ q)          # Q = R q_ibz (reduced)
        keys = _class_keys(Q_red)                        # (nq,ns)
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

        Returns the matrix (n,n) -- (nw,n,n) if X_ibz has a frequency axis -- and the
        boolean mask (n) of the P that are available in the unit-cell G-list.
        Entries of the matrix of unavailable momenta are zero.
        """
        out, ok = self._block(iq, isym, P)
        return (out[0] if self._single else out), ok

    def _block(self, iq, isym, P, invert=True):
        Pt = P @ self.symm1[isym].T                       # M^-1 p
        G_red = self.to_red(Pt - self.q_ibz[iq])          # G = M^-1 p - q_ibz  (reduced, unit-cell reciprocal basis)
        G_int = np.rint(G_red).astype(np.int64)
        good = np.abs(G_red - G_int).max(axis=1) < 10*self.tol
        iG = np.full(len(P), -1, dtype=np.int64)          # index of G in the unit-cell G-list
        if good.any(): iG[good] = self._glook.find(G_int[good])
        ok = iG >= 0
        n = len(P)
        out = np.zeros((self.nw, n, n), dtype=self.X_ibz.dtype)
        if ok.any():
            sel = np.nonzero(ok)[0]
            sub = self.X_ibz[:, iq][:, iG[sel][:, None], iG[sel][None, :]]
            if self.trev[isym]: sub = np.swapaxes(sub, -1, -2)       # reciprocity K(p,p') = K(-p',-p)
            if np.abs(self.tau[isym]).max() > 0:
                f = np.exp(-2j*np.pi*(P[sel] @ self.tau[isym]))
                sub = sub*f[None, :, None]*np.conj(f)[None, None, :]
            if self.reinvert and invert:
                sub = np.linalg.inv(sub.astype(np.complex128)) - np.eye(len(sel))
            out[:, sel[:, None], sel[None, :]] = sub
        return out, ok

    # -- full remapping for one supercell q
    def remap_q(self, q, g_sc):
        """
        Screening X_{g,g'}(q) of the supercell for the momentum q and the list g_sc (the g of the supercell).
        For every g the unit-cell class of Q is found from p = q+g = Q+G, and X_{g,g'}(q) = X_{G,G'}(Q).

        Returns
          X       (ng,ng) remapped screening ((nw,ng,ng) if X_ibz has a frequency axis)
          status  (ng,) int: 0 = remapped, 1 = class Q missing in the unit-cell q-grid,
                             2 = q+g-Q outside the unit-cell G-list (cutoff)
        """
        g_sc = np.asarray(g_sc, dtype=float)
        ng = len(g_sc)
        P = np.asarray(q, dtype=float)[None, :] + g_sc    # p = q+g = Q+G
        keys = _class_keys(self.to_red(P))
        pos = np.searchsorted(self._tkeys, keys)
        pos[pos >= len(self._tkeys)] = len(self._tkeys) - 1
        found = self._tkeys[pos] == keys

        X = np.zeros((self.nw, ng, ng), dtype=self.X_ibz.dtype)
        status = np.ones(ng, dtype=np.int8)
        for k in np.unique(pos[found]):
            sel = np.nonzero(found & (pos == k))[0]
            iq, isym = self._tfirst[k]
            blk, ok = self._block(iq, isym, P[sel])
            X[:, sel[:, None], sel[None, :]] = blk
            status[sel] = np.where(ok, 0, 2)
        return (X[0] if self._single else X), status

    # -- consistency check of the symmetry operations
    def check_symmetries(self, nmax=200, rng=None):
        """
        For the classes that can be generated by more than one (iq,isym) compare the
        screening obtained from the different operations. A large deviation signals
        a wrong symmetry (e.g. a wrong convention of the fractional translations).

        The Gamma class is skipped: there the head/wings of the stored screening depend on the
        direction of the q->0 field (LongDrXs), which the symmetry operations rotate.
        The operator that is compared is the stored one (eps^-1-1) or, with reinvert=True, the dielectric
        matrix eps=(1+X)^-1. The latter is independent of the block of RL vectors and should agree
        at the level of the numerical noise; for eps^-1 a deviation of ~1e-3 is intrinsic, because the
        finite block of RL vectors is not invariant under the operations that map q to q+G0 and the
        local-field inversion depends on the block.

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
            if np.linalg.norm(Q) < 1e-6: continue
            P = Q[None, :] + self.g_uc
            b0, ok0 = self._block(i0, s0, P, invert=False)
            for (i1, s1) in pairs[1:]:
                b1, ok1 = self._block(i1, s1, P, invert=False)
                both = ok0 & ok1
                if both.sum() == 0: continue
                sel = np.nonzero(both)[0]
                d = np.abs(b0[:, sel[:, None], sel[None, :]] - b1[:, sel[:, None], sel[None, :]]).max()
                dev = max(dev, d); ref = max(ref, np.abs(b0[:, sel[:, None], sel[None, :]]).max()); ncmp += 1
        return dev, ref, ncmp

    @staticmethod
    def _key_to_red(key):
        i2 = key % _KEY_BASE; i1 = (key // _KEY_BASE) % _KEY_BASE; i0 = key // (_KEY_BASE**2)
        return np.array([i0, i1, i2], dtype=float)/_KEY_BASE


def remap_static_screening(lat_uc, sym, tau, trev, q_ibz, g_uc, X_ibz, q_sc, g_sc, tol=1e-4, reinvert=False):
    """
    Functional interface of ScreeningRemapper.

    Returns X_sc (nq_sc,ng_sc,ng_sc) -- (nw,nq_sc,ng_sc,ng_sc) if X_ibz has a frequency
    axis -- and status (nq_sc,ng_sc), see ScreeningRemapper.remap_q
    """
    rm = ScreeningRemapper(lat_uc, sym, tau, trev, q_ibz, g_uc, X_ibz, tol=tol, reinvert=reinvert)
    q_sc = np.asarray(q_sc, dtype=float)
    ng = len(g_sc)
    X = np.zeros((rm.nw, len(q_sc), ng, ng), dtype=rm.X_ibz.dtype)
    status = np.zeros((len(q_sc), ng), dtype=np.int8)
    for iq, q in enumerate(q_sc):
        xq, status[iq] = rm.remap_q(q, g_sc)
        X[:, iq] = xq[None] if rm._single else xq
    return (X[0] if rm._single else X), status


# ---------------------------------------------------------------------------
# Yambo-database level interface
# ---------------------------------------------------------------------------
def _find_name(path, name=None):
    """ndb.em1s (static screening) or, if absent, ndb.pp (plasmon-pole screening)"""
    names = [name] if name else ['ndb.em1s', 'ndb.pp']
    for n in names:
        if os.path.isfile(os.path.join(path, n)): return n
    raise FileNotFoundError("None of %s found in %s" % (names, path))


def _read_header(path, alat, filename):
    """Read q-points, G-vectors and cutoff of an ndb.em1s/ndb.pp without reading the fragments"""
    fname = os.path.join(path, filename)
    with Dataset(fname) as db:
        gvec = np.array(db.variables['X_RL_vecs'][:]).T / alat
        qpt  = np.array(db.variables['HEAD_QPT'][:]).T / alat
        try:
            cutoff = np.array(db.variables['CUTOFF'][:]).tobytes().decode('utf-8', 'ignore').replace('\x00', '').strip()
        except Exception:
            cutoff = 'none'
    return qpt, gvec, cutoff


def _read_fragment(path, filename, iq):
    """
    Read the fragment of the iq-th q-point (1-based).
    Returns the matrices (nw,ng,ng) in the convention of YamboStaticScreeningDB (X[G,G']) and
    the frequencies stored in the fragment (FREQ_sec_iq)
    """
    fname = os.path.join(path, "%s_fragment_%d" % (filename, iq))
    if not os.path.isfile(fname): raise FileNotFoundError("Fragment %s not found." % fname)
    with Dataset(fname) as db:
        A = np.array(db.variables['X_Q_%d' % iq][:])                 # (nw, G', G, 2)
        freq = np.array(db.variables['FREQ_sec_iq%d' % iq][:]) if 'FREQ_sec_iq%d' % iq in db.variables else None
    X = (A[..., 0] + 1j*A[..., 1])
    return np.transpose(X, (0, 2, 1)), freq


class YamboEm1sRemap:
    """
    Remap the static screening ndb.em1s (or the plasmon-pole screening ndb.pp) of a unit cell
    onto a supercell.

    >> rm = YamboEm1sRemap(uc_save='uc/SAVE', uc_em1s='uc/em1s',
                           sc_save='sc/SAVE', sc_em1s='sc/em1s')
    >> rm.remap()
    >> rm.write('sc/em1s_remapped')

    :: Input
    - uc_save, uc_em1s : folders with ns.db1 and ndb.em1s* (or ndb.pp*) of the unit cell (IBZ or BZ).
                         The ns.db1 must be the one used to compute the screening (same symmetries!).
    - sc_save, sc_em1s : folders with ns.db1 and ndb.em1s (+ fragments) of a supercell calculation.
                         The *values* of the supercell database are not used: only its q-points, G-vectors
                         and the database layout (it is the template of the output database).
                         Run a cheap supercell calculation with the same NGsBlkXs and q-grid you are going
                         to use in the supercell BSE/GW run.
    - em1s_name        : 'ndb.em1s' or 'ndb.pp'. Default: ndb.em1s if present, otherwise ndb.pp.
                         For ndb.pp both the stored frequencies (omega=0 and omega=i*ppaE) are remapped:
                         they are matrix elements of the same operator and rotate in the same way. The
                         plasmon-pole parameters are then computed by yambo from them as usual.
                         The unit-cell and supercell databases must use the same frequencies (same PPAPntXp).
    - allow_nonsymmorphic : use the fractional translations of the unit-cell symmetries
    - allow_cutoff     : accept databases computed with a Coulomb cutoff. This is correct ONLY if the
                         cutoff geometry is identical in the two cells (e.g. 2D box/slab cutoff with the same
                         non-periodic axis and the same length), so that sqrt(v)(q+g) is the same function.
    - reinvert         : False (default): copy the blocks of eps^-1 (the local fields are those of the unit-cell
                         block, usually better converged). True: remap eps=(1+X)^-1 and invert it again in the
                         supercell block, i.e. exactly what yambo would compute in the supercell for the same RL
                         block (use it to compare with a reference supercell calculation).
    - verbose

    :: Notation (as in the old fold_static_screen.py): Q, G = unit cell, q, g = supercell, g_Q = Q - q.
       The old names are available as read-only aliases: Qpts, qpts, Gvectors, gvectors, NQpts, Nqpts,
       NGvectors, Ngvectors, UcX (see the properties below).
       Qpts are the IBZ q-points of the unit-cell database (the old script used those of the full BZ).

    :: Output (attributes)
    - X      (nq_sc, ng_sc, ng_sc) [(nw, nq_sc, ng_sc, ng_sc) for ndb.pp] remapped screening
    - status (nq_sc, ng_sc): 0 remapped, 1 Q missing in the unit-cell grid, 2 G outside unit-cell cutoff
    - ng_ok  number of leading supercell G-vectors that are exactly remapped for all q
    """

    def __init__(self, uc_save, uc_em1s, sc_save, sc_em1s, uc_db1='ns.db1', sc_db1='ns.db1',
                 em1s_name=None, allow_nonsymmorphic=True, allow_cutoff=False, reinvert=False, trans_sign=None,
                 verbose=True):
        self.verbose = verbose
        self.trans_sign = trans_sign
        self.uc_save, self.uc_em1s = uc_save, uc_em1s
        self.sc_save, self.sc_em1s = sc_save, sc_em1s
        self.name = _find_name(uc_em1s, em1s_name)
        if not os.path.isfile(os.path.join(sc_em1s, self.name)):
            raise FileNotFoundError("The supercell template folder %s must contain %s (same kind of database as the unit cell)."
                                    % (sc_em1s, self.name))
        self.em1s_name = self.name          # kept for backward compatibility

        # ---- unit cell
        self.uc_db1 = uc_db1
        self.uc = read_cell(uc_save, uc_db1, trans_sign=trans_sign, verbose=verbose)
        if self.uc['nonsym'] and not allow_nonsymmorphic:
            raise NotImplementedError("The unit cell has fractional translations; use allow_nonsymmorphic=True.")
        self.uc_q, self.uc_g, cutoff = _read_header(uc_em1s, self.uc['alat'], self.name)
        if cutoff != 'none' and not allow_cutoff:
            raise NotImplementedError("[ERROR] The unit-cell %s was computed with the Coulomb cutoff '%s'. It can be remapped only if "
                                      "the supercell uses the identical cutoff geometry: use allow_cutoff=True." % (self.name, cutoff))
        nq_uc = len(self.uc_q)
        frag = [_read_fragment(uc_em1s, self.name, iq+1) for iq in range(nq_uc)]
        self.uc_freq = frag[0][1]
        X = np.array([f[0] for f in frag])                            # (nq,nw,ng,ng)
        self.nw = X.shape[1]
        self.uc_X = X[:, 0] if self.nw == 1 else np.transpose(X, (1, 0, 2, 3))   # (nq,ng,ng) or (nw,nq,ng,ng)
        self.uc_alat = self.uc['alat']

        # ---- supercell
        self.sc = read_cell(sc_save, sc_db1, verbose=False)
        self.sc_q, self.sc_g, sc_cut = _read_header(sc_em1s, self.sc['alat'], self.name)
        if sc_cut != cutoff:
            raise ValueError("Different Coulomb cutoffs in unit cell ('%s') and supercell template ('%s')." % (cutoff, sc_cut))
        if self.nw > 1:
            _, sc_freq = _read_fragment(sc_em1s, self.name, 1)
            if (sc_freq is not None and self.uc_freq is not None and
                    (sc_freq.shape != self.uc_freq.shape or not np.allclose(sc_freq, self.uc_freq, rtol=1e-3, atol=1e-6))):
                raise ValueError("Different frequencies in unit cell and supercell databases:\n%s\n%s" % (self.uc_freq, sc_freq))

        # ---- supercell matrix
        M = self.sc['lat'] @ np.linalg.inv(self.uc['lat'])
        if np.abs(M - np.rint(M)).max() > 1e-3:
            raise ValueError("The supercell lattice is not an integer combination of the unit-cell one "
                             "(check that both ns.db1 use the same cartesian frame):\n%s" % np.array2string(M, precision=4))
        self.M = np.rint(M).astype(int)
        self.nrep = abs(int(round(np.linalg.det(self.M))))
        if self.verbose:
            print("[remap] database: %s (%d frequenc%s)" % (self.name, self.nw, 'y' if self.nw == 1 else 'ies'))
            print("[remap] supercell matrix (rows = SC vectors in UC basis):\n%s" % self.M)
            print("[remap] unit cell: %d IBZ q-points, %d G-vectors, %d symmetries" %
                  (nq_uc, len(self.uc_g), len(self.uc['sym'])))
            print("[remap] supercell: %d q-points, %d G-vectors (%d unit cells)" %
                  (len(self.sc_q), len(self.sc_g), self.nrep))

        self.remapper = ScreeningRemapper(self.uc['lat'], self.uc['sym'], self.uc['tau'], self.uc['trev'],
                                          self.uc_q, self.uc_g, self.uc_X, reinvert=reinvert)
        if self.verbose:
            print("[remap] the IBZ rotates to %d distinct Q-classes of the full unit-cell BZ" % self.remapper.nclass)
        self.X = None
        self.status = None
        self._engine = None

    # ------------------------------------------------------------------
    # names of the old fold_static_screen.py (read-only aliases of the attributes above)
    @property
    def Qpts(self):      return self.uc_q        # unit-cell Q points (IBZ of the unit-cell database), cartesian
    @property
    def qpts(self):      return self.sc_q        # supercell q points, cartesian
    @property
    def Gvectors(self):  return self.uc_g        # unit-cell G vectors, cartesian
    @property
    def gvectors(self):  return self.sc_g        # supercell g vectors, cartesian
    @property
    def NQpts(self):     return len(self.uc_q)
    @property
    def Nqpts(self):     return len(self.sc_q)
    @property
    def NGvectors(self): return len(self.uc_g)
    @property
    def Ngvectors(self): return len(self.sc_g)
    @property
    def UcX(self):       return self.uc_X        # unit-cell screening X_{G,G'}(Q) of the IBZ

    # ------------------------------------------------------------------
    def _get_engine(self):
        """
        ScreeningRemapper used by remap(): the unit-cell screening is expanded from the IBZ to the full BZ with
        YamboEm1sRotate (spatial and time-reversal symmetries, fractional translations) and then folded.
        """
        if self._engine is not None: return self._engine
        from yambopy.dbs.em1sdb import YamboStaticScreeningDB
        from yambopy.em1s.em1s_rotate import YamboEm1sRotate
        y = YamboStaticScreeningDB(save=self.uc_save, em1s=self.uc_em1s)
        rot = YamboEm1sRotate(y, save_path=self.uc_save, db1=self.uc_db1, trans_sign=self.trans_sign, quiet=True)
        if rot.ngvectors != len(self.uc_g) or not np.allclose(rot.gvectors, self.uc_g, atol=1e-6):
            raise RuntimeError("The G-vectors read by YamboEm1sRotate and by the remapper differ")
        Xf = rot.Xw[0] if self.nw == 1 else rot.Xw
        self._engine = ScreeningRemapper(self.uc['lat'], np.eye(3)[None], np.zeros((1, 3)), np.zeros(1, dtype=bool),
                                         np.array(rot.qpoints), self.uc_g, Xf, reinvert=self.remapper.reinvert)
        if self.verbose:
            print("[remap] YamboEm1sRotate expanded the %d IBZ q-points to the %d q-points of the full BZ" %
                  (len(self.uc_q), len(rot.qpoints)))
        return self._engine

    def check_symmetries(self):
        """
        Verify that the symmetry operations (and fractional translations) are consistent with the data.
        The check is done on the dielectric matrix eps=(1+X)^-1, that does not depend on the RL block.
        """
        rm = self.remapper
        if not rm.reinvert:
            rm = ScreeningRemapper(self.uc['lat'], self.uc['sym'], self.uc['tau'], self.uc['trev'],
                                   self.uc_q, self.uc_g, self.uc_X, reinvert=True)
        dev, ref, n = rm.check_symmetries()
        if self.verbose:
            print("[remap] symmetry check: %d comparisons, max deviation %.3e (max |X| = %.3e)" % (n, dev, ref))
        return dev, ref, n

    def remap(self):
        """Compute the remapped screening for all the supercell q-points"""
        nq, ng = len(self.sc_q), len(self.sc_g)
        shape = (nq, ng, ng) if self.nw == 1 else (self.nw, nq, ng, ng)
        self.X = np.zeros(shape, dtype=self.uc_X.dtype)
        self.status = np.zeros((nq, ng), dtype=np.int8)
        engine = self._get_engine()
        for iq, q in enumerate(self.sc_q):
            xq, self.status[iq] = engine.remap_q(q, self.sc_g)
            if self.nw == 1: self.X[iq] = xq
            else:            self.X[:, iq] = xq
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
            print("           Use NGsBlk <= %d RL in the supercell calculation or enlarge it in the unit-cell calculation." % self.ng_ok)
            # same information as NGsBlkXs in Ry: the first non-remapped vector has kinetic energy |G|^2 [Ry]
            ry = (2.*np.pi*np.linalg.norm(self.sc_g[self.ng_ok]))**2
            print("           (i.e. NGsBlkXs < %.2f Ry: the first non-remapped G-vector has |G|^2 = %.2f Ry)" % (ry, ry))
        if n1:
            print("           Missing classes: use a unit-cell q-grid commensurate with the supercell one.")

    # ------------------------------------------------------------------
    def reference(self, path=None):
        """Screening of a reference supercell database with the same layout: (nq,ng,ng) or (nw,nq,ng,ng)"""
        path = path or self.sc_em1s
        frag = [_read_fragment(path, self.name, iq+1)[0] for iq in range(len(self.sc_q))]
        X = np.array(frag)
        return X[:, 0] if self.nw == 1 else np.transpose(X, (1, 0, 2, 3))

    def compare(self, sc_em1s=None):
        """
        Compare with an existing supercell database (reference calculation, same q and G list).
        Returns max |X_remapped - X_reference| on the remapped elements.
        """
        if self.X is None: self.remap()
        ref = self.reference(sc_em1s)
        if ref.shape != self.X.shape: raise ValueError("Different shapes: %s vs %s" % (ref.shape, self.X.shape))
        m = (self.status == 0)
        mask = m[:, :, None] & m[:, None, :]
        d = np.abs(self.X - ref)
        if self.nw > 1: d = d.max(axis=0)
        d = d[mask]
        return d.max() if d.size else 0.

    # ------------------------------------------------------------------
    def write(self, path):
        """
        Write the remapped ndb.em1s (ndb.pp) and its fragments in the folder path.

        The supercell database is used as a template (header, serial number, layout);
        only the X_Q_n variables are replaced.
        """
        if self.X is None: self.remap()
        name = self.name
        src = self.sc_em1s
        nq = len(self.sc_q)
        frag = lambda d, i: os.path.join(d, "%s_fragment_%d" % (name, i+1))
        for iq in range(nq):
            if not os.path.isfile(frag(src, iq)):
                raise FileNotFoundError("Template fragment %s not found: the supercell %s must be complete "
                                        "(header + one fragment per q-point)." % (frag(src, iq), name))
        if os.path.abspath(path) == os.path.abspath(src):
            raise ValueError("Output folder must differ from the supercell template folder.")
        if os.path.isdir(path): shutil.rmtree(path)
        os.makedirs(path)
        shutil.copyfile(os.path.join(src, name), os.path.join(path, name))
        ng = len(self.sc_g)
        for iq in range(nq):
            shutil.copyfile(frag(src, iq), frag(path, iq))
            with Dataset(frag(path, iq), 'r+') as db:
                var = db.variables['X_Q_%d' % (iq+1)]
                if var.shape != (self.nw, ng, ng, 2):
                    raise ValueError("Unexpected layout %s of X_Q_%d (expected %s)" % (str(var.shape), iq+1, str((self.nw, ng, ng, 2))))
                # the file stores the transpose of the matrix read by YamboStaticScreeningDB
                Xq = self.X[iq][None] if self.nw == 1 else self.X[:, iq]
                Xt = np.transpose(Xq, (0, 2, 1))
                var[:, :, :, 0] = Xt.real
                var[:, :, :, 1] = Xt.imag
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
    ap.add_argument('--name', default=None, help="ndb.em1s or ndb.pp (default: automatic)")
    ap.add_argument('--allow-cutoff', action='store_true', help="accept a Coulomb cutoff (only if identical in both cells)")
    ap.add_argument('--reinvert', action='store_true', help="remap eps and invert again in the supercell RL block")
    ap.add_argument('--check', action='store_true', help="check the consistency of the unit-cell symmetries")
    a = ap.parse_args(argv)
    rm = YamboEm1sRemap(a.uc_save, a.uc_em1s, a.sc_save, a.sc_em1s, em1s_name=a.name, allow_cutoff=a.allow_cutoff, reinvert=a.reinvert)
    if a.check: rm.check_symmetries()
    rm.remap()
    rm.write(a.output)


if __name__ == '__main__':
    main()
