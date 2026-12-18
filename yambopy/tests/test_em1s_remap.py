"""
Tests of the remapping of the static screening from a unit cell to a supercell.

The screening is replaced by an analytic model kernel with the full space-group
symmetry of a zincblende (symmorphic) or diamond (non-symmorphic) crystal

    K(p,p') = sum_a exp[-i (p-p').tau_a] h(p,p')      (0 unless p-p' is a UC reciprocal vector)

that can be evaluated exactly in any cell. The IBZ unit-cell screening is built from the
model, remapped to supercells with several q-points and compared with the model evaluated
directly in the supercell.
"""
import itertools
import os
import numpy as np
import pytest

from yambopy.lattice import rec_lat
from yambopy.em1s.em1s_remap import ScreeningRemapper, remap_static_screening

A0 = 10.0
LAT = A0/2*np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], dtype=float)


def td_group():
    ops = []
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product([1, -1], repeat=3):
            if np.prod(signs) != 1: continue
            m = np.zeros((3, 3))
            for i, p in enumerate(perm): m[i, p] = signs[i]
            ops.append(m)
    return np.array(ops)


def crystal(kind):
    """returns sym, tau, trev, atomic positions"""
    td = td_group()
    atoms = np.array([[0, 0, 0], [1, 1, 1]], dtype=float)*A0/4
    if kind == 'zincblende_trev':           # Td + time reversal (second half is -R)
        sym = np.concatenate([td, -td])
        tau = np.zeros((48, 3))
        trev = np.array([False]*24 + [True]*24)
    elif kind == 'diamond':                 # Oh with fractional translations
        sym = np.concatenate([td, -td])
        tau = np.concatenate([np.zeros((24, 3)), np.tile(atoms[1], (24, 1))])
        trev = np.zeros(48, dtype=bool)
    elif kind == 'diamond_trev_full':       # Oh (fractional translations) doubled with time reversal: 96 ops, -R for the second half
        sym0 = np.concatenate([td, -td])
        tau0 = np.concatenate([np.zeros((24, 3)), np.tile(atoms[1], (24, 1))])
        sym = np.concatenate([sym0, -sym0])
        tau = np.concatenate([tau0, tau0])
        trev = np.array([False]*48 + [True]*48)
    else:
        raise ValueError(kind)
    return sym, tau, trev, atoms


def model(p, pp, atoms, rlat):
    """exact kernel between absolute momenta p (n,3) and pp (m,3), cartesian units (no 2pi)"""
    s = 3.0
    n2 = lambda x: (2*np.pi)**2*np.sum(x**2, axis=1)
    # symmetric under p<->p' and even, complex: the kernel is reciprocal K(p,p')=K(-p',-p) but NOT hermitian
    h = (np.exp(-s*n2(p))[:, None]*np.exp(-s*n2(pp))[None, :]
         * (1.0 + 0.7*(2*np.pi)**2*(p @ pp.T) + 0.2*(n2(p)[:, None] + n2(pp)[None, :]))
         * (1.0 + 0.3j*(n2(p)[:, None] + n2(pp)[None, :])))
    d = p[:, None, :] - pp[None, :, :]
    # d must be in the UC reciprocal lattice
    red = d @ np.linalg.inv(rlat.T).T
    inlat = np.abs(red - np.rint(red)).max(axis=-1) < 1e-6
    struct = sum(np.exp(-2j*np.pi*(d @ a)) for a in atoms)
    return np.where(inlat, h*struct, 0.0)


def make_uc(kind, N=6, gcut=2.6):
    sym, tau, trev, atoms = crystal(kind)
    rlat = rec_lat(LAT)
    # symmetric sphere of reciprocal vectors
    rng = range(-6, 7)
    gl = np.array([n for n in itertools.product(rng, repeat=3)])
    gcar = gl @ rlat
    keep = np.linalg.norm(gcar, axis=1) < gcut*np.linalg.norm(rlat[0])
    gcar = gcar[keep]
    order = np.argsort(np.linalg.norm(gcar, axis=1), kind='stable')
    gcar = gcar[order]
    # IBZ q-points of the N^3 Gamma-centred grid
    pts = np.array(list(itertools.product(range(N), repeat=3)))/N
    seen, ibz = set(), []
    for pt in pts:
        q = pt @ rlat
        if tuple(np.round(np.round(pt, 8) % 1.0, 6)) in seen: continue
        ibz.append(q)
        for R in sym:
            red = np.linalg.solve(rlat.T, R @ q)
            seen.add(tuple(np.round(np.round(red, 8) % 1.0, 6)))
    ibz = np.array(ibz)
    X = np.array([model(q + gcar, q + gcar, atoms, rlat) for q in ibz])
    return dict(sym=sym, tau=tau, trev=trev, atoms=atoms, g=gcar, q=ibz, X=X, rlat=rlat)


SC_MATRICES = {
    'diag2':  np.diag([2, 1, 1]),
    'skew2':  np.array([[1, 1, 0], [-1, 1, 0], [0, 0, 1]]),
    'diag3':  np.diag([1, 1, 3]),
}


def run_case(kind, mname, nq=6, seed=0, N=6):
    uc = make_uc(kind, N=N)
    M = SC_MATRICES[mname]
    lat_sc = M @ LAT
    rlat_sc = rec_lat(lat_sc)
    rng = np.random.default_rng(seed)
    # supercell g-list: small sphere of the SC reciprocal lattice
    gl = np.array(list(itertools.product(range(-5, 6), repeat=3)))
    gsc = gl @ rlat_sc
    gsc = gsc[np.linalg.norm(gsc, axis=1) < 1.3*np.linalg.norm(uc['rlat'][0])]
    gsc = gsc[np.argsort(np.linalg.norm(gsc, axis=1), kind='stable')]
    # supercell q-points: any point of the (finer) UC grid, Gamma and "kappa" points included
    qred = rng.integers(0, N, size=(nq, 3))/N
    qred[0] = 0.
    qsc = qred @ uc['rlat']
    Xsc, status = remap_static_screening(LAT, uc['sym'], uc['tau'], uc['trev'], uc['q'], uc['g'], uc['X'], qsc, gsc)
    err = 0.
    nmap = 0
    for iq, q in enumerate(qsc):
        P = q + gsc
        exact = model(P, P, uc['atoms'], uc['rlat'])
        ok = status[iq] == 0
        m = ok[:, None] & ok[None, :]
        err = max(err, np.abs(Xsc[iq] - exact)[m].max())
        nmap += ok.sum()
        # the elements that were not remapped are zero
        assert np.all(Xsc[iq][~m] == 0)
    return err, nmap, status, Xsc


@pytest.mark.parametrize('kind', ['zincblende_trev', 'diamond', 'diamond_trev_full'])
@pytest.mark.parametrize('mname', ['diag2', 'skew2', 'diag3'])
def test_remap_matches_model(kind, mname):
    err, nmap, status, X = run_case(kind, mname)
    assert (status != 1).all(), "all the Q classes must be in the unit-cell grid"
    assert nmap > 150, "too few elements remapped"
    assert err < 1e-12


def test_diamond_requires_fractional_translations():
    """Dropping the fractional translations must break the diamond remapping (the test has teeth)"""
    uc = make_uc('diamond')
    gl = np.array(list(itertools.product(range(-4, 5), repeat=3)))
    rlat_sc = rec_lat(np.diag([2, 1, 1]) @ LAT)
    gsc = gl @ rlat_sc
    gsc = gsc[np.linalg.norm(gsc, axis=1) < 1.0*np.linalg.norm(uc['rlat'][0])]
    qsc = (np.array([[1, 0, 0]])/6.) @ uc['rlat']
    X1, s1 = remap_static_screening(LAT, uc['sym'], uc['tau'], uc['trev'], uc['q'], uc['g'], uc['X'], qsc, gsc)
    X0, s0 = remap_static_screening(LAT, uc['sym'], 0*uc['tau'], uc['trev'], uc['q'], uc['g'], uc['X'], qsc, gsc)
    assert (s1 == 0).any() and np.abs(X1 - X0).max() > 1e-3


def test_symmetry_consistency_check():
    uc = make_uc('diamond')
    rm = ScreeningRemapper(LAT, uc['sym'], uc['tau'], uc['trev'], uc['q'], uc['g'], uc['X'])
    dev, ref, n = rm.check_symmetries()
    assert n > 0 and dev < 1e-12
    # a wrong translation must be detected
    rm_bad = ScreeningRemapper(LAT, uc['sym'], 0*uc['tau'], uc['trev'], uc['q'], uc['g'], uc['X'])
    dev, ref, n = rm_bad.check_symmetries()
    assert dev > 1e-3


def test_missing_class_is_flagged():
    """a q-point not commensurate with the unit-cell grid is reported, not silently remapped"""
    uc = make_uc('zincblende_trev')
    gsc = np.zeros((1, 3))
    qsc = np.array([[1/8., 0, 0]]) @ uc['rlat']
    X, status = remap_static_screening(LAT, uc['sym'], uc['tau'], uc['trev'], uc['q'], uc['g'], uc['X'], qsc, gsc)
    assert status[0, 0] == 1 and X[0, 0, 0] == 0


# ---------------------------------------------------------------------------
# real Yambo data (skipped when not available)
# ---------------------------------------------------------------------------
SI = '/home/attacc/SOFTWARE/lumen-tests/TESTS/MAIN/Si_bulk/RT/ROBOT_Nr_5'
SI_SAVE = os.path.join(SI, 'SAVE')
SI_EM1S = os.path.join(SI, '03_coll_SEX-serial-mixed-precision')


@pytest.mark.skipif(not os.path.isfile(os.path.join(SI_EM1S, 'ndb.em1s_fragment_3')), reason="Si test data not available")
def test_identity_remap_and_roundtrip(tmp_path):
    from yambopy.em1s.em1s_remap import YamboEm1sRemap
    from yambopy.dbs.em1sdb import YamboStaticScreeningDB
    rm = YamboEm1sRemap(SI_SAVE, SI_EM1S, SI_SAVE, SI_EM1S, verbose=False)
    X = rm.remap()
    assert (rm.status == 0).all() and rm.ng_ok == X.shape[1]
    ref = YamboStaticScreeningDB(save=SI_SAVE, em1s=SI_EM1S)
    np.testing.assert_allclose(X, ref.X, atol=1e-7)
    out = str(tmp_path/'out')
    rm.write(out)
    new = YamboStaticScreeningDB(save=SI_SAVE, em1s=out)
    np.testing.assert_allclose(new.X, ref.X, atol=1e-7)
    assert rm.compare() < 1e-7


@pytest.mark.skipif(not os.path.isfile(os.path.join(SI_EM1S, 'ndb.em1s_fragment_3')), reason="Si test data not available")
def test_real_data_symmetry_consistency():
    from yambopy.em1s.em1s_remap import YamboEm1sRemap
    rm = YamboEm1sRemap(SI_SAVE, SI_EM1S, SI_SAVE, SI_EM1S, verbose=False)
    dev, ref, n = rm.check_symmetries()
    if n:
        assert dev < 1e-4*max(ref, 1e-12) + 1e-6


# ---------------------------------------------------------------------------
# plasmon-pole screening: several frequencies, same transformation
# ---------------------------------------------------------------------------
def test_multifrequency_remap():
    """X with a frequency axis (e.g. omega=0 and omega=i ppaE of ndb.pp) is remapped frequency by frequency"""
    uc = make_uc('diamond')
    X2 = np.array([uc['X'], 0.37*uc['X']**2 + 0.1j*uc['X']])     # (2,nq,ng,ng)
    rlat_sc = rec_lat(SC_MATRICES['skew2'] @ LAT)
    gl = np.array(list(itertools.product(range(-4, 5), repeat=3)))
    gsc = gl @ rlat_sc
    gsc = gsc[np.linalg.norm(gsc, axis=1) < 1.3*np.linalg.norm(uc['rlat'][0])]
    qsc = (np.array([[0, 0, 0], [1, 0, 0], [2, 3, 5]])/6.) @ uc['rlat']
    X, st = remap_static_screening(LAT, uc['sym'], uc['tau'], uc['trev'], uc['q'], uc['g'], X2, qsc, gsc)
    assert X.shape == (2, 3, len(gsc), len(gsc))
    for w in range(2):
        Xw, stw = remap_static_screening(LAT, uc['sym'], uc['tau'], uc['trev'], uc['q'], uc['g'], X2[w], qsc, gsc)
        np.testing.assert_array_equal(X[w], Xw)
    # the first frequency is the model itself
    for iq, q in enumerate(qsc):
        P = q + gsc
        ok = st[iq] == 0
        m = ok[:, None] & ok[None, :]
        assert np.abs(X[0, iq] - model(P, P, uc['atoms'], uc['rlat']))[m].max() < 1e-12


PP = '/home/attacc/SCRATCH/TEST_DIPOLES/hBN_2D.save/SAVE'


@pytest.mark.skipif(not os.path.isfile(os.path.join(PP, 'ndb.pp_fragment_19')), reason="hBN ndb.pp test data not available")
def test_pp_identity_remap_and_roundtrip(tmp_path):
    from yambopy.em1s.em1s_remap import YamboEm1sRemap
    from yambopy.dbs.em1sdb import YamboStaticScreeningDB
    rm = YamboEm1sRemap(PP, PP, PP, PP, verbose=False)      # box z cutoff, same in "both" cells (accepted with a warning)
    assert rm.name == 'ndb.pp' and rm.nw == 2
    X = rm.remap()
    assert (rm.status == 0).all()
    assert rm.compare() < 1e-7
    # the static part agrees with the existing reader
    ref = YamboStaticScreeningDB(save=PP, em1s=PP)
    np.testing.assert_allclose(X[0], ref.X, atol=1e-7)
    out = str(tmp_path/'pp')
    rm.write(out)
    assert rm.compare(out) < 1e-7
    new = YamboStaticScreeningDB(save=PP, em1s=out)
    np.testing.assert_allclose(new.X, ref.X, atol=1e-7)
    with pytest.raises(NotImplementedError):
        YamboEm1sRemap(PP, PP, PP, PP, allow_cutoff=False, verbose=False)      # cutoffs can be refused
    with pytest.warns(UserWarning, match="Coulomb cutoff"):
        YamboEm1sRemap(PP, PP, PP, PP, verbose=False)                           # accepted by default, with a warning


@pytest.mark.skipif(not os.path.isfile(os.path.join(PP, 'ndb.pp_fragment_19')), reason="hBN ndb.pp test data not available")
def test_pp_symmetry_consistency():
    from yambopy.em1s.em1s_remap import YamboEm1sRemap
    rm = YamboEm1sRemap(PP, PP, PP, PP, allow_cutoff=True, verbose=False)
    dev, ref, n = rm.check_symmetries()
    assert n > 0
    # 1e-3 is the symmetry noise of this 2D database; a wrong time-reversal rule (complex conjugate
    # instead of the reciprocity relation) gives O(1) deviations, 2.4 for this data
    assert dev < 5e-3*ref


# ---------------------------------------------------------------------------
# comparison with the rotation done by lumen_pp (fixsyms + RmAllSymm), data generated with
# tutorial/em1s_remapping/si_test/run_si_test.sh (QE + Lumen), skipped when not available
# ---------------------------------------------------------------------------
LUMEN_RUNS = [
    ('/home/attacc/SCRATCH/remap_test/uc/si.save', 'em1s_uc_nb100', True),     # Td + time reversal
    ('/home/attacc/SCRATCH/remap_test/ucns/si.save', 'em1s', True),            # Oh with fractional translations
    ('/home/attacc/SCRATCH/remap_test2/uc/bn.save', 'em1s_uc_b18', False),     # hBN bulk, translation c/2: sign irrelevant
    ('/home/attacc/SCRATCH/remap_test4/uc/gaas.save', 'em1s_uc', False),       # GaAs with spin-orbit coupling
    ('/home/attacc/SCRATCH/remap_test5/uc/wbn.save', 'em1s_uc', False),        # wurtzite BN: screw axis + TR, no inversion
    ('/home/attacc/SCRATCH/remap_test5/helix/hx.save', 'em1s_uc', True),       # 3_1 helix (translation c/3) + TR, no inversion
]


@pytest.mark.parametrize('base,em1s,sign_matters', LUMEN_RUNS)
def test_matches_lumen_pp_rotation(base, em1s, sign_matters):
    from yambopy.em1s.em1s_remap import YamboEm1sRemap
    if not os.path.isfile(os.path.join(base, 'FixSymm', 'fix', 'ndb.em1s')):
        pytest.skip("lumen_pp reference data not available")
    rm = YamboEm1sRemap(base + '/SAVE', os.path.join(base, em1s), base + '/FixSymm/SAVE', base + '/FixSymm/fix', verbose=False)
    X = rm.remap()
    assert (rm.status == 0).all()
    ref = rm.reference()
    tol = 1e-3 if 'hx.save' in base else 1e-4                                 # the helix is a metal: ill-conditioned X, single precision
    assert np.abs(X - ref).max() < tol
    rm = YamboEm1sRemap(base + '/SAVE', os.path.join(base, em1s), base + '/FixSymm/SAVE', base + '/FixSymm/fix', verbose=False)
    dev, ref, n = rm.check_symmetries()
    assert n > 0 and dev < 1e-3*ref
    if rm.uc['nonsym'] and sign_matters:
        # the wrong sign of the translations must fail the check and the comparison
        bad = YamboEm1sRemap(base + '/SAVE', os.path.join(base, em1s), base + '/FixSymm/SAVE', base + '/FixSymm/fix',
                             verbose=False, trans_sign=+1.)
        bad.remap()
        assert np.abs(bad.X - bad.reference()).max() > 1e-2
        assert bad.check_symmetries()[0] > 1e-2*ref


def test_reinvert_reproduces_block_inversion():
    """with reinvert=True the result is inv(eps restricted to the supercell block) - 1, with eps known exactly"""
    uc = make_uc('diamond')
    rlat = uc['rlat']
    # model dielectric matrix eps = 1 + 0.3 K (invertible), same symmetry as K; X_uc = eps^-1 - 1 on the UC blocks
    E = lambda p, pp: np.eye(len(p), len(pp)) * (np.linalg.norm(p[:, None] - pp[None], axis=-1) < 1e-9) + 0.3*model(p, pp, uc['atoms'], rlat)
    Xuc = np.array([np.linalg.inv(E(q + uc['g'], q + uc['g'])) - np.eye(len(uc['g'])) for q in uc['q']])
    rlat_sc = rec_lat(SC_MATRICES['diag2'] @ LAT)
    gl = np.array(list(itertools.product(range(-4, 5), repeat=3)))
    gsc = gl @ rlat_sc
    gsc = gsc[np.linalg.norm(gsc, axis=1) < 1.2*np.linalg.norm(rlat[0])]
    qsc = (np.array([[1, 2, 3], [0, 0, 0], [3, 0, 1]])/6.) @ rlat
    X, st = remap_static_screening(LAT, uc['sym'], uc['tau'], uc['trev'], uc['q'], uc['g'], Xuc, qsc, gsc, reinvert=True)
    assert (st == 0).sum() > 50
    from yambopy.em1s.em1s_remap import _class_keys
    for iq, q in enumerate(qsc):
        P = q + gsc
        keys = _class_keys(P @ np.linalg.inv(rlat.T).T)
        for k in np.unique(keys):
            sel = np.nonzero((keys == k) & (st[iq] == 0))[0]
            if len(sel) == 0: continue
            expect = np.linalg.inv(E(P[sel], P[sel])) - np.eye(len(sel))
            assert np.abs(X[iq][np.ix_(sel, sel)] - expect).max() < 1e-10


def test_pp_matches_lumen_pp_rotation():
    from yambopy.em1s.em1s_remap import YamboEm1sRemap
    base = '/home/attacc/SCRATCH/remap_test/uc'
    if not os.path.isfile(base + '/ppfix/FixSymm/fixpp/ndb.pp_fragment_64'):
        pytest.skip("lumen_pp ndb.pp reference data not available")
    rm = YamboEm1sRemap(base + '/si.save/SAVE', base + '/ppfix/pp_uc', base + '/ppfix/FixSymm/SAVE',
                        base + '/ppfix/FixSymm/fixpp', verbose=False)
    assert rm.name == 'ndb.pp' and rm.nw == 2
    X = rm.remap()
    assert np.abs(X - rm.reference()).max() < 1e-4


# ---------------------------------------------------------------------------
# em1s_rotate: the databases written must have the same layout as the ones of Yambo (X(G1,G2) not X(G2,G1)),
# compared with the full-BZ screening of lumen_pp (RmAllSymm). Data: tutorial scripts (Si Td+TR, hBN without inversion)
# ---------------------------------------------------------------------------
_S1, _S3, _S4 = ('/home/attacc/SCRATCH/remap_test/uc', '/home/attacc/SCRATCH/remap_test3', '/home/attacc/SCRATCH/remap_test4')
ROTATE_RUNS = [   # (SAVE, folder with the database, SAVE of lumen_pp, folder of lumen_pp, name)
    (_S1 + '/si.save/SAVE', _S1 + '/si.save/em1s_uc_nb100', _S1 + '/si.save/FixSymm/SAVE', _S1 + '/si.save/FixSymm/fix', 'ndb.em1s'),
    (_S3 + '/bn.save/SAVE', _S3 + '/bn.save/em1s_uc', _S3 + '/bn.save/FixSymm/SAVE', _S3 + '/bn.save/FixSymm/fix', 'ndb.em1s'),
    (_S4 + '/uc/gaas.save/SAVE', _S4 + '/uc/gaas.save/em1s_uc', _S4 + '/uc/gaas.save/FixSymm/SAVE', _S4 + '/uc/gaas.save/FixSymm/fix', 'ndb.em1s'),
    # non-symmorphic crystals (fractional translations)
    ('/home/attacc/SCRATCH/remap_test/ucns/si.save/SAVE', '/home/attacc/SCRATCH/remap_test/ucns/si.save/em1s',
     '/home/attacc/SCRATCH/remap_test/ucns/si.save/FixSymm/SAVE', '/home/attacc/SCRATCH/remap_test/ucns/si.save/FixSymm/fix', 'ndb.em1s'),
    ('/home/attacc/SCRATCH/remap_test2/uc/bn.save/SAVE', '/home/attacc/SCRATCH/remap_test2/uc/bn.save/em1s_uc_b18',
     '/home/attacc/SCRATCH/remap_test2/uc/bn.save/FixSymm/SAVE', '/home/attacc/SCRATCH/remap_test2/uc/bn.save/FixSymm/fix', 'ndb.em1s'),
    ('/home/attacc/SCRATCH/remap_test5/uc/wbn.save/SAVE', '/home/attacc/SCRATCH/remap_test5/uc/wbn.save/em1s_uc',
     '/home/attacc/SCRATCH/remap_test5/uc/wbn.save/FixSymm/SAVE', '/home/attacc/SCRATCH/remap_test5/uc/wbn.save/FixSymm/fix', 'ndb.em1s'),
    ('/home/attacc/SCRATCH/remap_test5/helix/hx.save/SAVE', '/home/attacc/SCRATCH/remap_test5/helix/hx.save/em1s_uc',
     '/home/attacc/SCRATCH/remap_test5/helix/hx.save/FixSymm/SAVE', '/home/attacc/SCRATCH/remap_test5/helix/hx.save/FixSymm/fix', 'ndb.em1s'),
    (_S1 + '/si.save/SAVE', _S1 + '/ppfix/pp_uc', _S1 + '/ppfix/FixSymm/SAVE', _S1 + '/ppfix/FixSymm/fixpp', 'ndb.pp'),
    (_S4 + '/uc/gaas.save/SAVE', _S4 + '/uc/gaas.save/pp_uc', _S4 + '/uc/ppfix/FixSymm/SAVE', _S4 + '/uc/ppfix/FixSymm/fixpp', 'ndb.pp'),
]


@pytest.mark.parametrize('save,em1s,fsave,fdb,name', ROTATE_RUNS)
def test_em1s_rotate_writes_yambo_layout(save, em1s, fsave, fdb, name, tmp_path):
    from netCDF4 import Dataset
    from yambopy.dbs.em1sdb import YamboStaticScreeningDB
    from yambopy.em1s.em1s_rotate import YamboEm1sRotate
    if not os.path.isfile(os.path.join(fdb, name)):
        pytest.skip("lumen_pp reference data not available")
    y = YamboStaticScreeningDB(save=save, em1s=em1s)
    out = str(tmp_path / 'rot')
    r = YamboEm1sRotate(y, save_path=save, path_output_DBs=out)
    assert r.Xw.shape[0] == (2 if name == 'ndb.pp' else 1)
    f = YamboStaticScreeningDB(save=fsave, em1s=fdb)
    qb = np.array(f.car_qpoints)
    raw = lambda p, n: np.array(Dataset(p + '/%s_fragment_%d' % (name, n))['X_Q_%d' % n][:])
    dev = devT = 0.
    for i, q in enumerate(np.array(r.qpoints)):
        j = np.linalg.norm(qb - q, axis=1).argmin()
        ref = raw(fdb, j + 1)
        assert np.abs(r.X[i] - f.X[j]).max() < 2e-3                    # in memory (reader convention)
        dev = max(dev, np.abs(raw(out, i + 1) - ref).max())            # as written on disk, all the frequencies
        devT = max(devT, np.abs(raw(out, i + 1) - np.swapaxes(ref, 1, 2)).max())
    assert dev < 2e-3 and devT > 10*dev


def test_saveDBS_roundtrip(tmp_path):
    """YamboStaticScreeningDB.saveDBS writes the layout that its own reader (and yambo) expects"""
    from yambopy.dbs.em1sdb import YamboStaticScreeningDB
    base = _S1 + '/si.save'
    if not os.path.isdir(base + '/em1s_uc_nb100'): pytest.skip("data not available")
    y = YamboStaticScreeningDB(save=base + '/SAVE', em1s=base + '/em1s_uc_nb100')
    y.X = y.X.copy()
    y.X[3] = y.X[3].T                                # make sure that a transposition error is visible
    y.saveDBS(str(tmp_path / 'out'))
    z = YamboStaticScreeningDB(save=base + '/SAVE', em1s=str(tmp_path / 'out'))
    assert np.abs(z.X - y.X).max() == 0.


def test_cutoff_axis_check():
    """a cutoff along z requires the same periodicity along z in the supercell"""
    from yambopy.em1s.em1s_remap import YamboEm1sRemap
    lat = np.diag([4., 4., 20.])
    rm = YamboEm1sRemap.__new__(YamboEm1sRemap)
    rm.uc = dict(rlat=rec_lat(lat))
    rm.sc = dict(rlat=rec_lat(np.diag([8., 4., 20.])))            # in-plane supercell: fine
    rm._check_cutoff_axis('box z 20.000')
    rm.sc = dict(rlat=rec_lat(np.diag([4., 4., 40.])))            # extended along the non-periodic axis
    with pytest.raises(ValueError):
        rm._check_cutoff_axis('box z 20.000')
    rm._check_cutoff_axis('none')                                  # nothing to check (not reached for 'none')
