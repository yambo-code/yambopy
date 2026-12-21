#
# Compare the remapped / rotated screening of the GaAs spin-orbit test (run_gaas_soc_test.sh) with
#   (a) lumen_pp.x (RmAllSymm): independent rotation of the unit-cell database to the full BZ
#   (b) the direct supercell calculation
#
import sys, shutil
import numpy as np
from netCDF4 import Dataset
from yambopy.em1s.em1s_remap import YamboEm1sRemap
from yambopy.dbs.em1sdb import YamboStaticScreeningDB
from yambopy.em1s.em1s_rotate import YamboEm1sRotate

run = sys.argv[1] if len(sys.argv) > 1 else 'run'
uc, sc, pp = run + '/uc/gaas.save/', run + '/sc/gaas.save/', run + '/uc/ppfix/'

print("=== (a) unit cell -> unit cell without symmetries (24 ops + TR, spin-orbit), versus lumen_pp ===")
for name, em, fsave, fdb in (('ndb.em1s', uc + 'em1s_uc', uc + 'FixSymm/SAVE', uc + 'FixSymm/fix'),
                             ('ndb.pp',   uc + 'pp_uc',   pp + 'FixSymm/SAVE', pp + 'FixSymm/fixpp')):
    rm = YamboEm1sRemap(uc + 'SAVE', em, fsave, fdb, verbose=False)
    rm.remap()
    print("YamboEm1sRemap %-8s max |X - X_lumen_pp| = %.1e   symmetry check: %.1e" % (name, np.abs(rm.X - rm.reference()).max(), rm.check_symmetries()[0]))
    # the same with the (older) YamboEm1sRotate, comparing the databases written on disk
    out = run + '/rotated_' + name[4:]
    shutil.rmtree(out, ignore_errors=True)
    y = YamboStaticScreeningDB(save=uc + 'SAVE', em1s=em)
    r = YamboEm1sRotate(y, save_path=uc + 'SAVE', path_output_DBs=out)
    f = YamboStaticScreeningDB(save=fsave, em1s=fdb)
    qb = np.array(f.car_qpoints)
    raw = lambda p, n: np.array(Dataset(p + '/%s_fragment_%d' % (name, n))['X_Q_%d' % n][:])
    dev = max(np.abs(raw(out, i + 1) - raw(fdb, np.linalg.norm(qb - q, axis=1).argmin() + 1)).max() for i, q in enumerate(np.array(r.qpoints)))
    print("YamboEm1sRotate %-8s max |X_Q_n(written) - X_Q_n(lumen_pp)| = %.1e" % (name, dev))

print("\n=== (b) unit cell -> supercell, versus direct supercell calculation ===")
for reinvert in (False, True):
    rm = YamboEm1sRemap(uc + 'SAVE', uc + 'em1s_uc', sc + 'SAVE', sc + 'em1s_sc', reinvert=reinvert, verbose=False)
    rm.remap()
    ok = rm.status == 0
    m = ok[:, :, None] & ok[:, None, :]
    d = np.abs(rm.X - rm.reference()) * m
    print("reinvert=%-5s max|dX| = %.1e   per q: %s" % (reinvert, d.max(), np.round(d.max(axis=(1, 2)), 4)))
