#
# Compare the remapped screening of the Si test (run_si_test.sh) with
#   (a) lumen_pp.x -y (RmAllSymm): independent rotation of the unit-cell screening to the full BZ
#   (b) a direct supercell calculation
#
import sys
import numpy as np
from yambopy.em1s.em1s_remap import YamboEm1sRemap

run = sys.argv[1] if len(sys.argv) > 1 else 'run'
uc, sc = run + '/uc/si.save/', run + '/sc/si.save/'

print("=== (a) unit cell -> unit cell without symmetries, versus lumen_pp ===")
rm = YamboEm1sRemap(uc + 'SAVE', uc + 'em1s_uc', uc + 'FixSymm/SAVE', uc + 'FixSymm/fix')
rm.check_symmetries()
rm.remap()
print("max |X_remap - X_lumen_pp| = %.2e" % np.abs(rm.X - rm.reference()).max())

print("\n=== (a') plasmon-pole ndb.pp (omega=0 and omega=i ppaE): unit cell -> unit cell without symmetries, versus lumen_pp ===")
up = run + '/uc/ppfix/'
rm = YamboEm1sRemap(uc + 'SAVE', uc + 'pp_uc', up + 'FixSymm/SAVE', up + 'FixSymm/fixpp', verbose=False)
rm.remap()
print("max |X_remap - X_lumen_pp| = %.2e (omega=0), %.2e (omega=i ppaE)" % tuple(np.abs(rm.X[w] - rm.reference()[w]).max() for w in range(2)))

print("\n=== (b) unit cell -> supercell, versus direct supercell calculation ===")
for reinvert in (False, True):
    rm = YamboEm1sRemap(uc + 'SAVE', uc + 'em1s_uc', sc + 'SAVE', sc + 'em1s_sc', reinvert=reinvert, verbose=False)
    rm.remap()
    d = np.abs(rm.X - rm.reference())
    print("reinvert=%-5s max|dX| = %.1e (Gamma: %.1e)   per q: %s" % (reinvert, d.max(), d[0].max(), np.round(d.max(axis=(1, 2)), 4)))
