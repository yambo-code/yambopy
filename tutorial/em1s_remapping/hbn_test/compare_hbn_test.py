#
# Compare the remapped screening of the hBN test (run_hbn_test.sh) with
#   (a) lumen_pp.x (RmAllSymm), the independent rotation of the unit-cell em1s to the full BZ
#   (b) the direct supercell calculation
#
import sys
import numpy as np
from yambopy.em1s.em1s_remap import YamboEm1sRemap

run = sys.argv[1] if len(sys.argv) > 1 else 'run'
uc, sc = run + '/uc/bn.save/', run + '/sc/bn.save/'

print("=== (a) unit cell -> unit cell without symmetries (12 fractional translations), versus lumen_pp ===")
rm = YamboEm1sRemap(uc + 'SAVE', uc + 'em1s_uc', uc + 'FixSymm/SAVE', uc + 'FixSymm/fix', verbose=False)
rm.remap()
print("max |X_remap - X_lumen_pp| = %.2e   symmetry check: %s" % (np.abs(rm.X - rm.reference()).max(), rm.check_symmetries()[:1]))

print("\n=== (b) unit cell -> supercell, versus direct supercell calculation ===")
for reinvert in (False, True):
    rm = YamboEm1sRemap(uc + 'SAVE', uc + 'em1s_uc', sc + 'SAVE', sc + 'em1s_sc', reinvert=reinvert, verbose=False)
    rm.remap()
    ok = rm.status == 0                       # G-vectors that the unit cell database contains
    m = ok[:, :, None] & ok[:, None, :]
    d = np.abs(rm.X - rm.reference()) * m
    print("reinvert=%-5s max|dX| = %.1e   per q: %s" % (reinvert, d.max(), np.round(d.max(axis=(1, 2)), 4)))
    if reinvert:
        ref = rm.reference()
        from yambopy.em1s.em1s_remap import _class_keys
        cross = 0.
        for iq in range(1, len(ref)):
            k = _class_keys(rm.remapper.to_red(rm.sc_q[iq] + rm.sc_g))
            cross = max(cross, np.abs(ref[iq] * (k[:, None] != k[None, :])).max())
        print("   the direct supercell calculation itself couples UC-inequivalent classes (should be 0): max |X| = %.1e" % cross)
