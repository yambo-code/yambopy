import sys
import numpy as np
from yambopy.em1s.em1s_remap import YamboEm1sRemap

run = sys.argv[1] if len(sys.argv) > 1 else 'run'
for name, save in (('wurtzite BN (screw c/2, TR)', run + '/wbn/wbn.save/'), ('B helix (screw c/3, TR, metal)', run + '/helix/hx.save/')):
    print("===", name)
    for expand in ('rotate', 'internal'):
        rm = YamboEm1sRemap(save + 'SAVE', save + 'em1s_uc', save + 'FixSymm/SAVE', save + 'FixSymm/fix', verbose=False, expand=expand)
        rm.remap()
        print("  expand=%-8s max|X - X_lumen_pp| = %.1e   (%d operations, %d with TR, %d with fractional translation)"
              % (expand, np.abs(rm.X - rm.reference()).max(), len(rm.uc['sym']), rm.uc['trev'].sum(), rm.uc['frac'].sum()))
    print("  symmetry check on eps: %.1e (max |X| %.1e)" % rm.check_symmetries()[:2])
    bad = YamboEm1sRemap(save + 'SAVE', save + 'em1s_uc', save + 'FixSymm/SAVE', save + 'FixSymm/fix', verbose=False,
                         trans_sign=+1., expand='internal')
    bad.remap()
    print("  opposite sign of the translations: max|X - X_lumen_pp| = %.1e, symmetry check %.1e" %
          (np.abs(bad.X - bad.reference()).max(), bad.check_symmetries()[0]))
