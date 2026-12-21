#
# Self-contained validation of the remapping, no Yambo data needed.
#
# An analytic kernel with the full (non-symmorphic) space-group symmetry of diamond, K(p,p'), is used as
# "screening". It is tabulated in the IBZ of the unit cell, remapped to several supercells (including
# q-points different from Gamma) and compared with the kernel evaluated directly in the supercell.
# The same code is run as a test by `pytest yambopy/tests/test_em1s_remap.py`.
#
import numpy as np
from yambopy.tests.test_em1s_remap import run_case, SC_MATRICES

print("%-18s %-7s %10s %10s %s" % ('crystal', 'cell', 'n(g,q)', 'max error', '(status: 0 ok, 1 Q missing, 2 outside UC G-list)'))
for kind in ['zincblende_trev', 'diamond', 'diamond_trev_full']:
    for name, M in SC_MATRICES.items():
        err, nmap, status, X = run_case(kind, name)
        print("%-18s %-7s %10d %10.2e %s" % (kind, name, nmap, err, np.bincount(status.ravel(), minlength=3)))
