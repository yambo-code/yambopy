#
# Remap the static screening (ndb.em1s) of a unit cell onto a supercell.
#
# Usage (edit the four paths, or pass them on the command line):
#
#   python remap_em1s.py UC/SAVE UC/em1s SC/SAVE SC/em1s_template SC/em1s_remapped
#
# UC/SAVE          ns.db1 of the unit cell (the one used to compute the em1s: same symmetries!)
# UC/em1s          folder with ndb.em1s and ndb.em1s_fragment_* of the unit cell (IBZ or full BZ)
# SC/SAVE          ns.db1 of the supercell
# SC/em1s_template folder with ndb.em1s + fragments of a (cheap) supercell run: only q-points, G-vectors
#                  and the database layout are used, its X values are overwritten
# SC/em1s_remapped output folder (is removed and recreated)
#
import sys
from yambopy.em1s.em1s_remap import YamboEm1sRemap

if len(sys.argv) == 6:
    uc_save, uc_em1s, sc_save, sc_em1s, out = sys.argv[1:]
else:
    uc_save, uc_em1s = 'uc/SAVE', 'uc/em1s'
    sc_save, sc_em1s = 'sc/SAVE', 'sc/em1s_template'
    out = 'sc/em1s_remapped'

rm = YamboEm1sRemap(uc_save=uc_save, uc_em1s=uc_em1s, sc_save=sc_save, sc_em1s=sc_em1s)

# optional: verify that the symmetry operations (and fractional translations) read from the ns.db1 are
# consistent with the IBZ screening (deviation should be ~ numerical noise of the database, ~1e-7)
rm.check_symmetries()

# build X_{g,g'}(q) of the supercell for all its q-points and print a report of what could be remapped
X = rm.remap()

# write ndb.em1s + ndb.em1s_fragment_* ready to be used by the supercell yambo run
rm.write(out)

# optional: if the supercell em1s template contains a *real* (converged) calculation, compare
# print("max |X_remapped - X_reference| =", rm.compare())
