#
# Plot the macroscopic dielectric function eps_00(|q|) = [1/(1+X)]_00 of the unit cell and of the remapped
# supercell screening (and, optionally, of a reference supercell calculation).
#
#   python plot_remapped_em1s.py UC/SAVE UC/em1s SC/SAVE SC/em1s_remapped [SC/em1s_reference]
#
import sys
import numpy as np
import matplotlib.pyplot as plt
from yambopy.dbs.em1sdb import YamboStaticScreeningDB

uc_save, uc_em1s, sc_save, sc_rem = sys.argv[1:5]
sc_ref = sys.argv[5] if len(sys.argv) > 5 else None

fig, ax = plt.subplots(figsize=(6, 4))
for label, save, path, kw in [('unit cell (IBZ)', uc_save, uc_em1s, dict(marker='o', ls='-')),
                              ('supercell remapped', sc_save, sc_rem, dict(marker='x', ls='none', ms=9)),
                              ('supercell reference', sc_save, sc_ref, dict(marker='.', ls='none'))]:
    if path is None: continue
    y = YamboStaticScreeningDB(save=save, em1s=path)
    q, eps = y._getepsq()            # eps_00 as a function of |q|
    ax.plot(q, eps.real, label=label, **kw)
ax.set_xlabel('|q| (2π/alat units)'); ax.set_ylabel(r'$\epsilon_{00}(q,\omega=0)$')
ax.legend(); plt.tight_layout(); plt.savefig('eps_remapped.png', dpi=150); plt.show()
