Tutorial
========

How to remap (fold) the static screening `ndb.em1s` of a unit cell onto a supercell, so that a supercell
GW/BSE calculation (defects, alloys, molecules on surfaces, ...) can use the screening of the pristine
crystal without recomputing the response function in the large cell.

- Examples are in: tutorial/em1s_remapping
- Yambopy code is at: yambopy/em1s/em1s_remap.py (class `YamboEm1sRemap`, core `ScreeningRemapper`)
- Tests: `pytest yambopy/tests/test_em1s_remap.py`

## The idea

The (inverse) dielectric function of the pristine crystal is invariant under the lattice translations of the
**unit cell**. Its matrix elements between normalised plane waves do not depend on which cell is used to
label them:

    X_UC(Q+G, Q+G')  =  X_SC(q+g, q+g')      if  q+g = Q+G  and  q+g' = Q+G'

(Q, G: unit-cell BZ point and reciprocal vector; q, g: supercell ones) and they vanish when
`g-g'` is not a unit-cell reciprocal vector. Since `q+g = Q+G` also the Coulomb factors `sqrt(v)` stored in
`ndb.em1s` are identical, so the stored matrix can be copied as it is.

For each supercell `q` and each `g` the code therefore (see `ScreeningRemapper.remap_q`)

1. computes the absolute momentum `p = q+g` and finds the unit-cell class `Q = p mod G_UC`;
2. rotates the IBZ screening of the unit cell to that `Q` (on the fly, using the symmetries of the unit-cell `ns.db1`);
3. copies the block `X_UC(Q)_{G,G'}` into `X_SC(q)_{g,g'}` for all the `g` of the same class and puts zero between
   different classes.

What you get is the screening of the pristine crystal written in the supercell basis, i.e. exactly what is
needed as the screened interaction `W` of a supercell calculation (the supercell ndb.em1s of a defect
calculation would additionally contain the effect of the defect, this is neglected).

### What is supported

- **Any supercell**: the supercell lattice must be `M * (unit-cell lattice)` with `M` an integer matrix (not
  necessarily diagonal). The check is done on the two `ns.db1` (same cartesian frame is required).
- **Any supercell q-point**, not only Gamma: the q-points are read from the supercell `ndb.em1s`, whatever
  they are (IBZ of the supercell, full BZ, folded "kappa" points of the supercell BZ ...). The only requirement
  is that the unit-cell q-grid contains the classes `Q = (q+g) mod G_UC` that are needed, i.e. the unit-cell
  q-grid is commensurate with the supercell q-grid (typically: the unit-cell grid has the same density as the
  folded supercell grid). Missing classes are reported (status 1) and left to zero.
- **Symmetries**: the unit-cell screening may be computed in the IBZ. The rotation matrices, the fractional
  translations and time reversal are read from `ns.db1` of the unit cell (Yambo / Lumen databases):
  - `X(Rp, Rp') = X(p, p')`  for symmorphic operations;
  - `X(Rp, Rp') = exp[-i (Rp-Rp').tau] X(p, p')` with fractional translation `tau` (non-symmorphic crystals);
  - `X(Rp, Rp') = exp[-i (Rp-Rp').tau] X(p', p)` for the operations that contain time reversal (`time_rev=1`,
    second half of the operations of the database, stored as `-R`). This is the reciprocity relation: the
    matrix stored by yambo is *not* hermitian, so the complex conjugate would be wrong (checked on a real
    database; it is the same relation used by `lumen_pp` when it rotates the screening after `ypp -y`).
  
  The supercell is never rotated: X is computed directly for every q-point listed in the supercell database,
  so the supercell may have lower symmetry than the unit cell (e.g. a defect).
- Magnetic symmetries (`mag_syms=1`) are **not** supported and raise an error. Coulomb cutoffs are refused
  unless you explicitly accept them with `allow_cutoff=True` (see below).

### The two cutoffs

The unit-cell database contains `G` up to `NGsBlkXs` (call it `Gmax_UC`). A supercell `g` is remapped only if
`G = q + g - Q` is inside that list. The report tells you how many leading supercell G-vectors (they are
sorted by shell) are exactly remapped for all q (`rm.ng_ok`): use at most that number of RL vectors
(`NGsBlkXs`) in the supercell calculation or enlarge `NGsBlkXs` in the unit-cell calculation. The elements that
could not be remapped are set to zero, i.e. `eps^-1 = 1` (no screening) for those components.

## Static screening and plasmon-pole screening

The code works both on `ndb.em1s` (static screening) and on the plasmon-pole database `ndb.pp`
(detected automatically if `ndb.em1s` is not in the folder, or forced with `em1s_name='ndb.pp'`).
`ndb.pp` stores the screening at two frequencies, `omega=0` and `omega=i*ppaE`, from which yambo builds
the plasmon-pole parameters when it reads the database. Both frequencies are matrix elements of the same
operator and are remapped with the same transformation, so `rm.X` has a leading frequency axis
`(2, nq_sc, ng_sc, ng_sc)` and the written `ndb.pp` keeps its layout. The supercell template must be a
`ndb.pp` computed with the same plasmon-pole frequency (checked on `FREQ_sec`).

**Coulomb cutoff.** A database computed with a cutoff (`box z`, `slab z`, ...) is refused by default. If the
cutoff geometry is identical in the two cells (typical 2D case: in-plane supercell, same non-periodic axis
and same length) `sqrt(v)(q+g)` is the same function and the remapping is exact: use `allow_cutoff=True`.

## Workflow

1. **Unit cell** (pristine, with symmetries):
   Run the static screening (the step that writes `ndb.em1s`) with the `BndsRnXs`, `NGsBlkXs` and the q-grid you
   need (it is fixed by the k-grid of the DFT run). Keep the `SAVE` (the `ns.db1`) used for that run and the
   `ndb.em1s*` it produces (use `-J` to write them in a dedicated folder: here `uc/em1s`). Use the **same** `SAVE` when remapping:
   the IBZ q-points of `ndb.em1s` are defined with the symmetries stored there.
   (If you fixed the symmetries with `ypp -y`, use the fixed `SAVE`.)

2. **Supercell template**: in the supercell project (`sc/SAVE`) run a *cheap* static screening calculation with
   the **same** inputs you will use in the final supercell run (same `NGsBlkXs`, same q-grid / k-points,
   same bands range) but with a tiny cost (e.g. one occupied and one empty band in `BndsRnXs`). Its X values
   are discarded; what is used is its header (q-points, G-vectors, serial number, database layout) and the
   fragments as templates. Keep the output in `sc/em1s_template`.

3. **Remap**:

```python
from yambopy.em1s.em1s_remap import YamboEm1sRemap

rm = YamboEm1sRemap(uc_save='uc/SAVE', uc_em1s='uc/em1s',
                    sc_save='sc/SAVE', sc_em1s='sc/em1s_template')
rm.check_symmetries()          # optional sanity check of the symmetry operations
X = rm.remap()                 # numpy array (nq_sc, ng_sc, ng_sc), same convention as YamboStaticScreeningDB.X
rm.write('sc/em1s_remapped')   # ndb.em1s + ndb.em1s_fragment_* for the supercell run
```

   or from the shell:

```bash
python -m yambopy.em1s.em1s_remap --uc-save uc/SAVE --uc-em1s uc/em1s \
       --sc-save sc/SAVE --sc-em1s sc/em1s_template -o sc/em1s_remapped --check
```

   The script `remap_em1s.py` in the tutorial folder does exactly this.

4. **Use it**: copy `ndb.em1s*` from `sc/em1s_remapped` in the folder of the supercell run (the `-J`/`-C` folder
   from which yambo reads its databases). The supercell run should then find the screening on disk and skip the
   calculation of X. Yambo/Lumen checks that the header (q-points, `NGsBlkXs`, serial number of the SAVE,
   ...) is compatible: that is why the template of step 2 must come from the same inputs and `SAVE`.
   (Note: the final read-back of the remapped database by yambo/Lumen itself has not been tested yet; the
   databases written by `rm.write` are verified to be read back correctly by `YamboStaticScreeningDB`.)

## Reading the report

Real output for the Si example of the Lumen test suite (here the "supercell" is the unit cell itself, so
the remapping must give back the original database):

```
[remap] supercell matrix (rows = SC vectors in UC basis):
[[1 0 0]
 [0 1 0]
 [0 0 1]]
[remap] unit cell: 3 IBZ q-points, 59 G-vectors, 6 symmetries
[remap] supercell: 3 q-points, 59 G-vectors (1 unit cells)
[remap] the IBZ rotates to 7 distinct Q-classes of the full unit-cell BZ
[remap] symmetry check: 11 comparisons, max deviation 8.792e-08 (max |X| = 9.805e-01)
[remap] remapped X for 3 q-points x 59 G-vectors
        remapped            : 100.0 %
        => the first 59 G-vectors of the supercell are exactly remapped for all q
```

For a true supercell the first line shows the matrix `M` and the number of unit cells in the supercell; if some
elements cannot be remapped the report lists, per q-point, the first `g` that failed and its modulus.

- `status` (array `rm.status[iq, ig]`): `0` remapped, `1` the class `Q` is not in the unit-cell q-grid,
  `2` `q+g-Q` is outside the unit-cell G-list.
- `check_symmetries()` compares the screening obtained from *different* symmetry operations (and IBZ points)
  that generate the same `Q`. The deviation must be at the level of the database noise (single precision, ~1e-7);
  a large value means that the `ns.db1` does not match the `ndb.em1s` (e.g. symmetries changed after the
  calculation) or, for non-symmorphic crystals, a wrong convention of the fractional translations.
- If you have a reference supercell calculation, `rm.compare()` returns `max|X_remapped - X_reference|`
  over the remapped elements, and `plot_remapped_em1s.py` plots `eps_00(|q|)` of unit cell, remapped and reference.

### A note on non-symmorphic crystals

The fractional translations are read from the variable `TRANSLATIONS` of `ns.db1` (cartesian, bohr). Yambo/Lumen
store them for the operation `r -> R r - t`; the sign is detected automatically from the atomic positions of the
database. The phase factor `exp[-i (Rp-Rp').tau]` assumes the standard definition
`eps^-1(r,r') = sum exp[i(q+G)r] eps^-1_{GG'}(q) exp[-i(q+G')r']`. If your data are non-symmorphic, run
`rm.check_symmetries()`: it tests the convention directly on your data (in the model test below a wrong translation is detected).
For crystals with a fractional translation of exactly half a lattice vector the sign is irrelevant.
You can always avoid the issue by removing the non-symmorphic operations from the SAVE (option `RmNoSymmo` of the symmetry-fixing `ypp -y`)
before the unit-cell calculation.

## Validation (no Yambo data needed)

`model_check.py` tabulates an analytic kernel with the symmetry of zincblende (with time reversal) and of diamond
(non-symmorphic, with and without time reversal doubling) in the IBZ of a unit cell, remaps it to supercells
with `M = diag(2,1,1)`, a skew matrix and `diag(1,1,3)` at q-points that include Gamma and generic points of the
BZ, and compares with the kernel evaluated directly in the supercell: the error is at machine precision (1e-16),
and it is large if the fractional translations are dropped. The tests also check that remapping a unit cell onto
itself reproduces the original `ndb.em1s` (Si example of the Lumen test suite) and that an ndb.em1s written by
`rm.write` is read back identically by `YamboStaticScreeningDB`, and that the symmetry operations
read from a real `ns.db1` are consistent with a real IBZ `ndb.em1s`.

## Limitations / to do

- The values in the template supercell `ndb.em1s` are replaced entirely; the remapped screening is the one of the
  pristine crystal. Local-field effects of the defect itself are not included.
- Dense `(ng, ng)` matrices are built per q-point in memory: for supercells with thousands of G-vectors use the
  smallest `NGsBlkXs` that you really need.
