Tutorial
========

How to remap (fold) the static screening `ndb.em1s` of a unit cell onto a supercell, so that a supercell
GW/BSE calculation (defects, alloys, molecules on surfaces, ...) can use the screening of the pristine
crystal without recomputing the response function in the large cell.

- Examples are in: tutorial/em1s_remapping
- Yambopy code is at: yambopy/em1s/em1s_remap.py (class `YamboEm1sRemap`, core `ScreeningRemapper`) and
  yambopy/em1s/em1s_rotate.py (`YamboEm1sRotate`, expansion of the IBZ used by the remapping)
- Tests: `pytest yambopy/tests/test_em1s_remap.py`

## The idea

The (inverse) dielectric function of the pristine crystal is invariant under the lattice translations of the
**unit cell**. Its matrix elements between normalised plane waves do not depend on which cell is used to
label them:

    X_UC(Q+G, Q+G')  =  X_SC(q+g, q+g')      if  q+g = Q+G  and  q+g' = Q+G'

(Q, G: unit-cell BZ point and reciprocal vector; q, g: supercell ones) and they vanish when
`g-g'` is not a unit-cell reciprocal vector. Since `q+g = Q+G` also the Coulomb factors `sqrt(v)` stored in
`ndb.em1s` are identical, so the stored matrix can be copied as it is.

The code first expands the unit-cell screening from the IBZ to the full BZ with `YamboEm1sRotate` (using the symmetries,
fractional translations and time reversal of the unit-cell `ns.db1`, see the section below). Then, for each supercell `q`
and each `g` (see `ScreeningRemapper.remap_q`)

1. it computes the absolute momentum `p = q+g` and finds the unit-cell class `Q = p mod G_UC`;
2. it takes the full-BZ screening of the unit cell at that `Q`;
3. it copies the block `X_UC(Q)_{G,G'}` into `X_SC(q)_{g,g'}` for all the `g` of the same class and puts zero between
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
- `check_symmetries()` compares the dielectric matrix obtained from *different* symmetry operations (and IBZ points)
  that generate the same `Q` (the Gamma class is skipped: head and wings there depend on the direction of the
  `q->0` field). The deviation must be at the level of the database noise (~1e-5 relative); a large value means
  that the `ns.db1` does not match the `ndb.em1s` (e.g. symmetries changed after the calculation) or, for
  non-symmorphic crystals, a wrong convention of the fractional translations.
- If you have a reference supercell calculation, `rm.compare()` returns `max|X_remapped - X_reference|`
  over the remapped elements, and `plot_remapped_em1s.py` plots `eps_00(|q|)` of unit cell, remapped and reference.

### A note on non-symmorphic crystals

The fractional translations are read from the variable `TRANSLATIONS` of `ns.db1` (cartesian, bohr). Yambo/Lumen
store them for the operation `r -> R r - t`; the sign is detected automatically from the atomic positions of the
database (it can be forced with `trans_sign=+1/-1`). The phase factor `exp[-i (Rp-Rp').tau]` was validated on
bulk silicon with its 24 non-symmorphic operations against the rotation done by `lumen_pp` (agreement 2e-8, while the
opposite sign gives 0.1). `rm.check_symmetries()` tests the convention directly on your data: with the right sign
the deviation is ~1e-5, with a wrong one it is O(1).
For crystals with a fractional translation of exactly half a lattice vector the sign is irrelevant.

### Which quantity is copied: `reinvert`

`ndb.em1s` stores `eps^-1 - 1` computed by inverting `eps` in the block of RL vectors `NGsBlkXs`. The dielectric
matrix `eps` itself does not depend on the block, but `eps^-1` does (local-field convergence), and the block of the
unit cell (sphere around G=0 of every q) is not the block that the supercell calculation would use for the same `q+g`.

- `reinvert=False` (default): the blocks of `eps^-1` of the unit cell are copied. The local fields are those of
  the unit-cell block, normally better converged than the supercell block: this is what you want for production.
- `reinvert=True`: `eps=(1+X)^-1` is remapped and inverted again in the supercell block, i.e. exactly what yambo
  would compute in the supercell for that block of RL vectors. Use it to compare with a reference supercell
  calculation (it removes the 1e-2 block-size difference, see below).

## Validation

**Model (no Yambo data needed).** `model_check.py` tabulates an analytic kernel with the symmetry of zincblende (with
time reversal) and of diamond (non-symmorphic, with and without time reversal doubling) in the IBZ of a unit cell,
remaps it to supercells (`M = diag(2,1,1)`, a skew matrix, `diag(1,1,3)`) at q-points that include Gamma and
generic points, and compares with the kernel evaluated directly in the supercell: error 1e-16, and large if the
fractional translations are dropped. The model kernel is reciprocal but not hermitian, as the real data.

**Real data, Quantum ESPRESSO + Lumen (`si_test/run_si_test.sh`, ~15 s).** Bulk Si, unit cell 4x4x4 Gamma-centred
(24 symmetries + time reversal, 8 IBZ q-points) and supercell `M=diag(2,1,1)` with the equivalent 2x4x4 k-grid
(4 atoms, 6 symmetries + time reversal, 8 q-points). Results (`compare_si_test.py`):

| comparison | result |
|---|---|
| remapping UC -> UC without symmetries (64 q-points) vs `lumen_pp.x -y` with `RmAllSymm` (independent Fortran rotation of `ndb.em1s`) | max difference 2e-5 (single precision), with and without fractional translations (non-symmorphic Si: 2e-8; wrong sign of the translations: 0.1) |
| same, time reversal | the stored matrix is complex-symmetric, `X(Rp,Rp') = X(p',p)`; the complex-conjugate rule gives an O(1) error (checked also on a 2D hBN `ndb.pp` with a box cutoff) |
| same for the plasmon-pole `ndb.pp` of Lumen (both frequencies) | 4e-5 |
| UC -> SC vs direct SC calculation, Gamma, `reinvert=True` | 6e-5 |
| UC -> SC vs direct SC calculation, other q, `reinvert=True` | ~5e-3 |
| same, `reinvert=False` | ~1e-2 (local-field block of the unit cell vs the 3 Ry block of the supercell) |

**Second system: bulk hBN (`hbn_test/run_hbn_test.sh`, ~30 s).** Hexagonal, 4 atoms, non-symmorphic (24 operations, 12 with
the fractional translation c/2), supercell `M=diag(2,1,1)` (8 atoms, 8 operations + time reversal, 10 q-points). The
band numbers are chosen (18 in the unit cell, 36 in the supercell) such that the supercell bands are exactly the union
of the unit-cell bands at the two folded k-points, so that both runs use the same set of transitions (the script
checks the energies of the two calculations).

| comparison | result |
|---|---|
| UC -> UC without symmetries (32 q) vs `lumen_pp.x -y` | 2e-8 |
| symmetry check (different operations generating the same Q) | 2e-6 |
| UC (6 Ry block, 63 G) -> SC (2 Ry block, 21 G) vs direct SC calculation, `reinvert=True`, remapped G-vectors | 2-3e-3 (5e-3 at the two q with the largest G) |
| same, `reinvert=False` | 2-5e-2 |
| remap with a 3 Ry instead of 6 Ry unit-cell block, `reinvert=True` | the two results differ by 3e-7 |

Here the sets of bands coincide, so the residual 2-3e-3 is not a band-truncation effect. The last row shows that
`eps` is indeed independent of the unit-cell block, and the direct supercell calculation itself violates the
translation symmetry of the unit cell at the same level: its matrix elements between G-vectors of UC-inequivalent classes,
that must vanish, are up to 2.7e-3 (at Gamma 3e-8). The residual is therefore the numerical accuracy of the supercell
calculation (FFT/G-vector truncation of the Yambo kernels), and not an error of the remapping, which gives exact zero
for the non-equivalent classes by construction.

**Spin-orbit coupling: bulk GaAs (`gaas_soc_test/run_gaas_soc_test.sh`, ~1 min).** Fully relativistic pseudopotentials,
noncollinear calculation (spinor wavefunctions), zincblende with 24 operations + time reversal, supercell
`M=diag(2,1,1)` of the fcc primitive cell. The screening of Yambo does not depend on the spin index, and the symmetries
in `ns.db1` are the spatial ones, so nothing changes in the remapping: it is the symmetry check that validates it.
The bands are aligned as above (30 spinor bands in the unit cell, 60 in the supercell).

| comparison | result |
|---|---|
| UC -> UC without symmetries vs `lumen_pp.x -y`, `ndb.em1s` and `ndb.pp` | 3e-7 |
| symmetry check | 1e-6 |
| `YamboEm1sRotate` (databases written on disk) vs `lumen_pp`, `ndb.em1s` / `ndb.pp` | 5e-5 / 3e-7 |
| UC -> SC vs direct SC calculation, `reinvert=True` | 1e-3 (<1e-4 at 5 of 8 q) |
| same, `reinvert=False` | 1e-2 |

The residual in the last lines is the same finite-block effect discussed for hBN. Tips for the DFT part:
`diagonalization='cg'` with `diago_thr_init=1e-8` and pools (`-nk`) when asking for many spinor bands (Davidson may abort).

The residual 5e-3 at q != Gamma for Si is of the size of the truncation of the sum over bands: the unit-cell screening itself changes by
4.7e-3 when `BndsRnXs` goes from 100 to 130 bands (and 2.8e-3 from 130 to 160). Yambo includes in the supercell the
lowest `2N` bands of the two folded k-points, which is not the same set as the lowest `N` bands at each of the two
unit-cell k-points. This is not an error of the remapping, but it means that a supercell calculation with a different set of
bands cannot be reproduced to better than the band-convergence of X (use the band numbers of the hBN example,
that select the same transitions, to avoid it).

The pytest suite (`pytest yambopy/tests/test_em1s_remap.py`) contains all the model tests plus, when the data are
available on the machine, the identity remapping of the Si/hBN databases, the round trip through
`write()` + `YamboStaticScreeningDB`, and the comparison with `lumen_pp`.

## `YamboEm1sRotate` (expansion of the IBZ) and its use in the remapping

`yambopy.em1s.em1s_rotate.YamboEm1sRotate` expands the screening from the IBZ to the full BZ of the *same* cell,
to be used for a run without symmetries. It is also the first step of `YamboEm1sRemap`: the unit-cell screening is
expanded to the full BZ with `YamboEm1sRotate` (spatial and time-reversal symmetries, fractional translations) and the
full-BZ screening is then folded onto the supercell. Requirements of the expansion:

- the list of G-vectors must be closed under the point group (a sphere of complete shells, as with `NGsBlkXs` in Ry); if
  `S^-1 G` is not in the list `YamboEm1sRotate` stops with an error (e.g. a block cut inside a shell);
- Coulomb cutoffs: `YamboEm1sRotate` has been tested only for `none` and `slab z`. For the others it prints a *warning* and goes on:
  the result is correct only if the cutoff geometry is invariant under all the symmetry operations (not validated here on a
  symmetry-reduced database with a cutoff, only on the full-BZ hBN monolayer with `box z`). `YamboEm1sRemap` needs in
  addition `allow_cutoff=True` and the same cutoff in the supercell.

- **Fractional translations** (non-symmorphic crystals) are now supported: the rotated screening is multiplied by
  `exp[-2 pi i (G1-G2).tau]`, `tau` being the translation of the operation (read from `ns.db1`, the sign convention is
  detected from the atomic positions, `trans_sign=+1/-1` forces it), for the spatial operations and, with the same factor,
  for those combined with time reversal. Checked against `lumen_pp.x -y` on Si with all the 24 translations, hBN bulk,
  wurtzite BN and a 3_1 helix (non-symmorphic *without* inversion: time reversal and translation c/3 together, the only case where
  the phase of the time-reversed operations matters), see `screw_test/run_screw_test.sh`.
- It also expands the plasmon-pole database `ndb.pp` (all the frequencies, `Xw[iw,iq,G,G]`; `X` is the static one).
- A bug was fixed in the databases that it writes: they contained `X(G2,G1)` instead of `X(G1,G2)` (the reader of
  `YamboStaticScreeningDB` gives `X = A.T`, `A` being the content of the variable `X_Q_n`), so a run without symmetries
  that used them had a wrong screening for the non-symmetric part of the matrix (e.g. monolayer MoSe2, time reversal and
  no inversion). In memory the rotation was correct. The same transposition was missing in `YamboStaticScreeningDB.saveDBS`
  (which, moreover, copied the databases from the wrong folder), also fixed.
- The databases written are checked against the ones generated by `lumen_pp.x -y` in the tests.
- Time reversal: the rule is reciprocity, `D(ISq)_{g1,g2} = D(q)_{(IS)^-1 g2,(IS)^-1 g1}` (transposed indices). It used to be
  the complex conjugate, which is the same only if the stored matrix is Hermitian: the databases are Hermitian only to
  ~1e-5 (single precision), so the conjugate rule left errors of 3e-5 to 6e-5 with respect to `lumen_pp` (which uses the
  transposed indices) and can be wrong by O(1) with a Coulomb cutoff.
- With `quiet=True` it does not print.

| `screw_test` (UC -> UC without symmetries vs `lumen_pp`) | `YamboEm1sRotate` | `YamboEm1sRemap` |
|---|---|---|
| wurtzite BN, 6_3 axis + TR | 3e-7 | 3e-7 |
| B helix, 3_1 axis + TR (metal, \|X\|~1, \|eps\|~50) | 5e-4 | 5e-4 |
| helix, wrong sign of tau | - | 0.19 (symmetry check 6.6) |

## Limitations / to do

- The values in the template supercell `ndb.em1s` are replaced entirely; the remapped screening is the one of the
  pristine crystal. Local-field effects of the defect itself are not included.
- At Gamma the head/wings of the screening are those of the field direction (`LongDrXs`) used in the unit-cell
  calculation: use the same direction in the supercell run (the symmetry-rotated Gamma class is not used).
- The expansion with `YamboEm1sRotate` needs the list of G-vectors to be closed under the point group (complete shells,
  `NGsBlkXs` in Ry): otherwise it stops with an error.
- Dense `(ng, ng)` matrices are built per q-point in memory: for supercells with thousands of G-vectors use the
  smallest `NGsBlkXs` that you really need.
