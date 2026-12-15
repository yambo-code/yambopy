#!/bin/bash
#
# Second test of the em1s remapping: bulk hBN (hexagonal, 4 atoms, non-symmorphic: 24 operations, 12 with a
# fractional translation c/2, no inversion-time-reversal doubling needed), supercell M=diag(2,1,1).
#
#  unit cell : k 4x4x2, 8 IBZ k-points ;  supercell : 8 atoms, k 2x4x2 (same sampling), 8 operations + TR
#  em1s (static screening): UC 18 bands / 6 Ry block ; SC 36 bands / 2 Ry block
#  The band numbers are chosen so that the lowest 2N SC bands are exactly the union of the N lowest bands of the
#  two folded UC k-points (an energy gap separates band 18 and 30 from the next ones): same band set in both runs.
#  Check the alignment for other numbers with compare_hbn_test.py (it prints the energy mismatch).
#
# Needs pw.x, pw2lumen.x, lumen.x, lumen_pp.x ; B.pz-vbc.UPF and N.pz-vbc.UPF (PSEUDO=folder, they are in
# lumen-tests/TESTS/MAIN/hBN_bulk/GW-OPTICS-qe/DFT_qe/Pseudos). Output in ./run (about 1 minute).
#
QE_BIN=${QE_BIN:-/home/attacc/SOFTWARE/qe-7.5/bin}
LUMEN_BIN=${LUMEN_BIN:-/home/attacc/SOFTWARE/lumen/bin}
PSEUDO=${PSEUDO:-/home/attacc/SOFTWARE/lumen-tests/TESTS/MAIN/hBN_bulk/GW-OPTICS-qe/DFT_qe/Pseudos}
NP=${NP:-6}
export OMP_NUM_THREADS=1
HERE=$(pwd)
mkdir -p run/uc run/sc

prepare () {
  cd $HERE/run/$1; cp $PSEUDO/B.pz-vbc.UPF $PSEUDO/N.pz-vbc.UPF .
  cp $HERE/$1_scf.in scf.in; cp $HERE/$1_nscf.in nscf.in
  mpirun -np $NP $QE_BIN/pw.x -nk 2 -in scf.in > scf.out
  mpirun -np $NP $QE_BIN/pw.x -nk $NP -in nscf.in > nscf.out      # many bands: pools + cg
  cd bn.save; mpirun -np 1 $LUMEN_BIN/pw2lumen.x -Idir . > p2l.log
  echo setup > setup.in; mpirun -np 1 $LUMEN_BIN/lumen.x -Input setup.in -Job setup > setup.log
}
em1s () {      # em1s <dir> <bands> <NGsBlkXs Ry> <name>
  cd $HERE/run/$1/bn.save
  cat > em1s_$4.in <<EOT
em1s
Chimod= "Hartree"
% BndsRnXs
  1 | $2 |
%
NGsBlkXs= $3  Ry
% DmRngeXs
  0.00100 |  0.00100 | eV
%
% LongDrXs
 1.000000 | 0.000000 | 0.000000 |
%
EOT
  mpirun -np $NP $LUMEN_BIN/lumen.x -Input em1s_$4.in -Job em1s_$4 > em1s_$4.log
}

prepare uc; em1s uc 18 6 uc
prepare sc; em1s sc 36 2 sc

# lumen_pp: rotate the unit-cell em1s to the full BZ (independent reference for the symmetry operations)
cd $HERE/run/uc/bn.save
mpirun -np 1 $LUMEN_BIN/lumen_pp.x -fixsym -Input fixsym.in > /dev/null
sed -i 's/^#RmAllSymm/RmAllSymm/' fixsym.in
mpirun -np 1 $LUMEN_BIN/lumen_pp.x -Input fixsym.in -Job "fix,em1s_uc" > fix.log      # -> FixSymm/{SAVE,fix}

cd $HERE
python3 compare_hbn_test.py run
