#!/bin/bash
#
# Non-symmorphic crystals WITHOUT inversion (so that time reversal is needed to expand the IBZ and the fractional
# translations are combined with it), compared with lumen_pp.x (RmAllSymm) for YamboEm1sRotate and YamboEm1sRemap:
#   wbn   : wurtzite BN, screw axis 6_3 (translation c/2, phase +-1: the sign cannot be tested)
#   helix : chain of B atoms with a 3_1 screw axis (translation c/3, metal), the sign and the time-reversal phase matter
# Needs pw.x, pw2lumen.x, lumen.x, lumen_pp.x; B.pz-vbc.UPF and N.pz-vbc.UPF (PSEUDO=folder, in
# lumen-tests/TESTS/MAIN/hBN_bulk/GW-OPTICS-qe/DFT_qe/Pseudos). Output in ./run (about 1 minute).
QE_BIN=${QE_BIN:-/home/attacc/SOFTWARE/qe-7.5/bin}
LUMEN_BIN=${LUMEN_BIN:-/home/attacc/SOFTWARE/lumen/bin}
PSEUDO=${PSEUDO:-/home/attacc/SOFTWARE/lumen-tests/TESTS/MAIN/hBN_bulk/GW-OPTICS-qe/DFT_qe/Pseudos}
NP=${NP:-6}
export OMP_NUM_THREADS=1
HERE=$(pwd)

run () {      # run <name> <prefix> <bands for X>
  mkdir -p $HERE/run/$1; cd $HERE/run/$1; cp $PSEUDO/*.UPF .
  cp $HERE/$1_scf.in scf.in; cp $HERE/$1_nscf.in nscf.in
  mpirun -np $NP $QE_BIN/pw.x -nk 2 -in scf.in > scf.out
  mpirun -np $NP $QE_BIN/pw.x -nk $NP -in nscf.in > nscf.out
  cd $2.save; mpirun -np 1 $LUMEN_BIN/pw2lumen.x -Idir . > p2l.log
  echo setup > setup.in; mpirun -np 1 $LUMEN_BIN/lumen.x -Input setup.in -Job setup > setup.log
  cat > em1s.in <<EOT
em1s
Chimod= "Hartree"
% BndsRnXs
  1 | $3 |
%
NGsBlkXs= 3  Ry
% DmRngeXs
  0.00100 |  0.00100 | eV
%
% LongDrXs
 1.000000 | 0.000000 | 0.000000 |
%
EOT
  mpirun -np $NP $LUMEN_BIN/lumen.x -Input em1s.in -Job em1s_uc > em1s.log
  mpirun -np 1 $LUMEN_BIN/lumen_pp.x -fixsym -Input fixsym.in > /dev/null
  sed -i 's/^#RmAllSymm/RmAllSymm/' fixsym.in
  mpirun -np 1 $LUMEN_BIN/lumen_pp.x -Input fixsym.in -Job "fix,em1s_uc" > fix.log      # -> FixSymm/{SAVE,fix}
}
run wbn wbn 20
run helix hx 20
cd $HERE
python3 compare_screw_test.py run
