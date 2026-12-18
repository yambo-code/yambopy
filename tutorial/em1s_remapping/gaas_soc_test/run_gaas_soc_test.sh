#!/bin/bash
#
# Remapping of the screening with spin-orbit coupling: bulk GaAs (fully relativistic pseudopotentials, noncollinear,
# zincblende: 24 operations + time reversal), supercell M=diag(2,1,1) of the fcc primitive cell (4 atoms).
#
#  unit cell : k 4x4x4, 8 IBZ q ; supercell : k 2x4x4 (same sampling), 8 q
#  em1s: UC 30 spinor bands / 4 Ry block ; SC 60 bands / 2 Ry block.
#  The band numbers are chosen so that the 2N lowest supercell bands are exactly the N lowest bands of each of
#  the two folded unit-cell k-points (compare_gaas_soc_test.py prints the alignment for other choices).
#  Also the plasmon-pole database ndb.pp is computed and rotated, and both are compared with lumen_pp (RmAllSymm).
#
# Needs pw.x, pw2lumen.x, lumen.x, lumen_pp.x and the pseudopotentials Ga_rel.pz-rrkj3.UPF, As_rel.pz-rrkj3.UPF
# (PSEUDO=folder, in lumen-tests/TESTS/MAIN/GaAs/NonUniformK/DFT). Output in ./run (about 1 minute).
#
QE_BIN=${QE_BIN:-/home/attacc/SOFTWARE/qe-7.5/bin}
LUMEN_BIN=${LUMEN_BIN:-/home/attacc/SOFTWARE/lumen/bin}
PSEUDO=${PSEUDO:-/home/attacc/SOFTWARE/lumen-tests/TESTS/MAIN/GaAs/NonUniformK/DFT}
NP=${NP:-6}
export OMP_NUM_THREADS=1
HERE=$(pwd)
mkdir -p run/uc run/sc

prepare () {
  cd $HERE/run/$1; cp $PSEUDO/Ga_rel.pz-rrkj3.UPF $PSEUDO/As_rel.pz-rrkj3.UPF .
  cp $HERE/$1_scf.in scf.in; cp $HERE/$1_nscf.in nscf.in
  mpirun -np $NP $QE_BIN/pw.x -nk 2 -in scf.in > scf.out
  mpirun -np $NP $QE_BIN/pw.x -nk $NP -in nscf.in > nscf.out
  cd gaas.save; mpirun -np 1 $LUMEN_BIN/pw2lumen.x -Idir . > p2l.log
  echo setup > setup.in; mpirun -np 1 $LUMEN_BIN/lumen.x -Input setup.in -Job setup > setup.log
}
em1s () {      # em1s <dir> <bands> <NGsBlkXs Ry> <name>
  cd $HERE/run/$1/gaas.save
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

prepare uc; em1s uc 30 4 uc
prepare sc; em1s sc 60 2 sc

cd $HERE/run/uc/gaas.save
cat > pp.in <<EOT
ppa
Chimod= "Hartree"
% BndsRnXp
  1 | 30 |
%
NGsBlkXp= 4  Ry
% LongDrXp
 1.000000 | 0.000000 | 0.000000 |
%
PPAPntXp= 27.21138  eV
% DmRngeXp
  0.10000 |  0.10000 | eV
%
EOT
mpirun -np $NP $LUMEN_BIN/lumen.x -Input pp.in -Job pp_uc > pp.log

# lumen_pp: rotate to the full BZ (static screening, and plasmon-pole in a copy of the SAVE)
mpirun -np 1 $LUMEN_BIN/lumen_pp.x -fixsym -Input fixsym.in > /dev/null
sed -i 's/^#RmAllSymm/RmAllSymm/' fixsym.in
mpirun -np 1 $LUMEN_BIN/lumen_pp.x -Input fixsym.in -Job "fix,em1s_uc" > fix.log      # -> FixSymm/{SAVE,fix}
mkdir -p ../ppfix; cp -r SAVE pp_uc fixsym.in ../ppfix/; cd ../ppfix
mpirun -np 1 $LUMEN_BIN/lumen_pp.x -Input fixsym.in -Job "fixpp,pp_uc" > fixpp.log   # -> FixSymm/{SAVE,fixpp}

cd $HERE
python3 compare_gaas_soc_test.py run
