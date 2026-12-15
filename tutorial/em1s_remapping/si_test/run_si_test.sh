#!/bin/bash
#
# Test of the em1s remapping with Quantum ESPRESSO + Lumen on bulk silicon (a few minutes on a laptop).
#
#  1. unit cell (2 atoms, 4x4x4 Gamma-centred k-grid, 24 symmetries + time reversal): scf, nscf, pw2lumen,
#     setup and static screening em1s (8 Ry block) in the IBZ
#  2. supercell M=diag(2,1,1) (4 atoms, 2x4x4 k-grid = same sampling): same steps, em1s (3 Ry block, 2x the bands)
#     -> reference calculation, and template of the remapped database
#  3. lumen_pp.x -y with RmAllSymm: the unit-cell em1s is rotated by lumen_pp to the full BZ (64 q-points);
#     this is an independent implementation of the symmetry rotation to compare with
#  4. python remap: unit cell -> supercell (compared with the reference), unit cell -> unit cell without symmetries
#     (compared with lumen_pp)
#
# Needs: pw.x, pw2lumen.x, lumen.x, lumen_pp.x and the Si pseudopotential Si.vbc.UPF (PSEUDO=path, it is in lumen-tests/TESTS/MAIN/Si_bulk/GW-OPTICS/DFT).
# Edit the paths below. Output in ./run
#
QE_BIN=${QE_BIN:-/home/attacc/SOFTWARE/qe-7.5/bin}
LUMEN_BIN=${LUMEN_BIN:-/home/attacc/SOFTWARE/lumen/bin}
NP=${NP:-6}
export OMP_NUM_THREADS=1
HERE=$(pwd)
mkdir -p run/uc run/sc
PSEUDO=${PSEUDO:-/home/attacc/SOFTWARE/lumen-tests/TESTS/MAIN/Si_bulk/GW-OPTICS/DFT/Si.vbc.UPF}
cp $PSEUDO run/uc/; cp $PSEUDO run/sc/

prepare () {   # prepare <dir> : scf, nscf (pools: more bands than PW/proc otherwise), pw2lumen, setup
  cd $HERE/run/$1
  cp $HERE/$1_scf.in scf.in; cp $HERE/$1_nscf.in nscf.in
  mpirun -np $NP $QE_BIN/pw.x -in scf.in > scf.out
  mpirun -np $NP $QE_BIN/pw.x -nk $NP -in nscf.in > nscf.out
  cd si.save; mpirun -np 1 $LUMEN_BIN/pw2lumen.x -Idir . > p2l.log
  echo setup > setup.in; mpirun -np 1 $LUMEN_BIN/lumen.x -Input setup.in -Job setup > setup.log
}
em1s () {      # em1s <dir> <bands> <NGsBlkXs Ry> <name>
  cd $HERE/run/$1/si.save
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

prepare uc; em1s uc 60 8 uc
prepare sc; em1s sc 120 3 sc

# lumen_pp: remove all the symmetries, the em1s found through the job string is rotated to the full BZ
cd $HERE/run/uc/si.save
mpirun -np 1 $LUMEN_BIN/lumen_pp.x -fixsym -Input fixsym.in > /dev/null
sed -i 's/^#RmAllSymm/RmAllSymm/' fixsym.in
mpirun -np 1 $LUMEN_BIN/lumen_pp.x -Input fixsym.in -Job "fix,em1s_uc" > fix.log     # -> FixSymm/{SAVE,fix}

# same for the plasmon-pole database ndb.pp (two frequencies), in a copy of the SAVE (fixsyms refuses to overwrite FixSymm)
cd $HERE/run/uc/si.save
cat > pp.in <<EOT
ppa
Chimod= "Hartree"
% BndsRnXp
  1 | 60 |
%
NGsBlkXp= 8  Ry
% LongDrXp
 1.000000 | 0.000000 | 0.000000 |
%
PPAPntXp= 27.21138  eV
% DmRngeXp
  0.10000 |  0.10000 | eV
%
EOT
mpirun -np $NP $LUMEN_BIN/lumen.x -Input pp.in -Job pp_uc > pp.log
mkdir -p ../ppfix; cp -r SAVE pp_uc fixsym.in ../ppfix/; cd ../ppfix
mpirun -np 1 $LUMEN_BIN/lumen_pp.x -Input fixsym.in -Job "fixpp,pp_uc" > fixpp.log   # -> FixSymm/{SAVE,fixpp}

cd $HERE
python3 compare_si_test.py run
