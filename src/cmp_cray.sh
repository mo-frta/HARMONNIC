#!/bin/bash

rm RunDir/core*
rm RunDir/*.out
rm RunDir/Atmos_Test.out*
rm RunDir/fort.*
rm RunDir/*.mod RunDir/*.o RunDir/*.exe

python Model/make_cntrl_file.py model_setup > control.h
python Model/make_diags_setup.py diagnostic_setup > RunDir/diagnostic_settings.dat

cp nn_control.nml RunDir
cp run.pbs RunDir

ML_DIR=Decima

F90=ftn

OPTS="-s integer32 -s real64 -O2 -Ovector3 -hfp1 -hflex_mp=strict -h pic -dynamic"
#OPTS="-s integer32 -s real64 -O3 -Ovector3 -hfp1 -hflex_mp=strict -h pic -dynamic"

# -m 4 is to disable pointless compiler warnings

$F90 $OPTS -oRunDir/Atmos.exe Model/model.F90 -m 4 -homp -I. -lnetcdff -I$ML_DIR

if [ $? -eq 0 ]; then

   rm *.mod

   cd RunDir
   qsub run.pbs
fi
