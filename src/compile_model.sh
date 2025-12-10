#!/usr/bin/bash

ulimit -s unlimited

rm -f RunDir/core*
rm -f RunDir/*.out
rm -f RunDir/*.mod RunDir/*.o RunDir/*.exe

python Model/make_cntrl_file.py model_setup > control.h
python Model/make_diags_setup.py diagnostic_setup > RunDir/diagnostic_settings.dat



export NF_DIR=/home/users/thomas.allen/Fortran/NETCDF/NetCDFF

export ML_DIR="Decima"

export NF_LIB=$NF_DIR/lib
export NF_INC=$NF_DIR/include
export OPTS="-xhost -no-wrap -fp-model=precise"
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$NF_LIB

#ifort -r8 $OPTS -oRunDir/model.exe Model/model.F90 \
#   -I$NF_INC -L$NF_LIB -lnetcdff -I$ML_DIR -traceback # -check all -g -fpe0

ifort -r8 $OPTS -oRunDir/model.exe Model/create_data.F90 \
    -I$NF_INC -L$NF_LIB -lnetcdff -I$ML_DIR -traceback #-check all -g -fpe0

if [ $? -eq 0 ]; then
   cp nn_control.nml RunDir
   cp run.pbs RunDir

   rm -f *.mod
   rm -f control.h
   cd RunDir
   time ./model.exe #> Model.out
fi
