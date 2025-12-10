SHELL := /usr/bin/bash

# Compiler and flags
FC := ifort
OPTS := -xhost -no-wrap -fp-model=precise
FFLAGS := -r8 $(OPTS) -traceback -cpp
 
# Optional rpath gate:
# Set USE_RPATH=1 to embed the NetCDF-Fortran lib directory into the binaries' runtime search path.
# By default (USE_RPATH=0), no rpath is embedded and runtime lookup relies on your environment (modules/LD_LIBRARY_PATH).
# This gate exists because an incorrect rpath can force the loader to use the wrong library versions and break execution.
USE_RPATH ?= 0
ifeq ($(USE_RPATH),1)
	LDFLAGS := -Wl,-rpath,$(NF_LIB)
else
	LDFLAGS :=
endif
# Paths (override via environment or make variables)
ML_DIR ?= Decima

NF_DIR ?= /home/users/thomas.allen/Fortran/NETCDF/NetCDFF
NF_LIB := $(NF_DIR)/lib
NF_INC := $(NF_DIR)/include
NFLIBS := -L$(NF_LIB) -lnetcdff

# Outputs and dirs
RUNDIR := RunDir
MODEL_EXE := $(RUNDIR)/model.exe
CREATE_DATA_EXE := $(RUNDIR)/create_data.exe

# Sources
MODEL_SRC := Model/model.F90
CREATE_DATA_SRC := Model/create_data.F90

.PHONY: all model create_data run_model run_create_data clean distclean prep

all: model

# Preparation: generate control and diagnostic files and ensure run dir exists
prep: $(RUNDIR)/diagnostic_settings.dat control.h

$(RUNDIR):
	mkdir -p $(RUNDIR)

control.h: Model/make_cntrl_file.py Model/model_setup
	python Model/make_cntrl_file.py model_setup > control.h

$(RUNDIR)/diagnostic_settings.dat: Model/make_diags_setup.py Model/diagnostic_setup | $(RUNDIR)
	python Model/make_diags_setup.py diagnostic_setup > $(RUNDIR)/diagnostic_settings.dat

model: prep $(MODEL_EXE)

# LFRic environment setup via modulefiles (plus Intel Fortran compiler)
LFRIC_ENV := ml use ~lfricadmin/lmod && ml lfric && ml ifort


# Header dependencies (ensure rebuild when any headers change)
HEADERS := control.h Model/array_def.h Model/check_opts.h Model/files.h Model/solver_params.h

$(MODEL_EXE): $(MODEL_SRC) $(HEADERS) | $(RUNDIR)
	$(LFRIC_ENV) && $(FC) $(FFLAGS) $(LDFLAGS) -o $(MODEL_EXE) $(MODEL_SRC) -I$(NF_INC) $(NFLIBS) -I$(ML_DIR)
	@cp nn_control.nml $(RUNDIR) 2>/dev/null || true
	@cp run.pbs $(RUNDIR) 2>/dev/null || true

create_data: prep $(CREATE_DATA_EXE)

$(CREATE_DATA_EXE): $(CREATE_DATA_SRC) $(HEADERS) | $(RUNDIR)
	$(LFRIC_ENV) && $(FC) $(FFLAGS) $(LDFLAGS) -o $(CREATE_DATA_EXE) $(CREATE_DATA_SRC) -I$(NF_INC) $(NFLIBS) -I$(ML_DIR)

run_model: model
ifeq ($(USE_RPATH),1)
	cd $(RUNDIR) && $(LFRIC_ENV) && ulimit -s unlimited && time ./model.exe > Model.out
else
	cd $(RUNDIR) && $(LFRIC_ENV) && export LD_LIBRARY_PATH=$(NF_LIB):$$LD_LIBRARY_PATH && ulimit -s unlimited && time ./model.exe > Model.out
endif

run_create_data: create_data
ifeq ($(USE_RPATH),1)
	cd $(RUNDIR) && $(LFRIC_ENV) && ulimit -s unlimited && time ./create_data.exe > CreateData.out
else
	cd $(RUNDIR) && $(LFRIC_ENV) && export LD_LIBRARY_PATH=$(NF_LIB):$$LD_LIBRARY_PATH && ulimit -s unlimited && time ./create_data.exe > CreateData.out
endif

clean:
	rm -f $(RUNDIR)/core* \
		$(RUNDIR)/*.out \
		$(RUNDIR)/*.mod $(RUNDIR)/*.o $(RUNDIR)/*.exe
	rm -f control.h

distclean: clean
	rm -rf $(RUNDIR)