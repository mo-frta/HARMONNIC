SHELL := /usr/bin/bash

# Force serial compilation to respect module dependencies
.NOTPARALLEL:

# Paths (override via environment or make variables)
ML_DIR := Decima

NF_DIR ?= /home/users/thomas.allen/Fortran/NETCDF/NetCDFF
NF_LIB := $(NF_DIR)/lib
NF_INC := $(NF_DIR)/include
NFLIBS := -L$(NF_LIB) -lnetcdff

# Compiler and flags
FC := ifort
OPTS := -xhost -no-wrap -fp-model=precise
FFLAGS := -r8 $(OPTS) -traceback -module Model -IModel -I$(ML_DIR)
FFLAGS_DECIMA := -r8 $(OPTS) -traceback -cpp -module $(ML_DIR) -I$(ML_DIR)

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

# Outputs and dirs
RUNDIR := RunDir
MODEL_EXE := $(RUNDIR)/model.exe
CREATE_DATA_EXE := $(RUNDIR)/create_data.exe

# Sources
MODEL_SRC := Model/model.F90
CREATE_DATA_SRC := Model/create_data.F90

# Decima neural network library
DECIMA_OBJS := Decima/decima_core.o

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

# Fortran modules - config modules and base modules needed for create_data
CONFIG_MODULES := Model/module_control.F90 Model/module_array_def.F90 Model/module_solver_config.F90
CONFIG_MODULE_OBJS := Model/module_control.o Model/module_array_def.o Model/module_solver_config.o

# Core modules needed for linking (definitions only, not executable code)
# Ordered to respect dependencies: base modules first, then modules that depend on them
CORE_MODULE_OBJS := Model/phys_consts.o Model/nondim.o Model/params.o Model/timestep_cntrl.o \
                    Model/wrap.o Model/grid_functions.o Model/grid.o Model/ref_params.o \
                    Model/damping.o Model/solver_mods.o Model/fields.o Model/tracer.o \
                    Model/held_suarz.o Model/nc_files.o Model/diagnostics.o Model/nn_module.o \
                    Model/timer.o Model/nn_training.o Model/nn_forcing.o Model/polar_cap.o \
                    Model/linear_solvers.o Model/sl_advection.o Model/idl_baro.o Model/idl_sbr.o \
                    Model/solver.o Model/sources.o Model/vert_matrix.o Model/update_fields.o \
                    Model/press_grad.o Model/matrix.o Model/laplacian.o Model/solver_rhs.o \
                    Model/interpolation.o Model/global_sums.o Model/convect.o Model/dpnts.o \
                    Model/divergence.o Model/calc_etadot_p.o Model/set_geopot.o Model/ref_prof.o \
                    Model/model_step.o Model/initialise.o Model/idealised.o Model/forcing.o \
                    Model/check_stability.o

# Supporting modules needed for compilation
SUPPORT_MODULES := Model/phys_consts.F90 Model/nondim.F90 Model/params.F90 Model/timestep_cntrl.F90 \
                   Model/wrap.F90 Model/grid_functions.F90 Model/grid.F90 Model/ref_params.F90 \
                   Model/damping.F90 Model/solver_mods.F90 Model/fields.F90 Model/held_suarz.F90 \
                   Model/nc_files.F90 Model/diagnostics.F90 Model/nn_module.F90 Model/timer.F90 \
                   Model/polar_cap.F90 Model/linear_solvers.F90 Model/sl_advection.F90 Model/tracer.F90 \
                   Model/idl_baro.F90 Model/idl_sbr.F90 Model/solver.F90 Model/sources.F90 \
                   Model/vert_matrix.F90 Model/update_fields.F90 Model/press_grad.F90 Model/matrix.F90 \
                   Model/laplacian.F90 Model/solver_rhs.F90 Model/interpolation.F90 Model/global_sums.F90 \
                   Model/convect.F90 Model/dpnts.F90 Model/divergence.F90 \
                   Model/calc_etadot_p.F90 Model/set_geopot.F90 Model/ref_prof.F90 \
                   Model/model_step.F90 Model/initialise.F90 Model/idealised.F90 \
                   Model/forcing.F90 Model/nn_forcing.F90 Model/nn_training.F90 Model/check_stability.F90
SUPPORT_MODULE_OBJS := $(SUPPORT_MODULES:.F90=.o)

ALL_MODULE_OBJS := $(CONFIG_MODULE_OBJS) $(SUPPORT_MODULE_OBJS)

$(MODEL_EXE): $(MODEL_SRC) $(HEADERS) $(ALL_MODULE_OBJS) $(DECIMA_OBJS) | $(RUNDIR)
	$(FC) $(FFLAGS) $(LDFLAGS) -o $(MODEL_EXE) $(ALL_MODULE_OBJS) $(DECIMA_OBJS) $(MODEL_SRC) -I$(NF_INC) $(NFLIBS) -I$(ML_DIR) -IModel
	@cp nn_control.nml $(RUNDIR) 2>/dev/null || true
	@cp run.pbs $(RUNDIR) 2>/dev/null || true

create_data: prep $(CREATE_DATA_EXE)

$(CREATE_DATA_EXE): $(CREATE_DATA_SRC) $(HEADERS) $(CONFIG_MODULE_OBJS) $(CORE_MODULE_OBJS) $(DECIMA_OBJS) | $(RUNDIR)
	$(FC) $(FFLAGS) $(LDFLAGS) -o $(CREATE_DATA_EXE) $(CONFIG_MODULE_OBJS) $(CORE_MODULE_OBJS) $(DECIMA_OBJS) $(CREATE_DATA_SRC) -I$(NF_INC) $(NFLIBS) -I$(ML_DIR) -IModel
# Pattern rule for Fortran modules
Model/%.o: Model/%.F90
	$(FC) $(FFLAGS) -c $< -o $@ -I$(NF_INC) -IModel

# Module dependencies - compile config modules first
Model/phys_consts.o: Model/module_control.o
Model/nondim.o: Model/phys_consts.o
Model/params.o: Model/module_control.o Model/nondim.o
Model/timestep_cntrl.o: Model/params.o
Model/wrap.o: Model/params.o
Model/grid_functions.o: Model/module_control.o
Model/grid.o: Model/params.o Model/module_array_def.o Model/module_control.o Model/grid_functions.o Model/nondim.o Model/phys_consts.o Model/wrap.o
Model/ref_params.o: Model/params.o Model/module_control.o
Model/damping.o: Model/params.o Model/grid.o
Model/solver_mods.o: Model/params.o Model/module_solver_config.o
Model/fields.o: Model/params.o Model/module_array_def.o
Model/held_suarz.o: Model/params.o Model/phys_consts.o Model/grid.o Model/fields.o
Model/nc_files.o: Model/params.o Model/module_array_def.o Model/fields.o Model/grid.o
Model/diagnostics.o: Model/params.o Model/phys_consts.o Model/fields.o Model/grid.o Model/nondim.o
Model/nn_module.o: Model/params.o Model/module_control.o Model/grid.o Model/fields.o $(DECIMA_OBJS)
Model/timer.o: Model/params.o
Model/nn_forcing.o: Model/nn_module.o Model/grid.o Model/fields.o
Model/nn_training.o: Model/nn_module.o

# Special rule for Decima sources (retain preprocessor)
Decima/%.o: Decima/%.f90
	$(FC) $(FFLAGS_DECIMA) -c $< -o $@

Decima/%.o: Decima/%.F90
	$(FC) $(FFLAGS_DECIMA) -c $< -o $@

run_model: model
ifeq ($(USE_RPATH),1)
	cd $(RUNDIR) && ulimit -s unlimited && time ./model.exe > Model.out
else
	cd $(RUNDIR) && export LD_LIBRARY_PATH=$(NF_LIB):$$LD_LIBRARY_PATH && ulimit -s unlimited && time ./model.exe > Model.out
endif

run_create_data: create_data
ifeq ($(USE_RPATH),1)
	cd $(RUNDIR) && ulimit -s unlimited && time ./create_data.exe > CreateData.out
else
	cd $(RUNDIR) && export LD_LIBRARY_PATH=$(NF_LIB):$$LD_LIBRARY_PATH && ulimit -s unlimited && time ./create_data.exe > CreateData.out
endif

clean:
	rm -f $(RUNDIR)/core* \
		$(RUNDIR)/*.out \
		$(RUNDIR)/*.mod $(RUNDIR)/*.o $(RUNDIR)/*.exe
	rm -f Model/*.o Model/*.mod $(ML_DIR)/*.o $(ML_DIR)/*.mod
	rm -f control.h

distclean: clean
	rm -rf $(RUNDIR)