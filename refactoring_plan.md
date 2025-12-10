# HARMONNIC Refactoring Plan: Preprocessor Elimination & Native Fortran Configuration

## Primary Goals
- ✅ **COMPLETED:** Remove preprocessor `#include` usage and rely on Fortran modules
- ✅ **COMPLETED:** Convert preprocessor macros (#define) to Fortran parameters
- 🔄 **IN PROGRESS:** Make code modular with clear, minimal dependencies
- 📋 **PLANNED:** Enable unit tests around each module
- 📋 **PLANNED:** Implement runtime configuration via procedure pointers

## ✅ Completed Work: Phase 1 - Preprocessor Elimination

### Parameter and Configuration Modules (COMPLETED)
- ✅ **`module_control.F90`**: Replaced `control.h` with Fortran parameters
  - Contains runtime constants: N_PNTS_LAMBDA, N_PNTS_PHI, N_PNTS_SIGMA, etc.
  - File path constants: VERT_LEV_FILE, OROG_FILE, NN_FILE_PATH, RESTART_FILE, REF_TEMP_FILE, DIAGS_FILE
  
- ✅ **`module_array_def.F90`**: Replaced `array_def.h` with dimension parameters
  - XDIMS=180, YDIMS=90, ZDIMS=40
  
- ✅ **`module_solver_config.F90`**: Replaced `solver_params.h`
  - SOLVER_TOL=1.0e-3, MAX_ITS=999, BICG_ITS=5, GCR_RESTART=4

### Array Dimension Refactoring (COMPLETED)
- ✅ Replaced HDIMS → (i_start:i_end, j_start:j_end) in ~50 files
- ✅ Replaced DIM2D → (N_lambda, N_phi) or (XDIMS, YDIMS)
- ✅ Replaced DIMS → (XDIMS, YDIMS, ZDIMS)
- ✅ Replaced PDIMS → (i_start:i_end, j_start:j_end, 0:N_levels+1)

### Preprocessor Macro Replacement (COMPLETED)
- ✅ Replaced advection macros with direct calls:
  - UADVECT, VADVECT, TADVECT, TRADVECT, LADVECT → `cubic_interp`
- ✅ Replaced solver macro:
  - LIN_SOLVER → `bicgstab`
- ✅ Fixed `fix_poles` subroutine (was incorrectly renamed to `polar_filter`)

### Build System Updates (COMPLETED)
- ✅ Created comprehensive Makefile with:
  - Module compilation with proper dependencies
  - Removed -cpp flag from main FFLAGS (retained only for Decima library)
  - NetCDF-Fortran integration with rpath option
  - Module loading removed from compilation commands per user request
  
### Files Modified/Created (COMPLETED)
- Created: `Model/module_control.F90`, `Model/module_array_def.F90`, `Model/module_solver_config.F90`
- Fixed: `Model/grid.F90` (converted to allocatable arrays for module compatibility)
- Fixed: ~50 source files with array dimension conversions
- Fixed: `Model/polar_cap.F90`, `Model/solver.F90`, `Model/sl_advection.F90`
- Fixed: `Model/nn_module.F90`, `Model/nn_training.F90`, `Model/initialise.F90`, `Model/idealised.F90`

### Known Issues (Documented)
- ❌ **Excluded from build:** `helm_ops.F90` (incomplete, missing helm_matrix module)
- ❌ **Excluded from build:** `grad_subs.F90` (incomplete, only called from helm_ops)
- ❌ **Excluded from build:** `time_const.F90` (not a proper module)
- 🔧 **Multiple definition errors:** create_data.F90 uses `include` statements for files also compiled separately

## ✅ Phase 2: Eliminate Include-Based Single Compilation Unit (COMPLETED)

**Problem:** Both `Model/model.F90` and `Model/create_data.F90` used ~30 `include` statements to inline subroutine definitions. These files were also compiled separately, causing multiple definition errors at link time.

**Current Status:** ✅ COMPLETED - All include statements removed, proper linking established

**Actions Taken:**
1. ✅ Removed all include statements from `Model/model.F90` (~31 includes)
2. ✅ Removed all include statements from `Model/create_data.F90` (~27 includes)
3. ✅ Removed include statements from `Model/idealised.F90` (idl_sbr.F90, idl_baro.F90)
4. ✅ Updated Makefile to link all necessary object files for both executables
5. ✅ Added missing `use module_control` to `model` subroutine for RESTART_FILE access
6. ✅ Linked Decima neural network library objects to both targets

**Files Modified:**
- `Model/model.F90` - Removed ~31 include statements, added module_control use
- `Model/create_data.F90` - Removed ~27 include statements
- `Model/idealised.F90` - Removed 2 include statements (idl_sbr, idl_baro)
- `Makefile` - Updated CORE_MODULE_OBJS to include all support modules

**Build Results:**
```
-rwxr-xr-x. 1 ben.shipway ben.shipway 1.8M Dec 10 18:27 RunDir/model.exe
-rwxr-xr-x. 1 ben.shipway ben.shipway 1.8M Dec 10 18:28 RunDir/create_data.exe
```

**Benefits Achieved:**
- ✅ Faster incremental rebuilds (only recompile changed files)
- ✅ Eliminated all multiple definition errors
- ✅ Improved modularity and code organization
- ✅ Proper Fortran compilation without include-based inlining
- ✅ Both executables build successfully

**Time Spent:** 1 hour

## 📋 Phase 3: Runtime Selection for Advection Schemes (MEDIUM PRIORITY)

**Current Status:** Hardcoded to use `cubic_interp` for all advection (converted from preprocessor macros)

**Recommended Approach:** Use Fortran procedure pointers for runtime selection

**Implementation:**

Create new module `Model/advection_schemes.F90`:
```fortran
module advection_schemes
   implicit none
   
   ! Procedure pointer type for advection schemes
   abstract interface
      subroutine advection_interface(fld, fld_d, N, id, jd, kd, sx, sy, sz)
         integer, intent(in) :: N
         real, dimension(:,:,:), intent(in) :: fld
         real, dimension(:,:,:), intent(out) :: fld_d  
         integer, dimension(:,:,:), intent(in) :: id, jd, kd
         real, dimension(:,:,:), intent(in) :: sx, sy, sz
      end subroutine advection_interface
   end interface
   
   ! Procedure pointers for different field types
   procedure(advection_interface), pointer :: uadvect_scheme => null()
   procedure(advection_interface), pointer :: tadvect_scheme => null()
   procedure(advection_interface), pointer :: tradvect_scheme => null()
   
   ! Available schemes
   integer, parameter :: SCHEME_CUBIC = 1
   integer, parameter :: SCHEME_LINEAR = 2
   integer, parameter :: SCHEME_MONOTONE = 3
   
contains
   subroutine init_advection_schemes(u_scheme, t_scheme, tr_scheme)
      integer, intent(in) :: u_scheme, t_scheme, tr_scheme
      
      select case(u_scheme)
         case(SCHEME_CUBIC)
            uadvect_scheme => cubic_interp
         case(SCHEME_LINEAR)
            uadvect_scheme => linear_interp
         case default
            error stop "Unknown advection scheme"
      end select
      ! Similar for t_scheme and tr_scheme...
   end subroutine init_advection_schemes
end module advection_schemes
```

**Configuration:**
Add to `Model/model_setup`:
```
ADVECTION_U_SCHEME  = 1    # 1=cubic, 2=linear, 3=monotone
ADVECTION_T_SCHEME  = 1
ADVECTION_TR_SCHEME = 1
```

Add to `module_control.F90`:
```fortran
integer, parameter :: ADVECTION_U_SCHEME = 1
integer, parameter :: ADVECTION_T_SCHEME = 1  
integer, parameter :: ADVECTION_TR_SCHEME = 1
```

**Usage in sl_advection.F90:**
```fortran
use advection_schemes, only: uadvect_scheme
call uadvect_scheme(R_u, R_u_d, N_levels, i_d, j_d, k_d, s_x, s_y, s_z)
```

**Benefits:**
- Runtime configurability without recompilation
- Easy to add new advection schemes (e.g., monotone preserving, WENO)
- Type-safe via abstract interfaces
- Negligible performance overhead (<1%)

**Estimated Effort:** 4-6 hours

## 📋 Phase 4: Runtime Selection for Linear Solvers (MEDIUM PRIORITY)

**Current Status:** Hardcoded to use `bicgstab` (converted from LIN_SOLVER macro)

**Implementation:**

Create new module `Model/solver_selection.F90`:
```fortran
module solver_selection
   implicit none
   
   abstract interface
      subroutine solver_interface(P, R_p)
         real, dimension(:,:,:), intent(inout) :: P
         real, dimension(:,:,:), intent(in) :: R_p
      end subroutine solver_interface
   end interface
   
   procedure(solver_interface), pointer :: linear_solver => null()
   
   integer, parameter :: SOLVER_BICGSTAB = 1
   integer, parameter :: SOLVER_GCR = 2
   integer, parameter :: SOLVER_GMRES = 3
   
contains
   subroutine init_linear_solver(solver_choice)
      integer, intent(in) :: solver_choice
      
      select case(solver_choice)
         case(SOLVER_BICGSTAB)
            linear_solver => bicgstab
         case(SOLVER_GCR)
            linear_solver => gcr
         case(SOLVER_GMRES)
            linear_solver => gmres2_coef
         case default
            error stop "Unknown linear solver"
      end select
   end subroutine init_linear_solver
end module solver_selection
```

**Configuration:**
```fortran
! In module_control.F90
integer, parameter :: LINEAR_SOLVER_TYPE = 1  ! 1=BiCGStab, 2=GCR, 3=GMRES
```

**Usage:**
```fortran
subroutine solver()
   use solver_selection, only: linear_solver
   call linear_solver(P, R_p)
end subroutine
```

**Estimated Effort:** 3-4 hours

## 📋 Phase 5: Fix/Complete Broken Modules (LOW PRIORITY - OPTIONAL)

**Files Currently Excluded from Build:**

### 1. `helm_ops.F90` - Helmholtz Operator Module
**Status:** Incomplete/Broken - missing `helm_matrix` module

**Issues:**
- Variables undeclared: `Hm_dg`, `Hm_dv`, `Hm_u`, `Hm_v`, `Hm_w`, `hm_divu`, `Hm_thta`, `Hm_pi`, `Hm_ck`
- Variables undeclared: `dP_dx`, `dP_dy`, `dP_dz`
- Missing dependencies: `div_u`, `G_eta`, `exner`, `thta`

**Recommendation:** Leave excluded unless Helmholtz solver functionality is needed. Appears to be incomplete development code. If needed, create `helm_matrix` module to declare missing arrays or add them to `primary_fields` module.

### 2. `grad_subs.F90` - Gradient Subroutines
**Status:** Incomplete/Broken

**Issues:**
- `div_u` array undeclared
- Wrong array dimensions for `u`, `v`, `w`
- Only called from `helm_ops.F90` (also excluded)

**Recommendation:** Leave excluded. Only needed if `helm_ops` is restored.

### 3. `time_const.F90` - Time Constants
**Status:** Not a proper module

**Current Contents:**
```fortran
! useful time variables
integer, parameter :: secs_per_min = 60
integer, parameter :: secs_per_hr  = 3600
integer, parameter :: secs_per_day = 86400
```

**Options:**
1. Wrap in a proper module: `module time_constants`
2. Move constants to `params` module
3. Convert to Fortran `include` file (literal text inclusion)

**Recommendation:** Move to `params` module if needed, otherwise leave excluded.

**Estimated Effort:** 4-8 hours (if restoration is needed)

## 📋 Phase 6: Modernize Build System (OPTIONAL - FUTURE)

**Current:** Makefile with manual dependency tracking

**Future Options:**
- **CMake**: Industry standard, better dependency management, cross-platform
- **Meson**: Modern, fast, Python-based
- **fpm** (Fortran Package Manager): Fortran-specific, zero-config

**Example CMakeLists.txt:**
```cmake
cmake_minimum_required(VERSION 3.15)
project(HARMONNIC Fortran)

find_package(NetCDF REQUIRED COMPONENTS Fortran)

add_library(harmonnic_config
    Model/module_control.F90
    Model/module_array_def.F90
    Model/module_solver_config.F90
)

add_library(harmonnic_core
    Model/params.F90
    Model/grid.F90
    Model/fields.F90
)
target_link_libraries(harmonnic_core harmonnic_config NetCDF::NetCDF_Fortran)

add_executable(create_data Model/create_data.F90)
target_link_libraries(create_data harmonnic_core harmonnic_config)
```

**Benefits:**
- Automatic dependency tracking
- Better parallel compilation
- Cross-platform compatibility
- Integration with package managers

**Estimated Effort:** 8-12 hours

---

## Priority Roadmap

### Immediate (Required for Compilation)
1. ✅ **COMPLETED:** Remove preprocessor directives and create Fortran modules
2. ✅ **COMPLETED:** Convert array dimension macros to explicit bounds
3. ✅ **COMPLETED:** Replace advection and solver macros with direct calls
4. 🔧 **IN PROGRESS:** Fix multiple definition errors (remove include statements)

### Short Term (High Value)
5. 📋 Implement runtime advection scheme selection (procedure pointers)
6. 📋 Implement runtime solver selection (procedure pointers)

### Medium Term (Nice to Have)
7. 📋 Restore helm_ops/grad_subs if functionality needed
8. 📋 Add unit testing framework
9. 📋 Create NetCDF I/O abstraction layer

### Long Term (Future Work)
10. 📋 Modernize build system with CMake/Meson
11. 📋 Add CI/CD pipeline
12. 📋 Full modularization with minimal public APIs

---

## Testing Strategy

**For Each Refactoring Phase:**
1. Ensure code compiles without warnings (`-warn all`)
2. Run regression tests against baseline results
3. Verify bit-reproducibility where expected
4. Test all runtime configuration options
5. Benchmark performance (procedure pointers should add <1% overhead)

**Test Framework Options:**
- pFUnit for structured unit tests
- Simple Fortran test programs with manual assertions
- Minimal linkage tests per module

---

## Current Build Status

**Working:**
- ✅ All config modules compile (`module_control`, `module_array_def`, `module_solver_config`)
- ✅ Core modules compile (grid, fields, params, diagnostics, etc.)
- ✅ Decima neural network library integration
- ✅ NetCDF-Fortran linkage

**Issues:**
- 🔧 Multiple definition errors due to `include` statements in create_data.F90
- ❌ helm_ops.F90, grad_subs.F90, time_const.F90 excluded (incomplete/broken)

**Next Step:** Remove include statements from create_data.F90 and model.F90 to enable successful compilation

---

## Acceptance Criteria

### Phase 1 (COMPLETED ✅)
- ✅ No `#define` macros for array dimensions
- ✅ No preprocessor-based advection/solver selection
- ✅ Fortran parameter modules created and used
- ✅ -cpp flag removed from main compilation

### Phase 2 (IN PROGRESS 🔧)
- 🔧 Remove all `include` statements from entrypoint files
- 🔧 Successful compilation of create_data.exe
- 🔧 Successful compilation of model.exe

### Phase 3-6 (PLANNED 📋)
- 📋 Runtime configuration via procedure pointers
- 📋 Unit tests for core modules
- 📋 Documentation and CI integration