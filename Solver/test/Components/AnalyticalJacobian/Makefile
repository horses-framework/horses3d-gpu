#################################################################################
##	Makefile for the AnalyticalJacobian unit test.
##
##	It includes the solver Makefile, so it uses the same compiler, flags and
##	external libraries that were used to build HORSES3D. It needs the NS solver
##	(make ns): it links the NS libraries, the default problem file library and
##	the NS solver objects except main.o (for ComputeTimeDerivative).
##
##	Usage (from this folder, after building the solver with make ns):
##	   make unittest     COMPILER=gfortran COMM=SEQUENTIAL   (build)
##	   make run-unittest COMPILER=gfortran COMM=SEQUENTIAL   (build and run)
#################################################################################
HOME_DIR ?= ../../..
include $(HOME_DIR)/Makefile

PROG_UNITTEST := TestAnalyticalJacobian
CONTROL_FILES := AnalyticalJacobian.control AnalyticalJacobian_BCs.control AnalyticalJacobian_Warped.control AnalyticalJacobian_WarpedLGL.control \
                 AnalyticalJacobian_BR1.control AnalyticalJacobian_IP_NonUniform.control \
                 AnalyticalJacobian_BR2_BCs.control AnalyticalJacobian_BR2_Warped.control AnalyticalJacobian_BR2_WarpedLGL.control
# With COMM=PARALLEL, the cases also run on 2 processes (MPI faces), compared with the serial runs
CONTROL_MPI   := $(CONTROL_FILES)
MPIEXEC_UNITTEST ?= mpiexec --oversubscribe
NS_SOLVER_DIR := $(HOME_DIR)/src/NavierStokesSolver
OBJS_SOLVER   := $(filter-out %/main.o,$(wildcard $(NS_SOLVER_DIR)/build/*.o))
# Runtime search path for shared libraries (problem file, and HDF5 when WITH_HDF5=YES)
RPATH_UNITTEST := -Wl,-rpath,$(abspath $(HOME_DIR)/lib)
ifdef HDF5_DIR
   RPATH_UNITTEST += -Wl,-rpath,$(HDF5_DIR)/lib
endif

.DEFAULT_GOAL := unittest
unittest: ./bin/$(PROG_UNITTEST)

./bin/$(PROG_UNITTEST): ./src/$(PROG_UNITTEST).f90 FORCE
	@mkdir -p ./bin ./build
	$(FC) $(FFLAGS) -DNAVIERSTOKES $(MACROS) $(INCLUDE) $(INCLUDE)_ns -I$(NS_SOLVER_DIR)/include $(EXTLIB_INC) $(MOD_FLAG) ./build \
	   -o $@ $< $(OBJS_SOLVER) $(HORSES_LIBS_NS) $(PROBLEM_LIB_NS) $(LIBS) $(RPATH_UNITTEST)

#
#  Spalart-Allmaras version (needs make nssa)
#  ------------------------------------------
PROG_UNITTEST_NSSA := TestAnalyticalJacobian_nssa
CONTROL_FILES_NSSA := AnalyticalJacobian_NSSA.control AnalyticalJacobian_NSSA_BR1.control \
                      AnalyticalJacobian_NSSA_WallModel.control AnalyticalJacobian_NSSA_WallModel_BR1.control \
                      AnalyticalJacobian_NSSA_BR1_NonUniform.control \
                      AnalyticalJacobian_NSSA_P0_IP.control AnalyticalJacobian_NSSA_P0_WallModel.control \
                      AnalyticalJacobian_NSSA_BR2.control AnalyticalJacobian_NSSA_BR2_WarpedLGL.control \
                      AnalyticalJacobian_NSSA_WallModel_BR2.control AnalyticalJacobian_NSSA_P0_BR2.control AnalyticalJacobian_NSSA_P0_WallModel_BR2.control
CONTROL_MPI_NSSA   := AnalyticalJacobian_NSSA_BR1.control AnalyticalJacobian_NSSA_BR2.control
NSSA_SOLVER_DIR    := $(HOME_DIR)/src/NavierStokesSolverRANS
OBJS_SOLVER_NSSA   := $(NSSA_SOLVER_DIR)/build/SpatialDiscretization.o

unittest-nssa: ./bin/$(PROG_UNITTEST_NSSA)

./bin/$(PROG_UNITTEST_NSSA): ./src/$(PROG_UNITTEST).f90 FORCE
	@mkdir -p ./bin ./build_nssa
	$(FC) $(FFLAGS) -DNAVIERSTOKES -DSPALARTALMARAS $(MACROS) $(INCLUDE) $(INCLUDE)_nssa -I$(NSSA_SOLVER_DIR)/include $(EXTLIB_INC) $(MOD_FLAG) ./build_nssa \
	   -o $@ $< $(OBJS_SOLVER_NSSA) $(HORSES_LIBS_NSSA) $(PROBLEM_LIB_NSSA) $(LIBS) $(RPATH_UNITTEST)

run-unittest-nssa: unittest-nssa
	@mkdir -p ./RESULTS ./MESH
	@set -e; for f in $(CONTROL_FILES_NSSA); do echo "Running $$f"; ./bin/$(PROG_UNITTEST_NSSA) $$f; done
ifeq ($(COMM),PARALLEL)
	@set -e; for f in $(CONTROL_MPI_NSSA); do echo "Running $$f on 2 MPI processes"; $(MPIEXEC_UNITTEST) -n 2 ./bin/$(PROG_UNITTEST_NSSA) $$f; done
endif

run-unittest: unittest
	@mkdir -p ./RESULTS ./MESH
	@set -e; for f in $(CONTROL_FILES); do echo "Running $$f"; ./bin/$(PROG_UNITTEST) $$f; done
ifeq ($(COMM),PARALLEL)
	@set -e; for f in $(CONTROL_MPI); do echo "Running $$f on 2 MPI processes"; $(MPIEXEC_UNITTEST) -n 2 ./bin/$(PROG_UNITTEST) $$f; done
endif

.PHONY: unittest run-unittest unittest-nssa run-unittest-nssa
