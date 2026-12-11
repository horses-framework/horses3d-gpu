#################################################################################
##	Makefile for the NaNResiduals unit test.
##
##	It includes the solver Makefile, so it uses the same compiler, flags and
##	external libraries (COMPILER, MODE, COMM, WITH_METIS, EXTRA_FFLAGS, ...)
##	that were used to build HORSES3D. It tests ComputeMaxResiduals, so it links
##	the Navier-Stokes libraries: build the solver with "make ns" first.
##
##	Usage (from this folder, after building the solver):
##	   make unittest     COMPILER=gfortran COMM=SEQUENTIAL   (build)
##	   make run-unittest COMPILER=gfortran COMM=SEQUENTIAL   (build and run)
#################################################################################
HOME_DIR ?= ../../..
include $(HOME_DIR)/Makefile

PROG_UNITTEST := TestNaNResiduals
LIBS_UNITTEST := $(HORSES_LIBS_NS) $(PROBLEM_LIB_NS)
# Runtime search path for shared external libraries (e.g. HDF5 when WITH_HDF5=YES)
RPATH_UNITTEST := -Wl,-rpath,$(abspath $(HOME_DIR)/lib)
ifdef HDF5_DIR
   RPATH_UNITTEST += -Wl,-rpath,$(HDF5_DIR)/lib
endif

.DEFAULT_GOAL := unittest
unittest: ./bin/$(PROG_UNITTEST)

./bin/$(PROG_UNITTEST): ./src/$(PROG_UNITTEST).f90 FORCE
	@mkdir -p ./bin ./build
	$(FC) $(FFLAGS) $(MACROS) -DNAVIERSTOKES $(INCLUDE) $(INCLUDE)_ns $(EXTLIB_INC) $(MOD_FLAG) ./build -o $@ $< $(LIBS_UNITTEST) $(LIBS) $(RPATH_UNITTEST)

run-unittest: unittest
	./bin/$(PROG_UNITTEST)

.PHONY: unittest run-unittest
