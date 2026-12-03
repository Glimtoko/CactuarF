LOCAL_LFORTRAN := $(wildcard ../../builds/lfortran/build/llvm11/src/bin/lfortran)
LFORTRAN ?= $(if $(LOCAL_LFORTRAN),$(LOCAL_LFORTRAN),lfortran)
OMP_LIB_DIR ?= $(abspath ../../builds/lfortran/.pixi/envs/llvm11/lib)
FFLAGS ?=

.PHONY: all clean
all: openmp_while_repro.out openmp_concurrent_repro.out

.DELETE_ON_ERROR:
%.out: %.f90 Makefile
	$(LFORTRAN) --openmp --openmp-lib-dir="$(OMP_LIB_DIR)" $(FFLAGS) "$<" -o "$@"

clean:
	$(RM) openmp_while_repro.out openmp_concurrent_repro.out
