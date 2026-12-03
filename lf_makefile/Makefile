# The local development build supports OPEN(NEWUNIT=...).
LOCAL_LFORTRAN := $(wildcard ../../builds/lfortran/build/llvm11/src/bin/lfortran)
LFORTRAN ?= $(if $(LOCAL_LFORTRAN),$(LOCAL_LFORTRAN),lfortran)
FFLAGS ?=
OPENMP ?= 0
METAL ?= 1
OMP_LIB_DIR ?= $(abspath ../../builds/lfortran/.pixi/envs/llvm11/lib)

ifeq ($(OPENMP),1)
OPENMP_FLAGS := --openmp --openmp-lib-dir="$(OMP_LIB_DIR)"
endif

ifeq ($(METAL),1)
OPENMP_FLAGS += --gpu=metal
endif

SOURCES := abort riemann_api riemann_sampler riemann_exact riemann_solvers \
           riemann flux text_output cactuar
STAGED_SOURCES := $(addprefix build/,$(addsuffix .f90,$(SOURCES)))

.PHONY: all clean
all: cactuarf

.DELETE_ON_ERROR:
cactuarf: $(STAGED_SOURCES) Makefile
	$(LFORTRAN) --backend=llvm $(OPENMP_FLAGS) $(FFLAGS) -Jbuild -Ibuild -o $@ $(STAGED_SOURCES) $(LDFLAGS) $(LDLIBS)

# The LFortran driver recognizes .f90 as free-form source.
build/%.f90: ../src/%.f95 Makefile
	mkdir -p build
	cp "$<" "$@"

clean:
	$(RM) cactuarf $(STAGED_SOURCES) build/*.mod build/*.smod build/*.o
