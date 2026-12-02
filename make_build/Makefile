MPIF90 ?= mpif90
FFLAGS ?= -O2
CAF_LIB ?= $(shell $(MPIF90) -print-file-name=libcaf_shmem.a)

ifeq ($(shell uname -s),Darwin)
SDKROOT ?= $(shell xcrun --show-sdk-path)
ifneq ($(strip $(SDKROOT)),)
SDK_FLAGS := -isysroot "$(SDKROOT)"
endif
endif

# Set CAF_LIB to the full path of a compatible OpenCoarrays library to use MPI
# as the coarray transport. For Open MPI, OMPI_FC can select the GNU compiler.
SOURCES := $(addprefix ../src/,abort.f95 riemann_api.f95 riemann_sampler.f95 \
           riemann_exact.f95 riemann_solvers.f95 riemann.f95 flux.f95 \
           text_output.f95 cactuar.f95)

.PHONY: all clean
all: cactuarf

# Compile in module dependency order and use the same coarray ABI when linking.
cactuarf: $(SOURCES) Makefile
	@test -f "$(CAF_LIB)" || { echo "Coarray runtime unavailable. Set CAF_LIB to its full path or select a GNU compiler with libcaf_shmem." >&2; exit 1; }
	$(MPIF90) $(FFLAGS) -std=f2018 -fcoarray=lib $(SDK_FLAGS) $(LDFLAGS) -o $@ $(SOURCES) "$(CAF_LIB)" $(LDLIBS)

clean:
	$(RM) cactuarf *.mod *.smod
