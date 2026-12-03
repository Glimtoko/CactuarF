LFORTRAN ?= /opt/homebrew/bin/lfortran
FFLAGS ?=
CAFFEINE_BUILD ?= ../../caffeine/build
CAFFEINE_LIBDIR ?= $(CAFFEINE_BUILD)/cmake
GASNET_LIBDIR ?= $(CAFFEINE_BUILD)/dependencies/GASNet-stable/smp-conduit
CAFFEINE_LIBS ?= -lcaffeine-smp-seq -lgasnet-smp-seq

# List module sources before the units that import them.
SOURCES := $(addprefix ../src/,abort.f95 riemann_api.f95 riemann_sampler.f95 \
           riemann_exact.f95 riemann_solvers.f95 riemann.f95 flux.f95 \
           text_output.f95 cactuar.f95)
STAGED_SOURCES := $(patsubst ../src/%.f95,build/%.f90,$(SOURCES))

.PHONY: all clean
all: cactuarf

.DELETE_ON_ERROR:
cactuarf: $(STAGED_SOURCES) Makefile
	$(LFORTRAN) --backend=llvm --coarray $(FFLAGS) -Jbuild -Ibuild -o $@ $(STAGED_SOURCES) \
	    $(LDFLAGS) -L"$(CAFFEINE_LIBDIR)" -L"$(GASNET_LIBDIR)" $(CAFFEINE_LIBS) $(LDLIBS)

# LFortran's multi-file driver recognizes free-form inputs with .f90 suffixes.
build/%.f90: ../src/%.f95
	mkdir -p build
	cp "$<" "$@"

clean:
	$(RM) cactuarf build/*.f90 build/*.mod build/*.smod build/*.o
