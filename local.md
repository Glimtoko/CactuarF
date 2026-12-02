# Build and run CactuarF on this MacBook

Run these commands from the repository root. This Apple Silicon Mac has Homebrew
GNU Fortran 16 at `/opt/homebrew/bin/gfortran-16` and CMake on `PATH`.

## Configure and build

```sh
cmake -S . -B build/macos-coarray \
  -DCMAKE_Fortran_COMPILER=/opt/homebrew/bin/gfortran-16 \
  -DCMAKE_OSX_SYSROOT="$(xcrun --show-sdk-path)"
cmake --build build/macos-coarray
```

CMake finds the compiler's bundled `libcaf_shmem.a` for multi-image execution.
Use a new build directory if an existing CMake cache was configured with another
Fortran compiler.

## Run the example

```sh
GFORTRAN_NUM_IMAGES=4 ./build/macos-coarray/src/cactuarf example/example.in
```

The banner should report `Coarray images: 4`. Set `GFORTRAN_NUM_IMAGES=1` to run
on one image. Image 1 writes the combined results to `output.f001.csv` in the
current directory, replacing the file on each run.

If the banner reports only one image when you request four, check that CMake used
the Homebrew compiler and that the following command prints a full library path:

```sh
/opt/homebrew/bin/gfortran-16 -print-file-name=libcaf_shmem.a
```
