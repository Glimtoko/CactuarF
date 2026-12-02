set(MY_SRC   abort.f95
             riemann_api.f95
             riemann_sampler.f95
             riemann.f95
             cactuar.f95
             flux.f95
             riemann_exact.f95
             riemann_solvers.f95
             text_output.f95
             CACHE INTERNAL "")
add_executable(cactuarf "${MY_SRC}")

if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    set(CACTUAR_COARRAY_LIBRARY "" CACHE FILEPATH "GNU Fortran coarray runtime library")
    set(coarray_runtime "${CACTUAR_COARRAY_LIBRARY}")
    if(NOT coarray_runtime)
        execute_process(COMMAND "${CMAKE_Fortran_COMPILER}" -print-file-name=libcaf_shmem.a
                        OUTPUT_VARIABLE coarray_runtime OUTPUT_STRIP_TRAILING_WHITESPACE)
    endif()

    if(IS_ABSOLUTE "${coarray_runtime}" AND EXISTS "${coarray_runtime}")
        target_compile_options(cactuarf PRIVATE -fcoarray=lib)
        target_link_libraries(cactuarf PRIVATE "${coarray_runtime}")
    elseif(CACTUAR_COARRAY_LIBRARY)
        message(FATAL_ERROR "Coarray runtime library not found: ${CACTUAR_COARRAY_LIBRARY}")
    else()
        message(STATUS "Shared-memory coarray runtime unavailable. Building for one image.")
        target_compile_options(cactuarf PRIVATE -fcoarray=single)
    endif()
endif()
