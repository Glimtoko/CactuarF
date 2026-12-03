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

find_package(OpenMP COMPONENTS Fortran)
if(TARGET OpenMP::OpenMP_Fortran)
    target_link_libraries(cactuarf PRIVATE OpenMP::OpenMP_Fortran)
endif()
