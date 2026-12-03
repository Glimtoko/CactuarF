cmake_minimum_required(VERSION 3.1)

project(cactuarf VERSION 1.0
        DESCRIPTION "Cactuar Godonov Solver"
        LANGUAGES Fortran)
enable_language(Fortran)

# The DO CONCURRENT reduction requires Fortran 2023.
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -std=f2023")
endif()

find_package(PFUNIT CONFIG)

# Source code
add_subdirectory(src)
