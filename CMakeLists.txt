cmake_minimum_required(VERSION 3.16)

project(cpp-fortran-bfgs
    VERSION 1.0.0
    DESCRIPTION "C++ - Fortran BFGS interoperability demo"
    LANGUAGES CXX Fortran
)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -std=f2008 -fimplicit-none -Wall -Wextra")
    set(CMAKE_Fortran_FLAGS_RELEASE "${CMAKE_Fortran_FLAGS_RELEASE} -O2")
    set(CMAKE_Fortran_FLAGS_DEBUG   "${CMAKE_Fortran_FLAGS_DEBUG} -g -O0 -fcheck=all -fbacktrace")
endif()

if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -Wextra -Wpedantic")
    set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} -O2 -DNDEBUG")
    set(CMAKE_CXX_FLAGS_DEBUG   "${CMAKE_CXX_FLAGS_DEBUG} -g -O0")
endif()

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

add_library(fortran_bfgs STATIC
    fortran/linalg.f90
    fortran/line_search.f90
    fortran/bfgs.f90
    fortran/objective.f90
)

target_include_directories(fortran_bfgs PUBLIC ${CMAKE_CURRENT_BINARY_DIR})

add_executable(bfgs_demo
    src/main.cpp
    src/wrapper.cpp
    src/objective.cpp
)

target_include_directories(bfgs_demo PRIVATE include)
target_link_libraries(bfgs_demo PRIVATE fortran_bfgs)
install(TARGETS bfgs_demo RUNTIME DESTINATION bin)
