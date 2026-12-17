cmake_minimum_required(VERSION 3.26)

project(
    "YNOGK-CXX"
    LANGUAGES CXX C
)

file(GENERATE OUTPUT ".gitignore" CONTENT "*")
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

set(CMAKE_BUILD_TYPE Release)
set(CMAKE_INTERPROCEDURAL_OPTIMIZATION ON)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_C_STANDARD 11)
set(CMAKE_C_EXTENSIONS OFF)

add_subdirectory("src/elliptic" EXCLUDE_FROM_ALL)
add_subdirectory("src/solve2345" EXCLUDE_FROM_ALL)

add_library(
    ynogk_cxx STATIC
    "src/ynogk_cxx/ellCarlsons.cxx"
    "src/ynogk_cxx/ellfunctions.cxx"
    "src/ynogk_cxx/rmu_tps.cxx"
    "YNOGK/common_src/ellCarlsons.c"
    "YNOGK/common_src/Carlsons.c"
    "YNOGK/common_src/particle.c"
    "YNOGK/common_src/rmu_tps.c"
    "src/radius.cxx"
    "src/radius.cxx"
    "src/theta.cxx"
    "src/impl.cxx"
    "src/particle.cxx"
    "src/ynogk_cxx/root34.cxx"
)

target_include_directories(
    ynogk_cxx PUBLIC
    "include"
    "YNOGK/common_src"
    "src/ynogk_cxx"
)

target_link_libraries(
    ynogk_cxx
    INTERFACE elliptic
    PRIVATE solve2345
)

find_package(
    Python COMPONENTS
    Development.SABIModule
    NumPy
)

if(NOT Python_FOUND)
    return()
endif()

list(
    APPEND CMAKE_MODULE_PATH
    "${Python_SITEARCH}/cython_cmake/cmake"
)

find_package(Cython MODULE)

if(NOT Cython_FOUND)
    return()
endif()

include(UseCython)

cython_transpile(
    "src/ynogk.pyx"
    LANGUAGE CXX
    INCLUDE_DIRECTORIES "src/elliptic"
    OUTPUT_VARIABLE ynogk.pyx
)

Python_add_library(
    ynogk
    USE_SABI 3.9 WITH_SOABI
    "${ynogk.pyx}"
)

target_link_libraries(
    ynogk PRIVATE
    ynogk_cxx
    Python::NumPy
)

install(
    TARGETS ynogk
    DESTINATION "."
)
