cmake_minimum_required(VERSION 3.26)

project(
    elliptic
    LANGUAGES C
)

file(GENERATE OUTPUT ".gitignore" CONTENT "*")
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

set(CMAKE_BUILD_TYPE Release)
set(CMAKE_INTERPROCEDURAL_OPTIMIZATION ON)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_EXTENSIONS OFF)

add_subdirectory(
    "../rootfind" EXCLUDE_FROM_ALL
    "${CMAKE_CURRENT_BINARY_DIR}/rootfind"
)

add_library(
    elliptic STATIC
    "cei2.c"
    "elbdj2_all.c"
    "gelbd.c"
    "gelf.c"
    "gscd.c"
    "icelke.c"
    "qcei.c"
)

target_link_libraries(
    elliptic PRIVATE
    rootfind
)

target_include_directories(
    elliptic INTERFACE
    "${CMAKE_CURRENT_SOURCE_DIR}"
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
    "elliptic.pyx"
    LANGUAGE C
    OUTPUT_VARIABLE elliptic.pyx
)

Python_add_library(
    elliptic.pyd
    USE_SABI 3.9 WITH_SOABI
    "${elliptic.pyx}"
)

set_target_properties(
    elliptic.pyd PROPERTIES
    OUTPUT_NAME "elliptic"
    IMPORT_SUFFIX ".pyd.lib"
)

target_link_libraries(
    elliptic.pyd PRIVATE
    elliptic
    Python::NumPy
)
