cmake_minimum_required(VERSION 3.26)

project(
    elliptic
    LANGUAGES C
)

file(GENERATE OUTPUT ".gitignore" CONTENT "*")
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

set(CMAKE_INTERPROCEDURAL_OPTIMIZATION ON)
set(CMAKE_BUILD_TYPE Release)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_EXTENSIONS OFF)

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

add_subdirectory(
    "../rootfind"
    "${CMAKE_CURRENT_BINARY_DIR}/rootfind"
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

if(PROJECT_IS_TOP_LEVEL AND Python_FOUND)
    list(
        APPEND CMAKE_MODULE_PATH
        "${Python_SITEARCH}/cython_cmake/cmake"
    )

    find_package(Cython MODULE)

    if(Cython_FOUND)
        include(UseCython)

        cython_transpile(
            "elliptic.pyx"
            OUTPUT_VARIABLE elliptic.pyx
        )

        Python_add_library(
            elliptic.pyd MODULE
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
    endif()
endif()
