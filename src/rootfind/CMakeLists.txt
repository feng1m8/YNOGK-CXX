cmake_minimum_required(VERSION 3.26)

project(
    rootfind
    LANGUAGES C
    VERSION "1.18.1"
)

file(GENERATE OUTPUT ".gitignore" CONTENT "*")
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

set(CMAKE_BUILD_TYPE Release)
set(CMAKE_INTERPROCEDURAL_OPTIMIZATION ON)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_EXTENSIONS OFF)

file(
    REAL_PATH "../../extra/rootfind"
    ROOTFIND_CURRENT_SOURCE_DIR
)

add_library(
    rootfind STATIC
    "${ROOTFIND_CURRENT_SOURCE_DIR}/bisect.c"
    "${ROOTFIND_CURRENT_SOURCE_DIR}/brenth.c"
    "${ROOTFIND_CURRENT_SOURCE_DIR}/brentq.c"
    "${ROOTFIND_CURRENT_SOURCE_DIR}/ridder.c"
)

target_include_directories(
    rootfind INTERFACE
    "${ROOTFIND_CURRENT_SOURCE_DIR}"
)
