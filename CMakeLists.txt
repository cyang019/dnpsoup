cmake_minimum_required (VERSION 3.6.0)
project (dnpsoup 
  LANGUAGES CXX
  VERSION 0.2.2)
enable_language(CXX)

message(STATUS "Project dnpsoup...")

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED True)

if(MSVC)
  set(CMAKE_WINDOWS_EXPORT_ALL_SYMBOLS ON)
  message(STATUS "CMAKE_BINARY_DIR: ${CMAKE_BINARY_DIR}")
  if (NOT CMAKE_ARCHIVE_OUTPUT_DIRECTORY)
    set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/out")
  endif()
  if (NOT CMAKE_LIBRARY_OUTPUT_DIRECTORY)
    set(CMAKE_LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/out")
  endif()
  if (NOT CMAKE_RUNTIME_OUTPUT_DIRECTORY)
    set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/out")
  endif()
endif()

# The input schema version is reported by `dnpsoup_exec --version`.
file(READ "${CMAKE_CURRENT_LIST_DIR}/schema/dnpsoup-input.schema.json" _dnpsoup_schema_json)
string(REGEX MATCH "\"x-dnpsoup-schema-version\"[ \t]*:[ \t]*\"([^\"]+)\"" _ "${_dnpsoup_schema_json}")
set(DNPSOUP_SCHEMA_VERSION "${CMAKE_MATCH_1}")
if(NOT DNPSOUP_SCHEMA_VERSION)
  message(FATAL_ERROR "Cannot read x-dnpsoup-schema-version from schema/dnpsoup-input.schema.json")
endif()

configure_file(${CMAKE_CURRENT_LIST_DIR}/configure_dnpsoup.h.in ${PROJECT_BINARY_DIR}/configure_dnpsoup.h)
message( STATUS "configure_dnpsoup.h => ${PROJECT_BINARY_DIR}" )
include_directories(${PROJECT_BINARY_DIR})

# Input validation: the JSON Schemas in schema/ are compiled into dnpsoup_core.
include(cmake/jsoncons.cmake)
include(cmake/embed_schemas.cmake)
dnpsoup_embed_schemas(${PROJECT_BINARY_DIR}/dnpsoup_schemas.h)

#if(USE_EMCC)
  #message(STATUS "build OpenBLAS from source...")
  #set(OpenBLAS_VERSION "0.3.7")
  #add_subdirectory("OpenBLAS-${OpenBLAS_VERSION}")
#endif()
add_subdirectory("matrix/matrix_impl")
add_subdirectory("dnpsoup_impl")

set(CMAKE_VERBOSE_MAKEFILE ON)
if(NOT USE_EMCC)
  add_subdirectory("dnpsoup_cli")
  option(BUILD_TESTS "build unittests as well for dnpsoup" ON)
else()
  option(BUILD_TESTS "build unittests as well for dnpsoup" OFF)
endif()

# Release bundle: with DNPSOUP_BUNDLE=ON, `cmake --install <build> --prefix <dir>`
# puts dnpsoup_exec, its libraries and every non-system library they load into
# one folder that runs from anywhere. See .github/workflows/release.yml.
option(DNPSOUP_BUNDLE "install dnpsoup_exec as a relocatable folder" OFF)
if(DNPSOUP_BUNDLE AND NOT USE_EMCC)
  if(CMAKE_VERSION VERSION_LESS 3.21)
    message(FATAL_ERROR "DNPSOUP_BUNDLE needs CMake 3.21 or newer.")
  endif()
  if(APPLE)
    set(_dnpsoup_origin "@loader_path")
    # Accelerate and libc++ ship with macOS.
    set(_dnpsoup_system_paths "^/System/" "^/usr/lib/")
  else()
    set(_dnpsoup_origin "$ORIGIN")
    # On Linux, BLAS/LAPACK also live under /usr/lib*, so exclude by name only.
    set(_dnpsoup_system_paths "[Ww]indows[/\\\\][Ss]ystem32")
  endif()
  set_target_properties(dnpsoup_exec dnpsoup_core matrix
    PROPERTIES INSTALL_RPATH "${_dnpsoup_origin}")
  if(NOT APPLE AND NOT WIN32)
    # DT_RPATH (unlike RUNPATH) also applies to the libraries those libraries
    # load, e.g. libopenblas -> libgfortran, so all of them resolve from $ORIGIN.
    target_link_options(dnpsoup_exec PRIVATE "LINKER:--disable-new-dtags")
  endif()
  install(TARGETS dnpsoup_exec dnpsoup_core matrix
    RUNTIME_DEPENDENCY_SET dnpsoup_runtime_deps
    RUNTIME DESTINATION .
    LIBRARY DESTINATION .
    # Windows import libraries (.lib) are only for linking against the DLLs.
    ARCHIVE DESTINATION lib EXCLUDE_FROM_ALL)
  # Windows has no rpath: the folders holding DLLs such as libopenblas.dll
  # must be named, e.g. -DDNPSOUP_BUNDLE_DLL_DIRS=<OpenBLAS>/bin.
  set(DNPSOUP_BUNDLE_DLL_DIRS "" CACHE STRING "folders to search for the DLLs dnpsoup loads")
  set(_dnpsoup_dll_dirs)
  if(DNPSOUP_BUNDLE_DLL_DIRS)
    set(_dnpsoup_dll_dirs DIRECTORIES ${DNPSOUP_BUNDLE_DLL_DIRS})
  endif()
  # Leave out what every machine has: the C/C++ runtime and OS frameworks.
  install(RUNTIME_DEPENDENCY_SET dnpsoup_runtime_deps
    DESTINATION .
    ${_dnpsoup_dll_dirs}
    PRE_EXCLUDE_REGEXES
      "^(lib)?(dnpsoup_core|matrix)[.]"
      "^ld-linux" "^linux-vdso" "^lib(c|m|dl|rt|pthread|util|resolv)[.]so"
      "^lib(stdc[+][+]|gcc_s)[.]so"
      "api-ms-" "ext-ms-"
    POST_EXCLUDE_REGEXES ${_dnpsoup_system_paths})
  if(WIN32)
    # The Visual C++ runtime (msvcp140.dll, vcruntime140*.dll) is not on every
    # Windows machine, so ship it next to dnpsoup_exec.exe; the Universal CRT
    # is part of Windows 10 and newer.
    set(CMAKE_INSTALL_SYSTEM_RUNTIME_DESTINATION .)
    set(CMAKE_INSTALL_UCRT_LIBRARIES OFF)
    include(InstallRequiredSystemLibraries)
  endif()
  install(FILES LICENSE DESTINATION . RENAME LICENSE-dnpsoup.txt)
  install(FILES matrix/LICENSE DESTINATION . RENAME LICENSE-matrix.txt)
endif()

if(BUILD_TESTS)
  enable_testing()
  message(STATUS "build unittests for dnpsoup...")
  add_subdirectory(tests)

  include(cmake/googletest.cmake)
  fetch_googletest(
    ${PROJECT_SOURCE_DIR}/cmake
    ${PROJECT_BINARY_DIR}/googletest
    )
endif()

