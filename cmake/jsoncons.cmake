# jsoncons (header-only) provides JSON Schema draft 2020-12 validation.
# The pinned release is downloaded at configure time and checked against its SHA-256.
# To build offline, or with emcc, pass -DJSONCONS_INCLUDE_DIR=<jsoncons>/include.

set(JSONCONS_VERSION "1.10.0")
set(JSONCONS_SHA256 "c829350a2eece662beb378143e2ab1c1cbb07d703687bf168626665a8a7d8bc1")

if(NOT JSONCONS_INCLUDE_DIR)
  set(_jsoncons_root "${PROJECT_BINARY_DIR}/_deps/jsoncons")
  set(_jsoncons_include "${_jsoncons_root}/jsoncons-${JSONCONS_VERSION}/include")
  if(NOT EXISTS "${_jsoncons_include}/jsoncons/json.hpp")
    set(_jsoncons_archive "${_jsoncons_root}/jsoncons-${JSONCONS_VERSION}.tar.gz")
    message(STATUS "Downloading jsoncons ${JSONCONS_VERSION}...")
    file(DOWNLOAD
      "https://github.com/danielaparker/jsoncons/archive/refs/tags/v${JSONCONS_VERSION}.tar.gz"
      "${_jsoncons_archive}"
      EXPECTED_HASH SHA256=${JSONCONS_SHA256}
      STATUS _jsoncons_status)
    list(GET _jsoncons_status 0 _jsoncons_code)
    if(NOT _jsoncons_code EQUAL 0)
      message(FATAL_ERROR "Could not download jsoncons: ${_jsoncons_status}. "
        "Set JSONCONS_INCLUDE_DIR to an existing copy of jsoncons/include.")
    endif()
    execute_process(
      COMMAND "${CMAKE_COMMAND}" -E tar xzf "${_jsoncons_archive}"
      WORKING_DIRECTORY "${_jsoncons_root}"
      RESULT_VARIABLE _jsoncons_untar)
    if(NOT _jsoncons_untar EQUAL 0)
      message(FATAL_ERROR "Could not unpack ${_jsoncons_archive}")
    endif()
  endif()
  set(JSONCONS_INCLUDE_DIR "${_jsoncons_include}")
endif()
message(STATUS "jsoncons headers: ${JSONCONS_INCLUDE_DIR}")
