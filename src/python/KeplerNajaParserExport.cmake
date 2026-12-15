# Copyright 2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0

# Given to the NajaEDA build of a Windows Python package as
# CMAKE_PROJECT_naja_INCLUDE. Kepler Formal reads captured assertions through
# the SystemVerilog parser inside naja_python.dll: it needs that DLL to export
# the parser and the package to ship the parser's headers. NajaEDA's own build
# does both on Linux and macOS only.
if(NOT WIN32)
  return()
endif()

function(kepler_export_naja_parser)
  if(NOT BUILD_NAJA_PYTHON)
    return()
  endif()
  # CMake exports from a DLL the symbols of the DLL's own objects. List the
  # parser's among them, as NajaEDA does for its embedded components.
  target_sources(naja_python PRIVATE $<TARGET_OBJECTS:slang_slang>)

  get_target_property(slang_source_dir slang_slang SOURCE_DIR)
  get_target_property(slang_binary_dir slang_slang BINARY_DIR)
  install(DIRECTORY ${slang_source_dir}/../include/slang ${slang_binary_dir}/slang
    DESTINATION najaeda/sdk/slang/include
    FILES_MATCHING PATTERN "*.h")
  install(FILES
    ${slang_source_dir}/../external/boost_unordered.hpp
    ${slang_source_dir}/../external/boost_concurrent.hpp
    ${slang_source_dir}/../external/expected.hpp
    ${slang_source_dir}/../external/BS_thread_pool.hpp
    DESTINATION najaeda/sdk/slang/include)
  # One file per configuration: the definitions differ between them.
  file(GENERATE OUTPUT ${CMAKE_BINARY_DIR}/kepler_slang_definitions_$<CONFIG>.txt
    CONTENT "$<JOIN:$<TARGET_PROPERTY:slang_slang,INTERFACE_COMPILE_DEFINITIONS>,\n>\n")
  install(FILES ${CMAKE_BINARY_DIR}/kepler_slang_definitions_$<CONFIG>.txt
    DESTINATION najaeda/sdk/slang RENAME slang_definitions.txt)
endfunction()

# The targets exist only once the whole project is read.
cmake_language(DEFER DIRECTORY "${CMAKE_SOURCE_DIR}" CALL kepler_export_naja_parser)
