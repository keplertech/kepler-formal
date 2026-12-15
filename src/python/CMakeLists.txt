# Copyright 2024-2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0

execute_process(
  COMMAND git rev-parse --short=12 HEAD
  WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
  OUTPUT_VARIABLE KEPLER_FORMAL_GIT_HASH
  OUTPUT_STRIP_TRAILING_WHITESPACE
  ERROR_QUIET
)
if(NOT KEPLER_FORMAL_GIT_HASH)
  set(KEPLER_FORMAL_GIT_HASH "unknown")
endif()

add_library(kepler_borrowed_designs STATIC KeplerBorrowedDesigns.cpp KeplerNajaState.cpp)
target_include_directories(kepler_borrowed_designs PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(kepler_borrowed_designs PUBLIC kepler_verification_support)
target_link_libraries(kepler_borrowed_designs PRIVATE kepler_sva)
if(WIN32)
  target_sources(kepler_borrowed_designs PRIVATE KeplerParserConstants.cpp)
endif()

Python3_add_library(kepler_formal_native MODULE WITH_SOABI PyKeplerFormal.cpp KeplerNajaRuntime.cpp)
set_target_properties(kepler_formal_native PROPERTIES
  OUTPUT_NAME _native
  CXX_VISIBILITY_PRESET hidden
  VISIBILITY_INLINES_HIDDEN ON
)
target_compile_definitions(kepler_formal_native PRIVATE
  KEPLER_FORMAL_VERSION="${PROJECT_VERSION}"
  KEPLER_FORMAL_GIT_HASH="${KEPLER_FORMAL_GIT_HASH}"
)
target_include_directories(kepler_formal_native PRIVATE ${PROJECT_SOURCE_DIR}/src/bin)
target_link_libraries(kepler_formal_native PRIVATE
  kepler_borrowed_designs
  naja_python
  Python3::Module
)
najaeda_fixup_consumer(kepler_formal_native)

if(APPLE)
  set_target_properties(kepler_formal_native PROPERTIES
    INSTALL_RPATH "@loader_path;@loader_path/../najaeda")
elseif(UNIX)
  set_target_properties(kepler_formal_native PROPERTIES
    INSTALL_RPATH "$ORIGIN;$ORIGIN/../najaeda")
endif()

install(TARGETS
  kepler_formal_native
  LIBRARY DESTINATION kepler_formal COMPONENT python
  RUNTIME DESTINATION kepler_formal COMPONENT python
  PUBLIC_HEADER DESTINATION kepler_formal/include
  COMPONENT python-headers
)
if(APPLE)
  # The provider fixup ad-hoc signs the module after linking. Installing
  # rewrites its RPATH, which invalidates that signature, and Apple Silicon
  # then kills the importing process. Sign the installed copy again.
  install(CODE "execute_process(COMMAND codesign --force --sign -
      \"\${CMAKE_INSTALL_PREFIX}/kepler_formal/$<TARGET_FILE_NAME:kepler_formal_native>\"
      COMMAND_ERROR_IS_FATAL ANY)"
    COMPONENT python)
endif()

install(
  DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/kepler_formal
  DESTINATION .
  COMPONENT python
  PATTERN "__pycache__" EXCLUDE
  PATTERN "*.pyc" EXCLUDE
)
# NajaEDA's Python package travels inside this one, as kepler_formal.najaeda:
# its Python files and its extension module. The Naja libraries that module and
# the extension above link are copied in by the wheel repair; until then they
# are those of the provider.
install(CODE "set(SRC \"${PROJECT_SOURCE_DIR}/thirdparty/naja/src/najaeda/najaeda\")
    set(DST \"\${CMAKE_INSTALL_PREFIX}/kepler_formal/najaeda\")
    include(\"${CMAKE_CURRENT_SOURCE_DIR}/StageNajaeda.cmake\")"
  COMPONENT python)
install(
  FILES
    ${NajaEDA_EXTENSION}
    ${PROJECT_SOURCE_DIR}/thirdparty/naja/LICENSE
    ${PROJECT_SOURCE_DIR}/thirdparty/naja/AUTHORS
  DESTINATION kepler_formal/najaeda
  COMPONENT python
)
if(APPLE)
  get_filename_component(najaeda_extension_name "${NajaEDA_EXTENSION}" NAME)
  install(CODE "execute_process(COMMAND \"${Python3_EXECUTABLE}\"
      \"${CMAKE_CURRENT_SOURCE_DIR}/naja_provider.py\" --fixup-consumer
      \"\${CMAKE_INSTALL_PREFIX}/kepler_formal/najaeda/${najaeda_extension_name}\"
      COMMAND_ERROR_IS_FATAL ANY)"
    COMPONENT python)
endif()
