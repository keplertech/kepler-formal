# Copyright 2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0

# Copy NajaEDA's Python files from SRC to DST, where they are the package
# kepler_formal.najaeda. Its modules import each other by the package's own
# name, which changes with the move.
file(COPY "${SRC}/" DESTINATION "${DST}"
  FILES_MATCHING PATTERN "*.py"
  PATTERN "docs" EXCLUDE
  PATTERN "__pycache__" EXCLUDE)
file(GLOB_RECURSE python_files "${DST}/*.py")
foreach(python_file IN LISTS python_files)
  file(READ "${python_file}" contents)
  string(REPLACE "from najaeda import" "from kepler_formal.najaeda import"
    renamed "${contents}")
  string(REPLACE "from najaeda." "from kepler_formal.najaeda." renamed "${renamed}")
  if(NOT renamed STREQUAL contents)
    file(WRITE "${python_file}" "${renamed}")
  endif()
endforeach()
