# Copyright 2024-2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0

file(REMOVE_RECURSE "${DST}")
file(MAKE_DIRECTORY "${DST}")
file(COPY "${SRC}/" DESTINATION "${DST}")
file(COPY "${NATIVE}" DESTINATION "${DST}")
# NajaEDA goes inside the package, as in an installed one.
file(COPY "${NAJAEDA_MODULE}" DESTINATION "${DST}/najaeda")
get_filename_component(module_name "${NAJAEDA_MODULE}" NAME)
execute_process(COMMAND "${PYTHON}" "${PROVIDER_HELPER}" --fixup-consumer
  "${DST}/najaeda/${module_name}" COMMAND_ERROR_IS_FATAL ANY)
set(SRC "${NAJAEDA_SOURCES}")
set(DST "${DST}/najaeda")
include("${CMAKE_CURRENT_LIST_DIR}/../../src/python/StageNajaeda.cmake")
