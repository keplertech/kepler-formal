# Copyright 2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0

add_library(kepler_config INTERFACE)

target_include_directories(kepler_config
  INTERFACE
    ${CMAKE_CURRENT_SOURCE_DIR}
)
