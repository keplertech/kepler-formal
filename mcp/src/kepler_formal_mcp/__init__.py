# Copyright 2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0

"""Local MCP integration for the native kepler-formal checker."""

from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("kepler-formal-mcp")
except PackageNotFoundError:  # source-tree imports before installation
    __version__ = "development"
