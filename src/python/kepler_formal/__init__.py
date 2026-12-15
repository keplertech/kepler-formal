# Copyright 2024-2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0

"""Native Python interface for Kepler Formal."""

from __future__ import annotations

# NajaEDA travels inside this package: the netlist library every design is
# held in, built from this package's own sources. The extension loads first:
# it brings the Naja libraries that the NajaEDA module shares with it. A
# NajaEDA installed on its own is another runtime, and its designs are not
# accepted here.
from . import _native as _native
from . import najaeda as najaeda

from ._version import git_hash, version
from .api import (
    DesignFormat,
    NativeDesign,
    PropertyCheckOptions,
    SecEncoding,
    SecEngine,
    Solver,
    VerificationMode,
    VerificationOptions,
    check_properties,
    from_najaeda,
    load_design,
    property_checking_available,
    verify_designs,
)
from .result import (
    OutputMismatch,
    PropertyCheckResult,
    PropertyKind,
    PropertyResult,
    PropertyStatus,
    VerificationResult,
    VerificationStatus,
)

__version__ = version()

__all__ = [
    "DesignFormat",
    "NativeDesign",
    "OutputMismatch",
    "PropertyCheckOptions",
    "PropertyCheckResult",
    "PropertyKind",
    "PropertyResult",
    "PropertyStatus",
    "SecEncoding",
    "SecEngine",
    "Solver",
    "VerificationMode",
    "VerificationOptions",
    "VerificationResult",
    "VerificationStatus",
    "check_properties",
    "from_najaeda",
    "git_hash",
    "load_design",
    "najaeda",
    "property_checking_available",
    "verify_designs",
    "version",
    "__version__",
]
