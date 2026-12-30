# Copyright 2024-2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0

from typing import Mapping, TypedDict


class NativeResult(TypedDict):
    status: str
    exit_code: int
    input_format: str | None
    verification: str | None
    log_file: str | None
    bound: int
    reason: str | None
    covered_outputs: int
    total_outputs: int
    proven_outputs: int
    unproven_outputs: list[str]
    outputs_can_be_x: list[str]
    skipped_observed_outputs: list[str]


class NativeVerification(NativeResult):
    mismatches: list[tuple[str, bool, bool]]
    waveform: str | None
    testbench: str | None
    output_dir: str | None


class NativeProperty(TypedDict):
    name: str
    kind: str
    status: str
    source: str | None
    bound: int
    vacuous: bool | None
    detail: str | None
    waveform: str | None
    testbench: str | None
    file_name: str | None


class NativePropertyCheck(NativeResult):
    properties: list[NativeProperty]
    output_dir: str | None


class NativeDesign:
    @property
    def source(self) -> object: ...

    @property
    def najaeda_design(self) -> object: ...


def from_najaeda(design: object, source: object = ...) -> NativeDesign: ...
def verify_designs(
    design1: NativeDesign,
    design2: NativeDesign,
    options: Mapping[str, object],
) -> NativeVerification: ...
def check_properties(
    design: NativeDesign,
    options: Mapping[str, object],
) -> NativePropertyCheck: ...
def property_checking_available() -> bool: ...
def get_version() -> str: ...
def get_git_hash() -> str: ...
