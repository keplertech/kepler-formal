# Copyright 2024-2026 keplertech.io
# SPDX-License-Identifier: Apache-2.0

"""Owning result values returned by the native verifier."""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from typing import Any, Mapping


class VerificationStatus(str, Enum):
    """Semantic outcome of one completed invocation."""

    NO_RESULT = "no_result"
    EQUIVALENT = "equivalent"
    DIFFERENT = "different"
    PARTIALLY_PROVED = "partially_proved"
    INCONCLUSIVE = "inconclusive"
    UNSUPPORTED = "unsupported"
    EXPORTED = "exported"
    ERROR = "error"


@dataclass(frozen=True, slots=True)
class OutputMismatch:
    """An output on which the two designs differ, with the value of each."""

    output: str
    design1: bool
    design2: bool


@dataclass(frozen=True, slots=True)
class VerificationResult:
    """A value-only result that remains valid after native state is released.

    For a SEC difference ``bound`` is the cycle of the first difference,
    ``mismatches`` lists the outputs that differ there, ``waveform`` is the
    trace of the two designs as VCD text and ``testbench`` a SystemVerilog
    testbench that replays it on their sources; the last two are ``None``
    when the trace could not be replayed. LEC fills ``mismatches`` only when
    a counterexample file was asked for.
    """

    status: VerificationStatus
    exit_code: int
    input_format: str | None = None
    verification: str | None = None
    log_file: str | None = None
    bound: int = 0
    reason: str | None = None
    covered_outputs: int = 0
    total_outputs: int = 0
    proven_outputs: int = 0
    unproven_outputs: tuple[str, ...] = ()
    skipped_observed_outputs: tuple[str, ...] = ()
    mismatches: tuple[OutputMismatch, ...] = ()
    waveform: str | None = None
    testbench: str | None = None
    output_dir: str | None = None
    outputs_can_be_x: tuple[str, ...] = ()

    @property
    def equivalent(self) -> bool:
        return self.status is VerificationStatus.EQUIVALENT

    @property
    def conclusive(self) -> bool:
        return self.status in {
            VerificationStatus.EQUIVALENT,
            VerificationStatus.DIFFERENT,
        }

    @property
    def coverage_percent(self) -> float | None:
        if self.total_outputs == 0:
            return None
        return 100.0 * self.covered_outputs / self.total_outputs

    @classmethod
    def _from_native(cls, value: Mapping[str, Any]) -> "VerificationResult":
        return cls(
            status=VerificationStatus(value["status"]),
            exit_code=int(value["exit_code"]),
            input_format=value.get("input_format"),
            verification=value.get("verification"),
            log_file=value.get("log_file"),
            bound=int(value.get("bound", 0)),
            reason=value.get("reason"),
            covered_outputs=int(value.get("covered_outputs", 0)),
            total_outputs=int(value.get("total_outputs", 0)),
            proven_outputs=int(value.get("proven_outputs", 0)),
            unproven_outputs=tuple(value.get("unproven_outputs", ())),
            skipped_observed_outputs=tuple(
                value.get("skipped_observed_outputs", ())
            ),
            mismatches=tuple(
                OutputMismatch(*item) for item in value.get("mismatches", ())
            ),
            waveform=value.get("waveform"),
            testbench=value.get("testbench"),
            output_dir=value.get("output_dir"),
            outputs_can_be_x=tuple(value.get("outputs_can_be_x", ())),
        )


class PropertyKind(str, Enum):
    """The statement a property comes from."""

    ASSERT = "assert"
    ASSUME = "assume"
    COVER = "cover"


class PropertyStatus(str, Enum):
    """Verdict of one property."""

    PROVED = "proved"
    FAILED = "failed"
    COVERED = "covered"
    UNREACHABLE = "unreachable"
    ASSUMED = "assumed"
    INCONCLUSIVE = "inconclusive"
    UNSUPPORTED = "unsupported"


@dataclass(frozen=True, slots=True)
class PropertyResult:
    """Verdict of one assert, assume or cover statement.

    ``bound`` is the proof bound of a proved assertion or an unreachable
    cover, and the cycle of the violation or of the witness for a failed
    assertion or a covered cover. ``vacuous`` is set for a proved assertion
    whose left side was checked for a match, and is ``True`` for one that is
    disabled in every step. ``detail`` holds the trace of a
    failed assertion or of a covered cover, and the reason otherwise.
    ``waveform`` (VCD text) and ``testbench`` (a SystemVerilog testbench that
    replays the trace on the sources) are set for a failed assertion and a
    covered cover. ``file_name`` is the name to give the files of the property:
    the name with ``/`` made ``.``, without characters that a file name cannot
    hold, and unique in the result. The run folder uses it.
    """

    name: str
    kind: PropertyKind
    status: PropertyStatus
    source: str | None = None
    bound: int = 0
    vacuous: bool | None = None
    detail: str | None = None
    waveform: str | None = None
    testbench: str | None = None
    file_name: str | None = None

    @classmethod
    def _from_native(cls, value: Mapping[str, Any]) -> "PropertyResult":
        return cls(
            name=value["name"],
            kind=PropertyKind(value["kind"]),
            status=PropertyStatus(value["status"]),
            source=value.get("source"),
            bound=int(value.get("bound", 0)),
            vacuous=value.get("vacuous"),
            detail=value.get("detail"),
            waveform=value.get("waveform"),
            testbench=value.get("testbench"),
            file_name=value.get("file_name"),
        )


@dataclass(frozen=True, slots=True)
class PropertyCheckResult:
    """Result of one property check, with the verdict of every property.

    ``exit_code`` is the code the standalone program returns for the same
    verdicts: 0 when every property holds, 1 when some hold and none fails,
    2 when nothing could be concluded, 3 when an assertion fails or a cover is
    unreachable, 4 on an error, 5 when nothing could be checked. ``status`` is
    ``VerificationStatus.EQUIVALENT`` for 0 and
    ``VerificationStatus.DIFFERENT`` for 3. ``reason`` is the one-line summary
    of the counts, or the reason no property was checked.
    """

    status: VerificationStatus
    exit_code: int
    properties: tuple[PropertyResult, ...] = ()
    reason: str | None = None
    log_file: str | None = None
    output_dir: str | None = None

    @property
    def passed(self) -> bool:
        return self.status is VerificationStatus.EQUIVALENT

    def with_status(
        self, status: PropertyStatus | str
    ) -> tuple[PropertyResult, ...]:
        wanted = PropertyStatus(status)
        return tuple(item for item in self.properties if item.status is wanted)

    @classmethod
    def _from_native(cls, value: Mapping[str, Any]) -> "PropertyCheckResult":
        return cls(
            status=VerificationStatus(value["status"]),
            exit_code=int(value["exit_code"]),
            properties=tuple(
                PropertyResult._from_native(item)
                for item in value.get("properties", ())
            ),
            reason=value.get("reason"),
            log_file=value.get("log_file"),
            output_dir=value.get("output_dir"),
        )
