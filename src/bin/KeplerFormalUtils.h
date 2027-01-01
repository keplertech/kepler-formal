// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <filesystem>
#include <string>
#include <vector>

#include "strategy/SequentialEquivalenceStrategy.h"

// Process exit codes: one per result, the same in LEC, SEC and property
// checking. The first four are the verdicts and keep their values.
inline constexpr int kSecProvedExitCode = 0;
inline constexpr int kSecPartiallyProvedExitCode = 1;
inline constexpr int kSecInconclusiveExitCode = 2;
inline constexpr int kSecCounterexampleExitCode = 3;
inline constexpr int kErrorExitCode = 4;
inline constexpr int kUnsupportedExitCode = 5;
inline constexpr int kExportedExitCode = 6;

// Shared helper for consistent filename handling.
std::string sanitizeFileToken(const std::string& input);

void writeBoundaryTermsReport(
    const std::filesystem::path& reportPath,
    const std::vector<KEPLER_FORMAL::SEC::ExtractedBoundaryReportEntry>& reports);

void writeMultiClockDomainSkippedOutputsReport(
    const std::filesystem::path& reportPath,
    const std::vector<std::string>& skippedOutputs);

void writeOpaqueCellSkippedOutputsReport(
    const std::filesystem::path& reportPath,
    const std::vector<std::string>& skippedOutputs);

// The warning lines for a dual-rail SEC run whose reset does not initialise
// every state bit, so that X stays in the proof, and one for clocks that did
// not run in it. Empty when it does.
std::vector<std::string> secIncompleteResetWarnings(
    const KEPLER_FORMAL::SEC::SequentialEquivalenceResetReport& report);

// What the log says about a SEC run that compared the outputs only at the rising
// edges of `clock`.
std::string secComparedClockLine(const std::string& clock);
