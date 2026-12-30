// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <cstddef>
#include <string>
#include <vector>

namespace KEPLER_FORMAL {

enum class RunStatus {
  NoResult,
  Error,
  Equivalent,
  Different,
  PartiallyProved,
  Inconclusive,
  Unsupported,
  Exported,
};

struct RunResult {
  RunStatus status = RunStatus::Error;
  int exitCode = 4;  // kErrorExitCode
  std::string inputFormat;
  // SystemVerilog sources were compiled as one slang unit (--sv_single_unit).
  bool svSingleUnit = false;
  std::string verification;
  std::string logFile;
  size_t bound = 0;
  std::string reason;
  size_t coveredOutputs = 0;
  size_t totalOutputs = 0;
  size_t provenOutputs = 0;
  std::vector<std::string> unprovenOutputs;
  // The proved outputs that can be X in some cycles, not compared there.
  std::vector<std::string> outputsThatCanBeUnknown;
  std::vector<std::string> skippedObservedOutputs;
};

const char *runStatusName(RunStatus status);

}  // namespace KEPLER_FORMAL
