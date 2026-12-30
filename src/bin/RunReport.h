// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <cstddef>
#include <filesystem>
#include <string>
#include <vector>

#include "RunResult.h"
#include "property/PropertyCheckStrategy.h"
#include "strategy/SequentialEquivalenceStrategy.h"

namespace KEPLER_FORMAL {

// A string of a JSON file.
std::string jsonString(const std::string& text);

// Writes a file of a run folder. False when it could not be written.
bool writeFile(const std::filesystem::path& path, const std::string& text);

// An argument of a shell command line.
std::string shellQuoted(const std::string& text);

const char* secEngineName(SEC::SecEngine engine);
const char* secEncodingName(SEC::SecEncoding encoding);

// The script written next to a trace: it replays the trace on the sources
// with a simulator and opens a waveform viewer. `files` are the arguments
// that name the testbench and the sources to the simulator. The two designs
// of a comparison are replayed together.
std::string replayDebugScript(const std::string& files, bool pair);

// What a property run reports besides the verdicts themselves.
struct PropertyRunReportOptions {
  // Name of the checked design, engine and bound, as results.json states them.
  std::string top;
  SEC::SecEngine engine = SEC::SecEngine::Pdr;
  size_t maxK = 32;
  // The bound in cycles after the reset, stated instead of maxK. 0: not given.
  size_t maxCycles = 0;
  // Run folder: results.json and one folder per failed property. Empty: none.
  std::filesystem::path outputDirectory;
  // A copy of the waveform of every failed property. Empty: none.
  std::filesystem::path waveformDirectory;
  // The sources the replay script hands to the simulator.
  std::vector<std::filesystem::path> sources;
};

// Logs the verdict of every property and the summary, writes the files of the
// run and fills the status, the counts and the exit code of `run`. False, with
// the reason in `error`, when a file could not be written.
bool reportPropertyRun(const SEC::PropertyCheckResult& result,
                       const PropertyRunReportOptions& options,
                       RunResult& run, std::string& error);

// Logs the verdict of an LEC run, with a warning that names the outputs it did
// not compare, and fills the status, the counts and the exit code of `run`.
// Without a difference, a skipped output makes the result a partial proof, and
// a run that compared nothing is unsupported.
void reportLecRun(bool equivalent, size_t comparedOutputs,
                  const std::vector<std::string>& skippedOutputs,
                  RunResult& run);

// What the folder of a SEC run states besides the result itself.
struct SecRunFolderOptions {
  SEC::SecEngine engine = SEC::SecEngine::Pdr;
  SEC::SecEncoding encoding = SEC::SecEncoding::DualRailSteady;
  size_t maxK = 32;
  int exitCode = 0;
  std::filesystem::path folder;
  // True when the two designs can be replayed from sources: the testbench is
  // written, and `replaySources` names the sources of the two designs to the
  // simulator, each design in a library of its own.
  bool replayed = false;
  std::string replaySources;
  // The schematic trace of a difference was written under cex/.
  bool schematicTrace = false;
};

// Writes the files of a SEC run: the verdict in results.json and, for a
// difference, the counterexample under cex/ as a waveform of the two designs,
// with a testbench and a script that replay it on the sources. False, with
// the reason in `error`, when a file could not be written.
bool writeSecRunFolder(const SEC::SequentialEquivalenceResult& result,
                       const SecRunFolderOptions& options, std::string& error);

}  // namespace KEPLER_FORMAL
