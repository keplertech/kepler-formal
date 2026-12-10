// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <array>
#include <filesystem>
#include <map>
#include <string>
#include <vector>

#include "DesignBoundary.h"
#include "kinduction/KInductionEngine.h"

namespace naja::NL {
class NLLibrary;
}

namespace KEPLER_FORMAL {
struct CExDesign {
  std::string format;
  std::vector<std::string> files;
  std::vector<std::string> liberty;
  std::vector<std::string> sourceFiles;
  std::vector<std::string> dependencies;
  std::map<std::string, std::string> defines;
  std::vector<std::string> undefines;
  std::vector<std::string> includeDirectories;
  std::vector<std::string> pythonTechFiles;
  std::string flist;
  bool singleUnit = false;
  bool verilogPreprocessing = false;
};
struct CExReportOptions {
  std::filesystem::path path;
  std::vector<std::string> arguments;
  std::string engine;
  std::array<CExDesign, 2> designs;
  BoundaryPairs boundaries;
  size_t resetCycles = 0;
  std::vector<std::pair<std::string, bool>> resetPorts;
  // Adds the schematic items of the two designs to the report.
  bool schematicItems = false;
};
// Capture the frontend's resolved files and preprocessor options, then release
// the temporary live AST link. Generated command files and stubs are excluded.
void captureCExSystemVerilogInputs(
    CExDesign& design, naja::NL::NLLibrary* library,
    const std::vector<std::filesystem::path>& temporaryFiles);
void writeCExReport(const CExReportOptions& options,
                    const SEC::KInductionResult::CounterexampleWitness& witness,
                    naja::NL::SNLDesign* reference,
                    naja::NL::SNLDesign* candidate);
}  // namespace KEPLER_FORMAL
