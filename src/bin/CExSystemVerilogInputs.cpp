// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "CExReport.h"

#include <algorithm>
#include <set>
#include <stdexcept>
#include <string_view>

#include "NLLibrary.h"
#include "SNLSVConstructor.h"
#include "slang/ast/Compilation.h"
#include "slang/driver/Driver.h"
#include "slang/syntax/SyntaxTree.h"
#include "slang/text/SourceManager.h"

namespace KEPLER_FORMAL {
using namespace naja::NL;

void captureCExSystemVerilogInputs(
    CExDesign& design, NLLibrary* library,
    const std::vector<std::filesystem::path>& temporaryFiles) {
  const auto* link = SNLSVLiveASTLinkRegistry::get(library->getDB());
  if (!link || !link->getCompilation())
    throw std::runtime_error("Missing SystemVerilog input provenance");
  const auto* compilation = link->getCompilation();
  const auto* manager = compilation->getSourceManager();
  std::set<std::filesystem::path> generated;
  for (const auto& path : temporaryFiles)
    generated.insert(
        std::filesystem::weakly_canonical(std::filesystem::absolute(path)));
  const auto append = [&](std::vector<std::string>& paths,
                          std::string_view file) {
    if (file.empty()) return;
    const auto path =
        std::filesystem::weakly_canonical(std::filesystem::absolute(file));
    if (generated.contains(path) || !std::filesystem::is_regular_file(path))
      return;
    const auto name = path.string();
    if (std::find(paths.begin(), paths.end(), name) == paths.end())
      paths.push_back(name);
  };
  if (manager) {
    for (auto buffer : manager->getAllBuffers())
      append(design.dependencies, manager->getRawFileName(buffer));
  }
  const auto addDefines = [&](const auto& defines) {
    for (const auto& macro : defines) {
      const auto equal = macro.find('=');
      design.defines[macro.substr(0, equal)] =
          equal == std::string::npos ? "1" : macro.substr(equal + 1);
    }
  };
  // The driver owns the resolved global command-file options. In particular,
  // querying a syntax tree's type-erased option bag across shared libraries
  // can miss these on arm64, where slang uses address-based type identities.
  if (link->driver_) {
    addDefines(link->driver_->options.defines);
    design.undefines = link->driver_->options.undefines;
    design.singleUnit = link->driver_->options.singleUnit.value_or(false);
  }
  for (const auto& tree : compilation->getSyntaxTrees()) {
    for (auto buffer : tree->getSourceBufferIds()) {
      if (!tree->sourceManager().getIncludedFrom(buffer)) {
        append(design.sourceFiles,
               tree->sourceManager().getRawFileName(buffer));
      }
    }
    if (const auto* options =
            tree->options().get<slang::parsing::PreprocessorOptions>()) {
      addDefines(options->predefines);
      for (const auto& macro : options->undefines)
        if (std::find(design.undefines.begin(), design.undefines.end(), macro) ==
            design.undefines.end())
          design.undefines.push_back(macro);
      for (const auto& directory : options->additionalIncludePaths)
        design.includeDirectories.push_back(directory.string());
    }
  }
  design.singleUnit = design.singleUnit ||
                      (design.sourceFiles.size() > 1 &&
                       compilation->getSyntaxTrees().size() == 1);
  SNLSVLiveASTLinkRegistry::clear(library->getDB());
}
}  // namespace KEPLER_FORMAL
