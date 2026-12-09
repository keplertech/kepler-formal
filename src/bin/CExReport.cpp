// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0
#include "CExReport.h"

#include <yaml-cpp/yaml.h>

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string_view>

#include "DnlLifetime.h"
#include "KeplerVersion.h"
#include "NLLibrary.h"
#include "NLUniverse.h"
#include "NajaVersion.h"
#include "SNLBitNet.h"
#include "SNLBitTerm.h"
#include "SNLDesign.h"
#include "SNLDesignModeling.h"
#include "SNLInstTerm.h"
#include "SNLInstance.h"
#include "SNLPath.h"
#include "SNLRTLInfos.h"
#include "SNLSVConstructor.h"
#include "slang/ast/Compilation.h"
#include "slang/driver/Driver.h"
#include "slang/syntax/SyntaxTree.h"
#include "slang/text/SourceManager.h"

namespace KEPLER_FORMAL {
namespace {
using namespace naja::NL;
using Node = YAML::Node;
Node array() { return Node(YAML::NodeType::Sequence); }
Node object() { return Node(YAML::NodeType::Map); }
Node number(int64_t value) {
  Node node(value);
  node.SetTag("!number");
  return node;
}
// Keep JSON escaping independent of YAML's broader string escape syntax.
void emitString(std::ostream& out, const std::string& value) {
  constexpr char hex[] = "0123456789abcdef";
  out << '"';
  for (unsigned char c : value) {
    if (c == '"' || c == '\\')
      out << '\\' << static_cast<char>(c);
    else if (c < 0x20)
      out << "\\u00" << hex[c >> 4] << hex[c & 15];
    else
      out << static_cast<char>(c);
  }
  out << '"';
}
void emitJson(std::ostream& out, const Node& node) {
  if (node.IsMap()) {
    out << '{';
    bool first = true;
    for (const auto& entry : node) {
      if (!first) out << ',';
      first = false;
      emitString(out, entry.first.as<std::string>());
      out << ':';
      emitJson(out, entry.second);
    }
    out << '}';
  } else if (node.IsSequence()) {
    out << '[';
    bool first = true;
    for (const auto& entry : node) {
      if (!first) out << ',';
      first = false;
      emitJson(out, entry);
    }
    out << ']';
  } else if (node.Tag() == "!number") {
    out << node.as<int64_t>();
  } else if (node.Tag() == "!bool") {
    out << (node.as<bool>() ? "true" : "false");
  } else if (node.IsNull()) {
    out << "null";
  } else {
    emitString(out, node.as<std::string>());
  }
}
Node boolean(bool value) {
  Node node(value);
  node.SetTag("!bool");
  return node;
}

std::string relativePath(const std::string& file,
                         const std::filesystem::path& folder) {
  // Resolve directory symlinks before computing paths: /tmp/../ is not / on
  // macOS.
  const auto absolute =
      std::filesystem::weakly_canonical(std::filesystem::absolute(file));
  const auto relative = absolute.lexically_relative(folder);
  return (relative.empty() ? absolute : relative).generic_string();
}
Node files(const std::vector<std::string>& paths,
           const std::filesystem::path& folder) {
  auto result = array();
  for (const auto& path : paths) {
    auto entry = object();
    entry["path"] = relativePath(path, folder);
    result.push_back(entry);
  }
  return result;
}

struct Signal {
  std::string port;
  int bit = 0;
};
Signal splitSignal(const std::string& signal) {
  const auto pos = signal.rfind('[');
  if (pos == std::string::npos || signal.back() != ']') return {signal, 0};
  return {signal.substr(0, pos),
          std::stoi(signal.substr(pos + 1, signal.size() - pos - 2))};
}
std::string displayName(const naja::DNL::DNLTerminalFull& term) {
  std::string result;
  for (const auto& name : term.getDNLInstance().getPath().getPathNames())
    result += name.getString() + ".";
  return result + term.getSnlBitTerm()->getName().getString() + "[" +
         std::to_string(term.getSnlBitTerm()->getBit()) + "]";
}
void addSource(Node& item, const SNLDesignObject* object) {
  if (!object) return;
  if (const auto* infos = object->getRTLInfos();
      infos && infos->getSourceLoc()) {
    const auto& loc = *infos->getSourceLoc();
    item["source"] = loc.file.getString() + ":" + std::to_string(loc.line);
  }
}
Node pinItem(const naja::DNL::DNLTerminalFull& term,
             const std::string& severity, const std::string& message) {
  auto item = object();
  item["kind"] = "net";
  item["id_path"] = array();
  item["path"] = array();
  for (auto* inst : term.getDNLInstance().getPath().getInstances()) {
    item["id_path"].push_back(number(inst->getID()));
    item["path"].push_back(inst->getName().getString());
  }
  auto* pin = term.getSnlBitTerm();
  item["term_id"] = number(pin->getID());
  item["terminal"] = pin->getName().getString();
  item["bit"] = number(pin->getBit());
  item["severity"] = severity;
  item["message"] = message;
  item["source"] = "kepler-formal";
  addSource(item, pin);
  return item;
}
Node diagnosis(SNLDesign* top, const BoundaryPairs& pairs, size_t side,
               const SEC::KInductionResult::CounterexampleWitness& witness) {
  auto items = array();
  if (!top)
    throw std::runtime_error(
        "Counterexample diagnosis needs the elaborated design");
  auto* universe = NLUniverse::get();
  auto* previous = universe->getTopDesign();
  struct Restore {
    NLUniverse* universe;
    SNLDesign* previous;
    ~Restore() {
      destroyDnl();
      universe->setTopDesign(previous);
    }
  } restore{universe, previous};
  destroyDnl();
  universe->setTopDesign(top);
  auto* dnl = naja::DNL::get();
  LeafBoundary boundary(*dnl, pairs, side);
  std::map<std::string, naja::DNL::DNLID> signals;
  std::set<naja::DNL::DNLID> stops(boundary.getInputs().begin(),
                                   boundary.getInputs().end());
  for (naja::DNL::DNLID id = 0; id < dnl->getDNLTerms().size(); ++id) {
    const auto& term = dnl->getDNLTerminalFromID(id);
    if (term.isNull()) continue;
    if (term.getDNLInstance().getPath().empty())
      signals.emplace(displayName(term), id);
    if (term.getDNLInstance().getPath().empty() &&
        term.getSnlBitTerm()->getDirection() != SNLTerm::Direction::Output)
      stops.insert(id);
    if (const auto* port = boundary.getPort(id))
      signals[port->topTermName + "[0]"] = id;
  }
  std::set<naja::DNL::DNLID> reported;
  for (const auto& mismatch : witness.outputMismatches) {
    const auto found = signals.find(mismatch.signal);
    if (found == signals.end())
      throw std::runtime_error("Cannot resolve counterexample output: " +
                               mismatch.signal);
    const auto seed = found->second;
    const std::string message = mismatch.signal + " differs at cycle " +
                                std::to_string(witness.badFrame);
    items.push_back(pinItem(dnl->getDNLTerminalFromID(seed), "error", message));
    std::vector<naja::DNL::DNLID> current{seed};
    std::set<naja::DNL::DNLID> visited;
    // Match the human traceback's bounds, retaining exact pins at every step.
    for (size_t step = 0; step < 12 && !current.empty(); ++step) {
      std::vector<naja::DNL::DNLID> next;
      size_t count = 0;
      for (auto id : current) {
        const auto isoID = dnl->getDNLTerminalFromID(id).getIsoID();
        if (isoID == naja::DNL::DNLID_MAX || !visited.insert(isoID).second)
          continue;
        const auto& iso = dnl->getDNLIsoDB().getIsoFromIsoIDconst(isoID);
        for (auto driver : iso.getDrivers()) {
          if (driver == naja::DNL::DNLID_MAX) continue;
          const auto& term = dnl->getDNLTerminalFromID(driver);
          if (term.isNull()) continue;
          if (count++ < 12 && reported.insert(driver).second) {
            auto item =
                pinItem(term, "info",
                        "In the fan-in of " + mismatch.signal + " at cycle " +
                            std::to_string(witness.badFrame));
            item["step"] = number(step);
            if (const auto* inst = term.getDNLInstance().getSNLInstance()) {
              item["kind"] = "instance";
              addSource(item, inst);
            }
            // Register output nets retain the RTL signal even for anonymous
            // cells.
            if (const auto* inst = term.getDNLInstance().getSNLInstance();
                inst && SNLDesignModeling::isSequential(inst->getModel())) {
              if (const auto* pin = term.getSnlTerm(); pin && pin->getNet()) {
                item["register"] = pin->getNet()->getName().getString();
                addSource(item, pin->getNet());
              }
              if (!item["source"] ||
                  item["source"].as<std::string>() == "kepler-formal")
                addSource(item, inst);
            }
            items.push_back(item);
          }
          if (stops.contains(driver)) continue;
          const auto range = term.getDNLInstance().getTermIndexes();
          for (auto pin = range.first;
               pin != naja::DNL::DNLID_MAX && pin <= range.second; ++pin) {
            const auto& input = dnl->getDNLTerminalFromID(pin);
            if (!input.isNull() && input.getSnlBitTerm()->getDirection() !=
                                       SNLTerm::Direction::Output)
              next.push_back(pin);
          }
        }
      }
      current = std::move(next);
    }
  }
  return items;
}
Node inputTrace(
    const std::vector<SEC::KInductionResult::FrameInputAssignments>& trace) {
  auto result = array();
  for (const auto& frame : trace) {
    auto entry = object();
    entry["cycle"] = number(frame.frame);
    entry["values"] = object();
    std::map<std::string, std::map<int, char, std::greater<int>>> buses;
    for (const auto& assignment : frame.assignments) {
      const auto signal = splitSignal(assignment.signal);
      buses[signal.port][signal.bit] = assignment.value ? '1' : '0';
    }
    for (const auto& [port, bits] : buses) {
      std::string value;
      for (const auto& [bit, v] : bits) value += v;
      entry["values"][port] = value;
    }
    result.push_back(entry);
  }
  return result;
}
}  // namespace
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

void writeCExReport(const CExReportOptions& options,
                    const SEC::KInductionResult::CounterexampleWitness& witness,
                    SNLDesign* reference, SNLDesign* candidate) {
  const auto folder =
      std::filesystem::weakly_canonical(std::filesystem::absolute(options.path))
          .parent_path();
  auto report = object();
  report["format"] = "kepler-formal-cex";
  report["version"] = number(1);
  report["tool"]["name"] = "kepler-formal";
  report["tool"]["version"] = std::string(KEPLER_VERSION);
  report["tool"]["hash"] = std::string(KEPLER_GIT_HASH);
  report["tool"]["naja"]["version"] = naja::NAJA_VERSION;
  report["tool"]["naja"]["hash"] = naja::NAJA_GIT_HASH;
  std::string command;
  report["arguments"] = array();
  for (const auto& arg : options.arguments) {
    report["arguments"].push_back(arg);
    if (!command.empty()) command += ' ';
    command += '\'';
    for (char c : arg) command += c == '\'' ? "'\\''" : std::string(1, c);
    command += '\'';
  }
  report["command"] = command;
  report["working_directory"] =
      relativePath(std::filesystem::current_path().string(), folder);
  report["verdict"] = "different";
  report["engine"] = options.engine;
  report["first_bad_cycle"] = number(witness.badFrame);
  report["designs"] = array();
  for (size_t side = 0; side < 2; ++side) {
    const auto& design = options.designs[side];
    auto entry = object();
    entry["role"] = side == 0 ? "reference" : "candidate";
    entry["format"] = design.format;
    entry["top"] = (side == 0 ? reference : candidate)->getName().getString();
    entry["files"] = files(
        design.sourceFiles.empty() ? design.files : design.sourceFiles, folder);
    entry["dependencies"] = files(design.dependencies, folder);
    entry["liberty"] = files(design.liberty, folder);
    entry["py_tech_files"] = files(design.pythonTechFiles, folder);
    entry["defines"] = object();
    for (const auto& [name, value] : design.defines)
      entry["defines"][name] = value;
    entry["undefines"] = array();
    for (const auto& name : design.undefines)
      entry["undefines"].push_back(name);
    entry["include_directories"] = array();
    for (const auto& directory : design.includeDirectories)
      entry["include_directories"].push_back(relativePath(directory, folder));
    entry["boundaries"] = array();
    for (const auto& pair : options.boundaries)
      entry["boundaries"].push_back(side == 0 ? pair.first : pair.second);
    if (!design.flist.empty())
      entry["flist"] = files({design.flist}, folder)[0];
    entry["single_unit"] = boolean(design.singleUnit);
    entry["verilog_preprocessing"] = boolean(design.verilogPreprocessing);
    report["designs"].push_back(entry);
  }
  report["reset"]["cycles"] = number(options.resetCycles);
  report["reset"]["ports"] = object();
  for (const auto& [port, value] : options.resetPorts)
    report["reset"]["ports"][port] = value ? "1" : "0";
  report["reset"]["inputs"] = inputTrace(witness.resetInputTrace);
  report["inputs"] = inputTrace(witness.inputTrace);
  report["mismatches"] = array();
  for (const auto& mismatch : witness.outputMismatches) {
    const auto signal = splitSignal(mismatch.signal);
    auto entry = object();
    entry["cycle"] = number(witness.badFrame);
    entry["port"] = signal.port;
    entry["bit"] = number(signal.bit);
    entry["values"]["reference"] = mismatch.design0Value ? "1" : "0";
    entry["values"]["candidate"] = mismatch.design1Value ? "1" : "0";
    report["mismatches"].push_back(entry);
  }
  if (options.schematicItems) {
    report["items"] = diagnosis(candidate, options.boundaries, 1, witness);
    report["reference_items"] =
        diagnosis(reference, options.boundaries, 0, witness);
  }
  std::ostringstream json;
  emitJson(json, report);
  if (!json.good())
    throw std::runtime_error("Cannot serialize counterexample report");
  std::filesystem::create_directories(folder);
  std::ofstream output(options.path, std::ios::binary | std::ios::trunc);
  if (!output || !(output << json.str() << '\n') || !output.flush())
    throw std::runtime_error("Cannot write counterexample report: " +
                             options.path.string());
}
}  // namespace KEPLER_FORMAL
