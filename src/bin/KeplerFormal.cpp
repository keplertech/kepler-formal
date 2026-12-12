// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <string>
#include <string_view>
#include <vector>
#include <iostream>
#include <memory>
#include <mutex>
#include <optional>
#include <cctype>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <spdlog/spdlog.h>
#include <spdlog/sinks/basic_file_sink.h>
#include <spdlog/sinks/stdout_color_sinks.h>

#include <yaml-cpp/yaml.h>

#include "NajaPerf.h"
#include "NajaVersion.h"
#include "KeplerVersion.h"

// Naja interfaces
#include "DNL.h"
#include "MiterStrategy.h"
#include "SNLCapnP.h"
#include "SNLLibertyConstructor.h"
#include "SNLSVConstructor.h"
#include "SNLVRLConstructor.h"
#include "SNLVRLDumper.h"
#include "VHDLConstructor.h"
#include "SNLBusTerm.h"
#include "SNLInstance.h"
#include "SNLRTLInfos.h"
#include "SNLTerm.h"
#include "SNLUtils.h"
#include "ScopeExtraction.h"
#include "Btor2ExportConfig.h"
#include "CExReport.h"
#include "Config.h"
#include "DesignBoundary.h"
#include "KeplerFormalDriver.h"
#include "KeplerFormalUtils.h"
#include "Tree2BoolExpr.h"
#include "DnlLifetime.h"
#include "model/SequentialDesignModel.h"
#include "property/PropertyCheckStrategy.h"
#include "property/SvaPropertyTranslator.h"
#include "strategy/SequentialEquivalenceStrategy.h"

static const char* kBoundaryTermsReport = "boundary_terms.txt";
static const char* kSkippedResetUnanchoredPOReport =
    "skipped_reset_unanchored_pos.txt";
static const char* kSkippedMultiClockDomainPOReport =
    "skipped_multi_clock_domain_pos.txt";
static const char* kSkippedOpaqueCellPOReport =
    "skipped_opaque_cells_pos.txt";

// A string of a JSON file.
static std::string jsonString(const std::string& text) {
  std::string out = "\"";
  for (const char character : text) {
    const auto code = static_cast<unsigned char>(character);
    if (character == '"' || character == '\\') {
      out += '\\';
      out += character;
    } else if (code < 0x20) {
      char escaped[8];
      std::snprintf(escaped, sizeof(escaped), "\\u%04x", code);
      out += escaped;
    } else {
      out += character;
    }
  }
  return out + "\"";
}

// Writes a file of a run folder. False when it could not be written.
static bool writeFile(const std::filesystem::path& path,
                      const std::string& text) {
  std::ofstream file(path, std::ios::binary);
  file << text;
  file.close();
  return !file.fail();
}

// An argument of a shell command line.
static std::string shellQuoted(const std::string& text) {
  std::string out = "'";
  for (const char character : text) {
    out += character == '\'' ? std::string("'\\''")
                             : std::string(1, character);
  }
  return out + "'";
}

static std::string replayDebugScript(const std::string& files, bool pair);

// LCOV_EXCL_START
static void print_usage(const char* prog) {
  SPDLOG_INFO(
  // LCOV_EXCL_STOP
      "Usage: {} --version | [--config <file>] | [-naja_if/-verilog/-systemverilog/-sv/-sv2v/-vhdl/-python] "
      "[-v <lec|sec>] [-k <max-k>] [--sec-engine <k_induction|imc|pdr>] [--sec-encoding <binary|dual_rail_steady>] [--learn-internal-relations <true|false>] [--allow-x-equality-in-internal-relations <true|false>] [--binary-relation-round <true|false>] [--signal-correspondence <true|false>] [--signal-correspondence-step <n>] [--sec-reset-cycles <n>] [--sec-reset-port <name=0|1>...] "
      "[--verilog_design1_top <name>] [--verilog_design2_top <name>] "
      "[--vhdl_design1_top <name>] [--vhdl_design2_top <name>] "
      "[--python_design1_top <name>] [--python_design2_top <name>] "
      "[--set-as-boundary <design1-path> <design2-path>]... "
      "<netlist1> <netlist2> [<library-file>...] | "
      "[-naja_if/-verilog/-systemverilog/-sv/-sv2v/-vhdl/-python] "
      "[--design1_format <verilog|systemverilog|vhdl|python|naja_if>] "
      "[--design2_format <verilog|systemverilog|vhdl|python|naja_if>] "
      "(without a format flag; default verilog) "
      "--design1 <file...> --design2 "
      "<file...> [--verilog_design1_top <name>] [--verilog_design2_top <name>] [--vhdl_design1_top <name>] [--vhdl_design2_top <name>] [--python_design1_top <name>] [--python_design2_top <name>] [--liberty <library-file>...] [-v <lec|sec>] [-k <max-k>] [--sec-engine <k_induction|imc|pdr>] [--sec-encoding <binary|dual_rail_steady>] [--learn-internal-relations <true|false>] [--allow-x-equality-in-internal-relations <true|false>] [--binary-relation-round <true|false>] [--signal-correspondence <true|false>] [--signal-correspondence-step <n>] [--sec-reset-cycles <n>] [--sec-reset-port <name=0|1>...] "
      "[--allow-boundary-mismatch] [--ignore-unconnected-ports <true|false>] [--compact] "
      "[--set-as-boundary <design1-path> <design2-path>]... "
      "[--report-skipped-pos] [--latch-abstraction <true|false>] [--data-latch-model <true|false>] | "
      "-systemverilog/-sv [--sv_design1_flist <file>] [--sv_design1_top <name>] "
      "[--sv_design2_flist <file>] [--sv_design2_top <name>] [--sv_single_unit] [-v <lec|sec>] [-k <max-k>] [--sec-engine <k_induction|imc|pdr>] [--sec-encoding <binary|dual_rail_steady>] [--learn-internal-relations <true|false>] [--allow-x-equality-in-internal-relations <true|false>] [--binary-relation-round <true|false>] [--signal-correspondence <true|false>] [--signal-correspondence-step <n>] [--sec-reset-cycles <n>] [--sec-reset-port <name=0|1>...] "
      "[--design1 <file...>] [--design2 <file...>] "
      "[--allow-boundary-mismatch] [--ignore-unconnected-ports <true|false>] [--compact] "
      "[--set-as-boundary <design1-path> <design2-path>]... "
      "[--report-skipped-pos] [--latch-abstraction <true|false>] [--data-latch-model <true|false>] "
      "[--cex-report <file>] [--export-schematic-trace <true|false>] [--output-dir <dir>] [--dump-btor2 <file>] [--dump-only] (BTOR2 export and --output-dir require SEC) | "
      "-systemverilog/-sv -v fpv [--top <name>] [-f <flist>] [-k <max-k>] "
      "[--sec-engine <k_induction|imc|pdr>] [--sec-reset-cycles <n>] "
      "[--sec-reset-port <name=0|1>...] [--output-dir <dir>] "
      "[--cex-vcd-dir <dir>] <file...>",
      prog);
// LCOV_EXCL_START
}
// LCOV_EXCL_STOP

static std::vector<std::string> yamlToVector(const YAML::Node& node) {
  std::vector<std::string> out;
  if (!node) {
    return out;
  }
  if (!node.IsSequence()) {
    // LCOV_EXCL_START
    return out;
    // LCOV_EXCL_STOP
  }
  for (const auto& n : node) {
    if (n.IsScalar()) {
      out.emplace_back(n.as<std::string>());
    }
  }
  return out;
}

static bool isPythonLoaderPath(const std::string& path) {
  return std::filesystem::path(path).extension() == ".py";
// LCOV_EXCL_START
}  // LCOV_EXCL_LINE
// LCOV_EXCL_STOP

enum class VerificationMode {
  LEC,
  SEC,
};

static bool parseVerificationModeToken(const std::string& token,
                                       VerificationMode& mode,
                                       std::string& error) {
  if (token == "lec") {
    // LCOV_EXCL_START
    mode = VerificationMode::LEC;
    return true;
    // LCOV_EXCL_STOP
  }
  if (token == "sec") {
    mode = VerificationMode::SEC;
    return true;
  }
  // LCOV_EXCL_START
  error = "expected lec or sec, got `" + token + "`";
  return false;
  // LCOV_EXCL_STOP
}

static const char* verificationModeName(VerificationMode mode) {
  switch (mode) {
    case VerificationMode::SEC:
      return "sec";
    // LCOV_EXCL_START
    case VerificationMode::LEC:
    // LCOV_EXCL_STOP
    default:
      // LCOV_EXCL_START
      return "lec";
      // LCOV_EXCL_STOP
  }
}

static bool parseSecEngineToken(const std::string& token,
                                KEPLER_FORMAL::SEC::SecEngine& engine,
                                std::string& error) {
  // Keep the binary-level selector intentionally small for now so the
  // user-facing SEC modes stay explicit and predictable.
  if (token == "k_induction") {
    // LCOV_EXCL_START
    engine = KEPLER_FORMAL::SEC::SecEngine::KInduction;
    return true;
    // LCOV_EXCL_STOP
  }
  if (token == "imc") {
    // LCOV_EXCL_START
    engine = KEPLER_FORMAL::SEC::SecEngine::Imc;
    return true;
    // LCOV_EXCL_STOP
  }
  if (token == "pdr") {
    engine = KEPLER_FORMAL::SEC::SecEngine::Pdr;
    return true;
  }
  // LCOV_EXCL_START
  error = "expected k_induction, imc, or pdr, got `" + token + "`";
  return false;
  // LCOV_EXCL_STOP
}

static const char* secEngineName(KEPLER_FORMAL::SEC::SecEngine engine) {
  switch (engine) {
    case KEPLER_FORMAL::SEC::SecEngine::KInduction:
      // LCOV_EXCL_START
      return "k_induction";
      // LCOV_EXCL_STOP
    case KEPLER_FORMAL::SEC::SecEngine::Imc:
      // LCOV_EXCL_START
      return "imc";
      // LCOV_EXCL_STOP
    case KEPLER_FORMAL::SEC::SecEngine::Pdr:
      return "pdr";
    default:
      // LCOV_EXCL_START
      return "pdr";
      // LCOV_EXCL_STOP
  }
}

static bool parseSecEncodingToken(const std::string& token,
                                  KEPLER_FORMAL::SEC::SecEncoding& encoding,
                                  std::string& error) {
  if (token == "binary") {
    // LCOV_EXCL_START
    encoding = KEPLER_FORMAL::SEC::SecEncoding::Binary;  // LCOV_EXCL_LINE
    return true;  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }
  if (token == "dual_rail_steady") {
    encoding = KEPLER_FORMAL::SEC::SecEncoding::DualRailSteady;
    return true;
  }
  // LCOV_EXCL_START
  error = "expected binary or dual_rail_steady, got `" + token + "`";
  return false;
  // LCOV_EXCL_STOP
}

static const char* secEncodingName(KEPLER_FORMAL::SEC::SecEncoding encoding) {
  switch (encoding) {
    case KEPLER_FORMAL::SEC::SecEncoding::DualRailSteady:
      return "dual_rail_steady";
    // LCOV_EXCL_START
    case KEPLER_FORMAL::SEC::SecEncoding::Binary:
    // LCOV_EXCL_STOP
    default:
      // LCOV_EXCL_START
      return "binary";
      // LCOV_EXCL_STOP
  }
}

static spdlog::level::level_enum parseLogLevel(const std::string& logLevel) {
  if (logLevel == "debug") {
    // LCOV_EXCL_START
    return spdlog::level::debug;
    // LCOV_EXCL_STOP
  }
  return spdlog::level::info;
}

static std::string chooseRunLogFilePath(const std::string& requestedPath) {
  if (requestedPath.empty()) {
    int logIndex = 0;
    while (true) {
      const std::string candidate = "miter_log_" + std::to_string(logIndex) + ".txt";
      std::ifstream infile(candidate);
      if (infile.good()) {
        ++logIndex;
        continue;
      }
      return candidate;
    }
  }

  // LCOV_EXCL_START
  std::filesystem::path path(requestedPath);
  const auto parent = path.parent_path();
  if (!parent.empty()) {
    std::error_code ec;
    std::filesystem::create_directories(parent, ec);
    if (ec) {
      std::cerr << "Warning: failed to create log directory '" << parent.string()
                << "': " << ec.message() << " (" << ec.value()
                << "). Using default SEC log path.\n";
      return chooseRunLogFilePath("");
      // LCOV_EXCL_STOP
    }
  // LCOV_EXCL_START
  }
  return path.string();
  // LCOV_EXCL_STOP
}

static std::string configureMainLogger(const std::string& logLevel,
                                       bool enableFileLog,
                                       const std::string& requestedLogFilePath) {
  std::vector<spdlog::sink_ptr> sinks;
  sinks.push_back(std::make_shared<spdlog::sinks::stdout_color_sink_mt>());

  std::string chosenLogFile;
  if (enableFileLog) {
    chosenLogFile = chooseRunLogFilePath(requestedLogFilePath);
    try {
      sinks.push_back(
          std::make_shared<spdlog::sinks::basic_file_sink_mt>(chosenLogFile, true));
    } catch (const spdlog::spdlog_ex& ex) {
      // LCOV_EXCL_START
      std::cerr << "Warning: failed to create SEC log file '" << chosenLogFile
                << "': " << ex.what() << ". Logging will continue on stdout only.\n";
      chosenLogFile.clear();
    }
    // LCOV_EXCL_STOP
  }

  spdlog::drop("kepler_formal_main_logger");
  auto logger = std::make_shared<spdlog::logger>(
      "kepler_formal_main_logger", sinks.begin(), sinks.end());
  const auto level = parseLogLevel(logLevel);
  logger->set_level(level);
  logger->flush_on(spdlog::level::info);
  spdlog::set_default_logger(logger);
  return chosenLogFile;
}

static bool parseNonNegativeSizeToken(const std::string& token,
                                      const char* optionName,
                                      size_t& value,
                                      std::string& error) {
  if (token.empty()) {
    error = std::string(optionName) + " must not be empty";
    return false;
  }
  if (token.find_first_not_of("0123456789") != std::string::npos) {
    error = std::string(optionName) + " must be a non-negative integer";
    return false;
  }
  try {
    value = static_cast<size_t>(std::stoull(token));
  } catch (const std::exception&) {
    error = std::string(optionName) + " is out of range";
    return false;
  }
  return true;
}

// The clock cycles one signal correspondence step spans: at least one.
static bool parseSignalCorrespondenceStepToken(const std::string& token,
                                               const char* optionName,
                                               size_t& value,
                                               std::string& error) {
  if (!parseNonNegativeSizeToken(token, optionName, value, error)) {
    return false;
  }
  if (value == 0) {
    error = std::string(optionName) + " must be at least 1";
    return false;
  }
  return true;
}

// LCOV_EXCL_START
static bool parseMaxKToken(const std::string& token,
// LCOV_EXCL_STOP
                           size_t& maxK,
                           std::string& error) {
  // LCOV_EXCL_START
  return parseNonNegativeSizeToken(token, "max_k", maxK, error);
}
// LCOV_EXCL_STOP

static bool parseBooleanToken(const std::string& token,
                              const std::string& optionName,
                              bool& value,
                              std::string& error) {
  std::string lowered;
  lowered.reserve(token.size());
  for (unsigned char ch : token) {
    lowered.push_back(static_cast<char>(std::tolower(ch)));
  }
  if (lowered == "1" || lowered == "true") {
    value = true;
    return true;
  }
  if (lowered == "0" || lowered == "false") {
    value = false;
    return true;
  }
  error = optionName + " must be 0, 1, true, or false";
  return false;
}

static bool appendSecResetPortSpec(
    KEPLER_FORMAL::SEC::SecResetSpec& resetSpec,
    const std::string& name,
    bool activeValue,
    std::string& error) {
  if (name.empty()) {
    error = "reset port name must not be empty";
    return false;
  }
  for (const auto& port : resetSpec.ports) {
    if (port.name == name) {
      error = "duplicate reset port `" + name + "`";
      return false;
    }
  }
  resetSpec.ports.push_back({name, activeValue});
  return true;
}

static bool parseSecResetPortToken(
    const std::string& token,
    KEPLER_FORMAL::SEC::SecResetSpec& resetSpec,
    std::string& error) {
  const auto separator = token.find('=');
  if (separator == std::string::npos) {
    error = "expected reset port as name=0 or name=1";
    return false;
  }
  const std::string name = token.substr(0, separator);
  const std::string valueToken = token.substr(separator + 1);
  bool activeValue = true;
  if (!parseBooleanToken(
          valueToken, "--sec-reset-port active value", activeValue, error)) {
    return false;
  }
  return appendSecResetPortSpec(resetSpec, name, activeValue, error);
}

static bool validateSecResetSpec(
    const KEPLER_FORMAL::SEC::SecResetSpec& resetSpec,
    std::string& error) {
  if (resetSpec.cycles == 0) {
    error = "reset bootstrap cycles must be greater than zero";
    return false;
  }
  if (resetSpec.ports.empty()) {
    error = "reset bootstrap must list at least one reset port";
    return false;
  }
  return true;
}

static bool parseSecResetConfigNode(
    const YAML::Node& node,
    KEPLER_FORMAL::SEC::SecResetSpec& resetSpec,
    std::string& error) {
  if (!node || !node.IsMap()) {
    error = "sec_reset must be a map";
    return false;
  }
  if (!node["cycles"] || !node["cycles"].IsScalar()) {
    error = "sec_reset.cycles must be a scalar";
    return false;
  }
  size_t cycles = 0;
  if (!parseNonNegativeSizeToken(
          node["cycles"].as<std::string>(), "sec_reset.cycles", cycles, error)) {
    return false;
  }

  const YAML::Node ports = node["ports"];
  if (!ports || !ports.IsSequence() || ports.size() == 0) {
    error = "sec_reset.ports must be a non-empty sequence";
    return false;
  }

  KEPLER_FORMAL::SEC::SecResetSpec parsed;
  parsed.cycles = cycles;
  for (size_t i = 0; i < ports.size(); ++i) {
    const YAML::Node portNode = ports[i];
    if (!portNode || !portNode.IsMap()) {
      error = "sec_reset.ports entries must be maps";
      return false;
    }
    if (!portNode["name"] || !portNode["name"].IsScalar()) {
      error = "sec_reset.ports[" + std::to_string(i) +
              "].name must be a scalar";
      return false;
    }
    if (!portNode["active_value"] || !portNode["active_value"].IsScalar()) {
      error = "sec_reset.ports[" + std::to_string(i) +
              "].active_value must be a scalar";
      return false;
    }
    bool activeValue = true;
    if (!parseBooleanToken(
            portNode["active_value"].as<std::string>(),
            "sec_reset.ports[" + std::to_string(i) + "].active_value",
            activeValue,
            error)) {
      return false;
    }
    if (!appendSecResetPortSpec(
            parsed,
            portNode["name"].as<std::string>(),
            activeValue,
            error)) {
      return false;
    }
  }

  if (!validateSecResetSpec(parsed, error)) {
    return false;
  }
  resetSpec = std::move(parsed);
  return true;
}

static bool validateConfigKeys(const YAML::Node& cfg) {
  if (!cfg || !cfg.IsMap()) {
    // LCOV_EXCL_START
    return true;
    // LCOV_EXCL_STOP
  }
  static const std::unordered_set<std::string> kAllowedKeys = {
      "format",
      "verification",
      "max_k",
      "sec_engine",
      "sec_encoding",
      "learn_internal_relations",
      "learn_ineternal_relations",
      "allow_x_equality_in_internal_relations",
      "binary_relation_round",
      "signal_correspondence",
      "signal_correspondence_step",
      "sec_reset",
      "cex_report",
      "export_schematic_trace",
      "output_dir",
      "btor2_export",
      "btor2_export_path",
      "dump_only",
      "allow-boundary-mismatch",
      "ignore_unconnected_ports",
      "set_as_boundary",
      "input_paths",
      "liberty_files",
      "py_tech_files",
      "verilog_preprocessing",
      "log_level",
      "log_file",
      "use_scopes",
      "clean_scopes",
      "cnf_export",
      "cnf_export_path",
      "po_cnf_export",
      "po_cnf_export_path",
      "dump_cnf",
      "dump_cnf_path",
      "compact_mode",
      "report_skipped_pos",
      "latch_abstraction",
      "data_latch_model",
      "solver",
      "sv_design1_flist",
      "sv_design2_flist",
      "verilog_design1_top",
      "verilog_design2_top",
      "sv_design1_top",
      "sv_design2_top",
      "sv_single_unit",
      "vhdl_design1_top",
      "vhdl_design2_top",
      "python_design1_top",
      "python_design2_top",
      "design1_format",
      "design2_format",
  };

  for (auto it = cfg.begin(); it != cfg.end(); ++it) {
    if (!it->first.IsScalar()) {
      // LCOV_EXCL_START
      SPDLOG_CRITICAL("Config key is not a scalar; invalid YAML key");
      return false;
      // LCOV_EXCL_STOP
    }
    const std::string key = it->first.as<std::string>();
    if (kAllowedKeys.find(key) == kAllowedKeys.end()) {
      // LCOV_EXCL_START
      SPDLOG_CRITICAL("Unknown config option: {}", key);
      return false;
      // LCOV_EXCL_STOP
    }
  }
  return true;
}

namespace {

bool secInconclusiveStoppedBeforeMaxK(const std::string& reason) {
  return reason.find("budget") != std::string::npos ||
         reason.find("repair") != std::string::npos ||
         reason.find("projection") != std::string::npos ||
         reason.find("did not prove any observed output") != std::string::npos;
}


}  // namespace

struct DesignInputs {
  std::vector<std::string> design0;
  std::vector<std::string> design1;
};

struct SystemVerilogDesignOptions {
  std::optional<std::string> flist;
  std::optional<std::string> top;
  // Compile every source of the design, including flist entries, as one
  // slang compilation unit so macros carry over between files.
  bool singleUnit = false;
};

struct SystemVerilogOptions {
  SystemVerilogDesignOptions design0;
  SystemVerilogDesignOptions design1;
};

struct VerilogTopOptions {
  std::optional<std::string> design0;
  std::optional<std::string> design1;
};

// VHDL selects its tops the same way: one optional name per design.
using VhdlTopOptions = VerilogTopOptions;
// So does Python design input.
using PythonTopOptions = VerilogTopOptions;

// Python design input: every script of a design is run in order against the
// same library, so a design can be split over several files. Each script
// defines constructLibrary(lib) and builds its modules, instances and nets
// with the naja module, the same way py_tech_files build primitives.
static naja::NL::SNLDesign* constructPythonDesign(
    const KEPLER_FORMAL::PrimitiveLibraryLoader& loader,
    naja::NL::NLLibrary* library,
    const std::vector<std::string>& designPaths,
    const std::optional<std::string>& requestedTop,
    int designIndex) {
  for (const auto& designPath : designPaths) {
    SPDLOG_INFO("Loading python design file: {}", designPath);
    loader.loadDesignLibrary(library, std::filesystem::path(designPath));
  }
  if (!requestedTop) {
    return SNLUtils::findTop(library);
  }
  auto* top = library->getSNLDesign(NLName(*requestedTop));
  if (!top) {
    throw std::runtime_error(
        "Top module `" + *requestedTop + "` was not found in design " +
        std::to_string(designIndex + 1));
  }
  return top;
}

static bool parseConfigInputPaths(const YAML::Node& node,
                                  DesignInputs& out,
                                  std::string& error) {
  out.design0.clear();
  out.design1.clear();
  if (!node) {
    // LCOV_EXCL_START
    // KeplerFormalMain only calls parseConfigInputPaths when cfg["input_paths"] exists.
    // LCOV_DISABLED_START
    error = "Missing input_paths in config";
    return false;
    // LCOV_DISABLED_STOP
    // LCOV_EXCL_STOP
  }
  if (!node.IsSequence()) {
    // LCOV_EXCL_START
    error = "input_paths must be a sequence";
    return false;
    // LCOV_EXCL_STOP
  }
  if (node.size() == 0) {
    // LCOV_EXCL_START
    error = "input_paths must contain at least two entries";
    return false;
    // LCOV_EXCL_STOP
  }

  const bool firstIsSequence = node[0].IsSequence();
  if (firstIsSequence) {
    // LCOV_EXCL_START
    if (node.size() != 2) {
      error = "input_paths must contain exactly two design entries";
      return false;
      // LCOV_EXCL_STOP
    }
    // LCOV_EXCL_START
    for (size_t i = 0; i < 2; ++i) {
      if (!node[i].IsSequence()) {
        error = "input_paths must be a sequence of sequences when using multi-file designs";
        return false;
        // LCOV_EXCL_STOP
      }
      // LCOV_EXCL_START
      for (const auto& n : node[i]) {
        if (!n.IsScalar()) {
          error = "input_paths entries must be scalar file paths";
          return false;
          // LCOV_EXCL_STOP
        }
        // LCOV_EXCL_START
        if (i == 0) {
          out.design0.emplace_back(n.as<std::string>());
        } else {
          out.design1.emplace_back(n.as<std::string>());
          // LCOV_EXCL_STOP
        }
      // LCOV_EXCL_START
      }
    }
  } else {
  // LCOV_EXCL_STOP
    std::vector<std::string> flat = yamlToVector(node);
    if (flat.size() != 2) {
      // LCOV_EXCL_START
      error = "input_paths must contain exactly two file paths";
      return false;
      // LCOV_EXCL_STOP
    }
    out.design0.emplace_back(flat[0]);
    out.design1.emplace_back(flat[1]);
  }

  return true;
}

static bool parseConfigBoundaryPairs(
    const YAML::Node& node,
    KEPLER_FORMAL::BoundaryPairs& out,
    std::string& error) {
  out.clear();
  if (!node.IsSequence()) {
    error = "set_as_boundary must be a sequence of [design1_path, design2_path] pairs";
    return false;
  }

  for (size_t pairIndex = 0; pairIndex < node.size(); ++pairIndex) {
    const auto pairNode = node[pairIndex];
    if (!pairNode.IsSequence() || pairNode.size() != 2) {
      error = "set_as_boundary[" + std::to_string(pairIndex) +
              "] must contain exactly two paths";
      return false;
    }
    if (!pairNode[0].IsScalar() || !pairNode[1].IsScalar()) {
      error = "set_as_boundary[" + std::to_string(pairIndex) +
              "] paths must be scalars";
      return false;
    }
    const auto leftPath = pairNode[0].as<std::string>();
    const auto rightPath = pairNode[1].as<std::string>();
    if (leftPath.empty() || rightPath.empty()) {
      error = "set_as_boundary[" + std::to_string(pairIndex) +
              "] paths must not be empty";
      return false;
    }
    out.emplace_back(leftPath, rightPath);
  }
  return true;
}

static void logDesignPaths(const char* label,
                           const std::vector<std::string>& paths) {
  if (paths.empty()) {
    // LCOV_EXCL_START
    SPDLOG_INFO("{}: <none>", label);
    return;
    // LCOV_EXCL_STOP
  }
  if (paths.size() == 1) {
    SPDLOG_INFO("{}: {}", label, paths.front());
    return;
  }
  // LCOV_EXCL_START
  std::ostringstream oss;
  oss << label << ": ";
  for (size_t i = 0; i < paths.size(); ++i) {
    if (i) {
      oss << ", ";
    }
    oss << paths[i];
  }
  SPDLOG_INFO("{}", oss.str());
  // LCOV_EXCL_STOP
}

static std::vector<std::filesystem::path> toPathVector(
    const std::vector<std::string>& inputs) {
  std::vector<std::filesystem::path> out;
  out.reserve(inputs.size());
  for (const auto& s : inputs) {
    out.emplace_back(s);
  }
  return out;
}

static std::string normalizeInputPathForComparison(const std::string& path) {
  std::error_code ec;
  const auto canonical = std::filesystem::weakly_canonical(path, ec);
  if (!ec) {
    return canonical.string();
  }

  // LCOV_EXCL_START
  // LCOV_DISABLED_START
  ec.clear();
  const auto absolute = std::filesystem::absolute(path, ec);
  if (!ec) {
    return absolute.lexically_normal().string();
    // LCOV_DISABLED_STOP
  }
  // LCOV_DISABLED_START
  return std::filesystem::path(path).lexically_normal().string();
  // LCOV_DISABLED_STOP
  // LCOV_EXCL_STOP
}

static std::vector<std::string> normalizeInputListForComparison(
    const std::vector<std::string>& inputs) {
  std::vector<std::string> normalized;
  normalized.reserve(inputs.size());
  for (const auto& input : inputs) {
    normalized.push_back(normalizeInputPathForComparison(input));
  }
  return normalized;
}

// LCOV_EXCL_START
static std::optional<std::string> normalizeOptionalInputPathForComparison(
// LCOV_EXCL_STOP
    const std::optional<std::string>& input) {
  // LCOV_EXCL_START
  if (!input.has_value()) {
    return std::nullopt;
    // LCOV_EXCL_STOP
  }
  // LCOV_EXCL_START
  return normalizeInputPathForComparison(*input);
}
// LCOV_EXCL_STOP

// LCOV_EXCL_START
static bool sameSystemVerilogDesignOptions(
// LCOV_EXCL_STOP
    const SystemVerilogDesignOptions& lhs,
    const SystemVerilogDesignOptions& rhs) {
  // LCOV_EXCL_START
  return normalizeOptionalInputPathForComparison(lhs.flist) ==
             normalizeOptionalInputPathForComparison(rhs.flist) &&
         lhs.top == rhs.top;
}  // LCOV_EXCL_LINE
// LCOV_EXCL_STOP

static bool sameCompactSecDesignSpec(
    bool isSystemVerilog,
    const DesignInputs& designInputs,
    const SystemVerilogOptions& systemVerilogOptions,
    const VerilogTopOptions& topOptions,
    const KEPLER_FORMAL::BoundaryPairs& boundaryPairs) {
  if (normalizeInputListForComparison(designInputs.design0) !=
      normalizeInputListForComparison(designInputs.design1)) {
    return false;
  }
  for (const auto& [leftPath, rightPath] : boundaryPairs) {
    if (leftPath != rightPath) {
      return false;
    }
  }
  // LCOV_EXCL_START
  if (!isSystemVerilog) {
    return topOptions.design0 == topOptions.design1;
    // LCOV_EXCL_STOP
  }
  // LCOV_EXCL_START
  return sameSystemVerilogDesignOptions(
      systemVerilogOptions.design0, systemVerilogOptions.design1);
      // LCOV_EXCL_STOP
}

static naja::NL::SNLDesign* selectTopDesign(
    naja::NL::NLLibrary* library,
    const std::optional<std::string>& requestedTop,
    int designIndex) {
  if (!requestedTop) {
    return SNLUtils::findTop(library);
  }
  auto* top = library->getSNLDesign(NLName(*requestedTop));
  if (!top) {
    throw std::runtime_error(
        "Top module `" + *requestedTop + "` was not found in design " +
        std::to_string(designIndex + 1));
  }
  return top;
}

// Naja registers every file of a design before elaborating anything, so the
// files come in any order: packages and instantiated entities resolve from the
// complete unit index, and a child entity takes the generic actuals of its
// parent rather than its own defaults. The requested top, or the one entity no
// other entity instantiates, is elaborated once all files are known.
static naja::NL::SNLDesign* constructVhdlDesign(
    naja::NL::NLLibrary* library,
    const std::vector<std::string>& designPaths,
    const std::optional<std::string>& requestedTop) {
  naja::NL::VHDLConstructor::ConstructOptions options;
  // Warnings stay on the console; no separate diagnostics report is written.
  options.diagnosticsReportPath.reset();
  const naja::NL::VHDLConstructor constructor(library, options);
  const std::vector<std::filesystem::path> paths(designPaths.begin(),
                                                 designPaths.end());
  return constructor.constructFiles(
      paths,
      requestedTop ? std::string_view(*requestedTop) : std::string_view());
}

static bool applySystemVerilogConfigOption(const YAML::Node& cfg,
                                           const char* key,
                                           std::optional<std::string>& target,
                                           std::string& error) {
  const auto node = cfg[key];
  if (!node) {
    return true;
  }
  // LCOV_EXCL_START
  if (!node.IsScalar()) {
    error = std::string(key) + " must be a scalar";
    return false;
    // LCOV_EXCL_STOP
  }
  // LCOV_EXCL_START
  const auto value = node.as<std::string>();
  if (value.empty()) {
    error = std::string(key) + " must not be empty";
    return false;
    // LCOV_EXCL_STOP
  }
  // LCOV_EXCL_START
  target = value;
  return true;
  // LCOV_EXCL_STOP
}

static bool validateSystemVerilogOptions(const SystemVerilogOptions& options,
                                         std::string& error) {
  const auto validateDesign = [&](const SystemVerilogDesignOptions& designOptions,
                                  const char* designLabel) {
    if (designOptions.top && designOptions.top->empty()) {
      // LCOV_EXCL_START
      // Public config and CLI parsing already reject empty SystemVerilog values.
      // LCOV_DISABLED_START
      error = std::string(designLabel) + " top must not be empty";
      return false;
      // LCOV_DISABLED_STOP
      // LCOV_EXCL_STOP
    }
    if (designOptions.flist && designOptions.flist->empty()) {
      // LCOV_EXCL_START
      // Public config and CLI parsing already reject empty SystemVerilog values.
      // LCOV_DISABLED_START
      error = std::string(designLabel) + " flist must not be empty";
      return false;
      // LCOV_DISABLED_STOP
      // LCOV_EXCL_STOP
    }
    return true;
  };

  return validateDesign(options.design0, "design1") &&
         validateDesign(options.design1, "design2");
}

// LCOV_EXCL_START
static bool hasSystemVerilogSources(const std::vector<std::string>& designInputs,
// LCOV_EXCL_STOP
                                    const SystemVerilogDesignOptions& designOptions) {
  // LCOV_EXCL_START
  return !designInputs.empty() || designOptions.flist.has_value();
  // LCOV_EXCL_STOP
}

static bool isSimpleVerilogIdentifier(const std::string& name) {
  if (name.empty()) {
    return false;  // LCOV_EXCL_LINE
  }
  const auto isIdentifierChar = [](unsigned char c) {
    return std::isalnum(c) || c == '_' || c == '$';
  };
  const unsigned char first = static_cast<unsigned char>(name.front());
  if ((!std::isalpha(first) && first != '_') || first == '$') {
    return false;
  }
  return std::all_of(name.begin(), name.end(), [&](char c) {
    return isIdentifierChar(static_cast<unsigned char>(c));
  });
}

static std::string dumpVerilogIdentifier(const std::string& name) {
  if (isSimpleVerilogIdentifier(name)) {
    return name;
  }
  return "\\" + name + " ";
}

static const char* getVerilogDirection(naja::NL::SNLTerm::Direction direction) {
  switch (direction) {
    case naja::NL::SNLTerm::Direction::Input:
      return "input";
    case naja::NL::SNLTerm::Direction::Output:
      return "output";
    case naja::NL::SNLTerm::Direction::InOut:
    case naja::NL::SNLTerm::Direction::Undefined:
      return "inout";
  }
  return "inout";  // LCOV_EXCL_LINE
}

static void appendPrimitiveStubModules(
    naja::NL::NLLibrary* library,
    std::ofstream& out,
    std::unordered_set<std::string>& emittedNames,
    size_t& emittedCount) {
  if (library == nullptr) {
    return;  // LCOV_EXCL_LINE
  }

  for (auto* design : library->getSNLDesigns()) {
    if (design == nullptr || design->isUnnamed()) {
      continue;
    }
    const std::string modelName = design->getName().getString();
    if (modelName.empty() || !emittedNames.insert(modelName).second) {
      continue;
    }

    std::vector<naja::NL::SNLTerm*> terms;
    for (auto* term : design->getTerms()) {
      if (term != nullptr && !term->isUnnamed()) {
        terms.push_back(term);
      }
    }

    out << "(* blackbox *) module " << dumpVerilogIdentifier(modelName) << "(";
    for (size_t i = 0; i < terms.size(); ++i) {
      if (i != 0) {
        out << ", ";
      }
      out << dumpVerilogIdentifier(terms[i]->getName().getString());
    }
    out << ");\n";
    for (auto* term : terms) {
      out << "  " << getVerilogDirection(term->getDirection()) << " ";
      if (auto* busTerm = dynamic_cast<naja::NL::SNLBusTerm*>(term)) {
        out << "[" << busTerm->getMSB() << ":" << busTerm->getLSB() << "] ";
      }
      out << dumpVerilogIdentifier(term->getName().getString()) << ";\n";
    }
    out << "endmodule\n\n";
    ++emittedCount;
  }

  for (auto* childLibrary : library->getLibraries()) {
    appendPrimitiveStubModules(childLibrary, out, emittedNames, emittedCount);
  }
}

static std::filesystem::path writeSystemVerilogPrimitiveStubs(
    const std::vector<naja::NL::NLLibrary*>& primitiveLibraries,
    std::vector<std::filesystem::path>& temporaryFiles) {
  if (primitiveLibraries.empty()) {
    return {};
  }

  const auto stubPath =
      std::filesystem::temp_directory_path() /
      std::filesystem::path(
          "kepler_formal_sv2v_prims_" +
          std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) +
          ".sv");
  std::ofstream stubs(stubPath, std::ios::out | std::ios::trunc);
  if (!stubs) {
    throw std::runtime_error(
        "Failed to create temporary SystemVerilog primitive stub file: " +
        stubPath.string());
  }

  std::unordered_set<std::string> emittedNames;
  size_t emittedCount = 0;
  for (auto* primitiveLibrary : primitiveLibraries) {
    appendPrimitiveStubModules(primitiveLibrary, stubs, emittedNames, emittedCount);
  }
  stubs.close();

  if (emittedCount == 0) {
    std::error_code ec;
    std::filesystem::remove(stubPath, ec);
    return {};
  }

  temporaryFiles.push_back(stubPath);
  return stubPath;
}

static naja::NL::SNLDesign* findPrimitiveDesignInLibrary(
    naja::NL::NLLibrary* library,
    const naja::NL::NLName& name) {
  if (library == nullptr) {
    return nullptr;  // LCOV_EXCL_LINE
  }
  if (auto* primitive = library->getSNLDesign(name)) {
    return primitive;
  }
  for (auto* childLibrary : library->getLibraries()) {
    if (auto* primitive = findPrimitiveDesignInLibrary(childLibrary, name)) {
      return primitive;
    }
  }
  return nullptr;
}

static naja::NL::SNLDesign* findPrimitiveDesign(
    const std::vector<naja::NL::NLLibrary*>& primitiveLibraries,
    const naja::NL::NLName& name) {
  for (auto* primitiveLibrary : primitiveLibraries) {
    if (auto* primitive = findPrimitiveDesignInLibrary(primitiveLibrary, name)) {
      return primitive;
    }
  }
  return nullptr;
}

static void reconnectGeneratedPrimitiveStubs(
    naja::NL::NLLibrary* designLibrary,
    const std::vector<naja::NL::NLLibrary*>& primitiveLibraries,
    const std::filesystem::path& generatedStubPath) {
  if (designLibrary == nullptr || primitiveLibraries.empty() ||
      generatedStubPath.empty()) {
    return;
  }

  const auto isGeneratedStub = [&](const naja::NL::SNLDesign* model) {
    const auto* rtlInfos = model->getRTLInfos();
    if (rtlInfos == nullptr || !rtlInfos->hasSourceLoc()) {
      return false;
    }
    const auto& sourceLoc = *rtlInfos->getSourceLoc();
    const std::filesystem::path sourcePath(sourceLoc.file.getString());
    std::error_code ec;
    return std::filesystem::equivalent(sourcePath, generatedStubPath, ec);
  };

  std::unordered_map<naja::NL::SNLDesign*, naja::NL::SNLDesign*> replacements;
  for (auto* design : designLibrary->getSNLDesigns()) {
    if (design == nullptr || design->isPrimitive()) {
      continue;  // LCOV_EXCL_LINE
    }
    for (auto* instance : design->getInstances()) {
      auto* model = instance->getModel();
      if (model == nullptr || model->isPrimitive() || model->isUnnamed()) {
        continue;  // LCOV_EXCL_LINE
      }
      auto [replacement, inserted] = replacements.try_emplace(model, nullptr);
      if (inserted) {
        auto* primitive =
            findPrimitiveDesign(primitiveLibraries, model->getName());
        if (primitive != nullptr && isGeneratedStub(model)) {
          replacement->second = primitive;
        }
      }
      if (replacement->second != nullptr) {
        instance->setModel(replacement->second);
      }
    }
  }
}

// LCOV_EXCL_START
static std::vector<std::filesystem::path> buildSystemVerilogInputPaths(
// LCOV_EXCL_STOP
    const std::vector<std::string>& designInputs,
    const SystemVerilogDesignOptions& designOptions,
    std::vector<std::filesystem::path>& temporaryFiles,
    const std::vector<naja::NL::NLLibrary*>* primitiveLibraries = nullptr,
    std::filesystem::path* generatedStubPath = nullptr) {
  // LCOV_EXCL_START
  std::vector<std::filesystem::path> svInputPaths = toPathVector(designInputs);
  // LCOV_EXCL_STOP

  std::filesystem::path primitiveStubsPath;
  if (primitiveLibraries != nullptr) {
    primitiveStubsPath =
        writeSystemVerilogPrimitiveStubs(*primitiveLibraries, temporaryFiles);
    if (generatedStubPath != nullptr) {
      *generatedStubPath = primitiveStubsPath;
    }
  }

  // LCOV_EXCL_START
  const auto quotePathForSlangCommandFile = [](const std::filesystem::path& path) {
    std::string quoted;
    quoted.reserve(path.string().size() + 2);
    quoted.push_back('"');
    for (const auto c : path.string()) {
      if (c == '\\' || c == '"') {
        quoted.push_back('\\');
      }
      quoted.push_back(c);
      // LCOV_EXCL_STOP
    }
    // LCOV_EXCL_START
    quoted.push_back('"');
    return quoted;
  };
  // LCOV_EXCL_STOP

  // LCOV_EXCL_START
  // Generated SV2V primitive stubs may be parsed with RTL that has no enclosing
  // timescale, so force a Slang command file when stubs are present.
  const bool addDefaultTimescale = primitiveLibraries != nullptr;
  if (designOptions.top || designOptions.singleUnit || addDefaultTimescale) {
  // LCOV_EXCL_STOP
    const auto temporaryTopFlistPath =
        // LCOV_EXCL_START
        std::filesystem::temp_directory_path() /
        std::filesystem::path(
            "kepler_formal_sv_top_" +
            std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) +
            // LCOV_EXCL_STOP
            ".f");
    // LCOV_EXCL_START
    std::ofstream topFlist(temporaryTopFlistPath, std::ios::out | std::ios::trunc);
    if (!topFlist) {
      throw std::runtime_error(
          "Failed to create temporary SystemVerilog command file: " +
          temporaryTopFlistPath.string());
          // LCOV_EXCL_STOP
    }
    // LCOV_EXCL_START
    if (addDefaultTimescale) {
      topFlist << "--timescale 1ns/1ps\n";
    }
    if (!primitiveStubsPath.empty()) {
      // Keep earlier user definitions when the fallback stub library collides.
      topFlist << "--allow-lib-module-redef\n";
    }
    if (designOptions.top) {
      topFlist << "--top " << *designOptions.top << "\n";
    }
    if (designOptions.singleUnit) {
      topFlist << "--single-unit\n";
    }
    if (designOptions.flist) {
      topFlist << "-f "
               << quotePathForSlangCommandFile(std::filesystem::path(*designOptions.flist))
               << "\n";
    }
    for (const auto& svInputPath : svInputPaths) {
      topFlist << quotePathForSlangCommandFile(svInputPath) << "\n";
      // LCOV_EXCL_STOP
    }
    if (!primitiveStubsPath.empty()) {
      topFlist << "-v " << quotePathForSlangCommandFile(primitiveStubsPath) << "\n";
    }
    // LCOV_EXCL_START
    topFlist.close();
    temporaryFiles.push_back(temporaryTopFlistPath);
    return {std::filesystem::path("-f"), temporaryTopFlistPath};
  }
  // LCOV_EXCL_STOP

  // LCOV_EXCL_START
  if (designOptions.flist) {
    svInputPaths.insert(svInputPaths.begin(), std::filesystem::path(*designOptions.flist));
    svInputPaths.insert(svInputPaths.begin(), std::filesystem::path("-f"));
  }
  // LCOV_EXCL_STOP

  // LCOV_EXCL_START
  return svInputPaths;
}
// LCOV_EXCL_STOP

// LCOV_EXCL_START
static KEPLER_FORMAL::MiterStrategy::CompactSnapshot captureCompactSnapshot(
// LCOV_EXCL_STOP
    const KEPLER_FORMAL::BuildPrimaryOutputClauses& builder,
    std::vector<KEPLER_FORMAL::BuildPrimaryOutputClauses::PathKey> boundaryInputs) {
  // LCOV_EXCL_START
  KEPLER_FORMAL::MiterStrategy::CompactSnapshot snapshot;
  snapshot.boundaryInputs = std::move(boundaryInputs);
  snapshot.inputs.reserve(builder.getInputs().size());
  for (const auto input : builder.getInputs()) {
    snapshot.inputs.emplace_back(builder.getInputs2InputsIDs().at(input));
    // LCOV_EXCL_STOP
  }
  // LCOV_EXCL_START
  snapshot.outputs.reserve(builder.getOutputs().size());
  for (const auto output : builder.getOutputs()) {
    snapshot.outputs.emplace_back(builder.getOutputs2OutputsIDs().at(output));
    // LCOV_EXCL_STOP
  }
  // LCOV_EXCL_START
  for (auto* expr : builder.getPOs()) {
    snapshot.POs.push_back(expr);
    // LCOV_EXCL_STOP
  }
  // LCOV_EXCL_START
  return snapshot;
}
// LCOV_EXCL_STOP

static int KeplerFormalMainImpl(
    int argc,
    char** argv,
    KEPLER_FORMAL::RunResult* runResult,
    const KEPLER_FORMAL::PrimitiveLibraryLoader& primitiveLoader) {
  using namespace std::chrono;
  // PER_DESIGN is the state without an input format when the two designs
  // name different formats (designFormatOptions). Every other value is one
  // format, or for SV2V one fixed pair, for both designs.
  enum class FormatType {
    VERILOG, SYSTEMVERILOG, SV2V, VHDL, PYTHON, NAJA_IF, PER_DESIGN
  };
  constexpr size_t kDefaultSecMaxK = 32;
  const auto cleanupNajaState = []() {
    KEPLER_FORMAL::destroyDnl();
    if (NLUniverse::get()) {
      NLUniverse::get()->destroy();
    }
  };
  cleanupNajaState();
  struct CleanupGuard {
    decltype(cleanupNajaState) cleanup;
    ~CleanupGuard() { cleanup(); }
  } cleanupGuard{cleanupNajaState};

  if (runResult != nullptr) {
    *runResult = KEPLER_FORMAL::RunResult{};
  }

  // Default values
  FormatType inputFormatType = FormatType::VERILOG;
  // Set by an input format flag or by the `format` config key. Without one,
  // each design is parsed with its own format.
  bool inputFormatExplicit = false;
  // --design1_format and --design2_format, or design1_format and
  // design2_format in the config: Verilog for a design that names none.
  std::optional<FormatType> designFormatOptions[2];
  // A format one design can be parsed with on its own. sv2v names a pair of
  // formats, so it is not accepted for a single design.
  const auto parseDesignFormatToken =
      [](const std::string& token) -> std::optional<FormatType> {
    if (token == "verilog" || token == "v") {
      return FormatType::VERILOG;
    }
    if (token == "systemverilog" || token == "sv") {
      return FormatType::SYSTEMVERILOG;
    }
    if (token == "vhdl" || token == "vhd") {
      return FormatType::VHDL;
    }
    if (token == "python" || token == "py") {
      return FormatType::PYTHON;
    }
    if (token == "naja_if") {
      return FormatType::NAJA_IF;
    }
    return std::nullopt;
  };
  const auto designFormatName = [](FormatType format) {
    switch (format) {
      case FormatType::SYSTEMVERILOG:
        return "systemverilog";
      case FormatType::VHDL:
        return "vhdl";
      case FormatType::PYTHON:
        return "python";
      case FormatType::NAJA_IF:
        return "naja_if";
      default:
        return "verilog";
    }
  };
  DesignInputs designInputs;
  SystemVerilogOptions systemVerilogOptions;
  VerilogTopOptions verilogTopOptions;
  VhdlTopOptions vhdlTopOptions;
  PythonTopOptions pythonTopOptions;
  KEPLER_FORMAL::BoundaryPairs boundaryPairs;
  std::vector<std::string> libertyFiles;
  std::vector<std::string> pythonFiles;
  std::string cexReportPath;
  bool exportSchematicTrace = false;
  // Folder of the files of a SEC run.
  std::string outputDirectory = "kepler_formal_results";
  bool outputDirectoryExplicit = false;
  std::array<KEPLER_FORMAL::CExDesign, 2> cexElaboration;
  std::string logLevel = "info";
  VerificationMode verificationMode = VerificationMode::LEC;
  KEPLER_FORMAL::SEC::SecEngine secEngine = KEPLER_FORMAL::SEC::SecEngine::Pdr;
  KEPLER_FORMAL::SEC::SecEncoding secEncoding =
      KEPLER_FORMAL::SEC::SecEncoding::DualRailSteady;
  KEPLER_FORMAL::SEC::SecResetSpec secResetSpec;
  KEPLER_FORMAL::Btor2ExportConfig btor2ExportConfig;
  bool secEngineExplicit = false;
  bool secEncodingExplicit = false;
  KEPLER_FORMAL::SEC::InternalRelationOptions internalRelationOptions;
  bool internalRelationOptionsExplicit = false;
  bool secResetExplicit = false;
  size_t secMaxK = kDefaultSecMaxK;
  bool secMaxKExplicit = false;
  // Basic argument sanity
  if (argc < 2) {
    // LCOV_EXCL_START
    if (runResult != nullptr) {
      runResult->status = KEPLER_FORMAL::RunStatus::NoResult;
    }
    print_usage(argv[0]);  // LCOV_EXCL_LINE
    return EXIT_SUCCESS;  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }

  // Config mode (--config or -c) is exclusive with other command-line options.
  bool usedConfig = false;

  std::string logFileName;

  bool useScopes = false;
  bool cleanScopes = false;
  bool dumpCnf = false;
  bool dumpPoCnf = false;
  bool compactMode = false;
  bool allowBoundaryMismatch = false;
  bool ignoreUnconnectedPorts = false;
  bool reportSkippedPOs = false;
  bool latchAbstraction = true;
  bool dataLatchModel = true;
  bool verilogPreprocessing = false;
  bool svSingleUnit = false;
  std::string dumpCnfPath;
  std::string dumpPoCnfPath;

  KEPLER_FORMAL::Config::setReportSkippedPOs(false);

  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    if (a == "--config" || a == "-c") {
      if (i + 1 >= argc) {
        // LCOV_EXCL_START
        SPDLOG_CRITICAL("Missing config file after {}", a);  // LCOV_EXCL_LINE
        return EXIT_FAILURE;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      }
      if (argc != 3) {
        SPDLOG_CRITICAL(
            "Config mode cannot be combined with other command-line options");
        return EXIT_FAILURE;
      }
      const std::string cfgPath = argv[i + 1];
      try {
        YAML::Node cfg = YAML::LoadFile(cfgPath);
        if (!validateConfigKeys(cfg)) {
          // LCOV_EXCL_START
          return EXIT_FAILURE;
          // LCOV_EXCL_STOP
        }

        // format
        if (cfg["format"] && cfg["format"].IsScalar()) {
          inputFormatExplicit = true;
          std::string fmt = cfg["format"].as<std::string>();
          if (fmt == "naja_if") {
            // LCOV_EXCL_START
            inputFormatType = FormatType::NAJA_IF;
            // LCOV_EXCL_STOP
          } else if (fmt == "verilog" || fmt == "v") {
            inputFormatType = FormatType::VERILOG;
          } else if (fmt == "systemverilog" || fmt == "sv") {
            // LCOV_EXCL_START
            inputFormatType = FormatType::SYSTEMVERILOG;
          } else if (fmt == "sv2v") {
            inputFormatType = FormatType::SV2V;
          } else if (fmt == "vhdl" || fmt == "vhd") {
            inputFormatType = FormatType::VHDL;
          } else if (fmt == "python" || fmt == "py") {
            inputFormatType = FormatType::PYTHON;
          } else {
            SPDLOG_CRITICAL("Unrecognized format in config: {}", fmt);
            return EXIT_FAILURE;
            // LCOV_EXCL_STOP
          }
        }

        // design1_format / design2_format (when there is no format)
        for (int designIndex = 0; designIndex < 2; ++designIndex) {
          const char* key =
              designIndex == 0 ? "design1_format" : "design2_format";
          if (!cfg[key]) {
            continue;
          }
          const std::string token =
              cfg[key].IsScalar() ? cfg[key].as<std::string>() : std::string();
          designFormatOptions[designIndex] = parseDesignFormatToken(token);
          if (!designFormatOptions[designIndex]) {
            SPDLOG_CRITICAL("Unrecognized {} in config: {}", key, token);
            return EXIT_FAILURE;
          }
        }

        if (cfg["cex_report"]) {
          if (!cfg["cex_report"].IsScalar() ||
              cfg["cex_report"].as<std::string>().empty()) {
            SPDLOG_CRITICAL("cex_report must be a non-empty file path");
            return EXIT_FAILURE;
          }
          cexReportPath = cfg["cex_report"].as<std::string>();
        }
        if (cfg["export_schematic_trace"] &&
            cfg["export_schematic_trace"].IsScalar()) {
          exportSchematicTrace = cfg["export_schematic_trace"].as<bool>();
        }
        if (cfg["output_dir"]) {
          if (!cfg["output_dir"].IsScalar() ||
              cfg["output_dir"].as<std::string>().empty()) {
            SPDLOG_CRITICAL("output_dir must be a non-empty directory path");
            return EXIT_FAILURE;
          }
          outputDirectory = cfg["output_dir"].as<std::string>();
          outputDirectoryExplicit = true;
        }

        if (cfg["verification"]) {
          if (!cfg["verification"].IsScalar()) {
            // LCOV_EXCL_START
            SPDLOG_CRITICAL("verification must be a scalar");
            return EXIT_FAILURE;
            // LCOV_EXCL_STOP
          }
          std::string verificationError;
          if (!parseVerificationModeToken(
                  cfg["verification"].as<std::string>(), verificationMode, verificationError)) {
            // LCOV_EXCL_START
            SPDLOG_CRITICAL("Invalid verification mode in config: {}", verificationError);
            return EXIT_FAILURE;
            // LCOV_EXCL_STOP
          }
        }

        if (cfg["max_k"]) {
          // LCOV_EXCL_START
          if (!cfg["max_k"].IsScalar()) {
            SPDLOG_CRITICAL("max_k must be a scalar");
            return EXIT_FAILURE;
            // LCOV_EXCL_STOP
          }
          // LCOV_EXCL_START
          std::string maxKError;
          if (!parseMaxKToken(cfg["max_k"].as<std::string>(), secMaxK, maxKError)) {
            SPDLOG_CRITICAL("Invalid max_k in config: {}", maxKError);
            return EXIT_FAILURE;
            // LCOV_EXCL_STOP
          }
          // LCOV_EXCL_START
          secMaxKExplicit = true;
        }
        // LCOV_EXCL_STOP

        if (cfg["sec_engine"]) {
          if (!cfg["sec_engine"].IsScalar()) {
            // LCOV_EXCL_START
            SPDLOG_CRITICAL("sec_engine must be a scalar");
            return EXIT_FAILURE;
            // LCOV_EXCL_STOP
          }
          std::string secEngineError;
          if (!parseSecEngineToken(
                  cfg["sec_engine"].as<std::string>(), secEngine, secEngineError)) {
            // LCOV_EXCL_START
            SPDLOG_CRITICAL("Invalid sec_engine in config: {}", secEngineError);
            return EXIT_FAILURE;
            // LCOV_EXCL_STOP
          }
          secEngineExplicit = true;
        }

        if (cfg["sec_encoding"]) {
          if (!cfg["sec_encoding"].IsScalar()) {
            // LCOV_EXCL_START
            SPDLOG_CRITICAL("sec_encoding must be a scalar");
            return EXIT_FAILURE;
            // LCOV_EXCL_STOP
          }
          std::string secEncodingError;
          if (!parseSecEncodingToken(
                  cfg["sec_encoding"].as<std::string>(), secEncoding, secEncodingError)) {
            // LCOV_EXCL_START
            SPDLOG_CRITICAL("Invalid sec_encoding in config: {}", secEncodingError);
            return EXIT_FAILURE;
            // LCOV_EXCL_STOP
          }
          secEncodingExplicit = true;  // LCOV_EXCL_LINE
        }

        if (cfg["learn_internal_relations"] && cfg["learn_ineternal_relations"]) {
          SPDLOG_CRITICAL("Specify only one spelling of learn_internal_relations");
          return EXIT_FAILURE;
        }
        for (const auto* name : {"learn_internal_relations", "learn_ineternal_relations",
                                 "allow_x_equality_in_internal_relations",
                                 "binary_relation_round", "signal_correspondence"}) {
          if (!cfg[name]) {
            continue;
          }
          bool& value = std::string(name) == "allow_x_equality_in_internal_relations"
              ? internalRelationOptions.allowXEqualityInInternalRelations
              : std::string(name) == "binary_relation_round"
                  ? internalRelationOptions.binaryRelationRound
                  : std::string(name) == "signal_correspondence"
                      ? internalRelationOptions.signalCorrespondence
                      : internalRelationOptions.learnInternalRelations;
          std::string error;
          if (!cfg[name].IsScalar() ||
              !parseBooleanToken(cfg[name].as<std::string>(), name, value, error)) {
            SPDLOG_CRITICAL("Invalid {}: expected true or false ({})", name, error);
            return EXIT_FAILURE;
          }
          internalRelationOptionsExplicit = true;
        }
        if (cfg["signal_correspondence_step"]) {
          std::string error;
          if (!cfg["signal_correspondence_step"].IsScalar() ||
              !parseSignalCorrespondenceStepToken(
                  cfg["signal_correspondence_step"].as<std::string>(),
                  "signal_correspondence_step",
                  internalRelationOptions.signalCorrespondenceStep, error)) {
            SPDLOG_CRITICAL("Invalid signal_correspondence_step: {}", error);
            return EXIT_FAILURE;
          }
          internalRelationOptionsExplicit = true;
        }

        if (cfg["sec_reset"]) {
          std::string secResetError;
          if (!parseSecResetConfigNode(
                  cfg["sec_reset"], secResetSpec, secResetError)) {
            SPDLOG_CRITICAL("Invalid sec_reset in config: {}", secResetError);
            return EXIT_FAILURE;
          }
          secResetExplicit = true;
        }

        std::string btor2ExportError;
        if (!btor2ExportConfig.parseYaml(cfg, btor2ExportError)) {
          SPDLOG_CRITICAL("Invalid BTOR2 export config: {}", btor2ExportError);
          return EXIT_FAILURE;
        }

        // input_paths
        if (cfg["input_paths"]) {
          std::string inputError;
          if (!parseConfigInputPaths(cfg["input_paths"], designInputs, inputError)) {
            // LCOV_EXCL_START
            SPDLOG_CRITICAL("Invalid input_paths in config: {}", inputError);
            return EXIT_FAILURE;
            // LCOV_EXCL_STOP
          }
        }

        if (cfg["set_as_boundary"]) {
          std::string boundaryError;
          if (!parseConfigBoundaryPairs(
                  cfg["set_as_boundary"], boundaryPairs, boundaryError)) {
            SPDLOG_CRITICAL(
                "Invalid set_as_boundary in config: {}", boundaryError);
            return EXIT_FAILURE;
          }
        }

        // liberty_files
        libertyFiles = yamlToVector(cfg["liberty_files"]);
        pythonFiles = yamlToVector(cfg["py_tech_files"]);

        // log level
        if (cfg["log_level"] && cfg["log_level"].IsScalar()) {
          // LCOV_EXCL_START
          logLevel = cfg["log_level"].as<std::string>();
        }
        // LCOV_EXCL_STOP

        // Add log file name
        if (cfg["log_file"] && cfg["log_file"].IsScalar()) {
          // LCOV_EXCL_START
          logFileName = cfg["log_file"].as<std::string>();
        }
        // LCOV_EXCL_STOP
        
        // use_scopes
        if (cfg["use_scopes"] && cfg["use_scopes"].IsScalar()) {
          // LCOV_EXCL_START
          useScopes = cfg["use_scopes"].as<bool>();
        }
        // LCOV_EXCL_STOP

        // clean_scopes
        if (cfg["clean_scopes"] && cfg["clean_scopes"].IsScalar()) {
          // LCOV_EXCL_START
          cleanScopes = cfg["clean_scopes"].as<bool>();
        }
        // LCOV_EXCL_STOP

        // cnf_export
        if (cfg["cnf_export"] && cfg["cnf_export"].IsScalar()) {
          // LCOV_EXCL_START
          dumpCnf = cfg["cnf_export"].as<bool>();
        }
        // LCOV_EXCL_STOP

        // cnf_export_path (optional)
        if (cfg["cnf_export_path"] && cfg["cnf_export_path"].IsScalar()) {
          // LCOV_EXCL_START
          dumpCnfPath = cfg["cnf_export_path"].as<std::string>();
        }
        // LCOV_EXCL_STOP

        // po_cnf_export
        if (cfg["po_cnf_export"] && cfg["po_cnf_export"].IsScalar()) {
          // LCOV_EXCL_START
          dumpPoCnf = cfg["po_cnf_export"].as<bool>();
        }
        // LCOV_EXCL_STOP

        // po_cnf_export_path (optional)
        if (cfg["po_cnf_export_path"] && cfg["po_cnf_export_path"].IsScalar()) {
          // LCOV_EXCL_START
          dumpPoCnfPath = cfg["po_cnf_export_path"].as<std::string>();
        }
        // LCOV_EXCL_STOP

        // compact_mode
        if (cfg["compact_mode"] && cfg["compact_mode"].IsScalar()) {
          compactMode = cfg["compact_mode"].as<bool>();
        }

        if (cfg["allow-boundary-mismatch"] &&
            cfg["allow-boundary-mismatch"].IsScalar()) {
          allowBoundaryMismatch = cfg["allow-boundary-mismatch"].as<bool>();
        }

        // ignore_unconnected_ports (default false)
        if (cfg["ignore_unconnected_ports"] &&
            cfg["ignore_unconnected_ports"].IsScalar()) {
          ignoreUnconnectedPorts = cfg["ignore_unconnected_ports"].as<bool>();
        }

        // report_skipped_pos
        if (cfg["report_skipped_pos"] && cfg["report_skipped_pos"].IsScalar()) {
          // LCOV_EXCL_START
          reportSkippedPOs = cfg["report_skipped_pos"].as<bool>();
        }
        // LCOV_EXCL_STOP

        // latch_abstraction (SEC, default true)
        if (cfg["latch_abstraction"] && cfg["latch_abstraction"].IsScalar()) {
          latchAbstraction = cfg["latch_abstraction"].as<bool>();
        }

        // data_latch_model (SEC, default true)
        if (cfg["data_latch_model"] && cfg["data_latch_model"].IsScalar()) {
          dataLatchModel = cfg["data_latch_model"].as<bool>();
        }

        // verilog_preprocessing (optional)
        if (cfg["verilog_preprocessing"] && cfg["verilog_preprocessing"].IsScalar()) {
          // LCOV_EXCL_START
          verilogPreprocessing = cfg["verilog_preprocessing"].as<bool>();
        }
        // LCOV_EXCL_STOP

        // sv_single_unit (optional)
        if (cfg["sv_single_unit"] && cfg["sv_single_unit"].IsScalar()) {
          svSingleUnit = cfg["sv_single_unit"].as<bool>();
        }

        // solver (glucose | kissat | cadical)
        if (cfg["solver"] && cfg["solver"].IsScalar()) {
          // LCOV_EXCL_START
          std::string solver = cfg["solver"].as<std::string>();
          if (solver == "glucose") {
            KEPLER_FORMAL::Config::setSolverType(KEPLER_FORMAL::Config::GLUCOSE);
          } else if (solver == "kissat") {
            KEPLER_FORMAL::Config::setSolverType(KEPLER_FORMAL::Config::KISSAT);
          } else if (solver == "cadical") {
            KEPLER_FORMAL::Config::setSolverType(KEPLER_FORMAL::Config::CADICAL);  // LCOV_EXCL_LINE
          } else {  // LCOV_EXCL_LINE
            SPDLOG_CRITICAL("Unrecognized solver in config: {}", solver);
            return EXIT_FAILURE;
            // LCOV_EXCL_STOP
          }
        // LCOV_EXCL_START
        }
        // LCOV_EXCL_STOP

        std::string svConfigError;
        if (!applySystemVerilogConfigOption(
                cfg, "sv_design1_flist", systemVerilogOptions.design0.flist, svConfigError) ||
            !applySystemVerilogConfigOption(
                cfg, "sv_design2_flist", systemVerilogOptions.design1.flist, svConfigError) ||
            !applySystemVerilogConfigOption(
                cfg, "sv_design1_top", systemVerilogOptions.design0.top, svConfigError) ||
            !applySystemVerilogConfigOption(
                cfg, "sv_design2_top", systemVerilogOptions.design1.top, svConfigError) ||
            !applySystemVerilogConfigOption(
                cfg, "verilog_design1_top", verilogTopOptions.design0, svConfigError) ||
            !applySystemVerilogConfigOption(
                cfg, "verilog_design2_top", verilogTopOptions.design1, svConfigError) ||
            !applySystemVerilogConfigOption(
                cfg, "vhdl_design1_top", vhdlTopOptions.design0, svConfigError) ||
            !applySystemVerilogConfigOption(
                cfg, "vhdl_design2_top", vhdlTopOptions.design1, svConfigError) ||
            !applySystemVerilogConfigOption(
                cfg, "python_design1_top", pythonTopOptions.design0, svConfigError) ||
            !applySystemVerilogConfigOption(
                cfg, "python_design2_top", pythonTopOptions.design1, svConfigError)) {
          // LCOV_EXCL_START
          SPDLOG_CRITICAL("Invalid design config option: {}", svConfigError);
          return EXIT_FAILURE;
          // LCOV_EXCL_STOP
        }

        usedConfig = true;
      } catch (const std::exception& e) {
        // LCOV_EXCL_START
        SPDLOG_CRITICAL("Failed to parse config {}: {}", cfgPath, e.what());  // LCOV_EXCL_LINE
        return EXIT_FAILURE;  // LCOV_EXCL_LINE
      }  // LCOV_EXCL_LINE
      // LCOV_EXCL_STOP
      break;
    }
  }

  // If not using config, fall back to original CLI parsing
  if (!usedConfig) {
    // LCOV_EXCL_START
    bool formatFound = false;
    int parseStart = 1;
    while (parseStart < argc) {
      std::string arg = argv[parseStart];
      if (arg == "--cex-report") {
        if (parseStart + 1 >= argc ||
            std::string(argv[parseStart + 1]).empty() ||
            argv[parseStart + 1][0] == '-') {
          SPDLOG_CRITICAL("Missing file path after --cex-report");
          return EXIT_FAILURE;
        }
        cexReportPath = argv[parseStart + 1];
        parseStart += 2;
        continue;
      }
      if (arg == "--output-dir") {
        if (parseStart + 1 >= argc ||
            std::string(argv[parseStart + 1]).empty()) {
          SPDLOG_CRITICAL("--output-dir requires a directory");
          return EXIT_FAILURE;
        }
        outputDirectory = argv[parseStart + 1];
        outputDirectoryExplicit = true;
        parseStart += 2;
        continue;
      }
      std::string btor2ExportError;
      const auto exportArgument = btor2ExportConfig.parseArgument(
          argc, argv, parseStart, btor2ExportError);
      if (exportArgument == KEPLER_FORMAL::Btor2ExportConfig::ArgumentResult::Error) {
        SPDLOG_CRITICAL("{}", btor2ExportError);
        return EXIT_FAILURE;
      }
      if (exportArgument == KEPLER_FORMAL::Btor2ExportConfig::ArgumentResult::Parsed) {
        ++parseStart;
        continue;
      }
      if (arg == "--help" || arg == "-h") {
        if (runResult != nullptr) {
          runResult->status = KEPLER_FORMAL::RunStatus::NoResult;
        }
        print_usage(argv[0]);
        return EXIT_SUCCESS;
        // LCOV_EXCL_STOP
      }
      // LCOV_EXCL_START
      if (arg == "-v" || arg == "--verification") {
        if (parseStart + 1 >= argc) {
          SPDLOG_CRITICAL("Missing verification mode after {}", arg);
          return EXIT_FAILURE;
          // LCOV_EXCL_STOP
        }
        // LCOV_EXCL_START
        std::string verificationError;
        if (!parseVerificationModeToken(argv[parseStart + 1], verificationMode, verificationError)) {
          SPDLOG_CRITICAL("Invalid verification mode: {}", verificationError);
          return EXIT_FAILURE;
          // LCOV_EXCL_STOP
        }
        // LCOV_EXCL_START
        parseStart += 2;
        continue;
      }
      if (arg == "-k" || arg == "--max-k") {
        if (parseStart + 1 >= argc) {
          SPDLOG_CRITICAL("Missing max_k after {}", arg);
          return EXIT_FAILURE;
          // LCOV_EXCL_STOP
        }
        // LCOV_EXCL_START
        std::string maxKError;
        if (!parseMaxKToken(argv[parseStart + 1], secMaxK, maxKError)) {
          SPDLOG_CRITICAL("Invalid max_k: {}", maxKError);
          return EXIT_FAILURE;
          // LCOV_EXCL_STOP
        }
        // LCOV_EXCL_START
        secMaxKExplicit = true;
        parseStart += 2;
        continue;
      }
      if (arg == "--sec-engine") {
        if (parseStart + 1 >= argc) {
          SPDLOG_CRITICAL("Missing SEC engine after {}", arg);
          return EXIT_FAILURE;
          // LCOV_EXCL_STOP
        }
        // LCOV_EXCL_START
        std::string secEngineError;
        if (!parseSecEngineToken(argv[parseStart + 1], secEngine, secEngineError)) {
          SPDLOG_CRITICAL("Invalid SEC engine: {}", secEngineError);
          return EXIT_FAILURE;
          // LCOV_EXCL_STOP
        }
        // LCOV_EXCL_START
        secEngineExplicit = true;
        parseStart += 2;
        continue;
      }
      if (arg == "--sec-encoding") {
        if (parseStart + 1 >= argc) {
          SPDLOG_CRITICAL("Missing SEC encoding after {}", arg);
          return EXIT_FAILURE;
          // LCOV_EXCL_STOP
        }
        // LCOV_EXCL_START
        std::string secEncodingError;
        if (!parseSecEncodingToken(argv[parseStart + 1], secEncoding, secEncodingError)) {
          SPDLOG_CRITICAL("Invalid SEC encoding: {}", secEncodingError);
          return EXIT_FAILURE;
          // LCOV_EXCL_STOP
        }
        // LCOV_EXCL_START
        secEncodingExplicit = true;
        parseStart += 2;
        continue;
      }
      if (arg == "--learn-internal-relations" ||
          arg == "--allow-x-equality-in-internal-relations" ||
          arg == "--binary-relation-round" ||
          arg == "--signal-correspondence") {
        if (parseStart + 1 >= argc) {
          SPDLOG_CRITICAL("Missing boolean value after {}", arg);
          return EXIT_FAILURE;
        }
        bool& value = arg == "--learn-internal-relations"
            ? internalRelationOptions.learnInternalRelations
            : arg == "--binary-relation-round"
                ? internalRelationOptions.binaryRelationRound
                : arg == "--signal-correspondence"
                    ? internalRelationOptions.signalCorrespondence
                    : internalRelationOptions.allowXEqualityInInternalRelations;
        std::string error;
        if (!parseBooleanToken(argv[parseStart + 1], arg, value, error)) {
          SPDLOG_CRITICAL("{}", error);
          return EXIT_FAILURE;
        }
        internalRelationOptionsExplicit = true;
        parseStart += 2;
        continue;
      }
      if (arg == "--signal-correspondence-step") {
        if (parseStart + 1 >= argc) {
          SPDLOG_CRITICAL("Missing cycle count after {}", arg);
          return EXIT_FAILURE;
        }
        std::string error;
        if (!parseSignalCorrespondenceStepToken(
                argv[parseStart + 1], "--signal-correspondence-step",
                internalRelationOptions.signalCorrespondenceStep, error)) {
          SPDLOG_CRITICAL("{}", error);
          return EXIT_FAILURE;
        }
        internalRelationOptionsExplicit = true;
        parseStart += 2;
        continue;
      }
      if (arg == "--latch-abstraction" || arg == "--data-latch-model" ||
          arg == "--ignore-unconnected-ports" ||
          arg == "--export-schematic-trace") {
        if (parseStart + 1 >= argc) {
          SPDLOG_CRITICAL("Missing boolean value after {}", arg);
          return EXIT_FAILURE;
        }
        bool& value =
            arg == "--latch-abstraction" ? latchAbstraction
            : arg == "--data-latch-model" ? dataLatchModel
            : arg == "--export-schematic-trace" ? exportSchematicTrace
            : ignoreUnconnectedPorts;
        std::string error;
        if (!parseBooleanToken(argv[parseStart + 1], arg, value, error)) {
          SPDLOG_CRITICAL("{}", error);
          return EXIT_FAILURE;
        }
        parseStart += 2;
        continue;
      }
      if (arg == "--sec-reset-cycles") {
        if (parseStart + 1 >= argc) {
          SPDLOG_CRITICAL("Missing SEC reset cycle count after {}", arg);
          return EXIT_FAILURE;
        }
        std::string secResetError;
        if (!parseNonNegativeSizeToken(
                argv[parseStart + 1],
                "--sec-reset-cycles",
                secResetSpec.cycles,
                secResetError)) {
          SPDLOG_CRITICAL("Invalid SEC reset cycle count: {}", secResetError);
          return EXIT_FAILURE;
        }
        secResetExplicit = true;
        parseStart += 2;
        continue;
      }
      if (arg == "--sec-reset-port") {
        if (parseStart + 1 >= argc) {
          SPDLOG_CRITICAL("Missing SEC reset port after {}", arg);
          return EXIT_FAILURE;
        }
        std::string secResetError;
        if (!parseSecResetPortToken(
                argv[parseStart + 1], secResetSpec, secResetError)) {
          SPDLOG_CRITICAL("Invalid SEC reset port: {}", secResetError);
          return EXIT_FAILURE;
        }
        secResetExplicit = true;
        parseStart += 2;
        continue;
      }
      if (arg == "--allow-boundary-mismatch") {
        allowBoundaryMismatch = true;
        ++parseStart;
        continue;
      }
      if (arg == "--set-as-boundary" || arg == "--set_as_boundary") {
        if (parseStart + 2 >= argc) {
          SPDLOG_CRITICAL(
              "Missing design path pair after {}", arg);
          return EXIT_FAILURE;
        }
        const std::string leftPath = argv[parseStart + 1];
        const std::string rightPath = argv[parseStart + 2];
        if (leftPath.empty() || rightPath.empty()) {
          SPDLOG_CRITICAL("Empty design path provided for {}", arg);
          return EXIT_FAILURE;
        }
        boundaryPairs.emplace_back(leftPath, rightPath);
        parseStart += 3;
        continue;
      }
      // LCOV_EXCL_START
      if (arg == "-naja_if") {
        inputFormatType = FormatType::NAJA_IF;
        ++parseStart;
        formatFound = true;
        break;
        // LCOV_EXCL_STOP
      }
      // LCOV_EXCL_START
      if (arg == "-verilog") {
        inputFormatType = FormatType::VERILOG;
        ++parseStart;
        formatFound = true;
        break;
        // LCOV_EXCL_STOP
      }
      // LCOV_EXCL_START
      if (arg == "-systemverilog" || arg == "-sv") {
        inputFormatType = FormatType::SYSTEMVERILOG;
        ++parseStart;
        formatFound = true;
        break;
        // LCOV_EXCL_STOP
      }
      if (arg == "-sv2v") {
        inputFormatType = FormatType::SV2V;
        ++parseStart;
        formatFound = true;
        break;
      }
      if (arg == "-vhdl") {
        inputFormatType = FormatType::VHDL;
        ++parseStart;
        formatFound = true;
        break;
      }
      if (arg == "-python" || arg == "-py") {
        inputFormatType = FormatType::PYTHON;
        ++parseStart;
        formatFound = true;
        break;
      }
      // Not a format flag: the designs are given without an input format, so
      // each one is parsed with its own (--design1_format, --design2_format).
      // The arguments from here on are the same as after a format flag.
      break;
    }
    inputFormatExplicit = formatFound;

    // LCOV_EXCL_START
    bool explicitDesignFlags = false;
    std::vector<std::string>* currentDesign = nullptr;
    bool currentLiberty = false;
    std::vector<std::string> inputPaths;
    // LCOV_EXCL_STOP

    // LCOV_EXCL_START
    for (int i = parseStart; i < argc; ++i) {
      std::string arg = argv[i];
      if (arg == "--cex-report") {
        if (i + 1 >= argc || std::string(argv[i + 1]).empty() ||
            argv[i + 1][0] == '-') {
          SPDLOG_CRITICAL("Missing file path after --cex-report");
          return EXIT_FAILURE;
        }
        cexReportPath = argv[++i];
        continue;
      }
      if (arg == "--output-dir") {
        if (i + 1 >= argc || std::string(argv[i + 1]).empty()) {
          SPDLOG_CRITICAL("--output-dir requires a directory");
          return EXIT_FAILURE;
        }
        outputDirectory = argv[++i];
        outputDirectoryExplicit = true;
        continue;
      }
      std::string btor2ExportError;
      const auto exportArgument = btor2ExportConfig.parseArgument(
          argc, argv, i, btor2ExportError);
      if (exportArgument == KEPLER_FORMAL::Btor2ExportConfig::ArgumentResult::Error) {
        SPDLOG_CRITICAL("{}", btor2ExportError);
        return EXIT_FAILURE;
      }
      if (exportArgument == KEPLER_FORMAL::Btor2ExportConfig::ArgumentResult::Parsed) {
        continue;
      }
      if (arg == "-v" || arg == "--verification") {
        if (i + 1 >= argc) {
          SPDLOG_CRITICAL("Missing verification mode after {}", arg);
          return EXIT_FAILURE;
          // LCOV_EXCL_STOP
        }
        // LCOV_EXCL_START
        std::string verificationError;
        if (!parseVerificationModeToken(argv[++i], verificationMode, verificationError)) {
          SPDLOG_CRITICAL("Invalid verification mode: {}", verificationError);
          return EXIT_FAILURE;
          // LCOV_EXCL_STOP
        }
        // LCOV_EXCL_START
        continue;
      }
      if (arg == "-k" || arg == "--max-k") {
        if (i + 1 >= argc) {
          SPDLOG_CRITICAL("Missing max_k after {}", arg);
          return EXIT_FAILURE;
          // LCOV_EXCL_STOP
        }
        // LCOV_EXCL_START
        std::string maxKError;
        if (!parseMaxKToken(argv[++i], secMaxK, maxKError)) {
          SPDLOG_CRITICAL("Invalid max_k: {}", maxKError);
          return EXIT_FAILURE;
          // LCOV_EXCL_STOP
        }
        // LCOV_EXCL_START
        secMaxKExplicit = true;
        continue;
      }
      if (arg == "--sec-engine") {
        if (i + 1 >= argc) {
          SPDLOG_CRITICAL("Missing SEC engine after {}", arg);
          return EXIT_FAILURE;
          // LCOV_EXCL_STOP
        }
        // LCOV_EXCL_START
        std::string secEngineError;
        if (!parseSecEngineToken(argv[++i], secEngine, secEngineError)) {
          SPDLOG_CRITICAL("Invalid SEC engine: {}", secEngineError);
          return EXIT_FAILURE;
          // LCOV_EXCL_STOP
        }
        // LCOV_EXCL_START
        secEngineExplicit = true;
        continue;
      }
      if (arg == "--sec-encoding") {
        if (i + 1 >= argc) {
          SPDLOG_CRITICAL("Missing SEC encoding after {}", arg);
          return EXIT_FAILURE;
          // LCOV_EXCL_STOP
        }
        // LCOV_EXCL_START
        std::string secEncodingError;
        if (!parseSecEncodingToken(argv[++i], secEncoding, secEncodingError)) {
          SPDLOG_CRITICAL("Invalid SEC encoding: {}", secEncodingError);
          return EXIT_FAILURE;
          // LCOV_EXCL_STOP
        }
        // LCOV_EXCL_START
        secEncodingExplicit = true;
        continue;
      }
      if (arg == "--learn-internal-relations" ||
          arg == "--allow-x-equality-in-internal-relations" ||
          arg == "--binary-relation-round" ||
          arg == "--signal-correspondence") {
        if (i + 1 >= argc) {
          SPDLOG_CRITICAL("Missing boolean value after {}", arg);
          return EXIT_FAILURE;
        }
        bool& value = arg == "--learn-internal-relations"
            ? internalRelationOptions.learnInternalRelations
            : arg == "--binary-relation-round"
                ? internalRelationOptions.binaryRelationRound
                : arg == "--signal-correspondence"
                    ? internalRelationOptions.signalCorrespondence
                    : internalRelationOptions.allowXEqualityInInternalRelations;
        std::string error;
        if (!parseBooleanToken(argv[i + 1], arg, value, error)) {
          SPDLOG_CRITICAL("{}", error);
          return EXIT_FAILURE;
        }
        internalRelationOptionsExplicit = true;
        ++i;
        continue;
      }
      if (arg == "--signal-correspondence-step") {
        if (i + 1 >= argc) {
          SPDLOG_CRITICAL("Missing cycle count after {}", arg);
          return EXIT_FAILURE;
        }
        std::string error;
        if (!parseSignalCorrespondenceStepToken(
                argv[i + 1], "--signal-correspondence-step",
                internalRelationOptions.signalCorrespondenceStep, error)) {
          SPDLOG_CRITICAL("{}", error);
          return EXIT_FAILURE;
        }
        internalRelationOptionsExplicit = true;
        ++i;
        continue;
      }
      if (arg == "--latch-abstraction" || arg == "--data-latch-model" ||
          arg == "--ignore-unconnected-ports" ||
          arg == "--export-schematic-trace") {
        if (i + 1 >= argc) {
          SPDLOG_CRITICAL("Missing boolean value after {}", arg);
          return EXIT_FAILURE;
        }
        bool& value =
            arg == "--latch-abstraction" ? latchAbstraction
            : arg == "--data-latch-model" ? dataLatchModel
            : arg == "--export-schematic-trace" ? exportSchematicTrace
            : ignoreUnconnectedPorts;
        std::string error;
        if (!parseBooleanToken(argv[i + 1], arg, value, error)) {
          SPDLOG_CRITICAL("{}", error);
          return EXIT_FAILURE;
        }
        ++i;
        continue;
      }
      if (arg == "--sec-reset-cycles") {
        if (i + 1 >= argc) {
          SPDLOG_CRITICAL("Missing SEC reset cycle count after {}", arg);
          return EXIT_FAILURE;
        }
        std::string secResetError;
        if (!parseNonNegativeSizeToken(
                argv[++i],
                "--sec-reset-cycles",
                secResetSpec.cycles,
                secResetError)) {
          SPDLOG_CRITICAL("Invalid SEC reset cycle count: {}", secResetError);
          return EXIT_FAILURE;
        }
        secResetExplicit = true;
        continue;
      }
      if (arg == "--sec-reset-port") {
        if (i + 1 >= argc) {
          SPDLOG_CRITICAL("Missing SEC reset port after {}", arg);
          return EXIT_FAILURE;
        }
        std::string secResetError;
        if (!parseSecResetPortToken(argv[++i], secResetSpec, secResetError)) {
          SPDLOG_CRITICAL("Invalid SEC reset port: {}", secResetError);
          return EXIT_FAILURE;
        }
        secResetExplicit = true;
        continue;
      }
      if (arg == "--allow-boundary-mismatch") {
        allowBoundaryMismatch = true;
        continue;
      }
      if (arg == "--set-as-boundary" || arg == "--set_as_boundary") {
        if (i + 2 >= argc) {
          SPDLOG_CRITICAL("Missing design path pair after {}", arg);
          return EXIT_FAILURE;
        }
        const std::string leftPath = argv[++i];
        const std::string rightPath = argv[++i];
        if (leftPath.empty() || rightPath.empty()) {
          SPDLOG_CRITICAL("Empty design path provided for {}", arg);
          return EXIT_FAILURE;
        }
        boundaryPairs.emplace_back(leftPath, rightPath);
        continue;
      }
      // LCOV_EXCL_START
      if (arg == "--design1") {
        explicitDesignFlags = true;
        currentDesign = &designInputs.design0;
        currentLiberty = false;
        continue;
        // LCOV_EXCL_STOP
      }
      // LCOV_EXCL_START
      if (arg == "--design2") {
        explicitDesignFlags = true;
        currentDesign = &designInputs.design1;
        currentLiberty = false;
        continue;
        // LCOV_EXCL_STOP
      }
      // LCOV_EXCL_START
      if (arg == "--liberty" || arg == "--lib") {
        explicitDesignFlags = true;
        currentDesign = nullptr;
        currentLiberty = true;
        continue;
        // LCOV_EXCL_STOP
      }
      // LCOV_EXCL_START
      if (arg == "--verilog_preprocessing") {
        verilogPreprocessing = true;
        continue;
        // LCOV_EXCL_STOP
      }
      if (arg == "--sv_single_unit" || arg == "--sv-single-unit") {
        svSingleUnit = true;
        continue;
      }
      // LCOV_EXCL_START
      if (arg == "--compact") {
        compactMode = true;
        continue;
        // LCOV_EXCL_STOP
      }
      // LCOV_EXCL_START
      if (arg == "--report-skipped-pos") {
        reportSkippedPOs = true;
        continue;
        // LCOV_EXCL_STOP
      }
      // LCOV_EXCL_START
      if (arg == "--design1_format" || arg == "--design2_format") {
        if (i + 1 >= argc) {
          SPDLOG_CRITICAL("Missing format after {}", arg);
          return EXIT_FAILURE;
        }
        const std::string token = argv[++i];
        auto& designFormatOption =
            designFormatOptions[arg == "--design1_format" ? 0 : 1];
        designFormatOption = parseDesignFormatToken(token);
        if (!designFormatOption) {
          SPDLOG_CRITICAL("Unrecognized format for {}: {}", arg, token);
          return EXIT_FAILURE;
        }
        continue;
      }
      if (arg == "--sv_design1_flist" || arg == "--sv_design2_flist" ||
          arg == "--verilog_design1_top" || arg == "--verilog_design2_top" ||
          arg == "--vhdl_design1_top" || arg == "--vhdl_design2_top" ||
          arg == "--python_design1_top" || arg == "--python_design2_top" ||
          arg == "--sv_design1_top" || arg == "--sv_design2_top") {
        if (i + 1 >= argc) {
          SPDLOG_CRITICAL("Missing value after {}", arg);
          return EXIT_FAILURE;
          // LCOV_EXCL_STOP
        }
        // LCOV_EXCL_START
        const std::string value = argv[++i];
        if (value.empty()) {
          SPDLOG_CRITICAL("Empty value provided for {}", arg);
          return EXIT_FAILURE;
          // LCOV_EXCL_STOP
        }
        // LCOV_EXCL_START
        if (arg == "--sv_design1_flist") {
          systemVerilogOptions.design0.flist = value;
        } else if (arg == "--sv_design2_flist") {
          systemVerilogOptions.design1.flist = value;
        } else if (arg == "--sv_design1_top") {
          systemVerilogOptions.design0.top = value;
        } else if (arg == "--sv_design2_top") {
          systemVerilogOptions.design1.top = value;
        } else if (arg == "--verilog_design1_top") {
          verilogTopOptions.design0 = value;
        } else if (arg == "--vhdl_design1_top") {
          vhdlTopOptions.design0 = value;
        } else if (arg == "--vhdl_design2_top") {
          vhdlTopOptions.design1 = value;
        } else if (arg == "--python_design1_top") {
          pythonTopOptions.design0 = value;
        } else if (arg == "--python_design2_top") {
          pythonTopOptions.design1 = value;
        } else {
          verilogTopOptions.design1 = value;
          // LCOV_EXCL_STOP
        }
        // LCOV_EXCL_START
        continue;
      }
      // LCOV_EXCL_STOP

      // LCOV_EXCL_START
      if (!arg.empty() && arg[0] == '-') {
        SPDLOG_CRITICAL("Unrecognized option: {}", arg);
        return EXIT_FAILURE;
        // LCOV_EXCL_STOP
      }

      // LCOV_EXCL_START
      if (explicitDesignFlags) {
        if (currentLiberty) {
          libertyFiles.push_back(arg);
        } else if (currentDesign) {
          currentDesign->push_back(arg);
        } else {
        // LCOV_EXCL_STOP
          // LCOV_EXCL_START
          // LCOV_DISABLED_START
          SPDLOG_CRITICAL("Provide --design1 or --design2 before netlist paths");
          return EXIT_FAILURE;
          // LCOV_DISABLED_STOP
          // LCOV_EXCL_STOP
        }
      // LCOV_EXCL_START
      } else {
        inputPaths.emplace_back(arg);
        // LCOV_EXCL_STOP
      }
    // LCOV_EXCL_START
    }
    // LCOV_EXCL_STOP

    // LCOV_EXCL_START
    if (!explicitDesignFlags) {
      if (inputPaths.size() > 2) {
        for (size_t i = 2; i < inputPaths.size(); ++i) {
          libertyFiles.push_back(inputPaths[i]);
        }
      }
      if (inputPaths.size() >= 1) {
        designInputs.design0.emplace_back(inputPaths[0]);
      }
      if (inputPaths.size() >= 2) {
        designInputs.design1.emplace_back(inputPaths[1]);
      }
    }
  }
  // LCOV_EXCL_STOP

  const std::string runLogFilePath = configureMainLogger(
      logLevel, verificationMode == VerificationMode::SEC, logFileName);

  SPDLOG_INFO("KEPLER FORMAL: Run.");
  if (inputFormatExplicit) {
    if (designFormatOptions[0] || designFormatOptions[1]) {
      SPDLOG_CRITICAL(
          "A design format (--design1_format, --design2_format, or "
          "design1_format, design2_format in the config) cannot be combined "
          "with an input format for both designs");
      return EXIT_FAILURE;
    }
  } else {
    // No input format: each design is parsed with its own, Verilog unless it
    // names another. Two designs of one format are that format's own mode.
    for (auto& designFormatOption : designFormatOptions) {
      if (!designFormatOption) {
        designFormatOption = FormatType::VERILOG;
      }
    }
    inputFormatType = designFormatOptions[0] == designFormatOptions[1]
                          ? *designFormatOptions[0]
                          : FormatType::PER_DESIGN;
  }
  // The format each design is parsed with: the same for both, except in sv2v
  // (SystemVerilog, then Verilog) and when the designs name different ones.
  const auto designFormat = [&](int designIndex) {
    if (inputFormatType == FormatType::PER_DESIGN) {
      return *designFormatOptions[designIndex];
    }
    if (inputFormatType == FormatType::SV2V) {
      return designIndex == 0 ? FormatType::SYSTEMVERILOG
                              : FormatType::VERILOG;
    }
    return inputFormatType;
  };
  const auto anyDesignUses = [&](FormatType format) {
    return designFormat(0) == format || designFormat(1) == format;
  };
  std::string inputFormatName = "VERILOG";
  std::string inputFormatToken = "verilog";
  if (inputFormatType == FormatType::NAJA_IF) {
    // LCOV_EXCL_START
    inputFormatName = "SNL";
    inputFormatToken = "naja_if";
  }
  // LCOV_EXCL_STOP
  if (inputFormatType == FormatType::SYSTEMVERILOG) {
    // LCOV_EXCL_START
    inputFormatName = "SYSTEMVERILOG";
    inputFormatToken = "systemverilog";
  }
  // LCOV_EXCL_STOP
  if (inputFormatType == FormatType::SV2V) {
    inputFormatName = "SV2V";
    inputFormatToken = "sv2v";
  }
  if (inputFormatType == FormatType::VHDL) {
    inputFormatName = "VHDL";
    inputFormatToken = "vhdl";
  }
  if (inputFormatType == FormatType::PYTHON) {
    inputFormatName = "PYTHON";
    inputFormatToken = "python";
  }
  if (inputFormatType == FormatType::PER_DESIGN) {
    inputFormatName = "PER DESIGN";
    inputFormatToken = std::string(designFormatName(designFormat(0))) + "+" +
                       designFormatName(designFormat(1));
  }
  if (runResult != nullptr) {
    runResult->inputFormat = inputFormatToken;
    runResult->svSingleUnit = svSingleUnit;
    runResult->verification = verificationModeName(verificationMode);
    runResult->logFile = runLogFilePath;
  }
  SPDLOG_INFO("Input format: {}", inputFormatName);
  if (inputFormatType == FormatType::PER_DESIGN) {
    SPDLOG_INFO("Design 1 format: {}", designFormatName(designFormat(0)));
    SPDLOG_INFO("Design 2 format: {}", designFormatName(designFormat(1)));
  }
  if (anyDesignUses(FormatType::SYSTEMVERILOG)) {
    SPDLOG_INFO("SystemVerilog compilation units: {}",
                svSingleUnit ? "single" : "one per file");
  }
  if (!runLogFilePath.empty()) {
    SPDLOG_INFO("Run log: {}", runLogFilePath);
  }
  logDesignPaths("Netlist 1", designInputs.design0);
  logDesignPaths("Netlist 2", designInputs.design1);
  for (size_t pairIndex = 0; pairIndex < boundaryPairs.size(); ++pairIndex) {
    SPDLOG_INFO(
        "Boundary pair {}: design 1 `{}`; design 2 `{}`",
        pairIndex,
        boundaryPairs[pairIndex].first,
        boundaryPairs[pairIndex].second);
  }

  // Basic validation
  if (inputFormatType == FormatType::SYSTEMVERILOG) {
    // LCOV_EXCL_START
    if (!hasSystemVerilogSources(designInputs.design0, systemVerilogOptions.design0) ||
        !hasSystemVerilogSources(designInputs.design1, systemVerilogOptions.design1)) {
      SPDLOG_CRITICAL(
      // LCOV_EXCL_STOP
          "Need SystemVerilog input sources for both designs (files and/or per-design flists)");
      // LCOV_EXCL_START
      print_usage(argv[0]);
      return EXIT_FAILURE;
      // LCOV_EXCL_STOP
    }
  } else if (inputFormatType == FormatType::SV2V) {
    if (!hasSystemVerilogSources(designInputs.design0, systemVerilogOptions.design0)) {
      SPDLOG_CRITICAL(
          "Need SystemVerilog input sources for design 1 (files and/or flist)");
      print_usage(argv[0]);
      return EXIT_FAILURE;
    }
    if (designInputs.design1.empty()) {
      SPDLOG_CRITICAL("Need Verilog input sources for design 2");
      print_usage(argv[0]);
      return EXIT_FAILURE;
    }
  } else if (inputFormatType == FormatType::PER_DESIGN) {
    for (int designIndex = 0; designIndex < 2; ++designIndex) {
      const auto& designPaths =
          designIndex == 0 ? designInputs.design0 : designInputs.design1;
      const FormatType format = designFormat(designIndex);
      const bool hasSources =
          format == FormatType::SYSTEMVERILOG
              ? hasSystemVerilogSources(
                    designPaths,
                    designIndex == 0 ? systemVerilogOptions.design0
                                     : systemVerilogOptions.design1)
              : !designPaths.empty();
      if (!hasSources) {
        SPDLOG_CRITICAL("Need {} input sources for design {}",
                        designFormatName(format), designIndex + 1);
        print_usage(argv[0]);
        return EXIT_FAILURE;
      }
      if (format == FormatType::NAJA_IF && designPaths.size() != 1) {
        SPDLOG_CRITICAL("SNL input only supports one file per design");
        return EXIT_FAILURE;
      }
    }
  } else if (designInputs.design0.empty() || designInputs.design1.empty()) {
    // LCOV_EXCL_START
    SPDLOG_CRITICAL("Need two input netlist paths (one per design)");
    print_usage(argv[0]);
    return EXIT_FAILURE;
    // LCOV_EXCL_STOP
  }
  if (inputFormatType == FormatType::NAJA_IF &&
      // LCOV_EXCL_START
      (designInputs.design0.size() != 1 || designInputs.design1.size() != 1)) {
    SPDLOG_CRITICAL("SNL input only supports one file per design");
    return EXIT_FAILURE;
    // LCOV_EXCL_STOP
  }
  if ((inputFormatType == FormatType::SYSTEMVERILOG ||
       inputFormatType == FormatType::SV2V) &&
      verificationMode != VerificationMode::SEC) {
    SPDLOG_CRITICAL(
        "SystemVerilog input formats require SEC verification (-v sec or verification: sec)");
    return EXIT_FAILURE;
  }
  if (inputFormatType == FormatType::VHDL &&
      verificationMode != VerificationMode::SEC) {
    SPDLOG_CRITICAL(
        "VHDL input format requires SEC verification (-v sec or verification: sec)");
    return EXIT_FAILURE;
  }
  if (inputFormatType == FormatType::PER_DESIGN &&
      verificationMode != VerificationMode::SEC &&
      (anyDesignUses(FormatType::SYSTEMVERILOG) ||
       anyDesignUses(FormatType::VHDL))) {
    SPDLOG_CRITICAL(
        "SystemVerilog and VHDL designs require SEC verification (-v sec or verification: sec)");
    return EXIT_FAILURE;
  }
  std::string btor2ExportError;
  if (!btor2ExportConfig.validate(
          verificationMode == VerificationMode::SEC, btor2ExportError)) {
    SPDLOG_CRITICAL("Invalid BTOR2 export options: {}", btor2ExportError);
    return EXIT_FAILURE;
  }
  if (verificationMode == VerificationMode::LEC && secMaxKExplicit) {
    // LCOV_EXCL_START
    SPDLOG_CRITICAL("max_k/-k is only supported with SEC verification");
    return EXIT_FAILURE;
    // LCOV_EXCL_STOP
  }
  if (verificationMode == VerificationMode::LEC && secEngineExplicit) {
    // LCOV_EXCL_START
    SPDLOG_CRITICAL("sec_engine/--sec-engine is only supported with SEC verification");
    return EXIT_FAILURE;
    // LCOV_EXCL_STOP
  }
  if (verificationMode == VerificationMode::LEC && outputDirectoryExplicit) {
    SPDLOG_CRITICAL(
        "output_dir/--output-dir is only supported with SEC verification");
    return EXIT_FAILURE;
  }
  if (verificationMode == VerificationMode::LEC && secEncodingExplicit) {
    // LCOV_EXCL_START
    SPDLOG_CRITICAL("sec_encoding/--sec-encoding is only supported with SEC verification");  // LCOV_EXCL_LINE
    return EXIT_FAILURE;  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }
  if (verificationMode == VerificationMode::LEC && internalRelationOptionsExplicit) {
    SPDLOG_CRITICAL("Internal relation options are only supported with SEC verification");
    return EXIT_FAILURE;
  }
  if (verificationMode == VerificationMode::LEC && secResetExplicit) {
    SPDLOG_CRITICAL("sec_reset/--sec-reset-* is only supported with SEC verification");
    return EXIT_FAILURE;
  }
  if (!boundaryPairs.empty() && (useScopes || cleanScopes)) {
    SPDLOG_CRITICAL(
        "set_as_boundary/--set-as-boundary cannot be combined with scope extraction or cleaning");
    return EXIT_FAILURE;
  }
  if (secResetExplicit) {
    std::string secResetError;
    if (!validateSecResetSpec(secResetSpec, secResetError)) {
      SPDLOG_CRITICAL("Invalid SEC reset bootstrap: {}", secResetError);
      return EXIT_FAILURE;
    }
  }
  if (verificationMode == VerificationMode::SEC) {
    if (useScopes || cleanScopes) {
      // LCOV_EXCL_START
      SPDLOG_CRITICAL("SEC verification does not support scope extraction/cleaning");
      return EXIT_FAILURE;
      // LCOV_EXCL_STOP
    }
    if (dumpCnf) {
      // LCOV_EXCL_START
      SPDLOG_CRITICAL("SEC verification does not support CNF export");
      return EXIT_FAILURE;
      // LCOV_EXCL_STOP
    }
  }
  for (const auto& libraryFile : libertyFiles) {
    if (isPythonLoaderPath(libraryFile)) {
      // LCOV_EXCL_START
      SPDLOG_CRITICAL(
      // LCOV_EXCL_STOP
          "Python primitive loader {} must be provided through YAML config key "
          "py_tech_files, not liberty_files/--liberty inputs",
          libraryFile);
      // LCOV_EXCL_START
      return EXIT_FAILURE;
      // LCOV_EXCL_STOP
    }
  }
  systemVerilogOptions.design0.singleUnit = svSingleUnit;
  systemVerilogOptions.design1.singleUnit = svSingleUnit;
  if (inputFormatType != FormatType::SYSTEMVERILOG &&
      inputFormatType != FormatType::SV2V &&
      inputFormatType != FormatType::PER_DESIGN &&
      (svSingleUnit ||
       systemVerilogOptions.design0.flist || systemVerilogOptions.design0.top ||
       systemVerilogOptions.design1.flist || systemVerilogOptions.design1.top)) {
    // LCOV_EXCL_START
    SPDLOG_CRITICAL(
        "SystemVerilog design options are only valid with -systemverilog/-sv/-sv2v input");
    return EXIT_FAILURE;
    // LCOV_EXCL_STOP
  }
  if (inputFormatType == FormatType::SV2V &&
      (systemVerilogOptions.design1.flist || systemVerilogOptions.design1.top)) {
    SPDLOG_CRITICAL(
        "sv2v format only accepts SystemVerilog options for design 1; "
        "design 2 is parsed as Verilog");
    return EXIT_FAILURE;
  }
  if (inputFormatType != FormatType::VERILOG &&
      inputFormatType != FormatType::SV2V &&
      inputFormatType != FormatType::PER_DESIGN &&
      (verilogTopOptions.design0 || verilogTopOptions.design1)) {
    SPDLOG_CRITICAL(
        "Verilog top options are only valid with -verilog/-sv2v input");
    return EXIT_FAILURE;
  }
  if (inputFormatType != FormatType::VHDL &&
      inputFormatType != FormatType::PER_DESIGN &&
      (vhdlTopOptions.design0 || vhdlTopOptions.design1)) {
    SPDLOG_CRITICAL("VHDL top options are only valid with -vhdl input");
    return EXIT_FAILURE;
  }
  if (inputFormatType != FormatType::PYTHON &&
      inputFormatType != FormatType::PER_DESIGN &&
      (pythonTopOptions.design0 || pythonTopOptions.design1)) {
    SPDLOG_CRITICAL("Python top options are only valid with -python input");
    return EXIT_FAILURE;
  }
  if (inputFormatType == FormatType::SV2V && verilogTopOptions.design0) {
    SPDLOG_CRITICAL(
        "sv2v format only accepts a Verilog top option for design 2; "
        "design 1 is parsed as SystemVerilog");
    return EXIT_FAILURE;
  }
  if (inputFormatType == FormatType::PER_DESIGN) {
    // A per-format option belongs to one design and needs that design to use
    // the format.
    for (int designIndex = 0; designIndex < 2; ++designIndex) {
      const bool first = designIndex == 0;
      const auto& svDesignOptions =
          first ? systemVerilogOptions.design0 : systemVerilogOptions.design1;
      const struct {
        bool given;
        FormatType format;
      } formatOptions[] = {
          {svDesignOptions.flist.has_value() || svDesignOptions.top.has_value(),
           FormatType::SYSTEMVERILOG},
          {(first ? verilogTopOptions.design0 : verilogTopOptions.design1)
               .has_value(),
           FormatType::VERILOG},
          {(first ? vhdlTopOptions.design0 : vhdlTopOptions.design1)
               .has_value(),
           FormatType::VHDL},
          {(first ? pythonTopOptions.design0 : pythonTopOptions.design1)
               .has_value(),
           FormatType::PYTHON},
      };
      for (const auto& option : formatOptions) {
        if (option.given && option.format != designFormat(designIndex)) {
          SPDLOG_CRITICAL(
              "A {} option was given for design {}, whose format is {}",
              designFormatName(option.format),
              designIndex + 1,
              designFormatName(designFormat(designIndex)));
          return EXIT_FAILURE;
        }
      }
    }
    if (svSingleUnit && !anyDesignUses(FormatType::SYSTEMVERILOG)) {
      SPDLOG_CRITICAL(
          "sv_single_unit needs a design whose format is systemverilog");
      return EXIT_FAILURE;
    }
  }
  std::string svValidationError;
  if (!validateSystemVerilogOptions(systemVerilogOptions, svValidationError)) {
    // LCOV_EXCL_START
    // validateSystemVerilogOptions only fails for empty values, which the public
    // CLI/config parsing already rejects before reaching this point.
    // LCOV_DISABLED_START
    SPDLOG_CRITICAL("Invalid SystemVerilog options: {}", svValidationError);
    return EXIT_FAILURE;
    // LCOV_DISABLED_STOP
    // LCOV_EXCL_STOP
  }

  auto solverType = KEPLER_FORMAL::Config::getSolverType();
  KEPLER_FORMAL::Config::setReportSkippedPOs(reportSkippedPOs);
  KEPLER_FORMAL::Config::setSecLatchAbstraction(latchAbstraction);
  KEPLER_FORMAL::Config::setSecDataLatchModel(dataLatchModel);
  KEPLER_FORMAL::Config::setIgnoreUnconnectedPorts(ignoreUnconnectedPorts);
  const char* solverName =
      solverType == KEPLER_FORMAL::Config::SolverType::KISSAT
          ? "KISSAT"
          // LCOV_EXCL_START
          : (solverType == KEPLER_FORMAL::Config::SolverType::CADICAL
          // LCOV_EXCL_STOP
                 ? "CADICAL"
                 : "GLUCOSE");
  SPDLOG_INFO("Solver: {}", solverName);
  SPDLOG_INFO("Verification: {}", verificationModeName(verificationMode));
  if (verificationMode == VerificationMode::SEC) {
    SPDLOG_INFO("SEC max_k: {}", secMaxK);
    SPDLOG_INFO("SEC engine: {}", secEngineName(secEngine));
    SPDLOG_INFO("SEC encoding: {}", secEncodingName(secEncoding));
    SPDLOG_INFO("SEC internal relations: learn={} allow_x_equality={} binary_relation_round={} "
                "signal_correspondence={} signal_correspondence_step={}",
                internalRelationOptions.learnInternalRelations,
                internalRelationOptions.allowXEqualityInInternalRelations,
                internalRelationOptions.binaryRelationRound,
                internalRelationOptions.signalCorrespondence,
                internalRelationOptions.signalCorrespondenceStep);
    if (secResetSpec.enabled()) {
      SPDLOG_INFO("SEC reset bootstrap: {} cycle(s)", secResetSpec.cycles);
      for (const auto& port : secResetSpec.ports) {
        SPDLOG_INFO(
            "SEC reset bootstrap port: {} active={}",
            port.name,
            port.activeValue ? 1 : 0);
      }
    }
  }
  // The report and the schematic trace are written from the same complete
  // counterexample, on the elaborated designs.
  const bool counterexampleFiles =
      !cexReportPath.empty() || exportSchematicTrace;
  if (counterexampleFiles) {
    const char* option =
        cexReportPath.empty() ? "--export-schematic-trace" : "--cex-report";
    if (useScopes || cleanScopes) {
      SPDLOG_CRITICAL(
          "{} requires whole-design verification without scope "
          "cleaning",
          option);
      return EXIT_FAILURE;
    }
    if (compactMode) {
      SPDLOG_INFO(
          "Retaining elaborated designs for counterexample diagnosis "
          "({}).",
          option);
      compactMode = false;
    }
  }
  SPDLOG_INFO("Compact mode: {}", compactMode ? "enabled" : "disabled");
  SPDLOG_INFO("Skipped PO reports: {}", reportSkippedPOs ? "enabled" : "disabled");
  SPDLOG_INFO("SEC latch abstraction: {}", latchAbstraction ? "enabled" : "disabled");
  SPDLOG_INFO("SEC data-enabled latch model: {}", dataLatchModel ? "enabled" : "disabled");
  if (!libertyFiles.empty()) {
    for (const auto& lf : libertyFiles) SPDLOG_INFO("Library: {}", lf);
  }
  if (!pythonFiles.empty() || anyDesignUses(FormatType::PYTHON)) {
    try {
      primitiveLoader.prepare(argv[0]);
    } catch (const std::exception& error) {
      if (runResult != nullptr) runResult->reason = error.what();
      SPDLOG_CRITICAL("{}", error.what());
      return EXIT_FAILURE;
    }
    for (const auto& pf : pythonFiles) SPDLOG_INFO("Python library: {}", pf);
  }
  // LCOV_EXCL_STOP

  const auto cexOptions = [&]() {
    KEPLER_FORMAL::CExReportOptions options;
    options.path = cexReportPath;
    for (int i = 0; i < argc; ++i) options.arguments.emplace_back(argv[i]);
    options.engine = verificationMode == VerificationMode::LEC         ? "lec"
                     : secEngine == KEPLER_FORMAL::SEC::SecEngine::Pdr ? "pdr"
                     : secEngine == KEPLER_FORMAL::SEC::SecEngine::Imc
                         ? "imc"
                         : "k_induction";
    options.boundaries = boundaryPairs;
    options.resetCycles = secResetSpec.cycles;
    for (const auto& port : secResetSpec.ports)
      options.resetPorts.emplace_back(port.name, port.activeValue);
    for (size_t side = 0; side < 2; ++side) {
      auto& design = options.designs[side];
      design = cexElaboration[side];
      design.format = designFormatName(designFormat(side));
      design.files = side == 0 ? designInputs.design0 : designInputs.design1;
      design.liberty = libertyFiles;
      design.pythonTechFiles = pythonFiles;
      const auto& sv = side == 0 ? systemVerilogOptions.design0
                                 : systemVerilogOptions.design1;
      if (sv.flist) design.flist = *sv.flist;
      design.singleUnit = design.singleUnit || sv.singleUnit;
      design.verilogPreprocessing = verilogPreprocessing;
    }
    return options;
  };

  // Writes what was asked for about a difference: the counterexample report,
  // and the schematic trace, the report with the schematic items, into
  // `schematicFolder`.
  const auto writeCounterexampleFiles =
      [&](const KEPLER_FORMAL::SEC::KInductionResult::CounterexampleWitness&
              witness,
          naja::NL::SNLDesign* reference, naja::NL::SNLDesign* candidate,
          const std::filesystem::path& schematicFolder) {
        if (!cexReportPath.empty()) {
          KEPLER_FORMAL::writeCExReport(cexOptions(), witness, reference,
                                        candidate);
        }
        if (exportSchematicTrace) {
          auto options = cexOptions();
          options.path = schematicFolder / "schematic_trace.json";
          options.schematicItems = true;
          KEPLER_FORMAL::writeCExReport(options, witness, reference,
                                        candidate);
        }
      };

  auto reportSecResult =
      [&](const KEPLER_FORMAL::SEC::SequentialEquivalenceResult& result) {
        if (runResult != nullptr) {
          runResult->bound = result.bound;
          runResult->reason = result.reason;
          runResult->coveredOutputs = result.coveredOutputs;
          runResult->totalOutputs = result.totalOutputs;
          runResult->skippedObservedOutputs = result.skippedObservedOutputs;
          if (result.proofProgress.has_value()) {
            runResult->provenOutputs = result.proofProgress->provenOutputs;
            runResult->unprovenOutputs.clear();
            runResult->unprovenOutputs.reserve(
                result.proofProgress->unprovenOutputs.size());
            for (const auto& output : result.proofProgress->unprovenOutputs) {
              runResult->unprovenOutputs.push_back(output.name);
            }
          } else if (
              result.status ==
                  KEPLER_FORMAL::SEC::SequentialEquivalenceStatus::Equivalent ||
              result.status == KEPLER_FORMAL::SEC::SequentialEquivalenceStatus::PartiallyProved) {
            runResult->provenOutputs = result.coveredOutputs;
          }
        }
        // Naja creates its logger lazily and may replace spdlog's default
        // logger while loading SystemVerilog. Restore the run logger before
        // reporting the result so the requested SEC log remains complete.
        if (auto mainLogger = spdlog::get("kepler_formal_main_logger")) {
          spdlog::set_default_logger(mainLogger);
        }
        if (result.totalOutputs != 0) {
          SPDLOG_INFO(
              "SEC checked-output coverage: {:.2f}% ({}/{} covered/existing outputs).",
              result.outputCoveragePercent(),
              result.coveredOutputs,
              result.totalOutputs);
        }
        for (const auto& warning : secIncompleteResetWarnings(result.resetReport)) {
          SPDLOG_WARN("{}", warning);
        }
        if (result.proofProgress.has_value()) {
          const auto& progress = *result.proofProgress;
          SPDLOG_INFO(
              "SEC {} proven outputs: {}/{}",
              progress.engineLabel,
              progress.provenOutputs,
              progress.totalOutputs);
          for (const auto& output : progress.unprovenOutputs) {
            SPDLOG_INFO(  // LCOV_EXCL_LINE
                "SEC {} not proven output[{}]={}",
                progress.engineLabel,
                output.index,
                output.name);
          }
        }
        if (!result.skippedObservedOutputs.empty()) {
          // LCOV_EXCL_START
          std::ostringstream skippedOutputs;
          for (const auto& skippedOutput : result.skippedObservedOutputs) {
            skippedOutputs << "  - " << skippedOutput << "\n";
            // LCOV_EXCL_STOP
          }
          // LCOV_EXCL_START
          SPDLOG_INFO(
          // LCOV_EXCL_STOP
              "SEC skipped observed outputs due to extraction or coverage "
              "limitations:\n{}",
              skippedOutputs.str());
        // LCOV_EXCL_START
        }
        // LCOV_EXCL_STOP
        // LCOV_EXCL_STOP
        if (reportSkippedPOs) {
          // LCOV_EXCL_START
          writeBoundaryTermsReport(
              kBoundaryTermsReport, result.extractedBoundaryReports);
          writeResetUnanchoredSkippedOutputsReport(
              kSkippedResetUnanchoredPOReport,
              result.resetUnanchoredSkippedOutputs);
          writeMultiClockDomainSkippedOutputsReport(
              kSkippedMultiClockDomainPOReport,
              result.multiClockDomainSkippedOutputs);
          writeOpaqueCellSkippedOutputsReport(
              kSkippedOpaqueCellPOReport,
              result.opaqueCellSkippedOutputs);
        }
        // LCOV_EXCL_STOP
        switch (result.status) {
          case KEPLER_FORMAL::SEC::SequentialEquivalenceStatus::Exported:
            if (runResult != nullptr) {
              runResult->status = KEPLER_FORMAL::RunStatus::Exported;
            }
            SPDLOG_INFO(
                "SEC BTOR2 exported to {}; proof not run. "
                "Export covers {}/{} observed outputs.",
                btor2ExportConfig.options().path,
                result.coveredOutputs,
                result.totalOutputs);
            return EXIT_SUCCESS;
          case KEPLER_FORMAL::SEC::SequentialEquivalenceStatus::Equivalent:
            if (runResult != nullptr) {
              runResult->status = KEPLER_FORMAL::RunStatus::Equivalent;
            }
            if (secEncoding ==
                KEPLER_FORMAL::SEC::SecEncoding::DualRailSteady) {
              SPDLOG_INFO(
                  "No binary-defined difference was found. SEC proved "
                  "equivalence under the dual-rail steady-state abstraction "
                  "at k = {}.",
                  result.bound);
            } else {
              SPDLOG_INFO(
                  "No difference was found. SEC proved equivalence at k = {}.",
                  result.bound);
            }
            return kSecProvedExitCode;
          case KEPLER_FORMAL::SEC::SequentialEquivalenceStatus::PartiallyProved: {
            if (runResult != nullptr) {
              runResult->status = KEPLER_FORMAL::RunStatus::PartiallyProved;
            }
            const size_t provedOutputs = result.proofProgress.has_value()
                                             ? result.proofProgress->provenOutputs
                                             : result.coveredOutputs;
            const size_t totalOutputs = result.totalOutputs;
            SPDLOG_INFO(
                "SEC partially proved equivalence at k = {}: {}/{} outputs "
                "proved; remaining outputs are inconclusive.",
                result.bound,
                provedOutputs,
                totalOutputs);
            SPDLOG_WARN(
                "SEC verification did not prove all observed outputs.");
            if (!result.reason.empty()) {
              SPDLOG_INFO("SEC partial-proof details: {}", result.reason);
            }
            return kSecPartiallyProvedExitCode;
          }
          case KEPLER_FORMAL::SEC::SequentialEquivalenceStatus::Different:
            if (runResult != nullptr) {
              runResult->status = KEPLER_FORMAL::RunStatus::Different;
            }
            // LCOV_EXCL_START
            SPDLOG_INFO(
            // LCOV_EXCL_STOP
                "Difference was found. SEC found a counterexample at k = {}.",
                result.bound);
            // LCOV_EXCL_START
            if (!result.reason.empty()) {
              SPDLOG_INFO("SEC counterexample details:\n{}", result.reason);
            }
            return kSecCounterexampleExitCode;
            // LCOV_EXCL_STOP
          case KEPLER_FORMAL::SEC::SequentialEquivalenceStatus::Inconclusive:
            if (runResult != nullptr) {
              runResult->status = KEPLER_FORMAL::RunStatus::Inconclusive;
            }
            // LCOV_EXCL_START
            if (secInconclusiveStoppedBeforeMaxK(result.reason)) {
              SPDLOG_INFO(
                  "SEC was inconclusive before completing max_k = {}: {}",
                  secMaxK,
                  result.reason);
            } else {
              SPDLOG_INFO(
                  "SEC was inconclusive up to max_k = {}: {}",
                  secMaxK,
                  result.reason);
            }
            SPDLOG_WARN(
                "SEC verification did not produce a proof or counterexample.");
            return kSecInconclusiveExitCode;
            // LCOV_EXCL_STOP
          case KEPLER_FORMAL::SEC::SequentialEquivalenceStatus::Unsupported:
            if (runResult != nullptr) {
              runResult->status = KEPLER_FORMAL::RunStatus::Unsupported;
            }
          // LCOV_DISABLED_STOP
          default:
            // LCOV_EXCL_START
            SPDLOG_CRITICAL(
            // LCOV_EXCL_STOP
                "SEC cannot run on this design pair: {}", result.reason);
            // LCOV_EXCL_START
            return kSecInconclusiveExitCode;
            // LCOV_EXCL_STOP
        }
      };

  // The files of a SEC run: the verdict in results.json and, for a
  // difference, the counterexample under cex/ as a waveform of the two
  // designs, with a testbench and a script that replay it on the sources.
  auto emitSecResult =
      [&](const KEPLER_FORMAL::SEC::SequentialEquivalenceResult& result) {
        using KEPLER_FORMAL::SEC::SequentialEquivalenceStatus;
        const int exitCode = reportSecResult(result);
        const std::filesystem::path folder = outputDirectory;
        const std::filesystem::path cex = folder / "cex";
        const bool different =
            result.status == SequentialEquivalenceStatus::Different;
        const bool proved =
            result.status == SequentialEquivalenceStatus::Equivalent ||
            result.status == SequentialEquivalenceStatus::PartiallyProved;
        const bool traced = different && !result.waveform.empty();
        std::vector<std::pair<std::filesystem::path, std::string>> files;
        if (traced) {
          // The testbench holds the two designs: it needs both as
          // SystemVerilog sources. Each design is compiled into a library of
          // its own, before the testbench that names the two libraries.
          const bool replayed =
              !result.testbench.empty() &&
              designFormat(0) == FormatType::SYSTEMVERILOG &&
              designFormat(1) == FormatType::SYSTEMVERILOG;
          std::string sources;
          for (int side = 0; replayed && side < 2; ++side) {
            const auto& options = side == 0 ? systemVerilogOptions.design0
                                            : systemVerilogOptions.design1;
            sources += side == 0 ? " -work design1" : " -work design2";
            if (options.flist) {
              sources += " -f " + shellQuoted(*options.flist);
            }
            for (const auto& file :
                 side == 0 ? designInputs.design0 : designInputs.design1) {
              sources += " " + shellQuoted(file);
            }
          }
          files.emplace_back(cex / "trace.vcd", result.waveform);
          if (replayed) {
            sources += " -work work \"$here/replay.sv\"";
            files.emplace_back(cex / "replay.sv", result.testbench);
          }
          files.emplace_back(cex / "debug.sh",
                             replayDebugScript(sources, true));
        }

        const auto number = [](size_t value) { return std::to_string(value); };
        const char* status =
            result.status == SequentialEquivalenceStatus::Equivalent
                ? "equivalent"
            : result.status == SequentialEquivalenceStatus::PartiallyProved
                ? "partially_proved"
            : different ? "different"
            : result.status == SequentialEquivalenceStatus::Inconclusive
                ? "inconclusive"
            : result.status == SequentialEquivalenceStatus::Exported
                ? "exported"
                : "unsupported";
        std::string report =
            "{\n  \"format\": \"kepler-formal-results\",\n  \"version\": 1,\n"
            "  \"tool\": {\"name\": \"kepler-formal\", \"version\": " +
            jsonString(std::string(KEPLER_FORMAL::KEPLER_VERSION)) +
            ", \"hash\": " +
            jsonString(std::string(KEPLER_FORMAL::KEPLER_GIT_HASH)) +
            "},\n  \"verification\": \"sec\",\n  \"engine\": " +
            jsonString(secEngineName(secEngine)) + ",\n  \"encoding\": " +
            jsonString(secEncodingName(secEncoding)) + ",\n  \"max_k\": " +
            number(secMaxK) + ",\n  \"exit_code\": " +
            number(static_cast<size_t>(exitCode)) + ",\n  \"status\": " +
            jsonString(status);
        if (different) {
          report += ",\n  \"cycle\": " + number(result.bound);
        } else if (proved) {
          report += ",\n  \"k\": " + number(result.bound);
        }
        if (!different && !result.reason.empty()) {
          report += ",\n  \"reason\": " + jsonString(result.reason);
        }
        report +=
            ",\n  \"outputs\": {\"total\": " + number(result.totalOutputs) +
            ", \"checked\": " + number(result.coveredOutputs) +
            ", \"proved\": " +
            number(result.proofProgress.has_value()
                       ? result.proofProgress->provenOutputs
                       : proved ? result.coveredOutputs : 0) +
            ", \"skipped\": " + number(result.skippedObservedOutputs.size()) +
            "}";
        if (different && result.witness.has_value()) {
          report += ",\n  \"mismatches\": [";
          for (const auto& mismatch : result.witness->outputMismatches) {
            report += std::string(report.back() == '[' ? "\n" : ",\n") +
                      "    {\"output\": " + jsonString(mismatch.signal) +
                      ", \"design1\": " + (mismatch.design0Value ? "1" : "0") +
                      ", \"design2\": " + (mismatch.design1Value ? "1" : "0") +
                      "}";
          }
          report += report.back() == '[' ? "]" : "\n  ]";
        }
        if (traced || (different && exportSchematicTrace)) {
          report += ",\n  \"directory\": \"cex\"";
        }
        files.emplace_back(folder / "results.json", report + "\n}\n");

        std::error_code ignored;
        std::filesystem::create_directories(traced ? cex : folder, ignored);
        for (const auto& [path, text] : files) {
          if (!writeFile(path, text)) {
            const std::string message =
                "Cannot write the file " + path.string();
            if (!outputDirectoryExplicit) {
              // Like the log, the folder nobody asked for is not worth the
              // verdict of the run.
              SPDLOG_WARN("{}", message);
              return exitCode;
            }
            SPDLOG_CRITICAL("{}", message);
            if (runResult != nullptr) {
              runResult->status = KEPLER_FORMAL::RunStatus::Error;
              runResult->reason = message;
            }
            return EXIT_FAILURE;
          }
        }
        if (traced) {
          std::filesystem::permissions(
              cex / "debug.sh",
              std::filesystem::perms::owner_exec |
                  std::filesystem::perms::group_exec |
                  std::filesystem::perms::others_exec,
              std::filesystem::perm_options::add, ignored);
          SPDLOG_INFO("Waveform: {}", (cex / "trace.vcd").string());
          SPDLOG_INFO("Debug: {}", (cex / "debug.sh").string());
        } else if (different) {
          // LCOV_EXCL_START
          SPDLOG_INFO(
              "No waveform: the counterexample could not be replayed on the "
              "two designs.");
          // LCOV_EXCL_STOP
        }
        return exitCode;
      };

  // --------------------------------------------------------------------------
  // 2. Load two netlists via Cap’n Proto (or via VRL constructor)
  // --------------------------------------------------------------------------
  naja::NL::SNLDesign* top0 = nullptr;
  naja::NL::SNLDesign* top1 = nullptr;
  try {
    NLUniverse::create();
    NLDB* db0 = nullptr;
    bool primitivesAreLoaded = false;

    auto loadLibraries = [&](NLDB* db,
                             std::vector<NLLibrary*>* primitiveLibraries = nullptr) -> bool {
      if (libertyFiles.empty() && pythonFiles.empty()) {
        // LCOV_EXCL_START
        // LCOV_DISABLED_START
        return false;
        // LCOV_DISABLED_STOP
        // LCOV_EXCL_STOP
      }
      auto primitivesLibrary =
          NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
      if (primitiveLibraries != nullptr) {
        primitiveLibraries->push_back(primitivesLibrary);
      }
      for (const auto& libraryFile : libertyFiles) {
        std::filesystem::path libraryPath(libraryFile);
        SPDLOG_INFO("Loading library file: {}", libraryFile);
        SNLLibertyConstructor constructor(primitivesLibrary);
        constructor.construct(libraryPath);
      }
      for (const auto& pythonFile : pythonFiles) {
        // LCOV_EXCL_START
        std::filesystem::path pythonPath(pythonFile);
        SPDLOG_INFO("Loading python primitive file: {}", pythonFile);
        primitiveLoader.load(primitivesLibrary, pythonPath);
      }
      // LCOV_EXCL_STOP
      return true;
    };

    const auto isHdlFormat = [&](int designIndex) {
      return designFormat(designIndex) != FormatType::NAJA_IF;
    };

    const auto designUsesVhdl = [&](int designIndex) {
      return designFormat(designIndex) == FormatType::VHDL;
    };
    const auto designUsesPython = [&](int designIndex) {
      return designFormat(designIndex) == FormatType::PYTHON;
    };

    const auto designUsesSystemVerilog = [&](int designIndex) {
      return designFormat(designIndex) == FormatType::SYSTEMVERILOG;
    };
    // A SystemVerilog design compared with a netlist may instantiate the
    // loaded primitives itself, so it is parsed with generated stubs for
    // them: design 1 of sv2v, and the SystemVerilog design of a pair with
    // different formats. With -sv both designs go through the SystemVerilog
    // frontend, and either may be a gate netlist of the loaded cells (RTL
    // against the netlist synthesized from it), so both get the stubs when
    // a library was given. Without one the parse is as it was.
    const auto designUsesPrimitiveStubs =
        [&](int designIndex,
            const std::vector<NLLibrary*>& primitiveLibraries) {
      if ((inputFormatType == FormatType::SV2V && designIndex == 0) ||
          (inputFormatType == FormatType::PER_DESIGN &&
           designUsesSystemVerilog(designIndex))) {
        return true;
      }
      return inputFormatType == FormatType::SYSTEMVERILOG &&
             !primitiveLibraries.empty();
    };

    auto loadOneDesign = [&](const std::vector<std::string>& designPaths,
                             const SystemVerilogDesignOptions& designOptions,
                             int designIndex,
                             int dbID) -> NLDB* {
      NLDB* db = nullptr;
      bool primitivesLoadedForDesign = false;
      std::vector<NLLibrary*> primitiveLibraries;

      if (!libertyFiles.empty() || !pythonFiles.empty()) {
        db = NLDB::create(NLUniverse::get());
        primitivesLoadedForDesign = loadLibraries(db, &primitiveLibraries);
        if (!primitivesLoadedForDesign) {
          // LCOV_EXCL_START
          throw std::runtime_error("Failed to load library files");
          // LCOV_EXCL_STOP
        }
      }

      if (isHdlFormat(designIndex)) {
        if (!db) {
          // LCOV_EXCL_START
          db = NLDB::create(NLUniverse::get());
        }
        // LCOV_EXCL_STOP
        db->setID(dbID);
        const bool useVhdl = designUsesVhdl(designIndex);
        const bool usePython = designUsesPython(designIndex);
        const bool useSystemVerilog = designUsesSystemVerilog(designIndex);
        SPDLOG_INFO("Parsing {} file(s) for design {}",
                    usePython ? "python"
                              : useVhdl ? "vhdl"
                                        : useSystemVerilog ? "systemverilog"
                                                           : "verilog",
                    designIndex + 1);
        auto designLibrary = NLLibrary::create(db, NLName("DESIGN"));
        naja::NL::SNLDesign* vhdlTop = nullptr;
        if (usePython) {
          vhdlTop = constructPythonDesign(
              primitiveLoader,
              designLibrary,
              designPaths,
              designIndex == 0 ? pythonTopOptions.design0
                               : pythonTopOptions.design1,
              designIndex);
        } else if (useVhdl) {
          vhdlTop = constructVhdlDesign(
              designLibrary,
              designPaths,
              designIndex == 0 ? vhdlTopOptions.design0
                               : vhdlTopOptions.design1);
        } else if (useSystemVerilog) {
          // LCOV_EXCL_START
          SNLSVConstructor constructor(designLibrary);
          std::vector<std::filesystem::path> temporaryFiles;
          // LCOV_EXCL_STOP
          const auto* sv2vPrimitiveLibraries =
              designUsesPrimitiveStubs(designIndex, primitiveLibraries)
                  ? &primitiveLibraries
                                                    : nullptr;
          std::filesystem::path generatedStubPath;
          const auto svInputPaths =
              // LCOV_EXCL_START
              buildSystemVerilogInputPaths(
                  designPaths,
                  designOptions,
                  temporaryFiles,
                  sv2vPrimitiveLibraries,
                  &generatedStubPath);
              // LCOV_EXCL_STOP
          try {
            // LCOV_EXCL_START
            SNLSVConstructor::ConstructOptions constructOptions;
            constructOptions.keepASTLink = counterexampleFiles;
            constructor.construct(svInputPaths, constructOptions);
            if (counterexampleFiles) {
              KEPLER_FORMAL::captureCExSystemVerilogInputs(
                  cexElaboration[designIndex], designLibrary, temporaryFiles);
            }
            if (sv2vPrimitiveLibraries != nullptr) {
              reconnectGeneratedPrimitiveStubs(
                  designLibrary, *sv2vPrimitiveLibraries, generatedStubPath);
            }
            // LCOV_EXCL_STOP
            // LCOV_EXCL_START
            // LCOV_DISABLED_START
          } catch (...) {
            for (const auto& temporaryFile : temporaryFiles) {
              std::error_code ec;
              std::filesystem::remove(temporaryFile, ec);
              // LCOV_DISABLED_STOP
            }
            // LCOV_DISABLED_START
            throw;
          }
          // LCOV_DISABLED_STOP
          // LCOV_EXCL_STOP
          // LCOV_EXCL_START
          for (const auto& temporaryFile : temporaryFiles) {
            std::error_code ec;
            std::filesystem::remove(temporaryFile, ec);
            // LCOV_EXCL_STOP
          }
        // LCOV_EXCL_START
        } else {
        // LCOV_EXCL_STOP
          SNLVRLConstructor constructor(designLibrary);
          constructor.config_.preprocessEnabled_ = verilogPreprocessing;
          constructor.construct(toPathVector(designPaths));
        }
        auto top = useVhdl || usePython
                       ? vhdlTop
                       : useSystemVerilog
                             ? SNLUtils::findTop(designLibrary)
                             : selectTopDesign(
                                   designLibrary,
                                   designIndex == 0
                                       ? verilogTopOptions.design0
                                       : verilogTopOptions.design1,
                                   designIndex);
        if (!top) {
            // LCOV_EXCL_START
          // LCOV_DISABLED_START
          throw std::runtime_error("No top design was found after parsing input");
          // LCOV_DISABLED_STOP
            // LCOV_EXCL_STOP
        }
        db->setTopDesign(top);
        SPDLOG_INFO("Found top design: {}", top->getString());
      } else {
        // LCOV_EXCL_START
        SPDLOG_INFO("Loading Naja IF: {}", designPaths[0]);
        naja::NL::SNLCapnP::LoadingConfiguration config;
        config.primitiveConflictPolicy_ =
            primitivesLoadedForDesign
            // LCOV_EXCL_STOP
                ? naja::NL::SNLCapnP::LoadingConfiguration::PrimitiveConflictPolicy::PreferExisting
                : naja::NL::SNLCapnP::LoadingConfiguration::PrimitiveConflictPolicy::ForbidConflicts;
	        // LCOV_EXCL_START
	        db = SNLCapnP::load(designPaths[0].c_str(), config);
	        if (!db) {
	        // LCOV_EXCL_STOP
            // LCOV_EXCL_START
	          // LCOV_DISABLED_START
	          throw std::runtime_error("Failed to load Naja IF: " + designPaths[0]);
	          // LCOV_DISABLED_STOP
            // LCOV_EXCL_STOP
	        }
        // LCOV_EXCL_START
        db->setID(dbID);
        // LCOV_EXCL_STOP
      }

	      if (!db->getTopDesign()) {
          // LCOV_EXCL_START
	        // LCOV_DISABLED_START
	        throw std::runtime_error("Top design not set for loaded netlist");
	        // LCOV_DISABLED_STOP
          // LCOV_EXCL_STOP
	      }
      return db;
    // LCOV_EXCL_START
    };
    // LCOV_EXCL_STOP

    auto buildCompactSnapshotForTop =
        // LCOV_EXCL_START
        [&](naja::NL::SNLDesign* top,
        // LCOV_EXCL_STOP
            const char* designLabel, size_t side,
            std::vector<KEPLER_FORMAL::BoundaryPort>& boundaryPorts) {
          // LCOV_EXCL_START
          KEPLER_FORMAL::BuildPrimaryOutputClauses builder;
          builder.setBoundaryPairs(boundaryPairs, side);
          NLUniverse::get()->setTopDesign(top);
          KEPLER_FORMAL::destroyDnl();
          builder.collect();
          if (const auto* boundary = builder.getLeafBoundary()) {
            boundaryPorts = boundary->getPorts();
          }
          SPDLOG_INFO("Collected {} PIs for {}", builder.getInputs().size(), designLabel);
          SPDLOG_INFO("Collected {} POs for {}", builder.getOutputs().size(), designLabel);
          std::vector<KEPLER_FORMAL::BuildPrimaryOutputClauses::PathKey>
              boundaryInputs;
          if (!allowBoundaryMismatch) {
            boundaryInputs = builder.getLecBoundaryInputs();
          }
          auto inputs = builder.getInputs();
          auto outputs = builder.getOutputs();
          builder.setInputs(inputs);
          builder.setOutputs(outputs);
          builder.build();
          return captureCompactSnapshot(builder, std::move(boundaryInputs));
        };
        // LCOV_EXCL_STOP

    if (compactMode && verificationMode == VerificationMode::LEC && !useScopes) {
      // LCOV_EXCL_START
      std::vector<KEPLER_FORMAL::BoundaryPort> boundaryPorts0, boundaryPorts1;
      NLDB* compactDb0 =
          loadOneDesign(designInputs.design0, systemVerilogOptions.design0, 0, 2);
      top0 = compactDb0->getTopDesign();
      auto snapshot0 = buildCompactSnapshotForTop(top0, "design 0", 0, boundaryPorts0);
      KEPLER_FORMAL::destroyDnl();
      compactDb0->destroy();
      top0 = nullptr;
      // LCOV_EXCL_STOP

      // LCOV_EXCL_START
      NLDB* compactDb1 =
          loadOneDesign(designInputs.design1, systemVerilogOptions.design1, 1, 1);
      top1 = compactDb1->getTopDesign();
      auto snapshot1 = buildCompactSnapshotForTop(top1, "design 1", 1, boundaryPorts1);
      KEPLER_FORMAL::destroyDnl();
      compactDb1->destroy();
      top1 = nullptr;
      if (!boundaryPairs.empty()) {
        KEPLER_FORMAL::validateBoundaryInterfaces(
            boundaryPorts0, boundaryPorts1);
      }
      // LCOV_EXCL_STOP

      try {
        // LCOV_EXCL_START
        KEPLER_FORMAL::MiterStrategy MiterS(nullptr, nullptr, logFileName);
        MiterS.setAllowBoundaryMismatch(allowBoundaryMismatch);
        if (dumpCnf) {
          const std::string outPath = dumpCnfPath.empty() ? "miter.cnf" : dumpCnfPath;
          MiterS.setCnfDump(true, outPath);
        }
        if (dumpPoCnf) {
          const std::string outPath = dumpPoCnfPath.empty() ? "po_cnfs" : dumpPoCnfPath;
          MiterS.setPoCnfDump(true, outPath);
        }
        const bool equivalent = MiterS.runCompactSnapshots(snapshot0, snapshot1);
        if (runResult != nullptr) {
          runResult->logFile =
              KEPLER_FORMAL::MiterStrategy::getActualLogFileName();
          runResult->status = equivalent ? KEPLER_FORMAL::RunStatus::Equivalent
                                         : KEPLER_FORMAL::RunStatus::Different;
        }
        if (equivalent) {
          SPDLOG_INFO("No difference was found.");
        } else {
          SPDLOG_INFO("Difference was found. Please refer to the log({}) for details.",
                      KEPLER_FORMAL::MiterStrategy::getActualLogFileName());
          // LCOV_EXCL_STOP
        }
	      // LCOV_EXCL_START
	      // LCOV_DISABLED_START
	      } catch (const std::exception& e) {
	        SPDLOG_ERROR("Workflow failed: {}", e.what());
	        return EXIT_FAILURE;
      }
      // LCOV_DISABLED_STOP
      // LCOV_EXCL_STOP
      // LCOV_EXCL_START
      return EXIT_SUCCESS;
    }
    // LCOV_EXCL_STOP

    if (compactMode && verificationMode == VerificationMode::SEC) {
      auto releaseCompactDb = [](NLDB* db) {
        KEPLER_FORMAL::destroyDnl();
        if (auto* universe = NLUniverse::get()) {
          // Sequential extraction restores the current top when possible. In
          // compact mode we deliberately drop that elaborated DB before loading
          // the next design, so clear the universe top DB first to avoid a
          // dangling top pointer.
          universe->setTopDB(nullptr);
        }
        if (db != nullptr) {
          db->destroy();
        }
      };

      auto extractCompactSecModel =
          [&](const std::vector<std::string>& designPaths,
              const SystemVerilogDesignOptions& designOptions,
              int designIndex,
              int dbID,
              const char* designLabel,
              std::vector<KEPLER_FORMAL::BoundaryPort>& boundaryPorts) {
            NLDB* db =
                loadOneDesign(designPaths, designOptions, designIndex, dbID);
            try {
              auto* top = db->getTopDesign();
              if (top == nullptr) {
                // LCOV_EXCL_START
                // LCOV_DISABLED_START
                throw std::runtime_error(
                    std::string("Top design not set for ") + designLabel);
                    // LCOV_DISABLED_STOP
                // LCOV_EXCL_STOP
              }
              if (!boundaryPairs.empty()) {
                boundaryPorts = KEPLER_FORMAL::BoundarySelection(
                    top, boundaryPairs, static_cast<size_t>(designIndex)).getPorts();
              }
              auto model = KEPLER_FORMAL::SEC::SequentialDesignModel::extract(
                  top, boundaryPairs, static_cast<size_t>(designIndex));
              releaseCompactDb(db);
              return model;
            } catch (...) {
              // LCOV_EXCL_START
              // LCOV_DISABLED_START
              releaseCompactDb(db);
              throw;
              // LCOV_DISABLED_STOP
              // LCOV_EXCL_STOP
            // LCOV_EXCL_START
            }  // LCOV_EXCL_LINE
            // LCOV_EXCL_STOP
          };

      try {
        SPDLOG_INFO(
            "SEC compact mode: extracting and releasing design 1 before "
            "loading design 2");
        std::vector<KEPLER_FORMAL::BoundaryPort> boundaryPorts0;
        const auto model0 = extractCompactSecModel(
            designInputs.design0,
            systemVerilogOptions.design0,
            0,
            2,
            "design 1",
            boundaryPorts0);
        if (designFormat(0) == designFormat(1) &&
            sameCompactSecDesignSpec(
                designUsesSystemVerilog(0),
                designInputs,
                systemVerilogOptions,
                designUsesPython(0)
                    ? pythonTopOptions
                    : designUsesVhdl(0) ? vhdlTopOptions : verilogTopOptions,
                boundaryPairs)) {
          // CVA6-style smoke runs often compare a design against itself. In
          // compact SEC, extracting that identical second side would require
          // holding the already extracted value model while elaborating the
          // same large SystemVerilog design again. Reusing the immutable model
          // keeps the formal problem identical and removes that avoidable peak.
          // LCOV_EXCL_START
          SPDLOG_INFO(
          // LCOV_EXCL_STOP
              "SEC compact mode: reusing extracted design 1 model for "
              "identical design 2 input");
          // LCOV_EXCL_START
          KEPLER_FORMAL::SEC::SequentialEquivalenceStrategy strategy(
              nullptr,
              nullptr,
              solverType,
              secEngine,
              secEncoding,
              secResetSpec,
              btor2ExportConfig.options());
          strategy.setInternalRelationOptions(internalRelationOptions);
          strategy.setWaveform(true);
          return emitSecResult(
              strategy.runExtractedModels(model0, model0, secMaxK));
              // LCOV_EXCL_STOP
        }
        SPDLOG_INFO(
            "SEC compact mode: extracting and releasing design 2 before "
            "starting proof");
        std::vector<KEPLER_FORMAL::BoundaryPort> boundaryPorts1;
        const auto model1 = extractCompactSecModel(
            designInputs.design1,
            systemVerilogOptions.design1,
            1,
            1,
            "design 2",
            boundaryPorts1);
        if (!boundaryPairs.empty()) {
          KEPLER_FORMAL::validateBoundaryInterfaces(
              boundaryPorts0, boundaryPorts1);
        }

        KEPLER_FORMAL::SEC::SequentialEquivalenceStrategy strategy(
            nullptr,
            nullptr,
            solverType,
            secEngine,
            secEncoding,
            secResetSpec,
            btor2ExportConfig.options());
        strategy.setInternalRelationOptions(internalRelationOptions);
        strategy.setWaveform(true);
        return emitSecResult(
            strategy.runExtractedModels(model0, model1, secMaxK));
      // LCOV_EXCL_START
      } catch (const std::exception& e) {
        // LCOV_DISABLED_START
        SPDLOG_ERROR("SEC compact workflow failed: {}", e.what());
        return EXIT_FAILURE;
      }
      // LCOV_DISABLED_STOP
      // LCOV_EXCL_STOP
    // LCOV_EXCL_START
    }  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP

    // LCOV_EXCL_START
    std::vector<NLLibrary*> db0PrimitiveLibraries;
    if (!libertyFiles.empty() || !pythonFiles.empty()) {
      db0 = NLDB::create(NLUniverse::get());
      primitivesAreLoaded = loadLibraries(db0, &db0PrimitiveLibraries);
      if (!primitivesAreLoaded) {
        return EXIT_FAILURE;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      }
    // LCOV_EXCL_START
    }
    // LCOV_EXCL_STOP

    // LCOV_EXCL_START
    if (isHdlFormat(0)) {
      if (!db0) {
        db0 = NLDB::create(NLUniverse::get());
      }
      const auto design0Paths = toPathVector(designInputs.design0);
      const bool useVhdl = designUsesVhdl(0);
      const bool usePython = designUsesPython(0);
      const bool design0UsesSystemVerilog = designUsesSystemVerilog(0);
      SPDLOG_INFO("Parsing {} file(s) for design 1",
      // LCOV_EXCL_STOP
                  usePython ? "python"
                            : useVhdl ? "vhdl"
                                      : design0UsesSystemVerilog
                                            ? "systemverilog"
                                            : "verilog");
      // LCOV_EXCL_START
      auto designLibrary = NLLibrary::create(db0, NLName("DESIGN"));
      naja::NL::SNLDesign* vhdlTop = nullptr;
      // LCOV_EXCL_STOP
      if (usePython) {
        vhdlTop = constructPythonDesign(
            primitiveLoader, designLibrary, designInputs.design0,
            pythonTopOptions.design0, 0);
      } else if (useVhdl) {
        vhdlTop = constructVhdlDesign(
            designLibrary, designInputs.design0, vhdlTopOptions.design0);
      // LCOV_EXCL_START
      } else if (design0UsesSystemVerilog) {
        SNLSVConstructor constructor(designLibrary);
        std::vector<std::filesystem::path> temporaryFiles;
        const auto* sv2vPrimitiveLibraries =
            designUsesPrimitiveStubs(0, db0PrimitiveLibraries)
                ? &db0PrimitiveLibraries
                : nullptr;
        std::filesystem::path generatedStubPath;
        const auto svInputPaths = buildSystemVerilogInputPaths(
            designInputs.design0,
            systemVerilogOptions.design0,
            temporaryFiles,
            sv2vPrimitiveLibraries,
            &generatedStubPath);
            // LCOV_EXCL_STOP
        try {
          // LCOV_EXCL_START
          SNLSVConstructor::ConstructOptions constructOptions;
          constructOptions.keepASTLink = counterexampleFiles;
          constructor.construct(svInputPaths, constructOptions);
          if (counterexampleFiles) {
            KEPLER_FORMAL::captureCExSystemVerilogInputs(
                cexElaboration[0], designLibrary, temporaryFiles);
          }
          if (sv2vPrimitiveLibraries != nullptr) {
            reconnectGeneratedPrimitiveStubs(
                designLibrary, *sv2vPrimitiveLibraries, generatedStubPath);
          }
        } catch (...) {
          for (const auto& temporaryFile : temporaryFiles) {
            std::error_code ec;
            std::filesystem::remove(temporaryFile, ec);
            // LCOV_EXCL_STOP
          }
          // LCOV_EXCL_START
          throw;
        }
        for (const auto& temporaryFile : temporaryFiles) {
          std::error_code ec;
          std::filesystem::remove(temporaryFile, ec);
          // LCOV_EXCL_STOP
        }
      // LCOV_EXCL_START
      } else {
        SNLVRLConstructor constructor(designLibrary);
        constructor.config_.preprocessEnabled_ = verilogPreprocessing;
        constructor.construct(design0Paths);
      }
      auto top = useVhdl || usePython
                     ? vhdlTop
                     : design0UsesSystemVerilog
                           ? SNLUtils::findTop(designLibrary)
                           : selectTopDesign(
                                 designLibrary, verilogTopOptions.design0, 0);
      if (top) {
        db0->setTopDesign(top);
        SPDLOG_INFO("Found top design: {}", top->getString());
      } else {
        SPDLOG_CRITICAL("No top design was found after parsing input");
        return EXIT_FAILURE;
        // LCOV_EXCL_STOP
      }
    // LCOV_EXCL_START
    } else {
      SPDLOG_INFO("Loading Naja IF: {}", designInputs.design0[0]);
      naja::NL::SNLCapnP::LoadingConfiguration config;
      config.primitiveConflictPolicy_ =
          primitivesAreLoaded
          // LCOV_EXCL_STOP
              ? naja::NL::SNLCapnP::LoadingConfiguration::PrimitiveConflictPolicy::PreferExisting
              : naja::NL::SNLCapnP::LoadingConfiguration::PrimitiveConflictPolicy::ForbidConflicts;
      // LCOV_EXCL_START
      db0 = SNLCapnP::load(designInputs.design0[0].c_str(), config);
      if (!db0) {
      // LCOV_EXCL_STOP
        // LCOV_EXCL_START
        // LCOV_DISABLED_START
        SPDLOG_CRITICAL("Failed to load Naja IF: {}", designInputs.design0[0]);
        return EXIT_FAILURE;
        // LCOV_DISABLED_STOP
        // LCOV_EXCL_STOP
      }
    }

    // get db0 top
    // LCOV_EXCL_START
    top0 = db0->getTopDesign();
    if (!top0) {
    // LCOV_EXCL_STOP
      // LCOV_EXCL_START
      // LCOV_DISABLED_START
      SPDLOG_CRITICAL("Top design not set for first netlist");
      return EXIT_FAILURE;
      // LCOV_DISABLED_STOP
      // LCOV_EXCL_STOP
    }
    // LCOV_EXCL_START
    db0->setID(2);  // Increment ID to avoid conflicts
    // LCOV_EXCL_STOP

    // LCOV_EXCL_START
    NLDB* db1 = nullptr;
    // LCOV_EXCL_STOP

    std::vector<NLLibrary*> db1PrimitiveLibraries;
    // Prepare second DB and primitives if needed
    // LCOV_EXCL_START
    if (!libertyFiles.empty() || !pythonFiles.empty()) {
      db1 = NLDB::create(NLUniverse::get());
      db1->setID(1);
      if (!loadLibraries(db1, &db1PrimitiveLibraries)) {
      // LCOV_EXCL_STOP
        // LCOV_EXCL_START
        // LCOV_DISABLED_START
        return EXIT_FAILURE;
        // LCOV_DISABLED_STOP
        // LCOV_EXCL_STOP
      }
    // LCOV_EXCL_START
    }
    // LCOV_EXCL_STOP

    // LCOV_EXCL_START
    if (isHdlFormat(1)) {
      if (!db1) {
        db1 = NLDB::create(NLUniverse::get());
      }
      const auto design1Paths = toPathVector(designInputs.design1);
      const bool useVhdl = designUsesVhdl(1);
      const bool usePython = designUsesPython(1);
      const bool design1UsesSystemVerilog = designUsesSystemVerilog(1);
      SPDLOG_INFO("Parsing {} file(s) for design 2",
      // LCOV_EXCL_STOP
                  usePython ? "python"
                            : useVhdl ? "vhdl"
                                      : design1UsesSystemVerilog
                                            ? "systemverilog"
                                            : "verilog");
      // LCOV_EXCL_START
      auto designLibrary = NLLibrary::create(db1, NLName("DESIGN"));
      naja::NL::SNLDesign* vhdlTop = nullptr;
      // LCOV_EXCL_STOP
      if (usePython) {
        vhdlTop = constructPythonDesign(
            primitiveLoader, designLibrary, designInputs.design1,
            pythonTopOptions.design1, 1);
      } else if (useVhdl) {
        vhdlTop = constructVhdlDesign(
            designLibrary, designInputs.design1, vhdlTopOptions.design1);
      // LCOV_EXCL_START
      } else if (design1UsesSystemVerilog) {
        SNLSVConstructor constructor(designLibrary);
        std::vector<std::filesystem::path> temporaryFiles;
        const auto* sv2vPrimitiveLibraries =
            designUsesPrimitiveStubs(1, db1PrimitiveLibraries)
                ? &db1PrimitiveLibraries
                : nullptr;
        std::filesystem::path generatedStubPath;
        const auto svInputPaths = buildSystemVerilogInputPaths(
            designInputs.design1,
            systemVerilogOptions.design1,
            temporaryFiles,
            sv2vPrimitiveLibraries,
            &generatedStubPath);
            // LCOV_EXCL_STOP
        try {
          // LCOV_EXCL_START
          SNLSVConstructor::ConstructOptions constructOptions;
          constructOptions.keepASTLink = counterexampleFiles;
          constructor.construct(svInputPaths, constructOptions);
          if (counterexampleFiles) {
            KEPLER_FORMAL::captureCExSystemVerilogInputs(
                cexElaboration[1], designLibrary, temporaryFiles);
          }
          if (sv2vPrimitiveLibraries != nullptr) {
            reconnectGeneratedPrimitiveStubs(
                designLibrary, *sv2vPrimitiveLibraries, generatedStubPath);
          }
        } catch (...) {
          for (const auto& temporaryFile : temporaryFiles) {
            std::error_code ec;
            std::filesystem::remove(temporaryFile, ec);
            // LCOV_EXCL_STOP
          }
          // LCOV_EXCL_START
          throw;
        }
        for (const auto& temporaryFile : temporaryFiles) {
          std::error_code ec;
          std::filesystem::remove(temporaryFile, ec);
          // LCOV_EXCL_STOP
        }
      // LCOV_EXCL_START
      } else {
        SNLVRLConstructor constructor(designLibrary);
        constructor.config_.preprocessEnabled_ = verilogPreprocessing;
        constructor.construct(design1Paths);
      }
      auto top = useVhdl || usePython
                     ? vhdlTop
                     : design1UsesSystemVerilog
                           ? SNLUtils::findTop(designLibrary)
                           : selectTopDesign(
                                 designLibrary, verilogTopOptions.design1, 1);
      if (top) {
        db1->setTopDesign(top);
        SPDLOG_INFO("Found top design: {}", top->getString());
      } else {
        SPDLOG_CRITICAL("No top design was found after parsing input");
        return EXIT_FAILURE;
        // LCOV_EXCL_STOP
      }
    // LCOV_EXCL_START
    } else {
      SPDLOG_INFO("Loading Naja IF: {}", designInputs.design1[0]);
      naja::NL::SNLCapnP::LoadingConfiguration config;
      config.primitiveConflictPolicy_ =
          primitivesAreLoaded
          // LCOV_EXCL_STOP
              ? naja::NL::SNLCapnP::LoadingConfiguration::PrimitiveConflictPolicy::PreferExisting
              : naja::NL::SNLCapnP::LoadingConfiguration::PrimitiveConflictPolicy::ForbidConflicts;
      // LCOV_EXCL_START
      db1 = SNLCapnP::load(designInputs.design1[0].c_str(), config);
      if (!db1) {
      // LCOV_EXCL_STOP
        // LCOV_EXCL_START
        // LCOV_DISABLED_START
        SPDLOG_CRITICAL("Failed to load Naja IF: {}", designInputs.design1[0]);
        return EXIT_FAILURE;
        // LCOV_DISABLED_STOP
        // LCOV_EXCL_STOP
      }
    }

    // get db1 top
    // LCOV_EXCL_START
    top1 = db1->getTopDesign();
    if (!top1) {
    // LCOV_EXCL_STOP
      // LCOV_EXCL_START
      // LCOV_DISABLED_START
      SPDLOG_CRITICAL("Top design not set for second netlist");
      return EXIT_FAILURE;
      // LCOV_DISABLED_STOP
      // LCOV_EXCL_STOP
    }
  // LCOV_EXCL_START
  } catch (const std::exception& e) {
    SPDLOG_CRITICAL("Netlist loading failed: {}", e.what());
    return EXIT_FAILURE;
  }
  // LCOV_EXCL_STOP

  // --------------------------------------------------------------------------
  // 4. Hand off to the rest of the editing/analysis workflow
  // --------------------------------------------------------------------------
  // LCOV_EXCL_START
  if (verificationMode == VerificationMode::SEC) {
  // LCOV_EXCL_STOP
    try {
      // LCOV_EXCL_START
      KEPLER_FORMAL::SEC::SequentialEquivalenceStrategy strategy(
          top0,
          top1,
          solverType,
          secEngine,
          secEncoding,
          secResetSpec,
          btor2ExportConfig.options());
      strategy.setInternalRelationOptions(internalRelationOptions);
      strategy.setWaveform(true);
      strategy.setBoundaryPairs(boundaryPairs);
      strategy.setCompleteCounterexample(counterexampleFiles);
      const auto result = strategy.run(secMaxK);
      if (counterexampleFiles &&
          result.status ==
              KEPLER_FORMAL::SEC::SequentialEquivalenceStatus::Different) {
        if (!result.witness)
          throw std::runtime_error(
              "SEC found a difference without a concrete report witness");
        writeCounterexampleFiles(*result.witness, top0, top1,
                                 std::filesystem::path(outputDirectory) /
                                     "cex");
      }
      return emitSecResult(result);
      // LCOV_EXCL_STOP
    // LCOV_EXCL_START
    // LCOV_DISABLED_START
    } catch (const std::exception& e) {
      SPDLOG_ERROR("SEC workflow failed: {}", e.what());
      return EXIT_FAILURE;
    }
    // LCOV_DISABLED_STOP
    // LCOV_EXCL_STOP
  // LCOV_EXCL_START
  } else if (inputFormatType == FormatType::NAJA_IF && useScopes) {
    KEPLER_FORMAL::MiterStrategy MiterS(top0, top1);
    MiterS.setAllowBoundaryMismatch(true);
    MiterS.init(false);
    ScopeExtraction extractor(top0, top1);
    extractor.collectVerificationScopes();
    if (cleanScopes) {
      extractor.cleanVerificationScopes(MiterS.getPIs0(), MiterS.getPIs1());
    }
    bool allScopesEquivalent = true;
    for (auto scopes : extractor.getScopesToVerify()) {
      SPDLOG_INFO("Looking at scope: {} ",
      // LCOV_EXCL_STOP
                  scopes.first->getName().getString());
      // std::string scopeLogFile = (logFileName.empty() ? "kf_" : logFileName) + "_" +
      //                           scopes.first->getName().getString() + ".txt";
      try {
        // LCOV_EXCL_START
        KEPLER_FORMAL::MiterStrategy MiterScope(scopes.first, scopes.second, logFileName);
        MiterScope.setAllowBoundaryMismatch(allowBoundaryMismatch);
        if (dumpCnf) {
          std::string scopeName = sanitizeFileToken(scopes.first->getName().getString());
          std::string outPath = dumpCnfPath.empty()
                                    ? ("miter_" + scopeName + ".cnf")
                                    : dumpCnfPath;
          MiterScope.setCnfDump(true, outPath);
        }
        if (dumpPoCnf) {
          std::string scopeName = sanitizeFileToken(scopes.first->getName().getString());
          std::string outPath = dumpPoCnfPath.empty()
                                    ? ("po_cnfs_" + scopeName)
                                    : dumpPoCnfPath;
          MiterScope.setPoCnfDump(true, outPath);
        }
        MiterScope.init();
        if (MiterScope.run(compactMode)) {
          SPDLOG_INFO("No difference was found for scope: {} , {}",
          // LCOV_EXCL_STOP
                      scopes.first->getName().getString(),
                      scopes.second->getName().getString());
        // LCOV_EXCL_START
        } else {
          allScopesEquivalent = false;
          SPDLOG_INFO("Difference was found for scope: {} , {}. Please refer to the log({}) for details.",  // LCOV_EXCL_LINE
          // LCOV_EXCL_STOP
                      scopes.first->getName().getString(),
                      scopes.second->getName().getString(),
                      KEPLER_FORMAL::MiterStrategy::getActualLogFileName());
        }
      // LCOV_EXCL_START
      } catch (const std::exception& e) {
      // LCOV_EXCL_STOP
        // LCOV_EXCL_START
        // LCOV_DISABLED_START
        SPDLOG_ERROR("Workflow failed for scope: {} , {}: {}", 
        // LCOV_DISABLED_STOP
                      scopes.first->getName().getString(),
                      scopes.second->getName().getString(),
                      e.what());
        // LCOV_DISABLED_START
        return EXIT_FAILURE;
      }
      // LCOV_DISABLED_STOP
        // LCOV_EXCL_STOP
    }
    if (runResult != nullptr) {
      runResult->logFile =
          KEPLER_FORMAL::MiterStrategy::getActualLogFileName();
      runResult->status = allScopesEquivalent
                              ? KEPLER_FORMAL::RunStatus::Equivalent
                              : KEPLER_FORMAL::RunStatus::Different;
    }
  // LCOV_EXCL_START
  } else {
  // LCOV_EXCL_STOP
    try {
      // LCOV_EXCL_START
      KEPLER_FORMAL::MiterStrategy MiterS(top0, top1, logFileName);
      MiterS.setAllowBoundaryMismatch(allowBoundaryMismatch);
      MiterS.setBoundaryPairs(boundaryPairs);
      if (dumpCnf) {
        const std::string outPath = dumpCnfPath.empty() ? "miter.cnf" : dumpCnfPath;
        MiterS.setCnfDump(true, outPath);
      }
      if (dumpPoCnf) {
        const std::string outPath = dumpPoCnfPath.empty() ? "po_cnfs" : dumpPoCnfPath;
        MiterS.setPoCnfDump(true, outPath);
      }
      MiterS.setCollectCounterexample(counterexampleFiles);
      MiterS.init();
      const bool equivalent = MiterS.run(compactMode);
      if (!equivalent && counterexampleFiles) {
        const auto& found = MiterS.getCounterexample();
        if (!found)
          throw std::runtime_error(
              "LEC found a difference without a concrete report witness");
        KEPLER_FORMAL::SEC::KInductionResult::CounterexampleWitness witness;
        witness.inputTrace.push_back({0, {}});
        for (const auto& [signal, value] : found->inputs)
          witness.inputTrace[0].assignments.push_back({signal, value});
        for (const auto& mismatch : found->mismatches)
          witness.outputMismatches.push_back(
              {mismatch.signal, mismatch.reference, mismatch.candidate});
        // LEC has no run folder: its schematic trace goes to the current
        // folder, like its log.
        writeCounterexampleFiles(witness, top0, top1, {});
      }

      if (runResult != nullptr) {
        runResult->logFile =
            KEPLER_FORMAL::MiterStrategy::getActualLogFileName();
        runResult->status = equivalent ? KEPLER_FORMAL::RunStatus::Equivalent
                                       : KEPLER_FORMAL::RunStatus::Different;
      }
      if (equivalent) {
        SPDLOG_INFO("No difference was found.");
      } else {
        SPDLOG_INFO("Difference was found. Please refer to the log({}) for details.",
                    KEPLER_FORMAL::MiterStrategy::getActualLogFileName());
        // LCOV_EXCL_STOP
      }
    // LCOV_EXCL_START
    } catch (const std::exception& e) {
    // LCOV_EXCL_STOP
      // LCOV_EXCL_START
      // LCOV_DISABLED_START
      SPDLOG_ERROR("Workflow failed: {}", e.what());
      return EXIT_FAILURE;
      // LCOV_DISABLED_STOP
      // LCOV_EXCL_STOP
    // LCOV_EXCL_START
    }  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }

  // LCOV_EXCL_START
  return EXIT_SUCCESS;
  // LCOV_EXCL_STOP
}

// ----------------------------------------------------------------------------
// Property verification (`-v fpv`): one SystemVerilog design whose assert,
// assume and cover statements are proved with the sequential engines.
// ----------------------------------------------------------------------------
static bool isPropertyVerificationRequest(int argc, char** argv) {
  for (int i = 1; i + 1 < argc; ++i) {
    const std::string_view arg(argv[i]);
    if ((arg == "-v" || arg == "--verification") &&
        std::string_view(argv[i + 1]) == "fpv") {
      return true;
    }
  }
  return false;
}

// The script written next to a trace: it replays the trace on the sources
// with a simulator and opens a waveform viewer. The two are separate
// programs, started only when the user runs the script. `files` are the
// arguments that name the testbench and the sources to the simulator. The
// two designs of a comparison are replayed together.
static std::string replayDebugScript(const std::string& files, bool pair) {
  const std::string top =
      pair ? "kepler_formal_replay_pair" : "kepler_formal_replay";
  return std::string("#!/bin/sh\n# Written by kepler-formal next to ") +
         (pair ? "the counterexample of a comparison.\n"
               : "the trace of a failed property.\n") +
         "#\n"
         "# Replays the trace on " +
         (pair ? "the two designs" : "the design") +
         " with Verilator (replay.sv) and "
         "opens the\n"
         "# waveform of " +
         (pair ? "both designs" : "the whole design") +
         ", replay.vcd. Without Verilator, or "
         "when the\n"
         "# simulation does not follow the trace, it opens trace.vcd, the "
         "waveform\n"
         "# kepler-formal wrote itself.\n"
         "#\n"
         "# The viewer is the command in KEPLER_FORMAL_WAVEFORM_VIEWER, or "
         "else surfer\n"
         "# or gtkwave, whichever is installed.\n"
         "here=$(cd \"$(dirname \"$0\")\" && pwd) || exit 1\n"
         "wave=\"$here/trace.vcd\"\n"
         "if [ ! -f \"$here/replay.sv\" ]; then\n"
         "  echo \"No testbench was written for this trace: showing "
         "trace.vcd.\"\n"
         "elif ! command -v verilator > /dev/null 2>&1; then\n"
         "  echo \"Verilator was not found: showing trace.vcd.\"\n"
         "else\n"
         "  build() {\n"
         "    (cd " +
         shellQuoted(std::filesystem::current_path().string()) +
         " &&\n"
         "       verilator --binary --trace --trace-max-array 4096 "
         "--trace-max-width 4096 \\\n"
         "         -Wno-fatal \"$@\" --top-module " +
         top +
         " \\\n"
         "         -Mdir \"$here/replay_obj\"" +
         files +
         ")\n"
         "  }\n"
         "  # The simulator checks the assertions too when it can read all "
         "of them;\n"
         "  # otherwise it leaves them out.\n"
         "  { build || build --bbox-unsup --no-assert; } > "
         "\"$here/replay.log\" 2>&1 &&\n"
         "    (cd \"$here\" && ./replay_obj/V" +
         top +
         " "
         "+verilator+error+limit+1000000) \\\n"
         "      >> \"$here/replay.log\" 2>&1\n"
         "  if grep -q '^kepler-formal replay: the simulation follows the "
         "trace' \"$here/replay.log\"; then\n"
         "    wave=\"$here/replay.vcd\"\n"
         "  else\n"
         "    echo \"The simulation did not follow the trace (see "
         "$here/replay.log): showing trace.vcd.\"\n"
         "  fi\n"
         "fi\n"
         "if [ -n \"$KEPLER_FORMAL_WAVEFORM_VIEWER\" ]; then\n"
         "  exec $KEPLER_FORMAL_WAVEFORM_VIEWER \"$wave\"\n"
         "fi\n"
         "for viewer in surfer gtkwave; do\n"
         "  if command -v \"$viewer\" > /dev/null 2>&1; then\n"
         "    exec \"$viewer\" \"$wave\"\n"
         "  fi\n"
         "done\n"
         "echo \"Waveform: $wave\"\n";
}

static int runPropertyVerification(int argc, char** argv,
                                   KEPLER_FORMAL::RunResult& runResult) {
  using KEPLER_FORMAL::RunStatus;
  using KEPLER_FORMAL::SEC::PropertyKind;
  using KEPLER_FORMAL::SEC::PropertyStatus;

  runResult = KEPLER_FORMAL::RunResult{};
  runResult.verification = "fpv";
  runResult.inputFormat = "SYSTEMVERILOG";
  configureMainLogger("info", false, "");
  // The SystemVerilog frontend installs its own logger while it runs.
  auto mainLogger = spdlog::default_logger();
  const auto fail = [&](const std::string& message) {
    spdlog::set_default_logger(mainLogger);
    SPDLOG_CRITICAL("{}", message);
    runResult.status = RunStatus::Error;
    runResult.reason = message;
    runResult.exitCode = EXIT_FAILURE;
    return EXIT_FAILURE;
  };

  size_t maxK = 32;
  auto engine = KEPLER_FORMAL::SEC::SecEngine::Pdr;
  KEPLER_FORMAL::SEC::SecResetSpec resetSpec;
  bool resetExplicit = false;
  std::optional<std::string> topName;
  std::vector<std::filesystem::path> sources;
  std::filesystem::path outputDirectory = "kepler_formal_results";
  std::filesystem::path waveformDirectory;
  for (int i = 1; i < argc; ++i) {
    const std::string arg(argv[i]);
    const auto value = [&](std::string& out) {
      if (i + 1 >= argc) {
        return false;
      }
      out = argv[++i];
      return true;
    };
    std::string token;
    std::string error;
    if (arg == "-sv" || arg == "-systemverilog") {
      continue;
    }
    if (arg == "-v" || arg == "--verification") {
      ++i;
      continue;
    }
    if (arg == "--top") {
      if (!value(token) || token.empty()) {
        return fail("--top requires a module name");
      }
      topName = token;
      continue;
    }
    if (arg == "-k" || arg == "--max-k") {
      if (!value(token) || !parseMaxKToken(token, maxK, error)) {
        return fail("Invalid " + arg + ": " +
                    (error.empty() ? "missing value" : error));
      }
      continue;
    }
    if (arg == "--sec-engine") {
      if (!value(token) || !parseSecEngineToken(token, engine, error)) {
        return fail("Invalid --sec-engine: " +
                    (error.empty() ? "missing value" : error));
      }
      continue;
    }
    if (arg == "--sec-reset-cycles") {
      if (!value(token) ||
          !parseNonNegativeSizeToken(token, "--sec-reset-cycles",
                                     resetSpec.cycles, error)) {
        return fail("Invalid --sec-reset-cycles: " +
                    (error.empty() ? "missing value" : error));
      }
      resetExplicit = true;
      continue;
    }
    if (arg == "--sec-reset-port") {
      if (!value(token) || !parseSecResetPortToken(token, resetSpec, error)) {
        return fail("Invalid --sec-reset-port: " +
                    (error.empty() ? "missing value" : error));
      }
      resetExplicit = true;
      continue;
    }
    if (arg == "--output-dir") {
      if (!value(token) || token.empty()) {
        return fail("--output-dir requires a directory");
      }
      outputDirectory = token;
      continue;
    }
    if (arg == "--cex-vcd-dir") {
      if (!value(token) || token.empty()) {
        return fail("--cex-vcd-dir requires a directory");
      }
      waveformDirectory = token;
      continue;
    }
    if (arg == "-f") {
      if (!value(token)) {
        return fail("-f requires a file list");
      }
      sources.emplace_back("-f");
      sources.emplace_back(token);
      continue;
    }
    if (!arg.empty() && arg.front() == '-') {
      return fail("Option " + arg + " is not available with -v fpv");
    }
    sources.emplace_back(arg);
  }
  if (sources.empty()) {
    return fail("Property verification needs SystemVerilog source files");
  }
  if (resetExplicit) {
    std::string error;
    if (!validateSecResetSpec(resetSpec, error)) {
      return fail("Invalid reset specification: " + error);
    }
  }
  if (!waveformDirectory.empty()) {
    std::error_code error;
    std::filesystem::create_directories(waveformDirectory, error);
    if (!std::filesystem::is_directory(waveformDirectory, error)) {
      return fail("Cannot create the waveform directory " +
                  waveformDirectory.string());
    }
  }
  {
    std::error_code error;
    std::filesystem::create_directories(outputDirectory, error);
    if (!std::filesystem::is_directory(outputDirectory, error)) {
      return fail("Cannot create the output directory " +
                  outputDirectory.string());
    }
  }
  // From here on the log is also written in the output directory. The file
  // is closed when the run ends.
  configureMainLogger("info", true, (outputDirectory / "run.log").string());
  mainLogger = spdlog::default_logger();
  struct LogFileGuard {
    ~LogFileGuard() { configureMainLogger("info", false, ""); }
  } logFileGuard;

  SPDLOG_INFO("KEPLER FORMAL: Run.");
  SPDLOG_INFO("Input format: SYSTEMVERILOG");
  SPDLOG_INFO("Verification: fpv");
  SPDLOG_INFO("FPV max_k: {}", maxK);
  SPDLOG_INFO("FPV engine: {}", secEngineName(engine));
  if (resetSpec.enabled()) {
    SPDLOG_INFO("FPV reset: {} cycle(s)", resetSpec.cycles);
    for (const auto& port : resetSpec.ports) {
      SPDLOG_INFO("FPV reset port: {} active={}", port.name,
                  port.activeValue ? 1 : 0);
    }
  }

  const auto cleanupNajaState = []() {
    KEPLER_FORMAL::destroyDnl();
    if (NLUniverse::get()) {
      NLUniverse::get()->destroy();
    }
  };
  cleanupNajaState();
  struct CleanupGuard {
    decltype(cleanupNajaState) cleanup;
    ~CleanupGuard() { cleanup(); }
  } cleanupGuard{cleanupNajaState};

  KEPLER_FORMAL::SEC::PropertyCheckResult result;
  std::string checkedTop;
  try {
    NLUniverse::create();
    auto* db = NLDB::create(NLUniverse::get());
    auto* designLibrary = NLLibrary::create(db, NLName("DESIGN"));
    SNLSVConstructor constructor(designLibrary);
    SNLSVConstructor::ConstructOptions options;
    // Assertions are captured as source, and their parsed form is kept for
    // the translator.
    options.preserveAssertions = true;
    options.keepASTLink = true;
    std::vector<std::filesystem::path> inputs;
    if (topName) {
      inputs.emplace_back("--top");
      inputs.emplace_back(*topName);
    }
    inputs.insert(inputs.end(), sources.begin(), sources.end());
    constructor.construct(inputs, options);
    spdlog::set_default_logger(mainLogger);
    auto* top = SNLUtils::findTop(designLibrary);
    if (top == nullptr) {
      return fail("No top design was found after parsing input");
    }
    db->setTopDesign(top);
    SPDLOG_INFO("Found top design: {}", top->getString());
    checkedTop = top->getName().getString();

    KEPLER_FORMAL::SEC::PropertyCheckStrategy strategy(
        top, KEPLER_FORMAL::SEC::makeSvaPropertyTranslator(),
        KEPLER_FORMAL::Config::getSolverType(), engine, resetSpec);
    strategy.setWaveforms(true);
    result = strategy.run(maxK);
  } catch (const std::exception& e) {
    return fail(std::string("Property verification failed: ") + e.what());
  }
  spdlog::set_default_logger(mainLogger);
  if (!result.error.empty()) {
    SPDLOG_ERROR("The design could not be modelled: {}", result.error);
    runResult.status = RunStatus::Unsupported;
    runResult.reason = result.error;
    runResult.exitCode = 2;
    return runResult.exitCode;
  }
  if (result.properties.empty()) {
    SPDLOG_WARN("No assert, assume or cover statement was found.");
    runResult.status = RunStatus::Unsupported;
    runResult.reason = "no properties found";
    runResult.exitCode = 2;
    return runResult.exitCode;
  }

  const auto json = jsonString;
  const auto write = writeFile;
  std::string sourceArguments = " \"$here/replay.sv\"";
  for (const auto& source : sources) {
    sourceArguments += " " + shellQuoted(source.string());
  }
  const std::string debugScript = replayDebugScript(sourceArguments, false);
  std::string entries;
  // The folder of a property never takes the name of a file of the run.
  std::unordered_set<std::string> waveformNames = {"run.log", "results.json"};
  for (const auto& property : result.properties) {
    std::string entry =
        std::string("    {\"name\": ") + json(property.name) + ", \"kind\": " +
        json(KEPLER_FORMAL::SEC::propertyKindName(property.kind)) +
        ", \"status\": " +
        json(KEPLER_FORMAL::SEC::propertyStatusName(property.status));
    if (!property.source.empty()) {
      entry += ", \"source\": " + json(property.source);
    }
    std::string line = std::string("Property ") + property.name + " [" +
                       KEPLER_FORMAL::SEC::propertyKindName(property.kind) + "]";
    if (!property.source.empty()) {
      line += " " + property.source;
    }
    line += std::string(": ") +
            KEPLER_FORMAL::SEC::propertyStatusName(property.status);
    switch (property.status) {
      case PropertyStatus::Proved:
      case PropertyStatus::Unreachable:
        line += " (k = " + std::to_string(property.bound) + ")";
        entry += ", \"k\": " + std::to_string(property.bound);
        break;
      case PropertyStatus::Failed:
      case PropertyStatus::Covered:
        line += " at cycle " + std::to_string(property.bound);
        entry += ", \"cycle\": " + std::to_string(property.bound);
        break;
      default:
        break;
    }
    if (property.vacuous.has_value()) {
      entry += std::string(", \"vacuous\": ") +
               (*property.vacuous ? "true" : "false");
      if (*property.vacuous) {
        line += ", vacuously";
      }
    }
    if (!property.detail.empty()) {
      line += (property.status == PropertyStatus::Failed ||
               property.status == PropertyStatus::Covered)
                  ? "\n" + property.detail
                  : ": " + property.detail;
      if (property.status != PropertyStatus::Failed &&
          property.status != PropertyStatus::Covered) {
        entry += ", \"reason\": " + json(property.detail);
      }
    }
    if (!property.waveform.empty()) {
      // One folder per failed property, named after it. Names that differ
      // only by a replaced character or by case still get a folder each.
      std::string fileName;
      for (const char character : property.name) {
        const bool plain =
            std::isalnum(static_cast<unsigned char>(character)) != 0 ||
            character == '_' || character == '-' || character == '.';
        fileName += plain ? character : character == '/' ? '.' : '_';
      }
      const auto folded = [](std::string text) {
        std::transform(text.begin(), text.end(), text.begin(),
                       [](unsigned char character) {
                         return static_cast<char>(std::tolower(character));
                       });
        return text;
      };
      while (!waveformNames.insert(folded(fileName)).second) {
        fileName += "_";
      }
      // The folder holds the waveform, a testbench that replays it on the
      // source and a script that runs the two.
      const auto folder = outputDirectory / fileName;
      std::error_code ignored;
      std::filesystem::create_directories(folder, ignored);
      const std::pair<const char*, const std::string*> files[] = {
          {"trace.vcd", &property.waveform},
          {"replay.sv", &property.testbench},
          {"debug.sh", &debugScript}};
      for (const auto& [name, text] : files) {
        if (!text->empty() && !write(folder / name, *text)) {
          return fail("Cannot write the file " + (folder / name).string());
        }
      }
      std::filesystem::permissions(
          folder / "debug.sh",
          std::filesystem::perms::owner_exec |
              std::filesystem::perms::group_exec |
              std::filesystem::perms::others_exec,
          std::filesystem::perm_options::add, ignored);
      auto path = folder / "trace.vcd";
      if (!waveformDirectory.empty()) {
        // A copy next to the waveforms of the other properties.
        path = waveformDirectory / (fileName + ".vcd");
        if (!write(path, property.waveform)) {
          return fail("Cannot write the waveform file " + path.string());
        }
      }
      line += "\nWaveform: " + path.string() +
              "\nDebug: " + (folder / "debug.sh").string();
      entry += ", \"directory\": " + json(fileName);
    }
    entries += (entries.empty() ? "" : ",\n") + entry + "}";
    SPDLOG_INFO("{}", line);
  }

  const size_t proved = result.count(PropertyStatus::Proved);
  const size_t failed = result.count(PropertyStatus::Failed);
  const size_t covered = result.count(PropertyStatus::Covered);
  const size_t unreachable = result.count(PropertyStatus::Unreachable);
  const size_t assumed = result.count(PropertyStatus::Assumed);
  const size_t inconclusive = result.count(PropertyStatus::Inconclusive);
  const size_t unsupported = result.count(PropertyStatus::Unsupported);
  const size_t vacuous = static_cast<size_t>(std::count_if(
      result.properties.begin(), result.properties.end(),
      [](const auto& property) { return property.vacuous.value_or(false); }));
  const std::string summary =
      std::to_string(result.properties.size()) + " properties: " +
      std::to_string(proved) + " proved" +
      (vacuous == 0 ? "" : " (" + std::to_string(vacuous) + " vacuously)") +
      ", " + std::to_string(failed) +
      " failed, " + std::to_string(covered) + " covered, " +
      std::to_string(unreachable) + " unreachable, " + std::to_string(assumed) +
      " assumed, " + std::to_string(inconclusive) + " inconclusive, " +
      std::to_string(unsupported) + " unsupported";
  SPDLOG_INFO("FPV summary: {}", summary);

  runResult.reason = summary;
  runResult.totalOutputs = result.properties.size() - assumed;
  runResult.provenOutputs = proved + covered;
  runResult.coveredOutputs = runResult.totalOutputs - unsupported;
  for (const auto& property : result.properties) {
    if (property.status == PropertyStatus::Failed ||
        property.status == PropertyStatus::Unreachable ||
        property.status == PropertyStatus::Inconclusive ||
        property.status == PropertyStatus::Unsupported) {
      runResult.unprovenOutputs.push_back(property.name);
    }
  }
  // Same exit codes as SEC: 0 proved, 1 partly proved, 2 inconclusive or
  // unsupported, 3 a definitive failure. An unreachable cover is a failure.
  if (failed != 0 || unreachable != 0) {
    runResult.status = RunStatus::Different;
    runResult.exitCode = 3;
  } else if (inconclusive != 0 || unsupported != 0) {
    const bool anyResult = proved + covered != 0;
    runResult.status = anyResult ? RunStatus::PartiallyProved
                                 : (inconclusive != 0 ? RunStatus::Inconclusive
                                                      : RunStatus::Unsupported);
    runResult.exitCode = anyResult ? 1 : 2;
  } else {
    runResult.status = RunStatus::Equivalent;
    runResult.exitCode = EXIT_SUCCESS;
  }
  // The verdict of every property, for a program to read.
  const auto number = [](size_t value) { return std::to_string(value); };
  const std::string report =
      "{\n  \"format\": \"kepler-formal-results\",\n  \"version\": 1,\n"
      "  \"tool\": {\"name\": \"kepler-formal\", \"version\": " +
      json(std::string(KEPLER_FORMAL::KEPLER_VERSION)) + ", \"hash\": " +
      json(std::string(KEPLER_FORMAL::KEPLER_GIT_HASH)) +
      "},\n  \"verification\": \"fpv\",\n  \"top\": " + json(checkedTop) +
      ",\n  \"engine\": " + json(std::string(secEngineName(engine))) +
      ",\n  \"max_k\": " + number(maxK) + ",\n  \"exit_code\": " +
      number(static_cast<size_t>(runResult.exitCode)) +
      ",\n  \"summary\": {\"proved\": " + number(proved) +
      ", \"vacuous\": " + number(vacuous) +
      ", \"failed\": " + number(failed) + ", \"covered\": " +
      number(covered) + ", \"unreachable\": " + number(unreachable) +
      ", \"assumed\": " + number(assumed) + ", \"inconclusive\": " +
      number(inconclusive) + ", \"unsupported\": " + number(unsupported) +
      "},\n  \"properties\": [\n" + entries + "\n  ]\n}\n";
  if (const auto path = outputDirectory / "results.json";
      !write(path, report)) {
    return fail("Cannot write the file " + path.string());
  }
  return runResult.exitCode;
}

namespace KEPLER_FORMAL {

void cleanupKeplerFormalState() {
  MiterStrategy::cleanupProcessState();
  Tree2BoolExpr::iso2boolExpr_.clear();
  BoolExprCache::destroy();
}

int runKeplerFormalWorkflow(int argc, char** argv, RunResult& result,
                            const PrimitiveLibraryLoader& primitiveLoader) {
  if (argc == 2 && (std::string_view(argv[1]) == "--version" ||
                    std::string_view(argv[1]) == "-V")) {
    std::cout << "kepler-formal version: " << KEPLER_VERSION << '\n'
              << "kepler-formal git hash: " << KEPLER_GIT_HASH << '\n'
              << "naja version: " << naja::NAJA_VERSION << '\n'
              << "naja git hash: " << naja::NAJA_GIT_HASH << '\n';
    result = RunResult{};
    result.status = RunStatus::NoResult;
    result.exitCode = EXIT_SUCCESS;
    return result.exitCode;
  }
  if (isPropertyVerificationRequest(argc, argv)) {
    return runPropertyVerification(argc, argv, result);
  }
  result.exitCode = KeplerFormalMainImpl(argc, argv, &result, primitiveLoader);
  return result.exitCode;
}

int runKeplerFormal(int argc, char** argv, RunResult& result,
                    const PrimitiveLibraryLoader& primitiveLoader) {
  static std::mutex runMutex;
  static thread_local bool runInProgress = false;
  if (runInProgress) {
    throw std::runtime_error("Kepler Formal in-process calls are not reentrant");
  }
  struct ReentrancyGuard {
    bool& inProgress;
    explicit ReentrancyGuard(bool& value) : inProgress(value) { inProgress = true; }
    ~ReentrancyGuard() { inProgress = false; }
  } reentrancyGuard{runInProgress};
  std::lock_guard<std::mutex> runLock(runMutex);
  Config::ScopedVerificationContext verificationContext;

  if (NLUniverse::get() != nullptr) {
    throw std::runtime_error(
        "Kepler Formal cannot start while another Naja universe is active");
  }

  const auto previousSolver = Config::getSolverType();
  const bool previousReportSkippedPOs = Config::getReportSkippedPOs();
  const bool previousLatchAbstraction = Config::getSecLatchAbstraction();
  const bool previousDataLatchModel = Config::getSecDataLatchModel();
  const bool previousIgnoreUnconnectedPorts =
      Config::getIgnoreUnconnectedPorts();
  const auto previousDefaultLogger = spdlog::default_logger();
  const auto previousNamedLogger = spdlog::get("kepler_formal_main_logger");
  const auto previousMiterLogger = spdlog::get("miter_logger");
  const auto previousMiterFallbackLogger =
      spdlog::get("miter_logger_fallback");
  struct RunStateGuard {
    Config::SolverType solver;
    bool reportSkippedPOs;
    bool latchAbstraction;
    bool dataLatchModel;
    bool ignoreUnconnectedPorts;
    std::shared_ptr<spdlog::logger> defaultLogger;
    std::shared_ptr<spdlog::logger> namedLogger;
    std::shared_ptr<spdlog::logger> miterLogger;
    std::shared_ptr<spdlog::logger> miterFallbackLogger;
    ~RunStateGuard() {
      cleanupKeplerFormalState();
      Config::setSolverType(solver);
      Config::setReportSkippedPOs(reportSkippedPOs);
      Config::setSecLatchAbstraction(latchAbstraction);
      Config::setSecDataLatchModel(dataLatchModel);
      Config::setIgnoreUnconnectedPorts(ignoreUnconnectedPorts);
      const auto restoreNamedLogger = [](
                                          const char* name,
                                          const std::shared_ptr<spdlog::logger>&
                                              previousLogger) {
        if (spdlog::get(name) != previousLogger) {
          spdlog::drop(name);
          if (previousLogger != nullptr) {
            spdlog::register_logger(previousLogger);
          }
        }
      };
      restoreNamedLogger("kepler_formal_main_logger", namedLogger);
      restoreNamedLogger("miter_logger", miterLogger);
      restoreNamedLogger("miter_logger_fallback", miterFallbackLogger);
      spdlog::set_default_logger(defaultLogger);
    }
  } stateGuard{
      previousSolver,
      previousReportSkippedPOs,
      previousLatchAbstraction,
      previousDataLatchModel,
      previousIgnoreUnconnectedPorts,
      previousDefaultLogger,
      previousNamedLogger,
      previousMiterLogger,
      previousMiterFallbackLogger};

  Config::setSolverType(Config::SolverType::KISSAT);
  Config::setReportSkippedPOs(false);
  Config::setSecLatchAbstraction(true);
  Config::setSecDataLatchModel(true);
  Config::setIgnoreUnconnectedPorts(false);
  const int rc = runKeplerFormalWorkflow(argc, argv, result, primitiveLoader);
  result.exitCode = rc;
  if (rc != EXIT_SUCCESS && result.status == RunStatus::Error &&
      result.reason.empty()) {
    result.reason =
        "Kepler Formal failed before producing a verification result; "
        "see the native log output for details";
  }
  return rc;
}

}  // namespace KEPLER_FORMAL
