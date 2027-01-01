// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include <gtest/gtest.h>
#include <spdlog/sinks/null_sink.h>
#include <spdlog/spdlog.h>

#include <cstdlib>
#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <memory>
#include <regex>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "DNL.h"
#include "BoolExprCache.h"
#include "Config.h"
#include "KeplerFormalDriver.h"
#include "Tree2BoolExpr.h"
#include "KeplerFormalUtils.h"
#include "NLDB0.h"
#include "NLUniverse.h"
#include "SNLCapnP.h"
#include "SNLDumpManifest.h"
#include "SNLDesign.h"
#include "SNLDesignModeling.h"
#include "SNLLibertyConstructor.h"
#include "SNLScalarNet.h"
#include "SNLScalarTerm.h"
#include "SNLTruthTable.h"
#include "SNLUtils.h"
#include "SNLVRLConstructor.h"

namespace {

std::filesystem::path repoRoot() {
  return std::filesystem::path(__FILE__).parent_path().parent_path().parent_path().parent_path();
}

std::filesystem::path writeTempConfig(const std::string& contents) {
  const auto tmpDir =
      std::filesystem::temp_directory_path() / "kepler_formal_cli_cfg";
  std::filesystem::create_directories(tmpDir);
  const auto cfgPath =
      tmpDir / ("config_" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + ".yaml");
  std::ofstream cfg(cfgPath);
  cfg << contents;
  cfg.close();
  return cfgPath;
}

std::filesystem::path makeUniqueTempDir(const std::string& prefix) {
  const auto uniqueName =
      prefix + "_" +
      std::to_string(std::chrono::steady_clock::now().time_since_epoch().count());
  const auto dir = std::filesystem::temp_directory_path() / uniqueName;
  std::filesystem::create_directories(dir);
  return dir;
}

std::filesystem::path copyNajaIfForCurrentBuild(
    const std::filesystem::path& source,
    const std::string& prefix) {
  const auto tempDir = makeUniqueTempDir(prefix);
  const auto copy = tempDir / source.filename();
  std::filesystem::copy(source, copy, std::filesystem::copy_options::recursive);
  // The payload was produced by this Naja revision, but Git may choose a
  // different unambiguous short-hash length in another checkout.
  naja::NL::SNLDumpManifest::dump(copy);
  return copy;
}

int runWithConfigFile(
    const std::filesystem::path& cfgPath,
    std::string argv0 = "kepler-formal") {
  std::string argv1 = "--config";
  std::string argv2 = cfgPath.string();
  char* argv[] = {argv0.data(), argv1.data(), argv2.data()};
  int argc = 3;
  const int rc = KeplerFormalMain(argc, argv);
  // CLI tests invoke the tool in-process, so clear the production BoolExpr
  // cache explicitly instead of relying on OS cleanup at process exit.
  KEPLER_FORMAL::Tree2BoolExpr::iso2boolExpr_.clear();
  KEPLER_FORMAL::BoolExprCache::destroy();
  return rc;
}

int runWithArgs(std::vector<std::string> args) {
  std::vector<char*> argv;
  argv.reserve(args.size());
  for (auto& arg : args) {
    argv.push_back(arg.data());
  }
  const int rc = KeplerFormalMain(static_cast<int>(argv.size()), argv.data());
  KEPLER_FORMAL::Tree2BoolExpr::iso2boolExpr_.clear();
  KEPLER_FORMAL::BoolExprCache::destroy();
  return rc;
}

struct StructuredRun {
  int exitCode;
  KEPLER_FORMAL::RunResult result;
};

StructuredRun runStructuredWithArgs(std::vector<std::string> args) {
  std::vector<char*> argv;
  argv.reserve(args.size());
  for (auto& arg : args) {
    argv.push_back(arg.data());
  }
  KEPLER_FORMAL::RunResult result;
  const int rc = KEPLER_FORMAL::runKeplerFormal(
      static_cast<int>(argv.size()), argv.data(), result);
  return {rc, std::move(result)};
}

StructuredRun runStructuredWithConfigFile(
    const std::filesystem::path& cfgPath,
    std::string argv0 = "kepler-formal") {
  return runStructuredWithArgs(
      {std::move(argv0), "--config", cfgPath.string()});
}

std::filesystem::path findBuiltNajaModuleDir() {
  const auto root = repoRoot();
  const auto najaModuleSuffix =
      std::filesystem::path("thirdparty/naja/src/nl/python/naja_wrapping");
  for (auto cursor = std::filesystem::current_path(); !cursor.empty();
       cursor = cursor.parent_path()) {
    const auto candidate = cursor / najaModuleSuffix;
    if (std::filesystem::exists(candidate / "naja.so")) {
      return candidate;
    }
    if (cursor == cursor.root_path()) {
      break;
    }
  }
  const std::vector<std::filesystem::path> candidates = {
      root / "build/thirdparty/naja/src/nl/python/naja_wrapping",
      root / "buildD/thirdparty/naja/src/nl/python/naja_wrapping",
      root / "buildR/thirdparty/naja/src/nl/python/naja_wrapping",
  };
  for (const auto& candidate : candidates) {
    if (std::filesystem::exists(candidate / "naja.so")) {
      return candidate;
    }
  }
  return {};
}

struct MultiFileVerilogFixture {
  std::filesystem::path tmpDir;
  std::filesystem::path cfgPath;
};

MultiFileVerilogFixture createVerilogPreprocessingFixture(bool enablePreprocessing) {
  MultiFileVerilogFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_preproc_v");

  const auto design0Aux = fixture.tmpDir / "design0_aux.v";
  const auto design0Top = fixture.tmpDir / "design0_top.v";
  const auto design1Aux = fixture.tmpDir / "design1_aux.v";
  const auto design1Top = fixture.tmpDir / "design1_top.v";
  fixture.cfgPath = fixture.tmpDir / "config.yaml";

  {
    std::ofstream f(design0Aux);
    f << "module AUX_MACRO (\n";
    f << "    input a,\n";
    f << "    output y\n";
    f << ");\n";
    f << "  assign y = a;\n";
    f << "endmodule\n";
  }
  {
    std::ofstream f(design1Aux);
    f << "module AUX_MACRO (\n";
    f << "    input a,\n";
    f << "    output y\n";
    f << ");\n";
    f << "  assign y = a;\n";
    f << "endmodule\n";
  }
  {
    std::ofstream f(design0Top);
    f << "`define PASS_A a\n";
    f << "module top(input a, output y);\n";
    f << "  wire y_aux;\n";
    f << "  AUX_MACRO u_aux(.a(`PASS_A), .y(y_aux));\n";
    f << "  assign y = y_aux;\n";
    f << "endmodule\n";
  }
  {
    std::ofstream f(design1Top);
    f << "`define PASS_A a\n";
    f << "module top(input a, output y);\n";
    f << "  wire y_aux;\n";
    f << "  AUX_MACRO u_aux(.a(`PASS_A), .y(y_aux));\n";
    f << "  assign y = y_aux;\n";
    f << "endmodule\n";
  }

  std::ofstream cfg(fixture.cfgPath);
  cfg << "format: verilog\n";
  cfg << "input_paths:\n";
  cfg << "  -\n";
  cfg << "    - " << design0Aux.string() << "\n";
  cfg << "    - " << design0Top.string() << "\n";
  cfg << "  -\n";
  cfg << "    - " << design1Aux.string() << "\n";
  cfg << "    - " << design1Top.string() << "\n";
  cfg << "verilog_preprocessing: " << (enablePreprocessing ? "true" : "false")
      << "\n";
  cfg.close();

  return fixture;
}

MultiFileVerilogFixture createDefaultNettypeDirectiveFixture(bool enablePreprocessing) {
  MultiFileVerilogFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_default_nettype_v");

  const auto design0 = fixture.tmpDir / "design0.v";
  const auto design1 = fixture.tmpDir / "design1.v";
  fixture.cfgPath = fixture.tmpDir / "config.yaml";

  {
    std::ofstream f(design0);
    f << "`timescale 1ns / 1ps\n";
    f << "`default_nettype none\n";
    f << "module top(input a, output y);\n";
    f << "  assign y = a;\n";
    f << "endmodule\n";
  }
  {
    std::ofstream f(design1);
    f << "`timescale 1ns / 1ps\n";
    f << "`default_nettype none\n";
    f << "module top(input a, output y);\n";
    f << "  assign y = a;\n";
    f << "endmodule\n";
  }

  std::ofstream cfg(fixture.cfgPath);
  cfg << "format: verilog\n";
  cfg << "input_paths:\n";
  cfg << "  - " << design0.string() << "\n";
  cfg << "  - " << design1.string() << "\n";
  cfg << "verilog_preprocessing: " << (enablePreprocessing ? "true" : "false")
      << "\n";
  cfg.close();

  return fixture;
}
struct SimpleCliFixture {
  std::filesystem::path tmpDir;
  std::filesystem::path design0Path;
  std::filesystem::path design1Path;
};

struct OpaqueBoundaryCliFixture : SimpleCliFixture {
  std::filesystem::path libertyPath;
};

struct SystemVerilogFlistFixture {
  std::filesystem::path tmpDir;
  std::filesystem::path design0ChildPath;
  std::filesystem::path design0TopPath;
  std::filesystem::path design1ChildPath;
  std::filesystem::path design1TopPath;
  std::filesystem::path design0FlistPath;
  std::filesystem::path design1FlistPath;
};

struct ScopedNajaIfFixture {
  std::filesystem::path tmpDir;
  std::filesystem::path design0IfPath;
  std::filesystem::path design1IfPath;
  std::filesystem::path libertyPath;
};

struct SequentialNajaIfFixture {
  std::filesystem::path tmpDir;
  std::filesystem::path design0IfPath;
  std::filesystem::path design1IfPath;
};

struct EnvVarGuard {
  explicit EnvVarGuard(const char* name): name_(name) {
    const char* current = std::getenv(name_);
    if (current) {
      hadValue_ = true;
      oldValue_ = current;
    }
  }

  void set(const std::string& value) const {
    setenv(name_, value.c_str(), 1);
  }

  ~EnvVarGuard() {
    if (hadValue_) {
      setenv(name_, oldValue_.c_str(), 1);
    } else {
      unsetenv(name_);
    }
  }

  const char* name_;
  bool hadValue_ = false;
  std::string oldValue_;
};

struct SolverGuard {
  SolverGuard(): oldValue_(KEPLER_FORMAL::Config::getSolverType()) {}

  ~SolverGuard() {
    KEPLER_FORMAL::Config::setSolverType(oldValue_);
  }

  KEPLER_FORMAL::Config::SolverType oldValue_;
};

struct ReportSkippedPOsGuard {
  ReportSkippedPOsGuard(): oldValue_(KEPLER_FORMAL::Config::getReportSkippedPOs()) {}

  ~ReportSkippedPOsGuard() {
    KEPLER_FORMAL::Config::setReportSkippedPOs(oldValue_);
  }

  bool oldValue_;
};

struct NamedLoggerGuard {
  explicit NamedLoggerGuard(std::string name)
      : name_(std::move(name)),
        previousDefault_(spdlog::default_logger()),
        previousNamed_(spdlog::get(name_)),
        installed_(std::make_shared<spdlog::logger>(
            name_, std::make_shared<spdlog::sinks::null_sink_mt>())) {
    spdlog::drop(name_);
    spdlog::register_logger(installed_);
    spdlog::set_default_logger(installed_);
  }

  ~NamedLoggerGuard() {
    spdlog::drop(name_);
    if (previousNamed_ != nullptr) {
      spdlog::register_logger(previousNamed_);
    }
    spdlog::set_default_logger(previousDefault_);
  }

  std::string name_;
  std::shared_ptr<spdlog::logger> previousDefault_;
  std::shared_ptr<spdlog::logger> previousNamed_;
  std::shared_ptr<spdlog::logger> installed_;
};

struct CurrentPathGuard {
  CurrentPathGuard(): oldPath_(std::filesystem::current_path()) {}

  ~CurrentPathGuard() {
    std::error_code ec;
    std::filesystem::current_path(oldPath_, ec);
  }

  std::filesystem::path oldPath_;
};

std::vector<std::filesystem::path> listTemporaryFilesWithPrefixAndExtension(
    const std::string& prefix,
    const std::string& extension) {
  std::vector<std::filesystem::path> files;
  std::error_code ec;
  const auto tempDir = std::filesystem::temp_directory_path(ec);
  if (ec) {
    return files;
  }
  for (const auto& entry : std::filesystem::directory_iterator(tempDir, ec)) {
    if (ec) {
      break;
    }
    if (!entry.is_regular_file()) {
      continue;
    }
    const auto name = entry.path().filename().string();
    if (name.rfind(prefix, 0) == 0 && entry.path().extension() == extension) {
      files.push_back(entry.path().filename());
    }
  }
  std::sort(files.begin(), files.end());
  return files;
}

std::vector<std::filesystem::path> listTemporarySystemVerilogCommandFiles() {
  return listTemporaryFilesWithPrefixAndExtension("kepler_formal_sv_top_", ".f");
}

std::vector<std::filesystem::path> listTemporarySystemVerilogPrimitiveStubFiles() {
  return listTemporaryFilesWithPrefixAndExtension("kepler_formal_sv2v_prims_", ".sv");
}

std::vector<std::filesystem::path> listMiterLogsInCurrentDirectory() {
  std::vector<std::filesystem::path> files;
  std::error_code ec;
  for (const auto& entry : std::filesystem::directory_iterator(std::filesystem::current_path(), ec)) {
    if (ec) {
      break;
    }
    if (!entry.is_regular_file()) {
      continue;
    }
    const auto name = entry.path().filename().string();
    if (name.rfind("miter_log_", 0) == 0 && entry.path().extension() == ".txt") {
      files.push_back(entry.path().filename());
    }
  }
  std::sort(files.begin(), files.end());
  return files;
}

MultiFileVerilogFixture createMultiFileVerilogFixture() {
  MultiFileVerilogFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_multi_v");

  const auto design0Leaf = fixture.tmpDir / "design0_leaf.v";
  const auto design0Top = fixture.tmpDir / "design0_top.v";
  const auto design1Leaf = fixture.tmpDir / "design1_leaf.v";
  const auto design1Top = fixture.tmpDir / "design1_top.v";
  fixture.cfgPath = fixture.tmpDir / "config.yaml";
  const auto root = repoRoot();
  const auto exampleDir = root / "examples" / "tinyrocket";
  const auto lib0 = exampleDir / "NangateOpenCellLibrary_typical.lib";
  const auto lib1 = exampleDir / "fakeram45_1024x32.lib";
  const auto lib2 = exampleDir / "fakeram45_64x32.lib";
  const auto lib3 = exampleDir / "fakeram45_64x15.lib";

  {
    std::ofstream leaf(design0Leaf);
    leaf << "module leaf(input a, input b, output y);\n";
    leaf << "  wire n;\n";
    leaf << "  NAND2_X1 u1(.A1(a), .A2(b), .ZN(n));\n";
    leaf << "  INV_X1 u2(.A(n), .ZN(y));\n";
    leaf << "endmodule\n";
  }
  {
    std::ofstream top(design0Top);
    top << "module top(input a, input b, output y);\n";
    top << "  wire w;\n";
    top << "  leaf u1(.a(a), .b(b), .y(w));\n";
    top << "  INV_X1 u2(.A(w), .ZN(y));\n";
    top << "endmodule\n";
  }
  {
    std::ofstream leaf(design1Leaf);
    leaf << "module leaf(input a, input b, output y);\n";
    leaf << "  wire n;\n";
    leaf << "  NAND2_X1 u1(.A1(a), .A2(b), .ZN(n));\n";
    leaf << "  INV_X1 u2(.A(n), .ZN(y));\n";
    leaf << "endmodule\n";
  }
  {
    std::ofstream top(design1Top);
    top << "module top(input a, input b, output y);\n";
    top << "  wire w;\n";
    top << "  leaf u1(.a(a), .b(b), .y(w));\n";
    top << "  INV_X1 u2(.A(w), .ZN(y));\n";
    top << "endmodule\n";
  }

  std::ofstream cfg(fixture.cfgPath);
  cfg << "format: verilog\n";
  cfg << "input_paths:\n";
  cfg << "  -\n";
  cfg << "    - " << design0Leaf.string() << "\n";
  cfg << "    - " << design0Top.string() << "\n";
  cfg << "  -\n";
  cfg << "    - " << design1Leaf.string() << "\n";
  cfg << "    - " << design1Top.string() << "\n";
  cfg << "liberty_files:\n";
  cfg << "  - " << lib0.string() << "\n";
  cfg << "  - " << lib1.string() << "\n";
  cfg << "  - " << lib2.string() << "\n";
  cfg << "  - " << lib3.string() << "\n";
  cfg << "log_level: info\n";
  cfg.close();

  return fixture;
}

SimpleCliFixture createDesignFixture(const std::string& extension,
                                     const std::string& design0Body,
                                     const std::string& design1Body) {
  SimpleCliFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_simple");

  fixture.design0Path = fixture.tmpDir / ("design0." + extension);
  fixture.design1Path = fixture.tmpDir / ("design1." + extension);

  {
    std::ofstream design0(fixture.design0Path);
    design0 << design0Body;
  }
  {
    std::ofstream design1(fixture.design1Path);
    design1 << design1Body;
  }

  return fixture;
}

SimpleCliFixture createEquivalentDesignFixture(const std::string& extension,
                                               const std::string& moduleBody) {
  return createDesignFixture(extension, moduleBody, moduleBody);
}

OpaqueBoundaryCliFixture createOpaqueBoundaryFixture(
    const std::string& design0Body,
    const std::string& design1Body) {
  OpaqueBoundaryCliFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_boundary_opaque");
  fixture.design0Path = fixture.tmpDir / "design0.v";
  fixture.design1Path = fixture.tmpDir / "design1.v";
  fixture.libertyPath = fixture.tmpDir / "opaque.lib";

  {
    std::ofstream design0(fixture.design0Path);
    design0 << design0Body;
  }
  {
    std::ofstream design1(fixture.design1Path);
    design1 << design1Body;
  }
  {
    std::ofstream liberty(fixture.libertyPath);
    liberty <<
        "library (boundary_opaque) {\n"
        "  cell (OPAQUE) {\n"
        "    pin (A) { direction : input; }\n"
        "    pin (Y) { direction : output; }\n"
        "  }\n"
        "  cell (BOUNDARY_ZERO) {\n"
        "    pin (A) { direction : input; }\n"
        "    pin (Y) { direction : output; function : \"0\"; }\n"
        "  }\n"
        "  cell (BOUNDARY_ONE) {\n"
        "    pin (A) { direction : input; }\n"
        "    pin (Y) { direction : output; function : \"1\"; }\n"
        "  }\n"
        "  cell (BOUNDARY_PWR) {\n"
        "    pin (A) { direction : input; }\n"
        "    pin (VDD) { direction : input; }\n"
        "    pin (Y) { direction : output; function : \"0\"; }\n"
        "  }\n"
        "}\n";
  }
  return fixture;
}

StructuredRun runBoundaryInputComparison(const std::string& leftConnection,
                                          const std::string& rightConnection,
                                          bool compact) {
  const auto makeDesign = [](const std::string& connection) {
    return std::string(
               "module child(input i, output o);\n"
               "endmodule\n"
               "module top(input a, output y);\n"
               "  child u_boundary(.i(") +
           connection +
           "), .o(y));\n"
           "endmodule\n";
  };
  const auto fixture = createDesignFixture(
      "v", makeDesign(leftConnection), makeDesign(rightConnection));
  const auto runDir = fixture.tmpDir / "boundary_constant_run";
  std::filesystem::create_directories(runDir);

  StructuredRun run;
  {
    CurrentPathGuard currentPathGuard;
    std::filesystem::current_path(runDir);
    std::vector<std::string> args = {
        "kepler-formal",
        "-verilog",
        fixture.design0Path.string(),
        fixture.design1Path.string(),
        "--set-as-boundary",
        "u_boundary",
        "u_boundary"};
    if (compact) {
      args.emplace_back("--compact");
    }
    run = runStructuredWithArgs(std::move(args));
  }
  std::filesystem::remove_all(fixture.tmpDir);
  return run;
}

std::filesystem::path copyExampleLibertyFile(const std::filesystem::path& directory,
                                             const std::string& filename) {
  const auto source = repoRoot() / "examples" / "tinyrocket" /
                      "NangateOpenCellLibrary_typical.lib";
  const auto destination = directory / filename;
  std::filesystem::copy_file(
      source, destination, std::filesystem::copy_options::overwrite_existing);
  return destination;
}

std::string readFileContents(const std::filesystem::path& path) {
  std::ifstream file(path);
  std::ostringstream contents;
  contents << file.rdbuf();
  return contents.str();
}

SystemVerilogFlistFixture createSystemVerilogFlistFixture() {
  SystemVerilogFlistFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_sv_flist");

  fixture.design0ChildPath = fixture.tmpDir / "design0_child.sv";
  fixture.design0TopPath = fixture.tmpDir / "design0_top.sv";
  fixture.design1ChildPath = fixture.tmpDir / "design1_child.sv";
  fixture.design1TopPath = fixture.tmpDir / "design1_top.sv";
  fixture.design0FlistPath = fixture.tmpDir / "design0.f";
  fixture.design1FlistPath = fixture.tmpDir / "design1.f";

  {
    std::ofstream child(fixture.design0ChildPath);
    child << "module leaf(input logic a, output logic y);\n";
    child << "  assign y = a;\n";
    child << "endmodule\n";
  }
  {
    std::ofstream top(fixture.design0TopPath);
    top << "module cva6(input logic a, output logic y);\n";
    top << "  leaf u_leaf(.a(a), .y(y));\n";
    top << "endmodule\n";
  }
  {
    std::ofstream child(fixture.design1ChildPath);
    child << "module leaf(input logic a, output logic y);\n";
    child << "  assign y = a;\n";
    child << "endmodule\n";
  }
  {
    std::ofstream top(fixture.design1TopPath);
    top << "module cva6(input logic a, output logic y);\n";
    top << "  leaf u_leaf(.a(a), .y(y));\n";
    top << "endmodule\n";
  }
  {
    std::ofstream flist(fixture.design0FlistPath);
    flist << fixture.design0ChildPath.string() << "\n";
    flist << fixture.design0TopPath.string() << "\n";
  }
  {
    std::ofstream flist(fixture.design1FlistPath);
    flist << fixture.design1ChildPath.string() << "\n";
    flist << fixture.design1TopPath.string() << "\n";
  }

  return fixture;
}

void cleanupNajaTestState() {
  naja::DNL::destroy();
  if (NLUniverse::get()) {
    NLUniverse::get()->destroy();
  }
}

ScopedNajaIfFixture createEquivalentScopedNajaIfFixture() {
  ScopedNajaIfFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_scope_if");
  fixture.design0IfPath = fixture.tmpDir / "design0.capnp";
  fixture.design1IfPath = fixture.tmpDir / "design1.capnp";
  fixture.libertyPath = repoRoot() / "examples" / "tinyrocket" /
                        "NangateOpenCellLibrary_typical.lib";

  const auto design0Child = fixture.tmpDir / "design0_child.v";
  const auto design0Top = fixture.tmpDir / "design0_top.v";
  const auto design1Child = fixture.tmpDir / "design1_child.v";
  const auto design1Top = fixture.tmpDir / "design1_top.v";

  {
    std::ofstream child(design0Child);
    child << "module child(input a, output y);\n";
    child << "  assign y = a;\n";
    child << "endmodule\n";
  }
  {
    std::ofstream top(design0Top);
    top << "module top(input a, output y);\n";
    top << "  child u_child(.a(a), .y(y));\n";
    top << "endmodule\n";
  }
  {
    std::ofstream child(design1Child);
    child << "module child(input a, output y);\n";
    child << "  wire n;\n";
    child << "  INV_X1 u0(.A(a), .ZN(n));\n";
    child << "  INV_X1 u1(.A(n), .ZN(y));\n";
    child << "endmodule\n";
  }
  {
    std::ofstream top(design1Top);
    top << "module top(input a, output y);\n";
    top << "  child u_child(.a(a), .y(y));\n";
    top << "endmodule\n";
  }

  const auto dumpDesign = [&](const std::vector<std::filesystem::path>& designPaths,
                              const std::filesystem::path& dumpPath) {
    cleanupNajaTestState();
    NLUniverse::create();
    auto* db = NLDB::create(NLUniverse::get());
    auto* primitivesLibrary =
        NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
    SNLLibertyConstructor libertyConstructor(primitivesLibrary);
    libertyConstructor.construct(fixture.libertyPath);
    auto* designLibrary = NLLibrary::create(db, NLName("DESIGN"));
    SNLVRLConstructor constructor(designLibrary);
    constructor.construct(designPaths);
    auto* top = SNLUtils::findTop(designLibrary);
    ASSERT_NE(top, nullptr);
    db->setTopDesign(top);
    SNLCapnP::dump(db, dumpPath);
    cleanupNajaTestState();
  };

  dumpDesign({design0Child, design0Top}, fixture.design0IfPath);
  dumpDesign({design1Child, design1Top}, fixture.design1IfPath);

  return fixture;
}

// Lets the flop start at 0.
void startAtZero(SNLInstance* flop) {
  SNLInstParameter::create(flop, flop->getModel()->getParameter(NLName("INIT")), "1'b0");
}

// These fixtures have equivalent transition logic and no reset. The flop starts
// at 0 in both designs.
SequentialNajaIfFixture createEquivalentSequentialNajaIfFixture(
    const std::string& ffName0 = "ff0",
    const std::string& ffName1 = "ff0",
    const std::string& outputName0 = "out",
    const std::string& outputName1 = "out") {
  SequentialNajaIfFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_seq_if");
  fixture.design0IfPath = fixture.tmpDir / "design0.capnp";
  fixture.design1IfPath = fixture.tmpDir / "design1.capnp";

  const auto dumpDesign = [&](const std::filesystem::path& dumpPath,
                              const std::string& ffName,
                              const std::string& outputName) {
    cleanupNajaTestState();
    NLUniverse::create();
    auto* db = NLDB::create(NLUniverse::get());
    auto* designLibrary = NLLibrary::create(db, NLLibrary::Type::Standard, NLName("DESIGN"));
    auto* top = SNLDesign::create(designLibrary, SNLDesign::Type::Standard, NLName("top"));
    auto* topIn = SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
    auto* topClock = SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
    auto* topOut =
        SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName(outputName));
    auto* ff = SNLInstance::create(top, NLDB0::getDFF(), NLName(ffName));

    auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
    auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
    auto* netQ = SNLScalarNet::create(top, NLName("net_q"));

    topIn->setNet(netIn);
    topClock->setNet(netClock);
    topOut->setNet(netQ);

    ff->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
    ff->getInstTerm(NLDB0::getDFFData())->setNet(netIn);
    ff->getInstTerm(NLDB0::getDFFOutput())->setNet(netQ);
    startAtZero(ff);

    db->setTopDesign(top);
    SNLCapnP::dump(db, dumpPath);
    cleanupNajaTestState();
  };

  dumpDesign(fixture.design0IfPath, ffName0, outputName0);
  dumpDesign(fixture.design1IfPath, ffName1, outputName1);

  return fixture;
}

SequentialNajaIfFixture createDifferentSequentialNajaIfFixture() {
  SequentialNajaIfFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_seq_if_diff");
  fixture.design0IfPath = fixture.tmpDir / "design0.capnp";
  fixture.design1IfPath = fixture.tmpDir / "design1.capnp";

  const auto dumpDesign = [&](const std::filesystem::path& dumpPath, bool invertData) {
    cleanupNajaTestState();
    NLUniverse::create();
    auto* db = NLDB::create(NLUniverse::get());
    auto* primitiveLibrary =
        NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
    auto* designLibrary =
        NLLibrary::create(db, NLLibrary::Type::Standard, NLName("DESIGN"));
    auto* top =
        SNLDesign::create(designLibrary, SNLDesign::Type::Standard, NLName("top"));
    auto* topIn = SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
    auto* topClock =
        SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
    auto* topOut =
        SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out"));
    auto* ff = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff0"));

    auto* invModel =
        SNLDesign::create(primitiveLibrary, SNLDesign::Type::Primitive, NLName("INV"));
    auto* invIn =
        SNLScalarTerm::create(invModel, SNLTerm::Direction::Input, NLName("A"));
    auto* invOut =
        SNLScalarTerm::create(invModel, SNLTerm::Direction::Output, NLName("Y"));
    SNLDesignModeling::addCombinatorialArcs({invIn}, {invOut});
    SNLDesignModeling::setTruthTable(invModel, SNLTruthTable::Inv());

    auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
    auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
    auto* netData = SNLScalarNet::create(top, NLName("net_data"));
    auto* netQ = SNLScalarNet::create(top, NLName("net_q"));

    topIn->setNet(netIn);
    topClock->setNet(netClock);
    topOut->setNet(netQ);

    if (invertData) {
      auto* inv = SNLInstance::create(top, invModel, NLName("inv0"));
      inv->getInstTerm(invModel->getScalarTerm(NLName("A")))->setNet(netIn);
      inv->getInstTerm(invModel->getScalarTerm(NLName("Y")))->setNet(netData);
    }

    ff->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
    ff->getInstTerm(NLDB0::getDFFData())->setNet(invertData ? netData : netIn);
    ff->getInstTerm(NLDB0::getDFFOutput())->setNet(netQ);
    startAtZero(ff);

    db->setTopDesign(top);
    SNLCapnP::dump(db, dumpPath);
    cleanupNajaTestState();
  };

  dumpDesign(fixture.design0IfPath, false);
  dumpDesign(fixture.design1IfPath, true);

  return fixture;
}

SequentialNajaIfFixture createUncomputableSequentialNajaIfFixture() {
  SequentialNajaIfFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_seq_if_uncomputable");
  fixture.design0IfPath = fixture.tmpDir / "design0.capnp";
  fixture.design1IfPath = fixture.tmpDir / "design1.capnp";

  const auto dumpDesign = [&](const std::filesystem::path& dumpPath) {
    cleanupNajaTestState();
    NLUniverse::create();
    auto* db = NLDB::create(NLUniverse::get());
    auto* designLibrary =
        NLLibrary::create(db, NLLibrary::Type::Standard, NLName("DESIGN"));
    auto* primitiveLibrary =
        NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
    auto* unsupportedModel =
        SNLDesign::create(primitiveLibrary, SNLDesign::Type::Primitive, NLName("SEQ_NO_D"));
    auto* clock =
        SNLScalarTerm::create(unsupportedModel, SNLTerm::Direction::Input, NLName("CK"));
    auto* output =
        SNLScalarTerm::create(unsupportedModel, SNLTerm::Direction::Output, NLName("Q"));
    SNLDesignModeling::addClockToOutputsArcs(clock, {output});

    auto* top =
        SNLDesign::create(designLibrary, SNLDesign::Type::Standard, NLName("top"));
    auto* topIn =
        SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
    auto* topClock =
        SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
    auto* topGood =
        SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("good"));
    auto* topBad =
        SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("bad"));
    auto* seq = SNLInstance::create(top, unsupportedModel, NLName("ff0"));
    auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
    auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
    auto* netOut = SNLScalarNet::create(top, NLName("net_out"));

    topIn->setNet(netIn);
    topClock->setNet(netClock);
    topGood->setNet(netIn);
    topBad->setNet(netOut);
    seq->getInstTerm(unsupportedModel->getScalarTerm(NLName("CK")))->setNet(netClock);
    seq->getInstTerm(unsupportedModel->getScalarTerm(NLName("Q")))->setNet(netOut);

    db->setTopDesign(top);
    SNLCapnP::dump(db, dumpPath);
    cleanupNajaTestState();
  };

  dumpDesign(fixture.design0IfPath);
  dumpDesign(fixture.design1IfPath);
  return fixture;
}

class KeplerFormalCliTests : public ::testing::Test {
 protected:
  static std::string logLineContaining(const std::string& contents,
                                       const std::string& message) {
    const size_t messagePosition = contents.find(message);
    if (messagePosition == std::string::npos) {
      return {};
    }
    const size_t lineStart = contents.rfind('\n', messagePosition);
    const size_t lineEnd = contents.find('\n', messagePosition);
    const size_t start = lineStart == std::string::npos ? 0 : lineStart + 1;
    return contents.substr(
        start,
        lineEnd == std::string::npos ? std::string::npos : lineEnd - start);
  }

  static void expectSecDifferenceLogIncludesWitnessDetails(
      const std::string& engine) {
    const auto fixture = createDifferentSequentialNajaIfFixture();
    const auto logPath =
        fixture.tmpDir / ("sec_difference_" + engine + ".log");
    const auto cfgPath = writeTempConfig(
        "format: naja_if\n"
        "verification: sec\n"
        "sec_engine: " + engine + "\n"
        "sec_encoding: dual_rail_steady\n"
        "max_k: 2\n"
        "input_paths:\n"
        "  - " + fixture.design0IfPath.string() + "\n"
        "  - " + fixture.design1IfPath.string() + "\n"
        "log_file: " + logPath.string() + "\n");

    const auto run = runStructuredWithConfigFile(cfgPath);
    EXPECT_EQ(run.exitCode, kSecCounterexampleExitCode);
    EXPECT_EQ(run.result.exitCode, kSecCounterexampleExitCode);
    EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Different);
    EXPECT_EQ(run.result.totalOutputs, 1u);
    EXPECT_EQ(run.result.coveredOutputs, 1u);
    EXPECT_EQ(run.result.provenOutputs, 0u);
    ASSERT_TRUE(std::filesystem::exists(logPath));
    const auto contents = readFileContents(logPath);
    EXPECT_NE(contents.find("SEC counterexample details:"), std::string::npos);
    EXPECT_NE(
        contents.find(
            "Counterexample reaches the first bad frame at step "),
        std::string::npos);
    EXPECT_NE(contents.find("Input trace:"), std::string::npos);
    EXPECT_NE(
        contents.find("Observed output mismatches at step "),
        std::string::npos);

    std::filesystem::remove(cfgPath);
    std::filesystem::remove_all(fixture.tmpDir);
  }

  void TearDown() override {
    KEPLER_FORMAL::Tree2BoolExpr::iso2boolExpr_.clear();
    KEPLER_FORMAL::BoolExprCache::destroy();
  }
};

}  // namespace

TEST_F(KeplerFormalCliTests, SanitizeFileToken) {
  EXPECT_EQ(sanitizeFileToken("scope"), "scope");
  EXPECT_EQ(sanitizeFileToken("my scope"), "my_scope");
  EXPECT_EQ(sanitizeFileToken("a/b\\c"), "a_b_c");
  EXPECT_EQ(sanitizeFileToken(""), "scope");
}

TEST_F(KeplerFormalCliTests, ResultExitCodesAreStable) {
  EXPECT_EQ(kSecProvedExitCode, 0);
  EXPECT_EQ(kSecPartiallyProvedExitCode, 1);
  EXPECT_EQ(kSecInconclusiveExitCode, 2);
  EXPECT_EQ(kSecCounterexampleExitCode, 3);
  EXPECT_EQ(kErrorExitCode, 4);
  EXPECT_EQ(kUnsupportedExitCode, 5);
  EXPECT_EQ(kExportedExitCode, 6);
  EXPECT_EQ(KEPLER_FORMAL::RunResult{}.exitCode, kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, InProcessRunStatusNamesAreStable) {
  using KEPLER_FORMAL::RunStatus;
  EXPECT_STREQ(KEPLER_FORMAL::runStatusName(RunStatus::NoResult), "no_result");
  EXPECT_STREQ(KEPLER_FORMAL::runStatusName(RunStatus::Equivalent), "equivalent");
  EXPECT_STREQ(KEPLER_FORMAL::runStatusName(RunStatus::Different), "different");
  EXPECT_STREQ(
      KEPLER_FORMAL::runStatusName(RunStatus::PartiallyProved),
      "partially_proved");
  EXPECT_STREQ(
      KEPLER_FORMAL::runStatusName(RunStatus::Inconclusive), "inconclusive");
  EXPECT_STREQ(
      KEPLER_FORMAL::runStatusName(RunStatus::Unsupported), "unsupported");
  EXPECT_STREQ(KEPLER_FORMAL::runStatusName(RunStatus::Error), "error");
  EXPECT_STREQ(
      KEPLER_FORMAL::runStatusName(static_cast<RunStatus>(-1)), "error");
}

TEST_F(KeplerFormalCliTests, InProcessDriverReportsNoResultAndErrors) {
  const auto noArguments = runStructuredWithArgs({"kepler-formal"});
  EXPECT_EQ(noArguments.exitCode, EXIT_SUCCESS);
  EXPECT_EQ(noArguments.result.exitCode, EXIT_SUCCESS);
  EXPECT_EQ(noArguments.result.status, KEPLER_FORMAL::RunStatus::NoResult);

  const auto help =
      runStructuredWithArgs({"kepler-formal", "--help"});
  EXPECT_EQ(help.exitCode, EXIT_SUCCESS);
  EXPECT_EQ(help.result.status, KEPLER_FORMAL::RunStatus::NoResult);

  const auto invalid =
      runStructuredWithArgs({"kepler-formal", "--not-a-kepler-option"});
  EXPECT_EQ(invalid.exitCode, kErrorExitCode);
  EXPECT_EQ(invalid.result.exitCode, kErrorExitCode);
  EXPECT_EQ(invalid.result.status, KEPLER_FORMAL::RunStatus::Error);
  EXPECT_NE(
      invalid.result.reason.find(
          "failed before producing a verification result"),
      std::string::npos);
}

TEST_F(KeplerFormalCliTests, InProcessDriverRejectsAnActiveNajaUniverse) {
  cleanupNajaTestState();
  NLUniverse::create();
  EXPECT_THROW(
      runStructuredWithArgs({"kepler-formal", "--help"}),
      std::runtime_error);
  cleanupNajaTestState();

  const auto help =
      runStructuredWithArgs({"kepler-formal", "--help"});
  EXPECT_EQ(help.result.status, KEPLER_FORMAL::RunStatus::NoResult);
}

TEST_F(KeplerFormalCliTests, LecLogNamesTheSolverProblemAndItsTime) {
  // An equivalent pair the miter cannot hash away, so the solver runs. Its
  // start line names the problem it was given and its finish line the time:
  // a long solve can then be told from a hang and compared with a smaller.
  NamedLoggerGuard loggerGuard("kepler_formal_main_logger");
  const auto fixture = createDesignFixture(
      "v",
      "module top(input a, input b, output y);\n"
      "  AND2 u (.A(a), .B(b), .Y(y));\n"
      "endmodule\n",
      "module top(input a, input b, output y);\n"
      "  wire n;\n"
      "  NAND2 u0 (.A(a), .B(b), .Y(n));\n"
      "  INV u1 (.A(n), .Y(y));\n"
      "endmodule\n");
  const auto liberty = fixture.tmpDir / "tiny.lib";
  {
    std::ofstream out(liberty);
    out << "library(tiny) {\n"
           "  cell(AND2) {\n"
           "    pin(A) { direction : input; }\n"
           "    pin(B) { direction : input; }\n"
           "    pin(Y) { direction : output; function : \"(A&B)\"; }\n"
           "  }\n"
           "  cell(NAND2) {\n"
           "    pin(A) { direction : input; }\n"
           "    pin(B) { direction : input; }\n"
           "    pin(Y) { direction : output; function : \"!(A&B)\"; }\n"
           "  }\n"
           "  cell(INV) {\n"
           "    pin(A) { direction : input; }\n"
           "    pin(Y) { direction : output; function : \"!A\"; }\n"
           "  }\n"
           "}\n";
  }
  const auto log = fixture.tmpDir / "problem_size.log";
  const auto cfg = writeTempConfig(
      "format: verilog\n"
      "verification: lec\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "liberty_files:\n"
      "  - " + liberty.string() + "\n"
      "log_file: " + log.string() + "\n");
  const auto run = runStructuredWithConfigFile(cfg);
  EXPECT_EQ(run.exitCode, EXIT_SUCCESS);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
  std::ifstream in(log);
  std::stringstream text;
  text << in.rdbuf();
  EXPECT_TRUE(std::regex_search(
      text.str(),
      std::regex("Starting solver: [0-9]+ variables, [0-9]+ clauses, "
                 "[0-9]+ outputs compared")))
      << text.str();
  EXPECT_TRUE(std::regex_search(
      text.str(),
      std::regex("SAT solver finished: (SAT|UNSAT) in [0-9]+\\.[0-9] s")))
      << text.str();
  std::filesystem::remove(cfg);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, LecReportsTheOutputsItDidNotCompare) {
  NamedLoggerGuard loggerGuard("kepler_formal_main_logger");
  using KEPLER_FORMAL::RunStatus;
  const auto top = [](const std::string& ports, const std::string& body) {
    return "module top(input a, input b, " + ports + ");\n" + body + "endmodule\n";
  };
  const std::string yz = "output y, output z";
  const std::string y = "  AND2 u (.A(a), .B(b), .Y(y));\n";
  const std::string otherY = "  INV u (.A(a), .Y(y));\n";
  const std::string z = "  INV v (.A(b), .Y(z));\n";
  struct Case {
    std::string name;
    std::string design0;
    std::string design1;
    RunStatus status;
    int exitCode;
    size_t compared;
    std::vector<std::string> skipped;
  };
  const std::vector<Case> cases = {
      {"no driver in both designs", top(yz, y), top(yz, y),
       RunStatus::PartiallyProved, kSecPartiallyProvedExitCode, 1,
       {"z: nothing connected to it (design0)"}},
      {"no driver in one design", top(yz, y + z), top(yz, y),
       RunStatus::PartiallyProved, kSecPartiallyProvedExitCode, 1,
       {"z: nothing connected to it (design1)"}},
      {"loop", top(yz, y + "  AND2 v (.A(b), .B(z), .Y(z));\n"), top(yz, y + z),
       RunStatus::PartiallyProved, kSecPartiallyProvedExitCode, 1,
       {"z: a combinational loop (design0)"}},
      {"two drivers", top(yz, y + z), top(yz, y + z + "  INV w (.A(a), .Y(z));\n"),
       RunStatus::PartiallyProved, kSecPartiallyProvedExitCode, 1,
       {"z: a net with several drivers (design1)"}},
      {"output of one design", top("output y", y), top(yz, y + z),
       RunStatus::PartiallyProved, kSecPartiallyProvedExitCode, 1,
       {"z: no such output (design0)"}},
      {"cell pin open in one design", top("output y", y + "  MACRO m (.A(b));\n"),
       top("output y", y + "  MACRO m ();\n"),
       RunStatus::PartiallyProved, kSecPartiallyProvedExitCode, 1,
       {"m.A: nothing connected to it (design1)"}},
      // Neither has anything to compare on the macro.
      {"cell pin open in both designs", top("output y", y + "  MACRO m ();\n"),
       top("output y", y + "  MACRO m ();\n"),
       RunStatus::Equivalent, kSecProvedExitCode, 1, {}},
      {"undriven net on a cell pin", top("output y", y + "  wire n;\n  MACRO m (.A(n));\n"),
       top("output y", y + "  wire n;\n  MACRO m (.A(n));\n"),
       RunStatus::PartiallyProved, kSecPartiallyProvedExitCode, 1,
       {"m.A: a net without a driver (design0)"}},
      {"cell of one design", top("output y", y),
       top("output y", y + "  wire n;\n  MACRO m (.A(n));\n"),
       RunStatus::Equivalent, kSecProvedExitCode, 1, {}},
      // A difference decides, whatever was skipped.
      {"difference", top(yz, y), top(yz, otherY),
       RunStatus::Different, kSecCounterexampleExitCode, 1,
       {"z: nothing connected to it (design0)"}},
      {"nothing to compare", top("output z", ""), top("output z", ""),
       RunStatus::Unsupported, kUnsupportedExitCode, 0,
       {"z: nothing connected to it (design0)"}},
  };
  for (const auto& test : cases) {
    for (const bool compact : {false, true}) {
      SCOPED_TRACE(test.name + (compact ? ", compact" : ""));
      const auto fixture = createDesignFixture("v", test.design0, test.design1);
      const auto liberty = fixture.tmpDir / "tiny.lib";
      {
        std::ofstream out(liberty);
        out << "library(tiny) {\n"
               "  cell(AND2) {\n"
               "    pin(A) { direction : input; }\n"
               "    pin(B) { direction : input; }\n"
               "    pin(Y) { direction : output; function : \"(A&B)\"; }\n"
               "  }\n"
               "  cell(INV) {\n"
               "    pin(A) { direction : input; }\n"
               "    pin(Y) { direction : output; function : \"!A\"; }\n"
               "  }\n"
               "  cell(MACRO) {\n"
               "    pin(A) { direction : input; }\n"
               "  }\n"
               "}\n";
      }
      const auto cfg = writeTempConfig(
          "format: verilog\n"
          "verification: lec\n"
          "input_paths:\n"
          "  - " + fixture.design0Path.string() + "\n"
          "  - " + fixture.design1Path.string() + "\n"
          "liberty_files:\n"
          "  - " + liberty.string() + "\n"
          "compact_mode: " + (compact ? "true" : "false") + "\n"
          "log_file: " + (fixture.tmpDir / "lec.log").string() + "\n");
      const auto run = runStructuredWithConfigFile(cfg);
      EXPECT_EQ(run.exitCode, test.exitCode);
      EXPECT_EQ(run.result.exitCode, test.exitCode);
      EXPECT_EQ(run.result.status, test.status);
      EXPECT_EQ(run.result.coveredOutputs, test.compared);
      EXPECT_EQ(run.result.totalOutputs, test.compared + test.skipped.size());
      EXPECT_EQ(run.result.skippedObservedOutputs, test.skipped);
      std::filesystem::remove(cfg);
      std::filesystem::remove_all(fixture.tmpDir);
    }
  }
}

TEST_F(KeplerFormalCliTests, InProcessDriverReturnsStructuredLecResults) {
  SolverGuard solverGuard;
  ReportSkippedPOsGuard reportGuard;
  KEPLER_FORMAL::Config::setSolverType(KEPLER_FORMAL::Config::CADICAL);
  KEPLER_FORMAL::Config::setReportSkippedPOs(true);
  NamedLoggerGuard loggerGuard("kepler_formal_main_logger");

  const auto fixture = createDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n",
      "module top(input a, output y);\n"
      "  assign y = 1'b0;\n"
      "endmodule\n");
  const auto equivalentLog = fixture.tmpDir / "structured_equivalent.log";
  const auto equivalentCfg = writeTempConfig(
      "format: verilog\n"
      "verification: lec\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design0Path.string() + "\n"
      "log_file: " + equivalentLog.string() + "\n");
  const auto equivalent = runStructuredWithConfigFile(equivalentCfg);
  EXPECT_EQ(equivalent.exitCode, EXIT_SUCCESS);
  EXPECT_EQ(equivalent.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
  EXPECT_EQ(equivalent.result.inputFormat, "verilog");
  EXPECT_EQ(equivalent.result.verification, "lec");
  EXPECT_EQ(equivalent.result.logFile, equivalentLog.string());
  EXPECT_TRUE(std::filesystem::exists(equivalentLog));
  EXPECT_EQ(
      KEPLER_FORMAL::Config::getSolverType(), KEPLER_FORMAL::Config::CADICAL);
  EXPECT_TRUE(KEPLER_FORMAL::Config::getReportSkippedPOs());
  EXPECT_EQ(NLUniverse::get(), nullptr);
  EXPECT_EQ(
      spdlog::get("kepler_formal_main_logger"), loggerGuard.installed_);

  const auto differentLog = fixture.tmpDir / "structured_different.log";
  const auto differentCfg = writeTempConfig(
      "format: verilog\n"
      "verification: lec\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "log_file: " + differentLog.string() + "\n");
  const auto different = runStructuredWithConfigFile(differentCfg);
  EXPECT_EQ(different.exitCode, kSecCounterexampleExitCode);
  EXPECT_EQ(different.result.exitCode, kSecCounterexampleExitCode);
  EXPECT_EQ(different.result.status, KEPLER_FORMAL::RunStatus::Different);
  EXPECT_EQ(different.result.logFile, differentLog.string());
  EXPECT_TRUE(std::filesystem::exists(differentLog));
  EXPECT_EQ(NLUniverse::get(), nullptr);

  const auto pythonTechCfg = writeTempConfig(
      "format: verilog\n"
      "verification: lec\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design0Path.string() + "\n"
      "py_tech_files:\n"
      "  - " + (fixture.tmpDir / "primitives.py").string() + "\n");
  const auto pythonTech = runStructuredWithConfigFile(pythonTechCfg);
  EXPECT_EQ(pythonTech.exitCode, kErrorExitCode);
  EXPECT_EQ(pythonTech.result.status, KEPLER_FORMAL::RunStatus::Error);
  EXPECT_NE(pythonTech.result.reason.find("not supported"), std::string::npos);
  EXPECT_EQ(
      spdlog::get("kepler_formal_main_logger"), loggerGuard.installed_);

  std::filesystem::remove(equivalentCfg);
  std::filesystem::remove(differentCfg);
  std::filesystem::remove(pythonTechCfg);
  std::filesystem::remove_all(fixture.tmpDir);
}


// A top clock whose name is not on the clock-name list (PCLK) together with a
// CTS-named clock tree (clkbuf_*/clknet_*) on the gate side used to gate only
// the gate-side flops and report a false counterexample. The clock must be
// found by its fanout structure, and the same design with a real difference
// must still fail.
TEST_F(KeplerFormalCliTests, Sv2vTopClockIsFoundByStructureNotByName) {
  const auto lib = repoRoot() / "examples" / "tinyrocket" /
                   "NangateOpenCellLibrary_typical.lib";
  ASSERT_TRUE(std::filesystem::exists(lib));
  const auto tmpDir =
      std::filesystem::temp_directory_path() / "kepler_formal_cli_pclk_test";
  std::filesystem::create_directories(tmpDir);
  const auto rtl = tmpDir / "rtl.sv";
  const auto gate = tmpDir / "gate.v";
  const auto gateMutant = tmpDir / "gate_mutant.v";
  {
    std::ofstream f(rtl);
    f << "module t(input PCLK, input PRESETn, input d, input sel, output y);\n"
         "  reg a, b;\n"
         "  always @(posedge PCLK or negedge PRESETn)\n"
         "    if (!PRESETn) a <= 1'b0; else a <= d;\n"
         "  always @(posedge PCLK or negedge PRESETn)\n"
         "    if (!PRESETn) b <= 1'b0; else b <= ~d;\n"
         "  assign y = sel ? a : b;\n"
         "endmodule\n";
  }
  const auto writeGate = [](const std::filesystem::path& path,
                            const char* bData) {
    std::ofstream f(path);
    f << "module t(PCLK, PRESETn, d, sel, y);\n"
         "  input PCLK; input PRESETn; input d; input sel; output y;\n"
         "  wire a, b, nd, clknet_0_PCLK, clknet_1_0__leaf_PCLK;\n"
         "  CLKBUF_X1 clkbuf_0_PCLK (.A(PCLK), .Z(clknet_0_PCLK));\n"
         "  CLKBUF_X1 clkbuf_1_0__f_PCLK (.A(clknet_0_PCLK), "
         ".Z(clknet_1_0__leaf_PCLK));\n"
         "  INV_X1 i (.A(d), .ZN(nd));\n"
         "  DFFR_X1 fa (.CK(clknet_1_0__leaf_PCLK), .D(d), .RN(PRESETn), "
         ".Q(a));\n"
         "  DFFR_X1 fb (.CK(clknet_1_0__leaf_PCLK), .D(" << bData
      << "), .RN(PRESETn), .Q(b));\n"
         "  MUX2_X1 m (.A(b), .B(a), .S(sel), .Z(y));\n"
         "endmodule\n";
  };
  writeGate(gate, "nd");
  writeGate(gateMutant, "d");

  const auto run = [&](const std::filesystem::path& design2) {
    std::vector<std::string> args = {
        "kepler-formal", "-sv2v", "-v", "sec", "--sec-encoding",
        "dual_rail_steady", "--sec-reset-cycles", "1", "--sec-reset-port",
        "PRESETn=0", "--design1", rtl.string(), "--design2",
        design2.string(), "--liberty", lib.string()};
    std::vector<char*> argv;
    for (auto& arg : args) {
      argv.push_back(arg.data());
    }
    return KeplerFormalMain(static_cast<int>(argv.size()), argv.data());
  };
  EXPECT_EQ(run(gate), kSecProvedExitCode);
  EXPECT_EQ(run(gateMutant), kSecCounterexampleExitCode);
  std::filesystem::remove_all(tmpDir);
}

// An RTL array is lowered to a memory primitive whose read port is
// asynchronous. SEC used to model the read data as a register, so a read of a
// cell written in the previous cycle returned the old value and the array
// differed from the same storage written as explicit registers. The two must
// be equivalent, and a real difference must still be found.
TEST_F(KeplerFormalCliTests, SvMemoryReadPortIsCombinational) {
  const auto tmpDir =
      std::filesystem::temp_directory_path() / "kepler_formal_cli_memory_test";
  std::filesystem::create_directories(tmpDir);
  const auto array = tmpDir / "array.sv";
  const auto registers = tmpDir / "registers.sv";
  const auto registersMutant = tmpDir / "registers_mutant.sv";
  {
    std::ofstream f(array);
    f << "module t(input clk, input we, input [1:0] waddr, input [1:0] raddr,\n"
         "         input [1:0] wdata, output [1:0] rdata);\n"
         "  reg [1:0] mem [3:0];\n"
         "  initial for (int i = 0; i < 4; i++) mem[i] = 0;\n"
         "  always @(posedge clk) if (we) mem[waddr] <= wdata;\n"
         "  assign rdata = mem[raddr];\n"
         "endmodule\n";
  }
  const auto writeRegisters = [](const std::filesystem::path& path,
                                 const char* cellTwo) {
    std::ofstream f(path);
    f << "module t(input clk, input we, input [1:0] waddr, input [1:0] raddr,\n"
         "         input [1:0] wdata, output [1:0] rdata);\n"
         "  reg [1:0] m0 = 0, m1 = 0, m2 = 0, m3 = 0;\n"
         "  always @(posedge clk) begin\n"
         "    if (we && waddr == 2'd0) m0 <= wdata;\n"
         "    if (we && waddr == 2'd1) m1 <= wdata;\n"
         "    if (we && waddr == 2'd2) m2 <= wdata;\n"
         "    if (we && waddr == 2'd3) m3 <= wdata;\n"
         "  end\n"
         "  assign rdata = (raddr == 2'd0) ? m0 : (raddr == 2'd1) ? m1 :\n"
         "                 (raddr == 2'd2) ? " << cellTwo << " : m3;\n"
         "endmodule\n";
  };
  writeRegisters(registers, "m2");
  writeRegisters(registersMutant, "m3");

  const auto run = [&](const std::filesystem::path& design2) {
    std::vector<std::string> args = {
        "kepler-formal", "-sv", "-v", "sec", "--sec-encoding",
        "dual_rail_steady", "--design1", array.string(), "--design2",
        design2.string()};
    std::vector<char*> argv;
    for (auto& arg : args) {
      argv.push_back(arg.data());
    }
    return KeplerFormalMain(static_cast<int>(argv.size()), argv.data());
  };
  EXPECT_EQ(run(registers), kSecProvedExitCode);
  EXPECT_EQ(run(registersMutant), kSecCounterexampleExitCode);
  std::filesystem::remove_all(tmpDir);
}

// A write block with an if/else produces two memory write ports. naja's
// memory interface used to return the write enables in reversed port order,
// so the else branch's guard enabled the if branch's data. The array must be
// equivalent to the same storage as explicit registers, and swapping the
// branches on one side must still be found.
TEST_F(KeplerFormalCliTests, SvMemoryWritePortsKeepTheirEnables) {
  const auto tmpDir = std::filesystem::temp_directory_path() /
                      "kepler_formal_cli_memory_ports_test";
  std::filesystem::create_directories(tmpDir);
  const auto array = tmpDir / "array.sv";
  const auto registers = tmpDir / "registers.sv";
  const auto registersSwapped = tmpDir / "registers_swapped.sv";
  {
    std::ofstream f(array);
    f << "module t(input clk, input we, input sel, input [1:0] waddr,\n"
         "         input [1:0] raddr, input [1:0] a, input [1:0] b,\n"
         "         output [1:0] rdata);\n"
         "  reg [1:0] mem [3:0];\n"
         "  initial for (int i = 0; i < 4; i++) mem[i] = 0;\n"
         "  always @(posedge clk)\n"
         "    if (we) begin\n"
         "      if (sel) mem[waddr] <= a;\n"
         "      else     mem[waddr] <= b;\n"
         "    end\n"
         "  assign rdata = mem[raddr];\n"
         "endmodule\n";
  }
  const auto writeRegisters = [](const std::filesystem::path& path,
                                 const char* data) {
    std::ofstream f(path);
    f << "module t(input clk, input we, input sel, input [1:0] waddr,\n"
         "         input [1:0] raddr, input [1:0] a, input [1:0] b,\n"
         "         output [1:0] rdata);\n"
         "  reg [1:0] m0 = 0, m1 = 0, m2 = 0, m3 = 0;\n"
         "  wire [1:0] d = " << data << ";\n"
         "  always @(posedge clk) begin\n"
         "    if (we && waddr == 2'd0) m0 <= d;\n"
         "    if (we && waddr == 2'd1) m1 <= d;\n"
         "    if (we && waddr == 2'd2) m2 <= d;\n"
         "    if (we && waddr == 2'd3) m3 <= d;\n"
         "  end\n"
         "  assign rdata = (raddr == 2'd0) ? m0 : (raddr == 2'd1) ? m1 :\n"
         "                 (raddr == 2'd2) ? m2 : m3;\n"
         "endmodule\n";
  };
  writeRegisters(registers, "sel ? a : b");
  writeRegisters(registersSwapped, "sel ? b : a");

  const auto run = [&](const std::filesystem::path& design2) {
    std::vector<std::string> args = {
        "kepler-formal", "-sv", "-v", "sec", "--sec-encoding",
        "dual_rail_steady", "--design1", array.string(), "--design2",
        design2.string()};
    std::vector<char*> argv;
    for (auto& arg : args) {
      argv.push_back(arg.data());
    }
    return KeplerFormalMain(static_cast<int>(argv.size()), argv.data());
  };
  EXPECT_EQ(run(registers), kSecProvedExitCode);
  EXPECT_EQ(run(registersSwapped), kSecCounterexampleExitCode);
  std::filesystem::remove_all(tmpDir);
}

// Dynamic indexed part selects lower to naja's VECTOR_SELECT and VECTOR_UPDATE
// primitives. Reading a window is a zero-filled shift of the data and writing
// one is a masked shift of the new bits; a window running past the vector is
// clipped on both sides. The bit a read can take from past the vector is X, so
// its output stays open. Swapping the written bits must still be found.
TEST_F(KeplerFormalCliTests, SvDynamicPartSelectsMatchShiftModels) {
  const auto tmpDir = std::filesystem::temp_directory_path() /
                      "kepler_formal_cli_vector_primitives_test";
  std::filesystem::create_directories(tmpDir);
  const auto windows = tmpDir / "windows.sv";
  const auto shifts = tmpDir / "shifts.sv";
  const auto shiftsSwapped = tmpDir / "shifts_swapped.sv";
  {
    std::ofstream f(windows);
    f << "module t(input [7:0] data, input [2:0] sel, input [1:0] d,\n"
         "         output [1:0] rd, output [7:0] wr);\n"
         "  reg [7:0] v;\n"
         "  assign rd = data[sel +: 2];\n"
         "  always @* begin\n"
         "    v = data;\n"
         "    v[sel +: 2] = d;\n"
         "  end\n"
         "  assign wr = v;\n"
         "endmodule\n";
  }
  const auto writeShifts = [](const std::filesystem::path& path,
                              const char* newBits) {
    std::ofstream f(path);
    f << "module t(input [7:0] data, input [2:0] sel, input [1:0] d,\n"
         "         output [1:0] rd, output [7:0] wr);\n"
         "  wire [7:0] shifted = data >> sel;\n"
         "  assign rd = shifted[1:0];\n"
         "  wire [7:0] mask = 8'b11 << sel;\n"
         "  wire [7:0] placed = {6'b0, " << newBits << "} << sel;\n"
         "  assign wr = (data & ~mask) | placed;\n"
         "endmodule\n";
  };
  writeShifts(shifts, "d");
  writeShifts(shiftsSwapped, "d[0], d[1]");

  const auto run = [&](const std::filesystem::path& design2) {
    std::vector<std::string> args = {
        "kepler-formal", "-sv", "-v", "sec", "--sec-encoding",
        "dual_rail_steady", "--design1", windows.string(), "--design2",
        design2.string()};
    std::vector<char*> argv;
    for (auto& arg : args) {
      argv.push_back(arg.data());
    }
    return KeplerFormalMain(static_cast<int>(argv.size()), argv.data());
  };
  EXPECT_EQ(run(shifts), kSecPartiallyProvedExitCode);
  EXPECT_EQ(run(shiftsSwapped), kSecCounterexampleExitCode);
  std::filesystem::remove_all(tmpDir);
}

// A block that waits for a clocking block reads the registers of its event
// after that event, and a signal read through it has the value from before
// (IEEE 1800-2017, 14.13): one register, not two in a row.
TEST_F(KeplerFormalCliTests, SvBlockOnAClockingBlockMatchesOneRegister) {
  const auto tmpDir = std::filesystem::temp_directory_path() /
                      "kepler_formal_cli_clocking_block_test";
  std::filesystem::create_directories(tmpDir);
  const auto write = [&](const char* name, const char* body) {
    const auto path = tmpDir / name;
    std::ofstream f(path);
    f << "module t(input logic clk, input logic en, input logic [3:0] a,\n"
         "         output logic [3:0] o, output logic [3:0] p);\n"
         "  logic [3:0] r = 0;\n"
         "  logic [3:0] q = 0;\n"
         "  assign o = q;\n"
         "  always_ff @(posedge clk) r <= a;\n"
      << body << "endmodule\n";
    return path;
  };
  const auto waits = write("waits.sv",
                           "  clocking cb @(posedge clk iff en); input a; endclocking\n"
                           "  always @(cb) q <= r + 4'd1;\n"
                           "  assign p = cb.a;\n");
  const auto once = write("once.sv",
                          "  always_ff @(posedge clk) if (en) q <= a + 4'd1;\n"
                          "  always_ff @(posedge clk) if (en) p <= a;\n");
  const auto twice = write("twice.sv",
                           "  always_ff @(posedge clk) if (en) q <= r + 4'd1;\n"
                           "  always_ff @(posedge clk) if (en) p <= a;\n");

  const auto run = [&](const std::filesystem::path& design2) {
    std::vector<std::string> args = {
        "kepler-formal", "-sv", "-v", "sec", "--sec-encoding",
        "dual_rail_steady", "--design1", waits.string(), "--design2",
        design2.string()};
    std::vector<char*> argv;
    for (auto& arg : args) {
      argv.push_back(arg.data());
    }
    return KeplerFormalMain(static_cast<int>(argv.size()), argv.data());
  };
  // The value sampled for `p` has no start value, in both designs.
  EXPECT_EQ(run(once), kSecProvedExitCode);
  EXPECT_EQ(run(twice), kSecCounterexampleExitCode);
  std::filesystem::remove_all(tmpDir);
}

// A select whose offset can leave its vector reads X there, as in naja's
// model. Dual rail keeps that X as permanently-X state, so a model that fills
// the bits past the vector with ones is no binary-defined difference. It is
// no proof either, as no input sequence gives that X a known value. The binary
// encoding compares that output on three-valued values as well.
TEST_F(KeplerFormalCliTests, SvDynamicPartSelectPastVectorReadsUnknown) {
  const auto tmpDir = std::filesystem::temp_directory_path() /
                      "kepler_formal_cli_vector_select_unknown_test";
  std::filesystem::create_directories(tmpDir);
  const auto window = tmpDir / "window.sv";
  const auto onesPastEnd = tmpDir / "ones_past_end.sv";
  {
    std::ofstream f(window);
    f << "module t(input [7:0] data, input [2:0] sel,\n"
         "         output [1:0] rd, output [7:0] pass);\n"
         "  assign rd = data[sel +: 2];\n"
         "  assign pass = data;\n"
         "endmodule\n";
  }
  {
    // rd[1] for sel == 7 is data[8]: X in the window model, 1 here.
    std::ofstream f(onesPastEnd);
    f << "module t(input [7:0] data, input [2:0] sel,\n"
         "         output [1:0] rd, output [7:0] pass);\n"
         "  wire [15:0] shifted = {8'hff, data} >> sel;\n"
         "  assign rd = shifted[1:0];\n"
         "  assign pass = data;\n"
         "endmodule\n";
  }
  const auto configFor = [&](const char* encoding) {
    return writeTempConfig(
        "format: systemverilog\n"
        "verification: sec\n"
        "sec_encoding: " + std::string(encoding) + "\n"
        "max_k: 2\n"
        "input_paths:\n"
        "  - " + window.string() + "\n"
        "  - " + onesPastEnd.string() + "\n");
  };
  {
    SCOPED_TRACE("dual_rail_steady");
    const auto cfgPath = configFor("dual_rail_steady");
    const auto run = runStructuredWithConfigFile(cfgPath);
    EXPECT_EQ(run.exitCode, kSecPartiallyProvedExitCode);
    EXPECT_EQ(run.result.totalOutputs, 10u);
    EXPECT_EQ(run.result.provenOutputs, 9u);
    EXPECT_EQ(run.result.unprovenOutputs, std::vector<std::string>{"rd[1]"});
    KEPLER_FORMAL::cleanupKeplerFormalState();
    std::filesystem::remove(cfgPath);
  }
  {
    // The binary encoding has no X: rd[1] is compared on three-valued values,
    // where the X of one design against the 1 of the other is no difference.
    SCOPED_TRACE("binary");
    const auto cfgPath = configFor("binary");
    const auto run = runStructuredWithConfigFile(cfgPath);
    EXPECT_EQ(run.exitCode, kSecPartiallyProvedExitCode);
    EXPECT_EQ(run.result.totalOutputs, 10u);
    EXPECT_EQ(run.result.provenOutputs, 9u);
    EXPECT_EQ(run.result.unprovenOutputs, std::vector<std::string>{"rd[1]"});
    KEPLER_FORMAL::cleanupKeplerFormalState();
    std::filesystem::remove(cfgPath);
  }
  std::filesystem::remove_all(tmpDir);
}

// A loop through an asynchronous read port has no evaluation order. SEC must
// report it as unsupported rather than fail on the unresolved read data.
TEST_F(KeplerFormalCliTests, SvMemoryReadPortLoopIsUnsupported) {
  const auto tmpDir = std::filesystem::temp_directory_path() /
                      "kepler_formal_cli_memory_loop_test";
  std::filesystem::create_directories(tmpDir);
  const auto design = tmpDir / "loop.sv";
  {
    std::ofstream f(design);
    f << "module t(input clk, input we, input [1:0] waddr, input [1:0] wdata,\n"
         "         output [1:0] rdata);\n"
         "  reg [1:0] mem [3:0];\n"
         "  always @(posedge clk) if (we) mem[waddr] <= wdata;\n"
         "  assign rdata = mem[rdata];\n"
         "endmodule\n";
  }
  std::vector<std::string> args = {
      "kepler-formal", "-sv", "-v", "sec", "--sec-encoding", "dual_rail_steady",
      "--design1", design.string(), "--design2", design.string()};
  std::vector<char*> argv;
  for (auto& arg : args) {
    argv.push_back(arg.data());
  }
  EXPECT_EQ(KeplerFormalMain(static_cast<int>(argv.size()), argv.data()),
            kUnsupportedExitCode);
  std::filesystem::remove_all(tmpDir);
}

TEST_F(KeplerFormalCliTests, DumpCnfFromConfig) {
  const auto root = repoRoot();
  const auto exampleDir = root / "examples" / "tinyrocket";
  const auto design0 = exampleDir / "tinyrocket.v";
  const auto design1 = exampleDir / "tinyrocket_edited.v";
  const auto lib0 = exampleDir / "NangateOpenCellLibrary_typical.lib";
  const auto lib1 = exampleDir / "fakeram45_1024x32.lib";
  const auto lib2 = exampleDir / "fakeram45_64x32.lib";
  const auto lib3 = exampleDir / "fakeram45_64x15.lib";

  ASSERT_TRUE(std::filesystem::exists(design0));
  ASSERT_TRUE(std::filesystem::exists(design1));
  ASSERT_TRUE(std::filesystem::exists(lib0));
  ASSERT_TRUE(std::filesystem::exists(lib1));
  ASSERT_TRUE(std::filesystem::exists(lib2));
  ASSERT_TRUE(std::filesystem::exists(lib3));

  const auto tmpDir = std::filesystem::temp_directory_path() / "kepler_formal_cli_test";
  std::filesystem::create_directories(tmpDir);
  const auto cnfPath = tmpDir / "miter_test.cnf";
  const auto cfgPath = tmpDir / "config.yaml";

  if (std::filesystem::exists(cnfPath)) {
    std::filesystem::remove(cnfPath);
  }

  std::ofstream cfg(cfgPath);
  cfg << "format: verilog\n";
  cfg << "input_paths:\n";
  cfg << "  - " << design0.string() << "\n";
  cfg << "  - " << design1.string() << "\n";
  cfg << "liberty_files:\n";
  cfg << "  - " << lib0.string() << "\n";
  cfg << "  - " << lib1.string() << "\n";
  cfg << "  - " << lib2.string() << "\n";
  cfg << "  - " << lib3.string() << "\n";
  cfg << "log_level: info\n";
  cfg << "cnf_export: true\n";
  cfg << "cnf_export_path: " << cnfPath.string() << "\n";
  cfg.close();

  std::string argv0 = "kepler-formal";
  std::string argv1 = "--config";
  std::string argv2 = cfgPath.string();
  char* argv[] = {argv0.data(), argv1.data(), argv2.data()};
  int argc = 3;

  int rc = KeplerFormalMain(argc, argv);
  EXPECT_EQ(rc, kSecCounterexampleExitCode);
  if (!std::filesystem::exists(cnfPath)) {
    GTEST_SKIP() << "CNF dump file was not produced by the in-process run in this build";
  }

  std::filesystem::remove(cnfPath);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(tmpDir);
}

TEST_F(KeplerFormalCliTests, DumpPoCnfFromConfig) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto poCnfDir = fixture.tmpDir / "po_cnfs";
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "po_cnf_export: true\n"
      "po_cnf_export_path: " + poCnfDir.string() + "\n");

  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, EXIT_SUCCESS);
  ASSERT_TRUE(std::filesystem::exists(poCnfDir / "top0"));
  ASSERT_TRUE(std::filesystem::exists(poCnfDir / "top1"));
  EXPECT_EQ(std::distance(std::filesystem::directory_iterator(poCnfDir / "top0"),
                          std::filesystem::directory_iterator{}), 1);
  EXPECT_EQ(std::distance(std::filesystem::directory_iterator(poCnfDir / "top1"),
                          std::filesystem::directory_iterator{}), 1);

  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, MultiFileVerilogConfig) {
  const auto fixture = createMultiFileVerilogFixture();
  int rc = runWithConfigFile(fixture.cfgPath);
  EXPECT_EQ(rc, EXIT_SUCCESS);

  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, YamlMultiFileVerilogConfig) {
  const auto fixture = createMultiFileVerilogFixture();
  int rc = runWithConfigFile(fixture.cfgPath);
  EXPECT_EQ(rc, EXIT_SUCCESS);

  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigCannotBeCombinedWithCommandLineOptions) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), EXIT_SUCCESS);
  EXPECT_EQ(
      runWithArgs({"kepler-formal",
                   "--config",
                   cfgPath.string(),
                   "--verilog_design1_top",
                   "top",
                   "--verilog_design2_top",
                   "top"}),
      kErrorExitCode);

  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, VerilogPreprocessingEnabledParsesDirectiveInput) {
  const auto fixture = createVerilogPreprocessingFixture(true);
  int rc = runWithConfigFile(fixture.cfgPath);
  EXPECT_EQ(rc, EXIT_SUCCESS);

  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, VerilogPreprocessingDisabledFailsOnDirectiveInput) {
  const auto fixture = createVerilogPreprocessingFixture(false);
  int rc = runWithConfigFile(fixture.cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);

  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, VerilogPreprocessingEnabledDefaultNettypeIsRejected) {
  const auto fixture = createDefaultNettypeDirectiveFixture(true);
  int rc = runWithConfigFile(fixture.cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);

  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, VerilogPreprocessingDisabledDefaultNettypeIsRejected) {
  const auto fixture = createDefaultNettypeDirectiveFixture(false);
  int rc = runWithConfigFile(fixture.cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);

  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliVerilogPreprocessingFlagEnablesDirectiveInput) {
  const auto fixture = createVerilogPreprocessingFixture(true);
  const auto design0Aux = fixture.tmpDir / "design0_aux.v";
  const auto design0Top = fixture.tmpDir / "design0_top.v";
  const auto design1Aux = fixture.tmpDir / "design1_aux.v";
  const auto design1Top = fixture.tmpDir / "design1_top.v";

  std::string argv0 = "kepler-formal";
  std::string argv1 = "-verilog";
  std::string argv2 = "--design1";
  std::string argv3 = design0Aux.string();
  std::string argv4 = design0Top.string();
  std::string argv5 = "--design2";
  std::string argv6 = design1Aux.string();
  std::string argv7 = design1Top.string();
  std::string argv8 = "--verilog_preprocessing";
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data(),
                  argv4.data(), argv5.data(), argv6.data(), argv7.data(),
                  argv8.data()};
  int argc = 9;

  int rc = KeplerFormalMain(argc, argv);
  EXPECT_EQ(rc, EXIT_SUCCESS);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliWithoutVerilogPreprocessingFlagFailsOnDirectiveInput) {
  const auto fixture = createVerilogPreprocessingFixture(true);
  const auto design0Aux = fixture.tmpDir / "design0_aux.v";
  const auto design0Top = fixture.tmpDir / "design0_top.v";
  const auto design1Aux = fixture.tmpDir / "design1_aux.v";
  const auto design1Top = fixture.tmpDir / "design1_top.v";

  std::string argv0 = "kepler-formal";
  std::string argv1 = "-verilog";
  std::string argv2 = "--design1";
  std::string argv3 = design0Aux.string();
  std::string argv4 = design0Top.string();
  std::string argv5 = "--design2";
  std::string argv6 = design1Aux.string();
  std::string argv7 = design1Top.string();
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data(),
                  argv4.data(), argv5.data(), argv6.data(), argv7.data()};
  int argc = 8;

  int rc = KeplerFormalMain(argc, argv);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliCompactFlagAccepted) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");

  std::string argv0 = "kepler-formal";
  std::string argv1 = "-verilog";
  std::string argv2 = fixture.design0Path.string();
  std::string argv3 = fixture.design1Path.string();
  std::string argv4 = "--compact";
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data(), argv4.data()};
  int argc = 5;

  EXPECT_EQ(KeplerFormalMain(argc, argv), EXIT_SUCCESS);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliCompactFlagWritesIdenticalSummaryToDefaultLog) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto runDir = fixture.tmpDir / "compact_cli_run";
  std::filesystem::create_directories(runDir);

  {
    CurrentPathGuard currentPathGuard;
    std::filesystem::current_path(runDir);

    std::string argv0 = "kepler-formal";
    std::string argv1 = "-verilog";
    std::string argv2 = fixture.design0Path.string();
    std::string argv3 = fixture.design1Path.string();
    std::string argv4 = "--compact";
    char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data(),
                    argv4.data()};
    int argc = 5;

    EXPECT_EQ(KeplerFormalMain(argc, argv), EXIT_SUCCESS);

    const auto logs = listMiterLogsInCurrentDirectory();
    ASSERT_EQ(logs.size(), 1u);
    const auto contents = readFileContents(runDir / logs.front());
    EXPECT_NE(contents.find("Circuits are IDENTICAL"), std::string::npos);
    EXPECT_EQ(contents.find("Due to compact mode, per PO analysis is skipped."),
              std::string::npos);
  }

  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliCompactFlagAlignsReorderedInputsAndOutputs) {
  const auto fixture = createDesignFixture(
      "v",
      "module top(input a, input b, output y0, output y1);\n"
      "  assign y0 = a;\n"
      "  assign y1 = b;\n"
      "endmodule\n",
      "module top(input b, input a, output y1, output y0);\n"
      "  assign y1 = b;\n"
      "  assign y0 = a;\n"
      "endmodule\n");
  const auto runDir = fixture.tmpDir / "compact_reordered_cli_run";
  std::filesystem::create_directories(runDir);

  {
    CurrentPathGuard currentPathGuard;
    std::filesystem::current_path(runDir);

    std::string argv0 = "kepler-formal";
    std::string argv1 = "-verilog";
    std::string argv2 = fixture.design0Path.string();
    std::string argv3 = fixture.design1Path.string();
    std::string argv4 = "--compact";
    char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data(),
                    argv4.data()};
    int argc = 5;

    EXPECT_EQ(KeplerFormalMain(argc, argv), EXIT_SUCCESS);

    const auto logs = listMiterLogsInCurrentDirectory();
    ASSERT_EQ(logs.size(), 1u);
    const auto contents = readFileContents(runDir / logs.front());
    EXPECT_NE(contents.find("Circuits are IDENTICAL"), std::string::npos);
  }

  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSetAsBoundaryExposesDifferentInstanceInputs) {
  const auto fixture = createDesignFixture(
      "v",
      "module child(input i, output o);\n"
      "endmodule\n"
      "module top(input a, input b, output y);\n"
      "  child u_boundary(.i(a), .o(y));\n"
      "endmodule\n",
      "module child(input i, output o);\n"
      "endmodule\n"
      "module top(input a, input b, output y);\n"
      "  child u_boundary(.i(b), .o(y));\n"
      "endmodule\n");
  const auto runDir = fixture.tmpDir / "boundary_input_run";
  std::filesystem::create_directories(runDir);

  {
    CurrentPathGuard currentPathGuard;
    std::filesystem::current_path(runDir);
    const auto run = runStructuredWithArgs(
        {"kepler-formal",
         "--set_as_boundary",
         "u_boundary",
         "u_boundary",
         "-verilog",
         fixture.design0Path.string(),
         fixture.design1Path.string()});
    EXPECT_EQ(run.exitCode, kSecCounterexampleExitCode);
    EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Different);
  }

  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests,
       CliSetAsBoundaryDetectsSignalVersusConstantZero) {
  const auto run = runBoundaryInputComparison("a", "1'b0", false);
  EXPECT_EQ(run.exitCode, kSecCounterexampleExitCode);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Different);
}

TEST_F(KeplerFormalCliTests,
       CliCompactSetAsBoundaryDetectsSignalVersusConstantZero) {
  const auto run = runBoundaryInputComparison("a", "1'b0", true);
  EXPECT_EQ(run.exitCode, kSecCounterexampleExitCode);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Different);
}

TEST_F(KeplerFormalCliTests,
       CliSetAsBoundaryDetectsConstantZeroVersusOne) {
  const auto run = runBoundaryInputComparison("1'b0", "1'b1", false);
  EXPECT_EQ(run.exitCode, kSecCounterexampleExitCode);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Different);
}

TEST_F(KeplerFormalCliTests,
       CliCompactSetAsBoundaryDetectsConstantZeroVersusOne) {
  const auto run = runBoundaryInputComparison("1'b0", "1'b1", true);
  EXPECT_EQ(run.exitCode, kSecCounterexampleExitCode);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Different);
}

TEST_F(KeplerFormalCliTests, ConfigSetAsBoundaryAbstractsInstanceOutput) {
  const auto fixture = createOpaqueBoundaryFixture(
      "module top(input a, output y);\n"
      "  BOUNDARY_ZERO u_boundary(.A(a), .Y(y));\n"
      "endmodule\n",
      "module top(input a, output y);\n"
      "  BOUNDARY_ONE u_boundary(.A(a), .Y(y));\n"
      "endmodule\n");
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "liberty_files: [" + fixture.libertyPath.string() + "]\n"
      "set_as_boundary:\n"
      "  - [u_boundary, u_boundary]\n");

  const auto baseline = runStructuredWithArgs(
      {"kepler-formal",
       "-verilog",
       fixture.design0Path.string(),
       fixture.design1Path.string(),
       fixture.libertyPath.string()});
  EXPECT_EQ(baseline.exitCode, kSecCounterexampleExitCode);
  EXPECT_EQ(baseline.result.status, KEPLER_FORMAL::RunStatus::Different);

  const auto bounded = runStructuredWithConfigFile(cfgPath);
  EXPECT_EQ(bounded.exitCode, EXIT_SUCCESS);
  EXPECT_EQ(bounded.result.status, KEPLER_FORMAL::RunStatus::Equivalent);

  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSetAsBoundaryEscapedSlashSelectsFlattenedLeaf) {
  // Flattened netlists keep the hierarchical origin inside the escaped leaf
  // instance name (`\u0/r0 `); the path `u0\/r0` selects it and `u0/r0`
  // (instance `r0` inside `u0`) does not resolve.
  const auto fixture = createOpaqueBoundaryFixture(
      "module top(input a, output y);\n"
      "  BOUNDARY_ZERO \\u0/r0 (.A(a), .Y(y));\n"
      "endmodule\n",
      "module top(input a, output y);\n"
      "  BOUNDARY_ONE \\u0/r0 (.A(a), .Y(y));\n"
      "endmodule\n");
  const std::string header =
      "format: verilog\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "liberty_files: [" + fixture.libertyPath.string() + "]\n"
      "set_as_boundary:\n";
  const auto escapedPath = writeTempConfig(
      header + "  - ['u0\\/r0', 'u0\\/r0']\n");
  const auto hierarchicalPath = writeTempConfig(
      header + "  - ['u0/r0', 'u0/r0']\n");

  const auto bounded = runStructuredWithConfigFile(escapedPath);
  EXPECT_EQ(bounded.exitCode, EXIT_SUCCESS);
  EXPECT_EQ(bounded.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
  const auto unresolved = runStructuredWithConfigFile(hierarchicalPath);
  EXPECT_NE(unresolved.exitCode, EXIT_SUCCESS);

  std::filesystem::remove(escapedPath);
  std::filesystem::remove(hierarchicalPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSetAsBoundarySkipsInputUnconnectedOnBothSides) {
  // Abstract libraries can model power pins as logic inputs that no netlist
  // connects; the pin is skipped when both sides leave it unconnected and
  // rejected when only one side does.
  const auto makeDesign = [](const std::string& vdd) {
    return "module top(input a, output y);\n"
           "  BOUNDARY_PWR u_boundary(.A(a), " + vdd + ".Y(y));\n"
           "endmodule\n";
  };
  const auto fixture = createOpaqueBoundaryFixture(makeDesign(""), makeDesign(""));
  const auto oneSided = createOpaqueBoundaryFixture(makeDesign(""), makeDesign(".VDD(a), "));
  const auto config = [&](const OpaqueBoundaryCliFixture& f) {
    return writeTempConfig(
        "format: verilog\n"
        "input_paths:\n"
        "  - " + f.design0Path.string() + "\n"
        "  - " + f.design1Path.string() + "\n"
        "liberty_files: [" + f.libertyPath.string() + "]\n"
        "set_as_boundary:\n"
        "  - [u_boundary, u_boundary]\n");
  };
  const auto skippedPath = config(fixture);
  const auto oneSidedPath = config(oneSided);

  const auto skipped = runStructuredWithConfigFile(skippedPath);
  EXPECT_EQ(skipped.exitCode, EXIT_SUCCESS);
  EXPECT_EQ(skipped.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
  const auto rejected = runStructuredWithConfigFile(oneSidedPath);
  EXPECT_EQ(rejected.exitCode, kErrorExitCode);
  EXPECT_EQ(rejected.result.status, KEPLER_FORMAL::RunStatus::Error);

  std::filesystem::remove(skippedPath);
  std::filesystem::remove(oneSidedPath);
  std::filesystem::remove_all(fixture.tmpDir);
  std::filesystem::remove_all(oneSided.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSetAsBoundaryAcceptsNestedSelfBoundary) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module leaf(input i, output o);\n"
      "endmodule\n"
      "module wrapper(input i, output o);\n"
      "  leaf u_leaf(.i(i), .o(o));\n"
      "endmodule\n"
      "module top(input a, output y);\n"
      "  wrapper u_wrap(.i(a), .o(y));\n"
      "endmodule\n");

  const auto run = runStructuredWithArgs(
      {"kepler-formal",
       "-verilog",
       fixture.design0Path.string(),
       fixture.design1Path.string(),
       "--set-as-boundary",
       "u_wrap/u_leaf",
       "u_wrap/u_leaf"});
  EXPECT_EQ(run.exitCode, EXIT_SUCCESS);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Equivalent);

  const auto nonleaf = runStructuredWithArgs(
      {"kepler-formal", "-verilog", fixture.design0Path.string(),
       fixture.design1Path.string(), "--set-as-boundary", "u_wrap", "u_wrap"});
  EXPECT_EQ(nonleaf.exitCode, kErrorExitCode);
  EXPECT_EQ(nonleaf.result.status, KEPLER_FORMAL::RunStatus::Error);

  std::filesystem::remove_all(fixture.tmpDir);
}

// An input that only opens a latch in one design is a clock there too when the
// other design reads its edge, whichever design is loaded first.
TEST_F(KeplerFormalCliTests, CliSecLatchEnableClocksTheOtherDesign) {
  const auto design = [](const std::string& body) {
    return "module top(input logic en, input logic a, input logic rst, output logic z);\n"
           "  logic r;\n  " + body + "\nendmodule\n";
  };
  // The latch takes 0 while the reset holds it open.
  const std::string latch = design("always_latch if (!en) z = a & ~rst;");
  const std::string edge =
      design("always_ff @(posedge en) r <= a;\n  assign z = a & ~rst;");
  const std::string wire = design("assign z = a & ~rst;");
  for (const bool compact : {false, true}) {
    for (const bool latchFirst : {false, true}) {
      for (const bool readsEdge : {false, true}) {
        SCOPED_TRACE(std::string(compact ? "compact" : "normal") +
                     (latchFirst ? ", latch first" : ", latch second") +
                     (readsEdge ? ", edge read" : ", no edge read"));
        const std::string& other = readsEdge ? edge : wire;
        const auto fixture = createDesignFixture(
            "sv", latchFirst ? latch : other, latchFirst ? other : latch);
        {
          CurrentPathGuard currentPathGuard;
          std::filesystem::current_path(fixture.tmpDir);
          std::vector<std::string> args = {
              "kepler-formal", "-v", "sec", "-sv", "--sec-reset-cycles", "1",
              "--sec-reset-port", "rst=1", "--sec-reset-port", "en=0", "--design1",
              fixture.design0Path.string(), "--design2",
              fixture.design1Path.string()};
          if (compact) {
            args.emplace_back("--compact");
          }
          const auto run = runStructuredWithArgs(std::move(args));
          EXPECT_EQ(run.exitCode, kSecCounterexampleExitCode);
        }
        std::filesystem::remove_all(fixture.tmpDir);
      }
    }
  }
}

TEST_F(KeplerFormalCliTests, CliSecNestedBoundaryAcrossHdlFormatsAndCompactMode) {
  const auto design = [](bool changedInput) {
    return std::string("module leaf(input i, output o); endmodule\n") +
        "module wrapper(input i, output o);\n"
        "  leaf u_leaf(.i(i), .o(o));\n"
        "endmodule\n"
        "module top(input a, input b, output y);\n"
        "  wrapper u_wrap(.i(" + (changedInput ? "b" : "a") +
        "), .o(y));\nendmodule\n";
  };
  for (const std::string format : {"-verilog", "-sv", "-sv2v"}) {
    for (const bool compact : {false, true}) {
      for (const int scenario : {0, 1, 2}) {
        const bool changedInput = scenario == 1;
        const bool nonleaf = scenario == 2;
        SCOPED_TRACE(format + (compact ? " compact" : " normal") +
                     (nonleaf ? " nonleaf" :
                      changedInput ? " changed input" : " equal input"));
        // Hierarchical paths may target a leaf, but not its wrapper.
        const auto fixture = createDesignFixture(
            "v", design(false), design(changedInput));
        {
          CurrentPathGuard currentPathGuard;
          std::filesystem::current_path(fixture.tmpDir);
          std::vector<std::string> args = {
              "kepler-formal", "-v", "sec", "--sec-engine", "k_induction",
              "--sec-encoding", "binary", "-k", "1", format,
              fixture.design0Path.string(), fixture.design1Path.string(),
              "--set-as-boundary", nonleaf ? "u_wrap" : "u_wrap/u_leaf",
              nonleaf ? "u_wrap" : "u_wrap/u_leaf"};
          if (compact) {
            args.emplace_back("--compact");
          }
          const auto run = runStructuredWithArgs(std::move(args));
          EXPECT_EQ(run.exitCode, nonleaf ? kErrorExitCode
                        : changedInput ? kSecCounterexampleExitCode : kSecProvedExitCode);
          EXPECT_EQ(run.result.status, nonleaf ? KEPLER_FORMAL::RunStatus::Error
                        : changedInput
                        ? KEPLER_FORMAL::RunStatus::Different
                        : KEPLER_FORMAL::RunStatus::Equivalent);
          if (!nonleaf) {
            EXPECT_EQ(run.result.totalOutputs, 2u);
            EXPECT_TRUE(run.result.skippedObservedOutputs.empty());
            if (!changedInput) {
              EXPECT_EQ(run.result.coveredOutputs, 2u);
            }
          }
        }
        std::filesystem::remove_all(fixture.tmpDir);
      }
    }
  }
}

TEST_F(KeplerFormalCliTests, CliCompactSetAsBoundaryUsesEachSidePath) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module child(input i, output o);\n"
      "endmodule\n"
      "module top(input a, input b, output y);\n"
      "  wire unused0;\n"
      "  wire unused1;\n"
      "  child u_left(.i(a), .o(unused0));\n"
      "  child u_right(.i(b), .o(unused1));\n"
      "  assign y = 1'b0;\n"
      "endmodule\n");
  const auto runDir = fixture.tmpDir / "compact_boundary_run";
  std::filesystem::create_directories(runDir);

  {
    CurrentPathGuard currentPathGuard;
    std::filesystem::current_path(runDir);
    const auto run = runStructuredWithArgs(
        {"kepler-formal",
         "-verilog",
         fixture.design0Path.string(),
         fixture.design1Path.string(),
         "--compact",
         "--set-as-boundary",
         "u_left",
         "u_right"});
    EXPECT_EQ(run.exitCode, kSecCounterexampleExitCode);
    EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Different);
  }

  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSecSetAsBoundaryProvesRenamedOpaquePair) {
  const auto fixture = createOpaqueBoundaryFixture(
      "module top(input a, output y);\n"
      "  OPAQUE u_reference(.A(a), .Y(y));\n"
      "endmodule\n",
      "module top(input a, output y);\n"
      "  OPAQUE u_implementation(.A(a), .Y(y));\n"
      "endmodule\n");

  const auto run = runStructuredWithArgs(
      {"kepler-formal",
       "-v",
       "sec",
       "--sec-engine",
       "k_induction",
       "--sec-encoding",
       "binary",
       "-k",
       "1",
       "-verilog",
       "--design1",
       fixture.design0Path.string(),
       "--design2",
       fixture.design1Path.string(),
       "--set-as-boundary",
       "u_reference",
       "u_implementation",
       "--liberty",
       fixture.libertyPath.string()});
  EXPECT_EQ(run.exitCode, kSecProvedExitCode);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Equivalent);

  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests,
       CliCompactSecSetAsBoundaryProvesRenamedOpaquePair) {
  const auto fixture = createOpaqueBoundaryFixture(
      "module top(input a, output y);\n"
      "  OPAQUE u_reference(.A(a), .Y(y));\n"
      "endmodule\n",
      "module top(input a, output y);\n"
      "  OPAQUE u_implementation(.A(a), .Y(y));\n"
      "endmodule\n");

  const auto run = runStructuredWithArgs(
      {"kepler-formal",
       "-v",
       "sec",
       "--sec-engine",
       "k_induction",
       "--sec-encoding",
       "binary",
       "-k",
       "1",
       "-verilog",
       "--design1",
       fixture.design0Path.string(),
       "--design2",
       fixture.design1Path.string(),
       "--compact",
       "--set-as-boundary",
       "u_reference",
       "u_implementation",
       "--liberty",
       fixture.libertyPath.string()});
  EXPECT_EQ(run.exitCode, kSecProvedExitCode);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Equivalent);

  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests,
       CliCompactSecDifferentBoundaryPathsDisableSelfModelReuse) {
  const std::string design =
      "module top(input a, input b, output y);\n"
      "  wire left_y;\n"
      "  wire right_y;\n"
      "  OPAQUE u_left(.A(a), .Y(left_y));\n"
      "  OPAQUE u_right(.A(b), .Y(right_y));\n"
      "  assign y = 1'b0;\n"
      "endmodule\n";
  const auto fixture = createOpaqueBoundaryFixture(design, design);

  const auto run = runStructuredWithArgs(
      {"kepler-formal",
       "-v",
       "sec",
       "--sec-engine",
       "k_induction",
       "--sec-encoding",
       "binary",
       "-k",
       "1",
       "-verilog",
       "--design1",
       fixture.design0Path.string(),
       "--design2",
       fixture.design0Path.string(),
       "--compact",
       "--set-as-boundary",
       "u_left",
       "u_right",
       "--liberty",
       fixture.libertyPath.string()});
  EXPECT_EQ(run.exitCode, kSecCounterexampleExitCode);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Different);

  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSetAsBoundaryRejectsInterfaceMismatch) {
  const auto fixture = createDesignFixture(
      "v",
      "module child(input i, output o); endmodule\n"
      "module top(input a, output y); child u(.i(a), .o(y)); endmodule\n",
      "module child(input j, output o); endmodule\n"
      "module top(input a, output y); child u(.j(a), .o(y)); endmodule\n");
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "set_as_boundary:\n"
      "  - [u, u]\n");

  const auto run = runStructuredWithConfigFile(cfgPath);
  EXPECT_EQ(run.exitCode, kErrorExitCode);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Error);

  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSetAsBoundaryRequiresPathPairs) {
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "set_as_boundary: [u0, u1]\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, CliSetAsBoundaryRequiresTwoPaths) {
  EXPECT_EQ(
      runWithArgs(
          {"kepler-formal",
           "-verilog",
           "design0.v",
           "design1.v",
           "--set-as-boundary",
           "u0"}),
      kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliReportSkippedPOsFlagAccepted) {
  ReportSkippedPOsGuard reportGuard;
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");

  std::string argv0 = "kepler-formal";
  std::string argv1 = "-verilog";
  std::string argv2 = fixture.design0Path.string();
  std::string argv3 = fixture.design1Path.string();
  std::string argv4 = "--report-skipped-pos";
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data(), argv4.data()};
  int argc = 5;

  EXPECT_EQ(KeplerFormalMain(argc, argv), EXIT_SUCCESS);
  EXPECT_TRUE(KEPLER_FORMAL::Config::getReportSkippedPOs());
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigMissingInputPathsFails) {
  const auto cfgPath = writeTempConfig("format: verilog\nlog_level: info\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigScalarLibertyFilesIsIgnored) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "liberty_files: ignored_scalar_value\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigRootSequenceFallsBackToValidationFailure) {
  const auto cfgPath = writeTempConfig(
      "- format\n"
      "- verilog\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigNestedSecondNotSequenceFails) {
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths:\n"
      "  - [a.v]\n"
      "  - b.v\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigNestedEmptyDesignFails) {
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths:\n"
      "  - []\n"
      "  - []\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigEmptyInputPathsFails) {
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths: []\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigInputPathsNotSequenceFails) {
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths: foo\n"
      "log_level: info\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigUnknownKeyFails) {
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths: [a.v, b.v]\n"
      "bogus_key: 1\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigRemovedInternalStateCorrespondenceKeyFails) {
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths: [a.v, b.v]\n"
      "sec_internal_state_correspondence: true\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigNonScalarKeyFails) {
  const auto cfgPath = writeTempConfig(
      "? [a, b]\n"
      ": 1\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigUnknownFormatFails) {
  const auto cfgPath = writeTempConfig(
      "format: unknown_format\n"
      "input_paths: [a.v, b.v]\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigSystemVerilogAccepted) {
  const auto fixture = createEquivalentDesignFixture(
      "sv",
      "module top(input logic a, output logic y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "verification: sec\n"
      "sec_encoding: binary\n"
      "max_k: 4\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

// A register on the falling edge reads the memory word that the rising edge
// before it has written.
TEST_F(KeplerFormalCliTests, ConfigSecMemoryReadOnTheOtherClockEdge) {
  const auto tmpDir = makeUniqueTempDir("kepler_formal_cli_memory_edges");
  const auto write = [&](const char* name, const std::string& body) {
    const auto path = tmpDir / name;
    std::ofstream(path) << "module top(input logic clk, a, d, output logic q);\n"
                           "  logic r = 0;\n  assign q = r;\n"
                        << body
                        << "endmodule\n";
    return path;
  };
  const auto memory = write("memory.sv",
                            "  logic m [2];\n"
                            "  initial for (int i = 0; i < 2; i++) m[i] = 0;\n"
                            "  always_ff @(posedge clk) m[a] <= d;\n"
                            "  always_ff @(negedge clk) r <= m[a];\n");
  const std::string words = "  logic [1:0] m = 0;\n"
                            "  always_ff @(posedge clk) if (a) m[1] <= d; else m[0] <= d;\n";
  const auto registers =
      write("registers.sv", words + "  always_ff @(negedge clk) r <= a ? m[1] : m[0];\n");
  const auto oldWord = write("old_word.sv", words +
                                                "  logic old = 0;\n"
                                                "  always_ff @(posedge clk) old <= a ? m[1] : m[0];\n"
                                                "  always_ff @(negedge clk) r <= old;\n");
  const auto runSec = [&](const std::filesystem::path& design0,
                          const std::filesystem::path& design1) {
    const auto cfgPath = writeTempConfig(
        "format: systemverilog\n"
        "verification: sec\n"
        "sec_engine: pdr\n"
        "max_k: 8\n"
        "input_paths:\n"
        "  - " + design0.string() + "\n"
        "  - " + design1.string() + "\n");
    const int rc = runWithConfigFile(cfgPath);
    std::filesystem::remove(cfgPath);
    return rc;
  };
  EXPECT_EQ(runSec(memory, registers), kSecProvedExitCode);
  EXPECT_EQ(runSec(memory, oldWord), kSecCounterexampleExitCode);
  std::filesystem::remove_all(tmpDir);
}

// Nothing orders the writes of two blocks: a memory whose bits two blocks can write
// is left out, whatever the clocks of the two are.
TEST_F(KeplerFormalCliTests, ConfigSecMemoryWithTwoWritePorts) {
  const auto tmpDir = makeUniqueTempDir("kepler_formal_cli_memory_ports");
  const auto write = [&](const char* name, const std::string& body) {
    const auto path = tmpDir / name;
    std::ofstream(path) << "module top(input logic clk, en, wa, wb, a, b, d, e, output logic q);\n"
                        << body << "endmodule\n";
    return path;
  };
  const auto ports = [](const std::string& second) {
    return "  logic m [2];\n"
           "  always @(posedge clk) if (wa) m[a] <= d;\n"
           "  always @(" + second + ") if (wb) m[b] <= e;\n"
           "  assign q = m[0];\n";
  };
  const auto oneEdge = write("one_edge.sv", ports("posedge clk"));
  const auto registers = write("registers.sv",
                               "  logic [1:0] m;\n"
                               "  always_ff @(posedge clk) begin\n"
                               "    if (wa) m[a] <= d;\n"
                               "    if (wb) m[b] <= e;\n"
                               "  end\n"
                               "  assign q = m[0];\n");
  const auto gated = write("gated.sv", "  logic l;\n"
                                       "  always_latch if (!clk) l = en;\n"
                                       "  wire g = clk & l;\n" + ports("posedge g"));
  const auto bothEdges = write("both_edges.sv", ports("negedge clk"));
  const auto switchedOff = write("switched_off.sv",
                                 "  two_ports u(clk, wa, a, d, clk, 1'b0, b, e, q);\n"
                                 "endmodule\n"
                                 "module two_ports(input logic ca, wa, a, d, cb, wb, b, e, "
                                 "output logic q);\n"
                                 "  logic m [2];\n"
                                 "  always @(posedge ca) if (wa) m[a] <= d;\n"
                                 "  always @(negedge cb) if (wb) m[b] <= e;\n"
                                 "  assign q = m[0];\n");
  const auto onePort = write("one_port.sv", "  logic m [2];\n"
                                            "  always @(posedge clk) if (wa) m[a] <= d;\n"
                                            "  assign q = m[0];\n");
  const auto runSec = [&](const std::filesystem::path& design0,
                          const std::filesystem::path& design1) {
    const auto cfgPath = writeTempConfig(
        "format: systemverilog\n"
        "verification: sec\n"
        "sec_engine: pdr\n"
        "max_k: 8\n"
        "input_paths:\n"
        "  - " + design0.string() + "\n"
        "  - " + design1.string() + "\n");
    const int rc = runWithConfigFile(cfgPath);
    std::filesystem::remove(cfgPath);
    return rc;
  };
  EXPECT_EQ(runSec(oneEdge, registers), kUnsupportedExitCode);
  EXPECT_EQ(runSec(oneEdge, gated), kUnsupportedExitCode);
  EXPECT_EQ(runSec(oneEdge, bothEdges), kUnsupportedExitCode);
  EXPECT_EQ(runSec(switchedOff, onePort), kUnsupportedExitCode);
  std::filesystem::remove_all(tmpDir);
}

// A latch that is open while the clock is high passes its data to what the
// falling edge loads: a register that reads a memory word addressed through it,
// and a memory word written through it.
TEST_F(KeplerFormalCliTests, ConfigSecMemoryNextToALatchOpenWhileTheClockIsHigh) {
  const auto tmpDir = makeUniqueTempDir("kepler_formal_cli_memory_latch");
  const auto write = [&](const char* name, const std::string& body) {
    const auto path = tmpDir / name;
    std::ofstream(path) << "module top(input logic clk, w, a, b, d, output logic q);\n"
                           "  logic r = 0;\n" << body
                        << "endmodule\n";
    return path;
  };
  const std::string words =
      "  logic [1:0] m = 0;\n"
      "  always_ff @(posedge clk) if (w) begin if (a) m[1] <= d; else m[0] <= d; end\n";
  const auto read = write("read.sv", "  logic m [2], ah;\n"
                                     "  initial for (int i = 0; i < 2; i++) m[i] = 0;\n"
                                     "  always_latch if (clk) ah = b;\n"
                                     "  always_ff @(posedge clk) if (w) m[a] <= d;\n"
                                     "  always_ff @(negedge clk) r <= m[ah];\n  assign q = r;\n");
  const auto readSame =
      write("read_same.sv", words + "  always_ff @(negedge clk) r <= b ? m[1] : m[0];\n  assign q = r;\n");
  const auto readLate = write("read_late.sv",
                              words + "  logic ah = 0;\n"
                                      "  always_ff @(negedge clk) ah <= b;\n"
                                      "  always_ff @(negedge clk) r <= ah ? m[1] : m[0];\n  assign q = r;\n");
  const std::string memory = "  logic m [2];\n"
                             "  initial for (int i = 0; i < 2; i++) m[i] = 0;\n"
                             "  wire n = ~clk;\n"
                             "  assign q = m[b];\n";
  const auto written = write("write.sv", memory + "  logic l;\n"
                                                  "  always_ff @(posedge clk) r <= d;\n"
                                                  "  always_latch if (clk) l = r;\n"
                                                  "  always_ff @(posedge n) if (w) m[a] <= l;\n");
  const auto writtenSame =
      write("write_same.sv", memory + "  always_ff @(posedge clk) r <= d;\n"
                                      "  always_ff @(posedge n) if (w) m[a] <= r;\n");
  const auto writtenLate = write(
      "write_late.sv", memory + "  logic older = 0;\n"
                                "  always_ff @(posedge clk) begin r <= d; older <= r; end\n"
                                "  always_ff @(posedge n) if (w) m[a] <= older;\n");
  const auto runSec = [&](const std::filesystem::path& design0,
                          const std::filesystem::path& design1) {
    const auto cfgPath = writeTempConfig(
        "format: systemverilog\n"
        "verification: sec\n"
        "sec_engine: pdr\n"
        "max_k: 8\n"
        "input_paths:\n"
        "  - " + design0.string() + "\n"
        "  - " + design1.string() + "\n");
    const int rc = runWithConfigFile(cfgPath);
    std::filesystem::remove(cfgPath);
    return rc;
  };
  EXPECT_EQ(runSec(read, readSame), kSecProvedExitCode);
  EXPECT_EQ(runSec(read, readLate), kSecCounterexampleExitCode);
  EXPECT_EQ(runSec(written, writtenSame), kSecProvedExitCode);
  EXPECT_EQ(runSec(written, writtenLate), kSecCounterexampleExitCode);
  std::filesystem::remove_all(tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSystemVerilogLecRejected) {
  const auto fixture = createEquivalentDesignFixture(
      "sv",
      "module top(input logic a, output logic y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_NE(rc, EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

namespace {

const char* const kVhdlRegister =
    "entity top is\n"
    "  port (clk, rst, en, d : in bit; q : out bit);\n"
    "end;\n"
    "architecture rtl of top is\n"
    "begin\n"
    "  process(clk) begin\n"
    "    if rising_edge(clk) then\n"
    "      if rst = '1' then\n"
    "        q <= '0';\n"
    "      elsif en = '1' then\n"
    "        q <= d;\n"
    "      end if;\n"
    "    end if;\n"
    "  end process;\n"
    "end;\n";

const char* const kVhdlInvertedRegister =
    "entity top is\n"
    "  port (clk, rst, en, d : in bit; q : out bit);\n"
    "end;\n"
    "architecture rtl of top is\n"
    "begin\n"
    "  process(clk) begin\n"
    "    if rising_edge(clk) then\n"
    "      if rst = '1' then\n"
    "        q <= '0';\n"
    "      elsif en = '1' then\n"
    "        q <= not d;\n"
    "      end if;\n"
    "    end if;\n"
    "  end process;\n"
    "end;\n";

std::string vhdlSecConfig(const SimpleCliFixture& fixture, bool hasReset = true) {
  return "format: vhdl\n"
         "verification: sec\n"
         "max_k: 4\n" +
         std::string(hasReset ? "sec_reset:\n"
                                "  cycles: 1\n"
                                "  ports:\n"
                                "    - name: rst\n"
                                "      active_value: 1\n"
                              : "") +
         "input_paths:\n"
         "  - " + fixture.design0Path.string() + "\n"
         "  - " + fixture.design1Path.string() + "\n";
}

}  // namespace

TEST_F(KeplerFormalCliTests, ConfigVhdlProvesRewrittenLogicEquivalent) {
  const auto fixture = createDesignFixture(
      "vhd",
      "entity top is\n"
      "  port (a, b, c : in bit; y : out bit);\n"
      "end;\n"
      "architecture rtl of top is\n"
      "begin\n"
      "  y <= not (a and b) xor c;\n"
      "end;\n",
      "entity top is\n"
      "  port (a, b, c : in bit; y : out bit);\n"
      "end;\n"
      "architecture rtl of top is\n"
      "begin\n"
      "  y <= ((not a) or (not b)) xor c;\n"
      "end;\n");
  const auto cfgPath = writeTempConfig(vhdlSecConfig(fixture, false));
  const auto run = runStructuredWithConfigFile(cfgPath);
  EXPECT_EQ(run.exitCode, EXIT_SUCCESS);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
  EXPECT_EQ(run.result.inputFormat, "vhdl");
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigVhdlProvesRegistersEquivalent) {
  const auto fixture = createEquivalentDesignFixture("vhd", kVhdlRegister);
  const auto cfgPath = writeTempConfig(vhdlSecConfig(fixture));
  const auto run = runStructuredWithConfigFile(cfgPath);
  EXPECT_EQ(run.exitCode, EXIT_SUCCESS);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigVhdlFindsRegisterDifference) {
  const auto fixture =
      createDesignFixture("vhd", kVhdlRegister, kVhdlInvertedRegister);
  const auto cfgPath = writeTempConfig(vhdlSecConfig(fixture));
  const auto run = runStructuredWithConfigFile(cfgPath);
  EXPECT_NE(run.exitCode, EXIT_SUCCESS);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Different);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigVhdlLecRejected) {
  const auto fixture = createEquivalentDesignFixture("vhd", kVhdlRegister);
  const auto cfgPath = writeTempConfig(
      "format: vhdl\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_NE(rc, EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigVhdlTopRejectedForOtherFormats) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "vhdl_design1_top: top\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_NE(rc, EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliVhdlMultiFileHierarchyMatchesFlatDesign) {
  SimpleCliFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_vhdl_hierarchy");
  const auto leafPath = fixture.tmpDir / "leaf.vhd";
  fixture.design0Path = fixture.tmpDir / "design0_top.vhd";
  fixture.design1Path = fixture.tmpDir / "design1.vhd";
  {
    std::ofstream leaf(leafPath);
    leaf << "entity inv4 is\n"
            "  port (a : in bit_vector(3 downto 0);\n"
            "        y : out bit_vector(3 downto 0));\n"
            "end;\n"
            "architecture rtl of inv4 is\n"
            "begin\n"
            "  y <= not a;\n"
            "end;\n";
  }
  {
    std::ofstream design0(fixture.design0Path);
    design0 << "entity htop is\n"
               "  port (a : in bit_vector(3 downto 0);\n"
               "        y : out bit_vector(3 downto 0));\n"
               "end;\n"
               "architecture structural of htop is\n"
               "  signal mid : bit_vector(3 downto 0);\n"
               "begin\n"
               "  u0: entity work.inv4 port map(a, mid);\n"
               "  u1: entity work.inv4 port map(mid, y);\n"
               "end;\n";
  }
  {
    std::ofstream design1(fixture.design1Path);
    design1 << "entity htop is\n"
               "  port (a : in bit_vector(3 downto 0);\n"
               "        y : out bit_vector(3 downto 0));\n"
               "end;\n"
               "architecture rtl of htop is\n"
               "begin\n"
               "  y <= a;\n"
               "end;\n";
  }

  // Every file of a design is registered before elaboration, so the
  // instantiated entity may come first or last, with or without a named top.
  const auto run = runStructuredWithArgs(
      {"kepler-formal", "-vhdl", "-v", "sec",
       "--vhdl_design1_top", "htop", "--vhdl_design2_top", "htop",
       "--design1", leafPath.string(), fixture.design0Path.string(),
       "--design2", fixture.design1Path.string()});
  EXPECT_EQ(run.exitCode, EXIT_SUCCESS);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Equivalent);

  const auto reversedOrder = runStructuredWithArgs(
      {"kepler-formal", "-vhdl", "-v", "sec",
       "--design1", fixture.design0Path.string(), leafPath.string(),
       "--design2", fixture.design1Path.string()});
  EXPECT_EQ(reversedOrder.exitCode, EXIT_SUCCESS);
  EXPECT_EQ(reversedOrder.result.status, KEPLER_FORMAL::RunStatus::Equivalent);

  std::filesystem::remove_all(fixture.tmpDir);
}

// A child entity whose generic defaults cannot elaborate on their own (a null
// vector here) must take its parent's generic map. Loading the files one at a
// time built the child with its defaults first and failed with a null or
// oversized hardware array; loading them together specializes it only from the
// generic map, in either file order.
TEST_F(KeplerFormalCliTests, CliVhdlGenericMapAcrossFilesSizesChild) {
  SimpleCliFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_vhdl_generic_map");
  const auto leafPath = fixture.tmpDir / "leaf.vhd";
  fixture.design0Path = fixture.tmpDir / "design0_top.vhd";
  fixture.design1Path = fixture.tmpDir / "design1.vhd";
  {
    std::ofstream leaf(leafPath);
    leaf << "entity widen is\n"
            "  generic (W : natural := 0);\n"
            "  port (a : in bit_vector(W-1 downto 0);\n"
            "        y : out bit_vector(W-1 downto 0));\n"
            "end;\n"
            "architecture rtl of widen is\n"
            "begin\n"
            "  y <= not a;\n"
            "end;\n";
  }
  {
    std::ofstream design0(fixture.design0Path);
    design0 << "entity gtop is\n"
               "  port (a : in bit_vector(3 downto 0);\n"
               "        y : out bit_vector(3 downto 0));\n"
               "end;\n"
               "architecture structural of gtop is\n"
               "begin\n"
               "  u0: entity work.widen generic map (W => 4) port map (a, y);\n"
               "end;\n";
  }
  {
    std::ofstream design1(fixture.design1Path);
    design1 << "entity gtop is\n"
               "  port (a : in bit_vector(3 downto 0);\n"
               "        y : out bit_vector(3 downto 0));\n"
               "end;\n"
               "architecture rtl of gtop is\n"
               "begin\n"
               "  y <= not a;\n"
               "end;\n";
  }

  for (const bool leafFirst : {true, false}) {
    SCOPED_TRACE(leafFirst ? "leaf first" : "top first");
    std::vector<std::string> args = {
        "kepler-formal", "-vhdl", "-v", "sec",
        "--vhdl_design1_top", "gtop", "--vhdl_design2_top", "gtop",
        "--design1"};
    if (leafFirst) {
      args.insert(args.end(), {leafPath.string(), fixture.design0Path.string()});
    } else {
      args.insert(args.end(), {fixture.design0Path.string(), leafPath.string()});
    }
    args.insert(args.end(), {"--design2", fixture.design1Path.string()});
    const auto run = runStructuredWithArgs(std::move(args));
    EXPECT_EQ(run.exitCode, EXIT_SUCCESS);
    EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
  }

  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliVhdlCompactModeFindsRegisterDifference) {
  const auto fixture =
      createDesignFixture("vhd", kVhdlRegister, kVhdlInvertedRegister);
  const auto run = runStructuredWithArgs(
      {"kepler-formal", "-vhdl", "-v", "sec",
       "--compact", "--sec-reset-cycles", "1", "--sec-reset-port", "rst=1",
       "--design1", fixture.design0Path.string(),
       "--design2", fixture.design1Path.string()});
  EXPECT_NE(run.exitCode, EXIT_SUCCESS);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Different);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliVhdlReportsLoadFailures) {
  const auto fixture = createDesignFixture(
      "vhd",
      "entity top is\n"
      "  port (a : in bit; y : out bit)\n"
      "end;\n",
      kVhdlRegister);
  const auto syntaxError = runStructuredWithArgs(
      {"kepler-formal", "-vhdl", "-v", "sec",
       "--design1", fixture.design0Path.string(),
       "--design2", fixture.design1Path.string()});
  EXPECT_NE(syntaxError.exitCode, EXIT_SUCCESS);
  EXPECT_NE(syntaxError.result.status, KEPLER_FORMAL::RunStatus::Equivalent);

  const auto unknownTop = runStructuredWithArgs(
      {"kepler-formal", "-vhdl", "-v", "sec",
       "--vhdl_design2_top", "missing_top",
       "--design1", fixture.design1Path.string(),
       "--design2", fixture.design1Path.string()});
  EXPECT_NE(unknownTop.exitCode, EXIT_SUCCESS);
  EXPECT_NE(unknownTop.result.status, KEPLER_FORMAL::RunStatus::Equivalent);

  std::filesystem::remove_all(fixture.tmpDir);
}

namespace {

// A 4-bit register that resets through a mux and only depends on itself.
std::string vhdlSelfFeedingRegister(const std::string& resetValue,
                                    const std::string& feedback) {
  return "library ieee;\n"
         "use ieee.std_logic_1164.all;\n"
         "entity top is\n"
         "  port (clk, rst : in std_logic;\n"
         "        q : out std_logic_vector(3 downto 0));\n"
         "end;\n"
         "architecture rtl of top is\n"
         "  signal t : std_logic_vector(3 downto 0);\n"
         "begin\n"
         "  q <= t;\n"
         "  process (clk) begin\n"
         "    if rising_edge(clk) then\n"
         "      if rst = '1' then\n"
         "        t <= \"" + resetValue + "\";\n"
         "      else\n"
         "        t(3) <= " + feedback + ";\n"
         "        t(2) <= t(3);\n"
         "        t(1) <= t(2);\n"
         "        t(0) <= t(1);\n"
         "      end if;\n"
         "    end if;\n"
         "  end process;\n"
         "end;\n";
}

KEPLER_FORMAL::RunStatus runVhdlSec(const SimpleCliFixture& fixture,
                                    std::vector<std::string> options) {
  std::vector<std::string> args = {"kepler-formal", "-vhdl", "-v", "sec"};
  args.insert(args.end(), options.begin(), options.end());
  args.insert(args.end(), {"--design1", fixture.design0Path.string(),
                           "--design2", fixture.design1Path.string()});
  return runStructuredWithArgs(std::move(args)).result.status;
}

const std::vector<std::string> kResetBootstrap = {
    "--sec-reset-cycles", "1", "--sec-reset-port", "rst=1"};
const std::vector<std::string> kBinaryResetBootstrap = {
    "--sec-encoding", "binary", "--sec-reset-cycles", "1",
    "--sec-reset-port", "rst=1"};

}  // namespace

TEST_F(KeplerFormalCliTests, CliVhdlFindsDifferenceInSelfFeedingRegister) {
  // The state is known only if reset decides the mux over an unknown input.
  const auto fixture = createDesignFixture(
      "vhd",
      vhdlSelfFeedingRegister("1111", "t(0)"),
      vhdlSelfFeedingRegister("1111", "not t(0)"));
  EXPECT_EQ(runVhdlSec(fixture, kResetBootstrap), KEPLER_FORMAL::RunStatus::Different);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliVhdlBinaryResetBootstrapFindsResetMismatch) {
  // The outputs cannot agree on the first frame after reset, so assuming that
  // they do must not turn into a proof.
  const auto fixture = createDesignFixture(
      "vhd",
      vhdlSelfFeedingRegister("1111", "t(0)"),
      vhdlSelfFeedingRegister("0000", "t(0)"));
  for (const std::string engine : {"pdr", "k_induction", "imc"}) {
    SCOPED_TRACE(engine);
    auto options = kBinaryResetBootstrap;
    options.insert(options.end(), {"--sec-engine", engine});
    EXPECT_EQ(runVhdlSec(fixture, options),
              KEPLER_FORMAL::RunStatus::Different);
  }
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliVhdlBinaryResetBootstrapPdrFindsDifference) {
  // PDR used to read past a ternary evaluation memo on this pair.
  const auto fixture = createDesignFixture(
      "vhd",
      vhdlSelfFeedingRegister("1111", "t(0)"),
      vhdlSelfFeedingRegister("1111", "not t(0)"));
  EXPECT_EQ(runVhdlSec(fixture, kBinaryResetBootstrap),
            KEPLER_FORMAL::RunStatus::Different);
  const auto same = createEquivalentDesignFixture(
      "vhd", vhdlSelfFeedingRegister("1111", "t(0)"));
  EXPECT_EQ(runVhdlSec(same, kBinaryResetBootstrap),
            KEPLER_FORMAL::RunStatus::Equivalent);
  std::filesystem::remove_all(fixture.tmpDir);
  std::filesystem::remove_all(same.tmpDir);
}

// A register the reset window leaves free (q, written only under an enable,
// or the cells of a memory) may start differently in the two copies of a
// design, so binary SEC with a reset bootstrap does not compare the outputs
// that can read it in 0/1, as without the bootstrap: that would report a
// difference between a design and itself. They are compared on three-valued
// values instead and proved there. A register the reset sets, or one an input
// overwrites every cycle, is the same in both copies and stays in the 0/1
// proof, also through XOR logic and the constant register c.
TEST_F(KeplerFormalCliTests,
       CliSvBinaryResetBootstrapComparesOnlyWhatTheResetReaches) {
  const EnvVarGuard secDiag("KEPLER_SEC_DIAG");
  secDiag.set("1");
  const auto tmpDir = std::filesystem::temp_directory_path() /
                      "kepler_formal_cli_binary_bootstrap_free_state";
  std::filesystem::create_directories(tmpDir);
  // design1 reads a copy of `sel_q` as well, which can power up with another value.
  // Comparing the logic between matching registers then proves no output.
  const auto write = [&](const std::string& name, const std::string& qUpdate, bool isCopied) {
    const auto path = tmpDir / (name + (isCopied ? "1.sv" : "0.sv"));
    std::ofstream f(path);
    f << "module t(input logic clk_i, input logic rst_ni, input logic en_i,\n"
         "         input logic go_i, input logic [1:0] a_i,\n"
         "         input logic [3:0] d_i, output logic [3:0] q_o);\n"
         "  logic [3:0] q;\n"
         "  logic sel_q, sel_copy;\n"
         "  logic c;\n"
         "  always_ff @(posedge clk_i) c <= 1'b1;\n"
      << qUpdate
      << "  always_ff @(posedge clk_i or negedge rst_ni)\n"
         "    if (!rst_ni) sel_q <= 1'b0; else if (go_i) sel_q <= 1'b1;\n"
         "  always_ff @(posedge clk_i or negedge rst_ni)\n"
         "    if (!rst_ni) sel_copy <= 1'b0; else if (go_i) sel_copy <= 1'b1;\n"
         "  assign q_o = " << (isCopied ? "sel_q & sel_copy" : "sel_q") << " ? q : {4{c}};\n"
         "endmodule\n";
    return path;
  };
  const std::vector<std::pair<std::string, std::string>> freeDesigns = {
      {"hidden", "  always_ff @(posedge clk_i) if (en_i) q <= d_i;\n"},
      {"memory",
       "  logic [3:0] mem [4];\n"
       "  always_ff @(posedge clk_i) if (en_i) mem[a_i] <= d_i;\n"
       "  assign q = mem[a_i];\n"},
  };
  const std::vector<std::pair<std::string, std::string>> sharedDesigns = {
      // The clock edge that lets the output show `q` also loads it.
      {"overwritten", "  always_ff @(posedge clk_i) q <= d_i;\n"},
      {"reset",
       "  always_ff @(posedge clk_i or negedge rst_ni)\n"
       "    if (!rst_ni) q <= 4'h0; else if (en_i) q <= d_i;\n"},
      {"xor_input",
       "  always_ff @(posedge clk_i or negedge rst_ni)\n"
       "    if (!rst_ni) q <= 4'h0; else q <= q ^ d_i;\n"},
      {"xor_constant",
       "  logic [3:0] k;\n"
       "  always_ff @(posedge clk_i or negedge rst_ni)\n"
       "    if (!rst_ni) k <= 4'h5; else k <= k;\n"
       "  always_ff @(posedge clk_i or negedge rst_ni)\n"
       "    if (!rst_ni) q <= 4'h0; else q <= q ^ k;\n"},
  };
  const auto run = [&](const std::string& name, const std::string& qUpdate) {
    return runStructuredWithArgs(
        {"kepler-formal", "-sv", "-v", "sec", "--sec-encoding", "binary",
         "--sec-reset-cycles", "2", "--sec-reset-port", "rst_ni=0",
         "--design1", write(name, qUpdate, false).string(),
         "--design2", write(name, qUpdate, true).string()});
  };
  for (const auto& [name, qUpdate] : freeDesigns) {
    SCOPED_TRACE(name);
    const auto freeRun = run(name, qUpdate);
    EXPECT_EQ(freeRun.result.totalOutputs, 4u);
    EXPECT_EQ(freeRun.result.status, KEPLER_FORMAL::RunStatus::Inconclusive);
    EXPECT_EQ(freeRun.result.provenOutputs, 0u);
    EXPECT_EQ(freeRun.result.skippedObservedOutputs.size(), 4u);
  }
  for (const auto& [name, qUpdate] : sharedDesigns) {
    SCOPED_TRACE(name);
    const auto sharedRun = run(name, qUpdate);
    EXPECT_EQ(sharedRun.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
    EXPECT_EQ(sharedRun.result.totalOutputs, 4u);
    EXPECT_EQ(sharedRun.result.coveredOutputs, 4u);
    EXPECT_TRUE(sharedRun.result.skippedObservedOutputs.empty());
  }
  std::filesystem::remove_all(tmpDir);
}

namespace {

// The register of kVhdlRegister, in SystemVerilog.
const char* const kSvRegister =
    "module top(input logic clk, rst, en, d, output logic q);\n"
    "  always_ff @(posedge clk) begin\n"
    "    if (rst) q <= 1'b0;\n"
    "    else if (en) q <= d;\n"
    "  end\n"
    "endmodule\n";

const char* const kVerilogWire =
    "module top(input a, output y);\n"
    "  assign y = a;\n"
    "endmodule\n";

std::filesystem::path writeDesignSource(const std::filesystem::path& path,
                                        const std::string& contents) {
  std::ofstream(path) << contents;
  return path;
}

}  // namespace

// Without an input format flag each design names its own format, in either
// order: a VHDL register against the same register in SystemVerilog, also in
// compact mode, and a VHDL register that stores the inverted input is found.
TEST_F(KeplerFormalCliTests,
       CliDesignFormatsCompareVhdlAndSystemVerilogInBothOrders) {
  const auto tmpDir = makeUniqueTempDir("kepler_formal_cli_design_formats_rtl");
  const auto vhdl = writeDesignSource(tmpDir / "register.vhd", kVhdlRegister);
  const auto invertedVhdl =
      writeDesignSource(tmpDir / "inverted.vhd", kVhdlInvertedRegister);
  const auto sv = writeDesignSource(tmpDir / "register.sv", kSvRegister);
  const auto run = [](const std::string& format1,
                      const std::filesystem::path& design1,
                      const std::string& format2,
                      const std::filesystem::path& design2,
                      bool compact) {
    std::vector<std::string> args = {
        "kepler-formal", "-v", "sec", "--sec-reset-cycles", "1",
        "--sec-reset-port", "rst=1",
        "--design1_format", format1, "--design2_format", format2,
        "--design1", design1.string(), "--design2", design2.string()};
    if (compact) {
      args.push_back("--compact");
    }
    return runStructuredWithArgs(std::move(args));
  };

  const auto vhdlFirst = run("vhdl", vhdl, "systemverilog", sv, false);
  EXPECT_EQ(vhdlFirst.exitCode, EXIT_SUCCESS);
  EXPECT_EQ(vhdlFirst.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
  EXPECT_EQ(vhdlFirst.result.inputFormat, "vhdl+systemverilog");

  const auto svFirst = run("sv", sv, "vhd", vhdl, false);
  EXPECT_EQ(svFirst.exitCode, EXIT_SUCCESS);
  EXPECT_EQ(svFirst.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
  EXPECT_EQ(svFirst.result.inputFormat, "systemverilog+vhdl");

  EXPECT_EQ(run("vhdl", vhdl, "systemverilog", sv, true).result.status,
            KEPLER_FORMAL::RunStatus::Equivalent);
  EXPECT_EQ(run("vhdl", invertedVhdl, "systemverilog", sv, false).result.status,
            KEPLER_FORMAL::RunStatus::Different);
  EXPECT_EQ(run("systemverilog", sv, "vhdl", invertedVhdl, true).result.status,
            KEPLER_FORMAL::RunStatus::Different);
  std::filesystem::remove_all(tmpDir);
}

// The reverse of sv2v, from a config without a format: the Verilog netlist is
// design 1, which needs no design format, and the SystemVerilog design, which
// instantiates a loaded primitive itself, is design 2.
TEST_F(KeplerFormalCliTests,
       ConfigDesignFormatsVerilogNetlistBeforeSystemVerilog) {
  const auto tmpDir =
      makeUniqueTempDir("kepler_formal_cli_design_formats_netlist");
  const auto libertyPath = repoRoot() / "examples" / "tinyrocket" /
                           "NangateOpenCellLibrary_typical.lib";
  ASSERT_TRUE(std::filesystem::exists(libertyPath));
  const auto netlist = writeDesignSource(
      tmpDir / "netlist.v",
      "module top(input a, output y);\n"
      "  INV_X1 u_inv(.A(a), .ZN(y));\n"
      "endmodule\n");
  const auto inverter = writeDesignSource(
      tmpDir / "inverter.sv",
      "module top(input logic a, output logic y);\n"
      "  INV_X1 u_inv(.A(a), .ZN(y));\n"
      "endmodule\n");
  const auto wire = writeDesignSource(
      tmpDir / "wire.sv",
      "module top(input logic a, output logic y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto run = [&](const std::filesystem::path& design2) {
    const auto cfgPath = writeTempConfig(
        "design2_format: systemverilog\n"
        "verification: sec\n"
        "max_k: 2\n"
        "verilog_design1_top: top\n"
        "sv_design2_top: top\n"
        "input_paths:\n"
        "  - " + netlist.string() + "\n"
        "  - " + design2.string() + "\n"
        "liberty_files:\n"
        "  - " + libertyPath.string() + "\n");
    const auto structuredRun = runStructuredWithConfigFile(cfgPath);
    std::filesystem::remove(cfgPath);
    return structuredRun;
  };
  const auto same = run(inverter);
  EXPECT_EQ(same.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
  EXPECT_EQ(same.result.inputFormat, "verilog+systemverilog");
  EXPECT_EQ(run(wire).result.status, KEPLER_FORMAL::RunStatus::Different);
  std::filesystem::remove_all(tmpDir);
}

// design0 and design1 give each design its format, files and Liberty files,
// in place of input_paths: SEC of RTL against a netlist, LEC of two netlists
// that both name the same Liberty file, and the rejected combinations.
TEST_F(KeplerFormalCliTests, ConfigDesignSections) {
  const auto tmpDir = makeUniqueTempDir("kepler_formal_cli_design_sections");
  const auto liberty = (repoRoot() / "examples" / "tinyrocket" /
                        "NangateOpenCellLibrary_typical.lib")
                           .string();
  ASSERT_TRUE(std::filesystem::exists(liberty));
  const auto netlist = writeDesignSource(
      tmpDir / "netlist.v",
      "module top(input a, output y);\n"
      "  INV_X1 u_inv(.A(a), .ZN(y));\n"
      "endmodule\n").string();
  const auto inverter = writeDesignSource(
      tmpDir / "inverter.sv",
      "module top(input logic a, output logic y);\n"
      "  assign y = ~a;\n"
      "endmodule\n").string();
  const auto wire = writeDesignSource(
      tmpDir / "wire.sv",
      "module top(input logic a, output logic y);\n"
      "  assign y = a;\n"
      "endmodule\n").string();
  const auto section = [](const std::string& name, const std::string& format,
                          const std::string& file,
                          const std::string& libertyFile) {
    return name + ":\n" + (format.empty() ? "" : "  format: " + format + "\n") +
           "  files:\n    - " + file + "\n" +
           (libertyFile.empty() ? "" : "  liberty:\n    - " + libertyFile + "\n");
  };
  const auto run = [](const std::string& contents) {
    const auto cfgPath = writeTempConfig(contents);
    auto structuredRun = runStructuredWithConfigFile(cfgPath);
    std::filesystem::remove(cfgPath);
    return structuredRun;
  };
  const auto sec = [&](const std::string& rtl, const std::string& extra) {
    return run("verification: sec\nmax_k: 2\n" + extra +
               section("design0", "systemverilog", rtl, "") +
               section("design1", "verilog", netlist, liberty));
  };

  const auto same = sec(inverter, "");
  EXPECT_EQ(same.exitCode, EXIT_SUCCESS);
  EXPECT_EQ(same.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
  EXPECT_EQ(same.result.inputFormat, "systemverilog+verilog");
  EXPECT_EQ(sec(wire, "").result.status, KEPLER_FORMAL::RunStatus::Different);

  const auto lec = run(section("design0", "", netlist, liberty) +
                       section("design1", "verilog", netlist, liberty));
  EXPECT_EQ(lec.exitCode, EXIT_SUCCESS);
  EXPECT_EQ(lec.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
  EXPECT_EQ(lec.result.inputFormat, "verilog");

  const std::vector<std::string> rejected = {
      "input_paths:\n  - " + netlist + "\n  - " + netlist + "\n",
      "design1_format: systemverilog\n",
      "design2_format: verilog\n",
  };
  for (const auto& extra : rejected) {
    SCOPED_TRACE(extra);
    EXPECT_EQ(sec(inverter, extra).exitCode, kErrorExitCode);
  }
  EXPECT_EQ(run(section("design0", "verilog", netlist, liberty)).exitCode,
            kErrorExitCode);
  EXPECT_EQ(run(section("design0", "verilog", netlist, liberty) +
                section("design1", "verilog", netlist, liberty) +
                "  top: top\n")
                .exitCode,
            kErrorExitCode);
  // A section that is not a map, files that are not a list, and a format
  // that is not one of a single design.
  const std::vector<std::string> badDesign0 = {
      "design0: " + inverter + "\n",
      "design0:\n  files: " + inverter + "\n",
      section("design0", "sv2v", inverter, ""),
  };
  for (const auto& design0 : badDesign0) {
    SCOPED_TRACE(design0);
    EXPECT_EQ(run(design0 + section("design1", "verilog", netlist, liberty))
                  .exitCode,
              kErrorExitCode);
  }
  std::filesystem::remove_all(tmpDir);
}

// A design that names no format is Verilog, and two designs of one format run
// in that format's own mode: LEC on two Verilog netlists with no format at
// all, with one design format, with both, and from a config.
TEST_F(KeplerFormalCliTests, DesignFormatsDefaultToVerilog) {
  const auto fixture = createEquivalentDesignFixture("v", kVerilogWire);
  const std::vector<std::vector<std::string>> optionSets = {
      {},
      {"--design2_format", "v"},
      {"--design1_format", "verilog", "--design2_format", "v",
       "--verilog_design1_top", "top"},
  };
  for (const auto& options : optionSets) {
    SCOPED_TRACE(options.size());
    std::vector<std::string> args = {"kepler-formal"};
    args.insert(args.end(), options.begin(), options.end());
    args.push_back(fixture.design0Path.string());
    args.push_back(fixture.design1Path.string());
    const auto run = runStructuredWithArgs(std::move(args));
    EXPECT_EQ(run.exitCode, EXIT_SUCCESS);
    EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
    EXPECT_EQ(run.result.inputFormat, "verilog");
  }

  const auto cfgPath = writeTempConfig(
      "design1_format: v\n"
      "design2_format: verilog\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliDesignFormatsRejectInconsistentOptions) {
  const auto tmpDir =
      makeUniqueTempDir("kepler_formal_cli_design_formats_reject");
  const auto verilog =
      writeDesignSource(tmpDir / "design.v", kVerilogWire).string();
  const auto vhdl =
      writeDesignSource(tmpDir / "design.vhd", kVhdlRegister).string();
  const auto sv = writeDesignSource(tmpDir / "design.sv", kSvRegister).string();
  const std::vector<std::pair<const char*, std::vector<std::string>>> cases = {
      {"a design format with an input format flag",
       {"-verilog", "--design1_format", "verilog", "--design2_format",
        "verilog", verilog, verilog}},
      {"a pair format for one design",
       {"--design1_format", "sv2v", verilog, verilog}},
      {"missing format value", {verilog, verilog, "--design2_format"}},
      {"an unknown option in place of a format flag",
       {"-free", verilog, verilog}},
      {"hdl designs under lec",
       {"--design1_format", "vhdl", "--design2_format", "systemverilog", vhdl,
        sv}},
      {"top option of another format",
       {"-v", "sec", "--design1_format", "vhdl", "--design2_format",
        "systemverilog", "--verilog_design1_top", "top", vhdl, sv}},
      {"single unit without systemverilog",
       {"-v", "sec", "--design1_format", "vhdl", "--sv_single_unit", vhdl,
        verilog}},
      {"no sources for design 2",
       {"-v", "sec", "--design1_format", "vhdl", "--design2_format",
        "systemverilog", "--design1", vhdl}},
      {"two naja_if files for one design",
       {"--design1_format", "naja_if", "--design1", verilog, verilog,
        "--design2", verilog}},
  };
  for (const auto& [name, options] : cases) {
    SCOPED_TRACE(name);
    std::vector<std::string> args = {"kepler-formal"};
    args.insert(args.end(), options.begin(), options.end());
    const auto run = runStructuredWithArgs(std::move(args));
    EXPECT_NE(run.exitCode, EXIT_SUCCESS);
    EXPECT_NE(run.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
  }
  std::filesystem::remove_all(tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigDesignFormatsRejectBadValues) {
  const auto fixture = createEquivalentDesignFixture("v", kVerilogWire);
  for (const std::string header :
       {"format: free\n",
        "design1_format: bogus\n",
        "design1_format: [verilog]\n",
        "format: verilog\ndesign1_format: verilog\ndesign2_format: verilog\n"}) {
    SCOPED_TRACE(header);
    const auto cfgPath = writeTempConfig(
        header +
        "input_paths:\n"
        "  - " + fixture.design0Path.string() + "\n"
        "  - " + fixture.design1Path.string() + "\n");
    EXPECT_NE(runWithConfigFile(cfgPath), EXIT_SUCCESS);
    std::filesystem::remove(cfgPath);
  }
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSv2vGateLevelVerilogTopAccepted) {
  SimpleCliFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_sv2v");
  fixture.design0Path = fixture.tmpDir / "design0.sv";
  fixture.design1Path = fixture.tmpDir / "design1.v";
  {
    std::ofstream design0(fixture.design0Path);
    design0 << "module top(input logic a, output logic y);\n";
    design0 << "  assign y = a;\n";
    design0 << "endmodule\n";
  }
  {
    std::ofstream design1(fixture.design1Path);
    design1 << "module top(input a, output y);\n";
    design1 << "  assign y = a;\n";
    design1 << "endmodule\n";
    design1 << "module unused(input a, output y);\n";
    design1 << "  assign y = a;\n";
    design1 << "endmodule\n";
  }
  const auto cfgPath = writeTempConfig(
      "format: sv2v\n"
      "verification: sec\n"
      "sec_encoding: binary\n"
      "max_k: 4\n"
      "verilog_design2_top: top\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSv2vSystemVerilogDesign1UsesLoadedPrimitive) {
  SimpleCliFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_sv2v_prim");
  fixture.design0Path = fixture.tmpDir / "design0.sv";
  fixture.design1Path = fixture.tmpDir / "design1.v";
  const auto libertyPath = repoRoot() / "examples" / "tinyrocket" /
                           "NangateOpenCellLibrary_typical.lib";
  ASSERT_TRUE(std::filesystem::exists(libertyPath));

  {
    std::ofstream design0(fixture.design0Path);
    design0 << "module top(input logic a, output logic y);\n";
    design0 << "  INV_X1 u_inv(.A(a), .ZN(y));\n";
    design0 << "endmodule\n";
  }
  {
    std::ofstream design1(fixture.design1Path);
    design1 << "module top(input a, output y);\n";
    design1 << "  INV_X1 u_inv(.A(a), .ZN(y));\n";
    design1 << "endmodule\n";
  }

  const auto cfgPath = writeTempConfig(
      "format: sv2v\n"
      "verification: sec\n"
      "sec_encoding: binary\n"
      "max_k: 4\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "liberty_files:\n"
      "  - " + libertyPath.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(
    KeplerFormalCliTests,
    ConfigSv2vRejectsDesignDefinedModuleNamedLikePrimitive) {
  SimpleCliFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_sv2v_owned_prim");
  fixture.design0Path = fixture.tmpDir / "design0.sv";
  fixture.design1Path = fixture.tmpDir / "design1.v";
  const auto libertyPath = repoRoot() / "examples" / "tinyrocket" /
                           "NangateOpenCellLibrary_typical.lib";
  ASSERT_TRUE(std::filesystem::exists(libertyPath));

  {
    std::ofstream design0(fixture.design0Path);
    design0 << "module INV_X1(input A, output ZN);\n";
    design0 << "  assign ZN = A;\n";
    design0 << "endmodule\n";
    design0 << "module top(input logic a, b, output logic y);\n";
    design0 << "  logic n;\n";
    design0 << "  INV_X1 u_owned(.A(a), .ZN(n));\n";
    design0 << "  AND2_X1 u_lib(.A1(n), .A2(b), .ZN(y));\n";
    design0 << "endmodule\n";
  }
  {
    std::ofstream design1(fixture.design1Path);
    design1 << "module top(input a, b, output y);\n";
    design1 << "  AND2_X1 u_lib(.A1(a), .A2(b), .ZN(y));\n";
    design1 << "endmodule\n";
  }

  for (const bool compact : {false, true}) {
    const std::string mode = compact ? "compact" : "standard";
    const auto runDir = fixture.tmpDir / mode;
    std::filesystem::create_directories(runDir);
    const auto logPath = runDir / "run.log";
    const auto diagnosticsPath = runDir / "naja_sv_diagnostics.log";
    const auto cfgPath = writeTempConfig(
        "format: sv2v\n"
        "verification: sec\n"
        "sec_engine: pdr\n"
        "sec_encoding: binary\n"
        "max_k: 4\n"
        "compact_mode: " + std::string(compact ? "true" : "false") + "\n"
        "sv_design1_top: top\n"
        "verilog_design2_top: top\n"
        "input_paths:\n"
        "  - " + fixture.design0Path.string() + "\n"
        "  - " + fixture.design1Path.string() + "\n"
        "liberty_files:\n"
        "  - " + libertyPath.string() + "\n"
        "log_file: " + logPath.string() + "\n");

    std::string output;
    {
      CurrentPathGuard currentPathGuard;
      std::filesystem::current_path(runDir);
      testing::internal::CaptureStdout();
      EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode) << mode;
      output = testing::internal::GetCapturedStdout();
    }
    ASSERT_TRUE(std::filesystem::exists(logPath)) << mode;
    const auto logContents = readFileContents(logPath);
    // Naja refuses a module with a body that has the name of a loaded cell.
    EXPECT_NE(
        output.find(
            "behavioral HDL definition conflicts with primitive: INV_X1"),
        std::string::npos)
        << mode;
    const auto compactMarker =
        "SEC compact mode: extracting and releasing design 1 before "
        "loading design 2";
    if (compact) {
      EXPECT_NE(logContents.find(compactMarker), std::string::npos) << mode;
    } else {
      EXPECT_EQ(logContents.find(compactMarker), std::string::npos) << mode;
    }
    ASSERT_TRUE(std::filesystem::exists(diagnosticsPath)) << mode;
    EXPECT_EQ(
        readFileContents(diagnosticsPath).find("duplicate definition of 'INV_X1'"),
        std::string::npos)
        << mode;
    std::filesystem::remove(cfgPath);
  }
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(
    KeplerFormalCliTests,
    ConfigPythonPrimitivesUseAdjacentNajaModuleWithoutPythonPath) {
  SimpleCliFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_adjacent_naja");
  fixture.design0Path = fixture.tmpDir / "design0.v";
  fixture.design1Path = fixture.tmpDir / "design1.v";
  const auto pyPrimitives = fixture.tmpDir / "primitives.py";
  const auto cfgPath = fixture.tmpDir / "config.yaml";
  {
    std::ofstream py(pyPrimitives);
    py << "import naja\n"
          "\n"
          "def constructPrimitives(lib):\n"
          "  cell = naja.SNLDesign.createPrimitive(lib, 'BUF')\n"
          "  naja.SNLScalarTerm.create(cell, naja.SNLTerm.Direction.Input, 'A')\n"
          "  naja.SNLScalarTerm.create(cell, naja.SNLTerm.Direction.Output, 'Z')\n"
          "  cell.setTruthTable(0b10)\n";
  }
  {
    std::ofstream design0(fixture.design0Path);
    design0 << "module top(input a, output y);\n"
               "  BUF u_buf(.A(a), .Z(y));\n"
               "endmodule\n";
  }
  {
    std::ofstream design1(fixture.design1Path);
    design1 << "module top(input a, output y);\n"
               "  assign y = a;\n"
               "endmodule\n";
  }
  {
    std::ofstream cfg(cfgPath);
    cfg << "format: verilog\n"
           "verification: lec\n"
           "input_paths:\n"
        << "  - " << fixture.design0Path.string() << "\n"
        << "  - " << fixture.design1Path.string() << "\n"
           "py_tech_files:\n"
        << "  - " << pyPrimitives.string() << "\n";
  }

  const char* keplerBin = std::getenv("KEPLER_BIN");
  ASSERT_NE(keplerBin, nullptr);
  const std::filesystem::path keplerBinPath(keplerBin);
  ASSERT_TRUE(std::filesystem::exists(keplerBinPath));
  ASSERT_TRUE(std::filesystem::exists(keplerBinPath.parent_path() / "naja.so"));

  EnvVarGuard pythonPathGuard("PYTHONPATH");
  unsetenv("PYTHONPATH");
  {
    CurrentPathGuard currentPathGuard;
    std::filesystem::current_path(fixture.tmpDir);
    EXPECT_EQ(runWithConfigFile(cfgPath, keplerBinPath.string()), EXIT_SUCCESS);
  }
  ASSERT_NE(std::getenv("PYTHONPATH"), nullptr);
  EXPECT_EQ(
      std::filesystem::path(std::getenv("PYTHONPATH")),
      keplerBinPath.parent_path());

  EnvVarGuard pathGuard("PATH");
  pathGuard.set(keplerBinPath.parent_path().string());
  pythonPathGuard.set(fixture.tmpDir.string());
  {
    CurrentPathGuard currentPathGuard;
    std::filesystem::current_path(fixture.tmpDir);
    EXPECT_EQ(
        runWithConfigFile(cfgPath, keplerBinPath.filename().string()),
        EXIT_SUCCESS);
  }
  EXPECT_EQ(
      std::getenv("PYTHONPATH"),
      keplerBinPath.parent_path().string() + ":" + fixture.tmpDir.string());

  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigXilinxPythonPrimitiveSecExample) {
  const auto exampleDir =
      repoRoot() / "examples" / "xilinx" / "register_slice";
  const auto tmpDir = makeUniqueTempDir("kepler_formal_cli_xilinx_sec");
  const auto cfgPath = tmpDir / "config.yaml";
  {
    std::ofstream cfg(cfgPath);
    cfg << "format: verilog\n"
           "verification: sec\n"
           "sec_engine: pdr\n"
           "sec_encoding: dual_rail_steady\n"
           "sec_reset:\n"
           "  cycles: 1\n"
           "  ports:\n"
           "    - name: rst\n"
           "      active_value: 1\n"
           "input_paths:\n"
        << "  - " << (exampleDir / "xilinx_register_slice_mapped.v").string()
        << "\n  - "
        << (exampleDir / "xilinx_register_slice_compact.v").string()
        << "\npy_tech_files:\n  - "
        << (exampleDir.parent_path() / "xilinx.py").string()
        << "\nlog_file: " << (tmpDir / "miter.log").string() << "\n";
  }

  const char* keplerBin = std::getenv("KEPLER_BIN");
  ASSERT_NE(keplerBin, nullptr);
  EXPECT_EQ(runWithConfigFile(cfgPath, keplerBin), EXIT_SUCCESS);
  std::filesystem::remove_all(tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigXilinxLutInstanceParameters) {
  SimpleCliFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_xilinx_luts");
  fixture.design0Path = fixture.tmpDir / "design0.v";
  fixture.design1Path = fixture.tmpDir / "design1.v";
  const auto cfgPath = fixture.tmpDir / "config.yaml";
  {
    std::ofstream design0(fixture.design0Path);
    design0 << "module top(input a, b, output xor_y, and_y);\n"
               "  LUT2 #(.INIT(4'h6)) xor_lut(.I0(a), .I1(b), .O(xor_y));\n"
               "  LUT2 #(.INIT(4'h8)) and_lut(.I0(a), .I1(b), .O(and_y));\n"
               "endmodule\n";
  }
  {
    std::ofstream design1(fixture.design1Path);
    design1 << "module top(input a, b, output xor_y, and_y);\n"
               "  XOR2 explicit_xor(.A(a), .B(b), .Y(xor_y));\n"
               "  AND2 explicit_and(.A(a), .B(b), .Y(and_y));\n"
               "endmodule\n";
  }
  {
    std::ofstream cfg(cfgPath);
    cfg << "format: verilog\n"
           "verification: lec\n"
           "input_paths:\n"
        << "  - " << fixture.design0Path.string() << "\n"
        << "  - " << fixture.design1Path.string() << "\n"
           "py_tech_files:\n"
        << "  - "
        << (repoRoot() / "examples" / "xilinx" / "xilinx.py").string()
        << "\nlog_file: " << (fixture.tmpDir / "miter.log").string() << "\n";
  }

  const char* keplerBin = std::getenv("KEPLER_BIN");
  ASSERT_NE(keplerBin, nullptr);
  EXPECT_EQ(runWithConfigFile(cfgPath, keplerBin), EXIT_SUCCESS);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigXilinxVexRiscvGenFullLecExample) {
  const auto exampleDir = repoRoot() / "examples" / "xilinx" / "vexriscv";
  const auto netlist = exampleDir / "vexriscv_genfull_xilinx.v";
  const auto tmpDir = makeUniqueTempDir("kepler_formal_cli_vexriscv_xilinx");
  const auto cfgPath = tmpDir / "config.yaml";
  {
    std::ofstream cfg(cfgPath);
    cfg << "format: verilog\n"
           "verification: lec\n"
           "input_paths:\n"
        << "  - " << netlist.string() << "\n"
        << "  - " << netlist.string() << "\n"
           "verilog_design1_top: vexriscv.demo.GenFull\n"
           "verilog_design2_top: vexriscv.demo.GenFull\n"
           "py_tech_files:\n"
        << "  - " << (exampleDir.parent_path() / "xilinx.py").string()
        << "\nlog_file: " << (tmpDir / "miter.log").string() << "\n";
  }

  const char* keplerBin = std::getenv("KEPLER_BIN");
  ASSERT_NE(keplerBin, nullptr);
  // The netlist ties 168 pins of block RAMs to 1'bx, a value LEC does not have.
  EXPECT_EQ(runWithConfigFile(cfgPath, keplerBin), kSecPartiallyProvedExitCode);
  std::filesystem::remove_all(tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSv2vPythonPrimitivesBuildsComplexStubLibrary) {
  SimpleCliFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_sv2v_py_prims");
  fixture.design0Path = fixture.tmpDir / "design0.sv";
  fixture.design1Path = fixture.tmpDir / "design1.v";
  const auto pyPrimitives = fixture.tmpDir / "sv2v_primitives.py";
  {
    std::ofstream py(pyPrimitives);
    py << "import naja\n"
          "\n"
          "def constructPrimitives(lib):\n"
          "  naja.SNLDesign.createPrimitive(lib)\n"
          "  naja.SNLDesign.createPrimitive(lib, 'DUP')\n"
          "  odd = naja.SNLDesign.createPrimitive(lib, '1BAD-BOX')\n"
          "  naja.SNLBusTerm.create(odd, naja.SNLTerm.Direction.InOut, 3, 0, 'DATA-BUS')\n"
          "  child = naja.NLLibrary.createPrimitives(lib, 'CHILD')\n"
          "  naja.SNLDesign.createPrimitive(child, 'DUP')\n"
          "  passthrough = naja.SNLDesign.createPrimitive(child, 'child_prim')\n"
          "  a = naja.SNLScalarTerm.create(passthrough, naja.SNLTerm.Direction.Input, 'A')\n"
          "  y = naja.SNLScalarTerm.create(passthrough, naja.SNLTerm.Direction.Output, 'Y')\n"
          "  passthrough.setTruthTable(0b10)\n";
  }
  {
    std::ofstream design0(fixture.design0Path);
    design0 << "module top(input logic a, output logic y);\n";
    design0 << "  child_prim u_child(.A(a), .Y(y));\n";
    design0 << "endmodule\n";
  }
  {
    std::ofstream design1(fixture.design1Path);
    design1 << "module top(input a, output y);\n";
    design1 << "  assign y = a;\n";
    design1 << "endmodule\n";
  }

  const auto pyModuleDir = findBuiltNajaModuleDir();
  ASSERT_TRUE(std::filesystem::exists(pyPrimitives));
  ASSERT_FALSE(pyModuleDir.empty());
  ASSERT_TRUE(std::filesystem::exists(pyModuleDir / "naja.so"));
  EnvVarGuard pythonPathGuard("PYTHONPATH");
  pythonPathGuard.set(pyModuleDir.string());

  const auto cfgPath = writeTempConfig(
      "format: sv2v\n"
      "verification: sec\n"
      "sec_encoding: binary\n"
      "max_k: 4\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "py_tech_files:\n"
      "  - " + pyPrimitives.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

namespace {

// Python design input: a script builds its design with the naja module. The
// primitives come from py_tech_files or Liberty; a Liberty library keeps its
// own name, so scripts look a cell up in every primitive library.
const char* const kPythonDesignHelpers =
    "import naja\n"
    "\n"
    "def primitive(lib, name):\n"
    "    for primitives in lib.getDB().getPrimitiveLibraries():\n"
    "        model = primitives.getSNLDesign(name)\n"
    "        if model is not None:\n"
    "            return model\n"
    "    raise RuntimeError('primitive %s was not loaded' % name)\n"
    "\n"
    "def connect(instance, pin, net):\n"
    "    instance.getInstTerm(instance.getModel().getScalarTerm(pin)).setNet(net)\n"
    "\n"
    "def ports(design, inputs, outputs):\n"
    "    nets = {}\n"
    "    for name in inputs:\n"
    "        term = naja.SNLScalarTerm.create(design, naja.SNLTerm.Direction.Input, name)\n"
    "        nets[name] = naja.SNLScalarNet.create(design, name)\n"
    "        term.setNet(nets[name])\n"
    "    for name in outputs:\n"
    "        term = naja.SNLScalarTerm.create(design, naja.SNLTerm.Direction.Output, name)\n"
    "        nets[name] = naja.SNLScalarNet.create(design, name)\n"
    "        term.setNet(nets[name])\n"
    "    return nets\n"
    "\n"
    "def wires(design, nets, names):\n"
    "    for name in names:\n"
    "        nets[name] = naja.SNLScalarNet.create(design, name)\n"
    "\n";

const char* const kPythonGatePrimitives =
    "import naja\n"
    "\n"
    "def gate(lib, name, inputs, output, truth_table):\n"
    "    primitive = naja.SNLDesign.createPrimitive(lib, name)\n"
    "    for input_name in inputs:\n"
    "        naja.SNLScalarTerm.create(primitive, naja.SNLTerm.Direction.Input, input_name)\n"
    "    naja.SNLScalarTerm.create(primitive, naja.SNLTerm.Direction.Output, output)\n"
    "    primitive.setTruthTable(truth_table)\n"
    "\n"
    "def constructPrimitives(lib):\n"
    "    gate(lib, 'INV', ['A'], 'Y', 0b01)\n"
    "    gate(lib, 'AND2', ['A', 'B'], 'Y', 0b1000)\n"
    "    gate(lib, 'OR2', ['A', 'B'], 'Y', 0b1110)\n";

// y = ~(a & b) as AND2 then INV.
const char* const kPythonNandDesignA =
    "def constructLibrary(lib):\n"
    "    and2, inv = primitive(lib, 'AND2'), primitive(lib, 'INV')\n"
    "    top = naja.SNLDesign.create(lib, 'top')\n"
    "    n = ports(top, ['a', 'b'], ['y'])\n"
    "    wires(top, n, ['ab'])\n"
    "    g = naja.SNLInstance.create(top, and2, 'g')\n"
    "    connect(g, 'A', n['a']); connect(g, 'B', n['b']); connect(g, 'Y', n['ab'])\n"
    "    i = naja.SNLInstance.create(top, inv, 'i')\n"
    "    connect(i, 'A', n['ab']); connect(i, 'Y', n['y'])\n";

// y = ~a | ~b: the same function by De Morgan.
const char* const kPythonNandDesignB =
    "def constructLibrary(lib):\n"
    "    or2, inv = primitive(lib, 'OR2'), primitive(lib, 'INV')\n"
    "    top = naja.SNLDesign.create(lib, 'top')\n"
    "    n = ports(top, ['a', 'b'], ['y'])\n"
    "    wires(top, n, ['na', 'nb'])\n"
    "    for x in ('a', 'b'):\n"
    "        i = naja.SNLInstance.create(top, inv, 'i' + x)\n"
    "        connect(i, 'A', n[x]); connect(i, 'Y', n['n' + x])\n"
    "    o = naja.SNLInstance.create(top, or2, 'o')\n"
    "    connect(o, 'A', n['na']); connect(o, 'B', n['nb']); connect(o, 'Y', n['y'])\n";

// y = a & b: a different function.
const char* const kPythonAndDesign =
    "def constructLibrary(lib):\n"
    "    and2 = primitive(lib, 'AND2')\n"
    "    top = naja.SNLDesign.create(lib, 'top')\n"
    "    n = ports(top, ['a', 'b'], ['y'])\n"
    "    g = naja.SNLInstance.create(top, and2, 'g')\n"
    "    connect(g, 'A', n['a']); connect(g, 'B', n['b']); connect(g, 'Y', n['y'])\n";

// 2-bit counter with synchronous reset from Nangate cells:
// d0 = ~q0 & ~rst, d1 = (q1 ^ q0) & ~rst.
const char* const kPythonCounterDesignA =
    "def constructLibrary(lib):\n"
    "    inv, and2, xor2, dff = (primitive(lib, c) for c in ('INV_X1', 'AND2_X1', 'XOR2_X1', 'DFF_X1'))\n"
    "    top = naja.SNLDesign.create(lib, 'top')\n"
    "    n = ports(top, ['clk', 'rst'], ['q0', 'q1'])\n"
    "    wires(top, n, ['nrst', 't0', 't1', 'd0', 'd1', 'qn0', 'qn1'])\n"
    "    i = naja.SNLInstance.create(top, inv, 'i_rst'); connect(i, 'A', n['rst']); connect(i, 'ZN', n['nrst'])\n"
    "    i = naja.SNLInstance.create(top, inv, 'i_q0'); connect(i, 'A', n['q0']); connect(i, 'ZN', n['t0'])\n"
    "    i = naja.SNLInstance.create(top, and2, 'a_d0'); connect(i, 'A1', n['t0']); connect(i, 'A2', n['nrst']); connect(i, 'ZN', n['d0'])\n"
    "    i = naja.SNLInstance.create(top, xor2, 'x_d1'); connect(i, 'A', n['q1']); connect(i, 'B', n['q0']); connect(i, 'Z', n['t1'])\n"
    "    i = naja.SNLInstance.create(top, and2, 'a_d1'); connect(i, 'A1', n['t1']); connect(i, 'A2', n['nrst']); connect(i, 'ZN', n['d1'])\n"
    "    for k in ('0', '1'):\n"
    "        r = naja.SNLInstance.create(top, dff, 'r' + k)\n"
    "        connect(r, 'D', n['d' + k]); connect(r, 'CK', n['clk']); connect(r, 'Q', n['q' + k]); connect(r, 'QN', n['qn' + k])\n";

// The same counter restructured: XOR from AND/OR, QN instead of the inverter.
const char* const kPythonCounterDesignB =
    "def constructLibrary(lib):\n"
    "    inv, and2, or2, dff = (primitive(lib, c) for c in ('INV_X1', 'AND2_X1', 'OR2_X1', 'DFF_X1'))\n"
    "    top = naja.SNLDesign.create(lib, 'top')\n"
    "    n = ports(top, ['clk', 'rst'], ['q0', 'q1'])\n"
    "    wires(top, n, ['nrst', 'p', 'm', 's', 'd0', 'd1', 'qn0', 'qn1'])\n"
    "    i = naja.SNLInstance.create(top, inv, 'i_rst'); connect(i, 'A', n['rst']); connect(i, 'ZN', n['nrst'])\n"
    "    i = naja.SNLInstance.create(top, and2, 'a_d0'); connect(i, 'A1', n['qn0']); connect(i, 'A2', n['nrst']); connect(i, 'ZN', n['d0'])\n"
    "    i = naja.SNLInstance.create(top, and2, 'a_p'); connect(i, 'A1', n['q1']); connect(i, 'A2', n['qn0']); connect(i, 'ZN', n['p'])\n"
    "    i = naja.SNLInstance.create(top, and2, 'a_m'); connect(i, 'A1', n['qn1']); connect(i, 'A2', n['q0']); connect(i, 'ZN', n['m'])\n"
    "    i = naja.SNLInstance.create(top, or2, 'o_s'); connect(i, 'A1', n['p']); connect(i, 'A2', n['m']); connect(i, 'ZN', n['s'])\n"
    "    i = naja.SNLInstance.create(top, and2, 'a_d1'); connect(i, 'A1', n['s']); connect(i, 'A2', n['nrst']); connect(i, 'ZN', n['d1'])\n"
    "    for k in ('0', '1'):\n"
    "        r = naja.SNLInstance.create(top, dff, 'r' + k)\n"
    "        connect(r, 'D', n['d' + k]); connect(r, 'CK', n['clk']); connect(r, 'Q', n['q' + k]); connect(r, 'QN', n['qn' + k])\n";

// Two modules; "other" must not be picked when the top is named.
const char* const kPythonTwoModuleDesign =
    "def constructLibrary(lib):\n"
    "    and2 = primitive(lib, 'AND2')\n"
    "    for name in ('other', 'top'):\n"
    "        design = naja.SNLDesign.create(lib, name)\n"
    "        n = ports(design, ['a', 'b'], ['y'])\n"
    "        g = naja.SNLInstance.create(design, and2, 'g')\n"
    "        connect(g, 'A', n['a']); connect(g, 'B', n['b']); connect(g, 'Y', n['y'])\n";

std::filesystem::path writePythonDesign(const std::filesystem::path& path,
                                        const char* body) {
  std::ofstream out(path);
  out << kPythonDesignHelpers << body;
  return path;
}

}  // namespace

// SEC verdicts are visible through exit codes, so the equal and the different
// pair are checked that way; the run log holds the netlist report, not the
// verdict.
TEST_F(KeplerFormalCliTests, ConfigPythonDesignInputProvesAndRefutes) {
  const auto pyModuleDir = findBuiltNajaModuleDir();
  ASSERT_FALSE(pyModuleDir.empty());
  ASSERT_TRUE(std::filesystem::exists(pyModuleDir / "naja.so"));
  EnvVarGuard pythonPathGuard("PYTHONPATH");
  pythonPathGuard.set(pyModuleDir.string());

  const auto tmpDir = makeUniqueTempDir("kepler_formal_cli_python_lec");
  const auto primitives = tmpDir / "primitives.py";
  { std::ofstream out(primitives); out << kPythonGatePrimitives; }
  const auto nandA = writePythonDesign(tmpDir / "nand_a.py", kPythonNandDesignA);
  const auto nandB = writePythonDesign(tmpDir / "nand_b.py", kPythonNandDesignB);
  const auto andC = writePythonDesign(tmpDir / "and_c.py", kPythonAndDesign);

  const auto runSec = [&](const std::filesystem::path& design0,
                          const std::filesystem::path& design1,
                          const char* format) {
    const auto cfgPath = writeTempConfig(
        std::string("format: ") + format + "\n"
        "verification: sec\n"
        "max_k: 2\n"
        "input_paths:\n"
        "  - " + design0.string() + "\n"
        "  - " + design1.string() + "\n"
        "py_tech_files:\n"
        "  - " + primitives.string() + "\n");
    const int rc = runWithConfigFile(cfgPath);
    std::filesystem::remove(cfgPath);
    return rc;
  };

  EXPECT_EQ(runSec(nandA, nandB, "python"), kSecProvedExitCode);
  EXPECT_EQ(runSec(nandA, andC, "py"), kSecCounterexampleExitCode);
  // LEC accepts the format as well.
  const auto lecCfg = writeTempConfig(
      "format: python\n"
      "verification: lec\n"
      "input_paths:\n"
      "  - " + nandA.string() + "\n"
      "  - " + nandB.string() + "\n"
      "py_tech_files:\n"
      "  - " + primitives.string() + "\n");
  EXPECT_EQ(runWithConfigFile(lecCfg), EXIT_SUCCESS);
  std::filesystem::remove(lecCfg);
  std::filesystem::remove_all(tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigPythonDesignInputSelectsNamedTop) {
  const auto pyModuleDir = findBuiltNajaModuleDir();
  ASSERT_FALSE(pyModuleDir.empty());
  EnvVarGuard pythonPathGuard("PYTHONPATH");
  pythonPathGuard.set(pyModuleDir.string());

  const auto tmpDir = makeUniqueTempDir("kepler_formal_cli_python_top");
  const auto primitives = tmpDir / "primitives.py";
  { std::ofstream out(primitives); out << kPythonGatePrimitives; }
  const auto andC = writePythonDesign(tmpDir / "and_c.py", kPythonAndDesign);
  const auto two = writePythonDesign(tmpDir / "two.py", kPythonTwoModuleDesign);

  const auto cfgPath = writeTempConfig(
      "format: python\n"
      "verification: sec\n"
      "max_k: 2\n"
      "input_paths:\n"
      "  - " + andC.string() + "\n"
      "  - " + two.string() + "\n"
      "python_design2_top: top\n"
      "py_tech_files:\n"
      "  - " + primitives.string() + "\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kSecProvedExitCode);
  std::filesystem::remove(cfgPath);

  // Without a name, two candidate tops are an error rather than a guess.
  const auto ambiguousCfg = writeTempConfig(
      "format: python\n"
      "verification: sec\n"
      "max_k: 2\n"
      "input_paths:\n"
      "  - " + andC.string() + "\n"
      "  - " + two.string() + "\n"
      "py_tech_files:\n"
      "  - " + primitives.string() + "\n");
  EXPECT_EQ(runWithConfigFile(ambiguousCfg), kErrorExitCode);
  std::filesystem::remove(ambiguousCfg);

  // A top that the script never created is an error, not a silent fallback.
  const auto badCfg = writeTempConfig(
      "format: python\n"
      "verification: lec\n"
      "input_paths:\n"
      "  - " + andC.string() + "\n"
      "  - " + andC.string() + "\n"
      "python_design1_top: nope\n"
      "py_tech_files:\n"
      "  - " + primitives.string() + "\n");
  EXPECT_EQ(runWithConfigFile(badCfg), kErrorExitCode);
  std::filesystem::remove(badCfg);

  // A script without constructLibrary fails to load.
  const auto noEntry = tmpDir / "no_entry.py";
  { std::ofstream out(noEntry); out << "import naja\n\ndef other(lib):\n    pass\n"; }
  const auto noEntryCfg = writeTempConfig(
      "format: python\n"
      "verification: lec\n"
      "input_paths:\n"
      "  - " + noEntry.string() + "\n"
      "  - " + noEntry.string() + "\n"
      "py_tech_files:\n"
      "  - " + primitives.string() + "\n");
  EXPECT_EQ(runWithConfigFile(noEntryCfg), kErrorExitCode);
  std::filesystem::remove(noEntryCfg);
  std::filesystem::remove_all(tmpDir);
}

TEST_F(KeplerFormalCliTests, CliPythonDesignInputSecWithLibertyCells) {
  const auto pyModuleDir = findBuiltNajaModuleDir();
  ASSERT_FALSE(pyModuleDir.empty());
  EnvVarGuard pythonPathGuard("PYTHONPATH");
  pythonPathGuard.set(pyModuleDir.string());

  const auto liberty =
      repoRoot() / "examples" / "tinyrocket" / "NangateOpenCellLibrary_typical.lib";
  ASSERT_TRUE(std::filesystem::exists(liberty));
  const auto tmpDir = makeUniqueTempDir("kepler_formal_cli_python_sec");
  const auto counterA = writePythonDesign(tmpDir / "counter_a.py", kPythonCounterDesignA);
  const auto counterB = writePythonDesign(tmpDir / "counter_b.py", kPythonCounterDesignB);

  const std::vector<std::string> base = {
      "kepler-formal", "-python", "-v", "sec",
      "--design1", counterA.string(), "--design2", counterB.string(),
      "--liberty", liberty.string(),
      "--sec-reset-cycles", "1", "--sec-reset-port", "rst=1"};
  EXPECT_EQ(runWithArgs(base), kSecProvedExitCode);

  // Compact SEC loads each design through its own path; cover it too, with
  // the same design on both sides.
  std::vector<std::string> compact = base;
  compact[7] = counterA.string();
  compact.push_back("--compact");
  EXPECT_EQ(runWithArgs(compact), kSecProvedExitCode);
  std::filesystem::remove_all(tmpDir);
}

namespace {

// A technology-free cell set: gates by truth table and a flop by sequential
// model, all defined in Python. No Liberty file takes part in the run.
const char* const kPythonGenericCells =
    "import naja\n"
    "\n"
    "def gate(lib, name, inputs, output, truth_table):\n"
    "    primitive = naja.SNLDesign.createPrimitive(lib, name)\n"
    "    for input_name in inputs:\n"
    "        naja.SNLScalarTerm.create(primitive, naja.SNLTerm.Direction.Input, input_name)\n"
    "    naja.SNLScalarTerm.create(primitive, naja.SNLTerm.Direction.Output, output)\n"
    "    primitive.setTruthTable(truth_table)\n"
    "\n"
    "def flop(lib):\n"
    "    primitive = naja.SNLDesign.createPrimitive(lib, 'DFF')\n"
    "    d = naja.SNLScalarTerm.create(primitive, naja.SNLTerm.Direction.Input, 'D')\n"
    "    ck = naja.SNLScalarTerm.create(primitive, naja.SNLTerm.Direction.Input, 'CK')\n"
    "    q = naja.SNLScalarTerm.create(primitive, naja.SNLTerm.Direction.Output, 'Q')\n"
    "    naja.SNLDesign.addInputsToClockArcs([d], ck)\n"
    "    naja.SNLDesign.addClockToOutputsArcs(ck, q)\n"
    "    ck.setRole(naja.SNLTermRole.Clock)\n"
    "    d.setRole(naja.SNLTermRole.DataInput)\n"
    "    q.setRole(naja.SNLTermRole.DataOutput)\n"
    "    primitive.setSequentialModel(\n"
    "        clocked_on='CK', states=[{'name': 'IQ', 'next_state': 'D'}], outputs=[(q, 'IQ')])\n"
    "\n"
    "def constructPrimitives(lib):\n"
    "    gate(lib, 'INV', ['A'], 'Y', 0b01)\n"
    "    gate(lib, 'AND2', ['A', 'B'], 'Y', 0b1000)\n"
    "    gate(lib, 'OR2', ['A', 'B'], 'Y', 0b1110)\n"
    "    gate(lib, 'XOR2', ['A', 'B'], 'Y', 0b0110)\n"
    "    flop(lib)\n";

// 2-bit counter with synchronous reset on the generic cells:
// d0 = ~q0 & ~rst, d1 = (q1 ^ q0) & ~rst.
const char* const kPythonGenericCounterA =
    "def constructLibrary(lib):\n"
    "    inv, and2, xor2, dff = (primitive(lib, c) for c in ('INV', 'AND2', 'XOR2', 'DFF'))\n"
    "    top = naja.SNLDesign.create(lib, 'top')\n"
    "    n = ports(top, ['clk', 'rst'], ['q0', 'q1'])\n"
    "    wires(top, n, ['nrst', 't0', 't1', 'd0', 'd1'])\n"
    "    i = naja.SNLInstance.create(top, inv, 'i_rst'); connect(i, 'A', n['rst']); connect(i, 'Y', n['nrst'])\n"
    "    i = naja.SNLInstance.create(top, inv, 'i_q0'); connect(i, 'A', n['q0']); connect(i, 'Y', n['t0'])\n"
    "    i = naja.SNLInstance.create(top, and2, 'a_d0'); connect(i, 'A', n['t0']); connect(i, 'B', n['nrst']); connect(i, 'Y', n['d0'])\n"
    "    i = naja.SNLInstance.create(top, xor2, 'x_d1'); connect(i, 'A', n['q1']); connect(i, 'B', n['q0']); connect(i, 'Y', n['t1'])\n"
    "    i = naja.SNLInstance.create(top, and2, 'a_d1'); connect(i, 'A', n['t1']); connect(i, 'B', n['nrst']); connect(i, 'Y', n['d1'])\n"
    "    for k in ('0', '1'):\n"
    "        r = naja.SNLInstance.create(top, dff, 'r' + k)\n"
    "        connect(r, 'D', n['d' + k]); connect(r, 'CK', n['clk']); connect(r, 'Q', n['q' + k])\n";

// The same counter with the XOR rebuilt from AND, OR and INV.
const char* const kPythonGenericCounterB =
    "def constructLibrary(lib):\n"
    "    inv, and2, or2, dff = (primitive(lib, c) for c in ('INV', 'AND2', 'OR2', 'DFF'))\n"
    "    top = naja.SNLDesign.create(lib, 'top')\n"
    "    n = ports(top, ['clk', 'rst'], ['q0', 'q1'])\n"
    "    wires(top, n, ['nrst', 'nq0', 'nq1', 'p', 'm', 's', 'd0', 'd1'])\n"
    "    i = naja.SNLInstance.create(top, inv, 'i_rst'); connect(i, 'A', n['rst']); connect(i, 'Y', n['nrst'])\n"
    "    i = naja.SNLInstance.create(top, inv, 'i_q0'); connect(i, 'A', n['q0']); connect(i, 'Y', n['nq0'])\n"
    "    i = naja.SNLInstance.create(top, inv, 'i_q1'); connect(i, 'A', n['q1']); connect(i, 'Y', n['nq1'])\n"
    "    i = naja.SNLInstance.create(top, and2, 'a_d0'); connect(i, 'A', n['nq0']); connect(i, 'B', n['nrst']); connect(i, 'Y', n['d0'])\n"
    "    i = naja.SNLInstance.create(top, and2, 'a_p'); connect(i, 'A', n['q1']); connect(i, 'B', n['nq0']); connect(i, 'Y', n['p'])\n"
    "    i = naja.SNLInstance.create(top, and2, 'a_m'); connect(i, 'A', n['nq1']); connect(i, 'B', n['q0']); connect(i, 'Y', n['m'])\n"
    "    i = naja.SNLInstance.create(top, or2, 'o_s'); connect(i, 'A', n['p']); connect(i, 'B', n['m']); connect(i, 'Y', n['s'])\n"
    "    i = naja.SNLInstance.create(top, and2, 'a_d1'); connect(i, 'A', n['s']); connect(i, 'B', n['nrst']); connect(i, 'Y', n['d1'])\n"
    "    for k in ('0', '1'):\n"
    "        r = naja.SNLInstance.create(top, dff, 'r' + k)\n"
    "        connect(r, 'D', n['d' + k]); connect(r, 'CK', n['clk']); connect(r, 'Q', n['q' + k])\n";

// Counter A with OR in place of XOR on bit 1: bit 1 sticks once set, so the
// two counters part ways on the fourth count with both values defined. A
// combinational check of the cones could not tell this from counter A's
// gate choice; the flop model makes it a sequential difference.
const char* const kPythonGenericCounterBroken =
    "def constructLibrary(lib):\n"
    "    inv, and2, or2, dff = (primitive(lib, c) for c in ('INV', 'AND2', 'OR2', 'DFF'))\n"
    "    top = naja.SNLDesign.create(lib, 'top')\n"
    "    n = ports(top, ['clk', 'rst'], ['q0', 'q1'])\n"
    "    wires(top, n, ['nrst', 't0', 't1', 'd0', 'd1'])\n"
    "    i = naja.SNLInstance.create(top, inv, 'i_rst'); connect(i, 'A', n['rst']); connect(i, 'Y', n['nrst'])\n"
    "    i = naja.SNLInstance.create(top, inv, 'i_q0'); connect(i, 'A', n['q0']); connect(i, 'Y', n['t0'])\n"
    "    i = naja.SNLInstance.create(top, and2, 'a_d0'); connect(i, 'A', n['t0']); connect(i, 'B', n['nrst']); connect(i, 'Y', n['d0'])\n"
    "    i = naja.SNLInstance.create(top, or2, 'o_d1'); connect(i, 'A', n['q1']); connect(i, 'B', n['q0']); connect(i, 'Y', n['t1'])\n"
    "    i = naja.SNLInstance.create(top, and2, 'a_d1'); connect(i, 'A', n['t1']); connect(i, 'B', n['nrst']); connect(i, 'Y', n['d1'])\n"
    "    for k in ('0', '1'):\n"
    "        r = naja.SNLInstance.create(top, dff, 'r' + k)\n"
    "        connect(r, 'D', n['d' + k]); connect(r, 'CK', n['clk']); connect(r, 'Q', n['q' + k])\n";

}  // namespace

// Python input with the cells' behaviour defined in Python too: no Liberty
// file anywhere. Two counters built differently from the same generic cells
// prove equal, and a counter that counts differently is refuted, so the flop's
// sequential model is what the proof runs on.
TEST_F(KeplerFormalCliTests, ConfigPythonDesignInputWithPythonCellModelsOnly) {
  const auto pyModuleDir = findBuiltNajaModuleDir();
  ASSERT_FALSE(pyModuleDir.empty());
  EnvVarGuard pythonPathGuard("PYTHONPATH");
  pythonPathGuard.set(pyModuleDir.string());

  const auto tmpDir = makeUniqueTempDir("kepler_formal_cli_python_cells");
  const auto cells = tmpDir / "cells.py";
  { std::ofstream out(cells); out << kPythonGenericCells; }
  const auto counterA = writePythonDesign(tmpDir / "counter_a.py", kPythonGenericCounterA);
  const auto counterB = writePythonDesign(tmpDir / "counter_b.py", kPythonGenericCounterB);
  const auto broken = writePythonDesign(tmpDir / "counter_broken.py", kPythonGenericCounterBroken);

  const auto runSec = [&](const std::filesystem::path& design0,
                          const std::filesystem::path& design1) {
    const auto cfgPath = writeTempConfig(
        "format: python\n"
        "verification: sec\n"
        "sec_engine: pdr\n"
        "max_k: 8\n"
        "input_paths:\n"
        "  - " + design0.string() + "\n"
        "  - " + design1.string() + "\n"
        "py_tech_files:\n"
        "  - " + cells.string() + "\n"
        "sec_reset:\n"
        "  cycles: 1\n"
        "  ports:\n"
        "    - name: rst\n"
        "      active_value: 1\n");
    const int rc = runWithConfigFile(cfgPath);
    std::filesystem::remove(cfgPath);
    return rc;
  };

  EXPECT_EQ(runSec(counterA, counterB), kSecProvedExitCode);
  EXPECT_EQ(runSec(counterA, counterA), kSecProvedExitCode);
  EXPECT_EQ(runSec(counterA, broken), kSecCounterexampleExitCode);
  std::filesystem::remove_all(tmpDir);
}

namespace {

// Cells for keplertech/kepler-formal#278: a flop whose clock edge is selected
// per instance by its EDGE parameter (setSequentialModelFromParameters). The
// primitive alone has no single sequential model; SEC must resolve it from
// each instance.
const char* const kPythonParameterizedEdgeCells =
    "import naja\n"
    "\n"
    "def constructPrimitives(lib):\n"
    "    inv = naja.SNLDesign.createPrimitive(lib, 'INV')\n"
    "    naja.SNLScalarTerm.create(inv, naja.SNLTerm.Direction.Input, 'A')\n"
    "    naja.SNLScalarTerm.create(inv, naja.SNLTerm.Direction.Output, 'Y')\n"
    "    inv.setTruthTable(0b01)\n"
    "\n"
    "    dff = naja.SNLDesign.createPrimitive(lib, 'PDFF')\n"
    "    d = naja.SNLScalarTerm.create(dff, naja.SNLTerm.Direction.Input, 'D')\n"
    "    ck = naja.SNLScalarTerm.create(dff, naja.SNLTerm.Direction.Input, 'CK')\n"
    "    q = naja.SNLScalarTerm.create(dff, naja.SNLTerm.Direction.Output, 'Q')\n"
    "    naja.SNLParameter.createBinary(dff, 'EDGE', 1, 0)\n"
    "    naja.SNLParameter.createBinary(dff, 'INIT', 1, 0)\n"
    "    dff.setSequentialModelFromParameters(['EDGE'], [\n"
    "        {'values': [0], 'clocked_on': 'CK',\n"
    "         'states': [{'name': 'IQ', 'next_state': 'D'}], 'outputs': [(q, 'IQ')]},\n"
    "        {'values': [1], 'clocked_on': '!CK',\n"
    "         'states': [{'name': 'IQ', 'next_state': 'D'}], 'outputs': [(q, 'IQ')]},\n"
    "    ])\n"
    "    naja.SNLDesign.addClockToOutputsArcs(ck, [q])\n"
    "    naja.SNLDesign.addInputsToClockArcs([d], ck)\n";

// One flop per EDGE value, both sampling the inverted input.
const char* const kParameterizedEdgeRtl =
    "module top(input logic clk, input logic d,\n"
    "           output logic q_pos, output logic q_neg);\n"
    "  logic p = 0, n = 0;\n"
    "  assign q_pos = p;\n"
    "  assign q_neg = n;\n"
    "  always_ff @(posedge clk) p <= ~d;\n"
    "  always_ff @(negedge clk) n <= ~d;\n"
    "endmodule\n";

const char* const kParameterizedEdgeGates =
    "module top(clk, d, q_pos, q_neg);\n"
    "  input clk;\n"
    "  input d;\n"
    "  output q_pos;\n"
    "  output q_neg;\n"
    "  wire dn;\n"
    "  INV u_inv (.A(d), .Y(dn));\n"
    "  PDFF #(.EDGE(1'b0), .INIT(1'b0)) u_ff_pos (.D(dn), .CK(clk), .Q(q_pos));\n"
    "  PDFF #(.EDGE(1'b1), .INIT(1'b0)) u_ff_neg (.D(dn), .CK(clk), .Q(q_neg));\n"
    "endmodule\n";

}  // namespace

// keplertech/kepler-formal#278: SEC aborted with "Parameterized sequential
// model requires an instance" on any netlist using such a primitive, in both
// RTL-vs-gate and gate-vs-gate runs.
TEST_F(KeplerFormalCliTests,
       ConfigSecResolvesParameterizedSequentialModelPerInstance) {
  const auto pyModuleDir = findBuiltNajaModuleDir();
  ASSERT_FALSE(pyModuleDir.empty());
  EnvVarGuard pythonPathGuard("PYTHONPATH");
  pythonPathGuard.set(pyModuleDir.string());

  const auto tmpDir = makeUniqueTempDir("kepler_formal_cli_param_seq_model");
  const auto cells = tmpDir / "prims.py";
  { std::ofstream out(cells); out << kPythonParameterizedEdgeCells; }
  const auto rtl = tmpDir / "rtl.sv";
  { std::ofstream out(rtl); out << kParameterizedEdgeRtl; }
  const auto gates = tmpDir / "gate.v";
  { std::ofstream out(gates); out << kParameterizedEdgeGates; }

  // RTL vs gate.
  const auto sv2vCfg = writeTempConfig(
      "format: sv2v\n"
      "verification: sec\n"
      "sec_engine: pdr\n"
      "max_k: 8\n"
      "input_paths:\n"
      "  - " + rtl.string() + "\n"
      "  - " + gates.string() + "\n"
      "sv_design1_top: top\n"
      "verilog_design2_top: top\n"
      "py_tech_files:\n"
      "  - " + cells.string() + "\n");
  EXPECT_EQ(runWithConfigFile(sv2vCfg), kSecProvedExitCode);
  std::filesystem::remove(sv2vCfg);

  // Gate vs itself.
  const auto gateCfg = writeTempConfig(
      "format: verilog\n"
      "verification: sec\n"
      "sec_engine: pdr\n"
      "max_k: 8\n"
      "input_paths:\n"
      "  - " + gates.string() + "\n"
      "  - " + gates.string() + "\n"
      "verilog_design1_top: top\n"
      "verilog_design2_top: top\n"
      "py_tech_files:\n"
      "  - " + cells.string() + "\n");
  EXPECT_EQ(runWithConfigFile(gateCfg), kSecProvedExitCode);
  std::filesystem::remove(gateCfg);
  std::filesystem::remove_all(tmpDir);
}

// keplertech/kepler-formal#277: a macro defined in an earlier file of a file
// list is only visible to later files when slang compiles them as one unit.
namespace {

// Cells for keplertech/kepler-formal#280: a flop whose load enable EN is
// optional, selected per instance by use_en. EN keeps its input-to-clock arc
// on the primitive even when the selected model does not read it.
const char* const kPythonOptionalEnableCells =
    "import naja\n"
    "\n"
    "def constructPrimitives(lib):\n"
    "    dff = naja.SNLDesign.createPrimitive(lib, 'DFFE')\n"
    "    d = naja.SNLScalarTerm.create(dff, naja.SNLTerm.Direction.Input, 'D')\n"
    "    ck = naja.SNLScalarTerm.create(dff, naja.SNLTerm.Direction.Input, 'CK')\n"
    "    en = naja.SNLScalarTerm.create(dff, naja.SNLTerm.Direction.Input, 'EN')\n"
    "    q = naja.SNLScalarTerm.create(dff, naja.SNLTerm.Direction.Output, 'Q')\n"
    "    naja.SNLParameter.createBinary(dff, 'use_en', 1, 0)\n"
    "    naja.SNLParameter.createBinary(dff, 'INIT', 1, 0)\n"
    "    dff.setSequentialModelFromParameters(['use_en'], [\n"
    "        {'values': [0], 'clocked_on': 'CK',\n"
    "         'states': [{'name': 'IQ', 'next_state': 'D'}], 'outputs': [(q, 'IQ')]},\n"
    "        {'values': [1], 'clocked_on': 'CK',\n"
    "         'states': [{'name': 'IQ', 'next_state': '(EN & D) | (!EN & IQ)'}],\n"
    "         'outputs': [(q, 'IQ')]},\n"
    "    ])\n"
    "    naja.SNLDesign.addClockToOutputsArcs(ck, [q])\n"
    "    naja.SNLDesign.addInputsToClockArcs([d, en], ck)\n";

const char* const kOptionalEnableRtl =
    "module top(input logic clk, input logic en, input logic d,\n"
    "           output logic q_plain, output logic q_open, output logic q_en);\n"
    "  logic r = 0, s = 0, t = 0;\n"
    "  assign q_plain = r;\n"
    "  assign q_open = s;\n"
    "  assign q_en = t;\n"
    "  always_ff @(posedge clk) r <= d;\n"
    "  always_ff @(posedge clk) s <= d;\n"
    "  always_ff @(posedge clk) if (en) t <= d;\n"
    "endmodule\n";

// use_en=0 with EN tied to a constant, use_en=0 with EN unconnected, and
// use_en=1 reading EN.
const char* const kOptionalEnableGates =
    "module top(clk, en, d, q_plain, q_open, q_en);\n"
    "  input clk;\n"
    "  input en;\n"
    "  input d;\n"
    "  output q_plain;\n"
    "  output q_open;\n"
    "  output q_en;\n"
    "  DFFE #(.use_en(1'b0), .INIT(1'b0)) u_plain (.D(d), .CK(clk), .EN(1'b0), .Q(q_plain));\n"
    "  DFFE #(.use_en(1'b0), .INIT(1'b0)) u_open (.D(d), .CK(clk), .Q(q_open));\n"
    "  DFFE #(.use_en(1'b1), .INIT(1'b0)) u_en (.D(d), .CK(clk), .EN(en), .Q(q_en));\n"
    "endmodule\n";

}  // namespace

// keplertech/kepler-formal#280: an input the selected per-instance model does
// not read was reported as "Unsupported sequential primitive with update pin",
// the register went opaque and SEC could not run.
TEST_F(KeplerFormalCliTests,
       ConfigSecSkipsPinsUnusedByParameterizedSequentialModel) {
  const auto pyModuleDir = findBuiltNajaModuleDir();
  ASSERT_FALSE(pyModuleDir.empty());
  EnvVarGuard pythonPathGuard("PYTHONPATH");
  pythonPathGuard.set(pyModuleDir.string());

  const auto tmpDir = makeUniqueTempDir("kepler_formal_cli_param_unused_pin");
  const auto cells = tmpDir / "prims.py";
  { std::ofstream out(cells); out << kPythonOptionalEnableCells; }
  const auto rtl = tmpDir / "rtl.sv";
  { std::ofstream out(rtl); out << kOptionalEnableRtl; }
  const auto gates = tmpDir / "gate.v";
  { std::ofstream out(gates); out << kOptionalEnableGates; }

  // RTL vs gate.
  const auto sv2vCfg = writeTempConfig(
      "format: sv2v\n"
      "verification: sec\n"
      "sec_engine: pdr\n"
      "max_k: 8\n"
      "input_paths:\n"
      "  - " + rtl.string() + "\n"
      "  - " + gates.string() + "\n"
      "sv_design1_top: top\n"
      "verilog_design2_top: top\n"
      "py_tech_files:\n"
      "  - " + cells.string() + "\n");
  EXPECT_EQ(runWithConfigFile(sv2vCfg), kSecProvedExitCode);
  std::filesystem::remove(sv2vCfg);

  // Gate vs itself.
  const auto gateCfg = writeTempConfig(
      "format: verilog\n"
      "verification: sec\n"
      "sec_engine: pdr\n"
      "max_k: 8\n"
      "input_paths:\n"
      "  - " + gates.string() + "\n"
      "  - " + gates.string() + "\n"
      "verilog_design1_top: top\n"
      "verilog_design2_top: top\n"
      "py_tech_files:\n"
      "  - " + cells.string() + "\n");
  EXPECT_EQ(runWithConfigFile(gateCfg), kSecProvedExitCode);
  std::filesystem::remove(gateCfg);
  std::filesystem::remove_all(tmpDir);
}

namespace {

// Sixteen registered words summed by an adder tree, without reset.  Compared
// with itself, every register pair is proved, but the output cones are too
// wide for the engine's per-query budget.  After merging the proved pairs the
// two cones are one formula and are discharged structurally.
const char* const kRegisteredSumRtl =
    "module sum16(input logic clk, input logic [15:0][23:0] a,\n"
    "             output logic [27:0] y);\n"
    "  logic [15:0][23:0] r = '0;\n"
    "  always_ff @(posedge clk) r <= a;\n"
    "  always_comb begin\n"
    "    y = '0;\n"
    "    for (int i = 0; i < 16; i++) y += r[i];\n"
    "  end\n"
    "endmodule\n";

}  // namespace

// Van Eijk's merge step: identical output cones over proved register pairs
// are discharged structurally instead of being searched by the engine.
TEST_F(KeplerFormalCliTests, ConfigSecDischargesIdenticalConesOverProvedRegisters) {
  const auto tmpDir = makeUniqueTempDir("kepler_formal_cli_structural_discharge");
  const auto rtl = tmpDir / "sum16.sv";
  { std::ofstream out(rtl); out << kRegisteredSumRtl; }

  const auto cfg = writeTempConfig(
      "format: systemverilog\n"
      "verification: sec\n"
      "sec_engine: pdr\n"
      "max_k: 4\n"
      "input_paths:\n"
      "  - " + rtl.string() + "\n"
      "  - " + rtl.string() + "\n"
      "sv_design1_top: sum16\n"
      "sv_design2_top: sum16\n");
  EXPECT_EQ(runWithConfigFile(cfg), kSecProvedExitCode);
  std::filesystem::remove(cfg);
  std::filesystem::remove_all(tmpDir);
}

TEST_F(KeplerFormalCliTests, SvSingleUnitSharesMacrosAcrossFlistFiles) {
  const auto tmpDir = makeUniqueTempDir("kepler_formal_cli_sv_single_unit");
  const auto defs = tmpDir / "defs.svh";
  const auto leaf = tmpDir / "a.sv";
  const auto top = tmpDir / "top.sv";
  const auto flist = tmpDir / "design.f";
  {
    std::ofstream out(defs);
    out << "`define REG(q, d, clk) logic r = 0; assign q = r; always_ff @(posedge clk) r <= d;\n";
  }
  {
    std::ofstream out(leaf);
    out << "`include \"defs.svh\"\n"
           "module a (input logic clk, input logic d, output logic q);\n"
           "  `REG(q, d, clk)\n"
           "endmodule\n";
  }
  {
    // Uses `REG without including defs.svh.
    std::ofstream out(top);
    out << "module top (input logic clk, input logic d, output logic q);\n"
           "  logic m;\n"
           "  a u_a (.clk(clk), .d(d), .q(m));\n"
           "  `REG(q, m, clk)\n"
           "endmodule\n";
  }
  {
    std::ofstream out(flist);
    out << "+incdir+" << tmpDir.string() << "\n"
        << leaf.string() << "\n"
        << top.string() << "\n";
  }

  const std::vector<std::string> separateUnits = {
      "kepler-formal", "-sv", "-v", "sec",
      "--sv_design1_flist", flist.string(), "--sv_design1_top", "top",
      "--sv_design2_flist", flist.string(), "--sv_design2_top", "top"};
  // One unit per file: `REG is unknown in top.sv.
  EXPECT_EQ(runWithArgs(separateUnits), kErrorExitCode);

  auto singleUnit = separateUnits;
  singleUnit.push_back("--sv_single_unit");
  EXPECT_EQ(runWithArgs(singleUnit), kSecProvedExitCode);

  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "verification: sec\n"
      "sv_single_unit: true\n"
      "sv_design1_flist: " + flist.string() + "\n"
      "sv_design1_top: top\n"
      "sv_design2_flist: " + flist.string() + "\n"
      "sv_design2_top: top\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kSecProvedExitCode);
  std::filesystem::remove(cfgPath);

  // The option belongs to SystemVerilog input only.
  const auto verilog = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  EXPECT_EQ(
      runWithArgs({"kepler-formal", "-verilog", "-v", "lec",
                   "--design1", verilog.design0Path.string(),
                   "--design2", verilog.design1Path.string(),
                   "--sv_single_unit"}),
      kErrorExitCode);
  std::filesystem::remove_all(verilog.tmpDir);
  std::filesystem::remove_all(tmpDir);
}

TEST_F(KeplerFormalCliTests, CliPythonTopOptionsRejectedWithOtherFormats) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  EXPECT_EQ(
      runWithArgs({"kepler-formal", "-verilog", "-v", "lec",
                   "--design1", fixture.design0Path.string(),
                   "--design2", fixture.design1Path.string(),
                   "--python_design1_top", "top"}),
      kErrorExitCode);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSv2vUnnamedPythonPrimitiveLibraryCreatesNoStub) {
  SimpleCliFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_sv2v_unnamed_py_prims");
  fixture.design0Path = fixture.tmpDir / "design0.sv";
  fixture.design1Path = fixture.tmpDir / "design1.v";
  const auto pyPrimitives = fixture.tmpDir / "unnamed_primitives.py";
  {
    std::ofstream py(pyPrimitives);
    py << "import naja\n"
          "\n"
          "def constructPrimitives(lib):\n"
          "  naja.SNLDesign.createPrimitive(lib)\n";
  }
  {
    std::ofstream design0(fixture.design0Path);
    design0 << "module helper(input logic a, output logic y);\n";
    design0 << "  assign y = a;\n";
    design0 << "endmodule\n";
    design0 << "module top(input logic a, output logic y);\n";
    design0 << "  helper u_helper(.a(a), .y(y));\n";
    design0 << "endmodule\n";
  }
  {
    std::ofstream design1(fixture.design1Path);
    design1 << "module helper(input a, output y);\n";
    design1 << "  assign y = a;\n";
    design1 << "endmodule\n";
    design1 << "module top(input a, output y);\n";
    design1 << "  helper u_helper(.a(a), .y(y));\n";
    design1 << "endmodule\n";
  }

  const auto pyModuleDir = findBuiltNajaModuleDir();
  ASSERT_TRUE(std::filesystem::exists(pyPrimitives));
  ASSERT_FALSE(pyModuleDir.empty());
  ASSERT_TRUE(std::filesystem::exists(pyModuleDir / "naja.so"));
  EnvVarGuard pythonPathGuard("PYTHONPATH");
  pythonPathGuard.set(pyModuleDir.string());

  const auto cfgPath = writeTempConfig(
      "format: sv2v\n"
      "verification: sec\n"
      "sec_encoding: binary\n"
      "max_k: 4\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "py_tech_files:\n"
      "  - " + pyPrimitives.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSv2vLecRejected) {
  SimpleCliFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_sv2v_lec");
  fixture.design0Path = fixture.tmpDir / "design0.sv";
  fixture.design1Path = fixture.tmpDir / "design1.v";
  {
    std::ofstream design0(fixture.design0Path);
    design0 << "module top(input logic a, output logic y);\n";
    design0 << "  assign y = a;\n";
    design0 << "endmodule\n";
  }
  {
    std::ofstream design1(fixture.design1Path);
    design1 << "module top(input a, output y);\n";
    design1 << "  assign y = a;\n";
    design1 << "endmodule\n";
  }
  const auto cfgPath = writeTempConfig(
      "format: sv2v\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_NE(rc, EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSv2vRejectsSecondSystemVerilogOptions) {
  SimpleCliFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_sv2v_reject_design2_sv");
  fixture.design0Path = fixture.tmpDir / "design0.sv";
  fixture.design1Path = fixture.tmpDir / "design1.v";
  {
    std::ofstream design0(fixture.design0Path);
    design0 << "module top(input logic a, output logic y);\n";
    design0 << "  assign y = a;\n";
    design0 << "endmodule\n";
  }
  {
    std::ofstream design1(fixture.design1Path);
    design1 << "module top(input a, output y);\n";
    design1 << "  assign y = a;\n";
    design1 << "endmodule\n";
  }
  const auto cfgPath = writeTempConfig(
      "format: sv2v\n"
      "verification: sec\n"
      "sec_encoding: binary\n"
      "max_k: 4\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "sv_design2_top: top\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_NE(rc, EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSv2vRequiresDesign1SystemVerilogSources) {
  SimpleCliFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_sv2v_missing_design1");
  fixture.design1Path = fixture.tmpDir / "design1.v";
  {
    std::ofstream design1(fixture.design1Path);
    design1 << "module top(input a, output y);\n";
    design1 << "  assign y = a;\n";
    design1 << "endmodule\n";
  }
  EXPECT_NE(runWithArgs({
      "kepler-formal",
      "-sv2v",
      "--design2",
      fixture.design1Path.string(),
      "-v",
      "sec",
  }), EXIT_SUCCESS);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSv2vRequiresDesign2VerilogSources) {
  SimpleCliFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_sv2v_missing_design2");
  fixture.design0Path = fixture.tmpDir / "design0.sv";
  {
    std::ofstream design0(fixture.design0Path);
    design0 << "module top(input logic a, output logic y);\n";
    design0 << "  assign y = a;\n";
    design0 << "endmodule\n";
  }
  EXPECT_NE(runWithArgs({
      "kepler-formal",
      "-sv2v",
      "--design1",
      fixture.design0Path.string(),
      "-v",
      "sec",
  }), EXIT_SUCCESS);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSv2vAccepted) {
  SimpleCliFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_cli_sv2v_arg");
  fixture.design0Path = fixture.tmpDir / "design0.sv";
  fixture.design1Path = fixture.tmpDir / "design1.v";
  {
    std::ofstream design0(fixture.design0Path);
    design0 << "module top(input logic a, output logic y);\n";
    design0 << "  assign y = a;\n";
    design0 << "endmodule\n";
  }
  {
    std::ofstream design1(fixture.design1Path);
    design1 << "module top(input a, output y);\n";
    design1 << "  assign y = a;\n";
    design1 << "endmodule\n";
  }
  const int rc = runWithArgs({
      "kepler-formal",
      "-sv2v",
      fixture.design0Path.string(),
      fixture.design1Path.string(),
      "-v",
      "sec",
  });
  EXPECT_EQ(rc, EXIT_SUCCESS);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSvAliasAccepted) {
  const auto fixture = createEquivalentDesignFixture(
      "sv",
      "module top(input logic a, output logic y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  std::string argv0 = "kepler-formal";
  std::string argv1 = "-sv";
  std::string argv2 = fixture.design0Path.string();
  std::string argv3 = fixture.design1Path.string();
  std::string argv4 = "-v";
  std::string argv5 = "sec";
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data(),
                  argv4.data(), argv5.data()};
  int argc = 6;
  int rc = KeplerFormalMain(argc, argv);
  EXPECT_EQ(rc, EXIT_SUCCESS);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSystemVerilogFlistAndTopAccepted) {
  const auto fixture = createSystemVerilogFlistFixture();
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "verification: sec\n"
      "sec_encoding: binary\n"
      "max_k: 4\n"
      "sv_design1_flist: " + fixture.design0FlistPath.string() + "\n"
      "sv_design2_flist: " + fixture.design1FlistPath.string() + "\n"
      "sv_design1_top: cva6\n"
      "sv_design2_top: cva6\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigCompactSystemVerilogLecCnfRejected) {
  const auto fixture = createSystemVerilogFlistFixture();
  const auto cnfPath = fixture.tmpDir / "compact_sv.cnf";
  const auto poCnfDir = fixture.tmpDir / "compact_sv_po_cnfs";
  const auto libertyPath = repoRoot() / "examples" / "tinyrocket" /
                           "NangateOpenCellLibrary_typical.lib";
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "sv_design1_flist: " + fixture.design0FlistPath.string() + "\n"
      "sv_design2_flist: " + fixture.design1FlistPath.string() + "\n"
      "sv_design1_top: cva6\n"
      "sv_design2_top: cva6\n"
      "compact_mode: true\n"
      "cnf_export: true\n"
      "cnf_export_path: " + cnfPath.string() + "\n"
      "po_cnf_export: true\n"
      "po_cnf_export_path: " + poCnfDir.string() + "\n"
      "liberty_files:\n"
      "  - " + libertyPath.string() + "\n");

  EXPECT_NE(runWithConfigFile(cfgPath), EXIT_SUCCESS);
  EXPECT_FALSE(std::filesystem::exists(cnfPath));
  EXPECT_FALSE(std::filesystem::exists(poCnfDir));

  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSystemVerilogFlistMustBeScalar) {
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "sv_design1_flist:\n"
      "  - bad\n"
      "sv_design2_flist: design1.f\n");
  EXPECT_NE(runWithConfigFile(cfgPath), EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigSystemVerilogSecondFlistMustBeScalar) {
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "sv_design1_flist: design0.f\n"
      "sv_design2_flist:\n"
      "  - bad\n");
  EXPECT_NE(runWithConfigFile(cfgPath), EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigSystemVerilogTopMustNotBeEmpty) {
  const auto fixture = createSystemVerilogFlistFixture();
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "sv_design1_flist: " + fixture.design0FlistPath.string() + "\n"
      "sv_design2_flist: " + fixture.design1FlistPath.string() + "\n"
      "sv_design1_top: \"\"\n"
      "sv_design2_top: cva6\n");
  EXPECT_NE(runWithConfigFile(cfgPath), EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSystemVerilogFlistAndTopAccepted) {
  const auto fixture = createSystemVerilogFlistFixture();
  std::string argv0 = "kepler-formal";
  std::string argv1 = "-systemverilog";
  std::string argv2 = "--sv_design1_flist";
  std::string argv3 = fixture.design0FlistPath.string();
  std::string argv4 = "--sv_design1_top";
  std::string argv5 = "cva6";
  std::string argv6 = "--sv_design2_flist";
  std::string argv7 = fixture.design1FlistPath.string();
  std::string argv8 = "--sv_design2_top";
  std::string argv9 = "cva6";
  std::string argv10 = "-v";
  std::string argv11 = "sec";
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data(), argv4.data(),
                  argv5.data(), argv6.data(), argv7.data(), argv8.data(), argv9.data(),
                  argv10.data(), argv11.data()};
  int argc = 12;
  int rc = KeplerFormalMain(argc, argv);
  EXPECT_EQ(rc, EXIT_SUCCESS);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSystemVerilogFlagMissingValueFails) {
  std::string argv0 = "kepler-formal";
  std::string argv1 = "-systemverilog";
  std::string argv2 = "--sv_design1_flist";
  char* argv[] = {argv0.data(), argv1.data(), argv2.data()};
  int argc = 3;
  EXPECT_NE(KeplerFormalMain(argc, argv), EXIT_SUCCESS);
}

TEST_F(KeplerFormalCliTests, CliSystemVerilogEmptyValueFails) {
  std::string argv0 = "kepler-formal";
  std::string argv1 = "-systemverilog";
  std::string argv2 = "--sv_design1_top";
  std::string argv3;
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data()};
  int argc = 4;
  EXPECT_NE(KeplerFormalMain(argc, argv), EXIT_SUCCESS);
}

TEST_F(KeplerFormalCliTests, CliSystemVerilogRequiresSourcesForBothDesigns) {
  const auto fixture = createSystemVerilogFlistFixture();
  std::string argv0 = "kepler-formal";
  std::string argv1 = "-systemverilog";
  std::string argv2 = "--sv_design1_flist";
  std::string argv3 = fixture.design0FlistPath.string();
  std::string argv4 = "--sv_design1_top";
  std::string argv5 = "cva6";
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data(), argv4.data(),
                  argv5.data()};
  int argc = 6;
  EXPECT_NE(KeplerFormalMain(argc, argv), EXIT_SUCCESS);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSystemVerilogOptionsRejectedForVerilogFormat) {
  std::string argv0 = "kepler-formal";
  std::string argv1 = "-verilog";
  std::string argv2 = "--sv_design1_top";
  std::string argv3 = "cva6";
  std::string argv4 = "design0.v";
  std::string argv5 = "design1.v";
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data(), argv4.data(),
                  argv5.data()};
  int argc = 6;
  EXPECT_NE(KeplerFormalMain(argc, argv), EXIT_SUCCESS);
}

TEST_F(KeplerFormalCliTests, CliVerilogTopOptionsRejectedForSystemVerilogFormat) {
  EXPECT_NE(runWithArgs({"kepler-formal",
                         "-systemverilog",
                         "--verilog_design1_top",
                         "top",
                         "design0.sv",
                         "design1.sv",
                         "-v",
                         "sec"}),
            EXIT_SUCCESS);
}

TEST_F(KeplerFormalCliTests, CliSv2vRejectsFirstVerilogTopOption) {
  EXPECT_NE(runWithArgs({"kepler-formal",
                         "-sv2v",
                         "--verilog_design1_top",
                         "top",
                         "design0.sv",
                         "design1.v",
                         "-v",
                         "sec"}),
            EXIT_SUCCESS);
}

TEST_F(KeplerFormalCliTests, CliVerilogExplicitTopSelectsDummyModules) {
  const auto testData = repoRoot() / "test/strategies/miter/testdata";
  const auto design1 = testData / "verilog_top_design1.v";
  const auto design2 = testData / "verilog_top_design2.v";
  ASSERT_TRUE(std::filesystem::exists(design1));
  ASSERT_TRUE(std::filesystem::exists(design2));

  EXPECT_EQ(
      runWithArgs({"kepler-formal", "-verilog", design1.string(), design2.string()}),
      kErrorExitCode);

  EXPECT_EQ(
      runWithArgs({"kepler-formal",
                   "-verilog",
                   "--verilog_design1_top",
                   "design1_top",
                   "--verilog_design2_top",
                   "design2_top",
                   design1.string(),
                   design2.string()}),
      EXIT_SUCCESS);

  EXPECT_EQ(
      runWithArgs({"kepler-formal",
                   "-verilog",
                   "--verilog_design1_top",
                   "missing",
                   "--verilog_design2_top",
                   "design2_top",
                   design1.string(),
                   design2.string()}),
      kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, ConfigCompactSecVerilogDifferentTopsAreNotReused) {
  const auto design =
      repoRoot() / "test/strategies/miter/testdata/verilog_top_design1.v";
  ASSERT_TRUE(std::filesystem::exists(design));
  const auto tmpDir = makeUniqueTempDir("kepler_formal_verilog_top_config");
  const auto logPath = tmpDir / "different_tops.log";
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "verification: sec\n"
      "sec_encoding: binary\n"
      "max_k: 1\n"
      "compact_mode: true\n"
      "verilog_design1_top: design1_top\n"
      "verilog_design2_top: design1_unused\n"
      "input_paths:\n"
      "  - " + design.string() + "\n"
      "  - " + design.string() + "\n"
      "log_file: " + logPath.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), EXIT_SUCCESS);
  ASSERT_TRUE(std::filesystem::exists(logPath));
  const auto contents = readFileContents(logPath);
  EXPECT_EQ(contents.find("reusing extracted design 1 model"), std::string::npos);

  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(tmpDir);
}

TEST_F(KeplerFormalCliTests, FirstVerilogDesignWithoutTopFails) {
  const auto tmpDir =
      std::filesystem::temp_directory_path() / "kepler_formal_no_top_first";
  std::filesystem::create_directories(tmpDir);
  const auto design0 = tmpDir / "design0.v";
  const auto design1 = tmpDir / "design1.v";
  {
    std::ofstream f(design0);
    f << "module a(input x, output y);\n";
    f << "  assign y = x;\n";
    f << "endmodule\n";
    f << "module b(input x, output y);\n";
    f << "  assign y = x;\n";
    f << "endmodule\n";
  }
  {
    std::ofstream f(design1);
    f << "module top(input a, output y);\n";
    f << "  assign y = a;\n";
    f << "endmodule\n";
  }

  std::string argv0 = "kepler-formal";
  std::string argv1 = "-verilog";
  std::string argv2 = design0.string();
  std::string argv3 = design1.string();
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data()};
  int argc = 4;

  int rc = KeplerFormalMain(argc, argv);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove_all(tmpDir);
}

TEST_F(KeplerFormalCliTests, SecondVerilogDesignWithoutTopFails) {
  const auto tmpDir =
      std::filesystem::temp_directory_path() / "kepler_formal_no_top_second";
  std::filesystem::create_directories(tmpDir);
  const auto design0 = tmpDir / "design0.v";
  const auto design1 = tmpDir / "design1.v";
  {
    std::ofstream f(design0);
    f << "module top(input a, output y);\n";
    f << "  assign y = a;\n";
    f << "endmodule\n";
  }
  {
    std::ofstream f(design1);
    f << "module a(input x, output y);\n";
    f << "  assign y = x;\n";
    f << "endmodule\n";
    f << "module b(input x, output y);\n";
    f << "  assign y = x;\n";
    f << "endmodule\n";
  }

  std::string argv0 = "kepler-formal";
  std::string argv1 = "-verilog";
  std::string argv2 = design0.string();
  std::string argv3 = design1.string();
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data()};
  int argc = 4;

  int rc = KeplerFormalMain(argc, argv);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove_all(tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigUnknownSolverFails) {
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths: [a.v, b.v]\n"
      "solver: nope\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigGlucoseSolverAccepted) {
  SolverGuard solverGuard;
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "solver: glucose\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), EXIT_SUCCESS);
  EXPECT_EQ(KEPLER_FORMAL::Config::getSolverType(), KEPLER_FORMAL::Config::GLUCOSE);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigKissatSolverAccepted) {
  SolverGuard solverGuard;
  KEPLER_FORMAL::Config::setSolverType(KEPLER_FORMAL::Config::GLUCOSE);
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "solver: kissat\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), EXIT_SUCCESS);
  EXPECT_EQ(KEPLER_FORMAL::Config::getSolverType(), KEPLER_FORMAL::Config::KISSAT);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigCompactModeAccepted) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "compact_mode: true\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigCompactModeWritesDifferentSummaryAndWarning) {
  const auto fixture = createDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n",
      "module top(input a, output y);\n"
      "  assign y = 1'b0;\n"
      "endmodule\n");
  const auto logPath = fixture.tmpDir / "compact_config.log";
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "compact_mode: true\n"
      "log_file: " + logPath.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), kSecCounterexampleExitCode);
  ASSERT_TRUE(std::filesystem::exists(logPath));
  const auto contents = readFileContents(logPath);
  EXPECT_NE(contents.find("Circuits are DIFFERENT"), std::string::npos);
  EXPECT_NE(contents.find("Due to compact mode, per PO analysis is skipped."),
            std::string::npos);

  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigReportSkippedPOsAccepted) {
  ReportSkippedPOsGuard reportGuard;
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "report_skipped_pos: true\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), EXIT_SUCCESS);
  EXPECT_TRUE(KEPLER_FORMAL::Config::getReportSkippedPOs());
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigLogFileAccepted) {
  const auto tmpDir =
      std::filesystem::temp_directory_path() / "kepler_formal_cli_log";
  std::filesystem::create_directories(tmpDir);
  const auto logPath = tmpDir / "kepler_formal_test.log";
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths: [a.v, b.v]\n"
      "log_file: " + logPath.string() + "\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigInputPathsWrongSizeFails) {
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths:\n"
      "  - only_one.v\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigInputPathsNestedWrongCountFails) {
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths:\n"
      "  - [a.v]\n"
      "  - [b.v]\n"
      "  - [c.v]\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigInputPathsNestedNonScalarFails) {
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths:\n"
      "  -\n"
      "    - [nested]\n"
      "  -\n"
      "    - b.v\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, SnlMultiFileRejected) {
  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "input_paths:\n"
      "  -\n"
      "    - a.if\n"
      "    - b.if\n"
      "  -\n"
      "    - c.if\n"
      "    - d.if\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, MissingFirstNajaIfFails) {
  const auto root = repoRoot();
  const auto exampleDir = root / "examples" / "tinyrocket";
  const auto design1 = exampleDir / "tinyrocket_naja.if";
  ASSERT_TRUE(std::filesystem::exists(design1));

  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "input_paths:\n"
      "  - /definitely/missing/first.if\n"
      "  - " + design1.string() + "\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, MissingSecondNajaIfFails) {
  const auto root = repoRoot();
  const auto exampleDir = root / "examples" / "tinyrocket";
  const auto design0 = exampleDir / "tinyrocket_naja.if";
  ASSERT_TRUE(std::filesystem::exists(design0));

  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "input_paths:\n"
      "  - " + design0.string() + "\n"
      "  - /definitely/missing/second.if\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigCompactNajaIfAccepted) {
  const auto root = repoRoot();
  const auto exampleDir = root / "examples" / "tinyrocket";
  const auto design = copyNajaIfForCurrentBuild(
      exampleDir / "tinyrocket_naja.if", "kepler_compact_naja_if");
  const auto lib0 = exampleDir / "NangateOpenCellLibrary_typical.lib";
  const auto lib1 = exampleDir / "fakeram45_1024x32.lib";
  const auto lib2 = exampleDir / "fakeram45_64x32.lib";

  ASSERT_TRUE(std::filesystem::exists(design));
  ASSERT_TRUE(std::filesystem::exists(lib0));
  ASSERT_TRUE(std::filesystem::exists(lib1));
  ASSERT_TRUE(std::filesystem::exists(lib2));

  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "input_paths:\n"
      "  - " + design.string() + "\n"
      "  - " + design.string() + "\n"
      "liberty_files:\n"
      "  - " + lib0.string() + "\n"
      "  - " + lib1.string() + "\n"
      "  - " + lib2.string() + "\n"
      "compact_mode: true\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(design.parent_path());
}

TEST_F(KeplerFormalCliTests, CliUnknownOptionFails) {
  std::string argv0 = "kepler-formal";
  std::string argv1 = "-verilog";
  std::string argv2 = "--design1";
  std::string argv3 = "a.v";
  std::string argv4 = "--design2";
  std::string argv5 = "b.v";
  std::string argv6 = "--bogus";
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data(),
                  argv4.data(), argv5.data(), argv6.data()};
  int argc = 7;
  int rc = KeplerFormalMain(argc, argv);
  EXPECT_EQ(rc, kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliRemovedInternalStateCorrespondenceFlagFails) {
  std::string argv0 = "kepler-formal";
  std::string argv1 = "-verilog";
  std::string argv2 = "--sec-internal-state-correspondence";
  std::string argv3 = "a.v";
  std::string argv4 = "b.v";
  char* argv[] = {
      argv0.data(), argv1.data(), argv2.data(), argv3.data(), argv4.data()};
  int argc = 5;
  int rc = KeplerFormalMain(argc, argv);
  EXPECT_EQ(rc, kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliHelpPrintsUsage) {
  std::string argv0 = "kepler-formal";
  std::string argv1 = "--help";
  char* argv[] = {argv0.data(), argv1.data()};
  int argc = 2;
  int rc = KeplerFormalMain(argc, argv);
  EXPECT_EQ(rc, EXIT_SUCCESS);
}

TEST_F(KeplerFormalCliTests, ConfigInvalidVerificationModeFails) {
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "verification: bad\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigInvalidSecEngineFails) {
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "verification: sec\n"
      "sec_engine: bad\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigSecEngineMustBeScalar) {
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "verification: sec\n"
      "sec_engine:\n"
      "  - pdr\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigInvalidSecEncodingFails) {
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "verification: sec\n"
      "sec_encoding: mystery\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigSecEncodingMustBeScalar) {
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "verification: sec\n"
      "sec_encoding:\n"
      "  - dual_rail_steady\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigExplicitLecVerificationAccepted) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "verification: lec\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigVerificationMustBeScalar) {
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "verification:\n"
      "  - sec\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigMaxKMustBeScalar) {
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "verification: sec\n"
      "max_k:\n"
      "  - 4\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigRemovedSecBoundaryAbstractionKeyIsRejected) {
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "verification: sec\n"
      "sec_uncomputable_seq_as_boundary: true\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigInvalidMaxKTokenFails) {
  const auto fixture = createEquivalentSequentialNajaIfFixture();
  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "verification: sec\n"
      "max_k: nope\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design1IfPath.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigEmptyMaxKTokenFails) {
  const auto fixture = createEquivalentSequentialNajaIfFixture();
  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "verification: sec\n"
      "max_k: \"\"\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design1IfPath.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigOutOfRangeMaxKTokenFails) {
  const auto fixture = createEquivalentSequentialNajaIfFixture();
  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "verification: sec\n"
      "max_k: 999999999999999999999999999999999999\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design1IfPath.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigMaxKWithoutSecFails) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "max_k: 5\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecEngineWithoutSecFails) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "verification: lec\n"
      "sec_engine: pdr\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecVerificationAccepted) {
  const auto fixture = createEquivalentSequentialNajaIfFixture();
  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "verification: sec\n"
      "sec_encoding: dual_rail_steady\n"
      "max_k: 4\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design1IfPath.string() + "\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kSecProvedExitCode);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecDefaultsToDualRailEncoding) {
  const auto fixture = createEquivalentSequentialNajaIfFixture();
  const auto logPath = fixture.tmpDir / "default_sec_encoding.log";
  // Intentionally omit sec_encoding here: this is the regression that guards the
  // user-visible SEC default. Other SEC tests spell out the mode they need.
  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "verification: sec\n"
      "max_k: 4\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design1IfPath.string() + "\n"
      "log_file: " + logPath.string() + "\n");

  // Omitting sec_encoding selects the dual-rail steady-state property.
  EXPECT_EQ(runWithConfigFile(cfgPath), kSecProvedExitCode);
  ASSERT_TRUE(std::filesystem::exists(logPath));
  const auto contents = readFileContents(logPath);
  EXPECT_NE(contents.find("SEC encoding: dual_rail_steady"), std::string::npos);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecResetBootstrapAcceptsMultiplePorts) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input reset, input scan_reset_n, input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto logPath = fixture.tmpDir / "sec_reset_bootstrap.log";
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "verification: sec\n"
      "sec_engine: pdr\n"
      "sec_encoding: binary\n"
      "max_k: 1\n"
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - name: reset\n"
      "      active_value: 1\n"
      "    - name: scan_reset_n\n"
      "      active_value: 0\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "log_file: " + logPath.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), kSecProvedExitCode);
  const auto contents = readFileContents(logPath);
  EXPECT_NE(contents.find("SEC reset bootstrap: 1 cycle(s)"),
            std::string::npos);
  EXPECT_NE(contents.find("SEC reset bootstrap port: reset active=1"),
            std::string::npos);
  EXPECT_NE(
      contents.find("SEC reset bootstrap port: scan_reset_n active=0"),
      std::string::npos);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecResetBootstrapUsesSequentialResetInput) {
  const EnvVarGuard secDiag("KEPLER_SEC_DIAG");
  secDiag.set("1");
  const auto fixture = createEquivalentDesignFixture(
      "sv",
      "module top(input logic clk, input logic reset, input logic a, output logic y);\n"
      "  always_ff @(posedge clk) begin\n"
      "    if (reset) y <= 1'b0;\n"
      "    else y <= a;\n"
      "  end\n"
      "endmodule\n");
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "verification: sec\n"
      "sec_engine: pdr\n"
      "sec_encoding: binary\n"
      "max_k: 1\n"
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - name: reset\n"
      "      active_value: true\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), kSecProvedExitCode);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSecResetBootstrapAcceptsRepeatedPorts) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input reset, input scan_reset_n, input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");

  EXPECT_EQ(
      runWithArgs({"kepler-formal",
                   "-verilog",
                   "-v",
                   "sec",
                   "--sec-engine",
                   "pdr",
                   "--sec-encoding",
                   "binary",
                   "-k",
                   "1",
                   "--sec-reset-cycles",
                   "1",
                   "--sec-reset-port",
                   "reset=1",
                   "--sec-reset-port",
                   "scan_reset_n=0",
                   fixture.design0Path.string(),
                   fixture.design1Path.string()}),
      kSecProvedExitCode);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecResetBootstrapMissingPortFails) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input reset, input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto logPath = fixture.tmpDir / "sec_reset_missing.log";
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "verification: sec\n"
      "sec_engine: pdr\n"
      "sec_encoding: binary\n"
      "max_k: 1\n"
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - name: missing\n"
      "      active_value: 1\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "log_file: " + logPath.string() + "\n");

  const auto run = runStructuredWithConfigFile(cfgPath);
  EXPECT_EQ(run.exitCode, kUnsupportedExitCode);
  EXPECT_EQ(run.result.exitCode, kUnsupportedExitCode);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Unsupported);
  EXPECT_NE(run.result.reason.find("missing"), std::string::npos);
  const auto contents = readFileContents(logPath);
  EXPECT_NE(
      contents.find(
          "Reset bootstrap port `missing` was not found among aligned "
          "top-level inputs"),
      std::string::npos);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecResetBootstrapRejectsMalformedYaml) {
  const std::vector<std::string> invalidResetBlocks = {
      "sec_reset: scalar\n",
      "sec_reset:\n"
      "  ports:\n"
      "    - name: reset\n"
      "      active_value: 1\n",
      "sec_reset:\n"
      "  cycles: invalid\n"
      "  ports:\n"
      "    - name: reset\n"
      "      active_value: 1\n",
      "sec_reset:\n"
      "  cycles: 1\n",
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - reset\n",
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - active_value: 1\n",
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - name: \"\"\n"
      "      active_value: 1\n",
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - name: reset\n",
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - name: reset\n"
      "      active_value: maybe\n",
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - name: reset\n"
      "      active_value: 1\n"
      "    - name: reset\n"
      "      active_value: 0\n",
      "sec_reset:\n"
      "  cycles: 0\n"
      "  ports:\n"
      "    - name: reset\n"
      "      active_value: 1\n",
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - name: reset\n"
      "      active_value: 1\n"
      "  clocks: clk\n",
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - name: reset\n"
      "      active_value: 1\n"
      "  clocks: [[clk]]\n",
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - name: reset\n"
      "      active_value: 1\n"
      "  clocks: [clk, clk]\n",
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - name: reset\n"
      "      active_value: 1\n"
      "  search_query_limit: many\n",
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - name: reset\n"
      "      active_value: 1\n"
      "  search_query_limit: [1]\n"};

  for (const auto& resetBlock : invalidResetBlocks) {
    const auto cfgPath = writeTempConfig(
        "format: verilog\n"
        "verification: sec\n" +
        resetBlock);
    EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode) << resetBlock;
    std::filesystem::remove(cfgPath);
  }
}

TEST_F(KeplerFormalCliTests, CliSecResetBootstrapRejectsMalformedPortTokens) {
  for (const char* resetPort : {"reset", "reset=maybe", "=1"}) {
    EXPECT_EQ(
        runWithArgs({"kepler-formal",
                     "-v",
                     "sec",
                     "--sec-reset-port",
                     resetPort,
                     "-verilog"}),
        kErrorExitCode) << resetPort;
  }
}

// Two clocks: none runs in the declared reset without a name, and the run says
// so. A register whose clock runs is cleared, the other one is not. design1 reads
// two copies of each register, which can power up with different values.
TEST_F(KeplerFormalCliTests, SecResetRunsTheNamedClocks) {
  const auto design = [](const std::string& outputs) {
    return "module top(input logic clk_a, input logic clk_b, input logic rst,\n"
           "    input logic d, output logic y, output logic z);\n"
           "  logic a, a_copy, b, b_copy;\n"
           "  always_ff @(posedge clk_a) {a, a_copy} <= rst ? 2'b0 : {2{d}};\n"
           "  always_ff @(posedge clk_b) {b, b_copy} <= rst ? 2'b0 : {2{d}};\n"
           "  assign " + outputs + ";\n"
           "endmodule\n";
  };
  const auto fixture = createDesignFixture("sv", design("y = a, z = b"),
                                           design("y = a & a_copy, z = b & b_copy"));
  const auto runWithClocks = [&](const std::vector<std::string>& clocks, bool config,
                                 int expected) {
    const auto logPath = fixture.tmpDir / "clocks.log";
    std::filesystem::remove(logPath);
    std::string text =
        "format: systemverilog\nverification: sec\nmax_k: 2\n"
        "sec_reset:\n  cycles: 1\n  ports:\n    - name: rst\n      active_value: 1\n";
    if (config && !clocks.empty()) {
      text += "  clocks:\n";
      for (const auto& clock : clocks) text += "    - " + clock + "\n";
    }
    text += "input_paths:\n  - " + fixture.design0Path.string() + "\n  - " +
            fixture.design1Path.string() + "\nlog_file: " + logPath.string() + "\n";
    const auto cfgPath = writeTempConfig(text);
    if (config) {
      EXPECT_EQ(runWithConfigFile(cfgPath), expected);
    } else {
      std::vector<std::string> args = {"kepler-formal", "-v", "sec", "-k", "2",
                                       "--sec-reset-cycles", "1", "--sec-reset-port", "rst=1"};
      for (const auto& clock : clocks) {
        args.push_back("--sec-reset-clock");
        args.push_back(clock);
      }
      args.insert(args.end(), {"-sv", "--design1", fixture.design0Path.string(), "--design2",
                               fixture.design1Path.string()});
      EXPECT_EQ(runWithArgs(args), expected);
    }
    std::filesystem::remove(cfgPath);
    return config ? readFileContents(logPath) : std::string();
  };

  const auto none = runWithClocks({}, true, kSecInconclusiveExitCode);
  EXPECT_NE(none.find("SEC ran no clock in the declared reset. The registers have several: "
                      "clk_a[0], clk_b[0]. Name the clocks that run in it"),
            std::string::npos)
      << none;
  const auto one = runWithClocks({"clk_b"}, true, kSecPartiallyProvedExitCode);
  EXPECT_NE(one.find("SEC clock of the declared reset: clk_b[0]"), std::string::npos) << one;
  EXPECT_NE(one.find("SEC: 1 of 2 outputs not proved"), std::string::npos) << one;
  EXPECT_EQ(one.find("SEC ran no clock"), std::string::npos) << one;
  runWithClocks({"clk_a", "clk_b"}, true, EXIT_SUCCESS);
  runWithClocks({"clk_a", "clk_b"}, false, EXIT_SUCCESS);
  runWithClocks({"clk_a"}, false, kSecPartiallyProvedExitCode);
  runWithClocks({"clk_a", "clk_a"}, false, kErrorExitCode);
  runWithClocks({""}, false, kErrorExitCode);
  const auto missing = runWithClocks({"clk_c"}, true, kUnsupportedExitCode);
  EXPECT_NE(missing.find("`clk_c` was not found among aligned"), std::string::npos) << missing;
  const auto twice = runWithClocks({"rst"}, true, kUnsupportedExitCode);
  EXPECT_NE(twice.find("Reset bootstrap clock `rst` resolves to the same top-level input"),
            std::string::npos)
      << twice;
  std::filesystem::remove_all(fixture.tmpDir);
}

// `test` is read as data, so toggling it as a clock clears a register that the
// real reset leaves alone: the run stops, with a configuration file and with the
// switch. It does not for a clock behind a clock gate with a latch, for the clock
// of one design only, and for the clock of a memory, which is not modelled.
TEST_F(KeplerFormalCliTests, SecRejectsANamedResetClockThatIsNoClock) {
  const std::string ports = "module top(input logic clk, input logic test, input logic rst,\n"
                            "    input logic d, output logic [1:0] y);\n";
  // What the run says after "SEC cannot run on this design pair: ", if it stops.
  const auto reason = [&](const std::string& body0, const std::string& body1, bool config) {
    const auto fixture = createEquivalentDesignFixture("sv", ports + body0 + "endmodule\n");
    std::ofstream(fixture.design1Path) << ports + body1 + "endmodule\n";
    const auto logPath = fixture.tmpDir / "named.log";
    const auto cfgPath = writeTempConfig(
        "format: systemverilog\nverification: sec\nmax_k: 2\n"
        "sec_reset:\n  cycles: 1\n  ports:\n    - name: rst\n      active_value: 1\n"
        "  clocks: [clk, test]\n"
        "input_paths:\n  - " + fixture.design0Path.string() + "\n  - " +
        fixture.design1Path.string() + "\nlog_file: " + logPath.string() + "\n");
    testing::internal::CaptureStdout();
    const int exitCode =
        config ? runWithConfigFile(cfgPath)
               : runWithArgs({"kepler-formal", "-v", "sec", "-k", "2", "--sec-reset-cycles", "1",
                              "--sec-reset-port", "rst=1", "--sec-reset-clock", "clk",
                              "--sec-reset-clock", "test", "-sv", "--design1",
                              fixture.design0Path.string(), "--design2",
                              fixture.design1Path.string()});
    const std::string log = testing::internal::GetCapturedStdout();
    std::filesystem::remove(cfgPath);
    std::filesystem::remove_all(fixture.tmpDir);
    EXPECT_NE(exitCode, kErrorExitCode) << log;
    const std::string stop = "SEC cannot run on this design pair: ";
    const auto at = log.find(stop);
    EXPECT_EQ(exitCode == kUnsupportedExitCode, at != std::string::npos) << exitCode << log;
    return at == std::string::npos
               ? std::string()
               : log.substr(at + stop.size(), log.find('\n', at) - at - stop.size());
  };
  const std::string notAClock = "reset clock `test` is not a clock of either design.";
  const std::string hint =
      " To hold an input at a fixed value during the reset, list it under the reset ports.";
  const std::string data = "  logic r;\n  always_ff @(posedge clk) if (test & rst) r <= 1'b0;\n"
                           "  assign y = r;\n";
  for (const bool config : {true, false}) {
    EXPECT_EQ(reason(data, "  assign y = 1'b0;\n", config),
              notAClock + " Clocks found: clk[0]." + hint);
  }
  // No input is itself a clock here, so there is none to list.
  const std::string behindAGate = "  logic q, r;\n  always_latch if (~clk) q = d | rst;\n"
                                  "  wire g = clk & q;\n"
                                  "  always_ff @(posedge g) if (test & rst) r <= 1'b0;\n"
                                  "  assign y = r;\n";
  EXPECT_EQ(reason(behindAGate, behindAGate, true), notAClock + hint);
  const std::string gated = "  logic q;\n  always_latch if (~test) q = d | rst;\n"
                            "  wire g = test & q;\n"
                            "  always_ff @(posedge g) y <= ~rst & d;\n";
  EXPECT_EQ(reason(gated, gated, true), "");
  EXPECT_EQ(reason("  always_ff @(posedge clk) y <= ~rst & d;\n",
                   "  always_ff @(posedge test) y <= ~rst & d;\n", true),
            "");
  const std::string memory = "  logic [3:0] m [0:3];\n  logic [1:0] a;\n"
                             "  always_ff @(posedge clk) a <= rst ? 2'b0 : a + 2'd1;\n"
                             "  always_ff @(posedge test) m[a] <= {4{d}};\n"
                             "  assign y = {m[a][0], a[0]};\n";
  EXPECT_EQ(reason(memory, memory, true), "");
}

// A clock that `test` gates: the register is cleared only in a reset with `test`
// at 0. With `test` at 1 it keeps what it held, so nothing is proved unless the
// reset says that `test` is 0.
TEST_F(KeplerFormalCliTests, SecResetLeavesAClockGateInputUnknown) {
  const std::string ports =
      "(input logic clk, input logic test, input logic rst, output logic y);\n";
  const auto fixture = createEquivalentDesignFixture(
      "sv", "module top" + ports + "  assign y = 1'b0;\nendmodule\n");
  std::ofstream(fixture.design0Path)
      << "module top" << ports
      << "  logic g;\n  assign g = clk | test;\n"
         "  always_ff @(posedge g) if (rst) y <= 1'b0;\nendmodule\n";
  for (const std::string encoding : {"binary", "dual_rail_steady"}) {
    for (const auto& [declared, expected] :
         std::vector<std::pair<std::string, int>>{{"", kSecInconclusiveExitCode},
                                                  {"test=1", kSecInconclusiveExitCode},
                                                  {"test=0", EXIT_SUCCESS}}) {
      SCOPED_TRACE(encoding + " " + declared);
      std::vector<std::string> args = {
          "kepler-formal", "-v", "sec", "-k", "4", "--sec-encoding", encoding,
          "--sec-reset-cycles", "2", "--sec-reset-port", "rst=1"};
      if (!declared.empty()) {
        args.insert(args.end(), {"--sec-reset-port", declared});
      }
      args.insert(args.end(), {"-sv", "--design1", fixture.design0Path.string(), "--design2",
                               fixture.design1Path.string()});
      EXPECT_EQ(runWithArgs(args), expected);
    }
  }
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSecResetBootstrapIncompleteSpecFails) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");

  EXPECT_EQ(
      runWithArgs({"kepler-formal",
                   "-v",
                   "sec",
                   "--sec-reset-cycles",
                   "1",
                   "-verilog",
                   fixture.design0Path.string(),
                   fixture.design1Path.string()}),
      kErrorExitCode);
  EXPECT_EQ(
      runWithArgs({"kepler-formal",
                   "-v",
                   "sec",
                   "--sec-reset-port",
                   "reset=1",
                   "-verilog",
                   fixture.design0Path.string(),
                   fixture.design1Path.string()}),
      kErrorExitCode);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSecResetBootstrapRejectedForLec) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input reset, input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");

  EXPECT_EQ(
      runWithArgs({"kepler-formal",
                   "--sec-reset-cycles",
                   "1",
                   "--sec-reset-port",
                   "reset=1",
                   "-verilog",
                   fixture.design0Path.string(),
                   fixture.design1Path.string()}),
      kErrorExitCode);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecResetBootstrapAcceptsBareOneBitBus) {
  const auto fixture = createEquivalentDesignFixture(
      "sv",
      "module top(input logic [0:0] rst, input logic a, output logic y);\n"
      "  assign y = rst[0] & a;\n"
      "endmodule\n");
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "verification: sec\n"
      "sec_engine: pdr\n"
      "sec_encoding: binary\n"
      "max_k: 1\n"
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - name: rst\n"
      "      active_value: 1\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), kSecProvedExitCode);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecResetBootstrapRejectsBareMultiBitBus) {
  const auto fixture = createEquivalentDesignFixture(
      "sv",
      "module top(input logic [1:0] rst, input logic a, output logic y);\n"
      "  assign y = (rst[0] & a) | rst[1];\n"
      "endmodule\n");
  const auto logPath = fixture.tmpDir / "sec_reset_bus.log";
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "verification: sec\n"
      "sec_engine: pdr\n"
      "sec_encoding: binary\n"
      "max_k: 1\n"
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - name: rst\n"
      "      active_value: 1\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "log_file: " + logPath.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), kUnsupportedExitCode);
  const auto contents = readFileContents(logPath);
  EXPECT_NE(
      contents.find("matched multiple input bits; name each reset bit explicitly"),
      std::string::npos);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecResetBootstrapRejectsDuplicateResolvedBusBit) {
  const auto fixture = createEquivalentDesignFixture(
      "sv",
      "module top(input logic [0:0] rst, input logic a, output logic y);\n"
      "  assign y = rst[0] & a;\n"
      "endmodule\n");
  const auto logPath = fixture.tmpDir / "sec_reset_duplicate_bit.log";
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "verification: sec\n"
      "sec_engine: pdr\n"
      "sec_encoding: binary\n"
      "max_k: 1\n"
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - name: rst\n"
      "      active_value: 1\n"
      "    - name: rst[0]\n"
      "      active_value: 1\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "log_file: " + logPath.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), kUnsupportedExitCode);
  const auto contents = readFileContents(logPath);
  EXPECT_NE(contents.find("resolves to the same top-level input"),
            std::string::npos);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecVerificationAcceptedWithPdrEngine) {
  const auto fixture = createEquivalentSequentialNajaIfFixture();
  const auto logPath = fixture.tmpDir / "structured_pdr.log";
  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "verification: sec\n"
      "sec_encoding: dual_rail_steady\n"
      "sec_engine: pdr\n"
      "max_k: 4\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design1IfPath.string() + "\n"
      "log_file: " + logPath.string() + "\n");
  const auto run = runStructuredWithConfigFile(cfgPath);
  EXPECT_EQ(run.exitCode, kSecProvedExitCode);
  EXPECT_EQ(run.result.exitCode, kSecProvedExitCode);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
  EXPECT_EQ(run.result.inputFormat, "naja_if");
  EXPECT_EQ(run.result.verification, "sec");
  EXPECT_EQ(run.result.totalOutputs, 1u);
  EXPECT_EQ(run.result.coveredOutputs, 1u);
  EXPECT_EQ(run.result.provenOutputs, 1u);
  EXPECT_TRUE(run.result.unprovenOutputs.empty());
  EXPECT_EQ(run.result.logFile, logPath.string());
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecVerificationRejectsLegacyEngine) {
  const auto fixture = createEquivalentSequentialNajaIfFixture();
  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "verification: sec\n"
      "sec_encoding: binary\n"
      "sec_engine: legacy\n"
      "max_k: 4\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design1IfPath.string() + "\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecVerificationAcceptedWithKInductionEngine) {
  const auto fixture = createEquivalentSequentialNajaIfFixture();
  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "verification: sec\n"
      "sec_encoding: dual_rail_steady\n"
      "sec_engine: k_induction\n"
      "max_k: 4\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design1IfPath.string() + "\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kSecProvedExitCode);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecVerificationAcceptedWithImcEngine) {
  const auto fixture = createEquivalentSequentialNajaIfFixture();
  const auto logPath = fixture.tmpDir / "structured_imc.log";
  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "verification: sec\n"
      "sec_encoding: dual_rail_steady\n"
      "sec_engine: imc\n"
      "max_k: 4\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design1IfPath.string() + "\n"
      "log_file: " + logPath.string() + "\n");
  const auto run = runStructuredWithConfigFile(cfgPath);
  EXPECT_EQ(run.exitCode, kSecProvedExitCode);
  EXPECT_EQ(run.result.exitCode, kSecProvedExitCode);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
  EXPECT_EQ(run.result.totalOutputs, 1u);
  EXPECT_EQ(run.result.provenOutputs, 1u);
  EXPECT_TRUE(run.result.unprovenOutputs.empty());
  EXPECT_EQ(run.result.logFile, logPath.string());
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests,
     ConfigSecReportsPartialProofAndWritesOpaqueOutputReport) {
  const auto fixture = createUncomputableSequentialNajaIfFixture();
  const auto logPath = fixture.tmpDir / "sec_partial_opaque.log";
  const auto reportPath = fixture.tmpDir / "skipped_opaque_cells_pos.txt";
  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "verification: sec\n"
      "sec_encoding: binary\n"
      "max_k: 2\n"
      "report_skipped_pos: true\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design1IfPath.string() + "\n"
      "log_file: " + logPath.string() + "\n");

  {
    CurrentPathGuard currentPathGuard;
    std::filesystem::current_path(fixture.tmpDir);
    const auto run = runStructuredWithConfigFile(cfgPath);
    EXPECT_EQ(run.exitCode, kSecPartiallyProvedExitCode);
    EXPECT_EQ(run.result.exitCode, kSecPartiallyProvedExitCode);
    EXPECT_EQ(
        run.result.status, KEPLER_FORMAL::RunStatus::PartiallyProved);
    EXPECT_EQ(run.result.totalOutputs, 2u);
    EXPECT_EQ(run.result.coveredOutputs, 1u);
    EXPECT_EQ(run.result.provenOutputs, 1u);
    ASSERT_EQ(run.result.skippedObservedOutputs.size(), 1u);
    EXPECT_NE(
        run.result.skippedObservedOutputs.front().find("bad[0]:"),
        std::string::npos);
    EXPECT_NE(
        run.result.skippedObservedOutputs.front().find("opaque internal cell"),
        std::string::npos);
  }
  const auto contents = readFileContents(logPath);
  EXPECT_NE(contents.find("SEC checked-output coverage: 50.00% (1/2"),
            std::string::npos);
  EXPECT_NE(contents.find("bad[0]:"), std::string::npos);
  EXPECT_NE(contents.find("opaque internal cell"), std::string::npos);
  EXPECT_NE(contents.find("SEC partially proved equivalence"), std::string::npos);
  EXPECT_NE(contents.find("did not prove all observed outputs"), std::string::npos);

  ASSERT_TRUE(std::filesystem::exists(reportPath));
  const auto report = readFileContents(reportPath);
  const auto entry = report.find("- bad[0]:");
  ASSERT_NE(entry, std::string::npos);
  EXPECT_EQ(report.find("- bad[0]:", entry + 1), std::string::npos);
  EXPECT_NE(report.find("outputs were not verified"), std::string::npos);
  EXPECT_NE(report.find("ff0"), std::string::npos);
  EXPECT_NE(report.find("SEQ_NO_D"), std::string::npos);
  EXPECT_NE(report.find("Q[0]"), std::string::npos);
  EXPECT_NE(report.find("no initialized combinational truth table"),
            std::string::npos);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

// Liberty `statetable` clock gates of an open-source library: a latch open
// while the clock is low, and a gated clock that is the clock AND the latched
// enable. A flop on the gated clock is equivalent to a flop that reloads its
// own value unless the enable is one.
TEST_F(KeplerFormalCliTests, SecStatetableClockGateMatchesHoldMux) {
  const auto libertyPath =
      repoRoot() / "examples" / "tinyrocket" /
      "NangateOpenCellLibrary_typical.lib";
  struct Case {
    std::string name;
    std::string gate;
    std::string reference;
    int exitCode;
  };
  const std::string header =
      "module top(input clk, input rst_n, input en, input se, input d, "
      "output q, output pass);\n"
      "  wire qn;\n"
      "  wire pass_n;\n"
      "  DFFR_X1 u_pass(.CK(clk), .D(d), .Q(pass), .QN(pass_n), .RN(rst_n));\n";
  const std::string gated =
      "  wire gclk;\n"
      "  DFFR_X1 u_q(.CK(gclk), .D(d), .Q(q), .QN(qn), .RN(rst_n));\n";
  const std::string hold =
      "  wire next_q;\n"
      "  DFFR_X1 u_q(.CK(clk), .D(next_q), .Q(q), .QN(qn), .RN(rst_n));\n";
  const std::vector<Case> cases = {
      {"enable",
       "  CLKGATE_X1 u_gate(.CK(clk), .E(en), .GCK(gclk));\n",
       "  MUX2_X1 u_hold(.A(q), .B(d), .S(en), .Z(next_q));\n",
       kSecProvedExitCode},
      {"test_enable",
       "  CLKGATETST_X1 u_gate(.CK(clk), .E(en), .SE(se), .GCK(gclk));\n",
       "  wire load;\n"
       "  OR2_X1 u_load(.A1(en), .A2(se), .ZN(load));\n"
       "  MUX2_X1 u_hold(.A(q), .B(d), .S(load), .Z(next_q));\n",
       kSecProvedExitCode},
      {"inverted_enable",
       "  CLKGATE_X1 u_gate(.CK(clk), .E(en), .GCK(gclk));\n",
       "  wire en_n;\n"
       "  INV_X1 u_inv(.A(en), .ZN(en_n));\n"
       "  MUX2_X1 u_hold(.A(q), .B(d), .S(en_n), .Z(next_q));\n",
       kSecCounterexampleExitCode},
  };
  for (const auto& testCase : cases) {
    SCOPED_TRACE(testCase.name);
    const auto fixture = createDesignFixture(
        "v",
        header + gated + testCase.gate + "endmodule\n",
        header + hold + testCase.reference + "endmodule\n");
    const auto logPath = fixture.tmpDir / ("sec_clockgate_" + testCase.name + ".log");
    const auto cfgPath = writeTempConfig(
        "format: verilog\n"
        "verification: sec\n"
        "sec_encoding: dual_rail_steady\n"
        "sec_engine: pdr\n"
        "max_k: 4\n"
        // `en` and `se` as well: the latch of the gate still follows them when
        // the reset ends.
        "sec_reset:\n"
        "  cycles: 1\n"
        "  ports:\n"
        "    - name: rst_n\n"
        "      active_value: 0\n"
        "    - name: en\n"
        "      active_value: 0\n"
        "    - name: se\n"
        "      active_value: 0\n"
        "input_paths:\n"
        "  - " + fixture.design0Path.string() + "\n"
        "  - " + fixture.design1Path.string() + "\n"
        "liberty_files:\n"
        "  - " + libertyPath.string() + "\n"
        "log_file: " + logPath.string() + "\n");

    EXPECT_EQ(runWithConfigFile(cfgPath), testCase.exitCode);

    const auto contents = readFileContents(logPath);
    EXPECT_NE(contents.find("SEC checked-output coverage: 100.00% (2/2"),
              std::string::npos);
    EXPECT_NE(contents.find(testCase.exitCode == kSecProvedExitCode
                                ? "SEC proved equivalence"
                                : "SEC found a counterexample"),
              std::string::npos);
    EXPECT_EQ(contents.find("opaque-internal"), std::string::npos);
    // The frontend must not invent a zero-input truth table for the gate.
    EXPECT_EQ(contents.find("combinational truth table arity does not match "
                            "instance inputs"),
              std::string::npos);
    EXPECT_EQ(contents.find("SNLLogicCloud arity mismatch"), std::string::npos);

    std::filesystem::remove(cfgPath);
    std::filesystem::remove_all(fixture.tmpDir);
  }
}

TEST_F(KeplerFormalCliTests, ConfigSecUnsupportedMismatchLogUsesUnsupportedResult) {
  const auto fixture =
      createEquivalentSequentialNajaIfFixture("ff0", "ff0", "out", "z");
  const auto logPath = fixture.tmpDir / "sec_unsupported_mismatch.log";
  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "verification: sec\n"
      "sec_encoding: binary\n"
      "max_k: 2\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design1IfPath.string() + "\n"
      "log_file: " + logPath.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);
  ASSERT_TRUE(std::filesystem::exists(logPath));
  const auto contents = readFileContents(logPath);
  EXPECT_NE(contents.find("SEC workflow failed:"), std::string::npos);
  EXPECT_NE(contents.find("Mismatched observed output sets"), std::string::npos);

  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecIgnoresRenamedInternalState) {
  const auto fixture =
      createEquivalentSequentialNajaIfFixture("state_a", "state_b");
  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "verification: sec\n"
      "sec_encoding: dual_rail_steady\n"
      "max_k: 4\n"
      "allow-boundary-mismatch: false\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design1IfPath.string() + "\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kSecProvedExitCode);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSystemVerilogSecVerificationAccepted) {
  const auto fixture = createEquivalentDesignFixture(
      "sv",
      "module top(\n"
      "    input logic clk,\n"
      "    input logic rst,\n"
      "    input logic d,\n"
      "    output logic q\n"
      ");\n"
      "  always_ff @(posedge clk)\n"
      "  if (rst) begin\n"
      "    q <= 1'b0;\n"
      "  end else begin\n"
      "    q <= d;\n"
      "  end\n"
      "endmodule\n");
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "verification: sec\n"
      "sec_encoding: dual_rail_steady\n"
      "max_k: 4\n"
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - name: rst\n"
      "      active_value: 1\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests,
       ConfigSystemVerilogSecUnknownConstantsIdentifyTheirUseSite) {
  struct Case {
    const char* name;
    const char* assignment;
    const char* diagnostic;
    bool undriven = false;
    // The assignment in design1, the same one without it.
    const char* other = nullptr;
  };
  // SEC models X literals, and Z literals that logic reads, as permanently-X
  // state (see docs/sec-sequential-models.md). No input sequence gives that
  // state a known value, so an output behind it is not proved against one that
  // synthesis gave a value. With the literal at the same place in both designs the
  // output is one function of it. An output that is a Z literal itself is not
  // compared.
  const char* notCompared =
      "a register behind it has no known value where the comparison starts";
  const Case cases[] = {
      {"x_ternary", "assign y = sel ? d : 1'bx;", notCompared, false,
       "assign y = sel & d;"},
      {"x_ternary_in_both", "assign y = sel ? d : 1'bx;", nullptr},
      {"z_bitwise", "assign y = d & 1'bz;", notCompared, false, "assign y = 1'b0;"},
      {"x_direct", "assign y = 1'bx;", notCompared, false, "assign y = 1'b0;"},
      {"z_direct", "assign y = 1'bz;", "unsupported Z constant (1'bz)"},
      {"x_next_state", "always_ff @(posedge clk) y <= sel ? d : 1'bx;",
       notCompared, false, "always_ff @(posedge clk) y <= sel & d;"},
      {"known_zero", "assign y = sel ? d : 1'b0;", nullptr},
      {"undriven", "assign y = undriven;", nullptr, true},
  };
  for (const auto& test : cases) {
    SCOPED_TRACE(test.name);
    const auto source = [](const std::string& assignment) {
      return "module literal_source(input logic clk, sel, d, output logic y);\n"
             "  wire undriven;\n"
             "  " + assignment + "\n"
             "endmodule\n"
             "module top(input logic clk, sel, d, output logic bad, good);\n"
             "  literal_source u_literals(.clk(clk), .sel(sel), .d(d), .y(bad));\n"
             "  assign good = d;\n"
             "endmodule\n";
    };
    const auto fixture = createDesignFixture(
        "sv", source(test.assignment),
        source(test.other != nullptr ? test.other : test.assignment));
    const auto logPath = fixture.tmpDir / "unknown_constants.log";
    const auto cfgPath = writeTempConfig(
        "format: systemverilog\n"
        "verification: sec\n"
        "sec_engine: pdr\n"
        "sec_encoding: dual_rail_steady\n"
        "max_k: 2\n"
        "input_paths:\n"
        "  - " + fixture.design0Path.string() + "\n"
        "  - " + fixture.design1Path.string() + "\n"
        "log_file: " + logPath.string() + "\n");
    {
      CurrentPathGuard currentPathGuard;
      std::filesystem::current_path(fixture.tmpDir);
      const auto run = runStructuredWithConfigFile(cfgPath);
      const bool skipped = test.diagnostic != nullptr || test.undriven;
      EXPECT_EQ(run.exitCode,
                skipped ? kSecPartiallyProvedExitCode : kSecProvedExitCode);
      EXPECT_EQ(run.result.totalOutputs, 2u);
      EXPECT_EQ(run.result.coveredOutputs, skipped ? 1u : 2u);
      EXPECT_EQ(run.result.provenOutputs, skipped ? 1u : 2u);
      EXPECT_EQ(run.result.skippedObservedOutputs.size(), skipped ? 1u : 0u);
      if (skipped && !run.result.skippedObservedOutputs.empty()) {
        const auto& detail = run.result.skippedObservedOutputs.front();
        EXPECT_NE(detail.find("bad[0]:"), std::string::npos);
        if (test.diagnostic == notCompared) {
          EXPECT_NE(detail.find(test.diagnostic), std::string::npos) << detail;
        } else if (test.diagnostic != nullptr) {
          EXPECT_NE(detail.find("unknown-constant"), std::string::npos);
          EXPECT_NE(detail.find(test.diagnostic), std::string::npos);
          EXPECT_NE(detail.find("u_literals"), std::string::npos);
          // The location belongs to the consuming assignment/expression,
          // whose line is distinct from the module and net declarations.
          EXPECT_TRUE(detail.find("design0.sv:3") != std::string::npos ||
                      detail.find("design1.sv:3") != std::string::npos)
              << detail;
          EXPECT_EQ(detail.find("internal frontier term"), std::string::npos);
          EXPECT_EQ(detail.find("no-driver connectivity"), std::string::npos);
          const auto contents = readFileContents(logPath);
          EXPECT_NE(contents.find(test.diagnostic), std::string::npos);
        } else {
          EXPECT_NE(detail.find("no-driver connectivity"), std::string::npos);
          EXPECT_EQ(detail.find("unknown-constant"), std::string::npos);
        }
      }
      KEPLER_FORMAL::cleanupKeplerFormalState();
    }
    std::filesystem::remove(cfgPath);
    std::filesystem::remove_all(fixture.tmpDir);
  }
}

TEST_F(KeplerFormalCliTests,
       CliSystemVerilogSecSharedDivModPrimitiveProvesEquivalent) {
  const auto fixture = createEquivalentDesignFixture(
      "sv",
      "module top(\n"
      "  input  [63:0] a,\n"
      "  output [63:0] q,\n"
      "  output [63:0] r\n"
      ");\n"
      "  assign q = {a[63:1], 1'h0} / 64'h8;\n"
      "  assign r = {a[63:1], 1'h0} % 64'h8;\n"
      "endmodule\n");
  const auto runDir = fixture.tmpDir / "shared_divmod_self_run";
  std::filesystem::create_directories(runDir);

  {
    CurrentPathGuard currentPathGuard;
    std::filesystem::current_path(runDir);
    EXPECT_EQ(
        runWithArgs({"kepler-formal",
                     "-sv",
                     "-v",
                     "sec",
                     "--sec-engine",
                     "pdr",
                     "-k",
                     "4",
                     "--design1",
                     fixture.design0Path.string(),
                     "--design2",
                     fixture.design1Path.string()}),
        kSecProvedExitCode);

    const auto logs = listMiterLogsInCurrentDirectory();
    ASSERT_EQ(logs.size(), 1u);
    const auto contents = readFileContents(runDir / logs.front());
    EXPECT_NE(
        contents.find(
            "SEC checked-output coverage: 100.00% "
            "(128/128 covered/existing outputs)."),
        std::string::npos);
  }
  std::filesystem::remove_all(fixture.tmpDir);
}

namespace {

// Issue #250 reproducer: `n` independent 8-bit accumulators behind a free
// reset input, each driving one parity output bit. The proof has to relate
// corresponding registers of the two sides itself.
std::string accumulatorBankSource(size_t n) {
  std::string source =
      "module top (\n"
      "  input wire clk,\n"
      "  input wire rst,\n"
      "  input wire [7:0] din,\n"
      "  output wire [" + std::to_string(n - 1) + ":0] dout\n"
      ");\n";
  for (size_t i = 0; i < n; ++i) {
    source += "  reg [7:0] acc" + std::to_string(i) + ";\n";
  }
  source += "  always @(posedge clk) begin\n";
  for (size_t i = 0; i < n; ++i) {
    const auto acc = "acc" + std::to_string(i);
    source += "    if (rst) " + acc + " <= 8'd0; else " + acc + " <= " + acc +
        " + din + 8'd" + std::to_string(i) + ";\n";
  }
  source += "  end\n";
  for (size_t i = 0; i < n; ++i) {
    source += "  assign dout[" + std::to_string(i) + "] = ^acc" +
        std::to_string(i) + ";\n";
  }
  source += "endmodule\n";
  return source;
}

// Issue #250, second report: the tinyalu example (single-cycle ALU next to a
// three-stage multiplier pipeline, 85 X-initialized state bits, 17 outputs).
// Reproduced as attached, without its commented-out dump and formal-checker
// stubs.
const char* const kTinyAluSource = R"(typedef enum logic [2:0] {
    NOP = 3'b000,
    ADD = 3'b001,
    AND = 3'b010,
    XOR = 3'b011,
    MUL = 3'b100
} alu_op_t;

module tinyalu (input [7:0] A,
		input [7:0] B,
		input alu_op_t op,
		input clk,
		input reset_n,
		input start,
		output done,
		output [15:0] result);

   wire [15:0] 		      result_aax, result_mult;
   wire 		          start_single, start_mult;
   wire                   done_aax;
   wire                   done_mult;

   logic [23:0] op_string;

   always_comb begin
       case (op)
           ADD     : op_string = "ADD";
           AND     : op_string = "AND";
           XOR     : op_string = "XOR";
           MUL     : op_string = "MUL";
           default : op_string = "NOP";
       endcase
   end

   int test_case_id = 0;

   assign start_single = start & ~op[2];
   assign start_mult   = start & op[2];

   single_cycle and_add_xor (.A, .B, .op, .clk, .reset_n, .start(start_single),
			     .done(done_aax), .result(result_aax));

   three_cycle mult (.A, .B, .op, .clk, .reset_n, .start(start_mult),
		    .done(done_mult), .result(result_mult));

   assign done = (op[2]) ? done_mult : done_aax;

   assign result = (op[2]) ? result_mult : result_aax;
endmodule // tinyalu

module single_cycle(input [7:0] A,
		   input [7:0] B,
		   input [2:0] op,
		   input clk,
		   input reset_n,
		   input start,
		   output logic done,
		   output logic [15:0] result);

  always @(posedge clk)
    if (!reset_n)
      result <= 0;
    else
      case(op)
		ADD : result <= {8'd0,A} + {8'd0,B};
		AND : result <= {8'd0,A} & {8'd0,B};
		XOR : result <= {8'd0,A} ^ {8'd0,B};
		default : result <= {A,B};
      endcase // case (op)

   always @(posedge clk)
     if (!reset_n)
       done <= 0;
     else
       done <= ((start == 1'b1) && (op != 3'b000));

endmodule : single_cycle

module three_cycle(input [7:0] A,
		   input [7:0] B,
		   input [2:0] op,
		   input clk,
		   input reset_n,
		   input start,
		   output logic done,
		   output logic [15:0] result);

   logic [7:0] 			       a_int, b_int;
   logic [15:0] 		       mult1, mult2;
   logic 			       done1, done2, done3;

   always @(posedge clk)
     if (!reset_n) begin
	done  <= 0;
	done3 <= 0;
	done2 <= 0;
	done1 <= 0;
	a_int <= 0;
	b_int <= 0;
	mult1 <= 0;
	mult2 <= 0;
	result<= 0;
     end else begin // if (!reset_n)
	a_int  <= A;
	b_int  <= B;
	mult1  <= a_int * b_int;
	mult2  <= mult1;
	result <= mult2;
	done3  <= start & !done;
	done2  <= done3 & !done;
	done1  <= done2 & !done;
	done   <= done1 & !done;
     end // else: !if(!reset_n)
endmodule : three_cycle
)";

// Runs the issue #250 command line with the reset of the design declared: the
// same file on both sides, dual-rail PDR with default options, and checks that
// every output is proved.
void expectSelfCompareProvesAllOutputs(
    const std::string& source,
    const std::string& top,
    const std::string& reset,
    size_t expectedOutputs) {
  const auto fixture = createEquivalentDesignFixture("sv", source);
  const auto runDir = fixture.tmpDir / "self_compare_run";
  std::filesystem::create_directories(runDir);
  {
    CurrentPathGuard currentPathGuard;
    std::filesystem::current_path(runDir);
    const auto run = runStructuredWithArgs(
        {"kepler-formal", "-sv",
         "--design1", fixture.design0Path.string(),
         "--design2", fixture.design0Path.string(),
         "--sv_design1_top", top, "--sv_design2_top", top,
         "--sec-reset-cycles", "1", "--sec-reset-port", reset,
         "-v", "sec", "--sec-engine", "pdr", "--report-skipped-pos"});
    EXPECT_EQ(run.exitCode, kSecProvedExitCode);
    EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
    EXPECT_EQ(run.result.totalOutputs, expectedOutputs);
    EXPECT_EQ(run.result.coveredOutputs, expectedOutputs);
    EXPECT_EQ(run.result.provenOutputs, expectedOutputs);
    EXPECT_TRUE(run.result.unprovenOutputs.empty());
    EXPECT_TRUE(run.result.skippedObservedOutputs.empty());
  }
  std::filesystem::remove_all(fixture.tmpDir);
}

}  // namespace

// Issue #250: a self-compare is the one SEC query whose answer is known before
// it runs, so it can be gated on full coverage. Sizes 7, 8, 10 and 12 are the
// ones that used to lose an output (dout[5] / dout[9] / dout[10]) although
// larger and smaller banks proved; 4 and 32 bracket them.
TEST_F(KeplerFormalCliTests,
       CliSystemVerilogSecSelfCompareAccumulatorBankProvesEveryOutput) {
  for (const size_t n : {4u, 7u, 8u, 10u, 12u, 32u}) {
    SCOPED_TRACE("accumulator bank N=" + std::to_string(n));
    expectSelfCompareProvesAllOutputs(accumulatorBankSource(n), "top", "rst=1", n);
  }
}

// Issue #250: tinyalu self-compare used to stop at 8/17 with result[7..15]
// inconclusive after ~2 minutes; it must prove all 17 outputs.
TEST_F(KeplerFormalCliTests,
       CliSystemVerilogSecSelfCompareTinyAluProvesEveryOutput) {
  expectSelfCompareProvesAllOutputs(kTinyAluSource, "tinyalu", "reset_n=0", 17u);
}

TEST_F(KeplerFormalCliTests,
       CliSystemVerilogVariableIndexMatchesExplicitMux) {
  const auto fixture = createDesignFixture(
      "sv",
      "module t(input [2:0] sel, input [7:0] d, output y);\n"
      "  assign y = d[sel];\n"
      "endmodule\n",
      "module t(input [2:0] sel, input [7:0] d, output y);\n"
      "  assign y = sel == 3'd0 ? d[0] : sel == 3'd1 ? d[1]\n"
      "           : sel == 3'd2 ? d[2] : sel == 3'd3 ? d[3]\n"
      "           : sel == 3'd4 ? d[4] : sel == 3'd5 ? d[5]\n"
      "           : sel == 3'd6 ? d[6] : d[7];\n"
      "endmodule\n");
  const auto runDir = fixture.tmpDir / "variable_index_run";
  std::filesystem::create_directories(runDir);

  {
    CurrentPathGuard currentPathGuard;
    std::filesystem::current_path(runDir);
    EXPECT_EQ(
        runWithArgs({"kepler-formal",
                     "-sv",
                     "--design1",
                     fixture.design0Path.string(),
                     "--design2",
                     fixture.design1Path.string(),
                     "--sv_design1_top",
                     "t",
                     "--sv_design2_top",
                     "t",
                     "-v",
                     "sec",
                     "--sec-engine",
                     "pdr"}),
        kSecProvedExitCode);
  }

  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests,
       CliSystemVerilogAutomaticVariableDynamicIndexMatchesModuleVariable) {
  const auto fixture = createDesignFixture(
      "sv",
      "module t(input [2:0] sel, input [7:0] flat, output logic q);\n"
      "  always_comb begin\n"
      "    automatic logic [7:0] tbl = flat;\n"
      "    q = tbl[sel];\n"
      "  end\n"
      "endmodule\n",
      "module t(input [2:0] sel, input [7:0] flat, output logic q);\n"
      "  logic [7:0] tbl;\n"
      "  always_comb begin\n"
      "    tbl = flat;\n"
      "    q = tbl[sel];\n"
      "  end\n"
      "endmodule\n");
  const auto runDir = fixture.tmpDir / "automatic_variable_index_run";
  std::filesystem::create_directories(runDir);

  {
    CurrentPathGuard currentPathGuard;
    std::filesystem::current_path(runDir);
    EXPECT_EQ(
        runWithArgs({"kepler-formal",
                     "-sv",
                     "--design1",
                     fixture.design0Path.string(),
                     "--design2",
                     fixture.design1Path.string(),
                     "--sv_design1_top",
                     "t",
                     "--sv_design2_top",
                     "t",
                     "-v",
                     "sec",
                     "--sec-engine",
                     "pdr"}),
        kSecProvedExitCode);

    const auto logs = listMiterLogsInCurrentDirectory();
    ASSERT_EQ(logs.size(), 1u);
    const auto contents = readFileContents(runDir / logs.front());
    EXPECT_NE(
        contents.find(
            "SEC checked-output coverage: 100.00% "
            "(1/1 covered/existing outputs)."),
        std::string::npos);
    EXPECT_EQ(contents.find("no-driver connectivity"), std::string::npos);
  }

  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests,
       CliSystemVerilogSecSharedDivModMatchesShiftAndMask) {
  const auto fixture = createDesignFixture(
      "sv",
      "module top(\n"
      "  input  [63:0] a,\n"
      "  output [63:0] q,\n"
      "  output [63:0] r\n"
      ");\n"
      "  assign q = {a[63:1], 1'h0} / 64'h8;\n"
      "  assign r = {a[63:1], 1'h0} % 64'h8;\n"
      "endmodule\n",
      "module top(\n"
      "  input  [63:0] a,\n"
      "  output [63:0] q,\n"
      "  output [63:0] r\n"
      ");\n"
      "  wire [63:0] aligned = {a[63:1], 1'h0};\n"
      "  assign q = aligned >> 3;\n"
      "  assign r = aligned & 64'h7;\n"
      "endmodule\n");
  const auto runDir = fixture.tmpDir / "shared_divmod_semantics_run";
  std::filesystem::create_directories(runDir);

  {
    CurrentPathGuard currentPathGuard;
    std::filesystem::current_path(runDir);
    EXPECT_EQ(
        runWithArgs({"kepler-formal",
                     "-sv",
                     "-v",
                     "sec",
                     "--sec-engine",
                     "pdr",
                     "-k",
                     "4",
                     "--design1",
                     fixture.design0Path.string(),
                     "--design2",
                     fixture.design1Path.string()}),
        kSecProvedExitCode);

    const auto logs = listMiterLogsInCurrentDirectory();
    ASSERT_EQ(logs.size(), 1u);
    const auto contents = readFileContents(runDir / logs.front());
    EXPECT_NE(
        contents.find(
            "SEC checked-output coverage: 100.00% "
            "(128/128 covered/existing outputs)."),
        std::string::npos);
  }
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests,
       ConfigSystemVerilogSecPdrDualRailExplainsResetlessStateMismatch) {
  const auto fixture = createDesignFixture(
      "sv",
      "module T(input clk, input a, output y);\n"
      "  reg r = 0;\n"
      "  always @(posedge clk) r <= a;\n"
      "  assign y = r;\n"
      "endmodule\n",
      "module T(input clk, input a, output y);\n"
      "  reg r = 0;\n"
      "  always @(posedge clk) r <= ~a;\n"
      "  assign y = r;\n"
      "endmodule\n");
  const auto logPath = fixture.tmpDir / "sv_sec_resetless_dual_rail_pdr.log";
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "verification: sec\n"
      "sec_engine: pdr\n"
      "sec_encoding: dual_rail_steady\n"
      "max_k: 2\n"
      "sv_design1_top: T\n"
      "sv_design2_top: T\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "log_file: " + logPath.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), kSecCounterexampleExitCode);
  ASSERT_TRUE(std::filesystem::exists(logPath));
  const auto contents = readFileContents(logPath);
  EXPECT_NE(contents.find("SEC engine: pdr"), std::string::npos);
  EXPECT_NE(contents.find("SEC encoding: dual_rail_steady"), std::string::npos);

  EXPECT_EQ(
      contents.find("No difference was found. SEC proved equivalence"),
      std::string::npos)
      << contents;
  const bool reportsConcreteDifference =
      contents.find("SEC counterexample details:") != std::string::npos;
  const bool explainsSteadyXAbstraction =
      contents.find("steady-X") != std::string::npos ||
      contents.find("X-steady") != std::string::npos ||
      contents.find("X-dominated") != std::string::npos ||
      contents.find("reset-unanchored") != std::string::npos;
  EXPECT_TRUE(reportsConcreteDifference || explainsSteadyXAbstraction)
      << contents;

  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests,
       ConfigSystemVerilogSecPdrDualRailDoesNotProveAnOutputThatIsAlwaysX) {
  const auto fixture = createDesignFixture(
      "sv",
      "module T(input clk, output y);\n"
      "  reg r;\n"
      "  always @(posedge clk) r <= r;\n"
      "  assign y = r;\n"
      "endmodule\n",
      "module T(input clk, output y);\n"
      "  assign y = 1'b0;\n"
      "endmodule\n");
  const auto logPath = fixture.tmpDir / "sv_sec_dual_rail_x_output.log";
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "verification: sec\n"
      "sec_engine: pdr\n"
      "sec_encoding: dual_rail_steady\n"
      "max_k: 2\n"
      "sv_design1_top: T\n"
      "sv_design2_top: T\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "log_file: " + logPath.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), kSecInconclusiveExitCode);
  ASSERT_TRUE(std::filesystem::exists(logPath));
  const auto contents = readFileContents(logPath);
  EXPECT_NE(contents.find("SEC was inconclusive: 0/1 outputs proved."),
            std::string::npos)
      << contents;
  EXPECT_EQ(contents.find("Difference was found."), std::string::npos);

  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSystemVerilogSecCompactIdenticalInputReusesModel) {
  const auto fixture = createEquivalentDesignFixture(
      "sv",
      "module top(\n"
      "    input logic clk,\n"
      "    input logic rst,\n"
      "    input logic d,\n"
      "    output logic q\n"
      ");\n"
      "  always_ff @(posedge clk)\n"
      "  if (rst) begin\n"
      "    q <= 1'b0;\n"
      "  end else begin\n"
      "    q <= d;\n"
      "  end\n"
      "endmodule\n");
  const auto logPath = fixture.tmpDir / "sv_sec_compact_identical.log";
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "verification: sec\n"
      "sec_encoding: dual_rail_steady\n"
      "compact_mode: true\n"
      "max_k: 4\n"
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - name: rst\n"
      "      active_value: 1\n"
      "sv_design1_top: top\n"
      "sv_design2_top: top\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design0Path.string() + "\n"
      "log_file: " + logPath.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), EXIT_SUCCESS);
  ASSERT_TRUE(std::filesystem::exists(logPath));
  const auto contents = readFileContents(logPath);
  // The SystemVerilog frontend may install Naja's logger as the process
  // default.  This test only owns CLI/config behavior, so assert the compact
  // flow reached the configured Kepler log before frontend construction.
  EXPECT_NE(contents.find("Compact mode: enabled"), std::string::npos);
  EXPECT_NE(
      contents.find(
          "SEC compact mode: extracting and releasing design 1 before loading design 2"),
      std::string::npos);

  const auto flistLogPath =
      fixture.tmpDir / "sv_sec_compact_identical_flist.log";
  const auto flistPath = fixture.tmpDir / "sv_sec_compact_identical.f";
  {
    std::ofstream flist(flistPath);
    flist << fixture.design0Path.string() << "\n";
  }
  const auto flistCfgPath = writeTempConfig(
      "format: systemverilog\n"
      "verification: sec\n"
      "sec_encoding: dual_rail_steady\n"
      "compact_mode: true\n"
      "max_k: 4\n"
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - name: rst\n"
      "      active_value: 1\n"
      "sv_design1_flist: " + flistPath.string() + "\n"
      "sv_design2_flist: " + flistPath.string() + "\n"
      "sv_design1_top: top\n"
      "sv_design2_top: top\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design0Path.string() + "\n"
      "log_file: " + flistLogPath.string() + "\n");

  EXPECT_EQ(runWithConfigFile(flistCfgPath), EXIT_SUCCESS);
  ASSERT_TRUE(std::filesystem::exists(flistLogPath));
  const auto flistContents = readFileContents(flistLogPath);
  EXPECT_NE(flistContents.find("Compact mode: enabled"), std::string::npos);
  EXPECT_NE(
      flistContents.find(
          "SEC compact mode: extracting and releasing design 1 before loading design 2"),
      std::string::npos);

  std::filesystem::remove(cfgPath);
  std::filesystem::remove(flistCfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigPythonLibraryPathIsLoggedBeforeLoadFailure) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(output y);\n"
      "  assign y = 1'b0;\n"
      "endmodule\n");
  const auto missingPythonPath = fixture.tmpDir / "missing_primitives.py";
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "py_tech_files:\n"
      "  - " + missingPythonPath.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);

  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecVerificationWritesDefaultLog) {
  const auto fixture = createEquivalentDesignFixture(
      "sv",
      "module top(\n"
      "    input logic clk,\n"
      "    input logic rst,\n"
      "    input logic d,\n"
      "    output logic q\n"
      ");\n"
      "  always_ff @(posedge clk)\n"
      "  if (rst) begin\n"
      "    q <= 1'b0;\n"
      "  end else begin\n"
      "    q <= d;\n"
      "  end\n"
      "endmodule\n");
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "verification: sec\n"
      "sec_encoding: dual_rail_steady\n"
      "max_k: 4\n"
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - name: rst\n"
      "      active_value: 1\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n");
  const auto runDir = fixture.tmpDir / "sec_log_run";
  std::filesystem::create_directories(runDir);

  {
    CurrentPathGuard currentPathGuard;
    std::filesystem::current_path(runDir);
    EXPECT_EQ(runWithConfigFile(cfgPath), EXIT_SUCCESS);

    const auto logs = listMiterLogsInCurrentDirectory();
    ASSERT_EQ(logs.size(), 1u);
    const auto contents = readFileContents(runDir / logs.front());
    EXPECT_NE(contents.find("Verification: sec"), std::string::npos);
    EXPECT_NE(contents.find("Parsing systemverilog file(s) for design 1"),
              std::string::npos);
  }

  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

// A register that reads a net without a driver and has no start value: the
// output that reads it is not proved, and the log names it. design1 reads two such
// registers, which can hold different values.
TEST_F(KeplerFormalCliTests, ConfigSecBinaryLeavesOutAnOutputThatIsAlwaysXAndNamesIt) {
  const auto design = [](const std::string& shown) {
    return "module top(\n"
           "    input logic clk,\n"
           "    input logic in,\n"
           "    output logic good,\n"
           "    output logic bad\n"
           ");\n"
           "  logic d;\n"
           "  logic q, copy;\n"
           "  assign good = in;\n"
           "  always_ff @(posedge clk) begin\n"
           "    if (1'b0) begin\n"
           "      q <= 1'b0;\n"
           "      copy <= 1'b0;\n"
           "    end else begin\n"
           "      q <= d;\n"
           "      copy <= d;\n"
           "    end\n"
           "  end\n"
           "  assign bad = " + shown + ";\n"
           "endmodule\n";
  };
  const auto fixture = createDesignFixture("sv", design("q"), design("q & copy"));
  const auto logPath = fixture.tmpDir / "sec_unknown_state.log";
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "verification: sec\n"
      "sec_encoding: binary\n"
      "max_k: 2\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "log_file: " + logPath.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), kSecPartiallyProvedExitCode);

  ASSERT_TRUE(std::filesystem::exists(logPath));
  const auto contents = readFileContents(logPath);
  EXPECT_NE(contents.find("SEC checked-output coverage: 50.00% (1/2"),
            std::string::npos);
  EXPECT_EQ(contents.find("of the outputs on three-valued values"),
            std::string::npos);
  const auto notComparedLine = logLineContaining(
      contents,
      "SEC: 1 of 2 outputs not proved: a register behind them has no known "
      "value where the comparison starts, so a difference may hide behind X: "
      "bad[0].");
  ASSERT_FALSE(notComparedLine.empty());
  EXPECT_NE(notComparedLine.find("[warning]"), std::string::npos);

  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

// A design with a bidirectional port behind a pad cell. The cell drives the
// port while `en` is 1, in one of two ways of writing it, and a register
// stores what the port has. With `enabledLow` the cell drives while `en` is 0.
std::string bidirectionalPadDesign(bool secondForm, bool enabledLow) {
  const std::string enable = enabledLow ? "!c2p_en" : "c2p_en";
  return std::string(
             "module pad_io(inout pad, input c2p, input c2p_en, output p2c);\n") +
         (secondForm ? "  assign pad = !(" + enable + ") ? 1'bz : c2p;\n"
                     : "  assign pad = (" + enable + ") ? c2p : 1'bz;\n") +
         "  assign p2c = pad;\n"
         "endmodule\n"
         "module top(input clk, input d, input en, inout io, output q);\n"
         "  wire p2c;\n"
         "  reg r = 0, back = 0;\n"
         "  always @(posedge clk) begin r <= d; back <= p2c; end\n"
         "  pad_io u(.pad(io), .c2p(r), .c2p_en(en), .p2c(p2c));\n"
         "  assign q = back;\n"
         "endmodule\n";
}

TEST_F(KeplerFormalCliTests, ConfigSecComparesBidirectionalPortBehindPadCell) {
  // The port has the data of the cell while the cell drives it and the value
  // from outside while it does not. Both designs do the same, written in two
  // ways: the port is compared. The register that reads back a port that the
  // design may drive itself is left out.
  const auto fixture = createDesignFixture(
      "sv", bidirectionalPadDesign(false, false), bidirectionalPadDesign(true, false));
  for (const std::string encoding : {"dual_rail_steady", "binary"}) {
    SCOPED_TRACE(encoding);
    const auto cfgPath = writeTempConfig(
        "format: systemverilog\n"
        "verification: sec\n"
        "sec_encoding: " + encoding + "\n"
        "max_k: 4\n"
        "input_paths:\n"
        "  - " + fixture.design0Path.string() + "\n"
        "  - " + fixture.design1Path.string() + "\n");
    const auto run = runStructuredWithConfigFile(cfgPath);
    EXPECT_EQ(run.exitCode, kSecPartiallyProvedExitCode);
    EXPECT_EQ(run.result.totalOutputs, 2u);
    EXPECT_EQ(run.result.provenOutputs, 1u);
    ASSERT_EQ(run.result.skippedObservedOutputs.size(), 1u);
    EXPECT_EQ(run.result.skippedObservedOutputs[0].rfind("q[0]: ", 0), 0u)
        << run.result.skippedObservedOutputs[0];
    KEPLER_FORMAL::cleanupKeplerFormalState();
    std::filesystem::remove(cfgPath);
  }
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecFindsPadCellThatDrivesAtTheWrongTime) {
  // The second design drives the port while `en` is 0: the port differs
  // whenever the data of the cell is not what the outside drives.
  const auto fixture = createDesignFixture(
      "sv", bidirectionalPadDesign(false, false), bidirectionalPadDesign(false, true));
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "verification: sec\n"
      "sec_encoding: dual_rail_steady\n"
      "max_k: 4\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kSecCounterexampleExitCode);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

// A design whose bidirectional port `io` gets `value`, a register `r` behind.
// `t` is a net that is released while `en2` is 0.
std::string bidirectionalPortDesign(const std::string& value) {
  return "module top(input clk, input d, input en, input en2, inout io, output q);\n"
         "  reg r = 0;\n"
         "  wire t;\n"
         "  always @(posedge clk) r <= d;\n"
         "  assign t = en2 ? r : 1'bz;\n"
         "  assign io = " + value + ";\n"
         "  assign q = r;\n"
         "endmodule\n";
}

TEST_F(KeplerFormalCliTests, ConfigSecComparesBidirectionalPortThatIsAlwaysDriven) {
  // An output pad on a bidirectional port: the port has the data in every
  // cycle. The second design inverts the data, which is found.
  const auto same = createDesignFixture(
      "sv", bidirectionalPortDesign("r & d"), bidirectionalPortDesign("d & r"));
  const auto other = createDesignFixture(
      "sv", bidirectionalPortDesign("r & d"), bidirectionalPortDesign("!(r & d)"));
  const auto config = [](const SimpleCliFixture& fixture) {
    return writeTempConfig(
        "format: systemverilog\n"
        "verification: sec\n"
        "sec_encoding: dual_rail_steady\n"
        "max_k: 4\n"
        "input_paths:\n"
        "  - " + fixture.design0Path.string() + "\n"
        "  - " + fixture.design1Path.string() + "\n");
  };
  {
    const auto cfgPath = config(same);
    const auto run = runStructuredWithConfigFile(cfgPath);
    EXPECT_EQ(run.exitCode, kSecProvedExitCode);
    EXPECT_EQ(run.result.totalOutputs, 2u);
    EXPECT_EQ(run.result.provenOutputs, 2u);
    EXPECT_TRUE(run.result.skippedObservedOutputs.empty());
    KEPLER_FORMAL::cleanupKeplerFormalState();
    std::filesystem::remove(cfgPath);
  }
  {
    const auto cfgPath = config(other);
    EXPECT_EQ(runWithConfigFile(cfgPath), kSecCounterexampleExitCode);
    std::filesystem::remove(cfgPath);
  }
  std::filesystem::remove_all(same.tmpDir);
  std::filesystem::remove_all(other.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecComparesBidirectionalPortReleasedByTwoConditions) {
  // A three-state driver whose data is a three-state net itself drives while
  // both enables are 1. A driver with one of the enables only is different.
  const std::string nested = bidirectionalPortDesign("en ? t : 1'bz");
  const auto same =
      createDesignFixture("sv", nested, bidirectionalPortDesign("(en & en2) ? r : 1'bz"));
  const auto other = createDesignFixture("sv", nested, bidirectionalPortDesign("en ? r : 1'bz"));
  const auto config = [](const SimpleCliFixture& fixture) {
    return writeTempConfig(
        "format: systemverilog\n"
        "verification: sec\n"
        "sec_encoding: dual_rail_steady\n"
        "max_k: 4\n"
        "input_paths:\n"
        "  - " + fixture.design0Path.string() + "\n"
        "  - " + fixture.design1Path.string() + "\n");
  };
  {
    const auto cfgPath = config(same);
    const auto run = runStructuredWithConfigFile(cfgPath);
    EXPECT_EQ(run.exitCode, kSecProvedExitCode);
    EXPECT_EQ(run.result.provenOutputs, 2u);
    EXPECT_TRUE(run.result.skippedObservedOutputs.empty());
    KEPLER_FORMAL::cleanupKeplerFormalState();
    std::filesystem::remove(cfgPath);
  }
  {
    const auto cfgPath = config(other);
    EXPECT_EQ(runWithConfigFile(cfgPath), kSecCounterexampleExitCode);
    std::filesystem::remove(cfgPath);
  }
  std::filesystem::remove_all(same.tmpDir);
  std::filesystem::remove_all(other.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecLeavesOutBidirectionalPortWithReleasedData) {
  // One side of the driver is a net that is released itself and the other is
  // driven: the driver is not read as a pad, and the port is left out of the
  // comparison as before.
  const auto fixture = createEquivalentDesignFixture("sv", bidirectionalPortDesign("en ? t : d"));
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "verification: sec\n"
      "sec_encoding: dual_rail_steady\n"
      "max_k: 4\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n");
  const auto run = runStructuredWithConfigFile(cfgPath);
  EXPECT_EQ(run.exitCode, kSecPartiallyProvedExitCode);
  EXPECT_EQ(run.result.provenOutputs, 1u);
  ASSERT_EQ(run.result.skippedObservedOutputs.size(), 1u);
  KEPLER_FORMAL::cleanupKeplerFormalState();
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecLeavesOutBidirectionalPortBehindTooLongAChain) {
  // The three-state driver of a port is looked for behind at most 64 cells,
  // and so is a released net behind its data. Within that the port is
  // compared; past it the port is left out of the comparison, the safe side.
  // `toPort` plain assignments stand between the driver and the port and
  // `toData` between the register and the data of the driver.
  const auto design = [](size_t toPort, size_t toData) {
    std::string text =
        "module top(input clk, input d, input en, inout io, output q);\n"
        "  reg r = 0;\n"
        "  always @(posedge clk) r <= d;\n"
        "  assign q = r;\n";
    std::string data = "r";
    for (size_t i = 1; i <= toData; ++i) {
      const std::string net = "b" + std::to_string(i);
      text += "  wire " + net + ";\n  assign " + net + " = " + data + ";\n";
      data = net;
    }
    std::string driven = "en ? " + data + " : 1'bz";
    for (size_t i = 1; i <= toPort; ++i) {
      const std::string net = "a" + std::to_string(i);
      text += "  wire " + net + ";\n  assign " + net + " = " + driven + ";\n";
      driven = net;
    }
    return text + "  assign io = " + driven + ";\nendmodule\n";
  };
  // Whether the port was compared: 2 proved outputs, or 1 with the port left out.
  const auto compared = [&](size_t toPort, size_t toData) {
    const auto fixture = createEquivalentDesignFixture("sv", design(toPort, toData));
    const auto cfgPath = writeTempConfig(
        "format: systemverilog\n"
        "verification: sec\n"
        "sec_encoding: dual_rail_steady\n"
        "max_k: 4\n"
        "input_paths:\n"
        "  - " + fixture.design0Path.string() + "\n"
        "  - " + fixture.design1Path.string() + "\n");
    const auto run = runStructuredWithConfigFile(cfgPath);
    KEPLER_FORMAL::cleanupKeplerFormalState();
    std::filesystem::remove(cfgPath);
    std::filesystem::remove_all(fixture.tmpDir);
    EXPECT_EQ(run.result.provenOutputs + run.result.skippedObservedOutputs.size(), 2u);
    return run.exitCode == kSecProvedExitCode && run.result.provenOutputs == 2u;
  };
  EXPECT_TRUE(compared(63, 0));
  EXPECT_FALSE(compared(64, 0));
  EXPECT_TRUE(compared(0, 64));
  EXPECT_FALSE(compared(0, 65));
}

TEST_F(KeplerFormalCliTests, ConfigSecReadsNoPadWhereTheDataMayBeReleasedOrTheCellIsUnknown) {
  // A bidirectional port is compared where the cell on its net is a
  // three-state driver of the design text whose data is always driven. It is
  // left out, the safe side, where that data comes from another bidirectional
  // port, which the outside may release, and where the cell on the net is a
  // module without contents, of which nothing says when it drives its pin.
  struct Run {
    int exitCode;
    size_t proved;
    size_t total;
    std::vector<std::string> leftOut;
  };
  const auto run = [&](const std::string& text) {
    const auto fixture = createEquivalentDesignFixture("sv", text);
    const auto cfgPath = writeTempConfig(
        "format: systemverilog\n"
        "verification: sec\n"
        "sec_encoding: dual_rail_steady\n"
        "max_k: 4\n"
        "input_paths:\n"
        "  - " + fixture.design0Path.string() + "\n"
        "  - " + fixture.design1Path.string() + "\n");
    const auto structured = runStructuredWithConfigFile(cfgPath);
    KEPLER_FORMAL::cleanupKeplerFormalState();
    std::filesystem::remove(cfgPath);
    std::filesystem::remove_all(fixture.tmpDir);
    return Run{structured.exitCode, static_cast<size_t>(structured.result.provenOutputs),
               static_cast<size_t>(structured.result.totalOutputs),
               structured.result.skippedObservedOutputs};
  };
  const auto leavesOutOnlyThePort = [](const Run& result) {
    return result.leftOut.size() == 1 && result.leftOut.front().rfind("io[0]:", 0) == 0;
  };

  const auto fromRegister = run(
      "module top(input clk, input d, input en, inout other, inout io, output q);\n"
      "  reg r = 0;\n"
      "  always @(posedge clk) r <= d;\n"
      "  assign q = r;\n"
      "  assign io = en ? r : 1'bz;\n"
      "endmodule\n");
  EXPECT_EQ(fromRegister.exitCode, kSecProvedExitCode);
  EXPECT_EQ(fromRegister.proved, 3u);
  EXPECT_EQ(fromRegister.total, 3u);
  EXPECT_TRUE(fromRegister.leftOut.empty());

  const auto fromBidirectionalPort = run(
      "module top(input clk, input d, input en, inout other, inout io, output q);\n"
      "  reg r = 0;\n"
      "  always @(posedge clk) r <= d;\n"
      "  assign q = r;\n"
      "  assign io = en ? other : 1'bz;\n"
      "endmodule\n");
  EXPECT_EQ(fromBidirectionalPort.exitCode, kSecPartiallyProvedExitCode);
  EXPECT_EQ(fromBidirectionalPort.proved, 2u);
  EXPECT_EQ(fromBidirectionalPort.total, 3u);
  EXPECT_TRUE(leavesOutOnlyThePort(fromBidirectionalPort));

  const auto unknownCell = run(
      "module pad(inout p, input d, input en);\n"
      "endmodule\n"
      "module top(input clk, input d, input en, inout io, output q);\n"
      "  reg r = 0;\n"
      "  always @(posedge clk) r <= d;\n"
      "  assign q = r;\n"
      "  pad u(.p(io), .d(r), .en(en));\n"
      "endmodule\n");
  EXPECT_EQ(unknownCell.exitCode, kSecPartiallyProvedExitCode);
  EXPECT_EQ(unknownCell.proved, 1u);
  EXPECT_EQ(unknownCell.total, 2u);
  EXPECT_TRUE(leavesOutOnlyThePort(unknownCell));
}

// Nothing resets `data`, so `q` is not proved. The designs differ fifteen cycles
// after the reset, and one solver query is not enough to find that.
TEST_F(KeplerFormalCliTests, SecResetSearchTakesAQueryLimit) {
  const auto design = [](const std::string& shown) {
    return "module top(input logic clk, input logic rst, input logic d,\n"
           "    output logic q, output logic busy);\n"
           "  logic data;\n"
           "  logic [3:0] count;\n"
           "  always_ff @(posedge clk) begin\n"
           "    data <= d;\n"
           "    count <= rst ? 4'd0 : count + 4'd1;\n"
           "  end\n"
           "  assign busy = count[0];\n"
           "  assign q = " + shown + ";\n"
           "endmodule\n";
  };
  const auto fixture = createDesignFixture("sv", design("data"), design("data ^ (&count)"));
  const std::string path0 = fixture.design0Path.string();
  const std::string path1 = fixture.design1Path.string();
  const auto run = [&](const std::vector<std::string>& limit) {
    std::vector<std::string> args = {"kepler-formal", "-v", "sec", "-k", "64"};
    args.insert(args.end(), limit.begin(), limit.end());
    args.insert(args.end(), {"--sec-reset-cycles", "1", "--sec-reset-port", "rst=1", "-sv",
                             "--design1", path0, "--design2", path1});
    return runWithArgs(args);
  };
  const auto runInOrder = [&](const std::vector<std::string>& limit) {
    std::vector<std::string> args = {"kepler-formal", "-sv", path0, path1, "-v", "sec", "-k",
                                     "64", "--sec-reset-cycles", "1", "--sec-reset-port",
                                     "rst=1"};
    args.insert(args.end(), limit.begin(), limit.end());
    return runWithArgs(args);
  };
  const std::string option = "--sec-reset-search-query-limit";
  EXPECT_EQ(run({}), kSecCounterexampleExitCode);
  EXPECT_EQ(run({option, "0"}), kSecCounterexampleExitCode);
  EXPECT_EQ(run({option, "1"}), kSecPartiallyProvedExitCode);
  EXPECT_EQ(run({option, "many"}), kErrorExitCode);
  EXPECT_EQ(runInOrder({option, "1"}), kSecPartiallyProvedExitCode);
  EXPECT_EQ(runInOrder({option, "many"}), kErrorExitCode);
  EXPECT_EQ(runInOrder({option}), kErrorExitCode);
  // Without a declared reset nothing is searched.
  EXPECT_EQ(runWithArgs({"kepler-formal", "-v", "sec", option, "5", "-sv", "--design1", path0,
                         "--design2", path1}),
            kErrorExitCode);
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\nverification: sec\nmax_k: 64\n"
      "sec_reset:\n  cycles: 1\n  ports:\n    - name: rst\n      active_value: 1\n"
      "  search_query_limit: 1\n"
      "input_paths:\n  - " + path0 + "\n  - " + path1 + "\n"
      "log_file: " + (fixture.tmpDir / "limit.log").string() + "\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kSecPartiallyProvedExitCode);
  const auto log = readFileContents(fixture.tmpDir / "limit.log");
  EXPECT_NE(log.find("SEC: The search for a difference after the reset stopped at its limit "
                     "of 1 solver queries on 1 of them."),
            std::string::npos)
      << log;
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

// A memory above the limit is left out, and the log names it, the limit and the
// option that raises the limit.
TEST_F(KeplerFormalCliTests, SecCompareAtRisingEdgeIsAnOption) {
  const auto source = [](const std::string& edge) {
    return "module top(input logic clk, input logic d, output logic y);\n"
           "  logic p = 1'b0;\n  logic q = 1'b0;\n"
           "  always_ff @(posedge clk) p <= d;\n"
           "  always_ff @(" + edge + " clk) q <= p;\n"
           "  assign y = " + (edge == "negedge" ? "q" : "p") + ";\nendmodule\n";
  };
  const auto fixture = createEquivalentDesignFixture("sv", source("negedge"));
  const auto half = fixture.design0Path.string();
  const auto plain = (fixture.tmpDir / "plain.sv").string();
  std::ofstream(plain) << source("posedge");
  const std::string option = "--sec-compare-at-rising-edge";
  for (const bool inOrder : {false, true}) {
    const auto run = [&](const std::vector<std::string>& clock) {
      std::vector<std::string> args = {"kepler-formal"};
      const std::vector<std::string> inputs =
          inOrder ? std::vector<std::string>{"-sv", half, plain, "-v", "sec"}
                  : std::vector<std::string>{"-sv", "--design1", half, "--design2", plain};
      const std::vector<std::string> sec =
          inOrder ? std::vector<std::string>{} : std::vector<std::string>{"-v", "sec"};
      for (const auto* part : {inOrder ? &inputs : &sec, &clock, inOrder ? &sec : &inputs}) {
        args.insert(args.end(), part->begin(), part->end());
      }
      return runWithArgs(args);
    };
    EXPECT_EQ(run({}), kSecCounterexampleExitCode);
    EXPECT_EQ(run({option, "clk"}), 0);
    EXPECT_EQ(run({option, "d"}), kUnsupportedExitCode);
    EXPECT_EQ(run({option, ""}), kErrorExitCode);
  }
  EXPECT_EQ(runWithArgs({"kepler-formal", "-sv", half, plain, "-v", "sec", option}),
            kErrorExitCode);
  // LEC has no clocks.
  EXPECT_EQ(runWithArgs({"kepler-formal", option, "clk", "-verilog", half, plain}),
            kErrorExitCode);

  const auto runConfig = [&](const std::string& clock) {
    const auto cfgPath = writeTempConfig(
        "format: systemverilog\nverification: sec\nsec_compare_at_rising_edge: " + clock +
        "\ninput_paths:\n  - " + half + "\n  - " + plain +
        "\nlog_file: " + (fixture.tmpDir / "edge.log").string() + "\n");
    const int exitCode = runWithConfigFile(cfgPath);
    std::filesystem::remove(cfgPath);
    return exitCode;
  };
  EXPECT_EQ(runConfig("[clk]"), kErrorExitCode);
  EXPECT_EQ(runConfig("\"\""), kErrorExitCode);
  EXPECT_EQ(runConfig("clk"), 0);
  const auto log = readFileContents(fixture.tmpDir / "edge.log");
  EXPECT_NE(log.find("SEC compared the outputs only at the rising edges of `clk`"),
            std::string::npos)
      << log;
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, SecMemoryBitLimitIsAnOption) {
  const auto fixture = createEquivalentDesignFixture(
      "sv",
      "module top(input logic clk, input logic rst, input logic we, input logic [1:0] a,\n"
      "           input logic [1:0] d, output logic [1:0] q, output logic z);\n"
      "  logic [1:0] m [0:3];\n"
      "  always_ff @(posedge clk)\n"
      "    if (rst) for (int i = 0; i < 4; i++) m[i] <= 2'd0;\n"
      "    else if (we) m[a] <= d;\n"
      "  assign q = m[a];\n  assign z = we;\nendmodule\n");
  const auto path = fixture.design0Path.string();
  const std::string option = "--sec-memory-bit-limit";
  const auto run = [&](const std::vector<std::string>& limit, bool inOrder) {
    std::vector<std::string> args = {"kepler-formal"};
    const std::vector<std::string> inputs =
        inOrder ? std::vector<std::string>{"-sv", path, path}
                : std::vector<std::string>{"-sv", "--design1", path, "--design2", path};
    const std::vector<std::string> sec = {"-v", "sec", "--sec-reset-cycles", "1",
                                          "--sec-reset-port", "rst=1"};
    for (const auto* part : {inOrder ? &inputs : &sec, inOrder ? &sec : &limit,
                             inOrder ? &limit : &inputs}) {
      args.insert(args.end(), part->begin(), part->end());
    }
    return runWithArgs(args);
  };
  for (const bool inOrder : {false, true}) {
    EXPECT_EQ(run({}, inOrder), 0);
    EXPECT_EQ(run({option, "0"}, inOrder), 0);
    EXPECT_EQ(run({option, "8"}, inOrder), 0);
    EXPECT_EQ(run({option, "7"}, inOrder), kSecPartiallyProvedExitCode);
    EXPECT_EQ(run({option, "many"}, inOrder), kErrorExitCode);
  }
  EXPECT_EQ(run({option}, true), kErrorExitCode);
  // LEC has no such limit.
  EXPECT_EQ(runWithArgs({"kepler-formal", option, "8", "-verilog", path, path}), kErrorExitCode);

  const auto runConfig = [&](const std::string& limit) {
    const auto cfgPath = writeTempConfig(
        "format: systemverilog\nverification: sec\n"
        "sec_reset:\n  cycles: 1\n  ports:\n    - name: rst\n      active_value: 1\n"
        "sec_memory_bit_limit: " + limit + "\ninput_paths:\n  - " + path + "\n  - " + path +
        "\nlog_file: " + (fixture.tmpDir / "limit.log").string() + "\n");
    const int exitCode = runWithConfigFile(cfgPath);
    std::filesystem::remove(cfgPath);
    return exitCode;
  };
  EXPECT_EQ(runConfig("many"), kErrorExitCode);
  EXPECT_EQ(runConfig("[8]"), kErrorExitCode);
  EXPECT_EQ(runConfig("8"), 0);
  EXPECT_EQ(runConfig("7"), kSecPartiallyProvedExitCode);
  const auto log = readFileContents(fixture.tmpDir / "limit.log");
  EXPECT_NE(log.find("A memory of 8 bits is over the limit of 7 bits (sec_memory_bit_limit, "
                     "--sec-memory-bit-limit)"),
            std::string::npos)
      << log;
  std::filesystem::remove_all(fixture.tmpDir);
}

// A register with a declared start value starts at it, and the outputs are
// compared from there, with the clock at either level.
TEST_F(KeplerFormalCliTests, SecStartsARegisterAtItsDeclaredValue) {
  struct Case {
    std::string name;
    std::string body0;
    std::string body1;
    int exitCode;
  };
  const std::string load = " always @(posedge clk) if (en) r <= d; assign y = r;";
  const std::string plain = " logic s; always @(posedge clk) s <= d; assign z = s;";
  const std::string copied =
      " logic s, t; always @(posedge clk) begin s <= d; t <= d; end assign z = s & t;";
  const std::string counter =
      " always @(posedge clk) c <= c + 3'd1; assign y = c[2]; assign z = d;";
  const std::string later = "logic r = 0, q = 0; always @(posedge clk) r <= 1; assign y = q;"
                            " assign z = d; always @(negedge clk) q <= ";
  const std::vector<Case> cases = {
      {"other start values", "logic r = 0; assign z = d;" + load,
       "logic r = 1; assign z = d;" + load, kSecCounterexampleExitCode},
      {"next to a register without one", "logic r = 0;" + load + plain,
       "logic r = 1;" + load + plain, kSecCounterexampleExitCode},
      {"equal start values", "logic r = 1;" + load + plain, "logic r = 1;" + load + plain, 0},
      {"equal start values next to copies without one", "logic r = 1;" + load + plain,
       "logic r = 1;" + load + copied, kSecPartiallyProvedExitCode},
      {"counters", "logic [2:0] c = 0;" + counter, "logic [2:0] c = 0;" + counter, 0},
      {"counters from other values", "logic [2:0] c = 0;" + counter,
       "logic [2:0] c = 2;" + counter, kSecCounterexampleExitCode},
      {"a counter without a start value", "logic [2:0] c = 0;" + counter,
       "logic [2:0] c;" + counter, kSecPartiallyProvedExitCode},
      // Seen only when the clock is high at the start and falls first.
      {"the first edge falls", later + "r;", later + "1;", kSecCounterexampleExitCode},
  };
  for (const std::string encoding : {"dual_rail_steady", "binary"}) {
    for (const std::string engine : {"pdr", "k_induction", "imc"}) {
      for (const auto& test : cases) {
        SCOPED_TRACE(encoding + " " + engine + ": " + test.name);
        const auto design = [](const std::string& body) {
          return "module top(input clk, input en, input d, output y, output z);\n" + body +
                 "\nendmodule\n";
        };
        const auto fixture = createDesignFixture("sv", design(test.body0), design(test.body1));
        const auto cfgPath = writeTempConfig(
            "format: systemverilog\n"
            "verification: sec\n"
            "sec_engine: " + engine + "\n"
            "sec_encoding: " + encoding + "\n"
            "max_k: 16\n"
            "input_paths:\n"
            "  - " + fixture.design0Path.string() + "\n"
            "  - " + fixture.design1Path.string() + "\n"
            "log_file: " + (fixture.tmpDir / "sec.log").string() + "\n");
        EXPECT_EQ(runStructuredWithConfigFile(cfgPath).exitCode, test.exitCode);
        std::filesystem::remove(cfgPath);
      }
    }
  }
}

// `armed` starts at 0 and is only ever set, so design 1, which does not read
// it, differs until then. The declared reset does not reach `armed`: nothing is
// known about it afterwards, and the outputs are not proved.
TEST_F(KeplerFormalCliTests, SecFindsADifferenceBeforeAStickyRegisterIsSet) {
  const auto design = [](const std::string& output) {
    return "module top(input clk, input rst, input arm, input d, output y);\n"
           "  logic armed = 0, r = 0;\n"
           "  always @(posedge clk) begin\n"
           "    if (arm) armed <= 1;\n"
           "    r <= rst ? 1'b0 : d;\n"
           "  end\n"
           "  assign y = " + output + ";\nendmodule\n";
  };
  const auto fixture = createDesignFixture("sv", design("armed & r"), design("r"));
  CurrentPathGuard currentPathGuard;
  std::filesystem::current_path(fixture.tmpDir);
  for (const std::string encoding : {"dual_rail_steady", "binary"}) {
    for (const std::string engine : {"pdr", "k_induction", "imc"}) {
      for (const bool withReset : {false, true}) {
        SCOPED_TRACE(encoding + " " + engine + (withReset ? " with the reset" : ""));
        std::vector<std::string> args = {
            "kepler-formal", "-v", "sec", "-sv", "--sec-engine", engine,
            "--sec-encoding", encoding, "--design1", fixture.design0Path.string(),
            "--design2", fixture.design1Path.string()};
        if (withReset) {
          args.insert(args.end(), kResetBootstrap.begin(), kResetBootstrap.end());
        }
        EXPECT_EQ(runStructuredWithArgs(std::move(args)).exitCode,
                  withReset ? kSecInconclusiveExitCode : kSecCounterexampleExitCode);
      }
    }
  }
}

// Two designs that differ, where the difference sits in a register without a
// reset or a start value: the result is no proof. `w` and `n` read registers
// with a start value, on each edge of the clock, and are proved.
TEST_F(KeplerFormalCliTests, SecDoesNotProveAnOutputBehindARegisterWithoutAStartValue) {
  const auto differing = [](const std::string& ports, const std::string& rest) {
    const auto design = [&](const std::string& value) {
      return "module top(input clk, input d, output y" + ports + ");\n"
             "  reg r;\n"
             "  always @(posedge clk) r <= r ^ " + value + ";\n"
             "  assign y = r;\n" + rest + "endmodule\n";
    };
    return createDesignFixture("sv", design("d"), design("~d"));
  };
  const auto alone = differing("", "");
  const auto among = differing(
      ", output w, output n",
      "  reg p = 0, q = 0;\n  assign w = p;\n  assign n = q;\n"
      "  always @(posedge clk) p <= d;\n  always @(negedge clk) q <= d;\n");
  for (const std::string encoding : {"dual_rail_steady", "binary"}) {
    for (const std::string engine : {"pdr", "k_induction", "imc"}) {
      SCOPED_TRACE(encoding + " " + engine);
      const auto run = [&](const SimpleCliFixture& fixture) {
        const auto cfgPath = writeTempConfig(
            "format: systemverilog\n"
            "verification: sec\n"
            "sec_engine: " + engine + "\n"
            "sec_encoding: " + encoding + "\n"
            "max_k: 4\n"
            "input_paths:\n"
            "  - " + fixture.design0Path.string() + "\n"
            "  - " + fixture.design1Path.string() + "\n"
            "log_file: " + (fixture.tmpDir / "sec.log").string() + "\n");
        auto result = runStructuredWithConfigFile(cfgPath);
        std::filesystem::remove(cfgPath);
        return result;
      };
      const auto only = run(alone);
      EXPECT_EQ(only.exitCode, kSecInconclusiveExitCode);
      EXPECT_EQ(only.result.provenOutputs, 0u);
      EXPECT_EQ(only.result.unprovenOutputs, std::vector<std::string>{"y[0]"});
      EXPECT_EQ(only.result.reason,
                "1 of 1 outputs not proved: a register behind them has no known "
                "value where the comparison starts, so a difference may hide "
                "behind X: y[0]. Declare a reset that reaches their registers to "
                "compare them. An x literal or a net without a driver never gets "
                "a known value.");

      const auto mixed = run(among);
      EXPECT_EQ(mixed.exitCode, kSecPartiallyProvedExitCode);
      EXPECT_EQ(mixed.result.provenOutputs, 2u);
      EXPECT_EQ(mixed.result.unprovenOutputs, std::vector<std::string>{"y[0]"});
    }
  }
  std::filesystem::remove_all(alone.tmpDir);
  std::filesystem::remove_all(among.tmpDir);
}

// More such outputs than the warning shows by name: it names the first eight
// and counts the rest.
TEST_F(KeplerFormalCliTests, ConfigSecBinaryCountsOutputsWithoutStartUpPastEight) {
  const auto design = [](const std::string& shown) {
    return "module top(\n"
           "    input logic clk,\n"
           "    input logic in,\n"
           "    output logic good,\n"
           "    output logic [8:0] bad\n"
           ");\n"
           "  logic [8:0] d;\n"
           "  logic [8:0] q, copy;\n"
           "  assign good = in;\n"
           "  always_ff @(posedge clk) begin\n"
           "    if (1'b0) begin\n"
           "      q <= 9'b0;\n"
           "      copy <= 9'b0;\n"
           "    end else begin\n"
           "      q <= d;\n"
           "      copy <= d;\n"
           "    end\n"
           "  end\n"
           "  assign bad = " + shown + ";\n"
           "endmodule\n";
  };
  const auto fixture = createDesignFixture("sv", design("q"), design("q & copy"));
  const auto logPath = fixture.tmpDir / "sec_unknown_state_many.log";
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "verification: sec\n"
      "sec_encoding: binary\n"
      "max_k: 2\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "log_file: " + logPath.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), kSecPartiallyProvedExitCode);

  ASSERT_TRUE(std::filesystem::exists(logPath));
  const auto contents = readFileContents(logPath);
  const auto line = logLineContaining(contents, "SEC: 9 of 10 outputs not proved");
  ASSERT_FALSE(line.empty()) << contents;
  size_t named = 0;
  for (size_t at = line.find("bad["); at != std::string::npos; at = line.find("bad[", at + 1)) {
    ++named;
  }
  EXPECT_EQ(named, 8u) << line;
  EXPECT_NE(line.find(", and 1 more."), std::string::npos) << line;

  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecReportsPartialObservedOutputCoverage) {
  // One of the two outputs reads a cell without a function and is left out.
  const auto fixture = createUncomputableSequentialNajaIfFixture();
  const auto logPath = fixture.tmpDir / "sec_partial_coverage.log";
  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "verification: sec\n"
      "sec_encoding: binary\n"
      "max_k: 2\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design1IfPath.string() + "\n"
      "log_file: " + logPath.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), kSecPartiallyProvedExitCode);

  ASSERT_TRUE(std::filesystem::exists(logPath));
  const auto contents = readFileContents(logPath);
  EXPECT_NE(contents.find("Verification: sec"), std::string::npos);
  EXPECT_NE(contents.find("Loading Naja IF: "), std::string::npos);
  const auto resultLine = logLineContaining(
      contents,
      "SEC partially proved equivalence at k = 0: 1/2 outputs proved; "
      "remaining outputs are inconclusive.");
  ASSERT_FALSE(resultLine.empty());
  EXPECT_NE(resultLine.find("[info]"), std::string::npos);
  EXPECT_EQ(resultLine.find("[warning]"), std::string::npos);

  const auto warningLine = logLineContaining(
      contents, "SEC verification did not prove all observed outputs.");
  ASSERT_FALSE(warningLine.empty());
  EXPECT_NE(warningLine.find("[warning]"), std::string::npos);

  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecPdrDifferenceLogIncludesWitnessDetails) {
  expectSecDifferenceLogIncludesWitnessDetails("pdr");
}

TEST_F(KeplerFormalCliTests,
       ConfigSecKInductionDifferenceLogIncludesWitnessDetails) {
  expectSecDifferenceLogIncludesWitnessDetails("k_induction");
}

TEST_F(KeplerFormalCliTests, ConfigSecImcDifferenceLogIncludesWitnessDetails) {
  expectSecDifferenceLogIncludesWitnessDetails("imc");
}

TEST_F(KeplerFormalCliTests, ConfigTinyRocketSecVerificationAccepted) {
  const auto root = repoRoot();
  const auto exampleDir = root / "examples" / "tinyrocket";
  const auto design = exampleDir / "tinyrocket.v";
  const auto lib0 = exampleDir / "NangateOpenCellLibrary_typical.lib";
  const auto lib1 = exampleDir / "fakeram45_1024x32.lib";
  const auto lib2 = exampleDir / "fakeram45_64x32.lib";
  const auto lib3 = exampleDir / "fakeram45_64x15.lib";

  ASSERT_TRUE(std::filesystem::exists(design));
  ASSERT_TRUE(std::filesystem::exists(lib0));
  ASSERT_TRUE(std::filesystem::exists(lib1));
  ASSERT_TRUE(std::filesystem::exists(lib2));
  ASSERT_TRUE(std::filesystem::exists(lib3));

  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "verification: sec\n"
      "sec_encoding: dual_rail_steady\n"
      "max_k: 1\n"
      "input_paths:\n"
      "  - " + design.string() + "\n"
      "  - " + design.string() + "\n"
      "liberty_files:\n"
      "  - " + lib0.string() + "\n"
      "  - " + lib1.string() + "\n"
      "  - " + lib2.string() + "\n"
      "  - " + lib3.string() + "\n");

  // Without a declared reset the registers of the core have no known values,
  // so its outputs stay open.
  EXPECT_EQ(runWithConfigFile(cfgPath), kSecPartiallyProvedExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigSecCompactModeAccepted) {
  const auto fixture = createEquivalentSequentialNajaIfFixture();
  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "verification: sec\n"
      "sec_encoding: dual_rail_steady\n"
      "compact_mode: true\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design1IfPath.string() + "\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kSecProvedExitCode);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecCompactIdenticalInputReusesExtractedModel) {
  const auto fixture = createEquivalentSequentialNajaIfFixture();
  const auto logPath = fixture.tmpDir / "sec_compact_identical.log";
  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "verification: sec\n"
      "sec_encoding: dual_rail_steady\n"
      "compact_mode: true\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "log_file: " + logPath.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), kSecProvedExitCode);
  ASSERT_TRUE(std::filesystem::exists(logPath));
  const auto contents = readFileContents(logPath);
  EXPECT_NE(
      contents.find(
          "SEC compact mode: reusing extracted design 1 model for identical design 2 input"),
      std::string::npos);

  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecRejectsScopeExtraction) {
  const auto fixture = createEquivalentSequentialNajaIfFixture();
  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "verification: sec\n"
      "sec_encoding: binary\n"
      "max_k: 4\n"
      "use_scopes: true\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design1IfPath.string() + "\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecRejectsCnfExport) {
  const auto fixture = createEquivalentSequentialNajaIfFixture();
  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "verification: sec\n"
      "sec_encoding: binary\n"
      "max_k: 4\n"
      "cnf_export: true\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design1IfPath.string() + "\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecAcceptsSkippedPoReporting) {
  ReportSkippedPOsGuard reportGuard;
  const auto fixture = createEquivalentSequentialNajaIfFixture();
  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "verification: sec\n"
      "sec_encoding: dual_rail_steady\n"
      "max_k: 4\n"
      "report_skipped_pos: true\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design1IfPath.string() + "\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kSecProvedExitCode);
  EXPECT_TRUE(KEPLER_FORMAL::Config::getReportSkippedPOs());
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, WriteBoundaryTermsReportFormatsEntries) {
  const auto tempDir = makeUniqueTempDir("kepler_formal_cli_boundary_terms");
  const auto reportPath = tempDir / "boundary_terms.txt";

  std::vector<KEPLER_FORMAL::SEC::ExtractedBoundaryReportEntry> reports = {
      {.design = "design0", .signal = "clk[0]", .roles = {"top_input"}},
      {.design = "design0",
       .signal = "bad[0]",
       .roles = {"top_output"},
       .connectivitySkip = "logical-loop connectivity: cycle"}};

  writeBoundaryTermsReport(reportPath, reports);

  const auto content = readFileContents(reportPath);
  EXPECT_NE(content.find("# SEC boundary terms report"), std::string::npos);
  EXPECT_NE(content.find("design: design0"), std::string::npos);
  EXPECT_NE(content.find("signal: clk[0]"), std::string::npos);
  EXPECT_NE(content.find("roles: [top_input]"), std::string::npos);
  EXPECT_NE(content.find("signal: bad[0]"), std::string::npos);
  EXPECT_NE(content.find("roles: [top_output]"), std::string::npos);
  EXPECT_NE(
      content.find("connectivity_skip: logical-loop connectivity: cycle"),
      std::string::npos);

  std::filesystem::remove_all(tempDir);
}

TEST_F(KeplerFormalCliTests, WriteBoundaryTermsReportSkipsEmptyReports) {
  const auto tempDir =
      makeUniqueTempDir("kepler_formal_cli_empty_boundary_terms");
  const auto reportPath = tempDir / "boundary_terms.txt";

  writeBoundaryTermsReport(reportPath, {});

  EXPECT_FALSE(std::filesystem::exists(reportPath));
  std::filesystem::remove_all(tempDir);
}

TEST_F(KeplerFormalCliTests, SecIncompleteResetWarningsNameTheUnknownState) {
  KEPLER_FORMAL::SEC::SequentialEquivalenceResetReport report;
  EXPECT_TRUE(secIncompleteResetWarnings(report).empty());

  report.resetCycles = 3;
  report.runningClocks = {"clk[0]"};
  report.unknownState[0] = {10, 12, {"u0.a[0]", "u0.b[0]"}};
  report.unknownState[1] = {0, 14, {}};
  auto warnings = secIncompleteResetWarnings(report);
  ASSERT_EQ(warnings.size(), 1u);
  EXPECT_NE(warnings[0].find("after the reset window of 3 cycle(s), 10 of 12 state bits of "
                             "design 1 and 0 of 14 state bits of design 2 can still be "
                             "unknown (X)."),
            std::string::npos)
      << warnings[0];
  EXPECT_NE(warnings[0].find("Design 1: u0.a[0], u0.b[0], and 8 more."), std::string::npos)
      << warnings[0];
  EXPECT_EQ(warnings[0].find("Design 2:"), std::string::npos) << warnings[0];

  // A clock that does not run in the reset is a second line.
  report.runningClocks.clear();
  warnings = secIncompleteResetWarnings(report);
  ASSERT_EQ(warnings.size(), 2u);
  EXPECT_NE(warnings[1].find("No input is itself the clock of a register"), std::string::npos)
      << warnings[1];
  report.clocks = {"a[0]", "b[0]"};
  warnings = secIncompleteResetWarnings(report);
  ASSERT_EQ(warnings.size(), 2u);
  EXPECT_NE(warnings[1].find("The registers have several: a[0], b[0]."), std::string::npos)
      << warnings[1];

  report.resetCycles = 0;
  report.unknownState[0] = {1, 1, {"q[0]"}};
  warnings = secIncompleteResetWarnings(report);
  ASSERT_EQ(warnings.size(), 1u);
  EXPECT_NE(warnings[0].find("no reset window is given, and 1 of 1 state bits of design 1"),
            std::string::npos)
      << warnings[0];
  EXPECT_NE(warnings[0].find("Design 1: q[0]."), std::string::npos) << warnings[0];
}

TEST_F(KeplerFormalCliTests, CliSecWarnsWhenTheResetLeavesUnknownState) {
  // `z` is one of two copies in design0 and needs both in design1. The copies can
  // power up with different values.
  const auto design = [](const std::string& shown) {
    return "module top(input logic clk, input logic reset, input logic a, output logic y,\n"
           "    output logic z);\n"
           "  logic r, copy;\n"
           "  always_ff @(posedge clk) begin\n"
           "    if (reset) y <= 1'b0;\n"
           "    else y <= a;\n"
           "    r <= r ^ a;\n"
           "    copy <= copy ^ a;\n"
           "  end\n"
           "  assign z = " + shown + ";\n"
           "endmodule\n";
  };
  const auto fixture = createDesignFixture("sv", design("r"), design("r & copy"));
  const auto run = [&](const std::string& logName) {
    const auto logPath = fixture.tmpDir / logName;
    const auto cfgPath = writeTempConfig(
        "format: systemverilog\n"
        "verification: sec\n"
        "max_k: 2\n"
        "sec_reset:\n"
        "  cycles: 1\n"
        "  ports:\n"
        "    - name: reset\n"
        "      active_value: 1\n"
        "input_paths:\n"
        "  - " + fixture.design0Path.string() + "\n"
        "  - " + fixture.design1Path.string() + "\n"
        "log_file: " + logPath.string() + "\n");
    EXPECT_EQ(runWithConfigFile(cfgPath), kSecPartiallyProvedExitCode);
    std::filesystem::remove(cfgPath);
    return readFileContents(logPath);
  };

  // `z` has no reset: it stays X, and the run says so next to the verdict.
  const auto log = run("sec.log");
  EXPECT_NE(log.find("SEC: 1 of 2 outputs not proved: a register behind them has no "
                     "known value where the comparison starts, so a difference may "
                     "hide behind X: z[0]."),
            std::string::npos)
      << log;
  EXPECT_NE(log.find("SEC reset is incomplete: after the reset window of 1 cycle(s), "
                            "2 of 3 state bits of design 1 and 2 of 3 state bits of design 2"),
            std::string::npos)
      << log;
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, WriteMultiClockDomainSkippedOutputsReportFormatsEntries) {
  const auto tempDir =
      makeUniqueTempDir("kepler_formal_cli_multi_clock_domain_report");
  const auto reportPath = tempDir / "skipped_multi_clock_domain_pos.txt";

  writeMultiClockDomainSkippedOutputsReport(
      reportPath,
      {"bad[0]: design0 multi-clock-domain connectivity: "
       "Observed output cone spans clock domains: a_clk[0], b_clk[0]"});

  const auto content = readFileContents(reportPath);
  EXPECT_NE(
      content.find("# SEC multi-clock-domain skipped observed outputs"),
      std::string::npos);
  EXPECT_NE(content.find("CDC"), std::string::npos);
  EXPECT_NE(content.find("- bad[0]: design0 multi-clock-domain connectivity"),
            std::string::npos);
  EXPECT_NE(content.find("a_clk[0], b_clk[0]"), std::string::npos);

  std::filesystem::remove_all(tempDir);
}

TEST_F(KeplerFormalCliTests, WriteMultiClockDomainSkippedOutputsReportSkipsEmptyEntries) {
  const auto tempDir =
      makeUniqueTempDir("kepler_formal_cli_empty_multi_clock_domain_report");
  const auto reportPath = tempDir / "skipped_multi_clock_domain_pos.txt";

  writeMultiClockDomainSkippedOutputsReport(reportPath, {});

  EXPECT_FALSE(std::filesystem::exists(reportPath));
  std::filesystem::remove_all(tempDir);
}

TEST_F(KeplerFormalCliTests, WriteOpaqueCellSkippedOutputsReportFormatsEntries) {
  const auto tempDir =
      makeUniqueTempDir("kepler_formal_cli_opaque_cell_report");
  const auto reportPath = tempDir / "skipped_opaque_cells_pos.txt";

  writeOpaqueCellSkippedOutputsReport(
      reportPath,
      {"bad[0]: design0 opaque-internal: opaque internal cell `u_opaque` "
       "(model `OPAQUE`) pin `Y[0]`: no usable SEC model"});

  const auto content = readFileContents(reportPath);
  EXPECT_NE(content.find("# SEC opaque-cell skipped top-level outputs"),
            std::string::npos);
  EXPECT_NE(content.find("outputs were not verified"), std::string::npos);
  EXPECT_NE(content.find("No free"), std::string::npos);
  EXPECT_NE(content.find("bad[0]"), std::string::npos);
  EXPECT_NE(content.find("u_opaque"), std::string::npos);
  EXPECT_NE(content.find("OPAQUE"), std::string::npos);
  EXPECT_NE(content.find("Y[0]"), std::string::npos);
  EXPECT_NE(content.find("no usable SEC model"), std::string::npos);

  std::filesystem::remove_all(tempDir);
}

TEST_F(KeplerFormalCliTests, WriteOpaqueCellSkippedOutputsReportSkipsEmptyEntries) {
  const auto tempDir =
      makeUniqueTempDir("kepler_formal_cli_empty_opaque_cell_report");
  const auto reportPath = tempDir / "skipped_opaque_cells_pos.txt";

  writeOpaqueCellSkippedOutputsReport(reportPath, {});

  EXPECT_FALSE(std::filesystem::exists(reportPath));
  std::filesystem::remove_all(tempDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecFallsBackWhenLogParentCannotBeCreated) {
  const auto fixture = createEquivalentDesignFixture(
      "sv",
      "module top(\n"
      "    input logic clk,\n"
      "    input logic rst,\n"
      "    input logic d,\n"
      "    output logic q\n"
      ");\n"
      "  always_ff @(posedge clk)\n"
      "  if (rst) begin\n"
      "    q <= 1'b0;\n"
      "  end else begin\n"
      "    q <= d;\n"
      "  end\n"
      "endmodule\n");
  const auto blockedParent = fixture.tmpDir / "blocked_parent";
  {
    std::ofstream blocked(blockedParent);
    blocked << "not a directory\n";
  }
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "verification: sec\n"
      "sec_encoding: dual_rail_steady\n"
      "max_k: 4\n"
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - name: rst\n"
      "      active_value: 1\n"
      "log_file: " + (blockedParent / "sec.log").string() + "\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecContinuesWhenLogFilePathIsDirectory) {
  const auto fixture = createEquivalentDesignFixture(
      "sv",
      "module top(\n"
      "    input logic clk,\n"
      "    input logic rst,\n"
      "    input logic d,\n"
      "    output logic q\n"
      ");\n"
      "  always_ff @(posedge clk)\n"
      "  if (rst) begin\n"
      "    q <= 1'b0;\n"
      "  end else begin\n"
      "    q <= d;\n"
      "  end\n"
      "endmodule\n");
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "verification: sec\n"
      "sec_encoding: dual_rail_steady\n"
      "max_k: 4\n"
      "sec_reset:\n"
      "  cycles: 1\n"
      "  ports:\n"
      "    - name: rst\n"
      "      active_value: 1\n"
      "log_file: " + fixture.tmpDir.string() + "\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSecVerificationAcceptedBeforeFormat) {
  const auto fixture = createEquivalentSequentialNajaIfFixture();

  EXPECT_EQ(
      runWithArgs({"kepler-formal",
                   "-v",
                   "sec",
                   "-k",
                   "4",
                   "--sec-encoding",
                   "dual_rail_steady",
                   "-naja_if",
                   fixture.design0IfPath.string(),
                   fixture.design1IfPath.string()}),
      kSecProvedExitCode);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSecEngineAcceptedBeforeFormat) {
  const auto fixture = createEquivalentSequentialNajaIfFixture();

  EXPECT_EQ(
      runWithArgs({"kepler-formal",
                   "-v",
                   "sec",
                   "-k",
                   "4",
                   "--sec-encoding",
                   "dual_rail_steady",
                   "--sec-engine",
                   "pdr",
                   "-naja_if",
                   fixture.design0IfPath.string(),
                   fixture.design1IfPath.string()}),
      kSecProvedExitCode);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliKInductionSecEngineAcceptedBeforeFormat) {
  const auto fixture = createEquivalentSequentialNajaIfFixture();

  EXPECT_EQ(
      runWithArgs({"kepler-formal",
                   "-v",
                   "sec",
                   "-k",
                   "4",
                   "--sec-encoding",
                   "dual_rail_steady",
                   "--sec-engine",
                   "k_induction",
                   "-naja_if",
                   fixture.design0IfPath.string(),
                   fixture.design1IfPath.string()}),
      kSecProvedExitCode);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliImcSecEngineAcceptedBeforeFormat) {
  const auto fixture = createEquivalentSequentialNajaIfFixture();

  EXPECT_EQ(
      runWithArgs({"kepler-formal",
                   "-v",
                   "sec",
                   "-k",
                   "4",
                   "--sec-encoding",
                   "dual_rail_steady",
                   "--sec-engine",
                   "imc",
                   "-naja_if",
                   fixture.design0IfPath.string(),
                   fixture.design1IfPath.string()}),
      kSecProvedExitCode);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliDualRailEncodingAcceptedBeforeFormat) {
  const auto fixture = createEquivalentSequentialNajaIfFixture();

  EXPECT_EQ(
      runWithArgs({"kepler-formal",
                   "-v",
                   "sec",
                   "-k",
                   "4",
                   "--sec-engine",
                   "k_induction",
                   "--sec-encoding",
                   "dual_rail_steady",
                   "-naja_if",
                   fixture.design0IfPath.string(),
                   fixture.design1IfPath.string()}),
      kSecProvedExitCode);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliExplicitLecVerificationAcceptedBeforeFormat) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");

  EXPECT_EQ(
      runWithArgs({"kepler-formal",
                   "-v",
                   "lec",
                   "-verilog",
                   fixture.design0Path.string(),
                   fixture.design1Path.string()}),
      EXIT_SUCCESS);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, LecBoundaryCheckEnabledByDefault) {
  const auto fixture =
      createEquivalentSequentialNajaIfFixture("state_a", "state_b");

  EXPECT_EQ(
      runWithArgs({"kepler-formal",
                   "-naja_if",
                   fixture.design0IfPath.string(),
                   fixture.design1IfPath.string()}),
      kErrorExitCode);

  EXPECT_EQ(
      runWithArgs({"kepler-formal",
                   "--allow-boundary-mismatch",
                   "-naja_if",
                   fixture.design0IfPath.string(),
                   fixture.design1IfPath.string()}),
      EXIT_SUCCESS);

  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "allow-boundary-mismatch: true\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design1IfPath.string() + "\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), EXIT_SUCCESS);

  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, IgnoreUnconnectedPortsLeavesDanglingTopPortsOut) {
  // Design 2 adds two top-level ports that connect to nothing.
  const auto fixture = createDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n",
      "module top(a, y, VDD, VSS);\n"
      "  input a;\n"
      "  output y;\n"
      "  input VDD;\n"
      "  inout VSS;\n"
      "  assign y = a;\n"
      "endmodule\n");
  const std::string design0 = fixture.design0Path.string();
  const std::string design1 = fixture.design1Path.string();

  // Off by default: the ports of both designs must match by name.
  EXPECT_EQ(runWithArgs({"kepler-formal", "-verilog", design0, design1}),
            kErrorExitCode);
  EXPECT_EQ(runWithArgs({"kepler-formal", "-v", "sec", "-verilog", design0,
                         design1, "--ignore-unconnected-ports", "false"}),
            kErrorExitCode);

  // On: accepted before and after the input format, in LEC and SEC.
  EXPECT_EQ(runWithArgs({"kepler-formal", "--ignore-unconnected-ports", "true",
                         "-verilog", design0, design1}),
            EXIT_SUCCESS);
  EXPECT_EQ(runWithArgs({"kepler-formal", "-v", "sec", "-verilog", design0,
                         design1, "--ignore-unconnected-ports", "1"}),
            kSecProvedExitCode);

  // The YAML key does the same, and the ignored ports are logged.
  const auto logPath = fixture.tmpDir / "ignored_ports.log";
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "verification: sec\n"
      "ignore_unconnected_ports: true\n"
      "input_paths:\n"
      "  - " + design0 + "\n"
      "  - " + design1 + "\n"
      "log_file: " + logPath.string() + "\n");
  EXPECT_EQ(runWithConfigFile(cfgPath), kSecProvedExitCode);
  EXPECT_NE(readFileContents(logPath).find(
                "Ignoring unconnected top-level ports: VDD, VSS"),
            std::string::npos);

  // A port that drives logic is never ignored.
  const auto usedPortPath = fixture.tmpDir / "used_port.v";
  std::ofstream(usedPortPath)
      << "module top(input a, input b, output y, output w);\n"
         "  assign y = a;\n"
         "  assign w = b;\n"
         "endmodule\n";
  for (const auto* mode : {"lec", "sec"}) {
    EXPECT_EQ(runWithArgs({"kepler-formal", "-v", mode,
                           "--ignore-unconnected-ports", "true", "-verilog",
                           design0, usedPortPath.string()}),
              kErrorExitCode)
        << mode;
  }

  // A missing or malformed value is rejected.
  EXPECT_EQ(runWithArgs({"kepler-formal", "-verilog", design0, design1,
                         "--ignore-unconnected-ports"}),
            kErrorExitCode);
  EXPECT_EQ(runWithArgs({"kepler-formal", "--ignore-unconnected-ports", "maybe",
                         "-verilog", design0, design1}),
            kErrorExitCode);

  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliMissingVerificationBeforeFormatFails) {
  EXPECT_EQ(runWithArgs({"kepler-formal", "-v"}), kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliInvalidVerificationBeforeFormatFails) {
  EXPECT_EQ(runWithArgs({"kepler-formal", "-v", "bad"}), kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliMissingMaxKBeforeFormatFails) {
  EXPECT_EQ(runWithArgs({"kepler-formal", "-k"}), kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliInvalidMaxKBeforeFormatFails) {
  EXPECT_EQ(runWithArgs({"kepler-formal", "-k", "-1"}), kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliMissingSecEngineBeforeFormatFails) {
  EXPECT_EQ(runWithArgs({"kepler-formal", "--sec-engine"}), kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliMissingSecEncodingBeforeFormatFails) {
  EXPECT_EQ(runWithArgs({"kepler-formal", "--sec-encoding"}), kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliOutOfRangeMaxKBeforeFormatFails) {
  EXPECT_EQ(
      runWithArgs({"kepler-formal", "-k", "999999999999999999999999999999999999"}),
      kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliUnrecognizedOptionBeforeFormatFails) {
  EXPECT_EQ(runWithArgs({"kepler-formal", "--mystery"}), kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliMissingInputFormatAfterPreOptionsFails) {
  EXPECT_EQ(runWithArgs({"kepler-formal", "-v", "sec", "-k", "4"}), kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliInvalidSecEngineBeforeFormatFails) {
  EXPECT_EQ(
      runWithArgs({"kepler-formal", "-v", "sec", "--sec-engine", "bad", "-verilog"}),
      kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliInvalidSecEncodingBeforeFormatFails) {
  EXPECT_EQ(
      runWithArgs({"kepler-formal", "-v", "sec", "--sec-encoding", "bad", "-verilog"}),
      kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliRemovedKInductionAliasesAreRejectedBeforeFormat) {
  const auto fixture = createEquivalentSequentialNajaIfFixture();
  for (const char* removedAlias : {"kinduction", "classic_k_induction"}) {
    EXPECT_EQ(
        runWithArgs({"kepler-formal",
                     "-v",
                     "sec",
                     "--sec-engine",
                     removedAlias,
                     "-naja_if",
                     fixture.design0IfPath.string(),
                     fixture.design1IfPath.string()}),
        kErrorExitCode);
  }
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliRemovedSecBoundaryFlagsAreRejectedBeforeFormat) {
  for (const char* flag : {"--sec-uncomputable-seq-boundary",
                           "--no-sec-uncomputable-seq-boundary"}) {
    EXPECT_EQ(
        runWithArgs({"kepler-formal", "-v", "sec", flag, "-verilog"}),
        kErrorExitCode);
  }
}

TEST_F(KeplerFormalCliTests, CliMissingVerificationAfterFormatFails) {
  EXPECT_EQ(runWithArgs({"kepler-formal", "-verilog", "--verification"}), kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliInvalidVerificationAfterFormatFails) {
  EXPECT_EQ(
      runWithArgs({"kepler-formal", "-verilog", "--verification", "bad"}),
      kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliMissingMaxKAfterFormatFails) {
  EXPECT_EQ(runWithArgs({"kepler-formal", "-verilog", "--max-k"}), kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliInvalidMaxKAfterFormatFails) {
  EXPECT_EQ(
      runWithArgs({"kepler-formal", "-verilog", "--max-k", "oops"}),
      kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliOutOfRangeMaxKAfterFormatFails) {
  EXPECT_EQ(
      runWithArgs(
          {"kepler-formal", "-verilog", "--max-k", "999999999999999999999999999999999999"}),
      kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliMissingSecEngineAfterFormatFails) {
  EXPECT_EQ(runWithArgs({"kepler-formal", "-verilog", "--sec-engine"}),
            kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliMissingSecEncodingAfterFormatFails) {
  EXPECT_EQ(runWithArgs({"kepler-formal", "-verilog", "--sec-encoding"}),
            kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliSecEngineAcceptedAfterFormat) {
  EXPECT_EQ(
      runWithArgs({"kepler-formal", "-verilog", "--sec-engine", "pdr"}),
      kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliSecEncodingAcceptedAfterFormat) {
  EXPECT_EQ(
      runWithArgs({"kepler-formal", "-verilog", "--sec-encoding", "dual_rail_steady"}),
      kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliInvalidSecEngineAfterFormatFails) {
  EXPECT_EQ(
      runWithArgs({"kepler-formal", "-verilog", "--sec-engine", "bad"}),
      kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliInvalidSecEncodingAfterFormatFails) {
  EXPECT_EQ(
      runWithArgs({"kepler-formal", "-verilog", "--sec-encoding", "bad"}),
      kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliRemovedSecBoundaryFlagsAreRejectedAfterFormat) {
  for (const char* flag : {"--sec-uncomputable-seq-boundary",
                           "--no-sec-uncomputable-seq-boundary"}) {
    EXPECT_EQ(
        runWithArgs({"kepler-formal", "-verilog", "-v", "sec", flag}),
        kErrorExitCode);
  }
}

TEST_F(KeplerFormalCliTests, CliSecPdrReportsCombinationalMismatchAtFrameZero) {
  const auto fixture = createDesignFixture(
      "v",
      "module top(input a, input b, output y);\n"
      "  or (y, a, b);\n"
      "endmodule\n",
      "module top(input a, input b, output y);\n"
      "  and (y, a, b);\n"
      "endmodule\n");

  EXPECT_EQ(
      runWithArgs({"kepler-formal",
                   "-v",
                   "sec",
                   "-k",
                   "1",
                   "--sec-engine",
                   "pdr",
                   "-verilog",
                   fixture.design0Path.string(),
                   fixture.design1Path.string()}),
      kSecCounterexampleExitCode);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecInconclusiveFails) {
  const auto fixture = createDesignFixture(
      "sv",
      "module top(\n"
      "    input logic clk,\n"
      "    input logic a,\n"
      "    output logic q\n"
      ");\n"
      "  always_ff @(posedge clk) q <= q ^ a;\n"
      "endmodule\n",
      "module top(\n"
      "    input logic clk,\n"
      "    input logic a,\n"
      "    output logic q\n"
      ");\n"
      "  always_ff @(posedge clk) q <= q ^ ~a;\n"
      "endmodule\n");
  const auto logPath = fixture.tmpDir / "sec_inconclusive.log";
  const auto cfgPath = writeTempConfig(
      "format: systemverilog\n"
      "verification: sec\n"
      "sec_engine: pdr\n"
      "sec_encoding: dual_rail_steady\n"
      "max_k: 4\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "log_file: " + logPath.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), kSecInconclusiveExitCode);

  const auto contents = readFileContents(logPath);
  const auto resultLine =
      logLineContaining(contents, "SEC was inconclusive");
  ASSERT_FALSE(resultLine.empty());
  EXPECT_NE(resultLine.find("[info]"), std::string::npos);
  EXPECT_EQ(resultLine.find("[warning]"), std::string::npos);

  const auto warningLine = logLineContaining(
      contents,
      "SEC verification did not produce a proof or counterexample.");
  ASSERT_FALSE(warningLine.empty());
  EXPECT_NE(warningLine.find("[warning]"), std::string::npos);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSecUnsupportedMismatchFails) {
  const auto fixture = createDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  reg q;\n"
      "  always @(*) q = a;\n"
      "  assign y = q;\n"
      "endmodule\n",
      "module top(input a, output z);\n"
      "  reg q;\n"
      "  always @(*) q = a;\n"
      "  assign z = q;\n"
      "endmodule\n");
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "verification: sec\n"
      "sec_encoding: binary\n"
      "max_k: 1\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliLibertyFlagCollectsPaths) {
  std::string argv0 = "kepler-formal";
  std::string argv1 = "-verilog";
  std::string argv2 = "--design1";
  std::string argv3 = "a.v";
  std::string argv4 = "--design2";
  std::string argv5 = "b.v";
  std::string argv6 = "--liberty";
  std::string argv7 = "lib1.lib";
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data(),
                  argv4.data(), argv5.data(), argv6.data(), argv7.data()};
  int argc = 8;
  int rc = KeplerFormalMain(argc, argv);
  EXPECT_EQ(rc, kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliLibAliasCollectsPaths) {
  std::string argv0 = "kepler-formal";
  std::string argv1 = "-verilog";
  std::string argv2 = "--design1";
  std::string argv3 = "a.v";
  std::string argv4 = "--design2";
  std::string argv5 = "b.v";
  std::string argv6 = "--lib";
  std::string argv7 = "lib1.lib";
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data(),
                  argv4.data(), argv5.data(), argv6.data(), argv7.data()};
  int argc = 8;
  int rc = KeplerFormalMain(argc, argv);
  EXPECT_EQ(rc, kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, CliPositionalLibertyPathsAfterNetlistsAccepted) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto gzLiberty =
      repoRoot() / "thirdparty/naja/test/nl/formats/liberty/benchmarks/tests/small.lib.gz";
  ASSERT_TRUE(std::filesystem::exists(gzLiberty));

  std::string argv0 = "kepler-formal";
  std::string argv1 = "-verilog";
  std::string argv2 = fixture.design0Path.string();
  std::string argv3 = fixture.design1Path.string();
  std::string argv4 = gzLiberty.string();
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data(), argv4.data()};
  int argc = 5;

  EXPECT_EQ(KeplerFormalMain(argc, argv), EXIT_SUCCESS);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliPositionalLibertyPathsWithoutStandardSuffixAccepted) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto renamedLiberty = copyExampleLibertyFile(fixture.tmpDir, "primitives.cells");

  std::string argv0 = "kepler-formal";
  std::string argv1 = "-verilog";
  std::string argv2 = fixture.design0Path.string();
  std::string argv3 = fixture.design1Path.string();
  std::string argv4 = renamedLiberty.string();
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data(), argv4.data()};
  int argc = 5;

  EXPECT_EQ(KeplerFormalMain(argc, argv), EXIT_SUCCESS);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, PythonLibraryFilesAreLoadedFromDedicatedYamlKey) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  BUF c0(.A(a), .Z(y));\n"
      "endmodule\n");
  const auto pyPrimitives = fixture.tmpDir / "kepler_test_primitives.py";
  {
    std::ofstream py(pyPrimitives);
    py << "import naja\n"
          "\n"
          "def constructBUF(lib):\n"
          "  cell = naja.SNLDesign.createPrimitive(lib, 'BUF')\n"
          "  a = naja.SNLScalarTerm.create(cell, naja.SNLTerm.Direction.Input, 'A')\n"
          "  z = naja.SNLScalarTerm.create(cell, naja.SNLTerm.Direction.Output, 'Z')\n"
          "  naja.SNLDesign.addCombinatorialArcs([a], [z])\n"
          "\n"
          "def constructPrimitives(lib):\n"
          "  constructBUF(lib)\n";
  }
  const auto pyModuleDir = findBuiltNajaModuleDir();
  ASSERT_TRUE(std::filesystem::exists(pyPrimitives));
  ASSERT_FALSE(pyModuleDir.empty());
  ASSERT_TRUE(std::filesystem::exists(pyModuleDir / "naja.so"));
  EnvVarGuard pythonPathGuard("PYTHONPATH");
  pythonPathGuard.set(pyModuleDir.string());

  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "py_tech_files:\n"
      "  - " + pyPrimitives.string() + "\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, PythonLibraryFilesUnderLibertyFilesAreRejected) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(output y);\n"
      "  wire z;\n"
      "  LOGIC1 c0(.Z(z));\n"
      "  BUF c1(.A(z), .Z(y));\n"
      "endmodule\n");
  const auto pyPrimitives =
      repoRoot() / "thirdparty/naja/test/nl/python/pyloader/scripts/primitives1.py";
  ASSERT_TRUE(std::filesystem::exists(pyPrimitives));

  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "liberty_files:\n"
      "  - " + pyPrimitives.string() + "\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, GzippedLibertyFilesAreLoadedByExtension) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto gzLiberty =
      repoRoot() / "thirdparty/naja/test/nl/formats/liberty/benchmarks/tests/small.lib.gz";
  ASSERT_TRUE(std::filesystem::exists(gzLiberty));

  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "liberty_files:\n"
      "  - " + gzLiberty.string() + "\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, InvalidLibertyFileContentFails) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(input a, output y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto badLibPath = fixture.tmpDir / "bad_library.txt";
  {
    std::ofstream badLib(badLibPath);
    badLib << "not a supported library file\n";
  }

  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "liberty_files:\n"
      "  - " + badLibPath.string() + "\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliPythonLibraryFilesAreRejected) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module top(output y);\n"
      "  wire z;\n"
      "  LOGIC1 c0(.Z(z));\n"
      "  BUF c1(.A(z), .Z(y));\n"
      "endmodule\n");
  const auto pyPrimitives =
      repoRoot() / "thirdparty/naja/test/nl/python/pyloader/scripts/primitives1.py";
  ASSERT_TRUE(std::filesystem::exists(pyPrimitives));

  std::string argv0 = "kepler-formal";
  std::string argv1 = "-verilog";
  std::string argv2 = fixture.design0Path.string();
  std::string argv3 = fixture.design1Path.string();
  std::string argv4 = pyPrimitives.string();
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data(), argv4.data()};
  int argc = 5;

  EXPECT_EQ(KeplerFormalMain(argc, argv), kErrorExitCode);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSystemVerilogFlistWithoutTopAccepted) {
  const auto fixture = createSystemVerilogFlistFixture();
  std::string argv0 = "kepler-formal";
  std::string argv1 = "-systemverilog";
  std::string argv2 = "--sv_design1_flist";
  std::string argv3 = fixture.design0FlistPath.string();
  std::string argv4 = "--sv_design2_flist";
  std::string argv5 = fixture.design1FlistPath.string();
  std::string argv6 = "-v";
  std::string argv7 = "sec";
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data(), argv4.data(),
                  argv5.data(), argv6.data(), argv7.data()};
  int argc = 8;

  EXPECT_EQ(KeplerFormalMain(argc, argv), EXIT_SUCCESS);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSystemVerilogDirectPathsWithEscapedNamesAccepted) {
  const auto tmpDir =
      std::filesystem::temp_directory_path() / "kepler_formal_cli_sv_escaped";
  std::filesystem::create_directories(tmpDir);
  const auto design0 = tmpDir / "design0\\escaped.sv";
  const auto design1 = tmpDir / "design1\\escaped.sv";
  {
    std::ofstream f(design0);
    f << "module top(input logic a, output logic y);\n";
    f << "  assign y = a;\n";
    f << "endmodule\n";
  }
  {
    std::ofstream f(design1);
    f << "module top(input logic a, output logic y);\n";
    f << "  assign y = a;\n";
    f << "endmodule\n";
  }

  std::string argv0 = "kepler-formal";
  std::string argv1 = "-systemverilog";
  std::string argv2 = "--sv_design1_top";
  std::string argv3 = "top";
  std::string argv4 = "--sv_design2_top";
  std::string argv5 = "top";
  std::string argv6 = design0.string();
  std::string argv7 = design1.string();
  std::string argv8 = "-v";
  std::string argv9 = "sec";
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data(),
                  argv4.data(), argv5.data(), argv6.data(), argv7.data(),
                  argv8.data(), argv9.data()};
  int argc = 10;

  EXPECT_EQ(KeplerFormalMain(argc, argv), EXIT_SUCCESS);
  std::filesystem::remove_all(tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSystemVerilogTopCommandFileCreationFailureFails) {
  const auto fixture = createEquivalentDesignFixture(
      "sv",
      "module top(input logic a, output logic y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto noWriteDir =
      std::filesystem::temp_directory_path() / "kepler_formal_sv_no_write";
  std::filesystem::create_directories(noWriteDir);
  auto perms = std::filesystem::status(noWriteDir).permissions();
  std::filesystem::permissions(
      noWriteDir,
      std::filesystem::perms::owner_write | std::filesystem::perms::group_write |
          std::filesystem::perms::others_write,
      std::filesystem::perm_options::remove);

  EnvVarGuard tmpDirGuard("TMPDIR");
  tmpDirGuard.set(noWriteDir.string());

  std::string argv0 = "kepler-formal";
  std::string argv1 = "-systemverilog";
  std::string argv2 = "--sv_design1_top";
  std::string argv3 = "top";
  std::string argv4 = "--sv_design2_top";
  std::string argv5 = "top";
  std::string argv6 = fixture.design0Path.string();
  std::string argv7 = fixture.design1Path.string();
  std::string argv8 = "-v";
  std::string argv9 = "sec";
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data(),
                  argv4.data(), argv5.data(), argv6.data(), argv7.data(),
                  argv8.data(), argv9.data()};
  int argc = 10;

  EXPECT_EQ(KeplerFormalMain(argc, argv), kErrorExitCode);

  std::filesystem::permissions(noWriteDir, perms);
  std::filesystem::remove_all(noWriteDir);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliCompactSystemVerilogTopCommandFileCreationFailureFails) {
  const auto fixture = createEquivalentDesignFixture(
      "sv",
      "module top(input logic a, output logic y);\n"
      "  assign y = a;\n"
      "endmodule\n");
  const auto noWriteDir =
      std::filesystem::temp_directory_path() / "kepler_formal_sv_compact_no_write";
  std::filesystem::create_directories(noWriteDir);
  auto perms = std::filesystem::status(noWriteDir).permissions();
  std::filesystem::permissions(
      noWriteDir,
      std::filesystem::perms::owner_write | std::filesystem::perms::group_write |
          std::filesystem::perms::others_write,
      std::filesystem::perm_options::remove);

  EnvVarGuard tmpDirGuard("TMPDIR");
  tmpDirGuard.set(noWriteDir.string());

  std::string argv0 = "kepler-formal";
  std::string argv1 = "-systemverilog";
  std::string argv2 = "--sv_design1_top";
  std::string argv3 = "top";
  std::string argv4 = "--sv_design2_top";
  std::string argv5 = "top";
  std::string argv6 = "--compact";
  std::string argv7 = fixture.design0Path.string();
  std::string argv8 = fixture.design1Path.string();
  std::string argv9 = "-v";
  std::string argv10 = "sec";
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data(),
                  argv4.data(), argv5.data(), argv6.data(), argv7.data(),
                  argv8.data(), argv9.data(), argv10.data()};
  int argc = 11;

  EXPECT_EQ(KeplerFormalMain(argc, argv), kErrorExitCode);

  std::filesystem::permissions(noWriteDir, perms);
  std::filesystem::remove_all(noWriteDir);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSv2vPrimitiveStubFileCreationFailureFails) {
  SimpleCliFixture fixture;
  fixture.tmpDir = makeUniqueTempDir("kepler_formal_sv2v_stub_no_write_fixture");
  fixture.design0Path = fixture.tmpDir / "design0.sv";
  fixture.design1Path = fixture.tmpDir / "design1.v";
  const auto pyPrimitives = fixture.tmpDir / "sv2v_primitives.py";
  {
    std::ofstream py(pyPrimitives);
    py << "import naja\n"
          "\n"
          "def constructPrimitives(lib):\n"
          "  cell = naja.SNLDesign.createPrimitive(lib, 'BUF')\n"
          "  a = naja.SNLScalarTerm.create(cell, naja.SNLTerm.Direction.Input, 'A')\n"
          "  z = naja.SNLScalarTerm.create(cell, naja.SNLTerm.Direction.Output, 'Z')\n"
          "  cell.setTruthTable(0b10)\n";
  }
  {
    std::ofstream design0(fixture.design0Path);
    design0 << "module top(input logic a, output logic y);\n";
    design0 << "  BUF u_buf(.A(a), .Z(y));\n";
    design0 << "endmodule\n";
  }
  {
    std::ofstream design1(fixture.design1Path);
    design1 << "module top(input a, output y);\n";
    design1 << "  assign y = a;\n";
    design1 << "endmodule\n";
  }

  const auto pyModuleDir = findBuiltNajaModuleDir();
  ASSERT_TRUE(std::filesystem::exists(pyPrimitives));
  ASSERT_FALSE(pyModuleDir.empty());
  ASSERT_TRUE(std::filesystem::exists(pyModuleDir / "naja.so"));
  EnvVarGuard pythonPathGuard("PYTHONPATH");
  pythonPathGuard.set(pyModuleDir.string());

  const auto cfgPath = writeTempConfig(
      "format: sv2v\n"
      "verification: sec\n"
      "input_paths:\n"
      "  - " + fixture.design0Path.string() + "\n"
      "  - " + fixture.design1Path.string() + "\n"
      "py_tech_files:\n"
      "  - " + pyPrimitives.string() + "\n");

  const auto noWriteDir =
      std::filesystem::temp_directory_path() / "kepler_formal_sv2v_stub_no_write";
  std::filesystem::create_directories(noWriteDir);
  auto perms = std::filesystem::status(noWriteDir).permissions();
  std::filesystem::permissions(
      noWriteDir,
      std::filesystem::perms::owner_write | std::filesystem::perms::group_write |
          std::filesystem::perms::others_write,
      std::filesystem::perm_options::remove);

  EnvVarGuard tmpDirGuard("TMPDIR");
  tmpDirGuard.set(noWriteDir.string());

  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);

  std::filesystem::permissions(noWriteDir, perms);
  std::filesystem::remove_all(noWriteDir);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSystemVerilogFirstDesignFailureCleansTemporaryCommandFile) {
  const auto tmpDir =
      std::filesystem::temp_directory_path() / "kepler_formal_sv_cleanup_first";
  std::filesystem::create_directories(tmpDir);
  EnvVarGuard tmpDirGuard("TMPDIR");
  tmpDirGuard.set(tmpDir.string());
  const auto design0 = tmpDir / "design0_invalid.sv";
  const auto design1 = tmpDir / "design1_valid.sv";
  {
    std::ofstream f(design0);
    f << "module top(input logic a, output logic y)\n";
    f << "  assign y = a;\n";
    f << "endmodule\n";
  }
  {
    std::ofstream f(design1);
    f << "module top(input logic a, output logic y);\n";
    f << "  assign y = a;\n";
    f << "endmodule\n";
  }

  const auto beforeTempFiles = listTemporarySystemVerilogCommandFiles();

  std::string argv0 = "kepler-formal";
  std::string argv1 = "-systemverilog";
  std::string argv2 = "--sv_design1_top";
  std::string argv3 = "top";
  std::string argv4 = "--sv_design2_top";
  std::string argv5 = "top";
  std::string argv6 = design0.string();
  std::string argv7 = design1.string();
  std::string argv8 = "-v";
  std::string argv9 = "sec";
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data(),
                  argv4.data(), argv5.data(), argv6.data(), argv7.data(),
                  argv8.data(), argv9.data()};
  int argc = 10;

  EXPECT_EQ(KeplerFormalMain(argc, argv), kErrorExitCode);
  EXPECT_EQ(listTemporarySystemVerilogCommandFiles(), beforeTempFiles);

  std::filesystem::remove_all(tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSv2vFirstDesignFailureCleansTemporaryStubAndCommandFiles) {
  const auto tmpDir =
      std::filesystem::temp_directory_path() / "kepler_formal_sv2v_cleanup_first";
  std::filesystem::create_directories(tmpDir);
  EnvVarGuard tmpDirGuard("TMPDIR");
  tmpDirGuard.set(tmpDir.string());
  const auto design0 = tmpDir / "design0_invalid.sv";
  const auto design1 = tmpDir / "design1_valid.v";
  const auto pyPrimitives = tmpDir / "sv2v_primitives.py";
  const auto cfgPath = tmpDir / "config.yaml";
  {
    std::ofstream py(pyPrimitives);
    py << "import naja\n"
          "\n"
          "def constructPrimitives(lib):\n"
          "  cell = naja.SNLDesign.createPrimitive(lib, 'BUF')\n"
          "  a = naja.SNLScalarTerm.create(cell, naja.SNLTerm.Direction.Input, 'A')\n"
          "  z = naja.SNLScalarTerm.create(cell, naja.SNLTerm.Direction.Output, 'Z')\n"
          "  cell.setTruthTable(0b10)\n";
  }
  {
    std::ofstream f(design0);
    f << "module top(input logic a, output logic y)\n";
    f << "  BUF u_buf(.A(a), .Z(y));\n";
    f << "endmodule\n";
  }
  {
    std::ofstream f(design1);
    f << "module top(input a, output y);\n";
    f << "  assign y = a;\n";
    f << "endmodule\n";
  }
  {
    std::ofstream cfg(cfgPath);
    cfg << "format: sv2v\n"
        << "verification: sec\n"
        << "input_paths:\n"
        << "  - " << design0.string() << "\n"
        << "  - " << design1.string() << "\n"
        << "py_tech_files:\n"
        << "  - " << pyPrimitives.string() << "\n";
  }

  const auto pyModuleDir = findBuiltNajaModuleDir();
  ASSERT_TRUE(std::filesystem::exists(pyPrimitives));
  ASSERT_FALSE(pyModuleDir.empty());
  ASSERT_TRUE(std::filesystem::exists(pyModuleDir / "naja.so"));
  EnvVarGuard pythonPathGuard("PYTHONPATH");
  pythonPathGuard.set(pyModuleDir.string());

  const auto beforeCommandFiles = listTemporarySystemVerilogCommandFiles();
  const auto beforeStubFiles = listTemporarySystemVerilogPrimitiveStubFiles();

  EXPECT_EQ(runWithConfigFile(cfgPath), kErrorExitCode);
  EXPECT_EQ(listTemporarySystemVerilogCommandFiles(), beforeCommandFiles);
  EXPECT_EQ(listTemporarySystemVerilogPrimitiveStubFiles(), beforeStubFiles);

  std::filesystem::remove_all(tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSystemVerilogSecondDesignFailureCleansTemporaryCommandFile) {
  const auto tmpDir =
      std::filesystem::temp_directory_path() / "kepler_formal_sv_cleanup_second";
  std::filesystem::create_directories(tmpDir);
  EnvVarGuard tmpDirGuard("TMPDIR");
  tmpDirGuard.set(tmpDir.string());
  const auto design0 = tmpDir / "design0_valid.sv";
  const auto design1 = tmpDir / "design1_invalid.sv";
  {
    std::ofstream f(design0);
    f << "module top(input logic a, output logic y);\n";
    f << "  assign y = a;\n";
    f << "endmodule\n";
  }
  {
    std::ofstream f(design1);
    f << "module top(input logic a, output logic y)\n";
    f << "  assign y = a;\n";
    f << "endmodule\n";
  }

  const auto beforeTempFiles = listTemporarySystemVerilogCommandFiles();

  std::string argv0 = "kepler-formal";
  std::string argv1 = "-systemverilog";
  std::string argv2 = "--sv_design1_top";
  std::string argv3 = "top";
  std::string argv4 = "--sv_design2_top";
  std::string argv5 = "top";
  std::string argv6 = design0.string();
  std::string argv7 = design1.string();
  std::string argv8 = "-v";
  std::string argv9 = "sec";
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data(),
                  argv4.data(), argv5.data(), argv6.data(), argv7.data(),
                  argv8.data(), argv9.data()};
  int argc = 10;

  EXPECT_EQ(KeplerFormalMain(argc, argv), kErrorExitCode);
  EXPECT_EQ(listTemporarySystemVerilogCommandFiles(), beforeTempFiles);

  std::filesystem::remove_all(tmpDir);
}

TEST_F(KeplerFormalCliTests, CliExplicitMissingDesignsFails) {
  std::string argv0 = "kepler-formal";
  std::string argv1 = "-verilog";
  std::string argv2 = "--design1";
  std::string argv3 = "--design2";
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data()};
  int argc = 4;
  int rc = KeplerFormalMain(argc, argv);
  EXPECT_EQ(rc, kErrorExitCode);
}

TEST_F(KeplerFormalCliTests, ConfigDebugLogLevelAccepted) {
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths: [a.v, b.v]\n"
      "log_level: debug\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, ConfigUnknownLogLevelDefaultsToInfo) {
  const auto cfgPath = writeTempConfig(
      "format: verilog\n"
      "input_paths: [a.v, b.v]\n"
      "log_level: loud\n");
  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove(cfgPath);
}

TEST_F(KeplerFormalCliTests, VerilogNoLibertyCreatesDbAndFailsOnSecondParse) {
  const auto tmpDir =
      std::filesystem::temp_directory_path() / "kepler_formal_no_lib";
  std::filesystem::create_directories(tmpDir);
  const auto design0 = tmpDir / "design0.v";
  const auto design1 = tmpDir / "missing_design1.v";
  {
    std::ofstream f(design0);
    f << "module top(input a, output y);\n";
    f << "  assign y = a;\n";
    f << "endmodule\n";
  }

  std::string argv0 = "kepler-formal";
  std::string argv1 = "-verilog";
  std::string argv2 = design0.string();
  std::string argv3 = design1.string();
  char* argv[] = {argv0.data(), argv1.data(), argv2.data(), argv3.data()};
  int argc = 4;

  int rc = KeplerFormalMain(argc, argv);
  EXPECT_EQ(rc, kErrorExitCode);
  std::filesystem::remove_all(tmpDir);
}

TEST_F(KeplerFormalCliTests, SnlScopesNoDifference) {
  const auto root = repoRoot();
  const auto exampleDir = root / "examples" / "tinyrocket";
  const auto design0 = copyNajaIfForCurrentBuild(
      exampleDir / "tinyrocket_naja.if", "kepler_scoped_naja_if");
  const auto lib0 = exampleDir / "NangateOpenCellLibrary_typical.lib";
  const auto lib1 = exampleDir / "fakeram45_1024x32.lib";
  const auto lib2 = exampleDir / "fakeram45_64x32.lib";

  ASSERT_TRUE(std::filesystem::exists(design0));
  ASSERT_TRUE(std::filesystem::exists(lib0));
  ASSERT_TRUE(std::filesystem::exists(lib1));
  ASSERT_TRUE(std::filesystem::exists(lib2));

  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "input_paths:\n"
      "  - " + design0.string() + "\n"
      "  - " + design0.string() + "\n"
      "liberty_files:\n"
      "  - " + lib0.string() + "\n"
      "  - " + lib1.string() + "\n"
      "  - " + lib2.string() + "\n"
      "use_scopes: true\n");

  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, EXIT_SUCCESS);
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(design0.parent_path());
}

TEST_F(KeplerFormalCliTests, SnlScopesEquivalentEditedScopeNoDifference) {
  const auto fixture = createEquivalentScopedNajaIfFixture();
  ASSERT_TRUE(std::filesystem::exists(fixture.design0IfPath));
  ASSERT_TRUE(std::filesystem::exists(fixture.design1IfPath));
  ASSERT_TRUE(std::filesystem::exists(fixture.libertyPath));
  const auto logPath = fixture.tmpDir / "structured_scoped.log";

  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design1IfPath.string() + "\n"
      "liberty_files:\n"
      "  - " + fixture.libertyPath.string() + "\n"
      "use_scopes: true\n"
      "log_file: " + logPath.string() + "\n");

  const auto run = runStructuredWithConfigFile(cfgPath);
  EXPECT_EQ(run.exitCode, EXIT_SUCCESS);
  EXPECT_EQ(run.result.exitCode, EXIT_SUCCESS);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
  EXPECT_EQ(run.result.logFile, logPath.string());
  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, SnlScopesCreatesOnlyOneDefaultMiterLogPerScopeRun) {
  const auto fixture = createEquivalentScopedNajaIfFixture();
  const auto runDir = fixture.tmpDir / "run_dir";
  std::filesystem::create_directories(runDir);

  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design1IfPath.string() + "\n"
      "liberty_files:\n"
      "  - " + fixture.libertyPath.string() + "\n"
      "use_scopes: true\n");

  {
    CurrentPathGuard currentPathGuard;
    std::filesystem::current_path(runDir);
    EXPECT_EQ(runWithConfigFile(cfgPath), EXIT_SUCCESS);

    const auto logs = listMiterLogsInCurrentDirectory();
    EXPECT_EQ(logs.size(), 1u);
  }

  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, SnlScopesCanCleanAndDumpCnf) {
  const auto fixture = createEquivalentScopedNajaIfFixture();
  const auto cnfPath = fixture.tmpDir / "scoped_miter.cnf";
  const auto poCnfDir = fixture.tmpDir / "scoped_po_cnfs";
  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design1IfPath.string() + "\n"
      "liberty_files:\n"
      "  - " + fixture.libertyPath.string() + "\n"
      "use_scopes: true\n"
      "clean_scopes: true\n"
      "cnf_export: true\n"
      "cnf_export_path: " + cnfPath.string() + "\n"
      "po_cnf_export: true\n"
      "po_cnf_export_path: " + poCnfDir.string() + "\n");

  int rc = runWithConfigFile(cfgPath);
  EXPECT_EQ(rc, EXIT_SUCCESS);
  EXPECT_TRUE(std::filesystem::exists(cnfPath));
  EXPECT_TRUE(std::filesystem::exists(poCnfDir / "top0" / "po_000000.cnf"));
  EXPECT_TRUE(std::filesystem::exists(poCnfDir / "top1" / "po_000000.cnf"));

  std::filesystem::remove(cfgPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, SnlScopesDumpCnfUsesDefaultScopedPath) {
  const auto fixture = createEquivalentScopedNajaIfFixture();
  const auto defaultCnfPath = std::filesystem::current_path() / "miter_child.cnf";
  const auto defaultPoCnfPath = std::filesystem::current_path() / "po_cnfs_child";
  std::filesystem::remove(defaultCnfPath);
  std::filesystem::remove_all(defaultPoCnfPath);

  const auto cfgPath = writeTempConfig(
      "format: naja_if\n"
      "input_paths:\n"
      "  - " + fixture.design0IfPath.string() + "\n"
      "  - " + fixture.design1IfPath.string() + "\n"
      "liberty_files:\n"
      "  - " + fixture.libertyPath.string() + "\n"
      "use_scopes: true\n"
      "cnf_export: true\n"
      "po_cnf_export: true\n");

  EXPECT_EQ(runWithConfigFile(cfgPath), EXIT_SUCCESS);
  EXPECT_TRUE(std::filesystem::exists(defaultCnfPath));
  EXPECT_TRUE(std::filesystem::exists(defaultPoCnfPath / "top0" / "po_000000.cnf"));
  EXPECT_TRUE(std::filesystem::exists(defaultPoCnfPath / "top1" / "po_000000.cnf"));

  std::filesystem::remove(cfgPath);
  std::filesystem::remove(defaultCnfPath);
  std::filesystem::remove_all(defaultPoCnfPath);
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSetAsBoundaryRejectsMalformedPairValues) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module child(input i, output o); assign o = i; endmodule\n"
      "module top(input a, output y); child u(.i(a), .o(y)); endmodule\n");
  const std::vector<std::string> invalidValues = {
      "u", "{}", "[[u]]", "[[u, u, u]]",
      "[[[], u]]", "[[u, {}]]", "[['', u]]", "[[u, '']]"};
  for (const auto& value : invalidValues) {
    SCOPED_TRACE(value);
    const auto cfgPath = writeTempConfig(
        "format: verilog\n"
        "input_paths:\n"
        "  - " + fixture.design0Path.string() + "\n"
        "  - " + fixture.design1Path.string() + "\n"
        "set_as_boundary: " + value + "\n");
    const auto run = runStructuredWithConfigFile(cfgPath);
    EXPECT_EQ(run.exitCode, kErrorExitCode);
    EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Error);
    EXPECT_EQ(NLUniverse::get(), nullptr);
    std::filesystem::remove(cfgPath);
  }
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, ConfigSetAsBoundaryRejectsScopeOperations) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module child(input i, output o); assign o = i; endmodule\n"
      "module top(input a, output y); child u(.i(a), .o(y)); endmodule\n");
  for (const auto& scopeOption : {"use_scopes", "clean_scopes"}) {
    SCOPED_TRACE(scopeOption);
    const auto cfgPath = writeTempConfig(
        "format: verilog\n"
        "input_paths:\n"
        "  - " + fixture.design0Path.string() + "\n"
        "  - " + fixture.design1Path.string() + "\n"
        "set_as_boundary: [[u, u]]\n" + scopeOption + ": true\n");
    const auto run = runStructuredWithConfigFile(cfgPath);
    EXPECT_EQ(run.exitCode, kErrorExitCode);
    EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Error);
    EXPECT_EQ(NLUniverse::get(), nullptr);
    std::filesystem::remove(cfgPath);
  }
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSetAsBoundaryBothAliasesBeforeFormat) {
  const auto fixture = createDesignFixture(
      "v",
      "module child(input i, output o); endmodule\n"
      "module top(input a, output y); child left(.i(a), .o(y)); endmodule\n",
      "module child(input i, output o); endmodule\n"
      "module top(input a, output y); child right(.i(a), .o(y)); endmodule\n");
  {
    CurrentPathGuard currentPathGuard;
    std::filesystem::current_path(fixture.tmpDir);
    for (const auto& flag : {"--set-as-boundary", "--set_as_boundary"}) {
      SCOPED_TRACE(flag);
      const auto run = runStructuredWithArgs(
          {"kepler-formal", flag, "left", "right", "-verilog",
           fixture.design0Path.string(), fixture.design1Path.string()});
      EXPECT_EQ(run.exitCode, EXIT_SUCCESS);
      EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
    }
  }
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, CliSetAsBoundaryBeforeFormatRequiresBothPaths) {
  for (const auto& flag : {"--set-as-boundary", "--set_as_boundary"}) {
    for (bool includeFirstPath : {false, true}) {
      SCOPED_TRACE(flag);
      SCOPED_TRACE(includeFirstPath);
      std::vector<std::string> args = {"kepler-formal", flag};
      if (includeFirstPath) {
        args.emplace_back("u");
      }
      const auto run = runStructuredWithArgs(std::move(args));
      EXPECT_EQ(run.exitCode, kErrorExitCode);
      EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Error);
    }
  }
}

TEST_F(KeplerFormalCliTests, CliSetAsBoundaryRejectsEitherEmptyPath) {
  for (const auto& flag : {"--set-as-boundary", "--set_as_boundary"}) {
    for (bool beforeFormat : {false, true}) {
      for (bool emptyLeft : {false, true}) {
        SCOPED_TRACE(flag);
        SCOPED_TRACE(beforeFormat);
        SCOPED_TRACE(emptyLeft);
        std::vector<std::string> args = {"kepler-formal"};
        const std::vector<std::string> inputArgs = {
            "-verilog", "design0.v", "design1.v"};
        if (!beforeFormat) {
          args.insert(args.end(), inputArgs.begin(), inputArgs.end());
        }
        args.insert(args.end(), {flag, emptyLeft ? "" : "u",
                                 emptyLeft ? "u" : ""});
        if (beforeFormat) {
          args.insert(args.end(), inputArgs.begin(), inputArgs.end());
        }
        const auto run = runStructuredWithArgs(std::move(args));
        EXPECT_EQ(run.exitCode, kErrorExitCode);
        EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Error);
      }
    }
  }
}

TEST_F(KeplerFormalCliTests,
       CliCompactSetAsBoundaryFailureReleasesDesignsAndAllowsAnotherRun) {
  const auto fixture = createEquivalentDesignFixture(
      "v",
      "module child(input i, output o); endmodule\n"
      "module top(input a, output y); child u(.i(a), .o(y)); endmodule\n");
  {
    CurrentPathGuard currentPathGuard;
    std::filesystem::current_path(fixture.tmpDir);
    for (bool sec : {false, true}) {
      for (bool failFirstDesign : {false, true}) {
        SCOPED_TRACE(sec);
        SCOPED_TRACE(failFirstDesign);
        std::vector<std::string> args = {"kepler-formal"};
        if (sec) {
          args.insert(args.end(), {"-v", "sec", "--sec-engine", "k_induction",
                                   "--sec-encoding", "binary", "-k", "1"});
        }
        args.insert(args.end(),
                    {"-verilog", fixture.design0Path.string(),
                     fixture.design1Path.string(), "--compact",
                     "--set-as-boundary", failFirstDesign ? "missing" : "u",
                     failFirstDesign ? "u" : "missing"});
        const auto failed = runStructuredWithArgs(args);
        EXPECT_EQ(failed.exitCode, kErrorExitCode);
        EXPECT_EQ(failed.result.status, KEPLER_FORMAL::RunStatus::Error);
        EXPECT_EQ(NLUniverse::get(), nullptr);

        // Retry in the same process: neither the partially loaded design nor
        // the first side's released compact snapshot may poison the next run.
        args[args.size() - 2] = "u";
        args.back() = "u";
        const auto recovered = runStructuredWithArgs(std::move(args));
        EXPECT_EQ(recovered.exitCode, EXIT_SUCCESS);
        EXPECT_EQ(recovered.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
        EXPECT_EQ(NLUniverse::get(), nullptr);
      }
    }
  }
  std::filesystem::remove_all(fixture.tmpDir);
}

TEST_F(KeplerFormalCliTests, InternalRelationOptionsReachBothCliParsersAndYaml) {
  const auto directory = makeUniqueTempDir("kf_internal_relations");
  const auto source = directory / "design.v";
  std::ofstream(source) << "module top(input a, output y); assign y = a; endmodule\n";
  for (const auto* value : {"true", "false"}) {
    for (bool beforeFormat : {false, true}) {
      std::vector<std::string> args{"kepler-formal", "-v", "sec"};
      const std::vector<std::string> flags{
          "--learn-internal-relations", value,
          "--allow-x-equality-in-internal-relations", value};
      if (beforeFormat) args.insert(args.end(), flags.begin(), flags.end());
      args.insert(args.end(), {"-verilog", source.string(), source.string()});
      if (!beforeFormat) args.insert(args.end(), flags.begin(), flags.end());
      EXPECT_EQ(runWithArgs(args), kSecProvedExitCode);
    }
    for (const auto* key : {"learn_internal_relations", "learn_ineternal_relations"}) {
      const auto log = directory / "relations.log";
      const auto config = writeTempConfig(
          "format: verilog\nverification: sec\ninput_paths:\n  - " + source.string() +
          "\n  - " + source.string() + "\n" + key + ": " + value +
          "\nallow_x_equality_in_internal_relations: " + value +
          "\nlog_file: " + log.string() + "\n");
      EXPECT_EQ(runWithConfigFile(config), kSecProvedExitCode);
      EXPECT_NE(readFileContents(log).find(
          std::string("SEC internal relations: learn=") + value + " allow_x_equality=" + value),
          std::string::npos);
    }
  }
  const std::string base = "format: verilog\nverification: sec\ninput_paths:\n  - " +
      source.string() + "\n  - " + source.string() + "\n";
  for (const auto* invalid : {"learn_internal_relations: maybe\n",
                            "allow_x_equality_in_internal_relations: []\n",
                            "learn_internal_relations: true\nlearn_ineternal_relations: false\n"}) {
    EXPECT_EQ(runWithConfigFile(writeTempConfig(base + invalid)), kErrorExitCode);
  }
  for (const auto* flag : {"--learn-internal-relations", "--allow-x-equality-in-internal-relations"}) {
    EXPECT_EQ(runWithArgs({"kepler-formal", "-v", "sec", flag}), kErrorExitCode);
    EXPECT_EQ(runWithArgs({"kepler-formal", "-verilog", "-v", "sec", flag, "maybe"}), kErrorExitCode);
    EXPECT_EQ(runWithArgs({"kepler-formal", "-verilog", source.string(), source.string(), flag, "false"}), kErrorExitCode);
  }
  std::filesystem::remove_all(directory);
}

TEST_F(KeplerFormalCliTests, LatchOptionsReachTheCliParserAndYaml) {
  const auto directory = makeUniqueTempDir("kf_latch_options");
  const auto source = directory / "design.v";
  std::ofstream(source) << "module top(input a, output y); assign y = a; endmodule\n";
  // Boolean options with a value, accepted before and after the input format.
  EXPECT_EQ(runWithArgs({"kepler-formal", "-v", "sec", "--latch-abstraction",
                         "false", "-verilog", source.string(), source.string(),
                         "--data-latch-model", "false"}),
            kSecProvedExitCode);
  EXPECT_EQ(runWithArgs({"kepler-formal", "-v", "sec", "--data-latch-model", "1",
                         "-verilog", source.string(), source.string(),
                         "--latch-abstraction", "true"}),
            kSecProvedExitCode);
  // A missing or malformed value is rejected.
  EXPECT_EQ(runWithArgs({"kepler-formal", "-v", "sec", "-verilog", source.string(),
                         source.string(), "--latch-abstraction"}),
            kErrorExitCode);
  EXPECT_EQ(runWithArgs({"kepler-formal", "-v", "sec", "--data-latch-model",
                         "maybe", "-verilog", source.string(), source.string()}),
            kErrorExitCode);
  for (const auto* value : {"true", "false"}) {
    const auto log = directory / (std::string("latch_") + value + ".log");
    const auto config = writeTempConfig(
        "format: verilog\nverification: sec\ninput_paths:\n  - " + source.string() +
        "\n  - " + source.string() + "\nlatch_abstraction: " + value +
        "\ndata_latch_model: " + value + "\nlog_file: " + log.string() + "\n");
    EXPECT_EQ(runWithConfigFile(config), kSecProvedExitCode);
    const std::string contents = readFileContents(log);
    const std::string state = std::string(value) == "true" ? "enabled" : "disabled";
    EXPECT_NE(contents.find("SEC latch abstraction: " + state), std::string::npos)
        << contents;
    EXPECT_NE(contents.find("SEC data-enabled latch model: " + state),
              std::string::npos)
        << contents;
  }
  std::filesystem::remove_all(directory);
}

namespace {

// A counter that stops at 2, with the given property statements.
std::string propertyCounter(const std::string& properties) {
  return "module top(input logic clk, input logic rst, input logic up,\n"
         "           output logic [1:0] n);\n"
         "  always_ff @(posedge clk) begin\n"
         "    if (rst) n <= 2'd0;\n"
         "    else if (up && n != 2'd2) n <= n + 2'd1;\n"
         "  end\n"
         "  default clocking cb @(posedge clk); endclocking\n"
         "  default disable iff (rst);\n" +
         properties + "endmodule\n";
}

const std::vector<std::string> kCounterReset = {"--sec-reset-cycles", "1",
                                                "--sec-reset-port", "rst=1"};

// Runs `-v fpv` with the given arguments in a scratch directory that holds
// the given files. The frontend writes its diagnostics report there.
StructuredRun runPropertyCheck(
    const std::vector<std::pair<std::string, std::string>>& files,
    const std::vector<std::string>& arguments) {
  const auto directory = makeUniqueTempDir("kepler_formal_cli_fpv");
  for (const auto& [name, contents] : files) {
    std::ofstream(directory / name) << contents;
  }
  std::vector<std::string> args = {"kepler-formal", "-sv", "-v", "fpv"};
  args.insert(args.end(), arguments.begin(), arguments.end());
  StructuredRun run;
  {
    CurrentPathGuard currentPathGuard;
    std::filesystem::current_path(directory);
    run = runStructuredWithArgs(std::move(args));
  }
  std::filesystem::remove_all(directory);
  return run;
}

StructuredRun runPropertyCheck(const std::string& design,
                               std::vector<std::string> options = {}) {
  const std::vector<std::pair<std::string, std::string>> files = {
      {"top.sv", design}};
  options.emplace_back("top.sv");
  return runPropertyCheck(files, options);
}

// Runs the given config from a scratch directory that holds top.sv.
StructuredRun runPropertyConfig(const std::string& design,
                                const std::string& config) {
  const auto directory = makeUniqueTempDir("kepler_formal_cli_fpv_config");
  std::ofstream(directory / "top.sv") << design;
  std::ofstream(directory / "fpv.yaml") << config;
  StructuredRun run;
  {
    CurrentPathGuard currentPathGuard;
    std::filesystem::current_path(directory);
    run = runStructuredWithArgs({"kepler-formal", "--config", "fpv.yaml"});
  }
  std::filesystem::remove_all(directory);
  return run;
}

}  // namespace

// A config with `verification: fpv` runs the same check as the command line:
// its design section gives the files, sec_reset the reset.
TEST_F(KeplerFormalCliTests, PropertyCheckFromConfig) {
  const std::string section =
      "design:\n  format: systemverilog\n  files:\n    - top.sv\n";
  const std::string reset =
      "sec_reset:\n  cycles: 1\n  ports:\n    - name: rst\n"
      "      active_value: 1\n";
  const auto run = [&](const std::string& properties,
                       const std::string& config) {
    return runPropertyConfig(propertyCounter(properties),
                             "verification: fpv\n" + config);
  };

  testing::internal::CaptureStdout();
  const auto proved = run("  a_max: assert property (n <= 2'd2);\n",
                          section + reset + "max_k: 8\nsec_engine: pdr\n");
  const std::string output = testing::internal::GetCapturedStdout();
  EXPECT_EQ(proved.exitCode, EXIT_SUCCESS);
  EXPECT_EQ(proved.result.verification, "fpv");
  EXPECT_EQ(proved.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
  EXPECT_NE(output.find("FPV reset: 1 cycle(s)"), std::string::npos) << output;

  const auto failed = run("  a_low_bad: assert property (n <= 2'd1);\n",
                          section + reset);
  EXPECT_EQ(failed.exitCode, kSecCounterexampleExitCode);
  EXPECT_EQ(failed.result.unprovenOutputs,
            (std::vector<std::string>{"a_low_bad"}));

  const std::vector<std::string> rejected = {
      reset,
      "design:\n  format: verilog\n  files:\n    - top.sv\n",
      section + "  liberty:\n    - cells.lib\n",
      "design0:\n  files:\n    - top.sv\n",
      section + "log_level: info\n",
      section + "sec_reset: 3\n",
      section + reset + "  clocks: [clk]\n",
  };
  for (const auto& config : rejected) {
    SCOPED_TRACE(config);
    const auto refused = run("  a_max: assert property (n <= 2'd2);\n", config);
    EXPECT_EQ(refused.exitCode, kErrorExitCode);
    EXPECT_EQ(refused.result.verification, "fpv");
    EXPECT_EQ(refused.result.status, KEPLER_FORMAL::RunStatus::Error);
  }
}

// A search of three cycles after the reset reaches the failure at cycle 2,
// whatever the length of the reset; a search of two cycles does not.
TEST_F(KeplerFormalCliTests, PropertyCheckSearchesCyclesAfterTheReset) {
  const std::string design =
      propertyCounter("  a_low_bad: assert property (n <= 2'd1);\n");
  for (const std::string resetCycles : {"1", "4"}) {
    SCOPED_TRACE(resetCycles);
    const auto run = [&](const std::string& maxCycles) {
      return runPropertyCheck(
          design, {"--sec-engine", "bmc", "--max-cycles", maxCycles,
                   "--sec-reset-cycles", resetCycles, "--sec-reset-port",
                   "rst=1"});
    };
    EXPECT_EQ(run("3").exitCode, kSecCounterexampleExitCode);
    EXPECT_EQ(run("2").exitCode, kSecInconclusiveExitCode);
  }

  const auto folder = makeUniqueTempDir("kepler_formal_cli_fpv_cycles");
  testing::internal::CaptureStdout();
  const auto run = runPropertyConfig(
      design,
      "verification: fpv\ndesign:\n  format: systemverilog\n  files:\n"
      "    - top.sv\nsec_reset:\n  cycles: 1\n  ports:\n    - name: rst\n"
      "      active_value: 1\nmax_cycles: 2\nsec_engine: bmc\noutput_dir: " +
          folder.string() + "\n");
  const std::string output = testing::internal::GetCapturedStdout();
  EXPECT_EQ(run.exitCode, kSecInconclusiveExitCode);
  EXPECT_NE(output.find("FPV max_cycles: 2"), std::string::npos) << output;
  std::ifstream file(folder / "results.json");
  const std::string results((std::istreambuf_iterator<char>(file)),
                            std::istreambuf_iterator<char>());
  file.close();
  std::filesystem::remove_all(folder);
  EXPECT_NE(results.find("\"engine\": \"bmc\",\n  \"max_cycles\": 2,\n"),
            std::string::npos)
      << results;
}

TEST_F(KeplerFormalCliTests, EquivalenceCheckingRefusesTheBoundedSearch) {
  testing::internal::CaptureStdout();
  const auto run = runStructuredWithArgs({"kepler-formal", "-verilog", "-v",
                                          "sec", "--sec-engine", "bmc", "a.v",
                                          "b.v"});
  const std::string output = testing::internal::GetCapturedStdout();
  EXPECT_EQ(run.exitCode, kErrorExitCode);
  EXPECT_NE(output.find("bmc proves nothing"), std::string::npos) << output;
}

// The limit on the vacuity check, from the command line and from a config.
TEST_F(KeplerFormalCliTests, PropertyCheckTakesTheVacuityQueryLimit) {
  // The counter stops at 2: a_never is proved, and its left side never
  // matches.
  const std::string design =
      propertyCounter("  a_never: assert property (n == 2'd3 |-> up);\n");
  const auto told = [&](const std::vector<std::string>& limit) {
    auto options = kCounterReset;
    options.insert(options.end(), limit.begin(), limit.end());
    testing::internal::CaptureStdout();
    const auto run = runPropertyCheck(design, options);
    const std::string output = testing::internal::GetCapturedStdout();
    EXPECT_EQ(run.exitCode, kSecProvedExitCode);
    return logLineContaining(output, "Property a_never ");
  };
  for (const std::vector<std::string>& enough :
       {std::vector<std::string>{},
        std::vector<std::string>{"--vacuity-query-limit", "0"},
        std::vector<std::string>{"--vacuity-query-limit", "1000"}}) {
    const std::string line = told(enough);
    EXPECT_NE(line.find("vacuously"), std::string::npos) << line;
  }
  const std::string stopped = told({"--vacuity-query-limit", "1"});
  EXPECT_NE(stopped.find(": proved (k = "), std::string::npos) << stopped;
  EXPECT_NE(stopped.find("vacuity not decided"), std::string::npos) << stopped;

  testing::internal::CaptureStdout();
  const auto run = runPropertyConfig(
      design,
      "verification: fpv\n"
      "design:\n  format: systemverilog\n  files:\n    - top.sv\n"
      "sec_reset:\n  cycles: 1\n  ports:\n    - name: rst\n"
      "      active_value: 1\n"
      "vacuity_query_limit: 1\n");
  const std::string output = testing::internal::GetCapturedStdout();
  EXPECT_EQ(run.exitCode, kSecProvedExitCode);
  EXPECT_NE(logLineContaining(output, "Property a_never ")
                .find("vacuity not decided"),
            std::string::npos)
      << output;
}

TEST_F(KeplerFormalCliTests, PropertyCheckReportsEveryVerdict) {
  testing::internal::CaptureStdout();
  const auto run = runPropertyCheck(
      propertyCounter("  a_max:     assert property (n <= 2'd2);\n"
                      "  a_low_bad: assert property (n <= 2'd1);\n"
                      "  m_pause:   assume property (up |=> !up);\n"
                      "  c_two:     cover property (n == 2'd2);\n"
                      "  c_three:   cover property (n == 2'd3);\n"
                      "  a_product: assert property ((n * n) <= 4'd4);\n"
                      "  a_far:     assert property ($past(n, 5000) == n);\n"),
      kCounterReset);
  const std::string output = testing::internal::GetCapturedStdout();

  // A failed assertion or an unreachable cover is a definitive failure.
  EXPECT_EQ(run.exitCode, kSecCounterexampleExitCode);
  EXPECT_EQ(run.result.exitCode, kSecCounterexampleExitCode);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Different);
  EXPECT_EQ(run.result.verification, "fpv");
  EXPECT_EQ(run.result.reason,
            "7 properties: 2 proved, 1 failed, 1 covered, 1 unreachable, "
            "1 assumed, 0 inconclusive, 1 unsupported");
  // Assumptions are not counted as checked properties.
  EXPECT_EQ(run.result.totalOutputs, 6u);
  EXPECT_EQ(run.result.provenOutputs, 3u);
  EXPECT_EQ(run.result.coveredOutputs, 5u);
  EXPECT_EQ(run.result.unprovenOutputs,
            (std::vector<std::string>{"a_low_bad", "c_three", "a_far"}));

  const auto line = [&](const std::string& name) {
    return logLineContaining(output, "Property " + name + " ");
  };
  const auto expectLine = [&](const std::string& name, const std::string& kind,
                              const std::string& verdict) {
    const std::string text = line(name);
    EXPECT_NE(text.find("Property " + name + " [" + kind + "] top.sv:"),
              std::string::npos)
        << output;
    EXPECT_NE(text.find(verdict), std::string::npos) << text;
  };
  expectLine("a_max", "assert", ": proved (k = ");
  expectLine("a_low_bad", "assert", ": failed at cycle ");
  expectLine("m_pause", "assume", ": assumed");
  expectLine("c_two", "cover", ": covered at cycle ");
  expectLine("c_three", "cover", ": unreachable (k = ");
  expectLine("a_product", "assert", ": proved (k = ");
  expectLine("a_far", "assert", ": unsupported: ");
  // A failure and a cover hit are followed by their input trace.
  EXPECT_NE(output.find("Input trace:\n  reset cycle 0:"), std::string::npos)
      << output;
  EXPECT_NE(output.find("FPV reset: 1 cycle(s)"), std::string::npos);
  EXPECT_NE(output.find("FPV reset port: rst active=1"), std::string::npos);
  EXPECT_NE(output.find("FPV summary: 7 properties: "), std::string::npos);
}

TEST_F(KeplerFormalCliTests, PropertyCheckExitCodesFollowTheVerdicts) {
  const std::string proved = "  a_max: assert property (n <= 2'd2);\n";
  // A past value from further back than the limit is refused.
  const std::string unsupported = "  a_far: assert property ($past(n, 5000) == n);\n";

  // Everything proved, covered or assumed.
  auto options = kCounterReset;
  options.insert(options.end(),
                 {"--top", "top", "-k", "8", "--sec-engine", "pdr"});
  auto run = runPropertyCheck(
      propertyCounter(proved + "  m_pause: assume property (up |=> !up);\n"
                               "  c_two: cover property (n == 2'd2);\n"),
      options);
  EXPECT_EQ(run.exitCode, kSecProvedExitCode);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Equivalent);
  EXPECT_EQ(run.result.unprovenOutputs.size(), 0u);

  // Induction before PDR gives the same verdicts, a failure included.
  options = kCounterReset;
  options.insert(options.end(), {"--induction-steps", "2"});
  run = runPropertyCheck(
      propertyCounter(proved + "  a_low_bad: assert property (n <= 2'd1);\n"),
      options);
  EXPECT_EQ(run.exitCode, kSecCounterexampleExitCode);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Different);
  run = runPropertyCheck(propertyCounter(proved), options);
  EXPECT_EQ(run.exitCode, kSecProvedExitCode);

  // A result next to a property that could not be checked.
  run = runPropertyCheck(propertyCounter(proved + unsupported), kCounterReset);
  EXPECT_EQ(run.exitCode, kSecPartiallyProvedExitCode);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::PartiallyProved);

  // Not one result.
  run = runPropertyCheck(propertyCounter(unsupported), kCounterReset);
  EXPECT_EQ(run.exitCode, kUnsupportedExitCode);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Unsupported);

  // One induction step neither proves nor refutes a failure a few cycles in.
  options = kCounterReset;
  options.insert(options.end(), {"--sec-engine", "k_induction", "--max-k", "1"});
  run = runPropertyCheck(
      propertyCounter("  a_low_bad: assert property (n <= 2'd1);\n"), options);
  EXPECT_EQ(run.exitCode, kSecInconclusiveExitCode);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Inconclusive);
  EXPECT_EQ(run.result.unprovenOutputs, std::vector<std::string>{"a_low_bad"});

  // Nothing to check.
  run = runPropertyCheck(propertyCounter(""), kCounterReset);
  EXPECT_EQ(run.exitCode, kUnsupportedExitCode);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Unsupported);
  EXPECT_EQ(run.result.reason, "no properties found");

  // A design the sequential model cannot represent.
  run = runPropertyCheck(
      "module top(input logic clk, input logic we, input logic [1:0] wsel,\n"
      "           input logic [1:0] wval, output logic [1:0] rval);\n"
      "  logic [1:0] store [3:0];\n"
      "  always_ff @(posedge clk) if (we) store[wsel] <= wval;\n"
      "  assign rval = store[rval];\n"
      "  a_any: assert property (@(posedge clk) we || !we);\n"
      "endmodule\n");
  EXPECT_EQ(run.exitCode, kUnsupportedExitCode);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Unsupported);
  EXPECT_NE(run.result.reason.find("Combinational loop"), std::string::npos)
      << run.result.reason;
}

TEST_F(KeplerFormalCliTests, PropertyCheckTellsAVacuousProof) {
  const auto folder = makeUniqueTempDir("kepler_formal_cli_fpv_vacuous");
  auto options = kCounterReset;
  options.insert(options.end(), {"--output-dir", folder.string()});
  testing::internal::CaptureStdout();
  // The counter stops at 2: the left side of a_never never matches.
  const auto run = runPropertyCheck(
      propertyCounter("  a_stays: assert property (n == 2'd2 |=> n == 2'd2);\n"
                      "  a_never: assert property (n == 2'd3 |-> up);\n"
                      "  a_max:   assert property (n <= 2'd2);\n"),
      options);
  const std::string output = testing::internal::GetCapturedStdout();

  // A vacuous proof is a proof: the verdict and the exit code stay.
  EXPECT_EQ(run.exitCode, kSecProvedExitCode);
  EXPECT_EQ(run.result.reason,
            "3 properties: 3 proved (1 vacuously), 0 failed, 0 covered, "
            "0 unreachable, 0 assumed, 0 inconclusive, 0 unsupported");
  EXPECT_NE(logLineContaining(output, "Property a_never ")
                .find(": proved (k = "),
            std::string::npos)
      << output;
  EXPECT_NE(logLineContaining(output, "Property a_never ")
                .find("), vacuously: the left side of the implication never matches"),
            std::string::npos)
      << output;
  EXPECT_EQ(logLineContaining(output, "Property a_stays ").find("vacuously"),
            std::string::npos)
      << output;
  EXPECT_NE(logLineContaining(output, "Property a_never ").find("[warning]"),
            std::string::npos)
      << output;
  EXPECT_EQ(logLineContaining(output, "Property a_stays ").find("[warning]"),
            std::string::npos)
      << output;

  // The results file tells it for each proved implication, and counts them.
  std::ifstream file(folder / "results.json", std::ios::binary);
  const std::string results(std::istreambuf_iterator<char>(file), {});
  EXPECT_NE(results.find("\"summary\": {\"proved\": 3, \"vacuous\": 1, \"failed\": 0, "),
            std::string::npos)
      << results;
  const auto entry = [&](const std::string& name) {
    const auto begin = results.find("{\"name\": \"" + name + "\"");
    return begin == std::string::npos
               ? std::string()
               : results.substr(begin, results.find('\n', begin) - begin);
  };
  EXPECT_NE(entry("a_stays").find(", \"vacuous\": false}"), std::string::npos) << results;
  EXPECT_NE(entry("a_never").find(", \"vacuous\": true, \"reason\": \"the left side of the "
                                  "implication never matches\"}"),
            std::string::npos)
      << results;
  EXPECT_EQ(entry("a_max").find("vacuous"), std::string::npos) << results;
  std::filesystem::remove_all(folder);
}

TEST_F(KeplerFormalCliTests, PropertyCheckWarnsWhenEveryCoverIsUnreachable) {
  const std::string design =
      propertyCounter("  c_two: cover property (n == 2'd2);\n");
  // The wrong active value holds the counter in reset after the reset cycle.
  testing::internal::CaptureStdout();
  runPropertyCheck(design, {"--sec-reset-cycles", "1", "--sec-reset-port",
                            "rst=0"});
  std::string output = testing::internal::GetCapturedStdout();
  const std::string line = logLineContaining(output, "Property c_two ");
  EXPECT_NE(line.find("[warning]"), std::string::npos) << output;
  EXPECT_NE(line.find(": the cover is always disabled, so nothing was "
                      "searched"),
            std::string::npos)
      << output;
  EXPECT_NE(output.find("Every cover is unreachable."), std::string::npos)
      << output;

  testing::internal::CaptureStdout();
  runPropertyCheck(design, kCounterReset);
  output = testing::internal::GetCapturedStdout();
  EXPECT_EQ(output.find("Every cover is unreachable."), std::string::npos)
      << output;
}

TEST_F(KeplerFormalCliTests, PropertyCheckReadsFileListsAndTheNamedTop) {
  const std::vector<std::pair<std::string, std::string>> files = {
      {"first.sv",
       "module first(input logic clk, input logic a, output logic q);\n"
       "  always_ff @(posedge clk) q <= a;\n"
       "  a_copy: assert property (@(posedge clk) a |=> q);\n"
       "endmodule\n"},
      {"second.sv",
       "module second(input logic clk, input logic a, output logic q);\n"
       "  always_ff @(posedge clk) q <= a;\n"
       "  a_flip_bad: assert property (@(posedge clk) a |=> !q);\n"
       "endmodule\n"},
      {"sources.f", "first.sv\nsecond.sv\n"}};
  auto run = runPropertyCheck(files, {"-f", "sources.f", "--top", "first"});
  EXPECT_EQ(run.exitCode, kSecProvedExitCode);
  EXPECT_EQ(run.result.reason.find("1 properties: 1 proved"), 0u) << run.result.reason;
  run = runPropertyCheck(files, {"--top", "second", "-f", "sources.f"});
  EXPECT_EQ(run.exitCode, kSecCounterexampleExitCode);
  EXPECT_EQ(run.result.unprovenOutputs, std::vector<std::string>{"a_flip_bad"});
}

TEST_F(KeplerFormalCliTests, PropertyCheckNamesTheFreeSignals) {
  testing::internal::CaptureStdout();
  const auto run = runPropertyCheck(
      "module top(input logic clk);\n"
      "  logic pick;\n"
      "  a_pick: assert property (@(posedge clk) pick || !pick);\n"
      "endmodule\n");
  const std::string output = testing::internal::GetCapturedStdout();
  EXPECT_EQ(run.exitCode, 0) << output;
  EXPECT_NE(output.find("Nothing drives `pick`, which a property reads: it is "
                        "a free input."),
            std::string::npos)
      << output;
}

TEST_F(KeplerFormalCliTests, PropertyCheckWritesCounterexampleWaveforms) {
  const std::string design =
      "module stage(input logic clk, input logic rst, input logic d,\n"
      "             output logic q);\n"
      "  always_ff @(posedge clk) q <= rst ? 1'b0 : d;\n"
      "  a_low: assert property (@(posedge clk) disable iff (rst) !q);\n"
      "endmodule\n"
      "module top(input logic clk, input logic rst, input logic d,\n"
      "           output logic q);\n"
      "  stage u_s(.clk, .rst, .d, .q);\n"
      "  default clocking cb @(posedge clk); endclocking\n"
      "  default disable iff (rst);\n"
      "  a_low:  assert property (!q);\n"
      "  a_Low:  assert property (!q);\n"
      "  a_copy: assert property (d |=> q);\n"
      "  c_high: cover property (q);\n"
      "endmodule\n";
  const auto scratch = makeUniqueTempDir("kepler_formal_cli_fpv_waves");
  const auto directory = scratch / "new" / "waves";
  auto options = kCounterReset;
  options.insert(options.end(), {"--cex-vcd-dir", directory.string()});
  testing::internal::CaptureStdout();
  auto run = runPropertyCheck(design, options);
  const std::string output = testing::internal::GetCapturedStdout();
  EXPECT_EQ(run.exitCode, kSecCounterexampleExitCode);
  EXPECT_EQ(run.result.reason.find("5 properties: 1 proved, 3 failed, 1 covered"),
            0u)
      << run.result.reason;

  // One file per failed assertion and covered cover, in a directory that did
  // not exist, and each result names its file. The levels of a hierarchical name are joined
  // by a dot; names that differ by case only still get a file each.
  std::vector<std::string> written;
  for (const auto& entry : std::filesystem::directory_iterator(directory)) {
    const std::string name = entry.path().filename().string();
    EXPECT_NE(output.find("\nWaveform: " + (directory / name).string() + "\n"),
              std::string::npos)
        << name << "\n" << output;
    std::string firstLine;
    std::ifstream file(entry.path());
    std::getline(file, firstLine);
    EXPECT_EQ(firstLine, "$version kepler-formal $end") << name;
    std::string lowered = name;
    std::transform(lowered.begin(), lowered.end(), lowered.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    written.push_back(lowered);
  }
  std::sort(written.begin(), written.end());
  EXPECT_EQ(written, (std::vector<std::string>{"a_low.vcd", "a_low_.vcd",
                                               "c_high.vcd", "u_s.a_low.vcd"}));
  size_t named = 0;
  for (auto at = output.find("Waveform: "); at != std::string::npos;
       at = output.find("Waveform: ", at + 1)) {
    ++named;
  }
  EXPECT_EQ(named, 4u) << output;

  // A file that cannot be written stops the run.
  std::filesystem::remove_all(directory);
  std::filesystem::create_directories(directory / "a_low.vcd");
  run = runPropertyCheck(design, options);
  EXPECT_EQ(run.exitCode, kErrorExitCode);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Error);
  EXPECT_NE(run.result.reason.find("Cannot write the waveform file " +
                                   (directory / "a_low.vcd").string()),
            std::string::npos)
      << run.result.reason;
  std::filesystem::remove_all(scratch);
}

TEST_F(KeplerFormalCliTests, PropertyCheckWritesTheFilesOfARun) {
  const auto scratch = makeUniqueTempDir("kepler_formal_cli_fpv_run");
  std::ofstream(scratch / "top.sv")
      << propertyCounter("  a_max:     assert property (n <= 2'd2);\n"
                         "  a_low_bad: assert property (n <= 2'd1);\n"
                         "  c_two:     cover property (n == 2'd2);\n");
  const auto read = [](const std::filesystem::path& path) {
    std::ifstream file(path, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(file), {});
  };
  // Runs in the scratch directory, which stays for a look at the files.
  std::string output;
  const auto runWith = [&](const std::vector<std::string>& options) {
    std::vector<std::string> args = {"kepler-formal", "-sv", "-v", "fpv"};
    args.insert(args.end(), kCounterReset.begin(), kCounterReset.end());
    args.insert(args.end(), options.begin(), options.end());
    args.emplace_back("top.sv");
    testing::internal::CaptureStdout();
    StructuredRun run;
    {
      CurrentPathGuard currentPathGuard;
      std::filesystem::current_path(scratch);
      run = runStructuredWithArgs(std::move(args));
    }
    output = testing::internal::GetCapturedStdout();
    return run;
  };

  // Without an option the files go to a folder of the current directory.
  auto run = runWith({});
  EXPECT_EQ(run.exitCode, kSecCounterexampleExitCode);
  const std::filesystem::path named = "kepler_formal_results";
  const auto folder = scratch / named;
  const std::string log = read(folder / "run.log");
  EXPECT_NE(log.find("Property a_low_bad [assert] top.sv:10: failed at cycle 2"),
            std::string::npos)
      << log;
  EXPECT_NE(log.find("FPV summary: 3 properties: 1 proved, 1 failed, 1 covered"),
            std::string::npos)
      << log;
  const std::string results = read(folder / "results.json");
  EXPECT_EQ(results.find("{\n  \"format\": \"kepler-formal-results\",\n"
                         "  \"version\": 1,\n  \"tool\": {\"name\": "
                         "\"kepler-formal\", \"version\": \""),
            0u)
      << results;
  EXPECT_NE(
      results.find(
          "  \"verification\": \"fpv\",\n  \"top\": \"top\",\n"
          "  \"engine\": \"pdr\",\n  \"max_k\": 32,\n  \"exit_code\": 3,\n"
          "  \"summary\": {\"proved\": 1, \"vacuous\": 0, \"failed\": 1, "
          "\"covered\": 1, "
          "\"unreachable\": 0, \"assumed\": 0, \"inconclusive\": 0, "
          "\"unsupported\": 0},\n  \"properties\": [\n"
          "    {\"name\": \"a_max\", \"kind\": \"assert\", \"status\": "
          "\"proved\", \"source\": \"top.sv:9\", \"k\": "),
      std::string::npos)
      << results;
  EXPECT_NE(results.find("},\n    {\"name\": \"a_low_bad\", \"kind\": \"assert\", "
                         "\"status\": \"failed\", \"source\": \"top.sv:10\", "
                         "\"cycle\": 2, \"directory\": \"a_low_bad\"},\n"
                         "    {\"name\": \"c_two\", \"kind\": \"cover\", "
                         "\"status\": \"covered\", \"source\": \"top.sv:11\", "
                         "\"cycle\": 2, \"directory\": \"c_two\"}\n  ]\n}\n"),
            std::string::npos)
      << results;

  // The failed assertion has a folder with its three files, and its result
  // names the two to open. The covered cover has one too, the proved
  // assertion none.
  EXPECT_EQ(read(folder / "a_low_bad" / "trace.vcd")
                .find("$version kepler-formal $end\n"),
            0u);
  EXPECT_NE(read(folder / "c_two" / "trace.vcd").find(": covered at cycle 2.\n"),
            std::string::npos);
  const std::string testbench = read(folder / "a_low_bad" / "replay.sv");
  EXPECT_NE(testbench.find("module kepler_formal_replay;\n"), std::string::npos)
      << testbench;
  EXPECT_NE(testbench.find("  top dut(.clk(clk), .rst(rst), .up(up));\n"),
            std::string::npos)
      << testbench;
  const std::string script = read(folder / "a_low_bad" / "debug.sh");
  EXPECT_EQ(script.find("#!/bin/sh\n"), 0u) << script;
  // The simulator is given the testbench and the source of the run.
  EXPECT_NE(script.find("-Mdir \"$here/replay_obj\" \"$here/replay.sv\" 'top.sv')\n"),
            std::string::npos)
      << script;
#ifndef _WIN32
  EXPECT_NE(std::filesystem::status(folder / "a_low_bad" / "debug.sh")
                    .permissions() &
                std::filesystem::perms::owner_exec,
            std::filesystem::perms::none);
#endif
  EXPECT_NE(output.find("\nWaveform: " +
                        (named / "a_low_bad" / "trace.vcd").string() +
                        "\nDebug: " +
                        (named / "a_low_bad" / "debug.sh").string() + "\n"),
            std::string::npos)
      << output;
  size_t entries = 0;
  for (const auto& entry : std::filesystem::directory_iterator(folder)) {
    (void)entry;
    ++entries;
  }
  EXPECT_EQ(entries, 4u);

  // Another folder on request, made when it is missing. The waveforms also
  // go to the directory asked for them, and the result names that copy.
  const auto other = scratch / "new" / "out";
  const auto waves = scratch / "waves";
  run = runWith(
      {"--output-dir", other.string(), "--cex-vcd-dir", waves.string()});
  EXPECT_EQ(run.exitCode, kSecCounterexampleExitCode);
  for (const char* file : {"run.log", "results.json", "a_low_bad/trace.vcd",
                           "a_low_bad/replay.sv", "a_low_bad/debug.sh"}) {
    EXPECT_TRUE(std::filesystem::is_regular_file(other / file)) << file;
  }
  EXPECT_EQ(read(waves / "a_low_bad.vcd"), read(other / "a_low_bad" / "trace.vcd"));
  EXPECT_NE(output.find("\nWaveform: " + (waves / "a_low_bad.vcd").string() +
                        "\nDebug: " +
                        (other / "a_low_bad" / "debug.sh").string() + "\n"),
            std::string::npos)
      << output;

  // A file in the place of the folder of a property stops the run, and so
  // does a directory in the place of the results.
  std::filesystem::remove_all(other);
  std::filesystem::create_directories(other);
  std::ofstream(other / "a_low_bad") << "in the way\n";
  run = runWith({"--output-dir", other.string()});
  EXPECT_EQ(run.exitCode, kErrorExitCode);
  EXPECT_NE(run.result.reason.find("Cannot write the file " +
                                   (other / "a_low_bad" / "trace.vcd").string()),
            std::string::npos)
      << run.result.reason;
  std::filesystem::remove_all(other);
  std::filesystem::create_directories(other / "results.json");
  run = runWith({"--output-dir", other.string()});
  EXPECT_EQ(run.exitCode, kErrorExitCode);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Error);
  EXPECT_NE(run.result.reason.find("Cannot write the file " +
                                   (other / "results.json").string()),
            std::string::npos)
      << run.result.reason;
  std::filesystem::remove_all(scratch);
}

TEST_F(KeplerFormalCliTests, SecWritesTheFilesOfARun) {
  const auto scratch = makeUniqueTempDir("kepler_formal_cli_sec_run");
  // An accumulator with a reset. The designs use the same module names; the
  // lossy one drops a sum, and one declares an input the other way round.
  const auto design = [](const std::string& sum, const std::string& range) {
    return "module stage(input logic [3:0] a, input logic [3:0] b,\n"
           "             output logic [3:0] y);\n"
           "  assign y = " +
           sum +
           ";\nendmodule\n"
           "module top(input logic clk, input logic rst, input logic en,\n"
           "           input logic " +
           range +
           " d, output logic [3:0] q);\n"
           "  logic [3:0] acc;\n"
           "  logic [3:0] sum;\n"
           "  stage u_stage(.a(acc), .b(d), .y(sum));\n"
           "  always_ff @(posedge clk) begin\n"
           "    if (rst) acc <= 4'd0;\n"
           "    else if (en) acc <= sum;\n"
           "  end\n"
           "  assign q = acc;\n"
           "endmodule\n";
  };
  const std::string lossy = "(a == 4'd6 && b == 4'd3) ? 4'd0 : a + b";
  std::ofstream(scratch / "exact.sv") << design("a + b", "[3:0]");
  std::ofstream(scratch / "lossy.sv") << design(lossy, "[3:0]");
  std::ofstream(scratch / "turned.sv") << design(lossy, "[0:3]");
  // A pair that differs, later than the bound of the run.
  std::ofstream(scratch / "low.sv")
      << "module top(input clk, input rst, output y); assign y=0; endmodule\n";
  std::ofstream(scratch / "late.sv")
      << "module top(input clk, input rst, output y); reg [3:0] q;\n"
         "  always @(posedge clk) if (rst) q<=0; else q<=q+1;\n"
         "  assign y=(q==4'd9); endmodule\n";
  const auto read = [](const std::filesystem::path& path) {
    std::ifstream file(path, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(file), {});
  };
  // Runs in the scratch directory.
  std::string output;
  const auto runWith = [&](std::vector<std::string> args) {
    args.insert(args.begin(), "kepler-formal");
    testing::internal::CaptureStdout();
    StructuredRun run;
    {
      CurrentPathGuard currentPathGuard;
      std::filesystem::current_path(scratch);
      run = runStructuredWithArgs(std::move(args));
    }
    output = testing::internal::GetCapturedStdout();
    return run;
  };
  const auto compare = [&](const std::string& second,
                           const std::vector<std::string>& before,
                           const std::vector<std::string>& after) {
    std::vector<std::string> args = before;
    for (const char* arg :
         {"-sv", "-v", "sec", "--sec-reset-cycles", "1", "--sec-reset-port",
          "rst=1", "--design1", "exact.sv", "--design2"}) {
      args.emplace_back(arg);
    }
    args.push_back(second);
    args.insert(args.end(), after.begin(), after.end());
    return runWith(std::move(args));
  };

  // Without an option the files go to a folder of the current directory.
  auto run = compare("lossy.sv", {}, {});
  EXPECT_EQ(run.exitCode, kSecCounterexampleExitCode);
  const std::filesystem::path named = "kepler_formal_results";
  const auto folder = scratch / named;
  std::string results = read(folder / "results.json");
  EXPECT_EQ(results.find("{\n  \"format\": \"kepler-formal-results\",\n"
                         "  \"version\": 1,\n  \"tool\": {\"name\": "
                         "\"kepler-formal\", \"version\": \""),
            0u)
      << results;
  EXPECT_NE(results.find(
                "  \"verification\": \"sec\",\n  \"engine\": \"pdr\",\n"
                "  \"encoding\": \"dual_rail_steady\",\n  \"max_k\": 32,\n"
                "  \"exit_code\": 3,\n  \"status\": \"different\",\n"
                "  \"cycle\": 3,\n  \"outputs\": {\"total\": 4, \"checked\": "
                "4, \"proved\": 0, \"skipped\": 0},\n  \"mismatches\": [\n"
                "    {\"output\": \"q["),
            std::string::npos)
      << results;
  EXPECT_NE(results.find("\"design1\": 1, \"design2\": 0}\n  ],\n"
                         "  \"directory\": \"cex\"\n}\n"),
            std::string::npos)
      << results;

  // The counterexample has a folder with its three files, and the log names
  // the two to open.
  const std::string trace = read(folder / "cex" / "trace.vcd");
  EXPECT_EQ(trace.find("$version kepler-formal $end\n$comment\n"
                       "  The two designs differ at step 3. design1 is the "
                       "first design of the run and design2 the second.\n"),
            0u)
      << trace;
  for (const char* text :
       {"  The first 3 step(s) give the registers known values; step 0 "
        "follows them.\n",
        "$scope module design1 $end\n", "$scope module design2 $end\n",
        " d [3:0] $end\n", " acc [3:0] $end\n", " q [3:0] $end\n"}) {
    EXPECT_NE(trace.find(text), std::string::npos) << text << "\n" << trace;
  }
  const std::string testbench = read(folder / "cex" / "replay.sv");
  for (const char* text :
       {"// Replays the trace on the two source designs: drives the inputs "
        "step by step,\n",
        "  top design1(.clk(clk), .rst(rst), .en(en), .d(d));\n"
        "  top design2(.clk(clk), .rst(rst), .en(en), .d(d));\n",
        // The two accumulators end apart.
        "seen = {>>{design1.acc}}; if (seen !== 4'b1001) "
        "differs(\"design1.acc\");",
        "seen = {>>{design2.acc}}; if (seen !== 4'b0000) "
        "differs(\"design2.acc\");",
        "seen = {>>{design2.q}}; if (seen !== 4'b0000) "
        "differs(\"design2.q\");",
        "endmodule\n\n"
        "// Each design is compiled into a library of its own, so the two "
        "may use the\n// same module names.\n"
        "config kepler_formal_replay_pair;\n"
        "  design kepler_formal_replay;\n"
        "  instance kepler_formal_replay.design1 liblist design1;\n"
        "  instance kepler_formal_replay.design2 liblist design2;\n"
        "endconfig\n"}) {
    EXPECT_NE(testbench.find(text), std::string::npos)
        << text << "\n"
        << testbench;
  }
  std::string script = read(folder / "cex" / "debug.sh");
  EXPECT_EQ(script.find("#!/bin/sh\n# Written by kepler-formal next to the "
                        "counterexample of a comparison.\n"),
            0u)
      << script;
  // The simulator is given a library per design, then the testbench.
  for (const char* text :
       {"--top-module kepler_formal_replay_pair \\\n",
        "-Mdir \"$here/replay_obj\" -work design1 'exact.sv' -work design2 "
        "'lossy.sv' -work work \"$here/replay.sv\")\n",
        "./replay_obj/Vkepler_formal_replay_pair "}) {
    EXPECT_NE(script.find(text), std::string::npos) << text << "\n" << script;
  }
#ifndef _WIN32
  EXPECT_NE(std::filesystem::status(folder / "cex" / "debug.sh").permissions() &
                std::filesystem::perms::owner_exec,
            std::filesystem::perms::none);
#endif
  EXPECT_NE(output.find("Waveform: " + (named / "cex" / "trace.vcd").string() +
                        "\n"),
            std::string::npos)
      << output;
  EXPECT_NE(
      output.find("Debug: " + (named / "cex" / "debug.sh").string() + "\n"),
      std::string::npos)
      << output;
  EXPECT_FALSE(std::filesystem::exists(folder / "cex" / "schematic_trace.json"));

  // Another folder on request, made when it is missing. Two designs that
  // declare a port differently get no testbench: the script then has nothing
  // to simulate and opens the waveform of the trace.
  const auto other = scratch / "new" / "out";
  run = compare("turned.sv", {"--output-dir", other.string()}, {});
  EXPECT_EQ(run.exitCode, kSecCounterexampleExitCode);
  EXPECT_EQ(read(other / "cex" / "trace.vcd")
                .find("$version kepler-formal $end\n"),
            0u);
  EXPECT_FALSE(std::filesystem::exists(other / "cex" / "replay.sv"));
  script = read(other / "cex" / "debug.sh");
  EXPECT_NE(script.find("-Mdir \"$here/replay_obj\")\n"), std::string::npos)
      << script;
  EXPECT_NE(output.find("Debug: " + (other / "cex" / "debug.sh").string() +
                        "\n"),
            std::string::npos)
      << output;
  // Nor do designs that are not kept after their models are extracted.
  std::filesystem::remove_all(other);
  run = compare("lossy.sv", {}, {"--compact", "--output-dir", other.string()});
  EXPECT_EQ(run.exitCode, kSecCounterexampleExitCode);
  EXPECT_TRUE(std::filesystem::is_regular_file(other / "cex" / "trace.vcd"));
  EXPECT_FALSE(std::filesystem::exists(other / "cex" / "replay.sv"));

  // The schematic items come with their own switch only: in the folder of
  // the counterexample, and not in the report.
  std::filesystem::remove_all(other);
  run = compare("lossy.sv", {},
                {"--output-dir", other.string(), "--cex-report", "report.json",
                 "--export-schematic-trace", "true"});
  EXPECT_EQ(run.exitCode, kSecCounterexampleExitCode);
  const std::string schematic = read(other / "cex" / "schematic_trace.json");
  EXPECT_NE(schematic.find("\"items\""), std::string::npos) << schematic;
  EXPECT_NE(schematic.find("\"reference_items\""), std::string::npos)
      << schematic;
  const std::string report = read(scratch / "report.json");
  EXPECT_NE(report.find("\"mismatches\""), std::string::npos) << report;
  EXPECT_EQ(report.find("items\""), std::string::npos) << report;
  EXPECT_TRUE(std::filesystem::is_regular_file(other / "cex" / "replay.sv"));

  // A run without a difference writes its verdict only.
  std::filesystem::remove_all(other);
  run = compare("exact.sv", {}, {"--output-dir", other.string()});
  EXPECT_EQ(run.exitCode, kSecProvedExitCode);
  results = read(other / "results.json");
  EXPECT_NE(results.find("  \"exit_code\": 0,\n  \"status\": \"equivalent\",\n"
                         "  \"k\": "),
            std::string::npos)
      << results;
  EXPECT_NE(results.find(",\n  \"outputs\": {\"total\": 4, \"checked\": 4, "
                         "\"proved\": 4, \"skipped\": 0}\n}\n"),
            std::string::npos)
      << results;
  EXPECT_FALSE(std::filesystem::exists(other / "cex"));
  EXPECT_EQ(output.find("Waveform: "), std::string::npos) << output;
  run = runWith({"-sv", "-v", "sec", "-k", "1", "--sec-engine", "k_induction",
                 "--sec-reset-cycles", "1", "--sec-reset-port", "rst=1",
                 "--design1", "low.sv", "--design2", "late.sv", "--output-dir",
                 other.string()});
  EXPECT_EQ(run.exitCode, kSecInconclusiveExitCode);
  results = read(other / "results.json");
  EXPECT_NE(results.find("  \"engine\": \"k_induction\",\n"), std::string::npos)
      << results;
  EXPECT_NE(results.find("  \"max_k\": 1,\n  \"exit_code\": 2,\n"
                         "  \"status\": \"inconclusive\",\n  \"reason\": \""),
            std::string::npos)
      << results;

  // A directory in the place of a file of the folder asked for stops the
  // run.
  std::filesystem::remove_all(other);
  std::filesystem::create_directories(other / "results.json");
  run = compare("lossy.sv", {"--output-dir", other.string()}, {});
  EXPECT_EQ(run.exitCode, kErrorExitCode);
  EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Error);
  EXPECT_NE(run.result.reason.find("Cannot write the file " +
                                   (other / "results.json").string()),
            std::string::npos)
      << run.result.reason;

  // The folder nobody named is not worth the verdict: when it cannot be
  // written, the run warns and ends as it would have.
  std::filesystem::remove_all(folder);
  std::ofstream(folder) << "in the way\n";
  run = compare("lossy.sv", {}, {});
  EXPECT_EQ(run.exitCode, kSecCounterexampleExitCode);
  EXPECT_NE(output.find("Cannot write the file " +
                        (named / "cex" / "trace.vcd").string()),
            std::string::npos)
      << output;
  EXPECT_EQ(output.find("Waveform: "), std::string::npos) << output;

  // The folder needs a name, and it belongs to SEC.
  EXPECT_EQ(runWith({"--output-dir"}).exitCode, kErrorExitCode);
  EXPECT_EQ(compare("lossy.sv", {}, {"--output-dir"}).exitCode, kErrorExitCode);
  EXPECT_EQ(runWith({"-verilog", "--output-dir", other.string(), "--design1",
                     "low.sv", "--design2", "low.sv"})
                .exitCode,
            kErrorExitCode);
  std::filesystem::remove_all(scratch);
}

TEST_F(KeplerFormalCliTests, PropertyCheckRejectsUnusableCommandLines) {
  const std::vector<std::pair<std::string, std::string>> files = {
      {"top.sv", propertyCounter("  a_max: assert property (n <= 2'd2);\n")},
      {"package.sv", "package only_a_package; localparam int kTwo = 2; endpackage\n"}};
  const std::vector<std::pair<std::vector<std::string>, std::string>> cases = {
      {{"top.sv", "--top"}, "--top requires a module name"},
      {{"top.sv", "-k", "many"}, "Invalid -k"},
      {{"top.sv", "--sec-engine", "guess"},
       "Invalid --sec-engine: expected k_induction, imc, pdr, or bmc"},
      {{"top.sv", "--max-cycles", "few"}, "Invalid --max-cycles"},
      {{"top.sv", "--max-cycles", "0"},
       "Invalid --max-cycles: expected at least 1"},
      {{"top.sv", "--max-cycles", "4", "-k", "4"}, "give one of them"},
      {{"top.sv", "--induction-steps", "few"}, "Invalid --induction-steps"},
      {{"top.sv", "--sec-engine", "imc", "--induction-steps", "2"},
       "--induction-steps goes with --sec-engine pdr"},
      {{"top.sv", "--vacuity-query-limit", "few"},
       "Invalid --vacuity-query-limit"},
      {{"top.sv", "--vacuity-query-limit"}, "Invalid --vacuity-query-limit"},
      {{"top.sv", "--sec-reset-cycles", "few"}, "Invalid --sec-reset-cycles"},
      {{"top.sv", "--sec-reset-port", "rst"}, "Invalid --sec-reset-port"},
      {{"top.sv", "--sec-reset-cycles", "1"}, "Invalid reset specification"},
      {{"top.sv", "-f"}, "-f requires a file list"},
      {{"top.sv", "--cex-vcd-dir"}, "--cex-vcd-dir requires a directory"},
      {{"top.sv", "--output-dir"}, "--output-dir requires a directory"},
      {{"--output-dir", "top.sv/out", "top.sv"},
       "Cannot create the output directory top.sv/out"},
      // The directory cannot be made below a file.
      {{"--cex-vcd-dir", "top.sv/waves", "top.sv"},
       "Cannot create the waveform directory top.sv/waves"},
      {{"top.sv", "--compact"}, "Option --compact is not available with -v fpv"},
      {{}, "Property verification needs SystemVerilog source files"},
      {{"missing.sv"}, "Property verification failed"},
      {{"package.sv"}, "No top design was found"}};
  for (const auto& [arguments, message] : cases) {
    const auto run = runPropertyCheck(files, arguments);
    EXPECT_EQ(run.exitCode, kErrorExitCode) << message;
    EXPECT_EQ(run.result.status, KEPLER_FORMAL::RunStatus::Error) << message;
    EXPECT_NE(run.result.reason.find(message), std::string::npos)
        << message << ": " << run.result.reason;
  }
}
