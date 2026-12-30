// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "RunReport.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <set>
#include <system_error>
#include <utility>
#include <vector>

#include <spdlog/spdlog.h>

#include "KeplerFormalUtils.h"
#include "KeplerVersion.h"

namespace KEPLER_FORMAL {

// A string of a JSON file.
std::string jsonString(const std::string& text) {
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
bool writeFile(const std::filesystem::path& path,
                      const std::string& text) {
  std::ofstream file(path, std::ios::binary);
  file << text;
  file.close();
  return !file.fail();
}

// An argument of a shell command line.
std::string shellQuoted(const std::string& text) {
  std::string out = "'";
  for (const char character : text) {
    out += character == '\'' ? std::string("'\\''")
                             : std::string(1, character);
  }
  return out + "'";
}

const char* secEngineName(SEC::SecEngine engine) {
  switch (engine) {
    case SEC::SecEngine::KInduction:
      // LCOV_EXCL_START
      return "k_induction";
      // LCOV_EXCL_STOP
    case SEC::SecEngine::Imc:
      // LCOV_EXCL_START
      return "imc";
      // LCOV_EXCL_STOP
    case SEC::SecEngine::Bmc:
      return "bmc";
    case SEC::SecEngine::Pdr:
      return "pdr";
    default:
      // LCOV_EXCL_START
      return "pdr";
      // LCOV_EXCL_STOP
  }
}

// The script written next to a trace: it replays the trace on the sources
// with a simulator and opens a waveform viewer. The two are separate
// programs, started only when the user runs the script. `files` are the
// arguments that name the testbench and the sources to the simulator. The
// two designs of a comparison are replayed together.
std::string replayDebugScript(const std::string& files, bool pair) {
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

void reportLecRun(bool equivalent, size_t comparedOutputs,
                  const std::vector<std::string>& skippedOutputs,
                  RunResult& run) {
  run.coveredOutputs = comparedOutputs;
  run.totalOutputs = comparedOutputs + skippedOutputs.size();
  run.skippedObservedOutputs = skippedOutputs;
  if (!skippedOutputs.empty()) {
    std::string names;
    for (const auto& output : skippedOutputs) {
      names += "\n  - " + output;
    }
    SPDLOG_WARN("LEC did not compare {} of {} outputs:{}",
                skippedOutputs.size(), run.totalOutputs, names);
  }
  if (!equivalent) {
    run.status = RunStatus::Different;
    run.exitCode = kSecCounterexampleExitCode;
    SPDLOG_INFO("Difference was found. Please refer to the log({}) for details.",
                run.logFile);
    return;
  }
  run.provenOutputs = comparedOutputs;
  if (comparedOutputs == 0) {
    run.status = RunStatus::Unsupported;
    run.exitCode = kUnsupportedExitCode;
    run.reason = "LEC could not compare any output.";
    SPDLOG_ERROR("{}", run.reason);
  } else if (!skippedOutputs.empty()) {
    run.status = RunStatus::PartiallyProved;
    run.exitCode = kSecPartiallyProvedExitCode;
    run.reason = "LEC partially proved equivalence: " +
                 std::to_string(comparedOutputs) + "/" +
                 std::to_string(run.totalOutputs) + " outputs compared.";
    SPDLOG_WARN("{}", run.reason);
  } else {
    run.status = RunStatus::Equivalent;
    run.exitCode = kSecProvedExitCode;
    SPDLOG_INFO("No difference was found.");
  }
}

bool reportPropertyRun(const SEC::PropertyCheckResult& result,
                       const PropertyRunReportOptions& options,
                       RunResult& run, std::string& error) {
  using SEC::PropertyStatus;

  if (!result.error.empty()) {
    SPDLOG_ERROR("The design could not be modelled: {}", result.error);
    run.status = RunStatus::Unsupported;
    run.reason = result.error;
    run.exitCode = kUnsupportedExitCode;
    return true;
  }
  for (const auto& name : result.freeSignals) {
    SPDLOG_WARN("Nothing drives `{}`, which a property reads: it is a free input.", name);
  }
  std::set<std::string> actionWrites;
  for (const auto& property : result.properties) {
    actionWrites.insert(property.actionWrites.begin(), property.actionWrites.end());
  }
  for (const auto& name : actionWrites) {
    SPDLOG_WARN("An action block writes `{}`. Action blocks are not run: it "
                "keeps the value that the rest of the design gives it.", name);
  }
  std::set<std::string> callsNotRun;
  for (const auto& property : result.properties) {
    callsNotRun.insert(property.callsNotRun.begin(), property.callsNotRun.end());
  }
  for (const auto& name : callsNotRun) {
    if (name == "$finish" || name == "$stop" || name == "$fatal") {
      SPDLOG_WARN("`{}` comes with a match of a sequence. It is not run: a "
                  "proof has no end of run, and the checks go on after the "
                  "match.", name);
      continue;
    }
    SPDLOG_WARN("`{}` comes with a match of a sequence. It is not run: it "
                "gives nothing back to the property.", name);
  }
  if (result.properties.empty()) {
    SPDLOG_WARN("No assert, assume or cover statement was found.");
    run.status = RunStatus::Unsupported;
    run.reason = "no properties found";
    run.exitCode = kUnsupportedExitCode;
    return true;
  }

  const auto json = jsonString;
  const auto write = writeFile;
  std::string sourceArguments = " \"$here/replay.sv\"";
  for (const auto& source : options.sources) {
    sourceArguments += " " + shellQuoted(source.string());
  }
  const std::string debugScript = replayDebugScript(sourceArguments, false);
  std::string entries;
  for (const auto& property : result.properties) {
    std::string entry =
        std::string("    {\"name\": ") + json(property.name) + ", \"kind\": " +
        json(SEC::propertyKindName(property.kind)) +
        ", \"status\": " +
        json(SEC::propertyStatusName(property.status));
    if (!property.source.empty()) {
      entry += ", \"source\": " + json(property.source);
    }
    std::string line = std::string("Property ") + property.name + " [" +
                       SEC::propertyKindName(property.kind) + "]";
    if (!property.source.empty()) {
      line += " " + property.source;
    }
    line += std::string(": ") +
            SEC::propertyStatusName(property.status);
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
      // One folder per failed property, named after it.
      const std::string& fileName = property.fileName;
      // The folder holds the waveform, a testbench that replays it on the
      // source and a script that runs the two. A caller that reads the trace
      // from the result itself asks for no folder.
      std::filesystem::path path;
      std::filesystem::path debugPath;
      if (!options.outputDirectory.empty()) {
        const auto folder = options.outputDirectory / fileName;
        std::error_code ignored;
        std::filesystem::create_directories(folder, ignored);
        // The testbench replays the trace on the source files: without them
        // it is left out and the script shows the waveform alone.
        const std::string none;
        const std::pair<const char*, const std::string*> files[] = {
            {"trace.vcd", &property.waveform},
            {"replay.sv", options.sources.empty() ? &none : &property.testbench},
            {"debug.sh", &debugScript}};
        for (const auto& [name, text] : files) {
          if (!text->empty() && !write(folder / name, *text)) {
            error = "Cannot write the file " + (folder / name).string();
            return false;
          }
        }
        std::filesystem::permissions(
            folder / "debug.sh",
            std::filesystem::perms::owner_exec |
                std::filesystem::perms::group_exec |
                std::filesystem::perms::others_exec,
            std::filesystem::perm_options::add, ignored);
        path = folder / "trace.vcd";
        debugPath = folder / "debug.sh";
        entry += ", \"directory\": " + json(fileName);
      }
      if (!options.waveformDirectory.empty()) {
        // A copy next to the waveforms of the other properties.
        path = options.waveformDirectory / (fileName + ".vcd");
        if (!write(path, property.waveform)) {
          error = "Cannot write the waveform file " + path.string();
          return false;
        }
      }
      if (!path.empty()) {
        line += "\nWaveform: " + path.string();
      }
      if (!debugPath.empty()) {
        line += "\nDebug: " + debugPath.string();
      }
    }
    entries += (entries.empty() ? "" : ",\n") + entry + "}";
    if (property.vacuous.value_or(false) ||
        property.status == PropertyStatus::Unreachable) {
      SPDLOG_WARN("{}", line);
    } else {
      SPDLOG_INFO("{}", line);
    }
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
  const size_t covers = static_cast<size_t>(std::count_if(
      result.properties.begin(), result.properties.end(),
      [](const auto& property) {
        return property.kind == SEC::PropertyKind::Cover;
      }));
  if (covers != 0 && unreachable == covers) {
    SPDLOG_WARN(
        "Every cover is unreachable. A reset port given with the wrong active "
        "value holds the design in reset: check the active value of each "
        "reset port.");
  }

  run.reason = summary;
  run.totalOutputs = result.properties.size() - assumed;
  run.provenOutputs = proved + covered;
  run.coveredOutputs = run.totalOutputs - unsupported;
  for (const auto& property : result.properties) {
    if (property.status == PropertyStatus::Failed ||
        property.status == PropertyStatus::Unreachable ||
        property.status == PropertyStatus::Inconclusive ||
        property.status == PropertyStatus::Unsupported) {
      run.unprovenOutputs.push_back(property.name);
    }
  }
  // Same exit codes as SEC: 0 proved, 1 partly proved, 2 inconclusive, 3 a
  // definitive failure, 5 unsupported. An unreachable cover is a failure.
  if (failed != 0 || unreachable != 0) {
    run.status = RunStatus::Different;
    run.exitCode = 3;
  } else if (inconclusive != 0 || unsupported != 0) {
    const bool anyResult = proved + covered != 0;
    run.status = anyResult ? RunStatus::PartiallyProved
                                 : (inconclusive != 0 ? RunStatus::Inconclusive
                                                      : RunStatus::Unsupported);
    run.exitCode = anyResult ? kSecPartiallyProvedExitCode
                             : (inconclusive != 0 ? kSecInconclusiveExitCode
                                                  : kUnsupportedExitCode);
  } else {
    run.status = RunStatus::Equivalent;
    run.exitCode = EXIT_SUCCESS;
  }
  // The verdict of every property, for a program to read.
  const auto number = [](size_t value) { return std::to_string(value); };
  const std::string report =
      "{\n  \"format\": \"kepler-formal-results\",\n  \"version\": 1,\n"
      "  \"tool\": {\"name\": \"kepler-formal\", \"version\": " +
      json(std::string(KEPLER_VERSION)) + ", \"hash\": " +
      json(std::string(KEPLER_GIT_HASH)) +
      "},\n  \"verification\": \"fpv\",\n  \"top\": " + json(options.top) +
      ",\n  \"engine\": " + json(std::string(secEngineName(options.engine))) +
      (options.maxCycles != 0
           ? ",\n  \"max_cycles\": " + number(options.maxCycles)
           : ",\n  \"max_k\": " + number(options.maxK)) +
      ",\n  \"exit_code\": " + number(static_cast<size_t>(run.exitCode)) +
      ",\n  \"summary\": {\"proved\": " + number(proved) +
      ", \"vacuous\": " + number(vacuous) +
      ", \"failed\": " + number(failed) + ", \"covered\": " +
      number(covered) + ", \"unreachable\": " + number(unreachable) +
      ", \"assumed\": " + number(assumed) + ", \"inconclusive\": " +
      number(inconclusive) + ", \"unsupported\": " + number(unsupported) +
      "},\n  \"properties\": [\n" + entries + "\n  ]\n}\n";
  if (const auto path = options.outputDirectory / "results.json";
      !options.outputDirectory.empty() && !write(path, report)) {
    error = "Cannot write the file " + path.string();
    return false;
  }
  return true;
}

const char* secEncodingName(SEC::SecEncoding encoding) {
  switch (encoding) {
    case SEC::SecEncoding::DualRailSteady:
      return "dual_rail_steady";
    // LCOV_EXCL_START
    case SEC::SecEncoding::Binary:
    // LCOV_EXCL_STOP
    default:
      // LCOV_EXCL_START
      return "binary";
      // LCOV_EXCL_STOP
  }
}

bool writeSecRunFolder(const SEC::SequentialEquivalenceResult& result,
                       const SecRunFolderOptions& options,
                       std::string& error) {
  using SEC::SequentialEquivalenceStatus;
  const std::filesystem::path& folder = options.folder;
  const std::filesystem::path cex = folder / "cex";
  const bool different =
      result.status == SequentialEquivalenceStatus::Different;
  const bool proved =
      result.status == SequentialEquivalenceStatus::Equivalent ||
      result.status == SequentialEquivalenceStatus::PartiallyProved;
  const bool traced = different && !result.waveform.empty();
  std::vector<std::pair<std::filesystem::path, std::string>> files;
  if (traced) {
    const bool replayed = options.replayed && !result.testbench.empty();
    std::string sources;
    files.emplace_back(cex / "trace.vcd", result.waveform);
    if (replayed) {
      sources = options.replaySources + " -work work \"$here/replay.sv\"";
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
      jsonString(std::string(KEPLER_VERSION)) +
      ", \"hash\": " +
      jsonString(std::string(KEPLER_GIT_HASH)) +
      "},\n  \"verification\": \"sec\",\n  \"engine\": " +
      jsonString(secEngineName(options.engine)) + ",\n  \"encoding\": " +
      jsonString(secEncodingName(options.encoding)) + ",\n  \"max_k\": " +
      number(options.maxK) + ",\n  \"exit_code\": " +
      number(static_cast<size_t>(options.exitCode)) + ",\n  \"status\": " +
      jsonString(status);
  if (different) {
    report += ",\n  \"cycle\": " + number(result.bound);
  } else if (proved) {
    report += ",\n  \"k\": " + number(result.bound);
  }
  if (const auto reason = result.fullReason(); !different && !reason.empty()) {
    report += ",\n  \"reason\": " + jsonString(reason);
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
  if (traced || (different && options.schematicTrace)) {
    report += ",\n  \"directory\": \"cex\"";
  }
  files.emplace_back(folder / "results.json", report + "\n}\n");

  std::error_code ignored;
  std::filesystem::create_directories(traced ? cex : folder, ignored);
  for (const auto& [path, text] : files) {
    if (!writeFile(path, text)) {
      error = "Cannot write the file " + path.string();
      return false;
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
  return true;
}

}  // namespace KEPLER_FORMAL
