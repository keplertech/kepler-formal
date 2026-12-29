// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include <gtest/gtest.h>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

#include <spdlog/spdlog.h>

#include "BoolExprCache.h"
#include "Tree2BoolExpr.h"

extern int KeplerFormalMain(int argc, char** argv);

namespace {

class LeanExportCliTests : public ::testing::Test {
 protected:
  void SetUp() override {
    originalDirectory_ = std::filesystem::current_path();
    directory_ = std::filesystem::temp_directory_path() /
                 ("kepler_lean_cli_" + std::to_string(std::chrono::steady_clock::now()
                                                          .time_since_epoch()
                                                          .count()));
    std::filesystem::create_directories(directory_);
    std::filesystem::current_path(directory_);
    write("design0.sv",
          "module top(input clk, input rst, input d, output y); reg q;\n"
          "always @(posedge clk) q <= rst ? 1'b0 : d; assign y = q; endmodule\n");
    write("design1.sv",
          "module top(input clk, input rst, input d, output y); reg q;\n"
          "always @(posedge clk) q <= rst ? 1'b1 : ~d; assign y = ~q; endmodule\n");
    write("different.sv",
          "module top(input clk, input rst, input d, output y); reg q;\n"
          "always @(posedge clk) q <= rst ? 1'b0 : ~d; assign y = q; endmodule\n");
    write("properties.sv",
          "module top(input clk, input rst, input d); reg q, last;\n"
          "always @(posedge clk) begin q <= rst ? 1'b0 : d; last <= rst ? 1'b0 : d; end\n"
          "same: assert property (@(posedge clk) disable iff (rst) q == last);\n"
          "low: assert property (@(posedge clk) disable iff (rst) !q);\n"
          "endmodule\n");
  }

  void TearDown() override {
    clean();
    std::filesystem::current_path(originalDirectory_);
    std::filesystem::remove_all(directory_);
  }

  static void clean() {
    KEPLER_FORMAL::Tree2BoolExpr::iso2boolExpr_.clear();
    KEPLER_FORMAL::BoolExprCache::destroy();
  }

  void write(const std::string& name, const std::string& contents) const {
    std::ofstream(directory_ / name) << contents;
  }

  std::string read(const std::string& name) const {
    std::ifstream file(directory_ / name);
    return {std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>()};
  }

  bool exists(const std::string& name) const {
    return std::filesystem::exists(directory_ / name);
  }

  static int run(std::vector<std::string> args) {
    args.insert(args.begin(), "kepler-formal");
    std::vector<char*> argv;
    for (auto& argument : args) {
      argv.push_back(argument.data());
    }
    const int result = KeplerFormalMain(static_cast<int>(argv.size()), argv.data());
    clean();
    return result;
  }

  int runConfig(const std::string& other, const std::string& options) const {
    write("config.yaml", "format: systemverilog\ninput_paths: [design0.sv, " + other +
                             "]\nlog_file: run.log\n" + options);
    return run({"--config", "config.yaml"});
  }

  static constexpr const char* kReset =
      "sec_reset:\n  cycles: 2\n  ports:\n    - name: rst\n      active_value: 1\n";

  std::filesystem::path originalDirectory_;
  std::filesystem::path directory_;
};

TEST_F(LeanExportCliTests, EquivalentPairGetsAProof) {
  EXPECT_EQ(runConfig("design1.sv", std::string("verification: sec\nexport_lean: lean\n") + kReset),
            0);
  EXPECT_NE(read("lean/Model.lean").find("def Safe : Prop"), std::string::npos);
  EXPECT_NE(read("lean/Proof.lean").find("theorem safe : Safe"), std::string::npos);
  EXPECT_FALSE(exists("lean/Counterexample.lean"));
}

TEST_F(LeanExportCliTests, RegisterWithoutAResetDoesNotStopTheProof) {
  // A stack without a reset of its memory. Design 1 also keeps the top entry in
  // a register, read through gates that depend on a register without a reset.
  const std::string head =
      "module top(input clk, input rst, input push, input pop, input [1:0] target,\n"
      "           output [1:0] out);\n"
      "reg [1:0] sp; reg [1:0] mem [0:3]; reg init; wire [1:0] pc; assign out = pc;\n"
      "wire [1:0] up = sp + 1'b1; wire [1:0] down = sp - 1'b1;\n"
      "always @(posedge clk) if (rst) begin sp <= 0; init <= 1; end else begin init <= 0;\n"
      "  if (push) begin mem[sp] <= pc + 1'b1; mem[up] <= target; sp <= up; end\n"
      "  else if (pop) sp <= down; else mem[sp] <= pc + 1'b1; end\n";
  write("design0.sv", head + "assign pc = init ? 2'b0 : mem[sp]; endmodule\n");
  write("copy.sv", head +
                       "reg [1:0] top; reg valid; reg k;\n"
                       "always @(posedge clk) begin if (pop) k <= target[0];\n"
                       "  if (rst) valid <= 0; else begin valid <= push | ~pop;\n"
                       "    if (push) top <= target; else if (!pop) top <= pc + 1'b1; end end\n"
                       "wire [1:0] same = (top & {2{k}}) | (top & ~{2{k}});\n"
                       "assign pc = init ? 2'b0 : valid ? same : mem[sp]; endmodule\n");
  EXPECT_EQ(runConfig("copy.sv", std::string("verification: sec\nexport_lean: lean\n") + kReset), 0);
  EXPECT_NE(read("lean/Proof.lean").find("theorem covers_step"), std::string::npos);
  EXPECT_NE(read("lean/Proof.lean").find("theorem safe : Safe"), std::string::npos);
}

TEST_F(LeanExportCliTests, DifferentPairGetsACounterexample) {
  EXPECT_EQ(
      runConfig("different.sv", std::string("verification: sec\nexport_lean: lean\n") + kReset), 3);
  EXPECT_NE(read("lean/Counterexample.lean").find("theorem not_safe"), std::string::npos);
  EXPECT_FALSE(exists("lean/Proof.lean"));
}

TEST_F(LeanExportCliTests, NothingIsWrittenWithoutTheSwitch) {
  EXPECT_EQ(runConfig("design1.sv", std::string("verification: sec\n") + kReset), 0);
  EXPECT_FALSE(exists("lean"));
}

TEST_F(LeanExportCliTests, ModesAndValuesAreChecked) {
  EXPECT_EQ(runConfig("design1.sv", "verification: lec\nexport_lean: lean\n"), 4);
  EXPECT_EQ(runConfig("design1.sv", "verification: sec\nexport_lean: \"\"\n"), 4);
  EXPECT_FALSE(exists("lean"));
}

TEST_F(LeanExportCliTests, EveryPropertyGetsItsOwnFolder) {
  EXPECT_EQ(run({"-sv", "-v", "fpv", "--top", "top", "--sec-reset-cycles", "1",
                 "--sec-reset-port", "rst=1", "--export-lean", "lean", "--output-dir", "out",
                 "properties.sv"}),
            3);
  EXPECT_NE(read("lean/same/Proof.lean").find("theorem safe : Safe"), std::string::npos);
  EXPECT_NE(read("lean/low/Counterexample.lean").find("theorem not_safe"), std::string::npos);
}

}  // namespace
