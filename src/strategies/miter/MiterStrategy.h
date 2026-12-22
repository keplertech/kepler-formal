// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include <vector>
#include <functional>
#include <map>
#include <optional>
#include "BoolExpr.h"
#include "DNL.h"
#include <tbb/concurrent_vector.h>
#include "BuildPrimaryOutputClauses.h"

#pragma once

namespace naja {
namespace NL {
class SNLDesign;
}
}  // namespace naja

namespace KEPLER_FORMAL {

class MiterStrategy {
 public:
  struct Counterexample {
    struct Mismatch {
      std::string signal;
      bool reference;
      bool candidate;
    };
    std::vector<std::pair<std::string, bool>> inputs;
    std::vector<Mismatch> mismatches;
  };
  const std::optional<Counterexample>& getCounterexample() const {
    return counterexample_;
  }
  void setCollectCounterexample(bool enabled) {
    collectCounterexample_ = enabled;
  }

  // What one design could not offer to the comparison.
  struct DesignSkips {
    std::map<BuildPrimaryOutputClauses::PathKey,
             BuildPrimaryOutputClauses::SkippedSignal> skipped;
    std::map<BuildPrimaryOutputClauses::PathKey, std::string> topOutputs;
  };

  struct CompactSnapshot {
    std::vector<BuildPrimaryOutputClauses::PathKey> inputs;
    std::vector<BuildPrimaryOutputClauses::PathKey> boundaryInputs;
    std::vector<BuildPrimaryOutputClauses::PathKey> outputs;
    tbb::concurrent_vector<BoolExpr*> POs;
    DesignSkips skips;
  };

  // The outputs that the last run did not compare, as `name: reason`, and the
  // number of outputs it compared.
  const std::vector<std::string>& getSkippedOutputs() const {
    return skippedOutputs_;
  }
  size_t getComparedOutputs() const { return comparedOutputs_; }

  MiterStrategy(naja::NL::SNLDesign* top0, naja::NL::SNLDesign* top1, const std::string& logFileName = "", const std::string& prefix = "");

  void init(bool enableLogging = true);

  bool run(bool compact = false);
  bool runCompactSnapshots(const CompactSnapshot& snapshot0,
                           const CompactSnapshot& snapshot1);

  void setCnfDump(bool enabled, const std::string& path = "");
  void setPoCnfDump(bool enabled, const std::string& path = "");
  void setAllowBoundaryMismatch(bool allow) { allowBoundaryMismatch_ = allow; }
  void setBoundaryPairs(const BoundaryPairs& pairs) {
    builder0_.setBoundaryPairs(pairs, 0);
    builder1_.setBoundaryPairs(pairs, 1);
  }

  static std::string getActualLogFileName();
  static void cleanupProcessState();

  size_t normalizeInputs(std::vector<naja::DNL::DNLID>& inputs0,
                       std::vector<naja::DNL::DNLID>& inputs1,
                        const std::unordered_map<KEPLER_FORMAL::BuildPrimaryOutputClauses::PathKey, naja::DNL::DNLID, KEPLER_FORMAL::BuildPrimaryOutputClauses::KeyHash>& inputs0Map,
                        const std::unordered_map<KEPLER_FORMAL::BuildPrimaryOutputClauses::PathKey, naja::DNL::DNLID, KEPLER_FORMAL::BuildPrimaryOutputClauses::KeyHash>& inputs1Map);

  void normalizeOutputs(std::vector<naja::DNL::DNLID>& outputs0,
                        std::vector<naja::DNL::DNLID>& outputs1,
                        const std::unordered_map<KEPLER_FORMAL::BuildPrimaryOutputClauses::PathKey, naja::DNL::DNLID, KEPLER_FORMAL::BuildPrimaryOutputClauses::KeyHash>& outputs0Map,
                        const std::unordered_map<KEPLER_FORMAL::BuildPrimaryOutputClauses::PathKey, naja::DNL::DNLID, KEPLER_FORMAL::BuildPrimaryOutputClauses::KeyHash>& outputs1Map);
  
  static std::string logFileName_;
  // LCOV_EXCL_START
  const std::vector<naja::DNL::DNLID>& getPIs0() const { return PIs0_; }
  const std::vector<naja::DNL::DNLID>& getPIs1() const { return PIs1_; }
  // LCOV_EXCL_STOP
 private:
  using HasOutput =
      std::function<bool(const BuildPrimaryOutputClauses::PathKey&)>;
  void recordSkippedOutputs(
      const std::vector<BuildPrimaryOutputClauses::PathKey>& outputs,
      const tbb::concurrent_vector<BoolExpr*>& POs0,
      const tbb::concurrent_vector<BoolExpr*>& POs1,
      const DesignSkips& skips0,
      const DesignSkips& skips1,
      const HasOutput& hasOutput0,
      const HasOutput& hasOutput1);
  void logVerdict(bool different) const;
  bool runCompactPOs(const tbb::concurrent_vector<BoolExpr*>& POs0,
                     const tbb::concurrent_vector<BoolExpr*>& POs1);
  BoolExpr* buildMiter(
      const tbb::concurrent_vector<BoolExpr*>& A,
      const tbb::concurrent_vector<BoolExpr*>& B) const;
  BuildPrimaryOutputClauses builder0_;
  BuildPrimaryOutputClauses builder1_;
  static naja::NL::SNLDesign* top0_;
  static naja::NL::SNLDesign* top1_;
  std::vector<naja::DNL::DNLID> PIs0_;
  std::vector<naja::DNL::DNLID> PIs1_;
  tbb::concurrent_vector<BoolExpr> POs0_;
  tbb::concurrent_vector<BoolExpr> POs1_;
  std::vector<naja::DNL::DNLID> failedPOs_;
  BoolExpr miterClause_;
  std::string prefix_;
  naja::NL::SNLDesign* topInit_ = nullptr;
  std::vector<naja::DNL::DNLFull> dnls_;
  size_t lastCommonVarID_ = 1;
  bool dumpCnf_ = false;
  std::string dumpCnfPath_;
  bool dumpPoCnf_ = false;
  std::string dumpPoCnfPath_;
  bool allowBoundaryMismatch_ = false;
  bool collectCounterexample_ = false;
  std::vector<std::string> skippedOutputs_;
  size_t comparedOutputs_ = 0;
  std::optional<Counterexample> counterexample_;
};

}  // namespace KEPLER_FORMAL
