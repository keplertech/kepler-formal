// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include <tbb/concurrent_vector.h>
#include <cstdint>
#include <map>
#include <memory>
#include <vector>
#include "BoolExpr.h"
#include "DesignBoundary.h"
#include "DNL.h"
#include <tbb/concurrent_unordered_map.h>
#include <mutex>
#include <optional>
#include "SNLTruthTable.h"
#include <unordered_map>
#include <unordered_set>

#pragma once

namespace KEPLER_FORMAL {

class BuildPrimaryOutputClauses {  // LCOV_EXCL_LINE
 public:
  using PathComponentID = uint64_t;
  using PathNameIDs = std::vector<PathComponentID>;
  using PathObjectIDs = std::vector<NLID::DesignObjectID>;
  using PathKey = std::pair<PathNameIDs, PathObjectIDs>;

  struct KeyHash {
    size_t operator()(const PathKey& k) const {
      size_t res = 0;
      for (const auto& nameID : k.first) {
        res ^= std::hash<PathComponentID>()(nameID) + 0x9e3779b9 +
               (res << 6) + (res >> 2);
      }
      for (const auto& id : k.second) {
        res ^= std::hash<NLID::DesignObjectID>()(id) + 0x9e3779b9 + (res << 6) + (res >> 2);
      }
      return res;
    }
  };

  enum class SkippedOutputReason {
    None,
    NoDriver,
    MultiDriver,
    LogicalLoop,
    OpaqueInternal,
    UnknownConstant,
  };

  struct SkippedOutputInfo {  // LCOV_EXCL_LINE
    SkippedOutputReason reason = SkippedOutputReason::None;
    std::string detail;
    naja::DNL::DNLID opaqueTerm = naja::DNL::DNLID_MAX;
  };

  static SkippedOutputInfo describeUnmappedTerm(
      naja::DNL::DNLID termID, std::string fallbackDetail);

  BuildPrimaryOutputClauses() = default;
  void collect();
  void build();
  void setBoundaryPairs(const BoundaryPairs& pairs, size_t side) {
    boundaryPairs_ = pairs;
    boundarySide_ = side;
  }
  const LeafBoundary* getLeafBoundary() const {
    return borrowedBoundary_ ? borrowedBoundary_ : leafBoundary_.get();
  }
  void setLeafBoundary(const LeafBoundary* boundary) {
    borrowedBoundary_ = boundary;
  }

  const tbb::concurrent_vector<BoolExpr*>& getPOs() const {
    return POs_;
  }
  const std::vector<naja::DNL::DNLID>& getInputs() const { return inputs_; }
  const std::vector<naja::DNL::DNLID>& getOutputs() const { return outputs_; }
  const std::unordered_map<naja::DNL::DNLID,
                 PathKey>&
  getInputs2InputsIDs() const {
    return inputs2inputsIDs_;
  }
  const std::unordered_map<naja::DNL::DNLID,
                 PathKey>&
  getOutputs2OutputsIDs() const {
    return outputs2outputsIDs_;
  }
  void setInputs(const std::vector<naja::DNL::DNLID>& inputs) {
    inputs_ = inputs;
    setInputs2InputsIDs();
  }
  void setOutputs(const std::vector<naja::DNL::DNLID>& outputs) {
    outputs_ = outputs;
    setOutputs2OutputsIDs();
  }
  void setRetainDnl(bool retain) { retainDnl_ = retain; }
  void setStopAtOpaqueInternalOutputs(bool stop) {
    stopAtOpaqueInternalOutputs_ = stop;
  }
  // Give every X-constant net (`1'bx`) its own variable instead of skipping
  // the cones that read it. SEC models those variables as permanently-X
  // state. Off by default: the binary LEC encoding has no X value.
  void setModelXConstants(bool model) { modelXConstants_ = model; }
  // With X constants modeled: a high-impedance value that logic reads, a
  // `1'bz` literal or a net without a driver, is unknown like an X constant.
  void setModelHighImpedance(bool model) { modelHighImpedance_ = model; }
  bool modelsHighImpedance() const { return modelHighImpedance_; }
  // Whether logic may read the net of a bidirectional port that the design may
  // drive. Otherwise the outputs that depend on such a read are skipped.
  void setReadsPads(bool reads) { readsPads_ = reads; }
  bool readsPads() const { return readsPads_; }
  // (iso, variable) pairs assigned by build(); deterministic for one DNL.
  const std::vector<std::pair<naja::DNL::DNLID, size_t>>& getXConstantVars()
      const {
    return xConstantVars_;
  }
  // (iso, variable) pairs for the primitive outputs that read X somewhere,
  // such as a VECTOR_SELECT whose offset can leave its vector, assigned by
  // build() when X constants are modeled (Tree2BoolExpr::unknownReadVar).
  // SEC models them like X constants; without that modeling such outputs are
  // skipped.
  const std::vector<std::pair<naja::DNL::DNLID, size_t>>& getUnknownReadVars()
      const {
    return unknownReadVars_;
  }
  // The base of the unknown-read variables, `base + iso`, when X constants are
  // modeled: the same in every builder of one DNL.
  std::optional<size_t> getUnknownReadVarBase() const {
    return unknownReadVarBase_;
  }
  const std::unordered_map<PathKey, naja::DNL::DNLID, KeyHash>&
  getInputsMap() const {
    return inputsMap_;
  }
  std::vector<PathKey> getLecBoundaryInputs() const;
  // With Config::getIgnoreUnconnectedPorts(): true for a top-level input or
  // inout port whose net reaches no cell pin and no other port.
  static bool isIgnoredUnconnectedTopPort(naja::DNL::DNLID termID);
  const std::unordered_map<PathKey, naja::DNL::DNLID, KeyHash>&
  getOutputsMap() const {
    return outputsMap_;
  }
  naja::DNL::DNLID getDNLIDforOutput(size_t index) const {
    return outputs_[index];
  }
  naja::DNL::DNLID getDNLIDforInput(size_t index) const {
    return inputs_[index];
  }

  const std::vector<size_t>& getTermDNLID2VarID() const {
    return termDNLID2varID_;
  }
  const std::unordered_map<naja::DNL::DNLID, SkippedOutputInfo>&
  getSkippedOutputs() const {
    return skippedOutputs_;
  }
  // A skipped output: its name and what stops the comparison.
  struct SkippedSignal {
    std::string name;
    std::string reason;
    // Nothing is connected to the pin.
    bool unconnected = false;
  };
  // The skipped outputs by path. Needs the DNL of the design.
  std::map<PathKey, SkippedSignal> getSkippedSignals() const;
  // The names of the collected top-level outputs, by path.
  const std::map<PathKey, std::string>& getTopOutputNames() const {
    return topOutputNames_;
  }
  void setLastCommonID(size_t id) { lastCommonID = id; }

 private:

  std::vector<naja::DNL::DNLID> collectInputs();
  PathNameIDs getPathNameIDs(const naja::DNL::DNLInstanceFull& instance) const;
  PathKey getTerminalPathKey(const naja::DNL::DNLTerminalFull& terminal) const;
  void setInputs2InputsIDs();
  std::vector<naja::DNL::DNLID> collectOutputs();
  void setOutputs2OutputsIDs();
  void initVarNames();
  // Without X modeling: skips every output whose expression reads an
  // unknown-read variable, naming the primitive output that reads X there
  // (`reasons`, by iso).
  void skipOutputsReadingUnknownValues(
      const std::unordered_map<naja::DNL::DNLID, std::string>& reasons);
  BoundaryPairs boundaryPairs_;
  size_t boundarySide_ = 0;
  std::unique_ptr<LeafBoundary> leafBoundary_;
  const LeafBoundary* borrowedBoundary_ = nullptr;
  
  tbb::concurrent_vector<BoolExpr*> POs_;
  std::vector<naja::DNL::DNLID> inputs_;
  std::vector<bool> IsPIs_;
  std::vector<naja::DNL::DNLID> outputs_;
  std::vector<bool> IsPOs_;
  bool retainDnl_ = false;

  std::unordered_map<PathKey, naja::DNL::DNLID, KeyHash> inputsMap_;
  std::unordered_map<PathKey, naja::DNL::DNLID, KeyHash> outputsMap_;
  std::unordered_map<naja::DNL::DNLID, PathKey> inputs2inputsIDs_;
  std::unordered_map<naja::DNL::DNLID, PathKey> outputs2outputsIDs_;
  mutable std::mutex pathNameIDsCacheMutex_;
  mutable std::unordered_map<naja::DNL::DNLID, PathNameIDs>
      instancePathNameIDsCache_;
  std::vector<size_t> termDNLID2varID_;  // Only for PIs
  size_t lastCommonID = 1;
  std::unordered_map<naja::DNL::DNLID, SkippedOutputInfo> skippedOutputs_;
  std::map<PathKey, std::string> topOutputNames_;
  bool stopAtOpaqueInternalOutputs_ = false;
  bool modelXConstants_ = false;
  bool modelHighImpedance_ = false;
  bool readsPads_ = true;
  std::vector<std::pair<naja::DNL::DNLID, size_t>> xConstantVars_;
  std::vector<std::pair<naja::DNL::DNLID, size_t>> unknownReadVars_;
  std::optional<size_t> unknownReadVarBase_;
  mutable std::mutex skippedOutputsMutex_;

  struct hash {
    size_t operator()(const std::pair<unsigned int, unsigned long>& p) const noexcept {
      // A simple, solid 64-bit mix
      uint64_t h = (uint64_t(p.first) << 32) ^ uint64_t(p.second);
      h ^= (h >> 33);
      h *= 0xff51afd7ed558ccdULL;
      h ^= (h >> 33);
      h *= 0xc4ceb9fe1a85ec53ULL;
      h ^= (h >> 33);
      return size_t(h);
    }
  };

  std::unordered_map<std::pair<naja::NL::NLID::DesignObjectID, size_t>, naja::NL::SNLTruthTable, hash> ttCache_;

  struct CachedModel {  // LCOV_EXCL_LINE
    CachedModel() : analyzedPIs(false), analyzedPOs(false) {}
    std::unordered_set<naja::NL::SNLBitTerm*> PIs;
    bool analyzedPIs = false;
    std::unordered_set<naja::NL::SNLBitTerm*> POs;
    bool analyzedPOs = false;
    bool analyzedPODependencies = false;
    std::vector<uint64_t> poTruthTableDependencies;
  };

  std::unordered_map<const naja::NL::SNLDesign*, CachedModel> modelCache_;
};

}  // namespace KEPLER_FORMAL
