// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <cstddef>
#include <utility>
#include <vector>

namespace naja::NL {
class NLLibrary;
class SNLDesign;
class SNLInstance;
}  // namespace naja::NL

namespace KEPLER_FORMAL::SEC {

// Splits sequential primitives whose output logic reads both the state and
// the inputs, such as a Liberty statetable clock gate whose output is the
// clock AND its latched enable, into the generic sequential cell model of the
// Liberty User Guide: a storage primitive holding the state and one
// combinational primitive per output. SEC models storage through state
// outputs only, so the split lets the regular latch and flip-flop handling see
// the cell.
//
// The split lasts as long as this object: every affected instance under `top`
// uses a hierarchical model wrapping the parts, and the destructor restores
// the original models and removes the parts. Primitives whose outputs are all
// plain state references are left untouched.
class StatefulCellDecomposition {
 public:
  explicit StatefulCellDecomposition(naja::NL::SNLDesign* top);
  ~StatefulCellDecomposition();
  StatefulCellDecomposition(const StatefulCellDecomposition&) = delete;
  StatefulCellDecomposition& operator=(const StatefulCellDecomposition&) = delete;

  size_t getDecomposedInstanceCount() const { return swapped_.size(); }

  // True when `primitive` has a sequential model with an output that reads
  // the state but is not a plain or complemented state reference, and can be
  // split.
  static bool needsDecomposition(const naja::NL::SNLDesign* primitive);

 private:
  std::vector<std::pair<naja::NL::SNLInstance*, naja::NL::SNLDesign*>> swapped_;
  std::vector<naja::NL::NLLibrary*> createdLibraries_;
};

}  // namespace KEPLER_FORMAL::SEC
