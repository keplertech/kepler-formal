// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <string>
#include <vector>

#include "model/SequentialDesignModel.h"

namespace KEPLER_FORMAL::SEC {

// The clock level model. A step is a moment in which top inputs may change,
// clocks included, and a design is a collection of functions that give the
// next value of every register and output from the values of the inputs and
// registers before and after the step: Khasidashvili and Hanna, "SAT-based
// methods for sequential hardware equivalence verification without
// synchronization", ENTCS 89(4), 2003, section 2; Kaiss, Goldenberg, Hanna
// and Khasidashvili, "Seqver: A Sequential Equivalence Verifier for Hardware
// Designs", ICCD 2006, section II. A clock is an input like any other (Cheng,
// "Gate-level test generation for sequential circuits", ACM TODAES 1(4), 1996,
// section 2.1).
//
// Rewrites the formulas of `model`, extracted with `clockLevels`, from the pins
// of its registers and latches, and records what no rule covers in
// connectivitySkipInfoByKey. The value of an input after the step is in a
// variable of its own, inputVarAfterStep, until addInputLevels().
void applyClockLevels(SequentialDesignModel& model);

// The names of the inputs whose value after a step the formulas read.
std::vector<std::string> inputsReadAfterStep(const SequentialDesignModel& model);

// Gives each input of `names` a state bit, clockLevelStateKey(), that holds its
// value before the step, and lets the input itself be its value after it. Both
// designs of a pair get the same names: they read one set of inputs. Before
// the first step these inputs are low.
void addInputLevels(SequentialDesignModel& model, const std::vector<std::string>& names);

// Lets a model that starts at time 0 have these inputs at either level there:
// in the first step their value before the step is the value they have, so no
// clock pin changes. A flip-flop is defined by its values at two moments
// (Melham, "Formalizing abstraction mechanisms for hardware verification in
// higher order logic", 1990, section 3.1.3), and there is none before time 0.
void startAtAnyLevel(SequentialDesignModel& model);

}  // namespace KEPLER_FORMAL::SEC
