// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <array>
#include <cstddef>
#include <vector>

#include "../../config/Config.h"
#include "proof/StartState.h"

namespace KEPLER_FORMAL::SEC {

// The outputs that are equal whatever the registers hold, found by comparing the
// logic between matching registers: combinational equivalence checking, as in
// Moon, Bjesse and Pixley, "A Compositional Approach to the Combination of
// Combinational and Sequential Equivalence Checking of Circuits Without Known
// Reset States", DATE 2007, section 4. Heuristics give a one-to-one match of the
// inputs, registers and outputs of the two designs, and then every cone of logic
// that feeds an output or a register has to have the same values in both, if its
// inputs have the same values.
//
// It runs on the part of the designs behind an output: the output is proved if
// every register behind it, through other registers, has a partner with an equal
// next value, in both designs, and if its own logic is equal. What holds on a
// part of a design holds with every state of the rest (Khasidashvili, Kaiss and
// Bustan, "A Compositional Theory for Post-Reboot Observational Equivalence
// Checking of Hardware", FMCAD 2009, lemma 3.2).
//
// A proof says that whatever one design can do from a power-up state, the other
// one can do from a power-up state too: definition 8 of Pixley, Singhal, Aziz and
// Brayton, "Multi-level Synthesis for Safe Replaceability", ICCAD 1994, in both
// directions, which two designs with one state transition graph meet (section
// 4). The registers are not taken to power up alike in two chips, which can show
// different values until their registers are loaded.
//
// That one state of the other design has to do for all outputs at once, so there
// is one match of the registers for the whole design. A register that one design
// has once and the other one twice has no partner: the two copies can power up
// with different values, which no state of the first design shows (the same
// article, section 3.3). A declared start value is part of the match: it makes
// the states that one design can start in those of the other (Abadi and Lamport,
// "The existence of refinement mappings", LICS 1988, condition R2).
//
// The register of a clocked read of a memory keeps its data until the next edge
// (Velev, Bryant and Jain, "Efficient Modeling of Memory Arrays in Symbolic
// Simulation", CAV 1997, section 4), so it is matched like any other register, but
// by its name only. Matching it here, and by nothing but the name, is ours.
//
// The next values are those of the model of SEC, in which clocks and clears are
// inputs like any other (ClockLevels.h; for a clear also ICCAD 1994, footnote 2).
//
// A comparison that fails says nothing: the output is left to the comparison from
// the start state, which gets nothing of the match.
struct CombinationalCheck {
  // By position in StartStateRequest::outputs.
  std::vector<bool> proved;
  // How many registers the designs have, and how many pairs they form.
  std::array<size_t, 2> registers{};
  size_t pairs = 0;
};

CombinationalCheck checkCombinationally(const StartStateRequest& request,
                                        Config::SolverType solverType);

}  // namespace KEPLER_FORMAL::SEC
