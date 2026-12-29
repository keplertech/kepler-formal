// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "export/LeanExporter.h"

#include <algorithm>
#include <fstream>
#include <limits>
#include <set>

#include "export/InvariantCertificate.h"

namespace KEPLER_FORMAL::SEC {
namespace {

using Kind = SafetyModel::Kind;
using NodeId = SafetyModel::NodeId;

// The Lean release the generated files were tried with.
constexpr const char* kToolchain = "leanprover/lean4:v4.37.1\n";

// The build file for the files of the folder.
std::string lakefile(const std::string& modules) {
  return "name = \"kepler_formal_export\"\ndefaultTargets = [\"Export\"]\n\n"
         "[[lean_lib]]\nname = \"Export\"\nroots = [" + modules + "]\n";
}

// Deep `let` chains need more than the default recursion depth.
constexpr const char* kOptions =
    "set_option maxRecDepth 1000000\n"
    "set_option maxHeartbeats 0\n"
    "set_option linter.all false\n\n";

// Gates in one block of the model. Lean reads a chain of definitions in a time
// that grows with the square of its length, and a proof slows down when values
// cross many block borders.
constexpr size_t kBlockGates = 400;

// Text for a `--` comment: one line, printable.
std::string comment(const std::string& text) {
  std::string line;
  for (const unsigned char character : text) {
    line += character >= 32 && character != 127 ? static_cast<char>(character) : ' ';
  }
  return line;
}

std::string join(const std::vector<std::string>& parts, const std::string& separator,
                 const std::string& empty) {
  std::string text;
  for (const auto& part : parts) {
    text += (text.empty() ? "" : separator) + part;
  }
  return text.empty() ? empty : text;
}

const char* boolean(bool value) { return value ? "true" : "false"; }

class LeanText {
 public:
  explicit LeanText(const SafetyModel& model)
      : model_(model), block_(model.nodes.size(), kNoBlock), read_(model.nodes.size(), false) {
    std::vector<NodeId> roots = model.next;
    roots.insert(roots.end(), model.mismatch.begin(), model.mismatch.end());
    for (const NodeId id : gatesOf(roots)) {
      if (blocks_.empty() || blocks_.back().gates.size() == kBlockGates) {
        blocks_.emplace_back();
      }
      auto& block = blocks_.back();
      block.gates.push_back(id);
      block_[id] = blocks_.size() - 1;
      for (const NodeId operand : operands(id)) {
        if (block_[operand] != kNoBlock && block_[operand] != block_[id]) {
          block.needs.insert(block_[operand]);
          read_[operand] = true;
        }
      }
    }
    for (const NodeId root : roots) {
      read_[root] = true;
    }
  }

  std::string reference(NodeId id) const {
    switch (model_.nodes[id].kind) {
      case Kind::False: return "false";
      case Kind::True: return "true";
      case Kind::State: return "s.s" + std::to_string(id);
      case Kind::Input: return "i.i" + std::to_string(id);
      default: return "n" + std::to_string(id);
    }
  }

  // One line per gate. `name` gives the text of an operand.
  template <typename Name>
  std::string gateLines(const std::vector<NodeId>& gates, const Name& name) const {
    std::string text;
    for (const NodeId id : gates) {
      const auto& node = model_.nodes[id];
      text += "  let n" + std::to_string(id) + " : Bool := ";
      if (node.kind == Kind::Not) {
        text += "!" + name(node.left) + "\n";
        continue;
      }
      text += name(node.left);
      text += node.kind == Kind::And ? " && " : node.kind == Kind::Or ? " || " : " ^^ ";
      text += name(node.right) + "\n";
    }
    return text;
  }

  // The gates of the step and of the outputs, in blocks. A block hands the
  // values that others read on in a structure.
  std::string blocks() const {
    std::string text;
    for (size_t k = 0; k < blocks_.size(); ++k) {
      const std::string n = std::to_string(k);
      std::vector<std::string> values;
      text += "structure W" + n + " where\n";
      for (const NodeId id : blocks_[k].gates) {
        if (read_[id]) {
          const std::string gate = reference(id);
          text += "  " + gate + " : Bool\n";
          values.push_back(gate + " := " + gate);
        }
      }
      text += "\nnoncomputable def g" + n + " (s : St) (i : In)";
      for (const size_t other : blocks_[k].needs) {
        text += " (w" + std::to_string(other) + " : W" + std::to_string(other) + ")";
      }
      text += " : W" + n + " :=\n" +
              gateLines(blocks_[k].gates,
                        [&](NodeId id) { return block_[id] == k ? reference(id) : handedOn(id); }) +
              "  { " + join(values, ",\n    ", "") + " }\n\n";
    }
    return text;
  }

  // The blocks that the roots read, each applied once.
  std::string applied(const std::vector<NodeId>& roots) const {
    std::set<size_t> used;
    for (const NodeId root : roots) {
      if (block_[root] != kNoBlock) {
        used.insert(block_[root]);
      }
    }
    // What a block needs comes before it.
    for (size_t k = blocks_.size(); k-- > 0;) {
      if (used.contains(k)) {
        used.insert(blocks_[k].needs.begin(), blocks_[k].needs.end());
      }
    }
    std::string text;
    for (const size_t k : used) {
      const std::string n = std::to_string(k);
      text += "  let w" + n + " : W" + n + " := g" + n + " s i";
      for (const size_t other : blocks_[k].needs) {
        text += " w" + std::to_string(other);
      }
      text += "\n";
    }
    return text;
  }

  std::string signals(const char* name, char letter,
                      const std::vector<SafetyModel::Signal>& signals) const {
    std::string text = std::string("structure ") + name + " where\n";
    for (const auto& signal : signals) {
      text += "  " + std::string(1, letter) + std::to_string(signal.node) +
              " : Bool  -- " + comment(signal.name) + "\n";
    }
    return text + "\n";
  }

  std::string facts(const char* name, const std::vector<StateFact>& facts) const {
    std::vector<std::string> clauses;
    for (const auto& fact : facts) {
      std::vector<std::string> literals;
      for (const auto& [state, value] : fact) {
        literals.push_back((value ? "" : "!") + reference(model_.states[state].node));
      }
      clauses.push_back("(" + join(literals, " || ", "false") + ")");
    }
    return std::string("noncomputable def ") + name + " (s : St) : Bool :=\n  " +
           join(clauses, " &&\n  ", "true") + "\n\n";
  }

  std::string resetStep(const char* name, bool on) const {
    std::vector<std::string> values;
    for (const auto& [input, active] : model_.resetInputs) {
      values.push_back((active == on ? "" : "!") + reference(model_.inputs[input].node));
    }
    return std::string("noncomputable def ") + name + " (i : In) : Bool :=\n  " +
           join(values, " && ", "true") + "\n\n";
  }

  std::string start() const {
    std::vector<std::string> terms;
    for (const auto& [state, value] : model_.startValues) {
      terms.push_back((value ? "" : "!") + reference(model_.states[state].node));
    }
    for (const NodeId condition : model_.startConditions) {
      terms.push_back(reference(condition));
    }
    return "noncomputable def start (s : St) : Bool :=\n" +
           gateLines(gatesOf(model_.startConditions),
                     [this](NodeId id) { return reference(id); }) + "  " + join(terms, " &&\n  ", "true") + "\n\n";
  }

  std::string anyWrong(const char* name, const std::vector<size_t>& outputs) const {
    std::vector<std::string> terms;
    for (const size_t output : outputs) {
      terms.push_back("o.o" + std::to_string(output));
    }
    return std::string("noncomputable def ") + name + " (o : Out) : Bool :=\n  " +
           join(terms, " || ", "false") + "\n\n";
  }

  // The claim that no output selected by `wrong` is wrong in a checked step.
  // What is assumed of the first step is about all outputs, also in a claim
  // about some of them.
  std::string claim(const char* wrong) const {
    const std::string window = std::to_string(model_.resetCycles);
    const auto right = [](const std::string& selection, const std::string& step) {
      return selection + " (mismatch (run s ins " + step + ") (ins " + step + ")) = false";
    };
    return "∀ (s : St) (ins : Nat → In), start s = true → Inputs ins →\n" +
           (model_.assumesFirstStep ? "    " + right("anyWrong", window) + " →\n"
                                    : std::string()) +
           "    ∀ n, " + window + (model_.assumesFirstStep ? " < " : " ≤ ") + "n → " +
           right(wrong, "n");
  }

  std::string model() const {
    std::vector<size_t> all(model_.outputs.size());
    std::vector<std::string> fields;
    for (size_t i = 0; i < all.size(); ++i) {
      all[i] = i;
      fields.push_back("o" + std::to_string(i) + " := " + handedOn(model_.mismatch[i]));
    }
    std::vector<std::string> nextStates;
    for (size_t i = 0; i < model_.states.size(); ++i) {
      nextStates.push_back("s" + std::to_string(model_.states[i].node) + " := " +
                           handedOn(model_.next[i]));
    }
    std::string outputs = "structure Out where\n";
    for (size_t i = 0; i < all.size(); ++i) {
      outputs += "  o" + std::to_string(i) + " : Bool  -- " + comment(model_.outputs[i]) + "\n";
    }
    const std::string window = std::to_string(model_.resetCycles);
    return std::string("-- The proof obligation as kepler-formal prepared it. No result of a proof\n"
                       "-- engine is used here.\n") +
           kOptions + "namespace KeplerFormal\n\n-- Registers.\n" +
           signals("St", 's', model_.states) + "-- Inputs of one step.\n" +
           signals("In", 'i', model_.inputs) +
           "-- One signal per checked output: true when the output is wrong.\n" + outputs +
           "\n-- The start states. A register that is not named here starts free.\n" + start() +
           "-- The logic of one clock step and of the outputs.\n" + blocks() +
           "-- One clock step.\nnoncomputable def step (s : St) (i : In) : St :=\n" +
           applied(model_.next) + "  { " + join(nextStates, ",\n    ", "") + " }\n\n" +
           "noncomputable def mismatch (s : St) (i : In) : Out :=\n" + applied(model_.mismatch) +
           "  { " + join(fields, ",\n    ", "") + " }\n\n" + anyWrong("anyWrong", all) +
           "-- Reset ports during the reset window, and after it.\n" +
           resetStep("resetOn", true) + resetStep("resetOff", false) +
           "def Inputs (ins : Nat → In) : Prop :=\n  (∀ n, n < " + window +
           " → resetOn (ins n) = true) ∧ (∀ n, " + window +
           " ≤ n → resetOff (ins n) = true)\n\n"
           "-- The state after n steps.\n"
           "noncomputable def run (s : St) (ins : Nat → In) : Nat → St\n"
           "  | 0 => s\n  | n + 1 => step (run s ins n) (ins n)\n\n"
           "-- The claim.\ndef Safe : Prop :=\n  " +
           claim("anyWrong") + "\n\nend KeplerFormal\n";
  }

  std::string proof(const InvariantCertificate& certificate) const {
    const bool whole = certificate.outputs.size() == model_.outputs.size();
    const bool assumes = certificate.assumesOutputs;
    const size_t window = model_.resetCycles;
    const std::string wrong = whole ? "anyWrong" : "covered";
    // One lemma each, closed by bit-blasting and a checked SAT proof. A name
    // that does not occur, in a lemma without registers for example, is passed
    // over.
    const auto blast = [this](const std::vector<std::string>& names) {
      std::string text;
      for (const auto& name : names) {
        text += "  try unfold " + name + "\n";
      }
      const auto reads = [&names](const char* name) {
        return std::find(names.begin(), names.end(), name) != names.end();
      };
      if (reads("step") || reads("mismatch")) {
        for (size_t k = 0; k < blocks_.size(); ++k) {
          text += "  try unfold g" + std::to_string(k) + "\n";
        }
      }
      return text + "  bv_decide (config := { timeout := 1000000 })\n\n";
    };
    const auto also = [](std::vector<std::string> names, bool when,
                         const std::vector<std::string>& more) {
      if (when) {
        names.insert(names.end(), more.begin(), more.end());
      }
      return names;
    };
    std::string text =
        "-- A proof of the claim, or of a part of it, that Lean checks by itself.\n"
        "import Std.Tactic.BVDecide\nimport Model\n\n";
    text += kOptions;
    text += "namespace KeplerFormal\n\n";
    if (!whole) {
      text += "-- Covers these outputs only:\n";
      for (const size_t output : certificate.outputs) {
        text += "--   " + comment(model_.outputs[output]) + "\n";
      }
      text += anyWrong("covered", certificate.outputs);
    }
    text += "-- Holds in every checked step.\n" + facts("inv", certificate.invariant);
    const std::string right = wrong + " (mismatch s i) = false";
    text += "theorem inv_step : ∀ s i, inv s = true → resetOff i = true →" +
            (assumes ? " " + right + " →" : std::string()) +
            "\n    inv (step s i) = true := by\n  intro s i\n" +
            blast(also({"inv", "resetOff", "step"}, assumes, {wrong, "mismatch"}));
    if (assumes) {
      text += "theorem inv_right : ∀ s i j, inv s = true → resetOff i = true →\n    " + right +
              " → resetOff j = true →\n    " + wrong +
              " (mismatch (step s i) j) = false := by\n  intro s i j\n" +
              blast({"inv", "resetOff", wrong, "mismatch", "step"});
    } else {
      text += "theorem inv_right : ∀ s i, inv s = true → resetOff i = true →\n    " + right +
              " := by\n  intro s i\n" + blast({"inv", "resetOff", wrong, "mismatch"});
    }

    // From the start through the reset window.
    const size_t last = certificate.window.size() - 1;
    for (size_t k = 0; k <= last; ++k) {
      text += "-- Holds after " + std::to_string(k) + (k == 1 ? " step" : " steps") +
              " from the start.\n" + facts(("w" + std::to_string(k)).c_str(), certificate.window[k]);
    }
    text += "theorem w0_start : ∀ s, start s = true → w0 s = true := by\n"
            "  intro s\n" + blast({"start", "w0"});
    const auto reset = [&](size_t from, size_t to) {
      const std::string a = "w" + std::to_string(from);
      const std::string b = "w" + std::to_string(to);
      return "theorem " + a + "_step : ∀ s i, " + a + " s = true → resetOn i = true → " + b +
             " (step s i) = true := by\n  intro s i\n" + blast({a, b, "resetOn", "step"});
    };
    for (size_t k = 0; k < last; ++k) {
      text += reset(k, k + 1);
    }
    if (last < window) {
      text += reset(last, last);
    }
    const std::string end = "w" + std::to_string(last);
    // What the first checked step gives, and what it may assume.
    const bool given = model_.assumesFirstStep;
    text += "theorem first_inv : ∀ s i, " + end + " s = true → resetOff i = true →" +
            (given ? " anyWrong (mismatch s i) = false →" : "") +
            " inv s = true := by\n  intro s i\n" +
            blast(also({end, "resetOff", "inv"}, given, {"anyWrong", "mismatch"}));
    if (assumes) {
      text += "theorem first_right : ∀ s i, " + end + " s = true → resetOff i = true →" +
              (given ? " anyWrong (mismatch s i) = false →" : "") + "\n    " + right +
              " := by\n  intro s i\n" + blast({end, "resetOff", wrong, "anyWrong", "mismatch"});
    }

    const std::string w = std::to_string(window);
    text += "theorem window_end (s : St) (ins : Nat → In) (hs : start s = true)\n"
            "    (hi : Inputs ins) : " + end + " (run s ins " + w + ") = true := by\n"
            "  have h0 : w0 (run s ins 0) = true := w0_start s hs\n";
    for (size_t k = 0; k < last; ++k) {
      const std::string a = std::to_string(k);
      const std::string b = std::to_string(k + 1);
      text += "  have h" + b + " : w" + b + " (run s ins " + b + ") = true := w" + a +
              "_step _ _ h" + a + " (hi.1 " + a + " (by decide))\n";
    }
    const std::string l = std::to_string(last);
    if (last < window) {
      text += "  have more : ∀ k, " + l + " + k ≤ " + w + " → " + end + " (run s ins (" + l +
              " + k)) = true := by\n    intro k\n    induction k with\n"
              "    | zero => intro _; exact h" + l + "\n"
              "    | succ k ih => intro hk; exact " + end +
              "_step _ _ (ih (by omega)) (hi.1 (" + l + " + k) (by omega))\n"
              "  exact more " + std::to_string(window - last) + " (by decide)\n\n";
    } else {
      text += "  exact h" + l + "\n\n";
    }

    const std::string name = whole ? "safe" : "safe_covered";
    const std::string seen = given ? " seen" : "";
    text += "theorem " + name + " : " + (whole ? std::string("Safe") : claim("covered")) +
            " := by\n  intro s ins hs hi" + seen + "\n"
            "  have hw := window_end s ins hs hi\n"
            "  have off := hi.2 " + w + " (Nat.le_refl _)\n";
    const std::string at = "(run s ins (" + w + " + k))";
    if (assumes) {
      text += "  have all : ∀ k, inv " + at + " = true ∧\n      " + wrong + " (mismatch " + at +
              " (ins (" + w + " + k))) = false := by\n    intro k\n    induction k with\n"
              "    | zero => exact ⟨first_inv _ _ hw off" + seen + ", first_right _ _ hw off" + seen +
              "⟩\n    | succ k ih =>\n      have on := hi.2 (" + w + " + k) (Nat.le_add_right _ _)\n"
              "      exact ⟨inv_step _ _ ih.1 on ih.2,\n"
              "        inv_right _ _ _ ih.1 on ih.2 (hi.2 (" + w + " + k + 1) (by omega))⟩\n";
    } else {
      text += "  have all : ∀ k, inv " + at + " = true := by\n    intro k\n    induction k with\n"
              "    | zero => exact first_inv _ _ hw off" + seen + "\n"
              "    | succ k ih => exact inv_step _ _ ih (hi.2 (" + w +
              " + k) (Nat.le_add_right _ _))\n";
    }
    text += "  intro n hn\n  obtain ⟨k, rfl⟩ : ∃ k, n = " + w +
            " + k := ⟨n - " + w + ", by omega⟩\n" +
            (assumes ? "  exact (all k).2\n\n"
                     : "  exact inv_right _ _ (all k) (hi.2 _ (Nat.le_add_right _ _))\n\n");
    return text + "-- What the theorem rests on besides Lean's kernel.\n#print axioms " + name +
           "\n\nend KeplerFormal\n";
  }

  std::string counterexample(const ModelTrace& trace) const {
    std::string text =
        "-- A run that breaks the claim. Lean replays it step by step.\nimport Model\n\n";
    text += kOptions;
    text += "namespace KeplerFormal\n\n";
    const auto constants = [](const std::string& name, const char* type, char letter,
                              const std::vector<SafetyModel::Signal>& signals,
                              const std::vector<bool>& values) {
      std::vector<std::string> fields;
      for (size_t i = 0; i < signals.size(); ++i) {
        fields.push_back(std::string(1, letter) + std::to_string(signals[i].node) + " := " +
                         boolean(values[i]));
      }
      return "noncomputable def " + name + " : " + type + " := { " + join(fields, ", ", "") +
             " }\n";
    };
    std::vector<bool> state = trace.start;
    const size_t last = trace.inputs.size() - 1;
    std::string choice;
    for (size_t k = 0; k <= last; ++k) {
      const std::string n = std::to_string(k);
      text += constants("t" + n, "St", 's', model_.states, state);
      text += constants("u" + n, "In", 'i', model_.inputs, trace.inputs[k]);
      const auto values = evaluateNodes(model_, state, trace.inputs[k]);
      for (size_t i = 0; i < state.size(); ++i) {
        state[i] = values[model_.next[i]];
      }
      choice += k < last ? "  | " + n + " => u" + n + "\n" : "  | _ => u" + n + "\n";
    }
    const std::string n = std::to_string(last);
    const std::string window = std::to_string(model_.resetCycles);
    text += "\nnoncomputable def ins : Nat → In\n" + choice + "\n";
    text += "theorem at0 : run t0 ins 0 = t0 := rfl\n";
    for (size_t k = 0; k < last; ++k) {
      const std::string a = std::to_string(k);
      const std::string b = std::to_string(k + 1);
      text += "theorem step" + a + " : step t" + a + " u" + a + " = t" + b + " := rfl\n"
              "theorem at" + b + " : run t0 ins " + b + " = t" + b + " :=\n"
              "  (congrArg (fun s => step s u" + a + ") at" + a + ").trans step" + a + "\n";
    }
    text += "\ntheorem inputs : Inputs ins := by\n  constructor\n";
    // Every step by itself, and the steps from the last one on together.
    const auto cases = [&](size_t from, size_t to, bool open) {
      std::string names;
      std::string proofs;
      for (size_t k = 0; k < to; ++k) {
        names += "  | " + std::to_string(k) + (k < from ? ", h => absurd h (by decide)\n" : ", _ => rfl\n");
      }
      return names + "  | n + " + std::to_string(to) +
             (open ? ", _ => rfl\n" : ", h => absurd h (by omega)\n");
    };
    text += "  · exact fun\n" + cases(0, model_.resetCycles, false);
    text += "  · exact fun\n" + cases(model_.resetCycles, last, true);
    text += "\n-- Output " + comment(model_.outputs[trace.output]) + " is wrong after " + n +
            " steps.\ntheorem wrong : anyWrong (mismatch (run t0 ins " + n + ") (ins " + n +
            ")) = true := by\n  rw [at" + n + "]; rfl\n\n";
    text += "theorem not_safe : ¬ Safe := by\n  intro safe\n"
            "  have right := safe t0 ins rfl inputs ";
    if (model_.assumesFirstStep) {
      text += "(by rw [at" + window + "]; rfl) ";
    }
    return text + n + " (by decide)\n  rw [wrong] at right\n  exact Bool.noConfusion right\n\n"
                      "#print axioms not_safe\n\nend KeplerFormal\n";
  }

 private:
  static constexpr size_t kNoBlock = std::numeric_limits<size_t>::max();
  struct Block {
    std::vector<NodeId> gates;
    // Earlier blocks it reads values of.
    std::set<size_t> needs;
  };

  std::vector<NodeId> operands(NodeId id) const {
    const auto& node = model_.nodes[id];
    if (node.kind < Kind::Not) {
      return {};
    }
    return node.kind == Kind::Not ? std::vector<NodeId>{node.left}
                                  : std::vector<NodeId>{node.left, node.right};
  }

  // Every gate the roots read, each once, operands first.
  std::vector<NodeId> gatesOf(const std::vector<NodeId>& roots) const {
    std::vector<bool> read(model_.nodes.size(), false);
    for (const NodeId root : roots) {
      read[root] = true;
    }
    std::vector<NodeId> gates;
    for (size_t id = model_.nodes.size(); id-- > 0;) {
      if (read[id] && model_.nodes[id].kind >= Kind::Not) {
        gates.push_back(static_cast<NodeId>(id));
        for (const NodeId operand : operands(gates.back())) {
          read[operand] = true;
        }
      }
    }
    std::reverse(gates.begin(), gates.end());
    return gates;
  }

  // A value outside the block that computes it.
  std::string handedOn(NodeId id) const {
    return block_[id] == kNoBlock ? reference(id)
                                  : "w" + std::to_string(block_[id]) + "." + reference(id);
  }

  const SafetyModel& model_;
  std::vector<Block> blocks_;
  // The block of each node.
  std::vector<size_t> block_;
  // Whether a node is read outside its block.
  std::vector<bool> read_;
};

}  // namespace

LeanExport::LeanExport(std::filesystem::path directory, const KInductionProblem& problem,
                       const std::map<size_t, std::string>& stateNames,
                       Config::SolverType solverType)
    : directory_(std::move(directory)),
      model_(buildSafetyModel(problem, stateNames)),
      solverType_(solverType) {
  std::filesystem::create_directories(directory_);
  // Files of an earlier run would not belong to this model.
  std::filesystem::remove(directory_ / "Proof.lean");
  std::filesystem::remove(directory_ / "Counterexample.lean");
  write("lean-toolchain", kToolchain);
  write("lakefile.toml", lakefile("\"Model\""));
  write("Model.lean", LeanText(model_).model());
}

void LeanExport::write(const char* name, const std::string& text) const {
  std::ofstream output(directory_ / name, std::ios::binary);
  output.exceptions(std::ios::badbit | std::ios::failbit);
  output << text;
  output.close();
}

std::string LeanExport::writeProof(
    const std::vector<std::vector<std::pair<size_t, bool>>>& facts) const {
  const auto certificate = certifyInvariant(model_, facts, solverType_);
  if (certificate.outputs.empty()) {
    return "no certificate" +
           (certificate.stopped.empty() ? std::string() : ": " + certificate.stopped);
  }
  write("Proof.lean", LeanText(model_).proof(certificate));
  write("lakefile.toml", lakefile("\"Model\", \"Proof\""));
  std::string text = "proof of " + std::to_string(certificate.outputs.size()) + " of " +
                     std::to_string(model_.outputs.size()) + " outputs, " +
                     std::to_string(certificate.invariant.size()) + " facts";
  if (certificate.outputs.size() != model_.outputs.size()) {
    std::vector<std::string> missing;
    for (size_t i = 0; i < model_.outputs.size(); ++i) {
      if (!std::binary_search(certificate.outputs.begin(), certificate.outputs.end(), i)) {
        missing.push_back(model_.outputs[i]);
      }
    }
    text += "; no certificate for " + join(missing, ", ", "");
  }
  return text;
}

std::string LeanExport::writeCounterexample(
    const std::vector<std::vector<std::pair<size_t, bool>>>& inputs) const {
  ModelTrace trace;
  if (inputs.empty() || !findModelTrace(model_, inputs, solverType_, trace)) {
    return "the counterexample could not be replayed on the exported model";
  }
  write("Counterexample.lean", LeanText(model_).counterexample(trace));
  write("lakefile.toml", lakefile("\"Model\", \"Counterexample\""));
  return "counterexample after " + std::to_string(trace.inputs.size() - 1) + " steps";
}

}  // namespace KEPLER_FORMAL::SEC
