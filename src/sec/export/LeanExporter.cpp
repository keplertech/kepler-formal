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

  // The blocks that the roots read.
  std::set<size_t> blocksOf(const std::vector<NodeId>& roots) const {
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
    return used;
  }

  // The same, each applied once.
  std::string applied(const std::vector<NodeId>& roots) const {
    std::string text;
    for (const size_t k : blocksOf(roots)) {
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
           applied(model_.next) + "  " + nextState() + "\n\n" +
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

  // One lemma, closed by bit-blasting and a checked SAT proof. All definitions
  // are unfolded at once: Lean checks the whole statement again after every
  // unfolding step. For the same reason nothing is substituted before the SAT
  // solver runs.
  static std::string blast(const std::vector<std::string>& names) {
    return "  try delta " + join(names, " ", "") +
           "\n  bv_decide (config := { timeout := 1000000, embeddedConstraintSubst := false "
           "})\n\n";
  }

  // The same for a lemma that reads the logic of the steps.
  std::string blastSteps(std::vector<std::string> names) const {
    for (size_t k = 0; k < blocks_.size(); ++k) {
      names.push_back("g" + std::to_string(k));
    }
    return blast(names);
  }

  // The second run, and that the first one allows all its values. One block of
  // gates at a time: together they take Lean far longer.
  std::string secondRun(const std::vector<bool>& knownStart) const {
    std::vector<std::string> values;
    std::vector<std::string> covered;
    for (size_t i = 0; i < model_.states.size(); ++i) {
      const std::string state = "s" + std::to_string(model_.states[i].node);
      values.push_back(state + " := " + boolean(knownStart[i]));
      covered.push_back("(!t." + state + " || s." + state + ")");
    }
    std::string text =
        "-- A second run of the same model with the same inputs. All its registers\n"
        "-- start with a known value.\nnoncomputable def t0 : St :=\n  { " +
        join(values, ",\n    ", "") + " }\n\n"
        "-- The first run allows every value of the second one.\n"
        "noncomputable def covers (s t : St) : Bool :=\n  " + join(covered, " &&\n  ", "true") +
        "\n\ntheorem covers_start : ∀ s, start s = true → covers s t0 = true := by\n  intro s\n" +
        blast({"start", "covers", "t0"});

    // Per block: its results in both runs are related if what it reads is.
    const auto used = blocksOf(model_.next);
    const auto polarity = statePolarity(model_);
    std::string fields;
    std::string results;
    std::string steps;
    std::string parameters;
    std::string pairs;
    std::string related;
    std::string first;
    std::string second;
    std::string proofs;
    std::string holes;
    std::vector<std::string> names{"covers", "step_of"};
    for (const size_t k : used) {
      const std::string n = std::to_string(k);
      std::vector<std::string> relations;
      for (const NodeId id : blocks_[k].gates) {
        const std::string gate = reference(id);
        // A result that both rises and falls with the registers is read by the
        // outputs only.
        if (read_[id] && polarity[id] != 3) {
          relations.push_back(polarity[id] == 0   ? "(a." + gate + " == b." + gate + ")"
                              : polarity[id] == 1 ? "(!b." + gate + " || a." + gate + ")"
                                                  : "(!a." + gate + " || b." + gate + ")");
        }
      }
      text += "noncomputable def c" + n + " (a b : W" + n + ") : Bool :=\n  " +
              join(relations, " &&\n  ", "true") + "\n\n";
      std::string variables;
      std::string conditions;
      std::string a;
      std::string b;
      std::string known;
      std::vector<std::string> read{"covers", "c" + n, "g" + n};
      for (const size_t other : blocks_[k].needs) {
        const std::string m = std::to_string(other);
        variables += " (a" + m + " b" + m + " : W" + m + ")";
        conditions += " → c" + m + " a" + m + " b" + m + " = true";
        a += " a" + m;
        b += " b" + m;
        known += " h" + m;
        read.push_back("c" + m);
      }
      text += "theorem g" + n + "_covers (s t : St) (i : In)" + variables +
              " : covers s t = true" + conditions + " →\n    c" + n + " (g" + n + " s i" + a +
              ") (g" + n + " t i" + b + ") = true := by\n" + blast(read);
      steps += "  have h" + n + " : c" + n + " (all s i).w" + n + " (all t i).w" + n +
               " = true := g" + n + "_covers s t i";
      for (size_t i = 0; i < blocks_[k].needs.size(); ++i) {
        steps += " _ _";
      }
      steps += " h" + known + "\n";
      fields += "  w" + n + " : W" + n + "\n";
      results += (results.empty() ? "w" : ", w") + n + " := w" + n;
      parameters += " (w" + n + " : W" + n + ")";
      pairs += " (w" + n + " v" + n + " : W" + n + ")";
      related += " → c" + n + " w" + n + " v" + n + " = true";
      first += " w" + n;
      second += " v" + n;
      proofs += " h" + n;
      holes += " _ _";
      names.push_back("c" + n);
    }
    return text + "structure All where\n" + fields +
           "\nnoncomputable def all (s : St) (i : In) : All :=\n" + applied(model_.next) + "  { " +
           results + " }\n\nnoncomputable def step_of (s : St) (i : In)" + parameters +
           " : St :=\n  " + nextState() + "\n\ntheorem step_of_covers (s t : St) (i : In)" + pairs +
           " : covers s t = true" + related + " →\n    covers (step_of s i" + first +
           ") (step_of t i" + second + ") = true := by\n" + blast(names) +
           "theorem covers_step (s t : St) (i : In) (h : covers s t = true) :\n"
           "    covers (step s i) (step t i) = true := by\n" + steps +
           "  exact step_of_covers s t i" + holes + " h" + proofs + "\n\n";
  }

  std::string proof(const InvariantCertificate& certificate) const {
    const bool whole = certificate.outputs.size() == model_.outputs.size();
    const bool assumes = certificate.assumesOutputs;
    const bool second = !certificate.knownStart.empty();
    const size_t window = model_.resetCycles;
    const std::string wrong = whole ? "anyWrong" : "covered";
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
    if (second) {
      text += secondRun(certificate.knownStart);
    }
    text += std::string("-- Holds in every checked step") + (second ? " of the second run" : "") +
            ".\n" + facts("inv", certificate.invariant);
    // The first checked step. What it may assume is about the first run.
    const size_t last = certificate.window.size() - 1;
    const std::string end = "w" + std::to_string(last);
    const bool given = model_.assumesFirstStep && !second;
    std::string atEnd;
    for (size_t k = 0; k <= last; ++k) {
      atEnd += "-- Holds after " + std::to_string(k) + (k == 1 ? " step" : " steps") +
               " from the start.\n" + facts(("w" + std::to_string(k)).c_str(), certificate.window[k]);
    }
    const std::string right = wrong + " (mismatch s i) = false";
    if (assumes) {
      text += atEnd + severalSteps(certificate.lookBack, wrong, end, given);
      text += second ? "-- A wrong output of the first run would be one of the second run.\n"
                       "theorem right : ∀ s t i, covers s t = true → good t i = true →\n"
                       "    resetOff i = true → " + right + " := by\n  intro s t i\n" +
                           blastSteps({"covers", "good", "inv", "resetOff", wrong, "mismatch"})
                     : "theorem right : ∀ s i, good s i = true → " + right +
                           " := by\n  intro s i\n" + blast({"good"});
    } else {
      text += "theorem inv_step : ∀ s i, inv s = true → resetOff i = true →\n"
              "    inv (step s i) = true := by\n  intro s i\n" +
              blastSteps({"inv", "resetOff", "step"}) +
              "theorem right : ∀ s i, inv s = true → resetOff i = true →\n    " + right +
              " := by\n  intro s i\n" + blastSteps({"inv", "resetOff", wrong, "mismatch"}) +
              atEnd + "theorem first_inv : ∀ s i, " + end + " s = true → resetOff i = true →" +
              (given ? " anyWrong (mismatch s i) = false →" : "") +
              " inv s = true := by\n  intro s i\n" +
              (given ? blastSteps({end, "resetOff", "inv", "anyWrong", "mismatch"})
                     : blast({end, "resetOff", "inv"}));
    }

    // From the start through the reset window.
    text += second ? "theorem w0_start : w0 t0 = true := by\n" + blast({"w0", "t0"})
                   : "theorem w0_start : ∀ s, start s = true → w0 s = true := by\n  intro s\n" +
                         blast({"start", "w0"});
    const auto reset = [&](size_t from, size_t to) {
      const std::string a = "w" + std::to_string(from);
      const std::string b = "w" + std::to_string(to);
      return "theorem " + a + "_step : ∀ s i, " + a + " s = true → resetOn i = true → " + b +
             " (step s i) = true := by\n  intro s i\n" + blastSteps({a, b, "resetOn", "step"});
    };
    for (size_t k = 0; k < last; ++k) {
      text += reset(k, k + 1);
    }
    if (last < window) {
      text += reset(last, last);
    }
    const std::string w = std::to_string(window);
    const std::string from = second ? "t0" : "s";
    const std::string run = "run " + from + " ins ";
    text += std::string("theorem window_end ") + (second ? "" : "(s : St) ") + "(ins : Nat → In)" +
            (second ? "" : " (hs : start s = true)") + "\n    (hi : Inputs ins) : " + end + " (" +
            run + w + ") = true := by\n  have h0 : w0 (" + run + "0) = true := w0_start" +
            (second ? "" : " s hs") + "\n";
    for (size_t k = 0; k < last; ++k) {
      const std::string a = std::to_string(k);
      const std::string b = std::to_string(k + 1);
      text += "  have h" + b + " : w" + b + " (" + run + b + ") = true := w" + a + "_step _ _ h" + a +
              " (hi.1 " + a + " (by decide))\n";
    }
    const std::string l = std::to_string(last);
    if (last < window) {
      text += "  have more : ∀ k, " + l + " + k ≤ " + w + " → " + end + " (" + run + "(" + l +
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
            " := by\n  intro s ins hs hi" + (model_.assumesFirstStep ? " seen" : "") + "\n"
            "  have hw := window_end" + (second ? "" : " s") + " ins" + (second ? "" : " hs") +
            " hi\n  have off : ∀ k, resetOff (ins (" + w +
            " + k)) = true := fun k => hi.2 _ (Nat.le_add_right _ _)\n";
    const std::string at = "(" + run + "(" + w + " + k))";
    if (assumes) {
      text += inEveryStep(certificate.lookBack, run, w, seen);
    } else {
      text += "  have all : ∀ k, inv " + at + " = true := by\n    intro k\n    induction k with\n"
              "    | zero => exact first_inv _ _ hw (off 0)" + seen + "\n"
              "    | succ k ih => exact inv_step _ _ ih (off k)\n";
    }
    if (second) {
      text += "  have both : ∀ n, covers (run s ins n) (run t0 ins n) = true := by\n"
              "    intro n\n    induction n with\n    | zero => exact covers_start s hs\n"
              "    | succ n ih => exact covers_step _ _ _ ih\n";
    }
    text += "  intro n hn\n  obtain ⟨k, rfl⟩ : ∃ k, n = " + w + " + k := ⟨n - " + w +
            ", by omega⟩\n" +
            (second    ? "  exact right _ _ _ (both _) (all k) (off k)\n\n"
             : assumes ? "  exact right _ _ (all k)\n\n"
                       : "  exact right _ _ (all k) (off k)\n\n");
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
  // A checked step and the ones before it. Every step has its own state name:
  // Lean gets lost in nested steps.
  std::string severalSteps(size_t lookBack, const std::string& wrong, const std::string& end,
                           bool given) const {
    std::vector<std::string> next;
    for (size_t i = 0; i < model_.states.size(); ++i) {
      next.push_back("(u.s" + std::to_string(model_.states[i].node) + " == " +
                     handedOn(model_.next[i]) + ")");
    }
    std::string text =
        "noncomputable def good (s : St) (i : In) : Bool :=\n  inv s && !(" + wrong +
        " (mismatch s i))\n\n-- u is the state one step after s.\n"
        "noncomputable def follows (s : St) (i : In) (u : St) : Bool :=\n" +
        applied(model_.next) + "  " + join(next, " &&\n  ", "true") +
        "\n\ntheorem next_step : ∀ s i, follows s i (step s i) = true := by\n  intro s i\n" +
        blast({"follows", "step"});
    const auto lemma = [&](const std::string& name, size_t steps, const std::string& before,
                           bool goodBefore) {
      std::string variables;
      std::string conditions;
      std::string earlier;
      for (size_t k = 0; k <= steps; ++k) {
        const std::string n = std::to_string(k);
        variables += " s" + n + " i" + n;
        conditions += "resetOff i" + n + " = true → ";
        if (k < steps) {
          earlier += "follows s" + n + " i" + n + " s" + std::to_string(k + 1) + " = true → ";
          if (goodBefore) {
            earlier += "good s" + n + " i" + n + " = true → ";
          }
        }
      }
      const std::string n = std::to_string(steps);
      return "theorem " + name + " : ∀" + variables + ", " + before + conditions + "\n    " +
             earlier + "good s" + n + " i" + n + " = true := by\n  intro" + variables + "\n" +
             blastSteps({end, "good", "follows", "inv", "resetOff", wrong, "anyWrong", "mismatch"});
    };
    const std::string first =
        end + " s0 = true → " + (given ? "anyWrong (mismatch s0 i0) = false → " : "");
    for (size_t k = 0; k < lookBack; ++k) {
      text += lemma("first" + std::to_string(k), k, first, false);
    }
    return text + lemma("later", lookBack, "", true);
  }

  // Uses these lemmas in all checked steps of a run.
  static std::string inEveryStep(size_t lookBack, const std::string& run, const std::string& window,
                                 const std::string& seen) {
    const auto at = [&](const std::string& k) { return "(" + window + " + " + k + ")"; };
    const auto step = [](const std::string& base, size_t k) {
      return base.empty() ? std::to_string(k)
             : k == 0     ? base
                          : "(" + base + " + " + std::to_string(k) + ")";
    };
    std::string text = "  have onward : ∀ k, follows (" + run + at("k") + ") (ins " + at("k") +
                       ")\n      (" + run + at("(k + 1)") +
                       ") = true := fun k => next_step _ _\n"
                       "  have all : ∀ k, good (" + run + at("k") + ") (ins " + at("k") +
                       ") = true := by\n    intro k\n"
                       "    induction k using Nat.strongRecOn with\n    | ind k ih =>\n"
                       "      match k, ih with\n";
    for (size_t steps = 0; steps <= lookBack; ++steps) {
      const bool later = steps == lookBack;
      const std::string base = later ? "k" : "";
      text += later ? "      | k + " + std::to_string(steps) + ", ih => exact later"
                    : "      | " + std::to_string(steps) + ", _ => exact first" + std::to_string(steps);
      for (size_t k = 0; k <= steps; ++k) {
        text += " _ _";
      }
      text += later ? "" : " hw" + seen;
      for (size_t k = 0; k <= steps; ++k) {
        text += " (off " + step(base, k) + ")";
      }
      for (size_t k = 0; k < steps; ++k) {
        text += " (onward " + step(base, k) + ")";
        text += later ? " (ih " + step(base, k) + " (by omega))" : "";
      }
      text += "\n";
    }
    return text;
  }

  std::string nextState() const {
    std::vector<std::string> values;
    for (size_t i = 0; i < model_.states.size(); ++i) {
      values.push_back("s" + std::to_string(model_.states[i].node) + " := " +
                       handedOn(model_.next[i]));
    }
    return "{ " + join(values, ",\n    ", "") + " }";
  }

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
