// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "property/PropertyWaveform.h"

#include <algorithm>
#include <cctype>
#include <functional>
#include <map>
#include <sstream>
#include <unordered_map>
#include <utility>

namespace KEPLER_FORMAL::SEC {

namespace {

// Half a clock period. A clock starts low and rises in the middle of each
// period.
constexpr size_t kHalfPeriod = 5;

// Values of formulas in one step. A shared subformula is computed once.
class StepValues {
 public:
  explicit StepValues(const std::unordered_map<size_t, bool>& variables)
      : variables_(variables) {}

  bool of(BoolExpr* root) {
    std::vector<BoolExpr*> pending{root};
    while (!pending.empty()) {
      BoolExpr* node = pending.back();
      if (known_.find(node) != known_.end()) {
        pending.pop_back();
        continue;
      }
      bool value = false;
      if (node->getOp() == Op::VAR) {
        // Variable 1 is the constant true and variable 0 the constant false.
        // Any other variable outside the model is a free input: 0, like the
        // free inputs of a trace.
        const auto variable = variables_.find(node->getId());
        value = node->getId() == 1 ||
                (variable != variables_.end() && variable->second);
      } else {
        const auto left = known_.find(node->getLeft());
        if (left == known_.end()) {
          pending.push_back(node->getLeft());
          continue;
        }
        const bool a = left->second;
        if (node->getOp() == Op::NOT) {
          value = !a;
        } else {
          const auto right = known_.find(node->getRight());
          if (right == known_.end()) {
            pending.push_back(node->getRight());
            continue;
          }
          const bool b = right->second;
          value = node->getOp() == Op::AND   ? (a && b)
                  : node->getOp() == Op::OR ? (a || b)
                                            : (a != b);
        }
      }
      known_.emplace(node, value);
      pending.pop_back();
    }
    return known_.at(root);
  }

 private:
  const std::unordered_map<size_t, bool>& variables_;
  std::unordered_map<const BoolExpr*, bool> known_;
};

// A name as one token of the file: no white space.
std::string token(std::string text) {
  std::replace_if(
      text.begin(), text.end(),
      [](unsigned char character) { return std::isspace(character) != 0; },
      '_');
  return text;
}

// Identifier code of a variable: printable characters, shortest first.
std::string identifierCode(size_t index) {
  std::string code;
  do {
    code += static_cast<char>('!' + index % 94);
    index /= 94;
  } while (index != 0);
  return code;
}

struct Variable {
  // Sampled signals behind the bits, most significant first. None: a clock.
  std::vector<size_t> rows;
  std::string code;
};

struct Scope {
  // The bits of one signal as (bit index, sampled signal). A scalar and a
  // clock have one bit.
  struct Group {
    std::string name;
    bool indexed = false;
    bool clock = false;
    std::vector<std::pair<size_t, size_t>> bits;
  };
  std::vector<Group> groups;
  std::unordered_map<std::string, size_t> groupByName;
  std::map<std::string, Scope> scopes;
};

// Files the signal under its scopes: "u_core.count[2]" is bit 2 of `count`
// in the scope `u_core`. A name that is already there is ignored.
void addSignal(Scope& root, const std::string& name, bool clock, size_t row) {
  size_t end = name.size();
  bool indexed = false;
  size_t bit = 0;
  if (const auto open = name.rfind('[');
      !clock && open != std::string::npos && name.back() == ']' &&
      open + 2 < name.size() && name.size() - open < 12 &&
      std::all_of(name.begin() + static_cast<std::ptrdiff_t>(open) + 1,
                  name.end() - 1, [](unsigned char character) {
                    return std::isdigit(character) != 0;
                  })) {
    indexed = true;
    bit = std::stoul(name.substr(open + 1, name.size() - open - 2));
    end = open;
  }
  Scope* scope = &root;
  size_t begin = 0;
  for (size_t dot = name.find('.'); dot < end; dot = name.find('.', begin)) {
    scope = &scope->scopes[token(name.substr(begin, dot - begin))];
    begin = dot + 1;
  }
  const std::string base = token(name.substr(begin, end - begin));
  // A vector and a scalar of the same name stay apart.
  const auto [group, added] = scope->groupByName.emplace(
      indexed ? base + "[" : base, scope->groups.size());
  if (added) {
    scope->groups.push_back({base, indexed, clock, {}});
  }
  auto& bits = scope->groups[group->second].bits;
  if (std::none_of(bits.begin(), bits.end(),
                   [&](const auto& entry) { return entry.first == bit; })) {
    bits.emplace_back(bit, row);
  }
}

// Writes the declarations of a scope and lists its variables.
void declare(const Scope& scope,
             std::ostream& out,
             std::vector<Variable>& variables) {
  for (const auto& group : scope.groups) {
    auto bits = group.bits;
    std::sort(bits.begin(), bits.end(), std::greater<>());
    // One variable per run of consecutive bits, most significant first.
    for (size_t first = 0; first < bits.size();) {
      size_t last = first;
      while (last + 1 < bits.size() &&
             bits[last + 1].first + 1 == bits[last].first) {
        ++last;
      }
      Variable variable;
      variable.code = identifierCode(variables.size());
      out << "$var wire " << last - first + 1 << " " << variable.code << " "
          << group.name;
      if (group.indexed) {
        out << " [" << bits[first].first;
        if (last != first) {
          out << ":" << bits[last].first;
        }
        out << "]";
      }
      out << " $end\n";
      for (size_t i = first; i <= last && !group.clock; ++i) {
        variable.rows.push_back(bits[i].second);
      }
      variables.push_back(std::move(variable));
      first = last + 1;
    }
  }
  for (const auto& [name, inner] : scope.scopes) {
    out << "$scope module " << name << " $end\n";
    declare(inner, out, variables);
    out << "$upscope $end\n";
  }
}

}  // namespace

size_t waveformSampleTime(size_t step) {
  return kHalfPeriod * (2 * step + 1);
}

std::string buildVcd(const SequentialDesignModel& model,
                     const KInductionResult::CounterexampleWitness& witness,
                     const WaveformRequest& request) {
  // The inputs, by the name the engines report them under.
  std::unordered_map<std::string, size_t> inputByName;
  for (const auto& key : model.environmentInputs) {
    const auto name = model.displayNameByKey.find(key);
    const auto variable = model.inputVarByKey.find(key);
    if (name != model.displayNameByKey.end() &&
        variable != model.inputVarByKey.end()) {
      inputByName.emplace(name->second, variable->second);
    }
  }
  struct StateBit {
    size_t variable = 0;
    BoolExpr* next = nullptr;
  };
  std::vector<StateBit> state;
  std::unordered_map<size_t, bool> values;
  for (const auto& key : model.stateBits) {
    const size_t variable = model.inputVarByKey.at(key);
    state.push_back({variable, model.nextStateExprByStateKey.at(key)});
    const auto initial = model.initialStateValueByKey.find(key);
    values[variable] =
        initial != model.initialStateValueByKey.end() && initial->second;
  }

  // The replay: one step per frame of the trace, up to the reported one.
  const size_t steps = witness.badFrame + 1;
  std::vector<const KInductionResult::FrameInputAssignments*> frames(steps,
                                                                    nullptr);
  for (const auto& frame : witness.inputTrace) {
    if (frame.frame < steps) {
      frames[frame.frame] = &frame;
    }
  }
  std::vector<std::vector<bool>> samples(request.signals.size(),
                                         std::vector<bool>(steps, false));
  bool bad = false;
  for (size_t step = 0; step < steps; ++step) {
    // An input the trace does not name is free: 0.
    for (const auto& [name, variable] : inputByName) {
      values[variable] = false;
    }
    if (frames[step] != nullptr) {
      for (const auto& assignment : frames[step]->assignments) {
        if (const auto input = inputByName.find(assignment.signal);
            input != inputByName.end()) {
          values[input->second] = assignment.value;
        }
      }
    }
    StepValues now(values);
    for (size_t i = 0; i < request.signals.size(); ++i) {
      if (!request.signals[i].clock) {
        samples[i][step] = now.of(request.signals[i].value);
      }
    }
    bad = now.of(request.bad);
    std::vector<bool> next;
    next.reserve(state.size());
    for (const auto& bit : state) {
      next.push_back(now.of(bit.next));
    }
    for (size_t i = 0; i < state.size(); ++i) {
      values[state[i].variable] = next[i];
    }
  }
  if (!bad) {
    return {};
  }

  Scope root;
  bool anyClock = false;
  for (size_t i = 0; i < request.signals.size(); ++i) {
    if (request.signals[i].name.empty()) {
      continue;
    }
    addSignal(root, request.signals[i].name, request.signals[i].clock, i);
    anyClock = anyClock || request.signals[i].clock;
  }
  std::ostringstream out;
  out << "$version kepler-formal $end\n$comment\n";
  for (const auto& line : request.comment) {
    out << "  " << line << "\n";
  }
  out << "  One clock period is one step. A rising clock edge samples the "
         "values shown before it.\n"
      << "  The rising edge at " << waveformSampleTime(witness.badFrame)
      << " ns samples the last step.\n"
      << "$end\n$timescale 1ns $end\n$scope module " << token(request.top)
      << " $end\n";
  std::vector<Variable> variables;
  declare(root, out, variables);
  out << "$upscope $end\n$enddefinitions $end\n";

  const auto bitsOf = [&](const Variable& variable, size_t step) {
    std::string bits;
    for (const size_t row : variable.rows) {
      bits += samples[row][step] ? '1' : '0';
    }
    return bits;
  };
  const auto write = [&](const Variable& variable, const std::string& bits) {
    if (bits.size() == 1) {
      out << bits << variable.code << "\n";
    } else {
      out << "b" << bits << " " << variable.code << "\n";
    }
  };
  const auto writeClocks = [&](char level) {
    for (const auto& variable : variables) {
      if (variable.rows.empty()) {
        out << level << variable.code << "\n";
      }
    }
  };
  out << "#0\n$dumpvars\n";
  writeClocks('0');
  for (const auto& variable : variables) {
    if (!variable.rows.empty()) {
      write(variable, bitsOf(variable, 0));
    }
  }
  out << "$end\n";
  for (size_t step = 0; step < steps; ++step) {
    // The rising edge that samples this step: the registers and the inputs
    // take the values of the next step there.
    out << "#" << waveformSampleTime(step) << "\n";
    writeClocks('1');
    for (const auto& variable : variables) {
      if (step + 1 == steps || variable.rows.empty()) {
        continue;
      }
      if (const auto bits = bitsOf(variable, step + 1);
          bits != bitsOf(variable, step)) {
        write(variable, bits);
      }
    }
    if (anyClock || step + 1 == steps) {
      out << "#" << waveformSampleTime(step) + kHalfPeriod << "\n";
      writeClocks('0');
    }
  }
  return out.str();
}

}  // namespace KEPLER_FORMAL::SEC
