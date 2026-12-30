// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include <cctype>
#include <gtest/gtest.h>

#include <unistd.h>

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <optional>
#include <random>
#include <regex>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include "BoolExpr.h"
#include "BoolExprCache.h"
#include "DNL.h"
#include "NLDB.h"
#include "NLLibrary.h"
#include "NLUniverse.h"
#include "SNLDesign.h"
#include "SNLInstance.h"
#include "SNLSVConstructor.h"
#include "SNLUtils.h"
#include "Tree2BoolExpr.h"
#include "property/PropertyCheckStrategy.h"
#include "property/PropertyExpression.h"
#include "property/PropertyWaveform.h"
#include "property/SvaPropertyTranslator.h"

using namespace KEPLER_FORMAL;
using namespace KEPLER_FORMAL::SEC;
using namespace naja::NL;

namespace {

constexpr size_t kLeafVarBase = 100;
constexpr size_t kMonitorVarBase = 1000;

std::vector<BoolExpr*> makeLeaves(size_t count) {
  std::vector<BoolExpr*> leaves;
  for (size_t i = 0; i < count; ++i) {
    leaves.push_back(BoolExpr::Var(kLeafVarBase + i));
  }
  return leaves;
}

CompiledProperty compile(const std::string& expression, size_t leafCount,
                         bool cover = false) {
  size_t nextVar = kMonitorVarBase;
  PropertyCompiler compiler(makeLeaves(leafCount),
                            [&nextVar]() { return nextVar++; });
  const auto term = parsePropertyTerm(expression);
  return cover ? compiler.compileCover(term) : compiler.compileViolation(term);
}

// Runs a compiled monitor on leaf waveforms such as {"1100", "0110"}: one
// string per leaf, one character per step. Returns the signal of every step.
// The free variables of the monitor are 0.
std::string simulate(const CompiledProperty& compiled,
                     const std::vector<std::string>& waves) {
  std::unordered_map<size_t, bool> state;
  for (const auto& bit : compiled.monitor) {
    state[bit.var] = false;
  }
  std::string signal;
  const size_t steps = waves.empty() ? 0 : waves.front().size();
  for (size_t step = 0; step < steps; ++step) {
    auto env = state;
    for (size_t leaf = 0; leaf < waves.size(); ++leaf) {
      env[kLeafVarBase + leaf] = waves[leaf][step] == '1';
    }
    for (const size_t choice : compiled.choices) {
      env[choice] = false;
    }
    signal += compiled.signal->evaluate(env) ? '1' : '0';
    std::unordered_map<size_t, bool> next;
    for (const auto& bit : compiled.monitor) {
      next[bit.var] = bit.next->evaluate(env);
    }
    state = std::move(next);
  }
  return signal;
}

std::string violations(const std::string& expression,
                       const std::vector<std::string>& waves) {
  const auto compiled = compile(expression, waves.size());
  EXPECT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  return compiled.supported() ? simulate(compiled, waves) : std::string();
}

std::string unsupportedReason(const std::string& expression, size_t leafCount,
                              bool cover = false) {
  return compile(expression, leafCount, cover).unsupportedReason;
}

// Whether the liveness part of a property is violated on the trace that the
// leaf waveforms give when the steps from `loop` on repeat for ever: for
// some values of the free variables of its monitor, an obligation is
// triggered in a step and then never met.
bool failsByWaiting(const std::string& expression,
                    const std::vector<std::string>& waves, size_t loop,
                    bool cover = false) {
  const auto compiled = compile(expression, waves.size(), cover);
  EXPECT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  if (!compiled.supported()) {
    return false;
  }
  const size_t steps = waves.front().size();
  const size_t bits = compiled.monitor.size();
  // A step of the trace and the monitor bits before it.
  using Node = std::pair<size_t, std::vector<bool>>;
  struct Edge {
    Node to;
    bool triggers = false;
    bool met = false;
    bool stays = false;
  };
  const auto edgesOf = [&](const Node& node, const PropertyObligation& obligation) {
    std::vector<Edge> edges;
    for (size_t chosen = 0; chosen < (size_t{1} << compiled.choices.size()); ++chosen) {
      std::unordered_map<size_t, bool> env;
      for (size_t bit = 0; bit < bits; ++bit) {
        env[compiled.monitor[bit].var] = node.second[bit];
      }
      for (size_t leaf = 0; leaf < waves.size(); ++leaf) {
        env[kLeafVarBase + leaf] = waves[leaf][node.first] == '1';
      }
      for (size_t choice = 0; choice < compiled.choices.size(); ++choice) {
        env[compiled.choices[choice]] = ((chosen >> choice) & 1) != 0;
      }
      Edge edge;
      edge.to.first = node.first + 1 == steps ? loop : node.first + 1;
      for (const auto& bit : compiled.monitor) {
        edge.to.second.push_back(bit.next->evaluate(env));
      }
      edge.triggers = obligation.trigger->evaluate(env);
      edge.met = obligation.target->evaluate(env);
      edge.stays = obligation.stay != nullptr && obligation.stay->evaluate(env);
      edges.push_back(std::move(edge));
    }
    return edges;
  };
  for (const auto& obligation : compiled.obligations) {
    // The nodes that the trace reaches, and those where the obligation is
    // triggered and not met yet.
    std::set<Node> reached{{0, std::vector<bool>(bits, false)}};
    std::vector<Node> todo(reached.begin(), reached.end());
    std::set<Node> owing;
    std::vector<Node> owingTodo;
    while (!todo.empty()) {
      const Node node = todo.back();
      todo.pop_back();
      for (const auto& edge : edgesOf(node, obligation)) {
        if (edge.triggers && !edge.met && owing.insert(edge.to).second) {
          owingTodo.push_back(edge.to);
        }
        if (reached.insert(edge.to).second) {
          todo.push_back(edge.to);
        }
      }
    }
    std::map<Node, std::vector<Edge>> unmet;
    while (!owingTodo.empty()) {
      const Node node = owingTodo.back();
      owingTodo.pop_back();
      for (const auto& edge : edgesOf(node, obligation)) {
        if (edge.met) {
          continue;
        }
        unmet[node].push_back(edge);
        if (owing.insert(edge.to).second) {
          owingTodo.push_back(edge.to);
        }
      }
    }
    // Left unmet for ever: a round through such nodes with a step where what
    // may stay instead does not.
    for (const auto& [from, edges] : unmet) {
      for (const auto& edge : edges) {
        if (edge.stays) {
          continue;
        }
        std::set<Node> seen{edge.to};
        std::vector<Node> round{edge.to};
        while (!round.empty()) {
          const Node node = round.back();
          round.pop_back();
          if (node == from) {
            return true;
          }
          for (const auto& next : unmet[node]) {
            if (seen.insert(next.to).second) {
              round.push_back(next.to);
            }
          }
        }
      }
    }
  }
  return false;
}

// The same for a property on a clock that may stop: each step of the trace
// is a tick of that clock, followed by a step without a tick that shows the
// same values. A property on that clock reads its ticks only (IEEE
// 1800-2017, Annex F.5.1), so the answer is the one of the trace itself.
bool failsByWaitingAtTicks(const std::string& expression,
                           std::vector<std::string> waves, size_t loop,
                           bool cover = false) {
  std::string ticks;
  for (auto& wave : waves) {
    std::string wide;
    for (const char value : wave) {
      wide.append(2, value);
    }
    wave = std::move(wide);
  }
  for (size_t step = 0; step < waves.front().size(); step += 2) {
    ticks += "10";
  }
  const std::string gate = "(leaf " + std::to_string(waves.size()) + ")";
  waves.push_back(ticks);
  return failsByWaiting("(clock_iff " + gate + " " + expression + ")", waves, 2 * loop,
                        cover);
}

// Reference for `a |-> eventually [low:high] s`: every attempt fails in the
// first step where no match of s that begins in its range is possible any
// more. `needs` is what a match needs in each of its steps, as waveforms.
std::string firstStepsWithoutAMatch(const std::string& starts,
                                    const std::vector<std::string>& needs,
                                    size_t low, size_t high) {
  const size_t last = needs.size() - 1;
  std::string result(starts.size(), '0');
  for (size_t start = 0; start < starts.size(); ++start) {
    if (starts[start] != '1') {
      continue;
    }
    for (size_t now = start + high; now < starts.size() && now <= start + high + last;
         ++now) {
      bool possible = false;
      for (size_t first = start + low; first <= start + high; ++first) {
        bool alive = true;
        for (size_t step = 0; step <= last && first + step <= now; ++step) {
          alive = alive && needs[step][first + step] == '1';
        }
        possible = possible || alive;
      }
      if (!possible) {
        result[now] = '1';
        break;
      }
    }
  }
  return result;
}

// Reference for `a |-> s`, for a sequence s given as its matches: each one is
// what it needs in each of its steps, as waveforms. An attempt fails in the
// first step where no match is possible any more, unless one has ended by
// then.
std::string firstStepsWithoutAnyMatch(
    const std::string& starts,
    const std::vector<std::vector<std::string>>& matches) {
  std::string result(starts.size(), '0');
  for (size_t start = 0; start < starts.size(); ++start) {
    if (starts[start] != '1') {
      continue;
    }
    for (size_t now = start; now < starts.size(); ++now) {
      bool possible = false;
      bool ended = false;
      for (const auto& needs : matches) {
        bool alive = true;
        for (size_t step = 0; step < needs.size() && start + step <= now; ++step) {
          alive = alive && needs[step][start + step] == '1';
        }
        possible = possible || alive;
        ended = ended || (alive && start + needs.size() <= now + 1);
      }
      if (!possible) {
        result[now] = '1';
      }
      if (!possible || ended) {
        break;
      }
    }
  }
  return result;
}

// A step of a match as a waveform: 1 where every leaf that the step names
// holds, or does not hold when the letter is a capital. `-` names no leaf.
std::string stepWave(const std::vector<std::string>& waves, const std::string& leaves) {
  std::string result(waves[0].size(), '1');
  for (const char name : leaves) {
    if (name == '-') {
      continue;
    }
    const bool negated = name < 'a';
    const auto& values = waves[static_cast<size_t>((negated ? name + 32 : name) - 'a')];
    for (size_t i = 0; i < result.size(); ++i) {
      if ((values[i] == '1') == negated) {
        result[i] = '0';
      }
    }
  }
  return result;
}

// One part of a sequence whose matches have no upper bound on their length:
// the steps of one round, each as the leaves it needs, taken `low` times, or
// `low` times or more when the part is open.
struct Rounds {
  std::vector<std::string> steps;
  size_t low = 1;
  bool open = false;
};

// The matches of the parts in a row that are `limit` steps long at most.
std::vector<std::vector<std::string>> matchesOf(const std::vector<Rounds>& parts,
                                                size_t limit) {
  std::vector<std::vector<std::string>> result;
  std::vector<std::string> match;
  const std::function<void(size_t)> extend = [&](size_t index) {
    if (index == parts.size()) {
      result.push_back(match);
      return;
    }
    const auto& part = parts[index];
    const size_t before = match.size();
    for (size_t round = 0; match.size() <= limit; ++round) {
      if (round >= part.low) {
        extend(index + 1);
        if (!part.open) {
          break;
        }
      }
      match.insert(match.end(), part.steps.begin(), part.steps.end());
    }
    match.resize(before);
  };
  extend(0);
  return result;
}

// Expects the two terms to be violated in the same steps, on pseudo-random
// waves of four leaves. A fifth leaf is 1 in every step.
void expectSameViolations(const std::string& form, const std::string& expansion) {
  unsigned seed = 24680u;
  for (int round = 0; round < 200; ++round) {
    std::vector<std::string> waves(5, std::string(14, '1'));
    for (size_t leaf = 0; leaf < 4; ++leaf) {
      for (auto& value : waves[leaf]) {
        seed = seed * 1664525u + 1013904223u;
        value = ((seed >> 16) & 1u) != 0 ? '1' : '0';
      }
    }
    ASSERT_EQ(violations(expansion, waves), violations(form, waves))
        << form << " on " << waves[0] << " " << waves[1] << " " << waves[2] << " "
        << waves[3];
  }
}

// The same for one attempt, which begins in the one step where leaf 3 is 1:
// the two forms fail in the same step, or both do not fail. A monitor that
// follows each attempt apart from the others is silent once the attempt has
// failed, and one whose attempts share their bits may signal again.
void expectSameFailure(const std::string& form, const std::string& expansion) {
  unsigned seed = 13579u;
  for (int round = 0; round < 200; ++round) {
    std::vector<std::string> waves(5, std::string(14, '1'));
    for (size_t leaf = 0; leaf < 3; ++leaf) {
      for (auto& value : waves[leaf]) {
        seed = seed * 1664525u + 1013904223u;
        value = ((seed >> 16) & 1u) != 0 ? '1' : '0';
      }
    }
    waves[3] = std::string(14, '0');
    waves[3][static_cast<size_t>(round) % 7] = '1';
    const auto first = [&](const std::string& term) {
      const std::string signal = violations(term, waves);
      return signal.substr(0, std::min(signal.size(), signal.find('1') + 1));
    };
    ASSERT_EQ(first(expansion), first(form))
        << form << " on " << waves[0] << " " << waves[1] << " " << waves[2] << " "
        << waves[3];
  }
}

struct Outcome {
  PropertyStatus status = PropertyStatus::Unsupported;
  size_t bound = 0;
  std::string detail;
  std::string waveform;
  std::string testbench;
  std::optional<bool> vacuous;
};

// A waveform file: the declared signals, with their scopes, and their value
// changes.
struct Dump {
  std::set<std::string> names;
  std::map<std::string, std::vector<std::pair<size_t, std::string>>> changes;
  size_t end = 0;

  // The value a clock edge at `time` samples: the last change before it.
  std::string before(const std::string& name, size_t time) const {
    std::string value = "?";
    if (const auto found = changes.find(name); found != changes.end()) {
      for (const auto& [at, bits] : found->second) {
        if (at < time) {
          value = bits;
        }
      }
    }
    return value;
  }
};

Dump readVcd(const std::string& text) {
  Dump dump;
  std::map<std::string, std::string> nameByCode;
  std::vector<std::string> scopes;
  std::istringstream lines(text);
  std::string line;
  size_t time = 0;
  bool comment = false;
  while (std::getline(lines, line)) {
    std::istringstream words(line);
    std::string word;
    words >> word;
    if (comment || word == "$comment") {
      comment = word != "$end";
    } else if (word == "$scope") {
      words >> word >> word;
      scopes.push_back(word);
    } else if (word == "$upscope") {
      scopes.pop_back();
    } else if (word == "$var") {
      std::string code;
      std::string name;
      words >> word >> word >> code >> word;
      for (const auto& scope : scopes) {
        name += scope + ".";
      }
      name += word;
      while (words >> word && word != "$end") {
        name += " " + word;
      }
      nameByCode[code] = name;
      dump.names.insert(name);
    } else if (word[0] == '#') {
      time = std::stoul(word.substr(1));
      dump.end = time;
    } else if (word[0] == 'b') {
      std::string code;
      words >> code;
      dump.changes[nameByCode.at(code)].emplace_back(time, word.substr(1));
    } else if (word[0] == '0' || word[0] == '1' || word[0] == 'x') {
      dump.changes[nameByCode.at(word.substr(1))].emplace_back(time,
                                                              word.substr(0, 1));
    }
  }
  return dump;
}

using Expected = std::map<std::string, PropertyStatus>;

constexpr PropertyStatus kProved = PropertyStatus::Proved;
constexpr PropertyStatus kFailed = PropertyStatus::Failed;
constexpr PropertyStatus kCovered = PropertyStatus::Covered;
constexpr PropertyStatus kUnreachable = PropertyStatus::Unreachable;
constexpr PropertyStatus kAssumed = PropertyStatus::Assumed;
constexpr PropertyStatus kUnsupported = PropertyStatus::Unsupported;

SecResetSpec resetBy(const std::string& port, bool activeValue, size_t cycles) {
  SecResetSpec spec;
  spec.cycles = cycles;
  spec.ports.push_back({port, activeValue});
  return spec;
}

const char* kCounter = R"sv(
// Saturating counter with properties of each supported kind.
module top(input logic clk, input logic rst, input logic en, output logic [2:0] cnt);
  always_ff @(posedge clk) begin
    if (rst) cnt <= 3'd0;
    else if (en && cnt != 3'd5) cnt <= cnt + 3'd1;
  end

  // True invariant.
  a_range: assert property (@(posedge clk) disable iff (rst) cnt <= 3'd5);
  // False invariant: the counter reaches 5.
  a_range_bad: assert property (@(posedge clk) disable iff (rst) cnt <= 3'd4);
  // True same-cycle implication.
  a_impl: assert property (@(posedge clk) disable iff (rst) (cnt == 3'd5) |-> (cnt != 3'd0));
  // True next-cycle implication.
  a_next: assert property (@(posedge clk) disable iff (rst) en |=> cnt != 3'd0);
  // False next-cycle implication.
  a_next_bad: assert property (@(posedge clk) disable iff (rst) en |=> cnt == 3'd1);
  // Reachable cover.
  c_limit: cover property (@(posedge clk) disable iff (rst) cnt == 3'd5);
  // Unreachable cover.
  c_never: cover property (@(posedge clk) disable iff (rst) cnt == 3'd7);
endmodule
)sv";

const char* kStages = R"sv(
// Two registers in instances of one module; each may take the value 1.
module stage(input logic clk, input logic rst, input logic d, output logic q);
  always_ff @(posedge clk) q <= rst ? 1'b0 : d;
  a_low_bad: assert property (@(posedge clk) disable iff (rst) !q);
endmodule

module top(input logic clk, input logic rst, input logic [1:0] in, output logic [1:0] out);
  stage u_a(.clk, .rst, .d(in[0]), .q(out[0]));
  stage u_b(.clk, .rst, .d(in[1]), .q(out[1]));
endmodule
)sv";

const char* kWords = R"sv(
// Four words written by address. A read of a written word may give 5.
module top(input logic clk, input logic rst, input logic we, input logic [1:0] wa,
           input logic [1:0] ra, input logic [3:0] wd, output logic [3:0] rd);
  logic [3:0] words [0:3];
  logic [3:0] written;
  always_ff @(posedge clk) begin
    if (rst) written <= 4'd0;
    else if (we) begin
      words[wa] <= wd;
      written[wa] <= 1'b1;
    end
  end
  assign rd = words[ra];
  a_five_bad: assert property (@(posedge clk) disable iff (rst) written[ra] |-> rd != 4'd5);
endmodule
)sv";

const char* kHandshake = R"sv(
// A request starts a transaction that is busy for two cycles, then pulses done.
module top(input logic clk, input logic rst_n, input logic req,
           output logic busy, output logic done);
  logic [1:0] state;  // 0 idle, 1 and 2 busy, 3 done
  always_ff @(posedge clk) begin
    if (!rst_n) state <= 2'd0;
    else case (state)
      2'd0: if (req) state <= 2'd1;
      2'd1: state <= 2'd2;
      2'd2: state <= 2'd3;
      2'd3: state <= 2'd0;
    endcase
  end
  assign busy = (state == 2'd1) || (state == 2'd2);
  assign done = (state == 2'd3);
  wire start = (state == 2'd0) && req;

  default clocking cb @(posedge clk); endclocking
  default disable iff (!rst_n);

  a_seq:        assert property (start |=> busy ##1 busy ##1 done);          // true
  a_rep:        assert property (start |=> busy[*2] ##1 done);               // true
  a_window:     assert property (start |-> ##[1:3] done);                    // true
  a_window_bad: assert property (start |-> ##[1:2] done);                    // false
  a_until:      assert property ((state == 2'd1) |-> busy until done);       // true
  a_until_bad:  assert property ((state == 2'd1) |-> (state == 2'd1) until done); // false
  a_pulse:      assert property (done |=> !done);                            // true
  a_never:      assert property (not (busy && done));                        // true
  a_ante_seq:   assert property (busy ##1 busy |=> done);                    // true
  a_ante_bad:   assert property (busy ##1 busy |=> busy);                    // false
  a_nexttime:   assert property (start |-> nexttime busy);                   // true
  a_goto:       assert property (start ##1 done[->1] |=> (state == 2'd0));   // true
  c_txn:        cover property (start ##1 busy ##1 busy ##1 done);           // covered
  c_double:     cover property (done ##1 done);                              // unreachable
  a_live:       assert property (req |-> s_eventually done);                 // true (liveness)
  a_rose:       assert property ($rose(busy) |-> ##2 done);                  // true (sampled value)
endmodule
)sv";

const char* kLiveness = R"sv(
// A divider that never stops, and a job that advances only while its
// environment does not hold it.
module top(input logic clk, input logic rst, input logic go, input logic hold,
           output logic tick, output logic done);
  logic [1:0] div;
  logic [1:0] left;
  logic busy;
  always_ff @(posedge clk) begin
    if (rst) begin
      div <= 2'd0;
      left <= 2'd0;
      busy <= 1'b0;
    end else begin
      div <= div + 2'd1;
      if (!busy) begin
        if (go) begin
          busy <= 1'b1;
          left <= 2'd2;
        end
      end else if (!hold) begin
        if (left == 2'd0) busy <= 1'b0;
        else left <= left - 2'd1;
      end
    end
  end
  assign tick = (div == 2'd3);
  assign done = busy && !hold && (left == 2'd0);

  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);

  l_tick:       assert property (s_eventually tick);                 // true: the divider never stops
  l_tick_after: assert property (go |=> s_eventually tick);          // true
  l_seq:        assert property (go ##1 !go |-> s_eventually tick);  // true, sequence on the left
  l_go_bad:     assert property (s_eventually go);                   // false: go may stay low
  l_both_bad:   assert property (go |-> s_eventually (tick && go));  // false: go may drop for good
  m_release:    assume property (hold |-> s_eventually !hold);       // a hold is always released
  l_done:       assert property (go |-> s_eventually done);          // true only under m_release
  l_idle:       assert property (busy |-> s_eventually !busy);       // true only under m_release
  l_disable:    assert property (disable iff (rst || hold) busy |-> s_eventually !busy);  // true: a hold drops the attempt
  a_left:       assert property (left <= 2'd2);                      // safety, true
  a_done_bad:   assert property (!done);                             // safety, false
endmodule
)sv";

const char* kLivenessBesideACounter = R"sv(
// A lamp that a button turns on and off, next to a counter of elapsed time
// that no property of the lamp depends on and that never repeats soon.
module top(input logic clk, input logic rst, input logic press, input logic dim,
           output logic lit, output logic [23:0] elapsed);
  always_ff @(posedge clk) begin
    if (rst) begin
      lit <= 1'b0;
      elapsed <= 24'd0;
    end else begin
      elapsed <= elapsed + 24'd1;
      if (press) lit <= !lit;
      else if (dim) lit <= 1'b0;
    end
  end

  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);

  b_off_bad:  assert property (lit |-> s_eventually !lit);                  // false: nobody has to press
  b_late_bad: assert property (s_eventually (elapsed[1:0] == 2'd3 && lit)); // false, reads two bits of the counter
  b_dimmed:   assert property (dim && !press |=> s_eventually !lit);        // true
  b_count:    assert property (s_eventually elapsed[2]);                    // true, reads the low bits of the counter
endmodule
)sv";

const char* kLivenessForms = R"sv(
module top(input logic clk, input logic rst, input logic a, output logic q);
  always_ff @(posedge clk) q <= rst ? 1'b0 : a;
  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);
  m_next:  assume property (a |=> s_eventually !a);        // liveness assumption behind a delay
  m_from:  assume property (s_eventually [2:$] !a);        // the same delay, written as a range
  l_seq:   assert property (a |-> s_eventually (q ##1 q)); // false: q need not hold twice in a row
  l_vary:  assert property (a |-> s_eventually (q ##[1:2] q)); // false too: the same with a choice of matches
  m_until: assume property (q |-> q s_until !a);           // liveness assumption with a monitor
  l_q:     assert property (a |=> s_eventually q);         // true
  l_drop:  assert property (a |=> s_eventually !q);        // true with the assumptions only
endmodule
)sv";

const char* kLivenessTogether = R"sv(
// on sets with go and clears with stop when go is low.
module top(input logic clk, input logic rst, input logic go, input logic stop,
           output logic on);
  always_ff @(posedge clk) on <= rst ? 1'b0 : (go ? 1'b1 : (stop ? 1'b0 : on));
  global clocking gc @(posedge clk); endclocking
  default clocking cb @(posedge clk); endclocking

  // Two assumptions in forms that need a monitor, without a disable
  // condition, and one that the liveness check takes as it is.
  m_pause:    assume property (go |=> s_eventually !go);
  m_release:  assume property (on |-> on s_until (stop && !go));
  m_some:     assume property (s_eventually stop);
  t_off:      assert property (disable iff (rst) on |-> s_eventually !on);                // true with m_release
  t_off_late: assert property (disable iff (rst) on |-> s_eventually !$future_gclk(on)); // true too, read one step late
  t_stop:     assert property (disable iff (rst) s_eventually (stop || on));              // true with m_some
  t_go_bad:   assert property (disable iff (rst) s_eventually go);                        // false: go need not come
  t_stay_bad: assert property (disable iff (rst) on |-> s_eventually always !on);         // false: go may come again
  t_late_bad: assert property (disable iff (rst) s_eventually $future_gclk(on));          // false
  c_off:      cover property (disable iff (rst) on ##1 !on);                              // covered
endmodule
)sv";

const char* kLivenessTooWide = R"sv(
module top(input logic clk, input logic rst, input logic a, input logic b, output logic q);
  always_ff @(posedge clk) q <= rst ? 1'b0 : a;
  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);
  m_wide: assume property (a |-> ##[1:30] b ##[1:30] 1'b1 |-> s_eventually !a);
  w_drop: assert property (a |=> s_eventually !q);
endmodule
)sv";

const char* kLivenessGatedAssumption = R"sv(
module top(input logic clk, input logic rst, input logic a, input logic en, output logic q);
  always_ff @(posedge clk) q <= rst ? 1'b0 : a;
  default disable iff (rst);
  m_gated:       assume property (@(posedge clk iff en) a |=> s_eventually !a);
  m_gated_plain: assume property (@(posedge clk iff en) a |-> s_eventually !a);
  g_drop_bad:    assert property (@(posedge clk) a |=> s_eventually !q); // false: en may stay low
  // The falling edge of a clock that only properties read: what is read
  // there is the value before the edge.
  g_fall:        assert property (@(negedge en) s_eventually en);
  g_fall_bad:    assert property (@(negedge en) s_eventually q);  // false: a may stay low
  g_rise_bad:    assert property (@(posedge en) s_eventually en); // false: low before a rising edge
  // The falling edge of the design clock, in a property that is read one
  // step late for another clock of it.
  x_late:        assert property (@(negedge clk) a |=> @(posedge q) s_eventually a);
endmodule
)sv";

const char* kLivenessTwoClocks = R"sv(
module top(input logic clk, input logic clk2, input logic rst, input logic a,
           output logic q, output logic p);
  always_ff @(posedge clk) q <= rst ? 1'b0 : a;
  always_ff @(posedge clk2) p <= rst ? 1'b0 : q;
  default disable iff (rst);
  m_two:   assume property (@(posedge clk) a |=> s_eventually !a);
  m_plain: assume property (@(posedge clk) s_eventually !a);
  k_drop:  assert property (@(posedge clk) s_eventually !q); // true with m_plain
  // On the falling edge of a clock of the design.
  k_fall:     assert property (@(negedge clk) s_eventually !q); // true with m_plain
  k_fall_bad: assert property (@(negedge clk) s_eventually q);  // false: a may stay low
  k_stay:     cover property (@(negedge clk) always q);         // unreachable with m_plain
endmodule
)sv";

// Liveness assumptions of other forms than the two that the liveness check
// takes as they are, each alone: one on a clock of a design with two clocks,
// one on a clock with a condition. q follows a on clk, and p follows b on
// clk2.
const char* kLivenessAssumptionsOnTheirClocks = R"sv(
module top(input logic clk, input logic clk2, input logic rst, input logic a,
           input logic b, input logic en, output logic q, output logic p);
  always_ff @(posedge clk) q <= rst ? 1'b0 : a;
  always_ff @(posedge clk2) p <= rst ? 1'b0 : b;
  default disable iff (rst);
  m_next:     assume property (@(posedge clk) a |=> s_eventually !a);
  m_gated:    assume property (@(posedge clk2 iff en) b |=> s_eventually !b);
  o_drop:     assert property (@(posedge clk) q |=> s_eventually !q);      // true with m_next
  o_gated:    assert property (@(posedge clk2 iff en) b ##1 b |-> s_eventually !b); // true with m_gated
  o_fall:     assert property (@(negedge clk) q |=> s_eventually !q);      // true with m_next
  o_bad:      assert property (@(posedge clk) s_eventually q);             // false: a may stay low
  o_stop_bad: assert property (@(posedge clk2) p |=> s_eventually !p);     // false: en may stay low
endmodule
)sv";

const char* kStrongForms = R"sv(
// A go starts a run of five steps: t counts 0 to 4. A hold freezes the run.
module top(input logic clk, input logic rst, input logic go, input logic hold,
           output logic run, output logic [2:0] t);
  always_ff @(posedge clk) begin
    if (rst) begin
      run <= 1'b0;
      t <= 3'd0;
    end else if (!run) begin
      if (go) begin
        run <= 1'b1;
        t <= 3'd0;
      end
    end else if (!hold) begin
      if (t == 3'd4) run <= 1'b0;
      else t <= t + 3'd1;
    end
  end
  wire launch = go && !run;

  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);

  // A trace never ends, so a strong nexttime or a strong bounded range asks
  // no more than the weak one.
  n_strong:      assert property (launch |-> s_nexttime run);                 // true
  n_strong_bad:  assert property (launch |-> s_nexttime [2] (t == 3'd1));     // false: a hold keeps t at 0
  w_always:      assert property (launch |-> s_always [1:5] run);             // true: a run lasts five steps or more
  w_always_bad:  assert property (launch |-> always [1:6] run);               // false: it may end after five
  w_open:        assert property (launch |-> always [1:$] (t <= 3'd4));       // true
  w_open_bad:    assert property (launch |-> always [6:$] !run);              // false
  w_within:      assert property (launch |-> s_eventually [1:2] run);         // true
  w_within_bad:  assert property (launch |-> eventually [1:6] !run);          // false: a hold makes the run longer
  // Liveness.
  m_release:     assume property (hold |-> s_eventually !hold);               // a hold is always released
  l_until:       assert property (launch |=> run s_until !run);               // true only under m_release
  l_until_with:  assert property (launch |=> run s_until_with (t == 3'd4));   // true only under m_release
  l_until_bad:   assert property (launch |=> (t == 3'd0) s_until !run);       // false in its safety part
  l_later:       assert property (launch |-> s_eventually [3:$] !run);        // true only under m_release
  l_later_bad:   assert property (launch |-> s_eventually [3:$] (t == 3'd0)); // false: no new run need come

  // A strong sequence asks no more than a weak one, unless it may wait for
  // ever.
  q_strong:      assert property (launch |-> strong(##1 run ##1 run));        // true
  q_strong_bad:  assert property (launch |-> strong(##1 run ##5 !run));       // false: a hold makes the run longer
  l_strong:      assert property (launch |-> strong(##1 run ##[1:$] !run));   // true only under m_release
  // A sequence of fixed length under eventually: it counts from its first step.
  w_seq:         assert property (launch |-> eventually [1:2] (run ##1 run)); // true
  w_seq_bad:     assert property (launch |-> s_eventually [1:5] (run ##1 !run)); // false: a hold makes the run longer
  l_seq:         assert property (launch |-> s_eventually (run ##1 !run));    // true only under m_release
  l_seq_bad:     assert property (launch |-> s_eventually ((t == 3'd4) ##1 (t == 3'd0))); // false: no new run need come
  // A Boolean on one side of `or` and on the left of `implies`.
  b_or:          assert property (!launch or (nexttime run));                 // true
  b_or_bad:      assert property (run or (nexttime run));                     // false: nothing need start
  b_implies:     assert property (launch implies (nexttime run));             // true
  b_implies_bad: assert property (go implies (nexttime run));                 // false: a go in the last step of a run
  // A property chosen by the value of t.
  b_case:        assert property (case (t)
                                    3'd4:             (run && !hold) |=> !run;
                                    3'd5, 3'd6, 3'd7: 1'b0;
                                    default:          (run && !hold) |=> run;
                                  endcase);                                   // true
  b_case_bad:    assert property (case (t) 3'd0: run; default: 1'b1; endcase); // false: t is 0 before the first run
  // On the left of an implication: nonconsecutive repetition and throughout.
  r_goto:        assert property (launch ##1 (!hold)[->4] |-> t == 3'd3);     // true
  r_nonconsec:   assert property (launch ##1 (!hold)[=4] |-> run && t >= 3'd3); // true
  r_nonconsec_bad: assert property (launch ##1 (!hold)[=4] |-> t == 3'd3);    // false: the match lasts while a hold freezes the run
  r_kept:        assert property ((!hold throughout (launch ##5 1'b1)) |-> t == 3'd4); // true
  r_kept_bad:    assert property (launch ##5 1'b1 |-> t == 3'd4);             // false: a hold in between
  c_kept:        cover property (!hold throughout (launch ##5 1'b1));         // reached
endmodule
)sv";

// A counter that never stops. An attempt begins where cnt is 0. The sequence
// under eventually may only begin one step later, where its first Boolean is
// false: the property is false in that step, three steps before the sequence
// would end.
const char* kSettledFailure = R"sv(
module top(input logic clk, input logic rst, output logic [2:0] cnt);
  always_ff @(posedge clk) cnt <= rst ? 3'd0 : cnt + 3'd1;
  default clocking cb @(posedge clk); endclocking
  d_plain:    assert property (disable iff (rst)
                               (cnt == 3'd0) |-> eventually [1:1] ((cnt == 3'd7) ##3 1'b1));
  // A disabled step after the failure, and before the sequence would end.
  d_late:     assert property (disable iff (rst || cnt == 3'd3)
                               (cnt == 3'd0) |-> eventually [1:1] ((cnt == 3'd7) ##3 1'b1));
  // The same claim as a plain sequence.
  d_sequence: assert property (disable iff (rst || cnt == 3'd3)
                               (cnt == 3'd0) |-> ##1 (cnt == 3'd7) ##3 1'b1);
  // A disabled step where the failure would be does drop the attempt.
  d_early:    assert property (disable iff (rst || cnt == 3'd1)
                               (cnt == 3'd0) |-> eventually [1:1] ((cnt == 3'd7) ##3 1'b1));
  // An accept condition is too late, or in time, in the same two steps.
  d_accept:   assert property (disable iff (rst) (cnt == 3'd0) |->
                               accept_on (cnt == 3'd3) eventually [1:1] ((cnt == 3'd7) ##3 1'b1));
  d_accepted: assert property (disable iff (rst) (cnt == 3'd0) |->
                               accept_on (cnt == 3'd1) eventually [1:1] ((cnt == 3'd7) ##3 1'b1));
endmodule
)sv";

const char* kAssumptions = R"sv(
// A register that loads its input; the environment promises small, spaced data.
module top(input logic clk, input logic rst, input logic [3:0] d, input logic valid,
           output logic [3:0] acc);
  logic [3:0] acc_q;
  always_ff @(posedge clk) begin
    if (rst) begin
      acc <= 4'd0;
      acc_q <= 4'd0;
    end else begin
      acc_q <= acc;
      if (valid) acc <= d;
    end
  end
  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);

  m_small:  assume property (valid |-> d <= 4'd9);          // data is at most 9
  m_gap:    assume property (valid |=> !valid);             // never valid twice in a row
  a_acc:    assert property (acc <= 4'd9);                  // true only under m_small
  a_stable: assert property (valid |=> ##1 (acc == acc_q)); // true only under m_gap
  a_bad:    assert property (acc != 4'd9);                  // false, and the trace must keep d <= 9
  c_nine:   cover property (acc == 4'd9);                   // covered
  c_big:    cover property (acc == 4'd12);                  // unreachable under m_small
endmodule
)sv";

const char* kHierarchy = R"sv(
module child(input logic clk_i, input logic rst_ni, input logic a, output logic q);
  always_ff @(posedge clk_i) begin
    if (!rst_ni) q <= 1'b0;
    else q <= a;
  end
  // Shell used by a common open-source assertion macro.
  QFollowsA_A: assert property (@(posedge clk_i) disable iff ((!rst_ni) !== '0) (a |=> q));
  // Sampled on the falling edge.
  Neg_A: assert property (@(negedge clk_i) disable iff (!rst_ni) (q || !q));
endmodule

module top(input logic clk_i, input logic rst_ni, input logic x, input logic y,
           output logic qx, output logic qy);
  child u_x(.clk_i, .rst_ni, .a(x), .q(qx));
  child u_y(.clk_i, .rst_ni, .a(y), .q(qy));
  logic both;
  always_comb begin
    both = qx & qy;
    Imm_A: assert (both == (qx && qy));   // immediate assertion of a block without a clock
  end
  Both_A: assert property (@(posedge clk_i) disable iff (!rst_ni) (x && y) |=> both);
  // No label: named after its kind and line.
  assert property (@(posedge clk_i) disable iff (!rst_ni) both |-> qx);
endmodule
)sv";

const char* kFirstCycle = R"sv(
// flag is 1 only in the first cycle after reset.
module top(input logic clk, input logic rst, input logic a, output logic flag, output logic seen);
  always_ff @(posedge clk) begin
    if (rst) begin
      flag <= 1'b1;
      seen <= 1'b0;
    end else begin
      flag <= 1'b0;
      seen <= seen | a;
    end
  end
  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);
  a_first_bad:  assert property (!flag);              // false, in the very first cycle
  a_first_ok:   assert property (flag |=> !flag);     // true
  a_input_bad:  assert property (!a);                 // false in any cycle, input only
  a_comb_ok:    assert property (a || !a);            // trivially true
  c_first:      cover property (flag);                // covered in the first cycle
  c_second:     cover property (!flag ##1 flag);      // unreachable
  a_second_bad: assert property (flag |=> flag);      // false at the second cycle
endmodule
)sv";

const char* kFirstCycleInput = R"sv(
// flag is 1 only in the first cycle after reset; these properties can only
// fail there, and only for one value of the input.
module top(input logic clk, input logic rst, input logic a, output logic flag);
  always_ff @(posedge clk) begin
    if (rst) flag <= 1'b1;
    else flag <= 1'b0;
  end
  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);
  a_first_input_bad: assert property (flag |-> !a);   // false: first cycle with a = 1
  c_first_input:     cover property (flag && a);      // covered in the first cycle
  a_first_input_ok:  assert property (flag |-> (a || !a)); // true
endmodule
)sv";

const char* kFirstCycleHistory = R"sv(
// a_q has no reset: after the reset window it holds the input sampled during
// reset, which is free. flag is 1 only in the first cycle after reset.
module top(input logic clk, input logic rst, input logic a, output logic flag, output logic a_q);
  always_ff @(posedge clk) begin
    a_q <= a;
    if (rst) flag <= 1'b1;
    else flag <= 1'b0;
  end
  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);
  a_q_bad:    assert property (flag |-> !a_q);          // false: a was 1 during reset
  a_q_bad2:   assert property (flag |-> a_q);           // false: a was 0 during reset
  c_q_one:    cover property (flag && a_q);             // covered
  c_q_zero:   cover property (flag && !a_q);            // covered
  a_past_bad: assert property ($past(a) |-> !flag);     // false, same reason through $past
  a_past_ok:  assert property ($past(a) == a_q);        // true: both sample a
  a_past2_ok: assert property (!flag |-> ($past(a, 2) == $past(a_q)));  // true from the second cycle
endmodule
)sv";

const char* kSemantics = R"sv(
// Pairs of true and false properties around the corners of each operator.
module top(input logic clk, input logic rst, input logic [1:0] v, input logic go,
           output logic [2:0] t);
  // t counts 0..4 after go, then returns to 0.
  always_ff @(posedge clk) begin
    if (rst) t <= 3'd0;
    else if (t == 3'd0) t <= go ? 3'd1 : 3'd0;
    else if (t == 3'd4) t <= 3'd0;
    else t <= t + 3'd1;
  end
  wire start = (t == 3'd0) && go;
  wire run = (t != 3'd0);

  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);

  // A multi-bit operand is true when it is not zero.
  a_truthy:      assert property ((v != 2'b00) |-> v);                  // true
  a_truthy_bad:  assert property (v |-> v[0]);                          // false: v = 2
  // Consecutive repetition in a consequent.
  a_rep4:        assert property (start |=> run[*4] ##1 !run);          // true
  a_rep5_bad:    assert property (start |=> run[*5]);                   // false
  a_rep3_bad:    assert property (start |=> run[*3] ##1 !run);          // false
  // Repetition and ranges on the left of an implication.
  a_ante_rep:    assert property (run[*4] |=> !run);                    // true
  a_ante_rep_bad: assert property (run[*3] |=> !run);                   // false
  a_ante_range:  assert property (start ##[4:5] 1'b1 |-> !run || t == 3'd4); // true
  a_ante_range_bad: assert property (start ##[3:4] 1'b1 |-> !run);      // false: t == 3 or 4
  a_ante_unb:    assert property (start ##1 run[*1:$] ##1 !run |-> t == 3'd0); // true
  // Windows.
  a_win:         assert property (start |-> ##[4:6] !run);              // true: ends at 5
  a_win_exact:   assert property (start |-> ##[5:5] !run);              // true
  a_win_bad:     assert property (start |-> ##[1:4] !run);              // false
  // nexttime and always.
  a_next3:       assert property (start |-> nexttime [3] (t == 3'd3));  // true
  a_next3_bad:   assert property (start |-> nexttime [3] (t == 3'd2));  // false
  a_always_bad:  assert property (start |-> always run);                // false
  a_always:      assert property ((t == 3'd7) |-> always (t == 3'd7));  // true, never triggered
  // until.
  a_until_with:  assert property ((t == 3'd1) |-> run until_with (t == 3'd4)); // true
  a_until_with_bad: assert property ((t == 3'd1) |-> run until_with !run);     // false
  // Conjunction and if/else of properties.
  a_and:         assert property (start |=> (run and (t == 3'd1)));     // true
  a_and_bad:     assert property (start |=> (run and (t == 3'd2)));     // false
  a_if:          assert property (if (run) (t != 3'd0) else (t == 3'd0)); // true
  a_if_bad:      assert property (if (run) (t == 3'd1) else (t == 3'd0)); // false
  // goto.
  a_goto2:       assert property (start ##1 (t[0])[->2] |-> t == 3'd3); // true: odd values 1 and 3
  a_goto2_bad:   assert property (start ##1 (t[0])[->2] |-> t == 3'd1); // false
  // never.
  a_never_seq:   assert property (not (start ##5 run));                 // true: idle again after 5
  a_never_bad:   assert property (not (start ##2 run));                 // false
  // Covers.
  c_seq:         cover property (start ##4 run ##1 !run);               // covered
  c_seq_bad:     cover property (start ##5 run);                        // unreachable
  c_impl:        cover property (start |-> run);                        // unreachable: run is low when start holds
  c_impl_next:   cover property (start |=> run);                        // covered: both sides match
  c_impl_range:  cover property (start ##[1:2] run |-> run);            // covered: every match of the left side is followed
  // $past with a depth, $stable, $changed, $fell.
  a_past3:       assert property ((t == 3'd4) |-> $past(t, 3) == 3'd1); // true
  a_past3_bad:   assert property ((t == 3'd4) |-> $past(t, 3) == 3'd2); // false
  a_stable:      assert property ((t == 3'd0 && !go) |=> $stable(t));   // true
  a_changed:     assert property (run |=> $changed(t));                 // true
  a_changed_bad: assert property ($changed(t) |-> run);                 // false: 4 -> 0
  a_fell:        assert property ($fell(run) |-> t == 3'd0);            // true
endmodule
)sv";

const char* kExpressions = R"sv(
// Operand expressions over free inputs: each property is a statement about
// how SystemVerilog evaluates an expression.
module top(input logic clk, input logic en,
           input logic [3:0] a, input logic [3:0] b,
           input logic signed [3:0] s, input logic [7:0] w,
           input logic [1:0] sh, output logic q);
  typedef struct packed { logic [1:0] hi; logic [1:0] lo; } pair_t;
  pair_t p;
  assign p = a;
  logic [0:3] be;       // be[0] is the most significant bit
  assign be = a;
  logic [1:0][1:0] m;   // m[1] is the upper half
  assign m = a;
  always_ff @(posedge clk) q <= en;

  default clocking cb @(posedge clk); endclocking

  // Arithmetic is modulo the operand width.
  x_add:        assert property ((a + b) == (b + a));                       // true
  x_add_bad:    assert property ((a + b) >= a);                             // false: wraps
  x_sub:        assert property (((a - b) + b) == a);                       // true
  x_neg:        assert property ((-a) == (~a + 4'd1));                      // true
  // Comparison follows the sign of the operands.
  x_unsigned:   assert property (!(a < 4'd0));                              // true
  x_signed:     assert property ((s < 0) == s[3]);                          // true
  x_signed_bad: assert property (s >= 0);                                   // false
  // A signed operand is zero-extended once the expression is unsigned.
  x_zext:       assert property ((w + s) == (w + {4'b0000, s}));            // true
  x_zext_bad:   assert property ((w + s) == (w + $signed({{4{s[3]}}, s}))); // false: s negative
  x_sext:       assert property (($signed(w) + s) == ($signed(w) + $signed({{4{s[3]}}, s}))); // true
  // Shifts, with a constant and with a variable amount.
  x_shl:        assert property ((a << 1) == {a[2:0], 1'b0});               // true
  x_shr_var:    assert property (((a >> sh) << sh) <= a);                   // true
  x_shr_bad:    assert property (((a >> sh) << sh) == a);                   // false
  x_ashr:       assert property (((s >>> 1) < 0) == (s < 0));               // true
  x_lshr_bad:   assert property (((s >> 1) < 0) == (s < 0));                // false: s negative
  // Selects.
  x_part:       assert property (a[3:2] == {a[3], a[2]});                   // true
  x_indexed:    assert property (a[1 +: 2] == a[2:1]);                      // true
  x_bit_var:    assert property (a[sh] == ((a >> sh) & 4'd1));              // true
  x_field:      assert property (p.hi == a[3:2] && p.lo == a[1:0]);         // true
  x_field_bad:  assert property (p.hi == a[1:0]);                           // false
  x_be_bit:     assert property (be[0] == a[3] && be[3] == a[0]);           // true
  x_be_part:    assert property (be[0:1] == a[3:2]);                        // true
  x_be_var:     assert property (be[sh] == a[2'd3 - sh]);                   // true
  x_md:         assert property (m[1] == a[3:2] && m[0][1] == a[1]);        // true
  x_md_var:     assert property (m[sh[0]] == (sh[0] ? a[3:2] : a[1:0]));    // true
  x_md_bad:     assert property (m[sh[0]] == a[1:0]);                       // false: sh[0] = 1
  // Conditional, inside, reductions, replication.
  x_cond:       assert property (((en ? a : b) == a) || !en);               // true
  x_inside:     assert property ((a inside {4'd1, [4'd4:4'd6]}) ==
                                 (a == 4'd1 || (a >= 4'd4 && a <= 4'd6)));  // true
  // Compared as unsigned, so the signed operand is zero-extended.
  x_inside_mix: assert property ((s inside {w}) == ({4'b0000, s} == w));    // true
  x_inside_mix_bad: assert property ((s inside {w}) ==
                                     ($signed({{4{s[3]}}, s}) == $signed(w))); // false: s negative
  x_and_red:    assert property ((&a) == (a == 4'hF));                      // true
  x_xor_red:    assert property ((^a) == (a[0] ^ a[1] ^ a[2] ^ a[3]));      // true
  x_repl:       assert property ({2{a[1:0]}} == {a[1:0], a[1:0]});          // true
  // System functions.
  x_onehot:     assert property ($onehot(a) == (a == 4'd1 || a == 4'd2 || a == 4'd4 || a == 4'd8)); // true
  x_onehot0:    assert property ($onehot0(a) == ($onehot(a) || a == 4'd0)); // true
  x_countones:  assert property ($countones(a) == (a[0] + a[1] + a[2] + a[3])); // true
  x_count_bad:  assert property ($countones(a) < 4);                        // false: a = 15
  x_known:      assert property (!$isunknown(a));                           // true: two-valued
  x_sampled:    assert property ($sampled(a) == a);                         // true
  // Multiplication is modulo the width of its context too.
  x_mul:        assert property ((a * b) == (b * a));                       // true
  x_mul_const:  assert property ((w * 8'd3) == (w + w + w));                // true
  x_mul_step:   assert property ((a * 4'd0) == 4'd0 &&
                                 (a * (b + 4'd1)) == (a * b + a));          // true: this defines the product
  x_mul_bad:    assert property ((a * b) >= a);                             // false: b = 0, or a wrap
  x_mul_signed: assert property ((s * s) >= 0);                             // true: computed at 32 bits
  // Division truncates toward zero; the remainder takes the dividend's sign.
  x_div:        assert property (((w / 8'd3) * 8'd3 + (w % 8'd3)) == w &&
                                 (w % 8'd3) < 8'd3);                        // true: this defines both
  x_div_shift:  assert property ((a / 4'd4) == (a >> 2) && (a % 4'd4) == a[1:0]); // true
  x_div_signed: assert property (((s / 4'sd3) * 4'sd3 + (s % 4'sd3)) == s &&
                                 (s % 4'sd3) < 4'sd3 && (s % 4'sd3) > -4'sd3); // true
  x_mod_sign:   assert property (((s < 0) -> ((s % 4'sd3) <= 0)) &&
                                 ((s >= 0) -> ((s % 4'sd3) >= 0)));         // true
  x_div_neg:    assert property ((s / -4'sd3) == -(s / 4'sd3) &&
                                 (s % -4'sd3) == (s % 4'sd3));              // true
  x_div_bad:    assert property ((s / 4'sd2) == (s >>> 1));                 // false: -3 / 2 is -1
  // An unknown bit of the right side of ==? matches anything.
  x_wild:       assert property ((a ==? 4'b1?x0) == (a[3] && !a[0]));       // true
  x_wild_ne:    assert property ((a !=? 4'b1?x0) == !(a ==? 4'b1?x0));      // true
  x_wild_plain: assert property ((a ==? b) == (a == b));                    // true: no unknown bit
  x_wild_wide:  assert property ((w ==? 4'b1??0) == (w[7:4] == 4'd0 && w[3] && !w[0])); // true
  x_wild_bad:   assert property (a ==? 4'b1??0);                            // false
  x_inside_wild: assert property ((a inside {4'b1??0, 4'd3}) ==
                                  ((a[3] && !a[0]) || a == 4'd3));          // true
  x_inside_wild_wide: assert property ((w inside {4'b1??1}) ==
                                       (w[7:4] == 4'd0 && w[3] && w[0]));   // true
  x_inside_wild_signed: assert property (($signed(w) inside {4'sb1??1}) ==
                                         (w[7:3] == 5'b11111 && w[0]));     // true
  // A part select whose base varies, when every base keeps it inside.
  x_part_var:   assert property (w[{sh[0], 2'b00} +: 4] == (sh[0] ? w[7:4] : w[3:0])); // true
  x_part_mul:   assert property (w[sh[0] * 4 +: 4] == (sh[0] ? w[7:4] : w[3:0])); // true
  x_part_down:  assert property (w[{sh[0], 2'b11} -: 4] == (sh[0] ? w[7:4] : w[3:0])); // true
  x_part_var_bad: assert property (w[{sh[0], 2'b00} +: 4] == w[3:0]);       // false: sh[0] = 1
  x_be_part_var: assert property (be[sh[0] +: 2] == (sh[0] ? a[2:1] : a[3:2])); // true
  x_md_part_var: assert property (m[sh[0] +: 1] == (sh[0] ? a[3:2] : a[1:0])); // true
  // A case compares at the width of its widest expression, signed only when
  // every expression is.
  x_case:       assert property (case (sh)
                                   2'd0:       a[0] == a[sh];
                                   2'd1, 2'd2: 1'b1;
                                   default:    sh == 2'd3;
                                 endcase);                                  // true
  x_case_open:  assert property (case (sh) 2'd0: sh == 2'd0; endcase);      // true: no item, nothing asked
  x_case_bad:   assert property (case (sh) 2'd1: sh == 2'd0; default: 1'b1; endcase); // false
  x_case_zext:  assert property (case (s) 8'hFF: 1'b0; default: 1'b1; endcase); // true: s is zero-extended
  x_case_sext:  assert property (case (s) 8'shFF: s == -1; default: s != -1; endcase); // true
  // A power with a constant exponent is a repeated product, at the width of
  // its left side in its context.
  x_pow:        assert property ((a ** 2) == (a * a));                      // true
  x_pow3:       assert property ((w ** 3) == (w * w * w) && (a ** 0) == 4'd1); // true
  x_pow_signed: assert property ((s ** 2) >= 0);                            // true: computed at 32 bits
  x_pow_bad:    assert property ((a ** 2) >= a);                            // false: 4 squared wraps to 0
  // The selector of a case is made at the width of its widest item.
  x_case_op:    assert property (case (a + b) 8'd0: 1'b1; default: 1'b1; endcase); // true
  x_case_op_bad: assert property (case (a + b) 8'd16: 1'b0; default: 1'b1; endcase); // false: 8 + 8 is 16 at 8 bits
  // A division or a modulo by a signal, when a bit of the divisor is the
  // constant 1: the divisor is never zero.
  x_div_odd:    assert property ((a / {b[3:1], 1'b1}) <= a);                // true
  x_div_odd_ok: assert property (
      ((a / {b[3:1], 1'b1}) * {b[3:1], 1'b1} + (a % {b[3:1], 1'b1})) == a &&
      (a % {b[3:1], 1'b1}) < {b[3:1], 1'b1});                               // true
  x_mod_odd_bad: assert property ((a % {b[3:1], 1'b1}) != 4'd1);            // false: 4 % 3
  x_div_odd_bad: assert property ((a / {b[3:1], 1'b1}) < a);                // false: a / 1
  x_div_odd_signed: assert property (
      (($signed(b) / $signed({s[3:1], 1'b1})) * $signed({s[3:1], 1'b1}) +
       ($signed(b) % $signed({s[3:1], 1'b1}))) == $signed(b));              // true: also for -8 / -1
  x_mod_odd_sign: assert property (!b[3] |->
      ($signed(b) % $signed({s[3:1], 1'b1})) >= 0);                         // true: the sign of the left side
  x_mod_odd_sign_bad: assert property (($signed(b) % $signed({s[3:1], 1'b1})) >= 0); // false: -7 % 3 is -1
  x_div_high:   assert property ((w / {1'b1, b}) <= 8'd15 && (w % {1'b1, b}) < {1'b1, b}); // true
  // By zero the result is unknown on every bit (IEEE 1800-2017, 11.4.3): a
  // comparison with it does not hold.
  x_div_var:    assert property ((a / b) <= a);
  x_div_var_ok: assert property (b != 4'd0 |-> ((a / b) * b + (a % b)) == a && (a % b) < b);
  x_mod_var_bad: assert property (b != 4'd0 |-> (a % b) != 4'd1);
  x_div_zero_bad: assert property (b == 4'd0 |-> (a / b) == (a / b));
  x_div_var_signed: assert property (s != 4'sd0 |->
      (($signed(b) / s) * s + ($signed(b) % s)) == $signed(b));
  x_mod_var_sign: assert property (s != 4'sd0 && !b[3] |-> ($signed(b) % s) >= 0);
  x_mod_var_sign_bad: assert property (s != 4'sd0 |-> ($signed(b) % s) >= 0);
  // Operands wider than 64 bits.
  x_mul_wide:   assert property (({w, w, w, w, w, w, w, w, w} * 72'd3) != 72'd1); // true
  x_mul_wide_sum: assert property (({w, w, w, w, w, w, w, w, w} * 72'd3) ==
      ({w, w, w, w, w, w, w, w, w} + {w, w, w, w, w, w, w, w, w} + {w, w, w, w, w, w, w, w, w})); // true
  x_mul_wide_bad: assert property (({w, w, w, w, w, w, w, w, w} * 72'd3) != {w, w, w, w, w, w, w, w, w}); // false: w = 0
  x_div_wide_odd: assert property (
      ({9{w[7:1], 1'b1}} / {64'd0, w[7:1], 1'b1}) == 72'h010101010101010101 &&
      ({9{w[7:1], 1'b1}} % {64'd0, w[7:1], 1'b1}) == 72'd0);                // true
  x_div_wide:   assert property (w != 8'd0 |->
      ({w, w, w, w, w, w, w, w, w} / {64'd0, w}) == 72'h010101010101010101 &&
      ({w, w, w, w, w, w, w, w, w} % {64'd0, w}) == 72'd0);                 // not translated: w can be 0
  x_div_wide_bad: assert property (({w, w, w, w, w, w, w, w, w} / 72'd3) != 72'h555555555555555555); // false: w = 255
  // A power with a signal as its exponent, and with a negative exponent:
  // 1 for the base 1, 1 or -1 for the base -1, and 0 for any other base but
  // 0. A bit of the base is the constant 1 there, so the base is never 0.
  x_pow_var:    assert property ((4'd2 ** sh) != 4'd3);                     // true
  x_pow_var_shift: assert property ((4'd2 ** sh) == (4'd1 << sh));          // true
  x_pow_var_base: assert property ((a ** sh) ==
      (sh == 2'd0 ? 4'd1 : sh == 2'd1 ? a : sh == 2'd2 ? a * a : a * a * a)); // true
  x_pow_var_bad: assert property ((a ** sh) != 4'd9);                       // false: 3 ** 2
  x_pow_neg_odd: assert property (({a[3:1], 1'b1} ** -1) ==
      ({a[3:1], 1'b1} == 4'd1 ? 4'd1 : 4'd0));                              // true
  x_pow_neg_odd_bad: assert property (({a[3:1], 1'b1} ** -1) == 4'd0);      // false: 1 ** -1 is 1
  x_pow_neg_odd_signed: assert property (
      ($signed({s[3:1], 1'b1}) ** -4'sd3) ==
      ($signed({s[3:1], 1'b1}) == 4'sd1 ? 4'sd1 :
       $signed({s[3:1], 1'b1}) == -4'sd1 ? -4'sd1 : 4'sd0));                // true: -1 to an odd power
  x_pow_neg_odd_var: assert property (($signed({s[3:1], 1'b1}) ** $signed(sh)) ==
      (sh == 2'd0 ? 4'sd1 : sh == 2'd1 ? $signed({s[3:1], 1'b1}) :
       $signed({s[3:1], 1'b1}) == 4'sd1 ? 4'sd1 :
       $signed({s[3:1], 1'b1}) == -4'sd1 ? (sh[0] ? -4'sd1 : 4'sd1) : 4'sd0)); // true: sh is -2 or -1 at 2 and 3
  // The base 0 with a negative exponent gives an unknown result too.
  x_pow_neg:    assert property ((a ** -1) != 4'd2);
  x_pow_neg_ok: assert property (a != 4'd0 |-> (a ** -1) == (a == 4'd1 ? 4'd1 : 4'd0));
  x_pow_neg_signed: assert property (s != 4'sd0 |->
      (s ** -4'sd3) == (s == 4'sd1 ? 4'sd1 : s == -4'sd1 ? -4'sd1 : 4'sd0));
  x_pow_neg_var: assert property (s != 4'sd0 |-> (s ** $signed(sh)) ==
      (sh == 2'd0 ? 4'sd1 : sh == 2'd1 ? s :
       s == 4'sd1 ? 4'sd1 : s == -4'sd1 ? (sh[0] ? -4'sd1 : 4'sd1) : 4'sd0));
  x_pow_wide:   assert property (({w, w, w, w, w, w, w, w, w} ** 2) != 72'd3); // true: no square is 3 modulo 8
  x_pow_wide_mul: assert property (({w, w, w, w, w, w, w, w, w} ** 2) ==
      ({w, w, w, w, w, w, w, w, w} * {w, w, w, w, w, w, w, w, w}));         // true
  x_index_wide_bad: assert property (a[w[2:0]] || !a[w[2:0]]);              // false: a[7] is unknown twice
endmodule
)sv";

const char* kOperandForms = R"sv(
// More operand forms over free inputs, then forms the translator turns down.
module top(input logic clk, input logic en,
           input logic [3:0] a, input logic [3:0] b,
           input logic signed [3:0] s, input logic [1:0] sh, output logic q);
  typedef logic [3:0] nibble_t;
  logic [5000:0] big;
  assign big = {5001{1'b0}};
  always_ff @(posedge clk) q <= en;

  default clocking cb @(posedge clk); endclocking

  y_plus:      assert property ((+a) == a);
  y_nand:      assert property ((~&a) == !(&a));
  y_or_red:    assert property ((|a) == (a != 4'd0));
  y_nor:       assert property ((~|a) == (a == 4'd0));
  y_xnor_red:  assert property ((~^a) == !(^a));
  y_implies:   assert property ((en -> q) == (!en || q));
  y_equiv:     assert property ((en <-> q) == (en == q));
  y_or:        assert property ((a | b) == ~(~a & ~b));
  y_xnor:      assert property ((a ~^ b) == ~(a ^ b));
  y_greater:   assert property ((a > b) == (b < a));
  y_down:      assert property (a[3 -: 2] == a[3:2]);
  y_same_arms: assert property ((en ? a : a) == a);
  y_typical:   assert property ((a + (1:2:3)) == (a + 4'd2));  // the typical value is used
  y_cast:      assert property (8'(s) == {{4{s[3]}}, s});      // a cast extends by its operand's sign
  y_narrow:    assert property (a[en] == (en ? a[1] : a[0]));  // an index that cannot reach every bit
  y_zero_rep:  assert property ({a, {0{1'b0}}} == a);          // zero copies contribute nothing
  y_history:   assert property ($rose(en) |-> !$past(en));     // one history bit, read twice
  y_gated_bad: assert property ($past(a, 1, en) == a);         // false: a is free
  y_past_clock_bad: assert property ($past(a, 1, en, @(posedge clk)) == a); // the clock of the property, written again
  y_own_clock_bad:  assert property ($rose(en, @(posedge clk)) || !en);    // false: en may stay high
  // A read outside the vector is unknown, and so is a comparison with it
  // (IEEE 1800-2017, 11.5.1 and 11.4.5).
  y_var_part_bad:  assert property (a[sh +: 2] == a[sh +: 2]); // sh = 3 leaves the vector
  y_neg_base_bad:  assert property (a[s +: 1] == a[s +: 1]);   // a signed base may be negative
  y_base_wrap_bad: assert property (a[sh - 1 +: 1] == a[sh - 1 +: 1]); // sh = 0 wraps to a huge base
  // The same at a constant index. A bit that is read outside and masked is 0.
  y_const_index_bad: assert property (a[5] || !a[5]);
  y_const_part_bad:  assert property (a[6:5] == a[6:5]);
  y_const_part:      assert property ((a[5:2] & 4'b0011) == {2'b00, a[3:2]});
  y_x_index_bad:     assert property (a[1'bx] == a[1'bx]);     // an index with an x reads outside
  // A constant with a bit that is x or z: `==` and `!=` with it hold only by
  // bits that are known, a mask makes the bit 0, and `===` and `!==` compare
  // it as it is written.
  y_unknown_bad:  assert property (a != 4'b1x00);
  y_unknown_eq_bad: assert property (a == 4'b1x00);
  y_unknown_mask: assert property ((a & 4'b00xx & 4'b1100) == 4'd0);
  y_unknown_case: assert property (!(a === 4'b1x00) && (a !== 4'b1z00));
  y_case_eq:      assert property ((a === 4'b1100) == (a == 4'd12));
  // Other operand forms.
  y_countbits: assert property (($countbits(a, 1'b0) + $countones(a)) == 4);
  y_pattern:   assert property ((a matches 4'd3 ? en : q) || !q || !en);
  y_form:      assert property (nibble_t'{a[3], a[2], a[1], a[0]} == a);
  // Not translated.
  n_far:       assert property ($past(a, 5000) == a);
  n_wide:      assert property (!(|big));
  n_bare_call: assert property ($time >= 0);
endmodule
)sv";

const char* kTemporalForms = R"sv(
// A kick starts a pulse that stays high for two cycles.
module top(input logic clk, input logic rst, input logic kick, input logic [1:0] v,
           output logic p);
  logic [1:0] n;
  always_ff @(posedge clk) begin
    if (rst) n <= 2'd0;
    else if (n != 2'd0) n <= n - 2'd1;
    else if (kick) n <= 2'd2;
  end
  assign p = (n != 2'd0);
  wire fire = (n == 2'd0) && kick;

  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);

  sequence two_high;
    p ##1 p;
  endsequence
  property after(start);
    start |=> two_high;
  endproperty
  property with_local(start);
    logic t;
    (start, t = v[0]) |=> (p || t);
  endproperty
  property again(x);
    x and nexttime again(x);
  endproperty
  sequence kept;
    logic t;
    (fire, t = v[0]) ##1 (p || t);
  endsequence

  // A named sequence or property is read through to its body.
  t_named:      assert property (after(fire));                         // true
  t_weak:       assert property (fire |=> weak(p ##1 p));              // true
  t_seq_or:     assert property ((fire ##1 p) or (fire ##2 p) |-> p);  // true
  t_snext:      assert property (fire |-> s_nexttime p);               // true
  t_salways:    assert property (fire |-> s_always [1:2] p);           // true
  t_eventually: assert property (fire |-> eventually [1:2] p);         // true
  t_suntil:     assert property (fire |=> p s_until !p);               // true: the pulse ends
  t_strong:     assert property (fire |=> strong(p ##1 p));            // true
  t_case_bad:   assert property (case (v) 2'd0: p; default: !p; endcase); // false: v is free
  t_nonconsec_bad: assert property (fire ##1 p[=2] |-> p);             // false: the match lasts after the pulse
  for (genvar k = 0; k < 2; k++) begin : g
    t_bit:      assert property (v[k] || !v[k]);                       // true, once per bit
  end
  // Outside the supported subset, each for its own reason.
  u_named_seq:  assert property (fire |=> two_high ##1 !p);            // true now: a sequence as an element is supported
  u_group:      assert property (fire |=> (p ##1 p)[*1] ##1 !p);       // true now
  u_local:      assert property (with_local(fire));                      // true now: local variables are followed
  u_seq_local:  assert property (fire |-> kept);                         // true now
  u_recursive:  assert property (again(p));                              // false now: it is `always p`, and p is low after reset
  u_or:         assert property ((fire |=> p) or (fire |=> !p));         // true now: a property on each side
  u_intersect:  assert property ((fire ##2 p) intersect (fire ##1 p ##1 p) |-> p); // true now: the operator is supported
  u_throughout: assert property (fire |=> p throughout (p ##1 p));     // true now
  u_within:     assert property (fire |=> (p ##1 p) within (p ##1 p)); // true now
  u_iff:        assert property ((fire |=> p) iff (fire |=> p));         // true now
  u_implies:    assert property ((fire |=> p) implies (fire |=> p));     // true now
  u_follow:     assert property (fire #-# p);                            // false now: fire need not hold
  u_follow_n:   assert property (fire #=# p);                            // false now
  u_first:      assert property (first_match(fire ##[1:2] p) |-> p);   // true now
  u_accept:     assert property (accept_on (rst) fire |=> p);          // true now: the abort operators are supported
  u_reject:     assert property (sync_reject_on (rst) fire |=> p);     // true now
  u_reject_live: assert property (reject_on (rst) fire |=> s_eventually !p); // true now: liveness under an abort
  // Clocking events other than one edge of the design clock.
  t_same_clock: assert property (fire |=> @(posedge clk) p);       // true: the clock of the property, written again
  u_iff_clock:  assert property (@(posedge clk iff kick) n != 2'd3);   // true now: such a clock is supported
  t_iff_strong_bad: assert property (@(posedge clk iff kick) fire |-> s_nexttime p); // false: kick may stop
  t_any_edge:   assert property (@(clk) n != 2'd3);                  // true: both edges of the clock
  t_any_edge_bad: assert property (@(clk) clk != 1'b0);             // false: at a rising edge clk was low
  t_or_events:  assert property (@(posedge clk or posedge rst) n != 2'd3); // true: an event list
  t_or_events_bad: assert property (@(posedge clk or posedge kick) !kick); // false: kick high at a clock edge
  t_wide_clock: assert property (@(posedge v) n != 2'd3);          // true: the edge of the low bit
  t_wide_clock_bad: assert property (@(posedge v) v[0]);           // false: v[0] was low before it rose
  t_gated:      assert property (@(posedge (clk & kick)) n != 2'd3); // true: an expression as clock
  t_gated_bad:  assert property (@(posedge (clk & kick)) kick != 1'b0);    // false: kick may rise while clk is high
  t_input_clock: assert property (@(posedge kick) n != 2'd3);     // true: an input that clocks no register
endmodule
)sv";

const char* kGatedHistory = R"sv(
// A sample of d is taken in every step where take is high; n counts the
// samples taken since the reset, up to two.
module top(input logic clk, input logic rst, input logic take, input logic [1:0] d,
           output logic [1:0] last, output logic [1:0] older, output logic [1:0] n);
  always_ff @(posedge clk) begin
    if (rst) begin
      n <= 2'd0;
    end else if (take) begin
      last <= d;
      older <= last;
      if (n != 2'd2) n <= n + 2'd1;
    end
  end

  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);

  h_last:      assert property (n >= 2'd1 |-> $past(d, 1, take) == last);    // true
  h_older:     assert property (n == 2'd2 |-> $past(d, 2, take) == older);   // true
  h_free_bad:  assert property ($past(d, 1, take) == last);                  // false: no sample before the first take
  h_plain_bad: assert property (n >= 2'd1 |-> $past(d) == last);             // false: the last step need not be a take
endmodule
)sv";

const char* kMoreForms = R"sv(
// t counts 0 to 7 and wraps. n counts the steps where a held, up to 3.
// first marks the first step after reset. done sets once and stays.
module top(input logic clk, input logic rst, input logic a, input logic b,
           output logic [2:0] t, output logic [1:0] n,
           output logic q, output logic first, output logic done);
  always_ff @(posedge clk) begin
    if (rst) begin
      t <= 3'd0;
      n <= 2'd0;
      q <= 1'b0;
      first <= 1'b1;
      done <= 1'b0;
    end else begin
      t <= t + 3'd1;
      if (a && n != 2'd3) n <= n + 2'd1;
      q <= a;
      first <= 1'b0;
      if (t == 3'd5) done <= 1'b1;
    end
  end

  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);

  sequence s_pair; a ##1 b; endsequence
  sequence s_clocked; @(posedge clk) a ##1 b; endsequence
  sequence s_falling; @(negedge clk) a ##1 b; endsequence
  sequence s_events; @(posedge clk or posedge rst) a ##1 b; endsequence
  sequence s_both; (a ##1 b) intersect (b ##1 a); endsequence
  sequence s_var; logic v; (a, v = b) ##1 (b == v); endsequence

  // accept_on ends an attempt as a success, reject_on as a failure, in the
  // step where the condition holds. The check of ##2 comes when t is 3.
  ab_accept:           assert property ((t == 3'd1) |-> accept_on (t == 3'd3) (##2 (t == 3'd4)));      // true: accepted in the step of the check
  ab_accept_late_bad:  assert property ((t == 3'd1) |-> accept_on (t == 3'd4) (##2 (t == 3'd4)));      // false: one step too late
  ab_accept_sync:      assert property ((t == 3'd1) |-> sync_accept_on (t == 3'd2) (##2 (t == 3'd4))); // true
  ab_reject:           assert property ((t == 3'd1) |-> reject_on (t == 3'd5) (##2 (t == 3'd3)));      // true: nothing is under way by then
  ab_reject_bad:       assert property ((t == 3'd1) |-> reject_on (t == 3'd2) (##2 (t == 3'd3)));      // false: rejected while waiting
  ab_reject_same_bad:  assert property ((t == 3'd1) |-> sync_reject_on (t == 3'd3) (##2 (t == 3'd3))); // false: rejected in the step of the check
  ab_reject_start_bad: assert property (reject_on (t == 3'd3) ((t == 3'd1) |-> ##2 (t == 3'd3)));      // false: an attempt begins in every step
  // The outer one wins when both conditions hold in one step.
  ab_nested:           assert property ((t == 3'd1) |-> accept_on (t == 3'd2) reject_on (t == 3'd2) (##2 (t == 3'd7))); // true
  ab_nested_bad:       assert property ((t == 3'd1) |-> reject_on (t == 3'd2) accept_on (t == 3'd2) (##2 (t == 3'd7))); // false
  // An accepted attempt owes nothing more.
  ab_live:             assert property (accept_on (t == 3'd4) s_eventually (a && b));                  // true
  ab_live_bad:         assert property (accept_on (a) s_eventually (a && b));                          // false: a may stay low
  ab_reject_live:      assert property (reject_on (t == 3'd7 && !done) s_eventually done);             // true: done comes first
  ab_reject_live_bad:  assert property (reject_on (b) s_eventually q);                                 // false: b may come first, and q need not come
  ab_reject_open_bad:  assert property (a |-> reject_on (b) (##[1:$] q));                              // false: a b may come with the a
  ab_reject_seq_bad:   assert property (a |-> reject_on (b) eventually [1:3] (a ##1 q));               // false: a b may come with the a

  // Repetition without an upper bound, from the first step on. n is the
  // number of earlier steps with a.
  rp_goto:             assert property ((first ##0 a[->2:$]) |-> (n >= 2'd1));  // true
  rp_goto_bad:         assert property ((first ##0 a[->2:$]) |-> (n == 2'd1));  // false: the third a matches too
  rp_goto_exact:       assert property ((first ##0 a[->2]) |-> (n == 2'd1));    // true: the second a only
  rp_goto_a:           assert property ((first ##0 a[->2:$]) |-> a);            // true: a match ends on an a
  rp_nonconsec:        assert property ((first ##0 a[=2:$]) |-> (n >= 2'd1));   // true
  rp_nonconsec_bad:    assert property ((first ##0 a[=2:$]) |-> a);             // false: the match lasts after the second a
  rp_not_bad:          assert property (not (first ##1 a[->1:$]));              // false: a match comes or stays possible for ever

  // until with a property or a sequence on its left: it is due in every
  // step before the right side holds, here while t is 2 to 5.
  un_prop:             assert property ((t == 3'd2) |-> ((nexttime (t != 3'd7)) until (t == 3'd6)));      // true
  un_prop_with_bad:    assert property ((t == 3'd2) |-> ((nexttime (t != 3'd7)) until_with (t == 3'd6))); // false: due when t is 6 too
  un_prop_bad:         assert property ((t == 3'd2) |-> ((nexttime (t != 3'd6)) until (t == 3'd6)));      // false
  un_seq:              assert property ((t == 3'd2) |-> ((1'b1 ##1 (t != 3'd7)) until (t == 3'd6)));      // true
  un_strong:           assert property ((t == 3'd2) |-> ((nexttime (t != 3'd7)) s_until (t == 3'd6)));    // true
  un_strong_bad:       assert property ((t == 3'd2) |-> ((nexttime 1'b1) s_until (a && b)));              // false: a && b need not come
  un_right:            assert property ((t == 3'd2) |-> ((t != 3'd7) until ((t == 3'd5) ##1 (t == 3'd6)))); // true
  un_right_bad:        assert property (a until (b ##1 q));                                               // false: a may be low at once

  // From some step on, for good.
  ps_done:             assert property (s_eventually always done);                  // true
  ps_after:            assert property ((t == 3'd1) |-> s_eventually always done);  // true
  ps_from:             assert property (s_eventually [2:$] always done);            // true
  ps_bad:              assert property (s_eventually always (t != 3'd0));           // false: t comes back to 0 for ever
  ps_q_bad:            assert property (s_eventually always q);                     // false: a may keep toggling
  ps_accept:           assert property (accept_on (t == 3'd4) s_eventually always (t == 3'd0)); // true
  ps_range:            assert property ((t == 3'd4) |-> s_eventually [1:3] always done); // true: done sets two steps later
  ps_range_bad:        assert property (s_eventually [1:3] always done);            // false: done sets later than that

  // An operator with a property on each side, and `not` of a property: an
  // attempt is followed through its parts that are still open.
  pl_or:               assert property ((a |=> q) or (nexttime b));                 // true: the first side always holds
  pl_or_bad:           assert property ((a |=> !q) or (nexttime b));                // false
  pl_iff:              assert property ((a |=> q) iff (a |-> nexttime q));          // true
  pl_iff_bad:          assert property ((a |=> q) iff (nexttime b));                // false
  pl_implies:          assert property ((nexttime a) implies (nexttime [2] q));     // true
  pl_implies_bad:      assert property ((nexttime a) implies (nexttime [2] b));     // false
  pl_not:              assert property (a |-> not (nexttime !q));                   // true
  pl_not_bad:          assert property (not (a |=> !q));                            // false: it holds where a is low
  pl_follow:           assert property ((t == 3'd1) |-> ((t == 3'd1) #=# (t == 3'd2))); // true
  pl_follow_bad:       assert property (a #-# q);                                   // false
  pl_mixed:            assert property ((always !done) or (s_eventually done));     // true: one side or the other
  pl_mixed_bad:        assert property ((always !done) or (s_eventually (a && b))); // false: after done, a and b need not come
  pl_not_always:       assert property (not (always (t != 3'd0)));                  // true: the counter wraps
  pl_not_always_bad:   assert property (not (always a));                            // false: a may stay
  pl_ev_seq:           assert property (s_eventually ((t == 3'd1) ##[1:2] (t == 3'd3))); // true, with a choice of matches
  pl_ev_seq_bad:       assert property (s_eventually (a ##[1:2] b));                // false
  pl_strong:           assert property ((t == 3'd1) |-> strong(##[1:$] (t == 3'd0))); // true
  pl_strong_bad:       assert property ((t == 3'd1) |-> strong(##[1:$] (a && b)));  // false
  pl_wait_bad:         assert property (s_eventually (a until b));                  // false: neither a nor b need come
  ps_assumed:          assume property (s_eventually always (a || !a));             // assumed

  // The end point of a named sequence: 1 in the step where a match ends.
  tr_end:              assert property (s_pair.triggered |-> $past(a));     // true
  tr_end_bad:          assert property (s_pair.triggered |-> a);            // false
  tr_cover:            cover property (s_pair.triggered ##1 s_pair.triggered); // covered
  tr_clocked:          assert property (s_clocked.triggered |-> $past(a));  // true: the clock of the property, written again
  tr_falling:          assert property (s_falling.triggered |-> $past(a));  // unsupported: not the clock of the property
  tr_events:           assert property (s_events.triggered |-> $past(a));   // unsupported: the same, the declared reset never rises after the reset window
  tr_both:             assert property (s_both.triggered |-> b);            // true: a match of both ends on a b
  tr_var:              assert property (s_var.triggered |-> (b == $past(b))); // true: the value of the match that ends
  tr_var_bad:          assert property (s_var.triggered |-> b);             // false: b may be low twice
  tr_disable:          assert property (disable iff (s_pair.triggered) a |-> a); // unsupported
  tr_assumed:          assume property (s_pair.triggered |-> s_eventually (a || !a)); // unsupported

  // A cover of an implication counts the attempts where both sides match.
  cv_impl:             cover property (a |-> q);                 // covered
  cv_next:             cover property (a |=> q);                 // covered
  cv_never:            cover property (a |=> !q);                // unreachable: q follows a
  cv_seq:              cover property (a ##1 a |-> q ##1 q);     // covered
  // With a choice of matches on the left, or a property on the right, a hit
  // is an attempt that holds and is not vacuous, whatever comes next.
  cv_range:            cover property ((a ##[1:2] b) |-> q);     // covered
  cv_range_never:      cover property ((a ##[1:2] b) |-> (q && !$past(a))); // unreachable
  cv_prop:             cover property (a |-> (nexttime q));      // covered
  cv_prop_never:       cover property (a |-> (nexttime !q));     // unreachable: q follows a
  cv_not:              cover property (not (a |=> q));           // unreachable: the implication always holds
  cv_or:               cover property ((a |=> !q) or (nexttime b)); // covered
  cv_until:            cover property (a until b);               // covered: also holds by waiting for ever
  // The rules reach inside every operator: what stands before the step that
  // counts must hold, and an abort must not come first.
  cv_until_with:       cover property ((a |=> q) until_with b);  // covered: also holds by waiting for ever
  cv_abort:            cover property (accept_on (b) (a |=> q)); // covered
  cv_abort_never:      cover property (accept_on (a) (a |=> q)); // unreachable: the abort comes with the match
  cv_implies:          cover property ((a |=> q) implies (nexttime q)); // covered
  // Met by a trace without an end only: a loop is the witness.
  cv_always:           cover property (always (a |=> q));        // covered: holds by waiting for ever
  cv_always_never:     cover property (always (a |=> !q));       // unreachable: it holds only where a never comes
endmodule
)sv";

const char* kOneAttempt = R"sv(
// t counts 0 to 7 and wraps. x and y are free. met sets with the first x and
// stays.
module top(input logic clk, input logic rst, input logic x, input logic y,
           output logic [2:0] t, output logic met);
  always_ff @(posedge clk) begin
    if (rst) begin
      t <= 3'd0;
      met <= 1'b0;
    end else begin
      t <= t + 3'd1;
      if (x) met <= 1'b1;
    end
  end

  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);

  // A strong form on each side of `or`, and beside a weak one.
  o_either:        assert property (x |-> (s_eventually y) or (s_eventually (t == 3'd0)));       // true: the counter wraps
  o_either_bad:    assert property (x |-> (s_eventually y) or (s_eventually (t == 3'd0 && y)));  // false: y need not come
  o_settles:       assert property ((always !x) or (s_eventually always met));                  // true
  o_settles_bad:   assert property ((always !x) or (s_eventually always y));                    // false: y need not stay
  o_iff_bad:       assert property ((s_eventually x) iff (s_eventually y));                     // false: one may come alone
  // What holds by lasting for ever, under `s_eventually`.
  o_until:         assert property (s_eventually ((t != 3'd7) until (t == 3'd0)));              // true
  o_until_bad:     assert property (s_eventually (x until y));                                  // false: neither need come
  // A sequence without an upper bound on its matches, strong and under `not`.
  o_open:          assert property (x |-> strong(##[1:$] (t == 3'd2) ##1 (t == 3'd3)));         // true
  o_open_bad:      assert property (x |-> strong(##[1:$] (t == 3'd2) ##1 y));                   // false
  o_not:           assert property (not ((t != 3'd0)[*1:$] ##1 1'b0));                          // true: the counter wraps
  o_not_bad:       assert property (not (y[*1:$] ##1 1'b0));                                    // false: y may stay for ever
  o_right:         assert property (x |-> 1'b1 s_until ((t == 3'd6) ##1 (t == 3'd7)));          // true
  o_right_bad:     assert property (x |-> 1'b1 s_until ((t == 3'd6) ##1 y));                    // false
  // An abort ends the attempt before its wait does.
  o_accept:        assert property (accept_on (t == 3'd5) (x |-> s_eventually (x until y)));    // true
  o_accept_bad:    assert property (accept_on (y) (x |-> s_eventually (x until y)));            // false
  o_reject_bad:    assert property (reject_on (x) ((always !y) or (s_eventually y)));           // false: x may come
  o_disabled:      assert property (disable iff (t == 3'd7) ((always !y) or (s_eventually (x && y)))); // true: disabled before it is decided
  // In an assumption: with it an x follows every y, and disables.
  a_assumed:       assume property ((always !y) or (s_eventually x));
  a_disabled:      assert property (disable iff (met) ((always !y) or (s_eventually (x && y)))); // true with the assumption only
  // In a cover: the hit is a trace without an end.
  c_either:        cover property ((always !y) or (s_eventually x));                            // covered
  c_never:         cover property ((always (t == 3'd1)) or (s_eventually (met && !x && t > 3'd7))); // unreachable
  // On the falling edge.
  f_either:        assert property (@(negedge clk) ((always !y) or (s_eventually y)));          // true
  f_either_bad:    assert property (@(negedge clk) ((always !x) or (s_eventually y)));          // false: y need not come

  // On a clock that may stop: x is 1 at each of its ticks.
  g_either:        assert property (@(posedge clk iff x) ((always !y) or (s_eventually y)));    // true
  g_either_bad:    assert property (@(posedge clk iff x) ((always !y) or (s_eventually !x)));   // false: y may come at a tick
endmodule
)sv";

const char* kSequenceOperators = R"sv(
// A go starts a run: t counts 1 to 3, or 1 to 4 when the go came with far.
// last is the last value of t in the run.
module top(input logic clk, input logic rst, input logic go, input logic far,
           output logic run, output logic [2:0] t, output logic [2:0] last);
  always_ff @(posedge clk) begin
    if (rst) begin
      t <= 3'd0;
      last <= 3'd3;
    end else if (t == 3'd0) begin
      if (go) begin
        t <= 3'd1;
        last <= far ? 3'd4 : 3'd3;
      end
    end else begin
      t <= (t == last) ? 3'd0 : t + 3'd1;
    end
  end
  assign run = (t != 3'd0);
  wire launch = (t == 3'd0) && go;

  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);

  // A repetition that may be empty: the elements around it meet.
  e_skip:        assert property ((t == 3'd3) ##1 (t == 3'd4)[*0:1] ##1 !run |-> $past(t) == last); // true
  e_skip_bad:    assert property ((t == 3'd3) ##1 (t == 3'd4)[*0:1] ##1 !run |-> $past(t) == 3'd4); // false: a run of three steps
  e_any:         assert property (launch ##1 run[*0:$] ##1 !run |-> $past(run));                    // true
  e_any_bad:     assert property (launch ##1 run[*0:$] ##1 !run |-> last == 3'd3);                  // false: a run of four steps
  // After an empty match, `|=>` asks its right side in the step of the attempt.
  e_next:        assert property ((t == 3'd4)[*0:1] |=> t <= last);                                 // true, in every step
  e_next_bad:    assert property ((t == 3'd4)[*0:1] |=> !run);                                      // false

  // Repetition of a sequence. Four run steps in a row are a run of four.
  g_twice:       assert property ((run ##1 run)[*2] |-> t == 3'd4);                                 // true
  g_range_bad:   assert property ((run ##1 run)[*1:2] |-> t == 3'd4);                               // false: it matches after two steps too
  g_right:       assert property (launch |=> (run ##1 run)[*1:2] ##1 run);                          // true: a run has three steps or more
  g_right_bad:   assert property (launch |=> (run ##1 run)[*1:2] ##1 !run);                         // false: a run of three steps

  // A range that is not at the end of the right side: one match is enough.
  m_mid:         assert property (launch |-> ##[1:2] (t == 3'd2) ##1 (t == 3'd3));                  // true
  m_mid_bad:     assert property (launch |-> ##[2:4] (t == 3'd3) ##1 !run);                         // false: a run of four steps
  m_count:       assert property (launch |-> ##1 run[*3:4] ##1 !run);                               // true
  m_count_bad:   assert property (launch |-> ##1 run[*1:2] ##1 !run);                               // false
  m_any:         assert property (launch |-> ##[1:5] run ##1 (t == 3'd3));                          // true: the second run step is followed by 3
  m_accept:      assert property (launch |-> accept_on (t == 3'd4) (##[2:4] (t == 3'd3) ##1 !run)); // true: accepted in the step of the failure

  // intersect, and, within: both sides match, on the steps their operator says.
  i_exact:       assert property ((launch ##[1:$] !run) intersect (1'b1[*5]) |-> last == 3'd3);     // true: idle four steps after the launch
  i_exact_bad:   assert property ((launch ##[1:$] !run) intersect (1'b1[*6]) |-> last == 3'd3);     // false: a run of four steps
  i_right:       assert property (launch |=> (run[*1:$] ##1 !run) intersect (1'b1[*4:5]));          // true
  i_right_bad:   assert property (launch |=> (run[*1:$] ##1 !run) intersect (1'b1[*4]));            // false: a run of four steps
  i_both:        assert property ((launch ##1 run[*3]) and (launch ##[4:5] !run) |-> !run);         // true: the match ends with the longer side
  i_both_bad:    assert property ((launch ##1 run[*3]) and (launch ##[4:5] !run) |-> last == 3'd3); // false
  i_and_right:   assert property (launch |=> (run[*3] and (1'b1 ##[3:4] !run)) ##0 !run);           // true
  i_within:      assert property (launch |-> run[*3] within (1'b1[*5]));                            // true
  i_within_bad:  assert property (launch |-> run[*4] within (1'b1[*5]));                            // false: a run of three steps
  i_inside:      assert property ((t == 3'd4) within (launch ##[4:5] !run) |-> last == 3'd4);       // true
  i_not:         assert property (not ((launch ##[1:$] !run) intersect (1'b1[*4])));                // true: a run has three steps or more
  i_not_bad:     assert property (not ((launch ##[1:$] !run) intersect (1'b1[*5])));                // false
  // The same with no upper bound on the length of a match.
  i_open:        assert property ((launch ##[1:$] run) and (launch ##1 run) |-> run);               // true: the match ends with the longer side
  i_open_bad:    assert property ((launch ##[1:$] !run) and (launch ##1 run) |-> last == 3'd3);     // false: a run of four steps
  i_inside_open: assert property ((t == 3'd4) within (launch ##1 run[*1:$] ##1 !run) |-> last == 3'd4); // true

  // first_match: only the first match is followed.
  f_first:       assert property (first_match(launch ##[1:5] run) |=> run);                         // true: the step after the first run step
  f_all_bad:     assert property (launch ##[1:5] run |=> run);                                      // false: the step after the last one
  f_right_bad:   assert property (launch |-> first_match(##[1:5] run) ##1 (t == 3'd3));             // false: t is 2 after the first run step
  f_open:        assert property (first_match(launch ##[1:$] !run) |-> $past(t) == last);          // true: the step after the run
  f_open_bad:    assert property (first_match(launch ##[1:$] !run) |-> last == 3'd3);              // false: a run of four steps

  // not strong(s): no match of s ends, however long it may wait.
  n_strong:      assert property (not strong(launch ##[1:$] (t == 3'd5)));                         // true: t stays below 5
  n_strong_bad:  assert property (not strong(launch ##[1:$] (t == 3'd4)));                         // false: a run of four steps
  n_goto:        assert property (not strong((t == 3'd5)[->1]));                                   // true

  c_four:        cover property ((run ##1 run)[*2]);                                                // covered: a run of four steps
  c_never:       cover property ((launch ##[1:$] !run) intersect (1'b1[*4]));                       // unreachable
  c_again:       cover property (first_match(launch ##[1:5] !run) ##1 run);                         // covered: a go in the step after a run

  // A right side whose matches have no upper bound on their length: an
  // attempt is followed through the places that its matches can be at.
  o_wait:        assert property (launch |-> ##[1:$] run ##1 !run);                                 // true: an attempt can always still match
  o_goto:        assert property (launch |=> (t == last)[->1] ##1 !run);                            // true
  o_goto_bad:    assert property (launch |=> (t == 3'd3)[->1] ##1 !run);                            // false: a run of four steps
  o_star:        assert property (launch |=> run[*1:$] ##1 !run);                                   // true
  o_star_bad:    assert property (launch |=> run[*1:$] ##1 (!run && last == 3'd3));                 // false: a run of four steps
  o_through:     assert property (launch |=> run throughout (t == last)[->1]);                      // true
  o_through_bad: assert property (launch |=> (t < 3'd4) throughout (t == last)[->1]);               // false: a run of four steps
  o_count:       assert property (launch |=> run[=3:4] ##1 !run);                                   // true
  o_count_bad:   assert property (launch |=> run[=3] ##1 !run);                                     // false: a fourth run step
  o_accept:      assert property (launch |=> accept_on (t == 3'd4) ((t == 3'd3)[->1] ##1 !run));    // true: accepted in the step of the failure
  o_inter:       assert property (launch |=> ((t == last)[->1] intersect run[*1:$]) ##1 !run);      // true
  o_inter_bad:   assert property (launch |=> ((t == 3'd3)[->1] intersect run[*1:$]) ##1 !run);     // false: a run of four steps
  o_within:      assert property (launch |=> (t == 3'd2) within (run[*1:$] ##1 !run));             // true
  o_within_bad:  assert property (launch |=> (t == 3'd4) within (run[*1:$] ##1 !run));             // false: a run of three steps
  o_first:       assert property (launch |-> first_match(##[1:$] !run) ##0 $past(t) == last);      // true
  o_first_bad:   assert property (launch |-> first_match(##[1:$] !run) ##0 last == 3'd3);         // false: a run of four steps

  // A choice of matches under reject_on: a run of four reaches 4 only after
  // the match, and passes 2 before it.
  m_reject:      assert property (launch |-> reject_on (t == 3'd4) (##[1:2] run ##1 run));       // true
  m_reject_bad:  assert property (launch |-> reject_on (t == 3'd2) (##[1:2] run ##1 run));       // false

  // The strong form of such a right side asks for a match, in an `or` too.
  // A long one needs few monitor bits.
  u_strong_open: assert property (launch |-> strong(##[1:$] run ##1 !run));                         // true now: the run ends
  u_or_strong_bad: assert property (launch |-> strong(##[1:$] (t == 3'd5)) or strong(##[1:$] (t == 3'd6))); // false now: the counter stops at 4
  u_long:        assert property (launch |-> ##[1:100] run ##[1:100] !run);
endmodule
)sv";

const char* kGatedClock = R"sv(
// g counts the steps where en holds: the ticks of a clock with `iff en`.
module top(input logic clk, input logic rst, input logic a, input logic b, input logic en,
           output logic [1:0] g, output logic q);
  always_ff @(posedge clk) begin
    if (rst) begin
      g <= 2'd0;
      q <= 1'b0;
    end else begin
      if (en) g <= g + 2'd1;
      q <= a;
    end
  end

  default disable iff (rst);
  sequence two_ticks; (g == 2'd0) ##2 (g == 2'd2); endsequence

  m_en:           assume property (@(posedge clk) s_eventually en);                          // en keeps coming
  // Delays, windows and past values count ticks.
  ck_step:        assert property (@(posedge clk iff en) (g == 2'd0) |=> (g == 2'd1));       // true
  ck_step_bad:    assert property (@(posedge clk) (g == 2'd0) |=> (g == 2'd1));              // false: a step without en
  ck_past:        assert property (@(posedge clk iff en) (g == 2'd2) |-> ($past(g) == 2'd1)); // true
  ck_past_bad:    assert property (@(posedge clk iff en) (g == 2'd2) |-> ($past(g) == 2'd2)); // false
  ck_seq:         assert property (@(posedge clk iff en) (g == 2'd0) ##1 1'b1 |=> (g == 2'd2)); // true
  ck_window:      assert property (@(posedge clk iff en) (g == 2'd0) |-> ##[1:2] (g == 2'd2)); // true
  ck_window_bad:  assert property (@(posedge clk iff en) (g == 2'd0) |-> ##[1:2] (g == 2'd3)); // false
  ck_cover:       cover property (@(posedge clk iff en) (g == 2'd0) ##2 (g == 2'd2));        // covered
  ck_cover_never: cover property (@(posedge clk iff en) (g == 2'd0) ##1 (g == 2'd0));        // unreachable
  // The end point of a sequence is followed from tick to tick as well.
  ck_end:         assert property (@(posedge clk iff en) (g == 2'd2) |-> two_ticks.triggered); // true
  ck_end_bad:     assert property (@(posedge clk) (g == 2'd2) |-> two_ticks.triggered);      // false: a step without en
  // What is awaited has to come at a tick.
  ck_live:        assert property (@(posedge clk iff en) s_eventually (g == 2'd3));          // true only under m_en
  ck_live_bad:    assert property (@(posedge clk iff en) s_eventually (g == 2'd3 && a));     // false: a may stay low
  ck_until:       assert property (@(posedge clk iff en) (g == 2'd0) |-> ((g != 2'd3) s_until (g == 2'd3))); // true only under m_en
  // An abort condition of the sync form is seen at the ticks.
  ck_sync_abort:  assert property (@(posedge clk iff en) sync_accept_on (g == 2'd1) ((g == 2'd0) |=> (g == 2'd3))); // true
  // A strong operator also asks for the ticks it waits for.
  // Strong forms: the ticks they wait for come under m_en. q holds the a of
  // the step before, which need not be a tick.
  ck_strong:      assert property (@(posedge clk iff en) (g == 2'd0) |-> s_nexttime (g == 2'd1));          // true
  ck_strong_bad:  assert property (@(posedge clk iff en) a |-> s_nexttime q);                               // false
  ck_always:      assert property (@(posedge clk iff en) (g == 2'd0) |-> s_always [1:2] (g != 2'd0));      // true
  ck_always_bad:  assert property (@(posedge clk iff en) a |-> s_always [1:2] q);                           // false
  ck_seq_strong:  assert property (@(posedge clk iff en) (g == 2'd0) |-> strong(##1 (g == 2'd1)));         // true
  ck_seq_strong_bad: assert property (@(posedge clk iff en) a |-> strong(##1 q));                           // false
  ck_within:      assert property (@(posedge clk iff en) (g == 2'd0) |-> s_eventually [1:2] (g == 2'd2)); // true
  ck_within_bad:  assert property (@(posedge clk iff en) a |-> s_eventually [1:2] q);                       // false
  ck_stays_bad:   assert property (@(posedge clk iff en) s_eventually always q);                            // false
  ck_not:         assert property (@(posedge clk iff en) not ((g == 2'd0) ##1 (g == 2'd0)));               // true
  ck_not_bad:     assert property (@(posedge clk iff en) not (a ##1 b));                                    // false
  // An abort condition of the other form is seen between ticks as well.
  ck_abort:       assert property (@(posedge clk iff en) accept_on (!en) (a |=> q));         // true: a step without en ends the attempt
  ck_abort_bad:   assert property (@(posedge clk iff en) accept_on (b) (a |=> q));           // false: b need not come
  ck_reject_bad:  assert property (@(posedge clk iff en) reject_on (!en) (a |=> q));         // false: a step without en fails it
  // A past value has no tick to count in the condition of the clock, nor in
  // a disable condition under it.
  ck_past_gate:   assert property (@(posedge clk iff $past(en)) a |-> a);                    // unsupported
  ck_past_off:    assert property (@(posedge clk iff en) disable iff ($rose(b)) a |-> a);    // unsupported
  // A condition that is always true gates nothing.
  ck_plain:       assert property (@(posedge clk iff 1'b1) a |=> q);                         // true
endmodule
)sv";

const char* kStateless = R"sv(
// Without a register, whatever signal a property names as its clock ticks every step.
module top(input logic clk, input logic a, output logic y);
  assign y = !a;
  k_rise: assert property (@(posedge clk) y != a);   // true
  k_fall: assert property (@(negedge clk) y != a);   // true on the falling edge too
  k_none: assert property (y != a);                  // clock missing
endmodule
)sv";

const char* kTwoClocks = R"sv(
module top(input logic clk, input logic tick, input logic d,
           output logic q, output logic r);
  always_ff @(posedge clk) q <= d;
  always_ff @(posedge tick) r <= d;
  d_one: assert property (@(posedge clk) q || !q);
  always_comb begin
    d_none: assert (q || !q);
  end
endmodule
)sv";

const char* kFallingEdge = R"sv(
// q takes d on the rising edge; n takes q on the falling edge that follows.
module top(input logic clk, input logic rst, input logic d, output logic q, output logic n);
  always_ff @(posedge clk) if (rst) q <= 1'b0; else q <= d;
  always_ff @(negedge clk) if (rst) n <= 1'b0; else n <= q;
  default disable iff (rst);
  r_follow:     assert property (@(posedge clk) !(n ^ q));          // true: on the rising edge n has caught up
  // On the falling edge q already shows the d of its clock period, and n
  // still shows the q of the period before.
  f_now:        assert property (@(negedge clk) !(q ^ d));          // true
  f_past:       assert property (@(negedge clk) n == $past(q));     // true
  f_seq:        assert property (@(negedge clk) d |=> n);           // true
  f_cover:      cover property (@(negedge clk) q && !n);            // covered
  f_follow_bad: assert property (@(negedge clk) !(n ^ q));          // false: n is one edge late
  // A liveness part on this edge is checked with the falling edge as a step
  // of its own.
  f_live:       assert property (@(negedge clk) d |-> s_eventually n); // true
  f_live_bad:   assert property (@(negedge clk) s_eventually q);    // false: d may stay low
  f_stay:       cover property (@(negedge clk) always (q && !n));   // unreachable: n follows q
  f_stay_low:   cover property (@(negedge clk) always !n);          // covered
endmodule
)sv";

const char* kAllFalling = R"sv(
// Every register is on the falling edge.
module top(input logic clk, input logic rst, input logic d, output logic q, output logic p);
  always_ff @(negedge clk) begin
    if (rst) begin
      q <= 1'b0;
      p <= 1'b0;
    end else begin
      q <= d;
      p <= q;
    end
    if (!rst) begin
      n_block: assert (!(p && !p));                       // true: an immediate assertion on that edge
    end
  end
  default disable iff (rst);
  n_step:     assert property (@(negedge clk) d |=> q);   // true
  n_step_bad: assert property (@(negedge clk) d |=> p);   // false: p is one step later
  n_rise:     assert property (@(posedge clk) q || !q);   // true
  always_comb begin
    n_comb: assert (!(q && !q));                          // true: the state is on one edge
  end
endmodule
)sv";

const char* kLatchBesideARegister = R"sv(
module top(input logic clk, input logic en, input logic d, output logic q, output logic l);
  always_ff @(posedge clk) q <= d;
  always_latch if (en) l <= d;
  l_fall: assert property (@(negedge clk) q || !q);
  always_comb begin
    l_none: assert (q || !q);
  end
endmodule
)sv";

const char* kLatchByLevel = R"sv(
module top(input logic clk, input logic en, input logic d, output logic q, output logic l);
  always_ff @(posedge clk) q <= l;
  always_latch if (!en) l <= d;
  open:     assert property (@(posedge clk) !en |-> l == d);  // true
  hold:     assert property (@(posedge clk) ##1 en |-> l == $past(l));  // true
  open_bad: assert property (@(posedge clk) l == d);          // false: en closes it
  late_bad: assert property (@(posedge clk) ##1 q == $past(d));
endmodule
)sv";

const char* kLatchClocksTheProperty = R"sv(
// The input that opens the latch clocks the property and no register: a tick
// of the property is the end of a low phase, in which the latch was open.
module top(input logic tick, input logic d, output logic l);
  always_latch if (!tick) l <= d;
  t_open: assert property (@(posedge tick) l == d);
endmodule
)sv";

const char* kLatchOnAnotherClock = R"sv(
module top(input logic clk, input logic clk2, input logic d, output logic q, output logic l);
  always_ff @(posedge clk2) q <= d;
  always_latch if (!clk2) l <= d;
  c_open: assert property (@(posedge clk) l == d);
endmodule
)sv";

const char* kLatchAlone = R"sv(
// No clocked state, and a clock that no state names: every step is a tick of it.
module top(input logic tick, input logic en, input logic g, input logic d, output logic l);
  always_latch if (en & g) l <= d;
  o_rise: assert property (@(posedge tick) l || !l);
  o_fall: assert property (@(negedge tick) l || !l);
endmodule
)sv";

const char* kVacuity = R"sv(
// A go starts a run of four steps: t counts 1 to 4.
module top(input logic clk, input logic rst, input logic go, input logic far,
           output logic run, output logic [2:0] t);
  always_ff @(posedge clk) begin
    if (rst) begin
      run <= 1'b0;
      t <= 3'd0;
    end else if (!run && go) begin
      run <= 1'b1;
      t <= 3'd1;
    end else if (run && t == 3'd4) begin
      run <= 1'b0;
      t <= 3'd0;
    end else if (run) begin
      t <= t + 3'd1;
    end
  end
  wire launch = !run && go;
  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);
  v_live:      assert property (launch |=> run);                      // the left side matches
  v_never:     assert property ((t == 3'd7) |-> far);                 // it never does: t stops at 4
  v_seq:       assert property (run[*6] |=> far);                     // nor does this sequence
  v_const:     assert property (1'b0 |-> far);                        // nor a constant
  v_bad:       assert property (launch |=> far);                      // false: no vacuity to tell
  v_plain:     assert property (t <= 3'd4);                           // not an implication
  m_near:      assume property (!far);
  v_assumed:   assert property (far |-> t == 3'd6);                   // never, by the assumption
  v_wait:      assert property ((t == 3'd6) |-> s_eventually far);    // never, with a liveness part
  v_wait_live: assert property (launch |-> s_eventually !run);
  v_gate:      assert property (@(posedge clk iff far) run |-> t != 3'd0);  // the clock never ticks
  v_gate_live: assert property (@(posedge clk iff go) run |-> t != 3'd0);
  m_never:     assume property ((t == 3'd7) |-> go);                  // an assumption is not reported
  // `rst` is 0 from the first checked step on, and `far` never holds.
  v_off:       assert property (@(posedge clk) disable iff (!rst) t > 3'd4);
  v_off_left:  assert property (@(posedge clk) disable iff (!rst) launch |=> far);
  v_off_wait:  assert property (@(posedge clk) disable iff (!far) run && go |=> s_eventually t > 3'd4);
  v_part:      assert property (@(posedge clk) disable iff (run) t == 3'd0);  // at times only
  // A condition further inside counts as well (IEEE 1800, 16.14.8).
  v_in:        assert property (launch |=> ((t == 3'd7) |-> far));    // the inner left side never matches
  v_in_live:   assert property (launch |=> ((t == 3'd1) |=> (t == 3'd2)));
  v_both:      assert property (((t == 3'd6) |-> far) and ((t == 3'd7) |-> far));  // neither side
  v_both_live: assert property (((t == 3'd6) |-> far) and (launch |=> run));       // one side is enough
  v_if:        assert property (if (t == 3'd5) far);
  v_if_live:   assert property (if (launch) nexttime run);
  v_range:     assert property (launch |=> always [0:2] ((t == 3'd6) |-> far));
  v_next:      assert property (nexttime ((t == 3'd7) |-> far));
  v_always:    assert property (always ((t == 3'd6) |-> far));
  v_until:     assert property (((t == 3'd6) |-> far) until_with (t == 3'd7));
  v_until_live: assert property ((launch |=> run) until_with (t == 3'd7));
  v_abort:     assert property (accept_on (run) (run |=> far));       // the abort comes with every match
  v_abort_live: assert property (accept_on (far) (launch |=> run));
  // Whether the left side holds takes a trace without an end: proved, and
  // nothing is told about its conditions.
  v_open:      assert property ((always (t <= 3'd4)) implies (launch |=> run));
endmodule
)sv";

const char* kDeepTrigger = R"sv(
// t counts up to 6 after a go: the property is proved in one step of
// induction, and its left side needs six steps to match.
module top(input logic clk, input logic rst, input logic go, output logic [2:0] t);
  always_ff @(posedge clk) begin
    if (rst) t <= 3'd0;
    else if (t == 3'd6) t <= 3'd0;
    else if (go || t != 3'd0) t <= t + 3'd1;
  end
  d_deep: assert property (@(posedge clk) disable iff (rst) t == 3'd6 |=> t == 3'd0);
  d_late: assert property (@(posedge clk) disable iff (t != 3'd6) t == 3'd6);
endmodule
)sv";

const char* kImmediate = R"sv(
`define TWICE(x) assert (x); assert (x);
`define HOLDS(x) assert (x);
module low(input logic [1:0] v);
  always_comb begin
    lo_ok: assert (v <= 2'd3);
  end
endmodule
// A go starts a run of four steps: t counts 1 to 4.
module top #(parameter int N = 2)
           (input logic clk, input logic rst, input logic arst_n, input logic go,
            input logic far, input logic [3:0] a,
            output logic run, output logic [2:0] t, output logic [3:0] held);
  always_ff @(posedge clk) begin
    if (rst) begin
      run <= 1'b0;
      t <= 3'd0;
    end else if (!run && go) begin
      run <= 1'b1;
      t <= 3'd1;
    end else if (run && t == 3'd4) begin
      run <= 1'b0;
      t <= 3'd0;
    end else if (run) begin
      t <= t + 3'd1;
    end
    // In a clocked block: checked at each clock edge that reaches it, on the
    // values the edge samples.
    if (!rst) begin
      i_ff:      assert (t <= 3'd4);                  // true
      i_ff_bad:  assert (t <= 3'd2);                  // false
      if (far) i_ff_assume: assume (!go);
      if (run) i_ff_cover: cover (t == 3'd4);         // covered
    end
  end
  // The clock of a block with an asynchronous reset is the edge that the
  // block does not read.
  always_ff @(posedge clk or negedge arst_n) begin
    if (!arst_n) held <= 4'd0;
    else begin
      held <= a;
      i_async:     assert (arst_n);                   // true: reached out of reset only
      i_async_bad: assert (held == a);                // false: held is one step late
    end
  end
  // A name written with its path is the same signal.
  logic [3:0] kept;
  always_ff @(posedge clk or negedge arst_n) begin
    if (!top.arst_n) kept <= 4'd0;
    else kept <= a;
    i_path: assert (kept <= 4'd15);                   // true
  end
  // In a block without a clock: checked in every step.
  logic [2:0] left;
  always_comb begin
    left = 3'd4 - t;
    i_comb:       assert (left <= 3'd4);              // true
    i_comb_bad:   assert (left != 3'd1);              // false: t reaches 3
    if (run) begin
      i_then:     assert (t != 3'd0);                 // true
    end else begin
      i_else_bad: assert (t == 3'd0 && !go);          // false: go is free
    end
    case (t)
      3'd0:       i_item:     assert (!run);          // true
      3'd1, 3'd2: i_item_bad: assert (!run);          // false
      3'd7:       i_dead:     assert (far);           // true, and never reached
      default:    i_default:  assert (run);           // true
    endcase
    i_hit:      cover (t == 3'd4);                    // covered
    i_miss:     cover (t == 3'd6);                    // unreachable
    i_deferred: assert #0 (t != 3'd5);                // true
    i_final:    assert final (t != 3'd6);             // true
    // Two assertions from one macro, and one macro used twice.
    `TWICE(t != 3'd7)
    `HOLDS(t <= 3'd4)
    if (run) begin
      `HOLDS(t == 3'd1)
    end
  end
  always @* begin
    i_star: assert (left + t == 3'd4);                // true
  end
  i_module: assert #0 (left <= 3'd4);                 // true: a deferred assertion of the module
  // The same label in two blocks, no label, a generate loop, a lower module.
  always_comb begin : first
    twin: assert (t <= 3'd4);
  end
  always_comb begin : second
    twin: assert (left <= 3'd4);
  end
  always_comb assert (t != 3'd6);
  for (genvar g = 0; g < N; g++) begin : gen
    always_comb begin
      i_gen: assert (!t[g] || run);
    end
  end
  low u_low(.v(t[1:0]));
  // The assumption of the clocked block holds for every property: after a
  // go with far no run starts.
  c_far: assert property (@(posedge clk) disable iff (rst) far && !run |=> !run);
  // An initial block is not a check of the design.
  initial begin
    i_initial: assert (N > 0);
  end
endmodule
)sv";

const char* kImmediateEdges = R"sv(
module top(input logic clk, input logic rst, input logic [3:0] a, input logic en,
           output logic [3:0] q, output logic [3:0] f, output logic [3:0] g);
  always_ff @(posedge clk) begin
    if (rst) q <= 4'd0;
    else if (en) q <= a;
  end
  // A block on the falling edge sees q as the rising edge of the same clock
  // period left it.
  always_ff @(negedge clk) begin
    if (rst) f <= 4'd0;
    else f <= q;
    if (!rst) begin
      e_fall:     assert (!en || q == a);   // true
      e_fall_bad: assert (f == q);          // false: f is one edge late
    end
  end
  // The condition of an event control is one more condition to reach it.
  always_ff @(posedge clk iff en) begin
    g <= a;
    e_iff:     assert (en);                 // true
    e_iff_bad: assert (a != 4'd9);          // false
  end
  // With state on both clock edges, a step does not show every value that a
  // block without a clock sees.
  always_comb begin
    e_none: assert (q <= 4'd15);
  end
endmodule
)sv";

const char* kImmediateCase = R"sv(
module top(input logic clk, input logic rst, input logic [3:0] a, input logic en,
           output logic [3:0] q);
  always_ff @(posedge clk) begin
    if (rst) q <= 4'd0;
    else if (en) q <= a;
  end
  logic [1:0] s;
  assign s = a[1:0];
  logic signed [2:0] sg;
  assign sg = a[2:0];
  always_comb begin
    // The selector is as wide as the widest item: s + 1 is 4 when s is 3.
    case (s + 2'd1)
      3'd4:    w_wide: assert (s == 2'd3);
      3'd0:    w_dead: assert (1'b0);
      default: w_rest: assert (s != 2'd3);
    endcase
    // The first item that matches is taken; an item may repeat a value.
    case (a)
      4'd1, 4'd2: w_first:   assert (a == 4'd1 || a == 4'd2);
      4'd2, 4'd3: w_second:  assert (a == 4'd3);
      default:    w_default: assert (a == 4'd0 || a > 4'd3);
    endcase
    // A default written first is still the last choice.
    case (a[1:0])
      default: w_default_first: assert (a[1:0] != 2'd1);
      2'd1:    w_one:           assert (a[0]);
    endcase
    // Signed items are compared as signed values.
    case (sg)
      -3'sd1:  w_minus:  assert (a[2:0] == 3'b111);
      default: w_signed: assert (a[2:0] != 3'b111);
    endcase
    // A selector that is a constant, and items that are signals.
    case (1'b1)
      a[3]:    w_hot3: assert (a >= 4'd8);
      a[2]:    w_hot2: assert (a >= 4'd4 && a < 4'd8);
      default: w_cold: assert (a < 4'd4);
    endcase
    // Conditions inside conditions.
    if (en) begin
      if (a[0]) begin
        case (a[3:1])
          3'd7: w_nested: assert (a == 4'd15 && en);
          default: ;
        endcase
      end else w_nested_else: assert (!a[0] && en);
    end else if (a == 4'd5) w_else_if: assert (!en && a[2]);
    else w_else_else: assert (!en && a != 4'd5);
  end
endmodule
)sv";

const char* kImmediateRefused = R"sv(
module leaf(input logic clk, input logic d, output logic held);
  always_ff @(posedge clk) held <= d;
endmodule
module top(input logic clk, input logic rst, input logic [3:0] a, input logic en,
           output logic [3:0] q, output logic [3:0] w, output logic [3:0] n,
           output logic below);
  always_ff @(posedge clk) begin
    if (rst) q <= 4'd0;
    else if (en) q <= a;
  end
  function automatic logic odd(input logic [3:0] x); return ^x; endfunction
  function automatic logic [3:0] next(input logic [3:0] x); return x + 4'd1; endfunction

  // A variable that the block assigns has a value of its own where the
  // assertion reads it.
  logic [3:0] tmp;
  always_ff @(posedge clk) begin
    tmp = next(a);
    i_blocking: assert (tmp != a);
  end
  logic [3:0] up;
  always_ff @(posedge clk) begin
    up = a;
    up++;
    i_increment: assert (up != a);
  end
  logic [3:0] far;
  logic [3:0] kept;
  always_ff @(posedge clk) begin
    top.far = a;                                      // the same variable, named with its path
    kept <= far;
    i_path: assert (far == a);
  end
  always_comb begin
    x_before: assert (w != 4'd15);
    w = en ? a : q;
    x_after:  assert (w == a || w == q);              // true: read after its assignment
  end
  always @* begin
    n <= a;
    x_nonblocking: assert (n == a);
  end
  // Statements around the assertion that are not `if`, `case` or `begin`.
  logic [3:0] m;
  always_comb begin
    m = a & q;
    for (int i = 0; i < 4; i++) begin
      i_loop: assert (!(m[i] && !a[i]));
    end
    casez (a)
      4'b1???: i_casez: assert (a[3]);                // true: a wildcard case selects like any case
      default: ;
    endcase
    x_outer: assert (m <= a) else begin               // true
      i_action: assert (1'b0);
    end
    if (a matches 4'd3) i_pattern: assert (a == 4'd3); // true: so does a pattern
  end
  always @(posedge clk) begin
    fork
      x_fork: assert (a == a);
    join
  end
  // What the assertion or a condition around it cannot read.
  logic [3:0] i;
  always_comb begin
    i = a;
    if (i++ == 4'd3) begin
      x_side: assert (a == 4'd3);
    end
    i_call: assert (odd(a) == ^a);                    // a function is run on its arguments
  end
  always_ff @(posedge clk) begin
    if (a inside {4'd1, 4'd2}) x_inside: assert (a < 4'd3);   // true
    i_past: assert (q == $past(a) || 1'b1);
  end
  // Blocks without one clock edge to run on.
  always @(a or q) begin
    i_list: assert (a == a);
  end
  always @(clk) begin
    i_level: assert (a == a);
  end
  always @(edge clk) begin
    i_edge: assert (a == a);
  end
  always @(posedge clk or posedge en) begin
    i_two: assert (a == a);
  end
  always begin
    @(posedge clk);
    i_first: assert (a == a);                         // its wait comes first
  end
  always begin
    x_bare: assert (a == a);
    @(posedge clk);
  end
  always #5 begin
    x_delay: assert (a == a);
  end
  // A signal of an instance below and an element of an unpacked array are
  // read like a signal of the module.
  leaf child(.clk(clk), .d(a[0]), .held(below));
  logic [3:0] store [1:0];
  always_ff @(posedge clk) store[en] <= a;
  always_comb begin
    i_below: assert (child.held == below);
    if (child.held) i_below_if: assert (below);
    i_store: assert (store[en] == store[en]);
  end
endmodule
)sv";

const char* kImmediateSelections = R"sv(
// Immediate assertions selected by a wildcard case, by `case inside` and by
// a condition with a pattern.
module top(input logic clk, input logic [3:0] a, input logic en, output logic [3:0] r);
  always_ff @(posedge clk) r <= a;
  always_comb begin
    casez (a)
      4'b1???: i_z3: assert (a >= 4'd8);
      4'b01??: i_z2: assert (a >= 4'd4 && a < 4'd8);
      4'b001?: bad_z1: assert (a == 4'd2);            // false: 3 is selected too
      default: i_z0: assert (a < 4'd2);
    endcase
  end
  always_comb begin
    casex (a)
      4'b1xxx: i_x3: assert (a[3]);
      4'bz1zz: i_x2: assert (!a[3] && a[2]);
      default: i_x0: assert (a < 4'd4);
    endcase
  end
  // In `casez` an x of an item is no wildcard, and no bit of the design is x.
  always_comb begin
    casez (a)
      4'b1xxx: i_zx_never: assert (1'b0);             // true: never selected
      default: bad_zx: assert (!a[3]);                // false: 8 and above come here
    endcase
  end
  // So is an x of an item of a plain case.
  always_comb begin
    case (a)
      4'b1x00: i_x_never: assert (1'b0);              // true: never selected
      default: bad_x_rest: assert (a != 4'd12);       // false: 12 comes here
    endcase
  end
  always_comb begin
    case (a) inside
      4'd1, [4'd4:4'd6]: i_in1: assert (a == 4'd1 || a == 4'd4 || a == 4'd5 || a == 4'd6);
      4'b1?1?: i_in2: assert (a[3] && a[1]);
      default: bad_in0: assert (a != 4'd0);           // false: 0 is in no item
    endcase
  end
  always_comb begin
    if (a matches 4'd5 &&& en) i_pat: assert (a[0] && en);
    else i_pat_else: assert (a != 4'd5 || !en);
    if (a matches 4'd5) bad_pat: assert (en);         // false: the pattern says nothing about en
  end
  always_ff @(posedge clk) begin
    casez (r)
      4'b1???: i_ff: assert (r[3]);
      default: i_ff0: assert (!r[3]);
    endcase
  end
endmodule
)sv";

const char* kNames = R"sv(
module leaf(input logic clk, input logic a, output logic q);
  always_ff @(posedge clk) q <= a;
  assert property (@(posedge clk) a |=> q); assert property (@(posedge clk) !a |=> !q);
endmodule
module top(input logic clk, input logic x, output logic y);
  leaf \u/v (.clk, .a(x), .q(y));
endmodule
)sv";

const char* kDeepInduction = R"sv(
// Counts 0, 1, 2, 0, ... The values above 2 are never reached, but from them
// the counter climbs to 63, so a short induction proves nothing.
module top(input logic clk, input logic rst, output logic [5:0] c);
  always_ff @(posedge clk) begin
    if (rst) c <= 6'd0;
    else if (c == 6'd2) c <= 6'd0;
    else c <= c + 6'd1;
  end
  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);
  n_top: assert property (c != 6'd63);
endmodule
)sv";

const char* kAssumedHistory = R"sv(
module top(input logic clk, input logic rst, input logic d, output logic q);
  always_ff @(posedge clk) q <= rst ? 1'b0 : d;
  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);
  m_hold: assume property ($past(d) |-> d);           // once high, d stays high
  a_stay: assert property (q |=> q);                  // true only under m_hold
  m_often: assume property (s_eventually d);          // d is high again and again
  l_rise: assert property (q |=> s_eventually d);     // true: the same event is awaited twice
endmodule
)sv";

const char* kHollow = R"sv(
// w reads a variable of two-state bits that nothing sets, behind a gate.
module top(input logic clk, input logic a, output logic q);
  bit low;
  logic w;
  assign w = a | low;
  always_ff @(posedge clk) q <= a;
  a_copy: assert property (@(posedge clk) a |=> q);   // true
  a_open: assert property (@(posedge clk) w || !w);   // reads `low`
endmodule
)sv";

// What nothing drives, behind the logic that the properties read. A variable
// of four-state bits that nothing sets, an input port left open and each
// output of a module without a body have any value in every step. A
// constant variable and a supply net keep their value. A free variable of a
// checker has any value, also for the logic of the checker.
const char* kUndrivenBehindLogic = R"sv(
module stub(input logic a, output logic y);
endmodule
module gate(input logic a, input logic b, output logic y, output logic idle);
  assign y = a & b;
endmodule
checker any_bit(event tick, logic a, output logic o);
  rand bit pick;
  logic kept = 1'b0;
  always_ff @tick kept <= pick;
  assign o = pick & a;
  p_free_low: assert property (@tick !a |-> !o);
  f_free_bad: assert property (@tick !kept);
endchecker
module top(input logic clk, input logic a, output logic q, output logic r);
  logic loose, from_stub, gated, idle, o;
  const logic [3:0] six = 4'd6;
  supply1 high;
  supply0 low;
  stub u_stub(.a(a), .y(from_stub));
  gate u_gate(.a(a), .b(), .y(gated), .idle(idle));
  any_bit u_any(posedge clk, a, o);
  always_ff @(posedge clk) begin
    q <= a & loose;
    r <= (a & high) | low;
  end
  default clocking cb @(posedge clk); endclocking
  p_loose_low:  assert property (!a |=> !q);
  f_loose_bad:  assert property (a |=> q);
  c_loose:      cover property (a ##1 q);
  p_stub:       assert property (from_stub || !from_stub);
  f_stub_bad:   assert property (!(from_stub ^ a));
  c_stub:       cover property (from_stub ##1 !from_stub);
  p_open_low:   assert property (!a |-> !gated);
  f_open_bad:   assert property (a |-> gated);
  c_idle:       cover property (idle);
  p_const:      assert property (six == 4'd6);
  p_const_gate: assert property (((six & {4{a}}) == 4'd6) == a);
  p_supply:     assert property (a |=> r);
  p_supply_low: assert property (!a |=> !r);
  f_const_bad:  assert property (six[0]);
endmodule
)sv";

const char* kFloating = R"sv(
module top(input logic clk, input logic a, output logic q);
  logic floating;
  always_ff @(posedge clk) q <= a;
  a_float: assert property (@(posedge clk) floating || !floating);
endmodule
)sv";

const char* kReadLoop = R"sv(
// The array is read at the address that this very read returns.
module top(input logic clk, input logic we, input logic [1:0] wsel,
           input logic [1:0] wval, output logic [1:0] rval);
  logic [1:0] store [3:0];
  always_ff @(posedge clk) if (we) store[wsel] <= wval;
  assign rval = store[rval];
  a_any: assert property (@(posedge clk) we || !we);
endmodule
)sv";

}  // namespace

class PropertyExpressionTests : public ::testing::Test {
 protected:
  void TearDown() override { BoolExprCache::destroy(); }
};

TEST_F(PropertyExpressionTests, ParsesAtomsAndLists) {
  const auto term = parsePropertyTerm(" (implies (leaf 0)\n (concat (1 $ (leaf 1))))");
  ASSERT_FALSE(term.isAtom);
  EXPECT_EQ("implies", term.op());
  ASSERT_EQ(3u, term.items.size());
  EXPECT_EQ("leaf", term.items[1].op());
  const auto& element = term.items[2].items[1];
  // A concat element starts with its delay range, not with an operator.
  ASSERT_EQ(3u, element.items.size());
  EXPECT_EQ("1", element.items[0].atom);
  EXPECT_EQ("$", element.items[1].atom);
  EXPECT_EQ("leaf", element.items[2].op());
  EXPECT_TRUE(parsePropertyTerm("x").isAtom);
}

TEST_F(PropertyExpressionTests, RejectsMalformedText) {
  for (const char* text : {"", "(", "(leaf 0", ")", "()", "(leaf 0) x", "(a (b)"}) {
    EXPECT_THROW(parsePropertyTerm(text), std::invalid_argument) << text;
  }
}

TEST_F(PropertyExpressionTests, BooleanPropertiesNeedNoMonitor) {
  for (const char* expression :
       {"(leaf 0)", "(not (leaf 0))", "(implies (leaf 0) (leaf 1))",
        "(and (leaf 0) (or (leaf 1) (leaf 0)))", "(if (leaf 0) (leaf 1) (leaf 0))",
        "(iff (leaf 0) (leaf 1))", "(concat (0 0 (leaf 0)))"}) {
    const auto compiled = compile(expression, 2);
    EXPECT_TRUE(compiled.supported()) << expression;
    EXPECT_TRUE(compiled.monitor.empty()) << expression;
  }
  // a |-> b is violated exactly where a holds and b does not.
  EXPECT_EQ("0100", violations("(implies (leaf 0) (leaf 1))", {"1100", "1011"}));
  EXPECT_EQ("0110", violations("(iff (leaf 0) (leaf 1))", {"1100", "1010"}));
  EXPECT_EQ("1001", violations("(if (leaf 0) (leaf 1) (not (leaf 1)))", {"1100", "0101"}));
}

TEST_F(PropertyExpressionTests, ImplicationDelaysAndExactSequences) {
  // a |=> b
  EXPECT_EQ("0100", violations("(implies_next (leaf 0) (leaf 1))", {"1010", "0001"}));
  // a |-> ##2 b
  EXPECT_EQ("00100", violations("(implies (leaf 0) (concat (2 2 (leaf 1))))",
                                {"10100", "00001"}));
  // a |=> b ##1 c: the attempt dies at its first failing step.
  EXPECT_EQ("010000", violations(
                          "(implies_next (leaf 0) (concat (0 0 (leaf 1)) (1 1 (leaf 2))))",
                          {"100000", "000000", "000000"}));
  EXPECT_EQ("001000", violations(
                          "(implies_next (leaf 0) (concat (0 0 (leaf 1)) (1 1 (leaf 2))))",
                          {"100000", "010000", "000000"}));
  EXPECT_EQ("000000", violations(
                          "(implies_next (leaf 0) (concat (0 0 (leaf 1)) (1 1 (leaf 2))))",
                          {"100000", "010000", "001000"}));
  // Overlapping attempts are tracked independently.
  EXPECT_EQ("00010", violations("(implies (leaf 0) (concat (2 2 (leaf 1))))",
                                {"11000", "00100"}));
  // b[*2] ##1 c in a consequent.
  const char* repetition =
      "(implies_next (leaf 0) (concat (0 0 (repeat consecutive 2 2 (leaf 1))) (1 1 (leaf 2))))";
  EXPECT_EQ("00000", violations(repetition, {"10000", "01100", "00010"}));
  EXPECT_EQ("00100", violations(repetition, {"10000", "01000", "00010"}));
  EXPECT_EQ("00010", violations(repetition, {"10000", "01100", "00000"}));
  // nexttime [2]
  EXPECT_EQ("00100", violations("(implies (leaf 0) (nexttime 2 2 (leaf 1)))",
                                {"10000", "11011"}));
  // s_nexttime is nexttime: a trace never ends.
  EXPECT_EQ("0100", violations("(implies (leaf 0) (s_nexttime (leaf 1)))", {"1010", "0001"}));
  EXPECT_EQ("00100", violations("(implies (leaf 0) (s_nexttime 2 2 (leaf 1)))",
                                {"10000", "11011"}));
}

TEST_F(PropertyExpressionTests, BoundedWindowFailsAtItsDeadline) {
  const char* window = "(implies (leaf 0) (concat (1 3 (leaf 1))))";
  EXPECT_EQ("000100", violations(window, {"100000", "000000"}));
  EXPECT_EQ("000000", violations(window, {"100000", "000100"}));
  EXPECT_EQ("000000", violations(window, {"100000", "010000"}));
  // The operand at the start step itself is outside a ##[1:3] window.
  EXPECT_EQ("000100", violations(window, {"100000", "100010"}));
  // Two attempts served by one match, and a later one that is not served.
  EXPECT_EQ("000000", violations(window, {"110000", "000100"}));
  EXPECT_EQ("000001", violations(window, {"101000", "010000"}));
  // A weak unbounded wait can never be violated.
  EXPECT_EQ("000000", violations("(implies (leaf 0) (concat (1 $ (leaf 1))))",
                                 {"100000", "000000"}));
  // eventually [1:3] b and s_eventually [1:3] b are that window.
  for (const char* op : {"eventually", "s_eventually"}) {
    const std::string ranged = std::string("(implies (leaf 0) (") + op + " 1 3 (leaf 1)))";
    EXPECT_EQ("000100", violations(ranged, {"100000", "000000"})) << op;
    EXPECT_EQ("000000", violations(ranged, {"100000", "000100"})) << op;
    EXPECT_EQ("000001", violations(ranged, {"101000", "010000"})) << op;
    EXPECT_TRUE(compile(ranged, 2).obligations.empty()) << op;
  }
  // A range of one step is an exact delay, and [0:0] is the operand itself.
  EXPECT_EQ("00100", violations("(implies (leaf 0) (s_eventually 2 2 (leaf 1)))",
                                {"10000", "11011"}));
  EXPECT_EQ("1000", violations("(implies (leaf 0) (s_eventually 0 0 (leaf 1)))",
                               {"1100", "0100"}));
}

TEST_F(PropertyExpressionTests, AntecedentSequencesMatchEveryAlternative) {
  // a ##1 b |-> c
  EXPECT_EQ("0100", violations("(implies (concat (0 0 (leaf 0)) (1 1 (leaf 1))) (leaf 2))",
                               {"1000", "0100", "0000"}));
  // a ##[1:2] b |-> c: both delays trigger.
  EXPECT_EQ("0110", violations("(implies (concat (0 0 (leaf 0)) (1 2 (leaf 1))) (leaf 2))",
                               {"1000", "0110", "0000"}));
  // a ##[1:$] b |-> c: every later b triggers.
  EXPECT_EQ("00101", violations("(implies (concat (0 0 (leaf 0)) (1 $ (leaf 1))) (leaf 2))",
                                {"10000", "10101", "00000"}));
  // a[*2] |=> b and a[*2:$] |=> b
  EXPECT_EQ("00110", violations("(implies_next (repeat consecutive 2 2 (leaf 0)) (leaf 1))",
                                {"11100", "00000"}));
  EXPECT_EQ("00010", violations("(implies_next (repeat consecutive 3 $ (leaf 0)) (leaf 1))",
                                {"11100", "00000"}));
  // a[->2] |-> b: only the second occurrence triggers.
  EXPECT_EQ("00010", violations("(implies (repeat goto 2 2 (leaf 0)) (leaf 1))",
                                {"01010", "00000"}));
  // not (a ##1 b): violated where the sequence matches.
  EXPECT_EQ("0100", violations("(not (concat (0 0 (leaf 0)) (1 1 (leaf 1))))",
                               {"1010", "0100"}));
}

TEST_F(PropertyExpressionTests, UntilAndAlways) {
  const char* until = "(implies (leaf 0) (until (leaf 1) (leaf 2)))";
  EXPECT_EQ("00100", violations(until, {"10000", "11000", "00000"}));
  EXPECT_EQ("00000", violations(until, {"10000", "11000", "00100"}));
  // Released in the start step: nothing is required of the left side.
  EXPECT_EQ("00000", violations(until, {"10000", "00000", "10000"}));
  const char* untilWith = "(implies (leaf 0) (until_with (leaf 1) (leaf 2)))";
  EXPECT_EQ("00100", violations(untilWith, {"10000", "11000", "00100"}));
  EXPECT_EQ("00000", violations(untilWith, {"10000", "11100", "00100"}));
  // a |-> always b: b must hold from the start step on.
  EXPECT_EQ("00011", violations("(implies (leaf 0) (always (leaf 1)))",
                                {"01000", "01100"}));
  // a |-> always [1:2] b: b must hold one step and two steps after a.
  const char* ranged = "(implies (leaf 0) (always 1 2 (leaf 1)))";
  EXPECT_EQ("00000", violations(ranged, {"10000", "01100"}));
  EXPECT_EQ("00100", violations(ranged, {"10000", "01000"}));
  EXPECT_EQ("01000", violations(ranged, {"10000", "10111"}));
  // Overlapping attempts share the two registers.
  EXPECT_EQ("00010", violations(ranged, {"11000", "01100"}));
  EXPECT_EQ(2u, compile(ranged, 2).monitor.size());
  // The strong form is the same: every step of the range exists.
  EXPECT_EQ("00100", violations("(implies (leaf 0) (s_always 1 2 (leaf 1)))",
                                {"10000", "01000"}));
  // a |-> always [2:$] b: from two steps after a on.
  EXPECT_EQ("00101", violations("(implies (leaf 0) (always 2 $ (leaf 1)))",
                                {"10000", "00010"}));

  // The strong until forms keep the monitor and add that the right side comes.
  const char* strongUntil = "(implies (leaf 0) (s_until (leaf 1) (leaf 2)))";
  EXPECT_EQ("00100", violations(strongUntil, {"10000", "11000", "00000"}));
  EXPECT_EQ("00000", violations(strongUntil, {"10000", "11000", "00100"}));
  auto compiled = compile(strongUntil, 3);
  ASSERT_EQ(1u, compiled.obligations.size());
  EXPECT_EQ(BoolExpr::Var(kLeafVarBase), compiled.obligations[0].trigger);
  EXPECT_EQ(BoolExpr::Var(kLeafVarBase + 2), compiled.obligations[0].target);
  EXPECT_EQ(1u, compiled.monitor.size());
  compiled = compile("(implies (leaf 0) (s_until_with (leaf 1) (leaf 2)))", 3);
  EXPECT_EQ("00100", simulate(compiled, {"10000", "11000", "00100"}));
  EXPECT_EQ("00000", simulate(compiled, {"10000", "11100", "00100"}));
  ASSERT_EQ(1u, compiled.obligations.size());
  EXPECT_EQ(BoolExpr::Var(kLeafVarBase + 2), compiled.obligations[0].target);
  EXPECT_TRUE(compile(until, 3).obligations.empty());
  EXPECT_TRUE(compile(untilWith, 3).obligations.empty());
}

TEST_F(PropertyExpressionTests, CoverReportsSequenceMatches) {
  auto compiled = compile("(concat (0 0 (leaf 0)) (1 1 (leaf 1)))", 2, true);
  ASSERT_TRUE(compiled.supported());
  EXPECT_EQ("0100", simulate(compiled, {"1010", "0100"}));
  // An implication counts where both sides match: its left side alone is no
  // hit.
  compiled = compile("(implies (leaf 0) (leaf 1))", 2, true);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_EQ("0100", simulate(compiled, {"1100", "0110"}));
  // a ##1 a |=> b ##1 b.
  compiled = compile(
      "(implies_next (concat (0 0 (leaf 0)) (1 1 (leaf 0))) (concat (0 0 (leaf 1)) (1 1 (leaf 1))))",
      2, true);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_EQ("00010", simulate(compiled, {"11000", "00110"}));
  EXPECT_EQ("00000", simulate(compiled, {"11000", "00100"}));
  // A left side with several matches for one start: every one of them has
  // to be followed, and one of them has to come. The hit shows on the step
  // from which no later match can change that.
  compiled =
      compile("(implies (concat (0 0 (leaf 0)) (1 2 (leaf 0))) (leaf 1))", 2, true);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_TRUE(compiled.obligations.empty());
  EXPECT_EQ("00010", simulate(compiled, {"11100", "00100"}));
  EXPECT_EQ("00110", simulate(compiled, {"11100", "01100"}));
  // A property on the right.
  compiled = compile("(implies (leaf 0) (nexttime (leaf 1)))", 2, true);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_EQ("01000", simulate(compiled, {"10100", "01000"}));
  // `until` also holds when the left side lasts for ever, which no step
  // shows: one attempt is followed, and a hit is a trace without an end on
  // which it begins and never fails.
  compiled = compile("(until (leaf 0) (leaf 1))", 2, true);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_EQ(1u, compiled.obligations.size());
  EXPECT_EQ(1u, compiled.choices.size());
  EXPECT_EQ("000", simulate(compiled, {"110", "001"}));
  const char* const lasting = "(until (leaf 0) (leaf 1))";
  EXPECT_TRUE(failsByWaiting(lasting, {"111", "000"}, 0, true));
  EXPECT_TRUE(failsByWaiting(lasting, {"110", "001"}, 0, true));
  EXPECT_TRUE(failsByWaiting(lasting, {"011", "000"}, 1, true));
  EXPECT_FALSE(failsByWaiting(lasting, {"110", "000"}, 0, true));
  EXPECT_FALSE(failsByWaiting(lasting, {"000", "000"}, 0, true));
  // What makes the attempt not vacuous must be seen on that trace too.
  const char* const implied = "(always (implies_next (leaf 0) (leaf 1)))";
  EXPECT_TRUE(failsByWaiting(implied, {"100", "010"}, 2, true));
  EXPECT_TRUE(failsByWaiting(implied, {"010", "001"}, 0, true));
  EXPECT_FALSE(failsByWaiting(implied, {"000", "010"}, 0, true));
  EXPECT_FALSE(failsByWaiting(implied, {"100", "000"}, 0, true));
  // A property that is not a safety property: its negation is followed for
  // one attempt.
  const char* const either = "(or (always (leaf 0)) (s_eventually (leaf 1)))";
  ASSERT_TRUE(compile(either, 2, true).supported());
  EXPECT_TRUE(failsByWaiting(either, {"11", "00"}, 0, true));
  EXPECT_TRUE(failsByWaiting(either, {"00", "01"}, 0, true));
  EXPECT_FALSE(failsByWaiting(either, {"10", "00"}, 0, true));
  // On a clock that may stop the same holds at its ticks. When that clock
  // stops for good, the left side lasts: a hit, if the attempt began well.
  EXPECT_TRUE(failsByWaitingAtTicks(lasting, {"111", "000"}, 0, true));
  EXPECT_TRUE(failsByWaitingAtTicks(either, {"11", "00"}, 0, true));
  EXPECT_FALSE(failsByWaitingAtTicks(lasting, {"110", "000"}, 0, true));
  const char* const lastingAtTicks = "(clock_iff (leaf 2) (until (leaf 0) (leaf 1)))";
  EXPECT_TRUE(failsByWaiting(lastingAtTicks, {"100", "000", "100"}, 1, true));
  EXPECT_FALSE(failsByWaiting(lastingAtTicks, {"000", "000", "100"}, 1, true));
  // An abort that comes with the match of the left side leaves nothing that
  // is not vacuous.
  compiled = compile("(accept_on (leaf 0) (implies_next (leaf 0) (leaf 1)))", 2, true);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_EQ("00000", simulate(compiled, {"10100", "01010"}));
  compiled = compile("(accept_on (leaf 2) (implies_next (leaf 0) (leaf 1)))", 3, true);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_EQ("01000", simulate(compiled, {"10100", "01000", "00010"}));
}

TEST_F(PropertyExpressionTests, StrongEventuallyBecomesAnObligation) {
  // a |-> s_eventually b: no finite trace violates it.
  auto compiled = compile("(implies (leaf 0) (s_eventually (leaf 1)))", 2);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_EQ("0000", simulate(compiled, {"1100", "0000"}));
  EXPECT_TRUE(compiled.monitor.empty());
  ASSERT_EQ(1u, compiled.obligations.size());
  EXPECT_EQ(BoolExpr::Var(kLeafVarBase), compiled.obligations[0].trigger);
  EXPECT_EQ(BoolExpr::Var(kLeafVarBase + 1), compiled.obligations[0].target);
  // a |=> s_eventually b: the obligation starts one step later.
  compiled = compile("(implies_next (leaf 0) (s_eventually (leaf 1)))", 2);
  ASSERT_EQ(1u, compiled.obligations.size());
  ASSERT_EQ(1u, compiled.monitor.size());
  EXPECT_EQ(BoolExpr::Var(compiled.monitor[0].var), compiled.obligations[0].trigger);
  // A safety part next to it is still reported step by step.
  compiled = compile("(implies (leaf 0) (and (leaf 1) (s_eventually (leaf 1))))", 2);
  EXPECT_EQ("0100", simulate(compiled, {"1100", "1011"}));
  EXPECT_EQ(1u, compiled.obligations.size());
  EXPECT_TRUE(compile("(implies (leaf 0) (leaf 1))", 2).obligations.empty());

  // a |-> s_eventually [2:$] b: the obligation starts two steps later.
  compiled = compile("(implies (leaf 0) (s_eventually 2 $ (leaf 1)))", 2);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_EQ("0000", simulate(compiled, {"1100", "0000"}));
  ASSERT_EQ(2u, compiled.monitor.size());
  ASSERT_EQ(1u, compiled.obligations.size());
  EXPECT_EQ(BoolExpr::Var(compiled.monitor[1].var), compiled.obligations[0].trigger);
  EXPECT_EQ(BoolExpr::Var(kLeafVarBase + 1), compiled.obligations[0].target);

  // A sequence with a choice of matches under it is followed for one
  // attempt: s_eventually (a ##[1:2] b) fails on a loop without a match.
  const char* choice = "(s_eventually (concat (0 0 (leaf 0)) (1 2 (leaf 1))))";
  EXPECT_FALSE(failsByWaiting(choice, {"1000", "0010"}, 0));
  EXPECT_TRUE(failsByWaiting(choice, {"1000", "0001"}, 0));
  // On a clock that may stop it reads the ticks of that clock. When the
  // clock stops for good, a match under way holds by waiting, as a weak
  // sequence does; without one begun, the attempt fails.
  EXPECT_FALSE(failsByWaitingAtTicks(choice, {"1000", "0010"}, 0));
  EXPECT_TRUE(failsByWaitingAtTicks(choice, {"1000", "0001"}, 0));
  const std::string choiceAtTicks = std::string("(clock_iff (leaf 2) ") + choice + ")";
  EXPECT_FALSE(failsByWaiting(choiceAtTicks, {"1100", "0100", "1000"}, 1));
  EXPECT_TRUE(failsByWaiting(choiceAtTicks, {"0100", "0100", "1000"}, 1));
  // In a cover it is a hit on the step that shows the operand, and nothing
  // is owed.
  compiled = compile("(s_eventually (leaf 0))", 1, true);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_TRUE(compiled.obligations.empty());
  EXPECT_EQ("0010", simulate(compiled, {"0010"}));
}

TEST_F(PropertyExpressionTests, StrongSequences) {
  // a |-> strong(##1 b): a trace never ends, so this is the weak sequence.
  const char* bounded = "(implies (leaf 0) (strong (concat (1 1 (leaf 1)))))";
  EXPECT_EQ("0010", violations(bounded, {"1100", "0100"}));
  EXPECT_TRUE(compile(bounded, 2).obligations.empty());
  // a |-> strong(##[1:$] b): no step violates it, and b is owed from the
  // step after a on.
  auto compiled = compile("(implies (leaf 0) (strong (concat (1 $ (leaf 1)))))", 2);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_EQ("0000", simulate(compiled, {"1100", "0000"}));
  ASSERT_EQ(1u, compiled.monitor.size());
  ASSERT_EQ(1u, compiled.obligations.size());
  EXPECT_EQ(BoolExpr::Var(compiled.monitor[0].var), compiled.obligations[0].trigger);
  EXPECT_EQ(BoolExpr::Var(kLeafVarBase + 1), compiled.obligations[0].target);
  // The weak form of the same sequence owes nothing.
  EXPECT_TRUE(compile("(implies (leaf 0) (concat (1 $ (leaf 1))))", 2).obligations.empty());
  // a |-> strong(b ##[1:$] c): b is due at once, c is owed after it.
  compiled = compile(
      "(implies (leaf 0) (strong (concat (0 0 (leaf 1)) (1 $ (leaf 2)))))", 3);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_EQ("0100", simulate(compiled, {"1100", "1000", "0000"}));
  ASSERT_EQ(1u, compiled.obligations.size());
  EXPECT_EQ(BoolExpr::Var(kLeafVarBase + 2), compiled.obligations[0].target);
}

TEST_F(PropertyExpressionTests, EventuallyOnASequenceOfFixedLength) {
  // a |-> s_eventually (b ##1 c): the sequence is seen where it ends, so it
  // is owed from one step after a on.
  auto compiled = compile(
      "(implies (leaf 0) (s_eventually (concat (0 0 (leaf 1)) (1 1 (leaf 2)))))", 3);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_EQ("0000", simulate(compiled, {"1100", "0000", "0000"}));
  ASSERT_EQ(2u, compiled.monitor.size());
  ASSERT_EQ(1u, compiled.obligations.size());
  EXPECT_EQ(BoolExpr::Var(compiled.monitor[1].var), compiled.obligations[0].trigger);
  // The target is the match: b one step ago and c now.
  const auto target = [&](bool before, bool now) {
    return compiled.obligations[0].target->evaluate(
        {{compiled.monitor[0].var, before}, {kLeafVarBase + 2, now}});
  };
  EXPECT_TRUE(target(true, true));
  EXPECT_FALSE(target(true, false));
  EXPECT_FALSE(target(false, true));

  // a |-> s_eventually [0:1] (b ##1 c): a match begins with a or one step
  // later. It fails in the first step where neither is possible any more.
  const char* within =
      "(implies (leaf 0) (s_eventually 0 1 (concat (0 0 (leaf 1)) (1 1 (leaf 2)))))";
  EXPECT_EQ("01000", violations(within, {"10000", "00000", "00000"}));
  EXPECT_EQ("00000", violations(within, {"10000", "10000", "01000"}));
  EXPECT_EQ("00000", violations(within, {"10000", "01000", "00100"}));
  // The later match begins and then misses its last step.
  EXPECT_EQ("00100", violations(within, {"10000", "01000", "00000"}));
  // A match that begins too late, or began before a, does not count.
  EXPECT_EQ("01000", violations(within, {"10000", "00100", "00010"}));
  EXPECT_EQ("00100", violations(within, {"01000", "10000", "01000"}));
  EXPECT_TRUE(compile(within, 3).obligations.empty());
  // a |-> eventually [1:2] b[*2]
  const char* repeated =
      "(implies (leaf 0) (eventually 1 2 (repeat consecutive 2 2 (leaf 1))))";
  EXPECT_EQ("00000", violations(repeated, {"10000", "00110"}));
  EXPECT_EQ("00100", violations(repeated, {"10000", "00011"}));

  // With matches of more than one length under it, one attempt is followed,
  // on a clock that may stop too.
  for (const char* operand :
       {"(concat (0 0 (leaf 0)) (1 2 (leaf 1)))", "(repeat consecutive 1 2 (leaf 0))"}) {
    const std::string term = std::string("(s_eventually ") + operand + ")";
    EXPECT_EQ("", unsupportedReason(term, 2)) << operand;
    EXPECT_EQ("", unsupportedReason("(clock_iff (leaf 2) " + term + ")", 3)) << operand;
  }
  // s_eventually a[*1:2] is s_eventually a.
  const char* once = "(s_eventually (repeat consecutive 1 2 (leaf 0)))";
  EXPECT_FALSE(failsByWaiting(once, {"0100", "0000"}, 0));
  EXPECT_TRUE(failsByWaiting(once, {"1000", "0000"}, 1));
  // A weak sequence that may wait for ever holds by waiting, so nothing
  // violates s_eventually a[->1].
  const char* waits = "(s_eventually (repeat goto 1 1 (leaf 0)))";
  EXPECT_FALSE(failsByWaiting(waits, {"0000", "0000"}, 0));
  EXPECT_FALSE(failsByWaiting(waits, {"0100", "0000"}, 2));
  // The same on a clock that may stop, and when it stops.
  EXPECT_FALSE(failsByWaitingAtTicks(waits, {"0000", "0000"}, 0));
  EXPECT_FALSE(failsByWaiting(std::string("(clock_iff (leaf 2) ") + waits + ")",
                              {"0000", "0000", "1000"}, 1));
  EXPECT_NE(std::string::npos,
            unsupportedReason("(s_eventually (concat x))", 2).find(": concat element"));
  // The limit on a delay holds inside the operand too.
  EXPECT_NE(std::string::npos,
            unsupportedReason("(eventually 1 2 (concat (0 0 (leaf 0)) (5000 5000 (leaf 1))))", 2)
                .find("a delay longer than"));
  EXPECT_NE(std::string::npos,
            unsupportedReason("(eventually 1 2 (repeat consecutive 5000 5000 (leaf 0)))", 1)
                .find("a repetition count above"));
  EXPECT_NE(std::string::npos,
            unsupportedReason("(eventually 1 4000 (repeat consecutive 200 200 (leaf 0)))", 1)
                .find("at most 1024 monitor bits"));
}

// A bounded eventually on a sequence must report in the step that settles the
// failure: a disabled step after it comes too late to drop the attempt.
TEST_F(PropertyExpressionTests, EventuallyOnASequenceFailsAsSoonAsNoMatchIsLeft) {
  // a |-> eventually [1:1] (b ##3 c): without b one step after a, the three
  // steps that the sequence would still take change nothing.
  EXPECT_EQ("010000",
            violations("(implies (leaf 0) (eventually 1 1 (concat (0 0 (leaf 1)) "
                       "(3 3 (leaf 2)))))",
                       {"100000", "000000", "111111"}));
  // With b, the failure waits for the step where c is missing.
  EXPECT_EQ("000010",
            violations("(implies (leaf 0) (eventually 1 1 (concat (0 0 (leaf 1)) "
                       "(3 3 (leaf 2)))))",
                       {"100000", "010000", "000000"}));

  // Against the reference, on random waveforms. The second entry lists, for
  // each step of a match, the leaves that the step needs.
  struct Form {
    const char* operand;
    std::vector<std::vector<size_t>> needs;
  };
  const std::vector<Form> forms = {
      {"(leaf 1)", {{1}}},
      {"(concat (0 0 (leaf 1)) (1 1 (leaf 2)))", {{1}, {2}}},
      {"(concat (0 0 (leaf 1)) (2 2 (leaf 2)))", {{1}, {}, {2}}},
      {"(concat (1 1 (leaf 1)) (0 0 (leaf 2)) (1 1 (leaf 1)))", {{}, {1, 2}, {1}}},
      {"(repeat consecutive 3 3 (leaf 1))", {{1}, {1}, {1}}},
  };
  const std::vector<std::pair<size_t, size_t>> ranges = {
      {0, 0}, {0, 2}, {1, 1}, {1, 3}, {2, 5}};
  std::mt19937 random(7);
  const size_t steps = 16;
  for (size_t round = 0; round < 40; ++round) {
    // Few starts, so that an attempt is seen alone as well as overlapped.
    std::vector<std::string> waves(3, std::string(steps, '0'));
    for (size_t step = 0; step < steps; ++step) {
      waves[0][step] = random() % 4 == 0 ? '1' : '0';
      waves[1][step] = random() % 3 != 0 ? '1' : '0';
      waves[2][step] = random() % 3 != 0 ? '1' : '0';
    }
    for (const auto& form : forms) {
      std::vector<std::string> needs(form.needs.size(), std::string(steps, '1'));
      for (size_t at = 0; at < form.needs.size(); ++at) {
        for (const size_t leaf : form.needs[at]) {
          for (size_t step = 0; step < steps; ++step) {
            if (waves[leaf][step] != '1') {
              needs[at][step] = '0';
            }
          }
        }
      }
      for (const auto& [low, high] : ranges) {
        for (const char* op : {"eventually", "s_eventually"}) {
          const std::string term = std::string("(implies (leaf 0) (") + op + " " +
                                   std::to_string(low) + " " + std::to_string(high) +
                                   " " + form.operand + "))";
          EXPECT_EQ(firstStepsWithoutAMatch(waves[0], needs, low, high),
                    violations(term, waves))
              << term << " on " << waves[0] << " " << waves[1] << " " << waves[2];
        }
      }
    }
  }
}

TEST_F(PropertyExpressionTests, BooleanSideOfOrAndImplies) {
  // a or (b |=> c): the implication is due only where a is false.
  const std::vector<std::string> waves = {"1000", "1100", "0000"};
  EXPECT_EQ("0010", violations("(or (leaf 0) (implies_next (leaf 1) (leaf 2)))", waves));
  EXPECT_EQ("0010", violations("(or (implies_next (leaf 1) (leaf 2)) (leaf 0))", waves));
  // a implies (b |=> c): due only where a is true.
  EXPECT_EQ("0100", violations(
                        "(property_implies (leaf 0) (implies_next (leaf 1) (leaf 2)))", waves));
  // A liveness side keeps its obligation, owed where the Boolean is false.
  const auto compiled = compile("(or (leaf 0) (s_eventually (leaf 1)))", 2);
  ASSERT_EQ(1u, compiled.obligations.size());
  EXPECT_TRUE(compiled.obligations[0].trigger->evaluate({{kLeafVarBase, false}}));
  EXPECT_FALSE(compiled.obligations[0].trigger->evaluate({{kLeafVarBase, true}}));

}

// `or`, `implies` and `iff` with a property on each side, `not` of a
// property, and the two followed-by operators.
TEST_F(PropertyExpressionTests, OperatorsWithAPropertyOnEachSide) {
  // (a |=> b) or (a |=> c): fails in the step after a where neither holds.
  const char* either = "(or (implies_next (leaf 0) (leaf 1)) (implies_next (leaf 0) (leaf 2)))";
  EXPECT_EQ("000000", violations(either, {"101000", "010000", "000100"}));
  EXPECT_EQ("000001", violations(either, {"101010", "010000", "000100"}));
  // (a |=> b) iff (c |=> b): after an a without a c, a missing b tells them
  // apart. After both, it does not.
  EXPECT_EQ("010000", violations("(iff (implies_next (leaf 0) (leaf 1)) "
                                 "(implies_next (leaf 2) (leaf 1)))",
                                 {"101000", "000000", "001000"}));
  // (a |=> b) implies (nexttime c): c is due where the left side holds.
  EXPECT_EQ("001011", violations("(property_implies (implies_next (leaf 0) (leaf 1)) "
                                 "(nexttime (leaf 2)))",
                                 {"101000", "010000", "010000"}));
  // not (a |=> b): fails where the implication holds, also without an a.
  EXPECT_EQ("01111", violations("(not (implies_next (leaf 0) (leaf 1)))", {"11110", "01110"}));
  // a #-# b and a #=# b ask for a too.
  EXPECT_EQ("00110", violations("(followed_by (leaf 0) (leaf 1))", {"11011", "11101"}));
  EXPECT_EQ("00010", violations("(followed_by_next (leaf 0) (leaf 1))", {"11111", "01101"}));
  // a until (b ##1 c): a is due until a match of the right side begins.
  const char* until = "(until (leaf 0) (concat (0 0 (leaf 1)) (1 1 (leaf 2))))";
  EXPECT_EQ("00000", violations(until, {"11011", "00100", "00010"}));
  EXPECT_EQ("00010", violations(until, {"11011", "00100", "00000"}));
  // a |-> s_eventually [1:3] always b: fails once b has dropped after each
  // of the three steps.
  const char* stays = "(implies (leaf 0) (s_eventually 1 3 (always (leaf 1))))";
  EXPECT_EQ("00010", violations(stays, {"10000", "01101"}));
  EXPECT_EQ("00000", violations(stays, {"10000", "00111"}));

  // What an attempt can violate by waiting for ever is followed for one
  // attempt, on a trace whose last steps repeat for ever.
  // not (always a): fails when a stays from some step on.
  const char* drops = "(not (always (leaf 0)))";
  EXPECT_TRUE(failsByWaiting(drops, {"0111", "0000"}, 1));
  EXPECT_FALSE(failsByWaiting(drops, {"1101", "0000"}, 0));
  // (always a) or (s_eventually b): fails when a drops and b never comes.
  const char* mixed = "(or (always (leaf 0)) (s_eventually (leaf 1)))";
  EXPECT_TRUE(failsByWaiting(mixed, {"1101", "0000"}, 0));
  EXPECT_FALSE(failsByWaiting(mixed, {"1111", "0000"}, 0));
  EXPECT_FALSE(failsByWaiting(mixed, {"1101", "0010"}, 0));
  // reject_on (a) s_eventually b: fails when b never comes, and when a comes
  // before b does, or with it.
  const char* rejected = "(reject_on (leaf 0) (s_eventually (leaf 1)))";
  EXPECT_FALSE(failsByWaiting(rejected, {"0000", "0010"}, 0));
  EXPECT_TRUE(failsByWaiting(rejected, {"0000", "0000"}, 0));
  EXPECT_TRUE(failsByWaiting(rejected, {"0100", "1111"}, 0));
  // a |-> strong(##[1:$] b ##1 a)
  const char* open = "(implies (leaf 0) (strong (concat (1 $ (leaf 1)) (1 1 (leaf 0)))))";
  EXPECT_TRUE(failsByWaiting(open, {"1000", "0000"}, 0));
  EXPECT_FALSE(failsByWaiting(open, {"1001", "0010"}, 0));
  // not a[->1:$]: the weak sequence holds at a match and while it waits, so
  // every trace fails its negation.
  EXPECT_TRUE(failsByWaiting("(not (repeat goto 1 $ (leaf 0)))", {"0000", "0000"}, 0));
  EXPECT_TRUE(failsByWaiting("(not (repeat goto 1 $ (leaf 0)))", {"0100", "0000"}, 0));
  // a |-> a s_until (##1 b): a is due until the step before b.
  const char* right = "(implies (leaf 0) (s_until (leaf 0) (concat (1 1 (leaf 1)))))";
  EXPECT_FALSE(failsByWaiting(right, {"1000", "0100"}, 0));
  EXPECT_TRUE(failsByWaiting(right, {"1000", "0001"}, 0));
  // Its monitor reports nothing in a step and leaves variables free.
  auto followed = compile(mixed, 2);
  ASSERT_TRUE(followed.supported()) << followed.unsupportedReason;
  EXPECT_EQ("0000", simulate(followed, {"1101", "0000"}));
  EXPECT_FALSE(followed.choices.empty());
  ASSERT_EQ(1u, followed.obligations.size());
  // Nothing of the negation of this one has to be left, so nothing may stay.
  EXPECT_EQ(nullptr, compile(drops, 2).obligations[0].stay);
  EXPECT_NE(nullptr, followed.obligations[0].stay);
  // On a clock that may stop these forms read the ticks of that clock.
  EXPECT_TRUE(failsByWaitingAtTicks(drops, {"0111", "0000"}, 1));
  EXPECT_FALSE(failsByWaitingAtTicks(drops, {"1101", "0000"}, 0));
  EXPECT_TRUE(failsByWaitingAtTicks(mixed, {"1101", "0000"}, 0));
  EXPECT_FALSE(failsByWaitingAtTicks(mixed, {"1101", "0010"}, 0));
  EXPECT_FALSE(failsByWaitingAtTicks(rejected, {"0000", "0010"}, 0));
  EXPECT_TRUE(failsByWaitingAtTicks(rejected, {"0100", "1111"}, 0));
  EXPECT_TRUE(failsByWaitingAtTicks(open, {"1000", "0000"}, 0));
  EXPECT_FALSE(failsByWaitingAtTicks(open, {"1001", "0010"}, 0));
  EXPECT_FALSE(failsByWaitingAtTicks(right, {"1000", "0100"}, 0));
  EXPECT_TRUE(failsByWaitingAtTicks(right, {"1000", "0001"}, 0));
  // When that clock stops for good, a strong part that waits for a tick is
  // violated, and `always` holds: its negation is violated too.
  const auto onStoppedClock = [](const char* term, const std::string& a) {
    return failsByWaiting(std::string("(clock_iff (leaf 2) ") + term + ")",
                          {a, "000", "100"}, 1);
  };
  EXPECT_TRUE(onStoppedClock(open, "100"));
  EXPECT_FALSE(onStoppedClock(open, "000"));
  EXPECT_TRUE(onStoppedClock(drops, "100"));
  EXPECT_FALSE(onStoppedClock(drops, "000"));
  // A hit of a property that holds by lasting for ever is a trace without
  // an end.
  EXPECT_TRUE(compile("(always (leaf 0))", 2, true).supported());
  EXPECT_TRUE(failsByWaiting("(always (leaf 0))", {"011", "000"}, 1, true));
  EXPECT_FALSE(failsByWaiting("(always (leaf 0))", {"110", "000"}, 0, true));

  // `and` of two sequences is a sequence: a side that also matches on no
  // step at all asks nothing of the other one. With two such sides, a match
  // of either is enough.
  EXPECT_EQ("000000",
            violations("(implies (leaf 2) (and (repeat consecutive 0 1 (leaf 1)) (leaf 2)))",
                       {"101100", "011101", "101011"}));
  EXPECT_EQ("000010", violations("(implies (leaf 2) (and (repeat consecutive 0 1 (leaf 1)) "
                                 "(repeat consecutive 0 1 (leaf 0))))",
                                 {"101100", "011101", "101011"}));

  // Under `s_eventually`, a property that holds by waiting is followed for
  // one attempt too.
  // s_eventually (a until b)
  const char* until_ = "(s_eventually (until (leaf 0) (leaf 1)))";
  EXPECT_TRUE(failsByWaiting(until_, {"0000", "0000"}, 0));
  EXPECT_TRUE(failsByWaiting(until_, {"0100", "0000"}, 0));
  EXPECT_FALSE(failsByWaiting(until_, {"1111", "0000"}, 0));
  // s_eventually (a and always b)
  const char* settles = "(s_eventually (and (leaf 0) (always (leaf 1))))";
  EXPECT_FALSE(failsByWaiting(settles, {"0100", "1111"}, 0));
  EXPECT_TRUE(failsByWaiting(settles, {"0100", "1110"}, 0));
  EXPECT_TRUE(failsByWaiting(settles, {"0000", "1111"}, 0));
  // a s_until (always b)
  const char* lasts = "(s_until (leaf 0) (always (leaf 1)))";
  EXPECT_TRUE(failsByWaiting(lasts, {"1111", "0000"}, 0));
  EXPECT_FALSE(failsByWaiting(lasts, {"1100", "0011"}, 2));
  EXPECT_TRUE(failsByWaiting(lasts, {"1000", "0011"}, 2));
  // On a clock that may stop they read the ticks of that clock.
  EXPECT_TRUE(failsByWaitingAtTicks(until_, {"0100", "0000"}, 0));
  EXPECT_FALSE(failsByWaitingAtTicks(until_, {"1111", "0000"}, 0));
  EXPECT_FALSE(failsByWaitingAtTicks(settles, {"0100", "1111"}, 0));
  EXPECT_TRUE(failsByWaitingAtTicks(settles, {"0100", "1110"}, 0));
  EXPECT_TRUE(failsByWaitingAtTicks(lasts, {"1111", "0000"}, 0));
  EXPECT_FALSE(failsByWaitingAtTicks(lasts, {"1100", "0011"}, 2));
}

TEST_F(PropertyExpressionTests, NonconsecutiveRepetitionAndThroughout) {
  // s ##1 a[=2] |-> b against s ##1 a[->2] |-> b: the nonconsecutive match
  // lasts after the second a for as long as a stays low.
  const auto after = [](const std::string& repetition) {
    return "(implies (concat (0 0 (leaf 2)) (1 1 " + repetition + ")) (leaf 1))";
  };
  const std::vector<std::string> waves = {"0101010", "0000000", "1000000"};
  EXPECT_EQ("0001000", violations(after("(repeat goto 2 2 (leaf 0))"), waves));
  EXPECT_EQ("0001100", violations(after("(repeat nonconsecutive 2 2 (leaf 0))"), waves));
  EXPECT_EQ("0111100", violations(after("(repeat nonconsecutive 1 2 (leaf 0))"), waves));

  // (g throughout (a ##2 b)) |-> c: g must hold in all three steps.
  const char* kept =
      "(implies (throughout (leaf 2) (concat (0 0 (leaf 0)) (2 2 (leaf 1)))) (leaf 3))";
  EXPECT_EQ("00100", violations(kept, {"10000", "00100", "11100", "00000"}));
  EXPECT_EQ("00000", violations(kept, {"10000", "00100", "01100", "00000"}));
  EXPECT_EQ("00000", violations(kept, {"10000", "00100", "10100", "00000"}));
  EXPECT_EQ("00000", violations(kept, {"10000", "00100", "11000", "00000"}));
  // A waiting repetition is dropped in the same way:
  // s ##1 (g throughout a[->1]) |-> b.
  const char* waiting =
      "(implies (concat (0 0 (leaf 3)) (1 1 (throughout (leaf 2) (repeat goto 1 1 (leaf 0)))))"
      " (leaf 1))";
  EXPECT_EQ("00010", violations(waiting, {"00010", "00000", "01110", "10000"}));
  EXPECT_EQ("00000", violations(waiting, {"00010", "00000", "01010", "10000"}));

  // A cover takes the form too. The guard ends with the sequence it covers:
  // in (g throughout (a ##1 b)) ##1 c, c is not under it.
  auto compiled = compile("(throughout (leaf 2) (concat (0 0 (leaf 0)) (1 1 (leaf 1))))", 3, true);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_EQ("0100", simulate(compiled, {"1010", "0101", "1100"}));
  compiled = compile(
      "(concat (0 0 (throughout (leaf 2) (concat (0 0 (leaf 0)) (1 1 (leaf 1))))) "
      "(1 1 (leaf 3)))",
      4, true);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_EQ("0010", simulate(compiled, {"1000", "0100", "1100", "0010"}));
  // On the right of an implication the guard is due in every step too:
  // a |-> g throughout (##1 a).
  const char* guarded = "(implies (leaf 0) (throughout (leaf 1) (concat (1 1 (leaf 0)))))";
  EXPECT_EQ("0010", violations(guarded, {"1100", "1110"}));
  EXPECT_EQ("1010", violations(guarded, {"1100", "0111"}));
  EXPECT_EQ("0100", violations(guarded, {"1000", "1011"}));
}

// Each new sequence form matches where its expansion into older forms does,
// on pseudo-random waves.
TEST_F(PropertyExpressionTests, NewSequenceFormsMatchTheirExpansions) {
  const std::string a = "(leaf 0)";
  const std::string b = "(leaf 1)";
  const std::string g = "(leaf 2)";
  const auto both = [](const std::string& x, const std::string& y) {
    return "(and " + x + " " + y + ")";
  };
  const auto either = [](const std::string& x, const std::string& y) {
    return "(or " + x + " " + y + ")";
  };
  // x ##1 y ##1 z
  const auto then = [](const std::vector<std::string>& elements) {
    std::string text = "(concat";
    for (size_t i = 0; i < elements.size(); ++i) {
      text += (i == 0 ? " (0 0 " : " (1 1 ") + elements[i] + ")";
    }
    return text + ")";
  };
  // x[*1:$]
  const auto some = [](const std::string& x) {
    return "(repeat consecutive 1 $ " + x + ")";
  };
  const std::string ga = both(g, a);
  const std::string gb = both(g, b);
  const std::string wait = some(both(g, "(not " + a + ")"));
  const std::string twice = "(repeat goto 2 2 " + a + ")";
  const std::pair<std::string, std::string> pairs[] = {
      // g throughout (a ##[1:2] b): g in every step of either length.
      {"(throughout " + g + " (concat (0 0 " + a + ") (1 2 " + b + ")))",
       either(then({ga, gb}), then({ga, g, gb}))},
      // g throughout a[->2]: g in the steps where a holds and in the steps
      // of waiting, of which there may be none.
      {"(throughout " + g + " " + twice + ")",
       either(either(then({ga, ga}), then({ga, wait, ga})),
              either(then({wait, ga, ga}), then({wait, ga, wait, ga})))},
      // g ##1 a[=2] ##1 b: after the second a, a may stay low for any number
      // of steps before b.
      {then({g, "(repeat nonconsecutive 2 2 " + a + ")", b}),
       either(then({g, twice, b}), then({g, twice, some("(not " + a + ")"), b}))},
  };
  const auto property = [](const std::string& left) {
    return "(implies " + left + " (leaf 3))";
  };
  unsigned seed = 12345u;
  for (int round = 0; round < 200; ++round) {
    // The right side is never true, so every match of the left is reported.
    std::vector<std::string> waves(4, std::string(12, '0'));
    for (size_t leaf = 0; leaf < 3; ++leaf) {
      for (auto& value : waves[leaf]) {
        seed = seed * 1664525u + 1013904223u;
        value = ((seed >> 16) & 1u) != 0 ? '1' : '0';
      }
    }
    for (const auto& [form, expansion] : pairs) {
      EXPECT_EQ(violations(property(expansion), waves), violations(property(form), waves))
          << form << " on " << waves[0] << " " << waves[1] << " " << waves[2];
    }
  }
}

// A sequence built from sequences matches on the left where its expansion
// into the forms above does, on pseudo-random waves.
TEST_F(PropertyExpressionTests, SequencesOfSequencesMatchTheirExpansions) {
  const std::string a = "(leaf 0)";
  const std::string b = "(leaf 1)";
  const std::string c = "(leaf 2)";
  const std::string any = "(leaf 4)";
  const auto no = [](const std::string& x) { return "(not " + x + ")"; };
  const auto both = [](const std::string& x, const std::string& y) {
    return "(and " + x + " " + y + ")";
  };
  const auto either = [](const std::string& x, const std::string& y) {
    return "(or " + x + " " + y + ")";
  };
  // x ##1 y ##1 z
  const auto then = [](const std::vector<std::string>& elements) {
    std::string text = "(concat";
    for (size_t i = 0; i < elements.size(); ++i) {
      text += (i == 0 ? " (0 0 " : " (1 1 ") + elements[i] + ")";
    }
    return text + ")";
  };
  // x ##[low:high] y
  const auto after = [](const std::string& x, const std::string& delay,
                        const std::string& y) {
    return "(concat (0 0 " + x + ") (" + delay + " " + y + "))";
  };
  // x[*low:high]
  const auto times = [](const std::string& x, const std::string& count) {
    return "(repeat consecutive " + count + " " + x + ")";
  };
  const std::string ab = then({a, b});
  // (a ##1 b)[*1:$], on waves of 14 steps.
  std::string runs = ab;
  for (std::vector<std::string> run = {a, b, a, b}; run.size() <= 14;
       run.insert(run.end(), {a, b})) {
    runs = either(runs, then(run));
  }
  const std::pair<std::string, std::string> pairs[] = {
      // Repetition of a sequence.
      {times(ab, "2 2"), then({a, b, a, b})},
      {times(ab, "1 2"), either(ab, then({a, b, a, b}))},
      {times(ab, "1 $"), runs},
      {times(after(a, "1 2", b), "2 2"),
       "(concat (0 0 " + a + ") (1 2 " + b + ") (1 1 " + a + ") (1 2 " + b + "))"},
      {times("(concat (1 1 " + a + "))", "2 2"), then({any, a, any, a})},
      // A repetition that may be empty: the elements around it meet.
      {then({a, times(b, "0 1"), c}), either(then({a, c}), then({a, b, c}))},
      {then({a, times(b, "0 $"), c}),
       either(then({a, c}), then({a, times(b, "1 $"), c}))},
      {then({times(a, "0 1"), b}), either(b, then({a, b}))},
      {times(a, "0 2"), times(a, "1 2")},
      {then({times(times(a, "0 1"), "2 2"), b}),
       either(b, either(then({a, b}), then({a, a, b})))},
      // After a sequence, `##2` in front of an empty match is one free step,
      // and `##0` needs a step on both sides.
      {after(a, "2 2", times(b, "0 1")), either(then({a, any}), after(a, "2 2", b))},
      {after(a, "0 1", times(b, "0 1")), either(a, then({a, b}))},
      {after(times(a, "0 1"), "0 0", b), both(a, b)},
      // In front of a sequence, an empty match takes one step off the delay.
      {after(times(a, "0 0"), "2 2", b), then({any, b})},
      // Goto and nonconsecutive repetition with no occurrence.
      {then({"(repeat goto 0 1 " + b + ")", c}),
       either(c, then({"(repeat goto 1 1 " + b + ")", c}))},
      {then({a, "(repeat nonconsecutive 0 1 " + b + ")", c}),
       either(then({a, c}),
              either(then({a, times(no(b), "1 $"), c}),
                     then({a, "(repeat nonconsecutive 1 1 " + b + ")", c})))},
      // intersect: both sides match on the same steps.
      {"(intersect " + after(a, "1 3", b) + " " + times(c, "3 3") + ")",
       then({both(a, c), c, both(b, c)})},
      {"(intersect " + after(a, "1 $", b) + " " + then({c, c, c}) + ")",
       then({both(a, c), c, both(b, c)})},
      {"(intersect (repeat goto 1 2 " + b + ") " + then({c, c}) + ")",
       either(then({both(no(b), c), both(b, c)}), then({both(b, c), both(b, c)}))},
      // and: both sides match from the same step, the longer one ends it.
      {"(and " + ab + " " + after(c, "2 2", b) + ")", then({both(a, c), b, b})},
      {"(and " + after(a, "1 2", b) + " " + then({c, c}) + ")",
       either(then({both(a, c), both(b, c)}), then({both(a, c), c, b}))},
      // within: the first sequence matches somewhere inside the second.
      {"(within " + ab + " " + after(c, "2 2", b) + ")",
       either(then({both(c, a), b, b}), then({c, a, b}))},
      // first_match: the shortest match only.
      {"(first_match " + after(a, "1 2", b) + ")",
       either(ab, then({a, no(b), b}))},
      {then({"(first_match " + times(a, "1 2") + ")", b}), ab},
      {"(first_match " + times(a, "0 2") + ")", times(a, "0 0")},
      // Inside these forms `weak` and `strong` change nothing.
      {"(intersect (weak " + ab + ") " + times(c, "2 2") + ")",
       then({both(a, c), both(b, c)})},
  };
  for (const auto& [form, expansion] : pairs) {
    expectSameViolations("(implies " + form + " (leaf 3))",
                         "(implies " + expansion + " (leaf 3))");
  }
  // `not` takes the same forms: a match is the failure.
  expectSameViolations(
      "(not (intersect " + after(a, "1 3", b) + " " + times(c, "3 3") + "))",
      "(not " + then({both(a, c), c, both(b, c)}) + ")");
  expectSameViolations("(not (first_match " + after(a, "1 2", b) + "))",
                       "(not " + either(ab, then({a, no(b), b})) + ")");
  // After an empty match of the left side, `|=>` puts the right side in the
  // step where the attempt began: a[*0:1] |=> b asks b in every step.
  expectSameViolations("(implies_next " + times(a, "0 1") + " " + b + ")", b);
  expectSameViolations("(implies_next " + times(a, "0 0") + " " + b + ")", b);
  // So it is when both sides of an operator match empty, or one side of
  // `or`, or every element of a concatenation.
  for (const std::string op : {"intersect", "and", "within", "or"}) {
    expectSameViolations("(implies_next (" + op + " " + times(a, "0 1") + " " +
                             times(c, "0 2") + ") " + b + ")",
                         b);
  }
  expectSameViolations(
      "(implies_next " + then({times(a, "0 1"), times(c, "0 1")}) + " " + b + ")", b);
  // With a side that takes a step, the operator has no empty match.
  expectSameViolations(
      "(implies_next (intersect " + times(a, "0 1") + " " + c + ") " + b + ")",
      "(implies_next " + both(a, c) + " " + b + ")");

  // A cover takes the forms too.
  auto compiled = compile(times(ab, "2 2"), 2, true);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_EQ("0001010", simulate(compiled, {"1010100", "0101010"}));
  compiled = compile("(first_match " + after(a, "1 2", b) + ")", 2, true);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_EQ("0100", simulate(compiled, {"1000", "0110"}));
  compiled = compile("(and " + ab + " " + after(b, "2 2", a) + ")", 2, true);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_EQ("00100", simulate(compiled, {"10100", "11000"}));
}

// `intersect`, `and`, `within` and `first_match` of sequences whose matches
// have no upper bound on their length are read by an automaton. On waves of
// 14 steps such a form does what the same form with each `$` made 14 does,
// whose matches are followed by their length: no attempt, match or deadline
// of the bounded form lies beyond the waves.
TEST_F(PropertyExpressionTests, OperatorsOfSequencesWithoutAnUpperBound) {
  const std::string a = "(leaf 0)";
  const std::string b = "(leaf 1)";
  const std::string c = "(leaf 2)";
  const std::string d = "(leaf 3)";
  const std::string any = "(leaf 4)";
  const auto then = [](const std::vector<std::string>& elements) {
    std::string text = "(concat";
    for (size_t i = 0; i < elements.size(); ++i) {
      text += (i == 0 ? " (0 0 " : " (1 1 ") + elements[i] + ")";
    }
    return text + ")";
  };
  const auto after = [](const std::string& x, const std::string& delay,
                        const std::string& y) {
    return "(concat (0 0 " + x + ") (" + delay + " " + y + "))";
  };
  const auto times = [](const std::string& x, const std::string& count) {
    return "(repeat consecutive " + count + " " + x + ")";
  };
  const auto op = [](const std::string& name, const std::string& x,
                     const std::string& y) {
    return "(" + name + " " + x + (y.empty() ? "" : " " + y) + ")";
  };
  const auto bounded = [](std::string form) {
    for (size_t at = form.find('$'); at != std::string::npos; at = form.find('$')) {
      form.replace(at, 1, "14");
    }
    return form;
  };
  // b[->1], written as the repetition it stands for, so that it has a bound.
  const std::string firstB = then({times("(not " + b + ")", "0 $"), b});
  const std::string forms[] = {
      op("intersect", after(a, "1 $", b), times(c, "1 $")),
      op("intersect", firstB, times(c, "1 $")),
      op("intersect", after(a, "1 $", b), after(c, "0 $", a)),
      op("and", after(a, "1 $", b), then({c, c})),
      op("and", "(repeat goto 2 2 " + b + ")", times(a, "1 $")),
      op("and", times(a, "0 1"), after(b, "1 $", c)),
      op("within", then({a, b}), after(c, "1 $", c)),
      op("within", firstB, times(c, "2 $")),
      op("within", times(a, "0 1"), times(b, "1 $")),
      op("first_match", after(a, "1 $", b), ""),
      op("first_match", then({times(a, "1 $"), b}), ""),
      op("first_match", "(repeat goto 1 $ " + b + ")", ""),
      op("first_match", then({times(a, "0 $"), b}), ""),
      then({op("first_match", after(a, "1 $", b), ""), c}),
      then({op("first_match", after(a, "1 $", b), ""), times(c, "1 $"), d}),
      // `##0` joins the last step of one and the first step of the other.
      "(concat (0 0 " + op("intersect", after(a, "1 $", b), times(c, "1 $")) + ") (0 0 " + a +
          "))",
      "(concat (0 0 " + a + ") (0 0 " + op("and", after(b, "1 $", c), then({c, any})) + "))",
      op("throughout", c, op("intersect", after(a, "1 $", b), times(any, "2 $"))),
      op("intersect", op("first_match", after(a, "1 $", b), ""), times(c, "1 $")),
      op("or", op("within", a, times(b, "1 $")), op("first_match", after(c, "1 $", a), "")),
      op("and", op("intersect", times(a, "1 $"), after(b, "0 $", any)), then({c, any})),
  };
  for (const auto& form : forms) {
    SCOPED_TRACE(form);
    expectSameViolations("(implies " + form + " " + d + ")",
                         "(implies " + bounded(form) + " " + d + ")");
    expectSameViolations("(implies_next " + form + " " + d + ")",
                         "(implies_next " + bounded(form) + " " + d + ")");
    expectSameViolations("(implies " + d + " " + form + ")",
                         "(implies " + d + " " + bounded(form) + ")");
    expectSameViolations("(not (strong " + form + "))",
                         "(not (strong " + bounded(form) + "))");
    // At the top of a property, `and` and `or` are those of properties.
    expectSameViolations("(implies " + d + " " + then({form, any}) + ")",
                         "(implies " + d + " " + then({bounded(form), any}) + ")");
  }
  // Sides that match empty, on the left.
  for (const auto& form : {op("intersect", times(a, "0 $"), times(b, "0 $")),
                           op("and", times(a, "0 1"), times(b, "0 $")),
                           op("within", times(a, "0 $"), times(b, "0 $")),
                           op("first_match", times(a, "0 $"), "")}) {
    SCOPED_TRACE(form);
    expectSameViolations("(implies " + form + " " + d + ")",
                         "(implies " + bounded(form) + " " + d + ")");
    expectSameViolations("(implies_next " + form + " " + d + ")",
                         "(implies_next " + bounded(form) + " " + d + ")");
  }
  // A choice that never matches makes a bounded form one that is read by the
  // automaton, with no other change: its condition is 0 in every step.
  const std::string never = "(not " + any + ")";
  const std::string either = "(or " + any + " " + never + ")";
  const std::string longer = after(never, "1 $", never);
  const std::string shorter = after(never, "1 1", never);
  for (const auto& form :
       {op("intersect", after(a, "1 3", b), times(c, "1 4")),
        op("and", after(a, "1 2", b), then({c, c})),
        op("within", then({a, b}), after(c, "1 3", c)),
        op("first_match", after(a, "0 3", b), ""),
        then({op("first_match", after(a, "1 2", b), ""), c}),
        "(concat (0 0 " + op("first_match", times(a, "1 3"), "") + ") (0 0 " + b + ") (1 2 " + c +
            "))"}) {
    SCOPED_TRACE(form);
    expectSameViolations("(implies " + d + " " + op("or", form, longer) + ")",
                         "(implies " + d + " " + op("or", form, shorter) + ")");
    // On the left, intersect with 1[*1:$] reads the form through places.
    expectSameViolations("(implies " + op("intersect", form, times(either, "1 $")) + " " + d + ")",
                         "(implies " + form + " " + d + ")");
  }
  // first_match inside intersect is read on the letter that satisfies every
  // Boolean too (IEEE 1800-2017, Annex F): there first_match(##[1:$] b) ends
  // one step after a, and ##1 b[->2] one step later, so a |-> their
  // intersect fails where it begins.
  EXPECT_EQ("10000000",
            violations("(implies " + a + " " +
                           op("intersect", op("first_match", "(concat (1 $ " + b + "))", ""),
                              "(concat (1 1 (repeat goto 2 2 " + b + ")))") +
                           ")",
                       {"10000000", "00000000"}));
  // A cover reports the matches.
  unsigned seed = 13579u;
  for (int round = 0; round < 100; ++round) {
    std::vector<std::string> waves(5, std::string(14, '1'));
    for (size_t leaf = 0; leaf < 4; ++leaf) {
      for (auto& value : waves[leaf]) {
        seed = seed * 1664525u + 1013904223u;
        value = ((seed >> 16) & 1u) != 0 ? '1' : '0';
      }
    }
    for (const auto& form : forms) {
      const auto open = compile(form, 5, true);
      const auto closed = compile(bounded(form), 5, true);
      ASSERT_TRUE(open.supported()) << form << ": " << open.unsupportedReason;
      ASSERT_TRUE(closed.supported()) << form << ": " << closed.unsupportedReason;
      ASSERT_EQ(simulate(closed, waves), simulate(open, waves)) << form;
    }
  }
}

// `not strong(s)` fails where a match of s ends, and `or` keeps the strength
// of its sides.
TEST_F(PropertyExpressionTests, NegatedStrongSequenceAndStrongOr) {
  // not strong(a ##[1:$] b): b after an a, however long after.
  EXPECT_EQ("0001001", violations("(not (strong (concat (0 0 (leaf 0)) (1 $ (leaf 1)))))",
                                  {"0100000", "1001001"}));
  // not strong(b[->2]) from every step: the second b of any attempt.
  EXPECT_EQ("0101101", violations("(not (strong (repeat goto 2 2 (leaf 0))))",
                                  {"1101101"}));
  // A strong `or` of two sequences owes what a strong sequence owes when the
  // clock may stop, and a weak one owes nothing.
  const std::string left = "(concat (0 0 (leaf 0)) (1 1 (leaf 1)))";
  const std::string right = "(concat (0 0 (leaf 1)) (2 2 (leaf 0)))";
  const auto owed = [](const std::string& expression) {
    const auto compiled = compile(expression, 3);
    EXPECT_TRUE(compiled.supported()) << expression << ": " << compiled.unsupportedReason;
    return compiled.obligations.size();
  };
  const size_t strongOr =
      owed("(clock_iff (leaf 2) (or (strong " + left + ") (strong " + right + ")))");
  EXPECT_NE(0u, strongOr);
  EXPECT_EQ(owed("(clock_iff (leaf 2) (strong (or " + left + " " + right + ")))"), strongOr);
  EXPECT_EQ(0u, owed("(clock_iff (leaf 2) (or " + left + " " + right + "))"));
  // `not` of a strong `or` owes nothing either: each side fails on its own.
  EXPECT_EQ(0u, owed("(clock_iff (leaf 2) (not (or (strong " + left + ") (strong " + right +
                     "))))"));
  // A nested `or` keeps the strength of its sides.
  EXPECT_EQ("01000000",
            violations("(implies (leaf 3) (or (or (strong (concat (0 0 (leaf 0)) (1 1 (leaf 1)))) "
                       "(strong (concat (0 0 (leaf 0)) (1 1 (leaf 2))))) (strong (concat (0 0 "
                       "(leaf 4)) (1 1 (leaf 5))))))",
                       {"10000000", "00000000", "00000000", "10000000", "00000000", "00000000"}));
  // not (strong(a ##1 b) or (b ##1 a)): a match of either fails it.
  EXPECT_EQ("0110010", violations("(not (or (strong (concat (0 0 (leaf 0)) (1 1 (leaf 1)))) "
                                  "(concat (0 0 (leaf 1)) (1 1 (leaf 0)))))",
                                  {"0100100", "1010010"}));
  // not weak(a ##[1:2] b) with an upper bound: the end of a match fails it.
  EXPECT_EQ("0010001", violations("(not (weak (concat (0 0 (leaf 0)) (1 2 (leaf 1)))))",
                                  {"0100010", "0010001"}));
  // Plain `not` of a product that may wait for ever: the end of a match
  // fails it, and so does waiting for ever.
  const char* product = "(not (intersect (concat (0 0 (leaf 0)) (1 $ (leaf 1))) "
                        "(repeat consecutive 1 $ (leaf 2))))";
  EXPECT_FALSE(failsByWaiting(product, {"0000", "0000", "0000"}, 0));
  EXPECT_TRUE(failsByWaiting(product, {"1000", "0000", "1111"}, 0));
  EXPECT_TRUE(failsByWaiting(product, {"1000", "0010", "1110"}, 0));
  EXPECT_FALSE(failsByWaiting(product, {"1000", "0010", "1100"}, 0));
  // The same at the ticks of a clock that may stop.
  EXPECT_TRUE(failsByWaitingAtTicks(product, {"1000", "0000", "1111"}, 0));
  EXPECT_FALSE(failsByWaitingAtTicks(product, {"1000", "0010", "1100"}, 0));
}

// A sequence with a choice of matches on the right of an implication fails
// in the first step where none of its matches is possible any more.
TEST_F(PropertyExpressionTests, ConsequentsWithAChoiceOfMatches) {
  const std::string a = "(leaf 0)";
  const std::string b = "(leaf 1)";
  const std::string c = "(leaf 2)";
  const std::string d = "(leaf 3)";
  const auto times = [](const std::string& x, const std::string& count) {
    return "(repeat consecutive " + count + " " + x + ")";
  };
  const std::string bc = "(concat (0 0 " + b + ") (1 1 " + c + "))";
  const std::string window = "(concat (0 0 " + b + ") (1 2 " + c + "))";
  struct Form {
    std::string sequence;
    // Each match, as the leaves that it needs in each of its steps: `-` is a
    // free step, a capital letter the negation.
    std::vector<std::vector<std::string>> matches;
  };
  const Form forms[] = {
      // ##[1:2] b ##1 c
      {"(concat (1 2 " + b + ") (1 1 " + c + "))", {{"-", "b", "c"}, {"-", "-", "b", "c"}}},
      // b ##[1:2] c ##1 d: the choice comes after a step that has none.
      {"(concat (0 0 " + b + ") (1 2 " + c + ") (1 1 " + d + "))",
       {{"b", "c", "d"}, {"b", "-", "c", "d"}}},
      // b ##2 c ##[0:1] d ##1 b
      {"(concat (0 0 " + b + ") (2 2 " + c + ") (0 1 " + d + ") (1 1 " + b + "))",
       {{"b", "-", "cd", "b"}, {"b", "-", "c", "d", "b"}}},
      // b[*1:2] ##1 c
      {"(concat (0 0 " + times(b, "1 2") + ") (1 1 " + c + "))",
       {{"b", "c"}, {"b", "b", "c"}}},
      // (b ##1 c)[*2], and (b ##1 c)[*1:2] ##1 d
      {times(bc, "2 2"), {{"b", "c", "b", "c"}}},
      {"(concat (0 0 " + times(bc, "1 2") + ") (1 1 " + d + "))",
       {{"b", "c", "d"}, {"b", "c", "b", "c", "d"}}},
      // b ##1 c[*0:1] ##1 d
      {"(concat (0 0 " + b + ") (1 1 " + times(c, "0 1") + ") (1 1 " + d + "))",
       {{"b", "d"}, {"b", "c", "d"}}},
      // (b ##[1:2] c) intersect d[*3], with and without an upper bound on
      // the left side
      {"(intersect " + window + " " + times(d, "3 3") + ")", {{"bd", "d", "cd"}}},
      {"(intersect (concat (0 0 " + b + ") (1 $ " + c + ")) " + times(d, "3 3") + ")",
       {{"bd", "d", "cd"}}},
      // b[->1:2] intersect c[*3], and b[=1] intersect c[*3]
      {"(intersect (repeat goto 1 2 " + b + ") " + times(c, "3 3") + ")",
       {{"Bc", "Bc", "bc"}, {"bc", "Bc", "bc"}, {"Bc", "bc", "bc"}}},
      {"(intersect (repeat nonconsecutive 1 1 " + b + ") " + times(c, "3 3") + ")",
       {{"bc", "Bc", "Bc"}, {"Bc", "bc", "Bc"}, {"Bc", "Bc", "bc"}}},
      // first_match(b ##[1:2] c) ##1 d: after the first c, d is due.
      {"(concat (0 0 (first_match " + window + ")) (1 1 " + d + "))",
       {{"b", "c", "d"}, {"b", "C", "c", "d"}}},
      // first_match(b ##[1:2] c) intersect d[*3]: a c that comes early leaves
      // no match of three steps. Read weak, it fails where it begins (below).
      {"(intersect (first_match " + window + ") " + times(d, "3 3") + ")",
       {{"bd", "Cd", "cd"}}},
      // (b ##1 c) or (d ##2 c)
      {"(or " + bc + " (concat (0 0 " + d + ") (2 2 " + c + ")))",
       {{"b", "c"}, {"d", "-", "c"}}},
      // c within (b ##2 d)
      {"(within " + c + " (concat (0 0 " + b + ") (2 2 " + d + ")))",
       {{"bc", "-", "d"}, {"b", "c", "d"}, {"b", "-", "cd"}}},
      // ((b ##1 c) and (d ##2 b)) ##1 c
      {"(concat (0 0 (and " + bc + " (concat (0 0 " + d + ") (2 2 " + b + ")))) (1 1 " + c + "))",
       {{"bd", "c", "b", "c"}}},
      // d throughout (b ##[1:2] c)
      {"(throughout " + d + " " + window + ")", {{"bd", "cd"}, {"bd", "d", "cd"}}},
      // b ##1 (c[*0:1])[*2] ##1 d: each of the two repetitions may be empty.
      {"(concat (0 0 " + b + ") (1 1 " + times(times(c, "0 1"), "2 2") + ") (1 1 " + d + "))",
       {{"b", "d"}, {"b", "c", "d"}, {"b", "c", "c", "d"}}},
      // b[*2] has no choice, and b[*1:2] is settled by its shortest match.
      {times(b, "2 2"), {{"b", "b"}}},
      {times(b, "1 2"), {{"b"}}},
      // b[*0:2] and b[*0]: an empty match is none for a property.
      {times(b, "0 2"), {{"b"}}},
      {times(b, "0 0"), {}},
  };
  unsigned seed = 97531u;
  for (int round = 0; round < 200; ++round) {
    std::vector<std::string> waves(4, std::string(14, '0'));
    for (auto& wave : waves) {
      for (auto& value : wave) {
        seed = seed * 1664525u + 1013904223u;
        value = ((seed >> 16) & 1u) != 0 ? '1' : '0';
      }
    }
    for (const auto& form : forms) {
      std::vector<std::vector<std::string>> matches;
      for (const auto& match : form.matches) {
        matches.emplace_back();
        for (const auto& step : match) {
          matches.back().push_back(stepWave(waves, step));
        }
      }
      const std::string expected = firstStepsWithoutAnyMatch(waves[0], matches);
      // A weak sequence fails where no match is left when the steps to come
      // are the letter that satisfies every Boolean (IEEE 1800-2017, Annex F).
      // On it the first_match ends one step after b, too early for d[*3].
      const bool early = form.sequence.rfind("(intersect (first_match", 0) == 0;
      for (const char* strength : {"", "weak", "strong"}) {
        const std::string sequence = *strength == '\0'
                                         ? form.sequence
                                         : "(" + std::string(strength) + " " + form.sequence + ")";
        const bool weak = std::string(strength) != "strong";
        EXPECT_EQ(early && weak ? waves[0] : expected,
                  violations("(implies " + a + " " + sequence + ")", waves))
            << sequence << " on " << waves[0] << " " << waves[1] << " " << waves[2]
            << " " << waves[3];
      }
    }
  }

  // A sequence with no match at all fails in the step where the attempt
  // begins, also behind steps that can be followed: b ##1 c ##0 d[*0].
  EXPECT_EQ("1000",
            violations("(implies (leaf 0) (concat (0 0 (leaf 1)) (1 1 (leaf 2)) "
                       "(0 0 (repeat consecutive 0 0 (leaf 3)))))",
                       {"1000", "1000", "0100", "0000"}));

  // A sequence of bounded length never waits for ever, so its strong form
  // leaves nothing to check on infinite traces.
  EXPECT_TRUE(compile("(implies (leaf 0) (strong (concat (1 2 (leaf 1)) (1 1 (leaf 0)))))", 2)
                  .obligations.empty());

  // a |-> accept_on(c) (##[1:2] b ##1 b): the attempt fails in step 2, when
  // its second chance of b has gone, unless c comes by then.
  const char* accepted =
      "(implies (leaf 0) (accept_on (leaf 2) (concat (1 2 (leaf 1)) (1 1 (leaf 1)))))";
  EXPECT_EQ("001000", violations(accepted, {"100000", "000000", "000000"}));
  EXPECT_EQ("000000", violations(accepted, {"100000", "000000", "001000"}));
  EXPECT_EQ("001000", violations(accepted, {"100000", "000000", "000100"}));
  // Under a clock with an iff condition the steps of the choice are ticks:
  // here steps 0, 2, 4 and 5.
  const char* gated =
      "(clock_iff (leaf 2) (implies (leaf 0) (concat (1 2 (leaf 1)) (1 1 (leaf 1)))))";
  EXPECT_EQ("000010", violations(gated, {"100000", "000000", "101011"}));
  EXPECT_EQ("000000", violations(gated, {"100000", "001010", "101011"}));
  EXPECT_EQ("000001", violations(gated, {"100000", "000010", "101011"}));
}

TEST_F(PropertyExpressionTests, ConsequentsWithoutAnUpperBound) {
  const std::string a = "(leaf 0)";
  const std::string b = "(leaf 1)";
  const std::string c = "(leaf 2)";
  const std::string d = "(leaf 3)";
  const auto times = [](const std::string& kind, const std::string& x,
                        const std::string& count) {
    return "(repeat " + kind + " " + count + " " + x + ")";
  };
  const std::string firstB = times("goto", b, "1 1");
  const std::string after = "(concat (0 0 " + firstB + ") (1 1 " + c + "))";
  const std::string cd = "(concat (0 0 " + c + ") (1 1 " + d + "))";
  // Any number of free steps, and of steps without b.
  const Rounds any{{"-"}, 0, true};
  const Rounds noB{{"B"}, 0, true};
  struct Form {
    std::string sequence;
    // Each alternative, as its parts in a row.
    std::vector<std::vector<Rounds>> alternatives;
  };
  const Form forms[] = {
      // b[->1] ##1 c: c is due in the step after the first b.
      {after, {{noB, {{"b"}}, {{"c"}}}}},
      {"(concat (0 0 (weak " + firstB + ")) (1 1 " + c + "))", {{noB, {{"b"}}, {{"c"}}}}},
      // b[->1] alone is never violated, and b[*1:$] is settled by its first step.
      {firstB, {{noB, {{"b"}}}}},
      {times("consecutive", b, "1 $"), {{{{"b"}, 1, true}}}},
      // b[*1:$] ##1 c and b[*0:$] ##1 c
      {"(concat (0 0 " + times("consecutive", b, "1 $") + ") (1 1 " + c + "))",
       {{{{"b"}, 1, true}, {{"c"}}}}},
      {"(concat (0 0 " + times("consecutive", b, "0 $") + ") (1 1 " + c + "))",
       {{{{"b"}, 0, true}, {{"c"}}}}},
      // b ##[1:$] c ##1 d: the wait is in the middle.
      {"(concat (0 0 " + b + ") (1 $ " + c + ") (1 1 " + d + "))",
       {{{{"b"}}, any, {{"c"}}, {{"d"}}}}},
      // b ##[0:$] c ##1 d: c may come in the step of b.
      {"(concat (0 0 " + b + ") (0 $ " + c + ") (1 1 " + d + "))",
       {{{{"bc"}}, {{"d"}}}, {{{"b"}}, any, {{"c"}}, {{"d"}}}}},
      // ##[0:$] b ##1 c and ##[2:$] b ##1 c: the wait is in front.
      {"(concat (0 $ " + b + ") (1 1 " + c + "))", {{any, {{"b"}}, {{"c"}}}}},
      {"(concat (2 $ " + b + ") (1 1 " + c + "))", {{{{"-"}, 2, true}, {{"b"}}, {{"c"}}}}},
      // b[=2] ##1 c, b[=1:2] ##1 c, b[->1:2] ##1 c and b[->2:$] ##1 c
      {"(concat (0 0 " + times("nonconsecutive", b, "2 2") + ") (1 1 " + c + "))",
       {{noB, {{"b"}}, noB, {{"b"}}, noB, {{"c"}}}}},
      {"(concat (0 0 " + times("nonconsecutive", b, "1 2") + ") (1 1 " + c + "))",
       {{noB, {{"b"}}, noB, {{"c"}}}, {noB, {{"b"}}, noB, {{"b"}}, noB, {{"c"}}}}},
      {"(concat (0 0 " + times("goto", b, "1 2") + ") (1 1 " + c + "))",
       {{noB, {{"b"}}, {{"c"}}}, {noB, {{"b"}}, noB, {{"b"}}, {{"c"}}}}},
      {"(concat (0 0 " + times("goto", b, "2 $") + ") (1 1 " + c + "))",
       {{noB, {{"b"}}, any, {{"b"}}, {{"c"}}}}},
      // (b ##1 c)[*1:$] ##1 d
      {"(concat (0 0 " + times("consecutive", "(concat (0 0 " + b + ") (1 1 " + c + "))", "1 $") +
           ") (1 1 " + d + "))",
       {{{{"b", "c"}, 1, true}, {{"d"}}}}},
      // (b[*0:1] ##0 c)[*1:$] ##1 d: an empty b[*0:1] leaves the ##0 no step
      // to join, and the last step of the round before is not one either.
      {"(concat (0 0 " +
           times("consecutive",
                 "(concat (0 0 " + times("consecutive", b, "0 1") + ") (0 0 " + c + "))", "1 $") +
           ") (1 1 " + d + "))",
       {{{{"bc"}, 1, true}, {{"d"}}}}},
      // d throughout b[->1], and d throughout (b[*1:$] ##1 c)
      {"(throughout " + d + " " + firstB + ")", {{{{"Bd"}, 0, true}, {{"bd"}}}}},
      {"(throughout " + d + " (concat (0 0 " + times("consecutive", b, "1 $") + ") (1 1 " + c + ")))",
       {{{{"bd"}, 1, true}, {{"cd"}}}}},
      // b ##2 c[->1] ##1 d: the wait comes after steps that have no choice.
      {"(concat (0 0 " + b + ") (2 2 " + times("goto", c, "1 1") + ") (1 1 " + d + "))",
       {{{{"b"}}, {{"-"}}, {{"C"}, 0, true}, {{"c"}}, {{"d"}}}}},
      // b ##1 c ##0 d[->1]: the wait begins in the step of c.
      {"(concat (0 0 " + b + ") (1 1 " + c + ") (0 0 " + times("goto", d, "1 1") + "))",
       {{{{"b"}}, {{"cd"}}}, {{{"b"}}, {{"cD"}}, {{"D"}, 0, true}, {{"d"}}}}},
      // b[->1] ##0 c: c in the step of the first b.
      {"(concat (0 0 " + firstB + ") (0 0 " + c + "))", {{noB, {{"bc"}}}}},
      // b ##1 c[*0:$] ##1 d
      {"(concat (0 0 " + b + ") (1 1 " + times("consecutive", c, "0 $") + ") (1 1 " + d + "))",
       {{{{"b"}}, {{"c"}, 0, true}, {{"d"}}}}},
      // b ##1 (c ##1 d)[*0:$] ##0 b: the last step is the b in front when
      // the repetition is empty, and its last d otherwise.
      {"(concat (0 0 " + b + ") (1 1 " + times("consecutive", cd, "0 $") + ") (0 0 " + b + "))",
       {{{{"b"}}}, {{{"b"}}, {{"c", "d"}, 0, true}, {{"c"}}, {{"bd"}}}}},
      // (b[->1] ##1 c) or (d ##2 b)
      {"(or " + after + " (concat (0 0 " + d + ") (2 2 " + b + ")))",
       {{noB, {{"b"}}, {{"c"}}}, {{{"d"}}, {{"-"}}, {{"b"}}}}},
      // (b ##1 c[->1]) or (b ##1 d ##0 c[*0]): the second side has no match,
      // so a d after b keeps no attempt alive.
      {"(or (concat (0 0 " + b + ") (1 1 " + times("goto", c, "1 1") + ")) (concat (0 0 " + b +
           ") (1 1 " + d + ") (0 0 " + times("consecutive", c, "0 0") + ")))",
       {{{{"b"}}, {{"C"}, 0, true}, {{"c"}}}}},
  };
  unsigned seed = 86420u;
  for (int round = 0; round < 100; ++round) {
    std::vector<std::string> waves(4, std::string(12, '0'));
    for (auto& wave : waves) {
      for (auto& value : wave) {
        seed = seed * 1664525u + 1013904223u;
        value = ((seed >> 16) & 1u) != 0 ? '1' : '0';
      }
    }
    for (const auto& form : forms) {
      // Every match that the trace can show the start of: no form here needs
      // more than six steps to end a match that is under way.
      std::vector<std::vector<std::string>> matches;
      for (const auto& alternative : form.alternatives) {
        for (const auto& match : matchesOf(alternative, waves[0].size() + 6)) {
          matches.emplace_back();
          for (const auto& step : match) {
            matches.back().push_back(stepWave(waves, step));
          }
        }
      }
      const std::string expected = firstStepsWithoutAnyMatch(waves[0], matches);
      for (const char* strength : {"", "weak"}) {
        const std::string sequence = *strength == '\0'
                                         ? form.sequence
                                         : "(" + std::string(strength) + " " + form.sequence + ")";
        ASSERT_EQ(expected, violations("(implies " + a + " " + sequence + ")", waves))
            << sequence << " on " << waves[0] << " " << waves[1] << " " << waves[2]
            << " " << waves[3];
      }
    }
  }

  // a |-> b[->1] ##1 c with the first b in step 3: c is due in step 4.
  const std::string property = "(implies " + a + " " + after + ")";
  EXPECT_EQ("0000100", violations(property, {"1000000", "0001000", "0000000"}));
  EXPECT_EQ("0000000", violations(property, {"1000000", "0001000", "0000100"}));
  // Without a b nothing is due: an attempt that waits is not a violation.
  EXPECT_EQ("0000000", violations(property, {"1000000", "0000000", "0000000"}));
  // Attempts that wait for the same b are at one place: the monitor has a
  // bit for each place, here to wait for b and to ask c, and they fail as one.
  EXPECT_EQ("0000100", violations(property, {"1110000", "0001000", "0000000"}));
  EXPECT_EQ(2u, compile(property, 3).monitor.size());
  // a |=> b[->1] ##1 c: the b of step 0 is not counted.
  EXPECT_EQ("0000100", violations("(implies_next " + a + " " + after + ")",
                                  {"1000000", "1001000", "0100000"}));
  // a |-> b[=1] ##1 c: after the b, c is due before the next b.
  EXPECT_EQ("0000100",
            violations("(implies " + a + " (concat (0 0 " + times("nonconsecutive", b, "1 1") +
                           ") (1 1 " + c + ")))",
                       {"1000000", "0100100", "0000000"}));
  // A sequence with no match at all fails in the step where the attempt
  // begins: b[->1] ##0 c[*0].
  EXPECT_EQ("1000", violations("(implies " + a + " (concat (0 0 " + firstB + ") (0 0 " +
                                   times("consecutive", c, "0 0") + ")))",
                               {"1000", "0100", "0000"}));
  // The goto form is its expansion: !b[*0:$] ##1 b.
  expectSameViolations(property, "(implies " + a + " (concat (0 0 " +
                                     times("consecutive", "(not " + b + ")", "0 $") + ") (1 1 " +
                                     b + ") (1 1 " + c + ")))");

  // a |-> accept_on(d) (b[->1] ##1 c): a d by the step of the failure ends
  // the attempt, also while it waits.
  const std::string accepted = "(implies " + a + " (accept_on " + d + " " + after + "))";
  EXPECT_EQ("0000100", violations(accepted, {"1000000", "0001000", "0000000", "0000000"}));
  EXPECT_EQ("0000000", violations(accepted, {"1000000", "0001000", "0000000", "0000100"}));
  EXPECT_EQ("0000000", violations(accepted, {"1000000", "0001000", "0000000", "0100000"}));
  // Under a clock with an iff condition the steps are ticks: here steps 0,
  // 2, 4 and 6. The b of step 3 is not seen, and c is due in step 6.
  const std::string gated = "(clock_iff " + d + " " + property + ")";
  EXPECT_EQ("0000001", violations(gated, {"1000000", "0001100", "0000010", "1010101"}));
  EXPECT_EQ("0000000", violations(gated, {"1000000", "0001100", "0000001", "1010101"}));

  // A step that eleven conditions decide is one too many.
  std::string all = a;
  for (int leaf = 1; leaf <= 10; ++leaf) {
    all = "(and " + all + " (leaf " + std::to_string(leaf) + "))";
  }
  EXPECT_NE(std::string::npos,
            unsupportedReason("(implies " + a + " " + times("goto", all, "1 1") + ")", 11)
                .find("at most 10 conditions"));
  // `##0` between two choices of 128 sequences joins each last step of the
  // first with each first step of the second: too many edges.
  std::string choice = cd;
  for (int count = 1; count < 128; ++count) {
    choice = "(or " + choice + " " + cd + ")";
  }
  EXPECT_NE(std::string::npos,
            unsupportedReason("(implies " + a + " (concat (0 0 " + choice + ") (0 0 " + choice +
                                  ") (1 1 " + firstB + ")))",
                              4)
                .find("16384 edges"));
}

TEST_F(PropertyExpressionTests, ReportsWhatItCannotCompile) {
  // A sequence on the left side of until is supported. One on the right of
  // a strong until is followed for one attempt, on a clock that may stop
  // too.
  EXPECT_EQ("", unsupportedReason("(implies (leaf 0) (s_until (concat (1 1 (leaf 1))) (leaf 0)))", 2));
  EXPECT_EQ("", unsupportedReason("(implies (leaf 0) (s_until (leaf 0) (concat (1 1 (leaf 1)))))", 2));
  EXPECT_EQ("", unsupportedReason("(clock_iff (leaf 2) (implies (leaf 0) "
                                  "(s_until (leaf 0) (concat (1 1 (leaf 1))))))",
                                  3));
  // A choice of matches on the right is followed with or without an upper
  // bound on the length of the matches. The strong form without such a
  // bound is followed for one attempt, on a clock that may stop too.
  EXPECT_EQ("", unsupportedReason(
                    "(implies (leaf 0) (concat (1 2 (leaf 1)) (1 1 (leaf 0))))", 2));
  EXPECT_EQ("", unsupportedReason(
                    "(implies (leaf 0) (concat (1 $ (leaf 1)) (1 1 (leaf 0))))", 2));
  EXPECT_EQ("", unsupportedReason(
                    "(implies (leaf 0) (strong (concat (1 $ (leaf 1)) (1 1 (leaf 0)))))", 2));
  EXPECT_EQ("", unsupportedReason("(clock_iff (leaf 2) (implies (leaf 0) "
                                  "(strong (concat (1 $ (leaf 1)) (1 1 (leaf 0))))))",
                                  3));
  // The steps in front of the choice do not count for the limit of 128.
  EXPECT_EQ("", unsupportedReason("(implies (leaf 0) (concat (0 0 (leaf 1)) (200 200 (leaf 0)) "
                                  "(1 100 (leaf 1)) (1 1 (leaf 0))))",
                                  2));
  // So are `intersect`, `within`, `first_match` and `and` of two sequences,
  // on either side, also when their matches have no upper bound on their
  // length.
  EXPECT_EQ("", unsupportedReason("(implies (intersect (leaf 0) (leaf 1)) (leaf 0))", 2));
  EXPECT_EQ("", unsupportedReason(
                    "(implies (first_match (concat (0 0 (leaf 0)) (1 $ (leaf 1)))) (leaf 0))", 2));
  // The sets of places of `first_match` are made over the values of the
  // conditions of one step, ten at most.
  std::string eleven = "(leaf 0)";
  for (int i = 1; i <= 10; ++i) {
    eleven = "(and " + eleven + " (leaf " + std::to_string(i) + "))";
  }
  EXPECT_NE(std::string::npos,
            unsupportedReason("(implies (leaf 0) (first_match (concat (0 0 " + eleven +
                                  ") (1 $ (leaf 1)))))",
                              11)
                .find("`first_match` followed through places is supported when at most "
                      "10 conditions"));
  // Its sets of places, and the places of a product, have a limit too.
  EXPECT_NE(std::string::npos,
            unsupportedReason("(implies (leaf 2) (first_match (concat (0 $ (leaf 0)) "
                              "(11 11 (leaf 1)))))",
                              3)
                .find("up to 1024 sets of places"));
  EXPECT_NE(std::string::npos,
            unsupportedReason("(implies (leaf 2) (intersect (repeat consecutive 70 $ (concat "
                              "(0 0 (leaf 0)) (1 1 (leaf 1)))) (repeat consecutive 80 $ (concat "
                              "(0 0 (leaf 1)) (1 2 (leaf 0))))))",
                              3)
                .find("up to 4096 states"));
  // `or` of a strong and a weak sequence. A strong side that may wait for
  // ever is refused.
  const std::string strongStep = "(strong (concat (0 0 (leaf 0)) (1 1 (leaf 1))))";
  EXPECT_EQ("", unsupportedReason(
                    "(or " + strongStep + " (concat (0 0 (leaf 1)) (1 1 (leaf 0))))", 3));
  EXPECT_EQ("", unsupportedReason(
                    "(or " + strongStep + " (concat (0 0 (leaf 1)) (1 $ (leaf 0))))", 3));
  // A strong side without a bound: strong(b ##[1:$] a) or (a ##1 b) fails
  // in no step, and on a loop where neither side matches.
  const std::string openSide = "(or (strong (concat (0 0 (leaf 1)) (1 $ (leaf 0)))) "
                               "(concat (0 0 (leaf 0)) (1 1 (leaf 1))))";
  EXPECT_EQ("0000", violations(openSide, {"0000", "0000", "0000"}));
  EXPECT_TRUE(failsByWaiting(openSide, {"0000", "0000", "0000"}, 0));
  EXPECT_FALSE(failsByWaiting(openSide, {"1010", "0101", "0000"}, 0));
  EXPECT_TRUE(failsByWaitingAtTicks(openSide, {"0000", "0000", "0000"}, 0));
  EXPECT_FALSE(failsByWaitingAtTicks(openSide, {"1010", "0101", "0000"}, 0));
  // The same through a nested `or`.
  const std::string nested = "(or (or (strong (concat (0 0 (leaf 1)) (1 $ (leaf 0)))) "
                             "(strong (concat (0 0 (leaf 1)) (1 $ (leaf 2))))) "
                             "(concat (0 0 (leaf 0)) (1 1 (leaf 1))))";
  EXPECT_TRUE(failsByWaiting(nested, {"0000", "0000", "0000"}, 0));
  EXPECT_FALSE(failsByWaiting(nested, {"0000", "1111", "0010"}, 0));
  EXPECT_TRUE(failsByWaitingAtTicks(nested, {"0000", "0000", "0000"}, 0));
  EXPECT_FALSE(failsByWaitingAtTicks(nested, {"0000", "1111", "0010"}, 0));
  // A strong side with a bound, on a clock that may stop.
  EXPECT_EQ("", unsupportedReason(
                    "(clock_iff (leaf 2) (or " + strongStep + " (concat (1 1 (leaf 0)))))", 3));
  // A repetition that may be empty is matched on the left.
  EXPECT_EQ("", unsupportedReason("(implies (repeat consecutive 0 2 (leaf 0)) (leaf 1))", 2));
  EXPECT_NE(std::string::npos, unsupportedReason("(leaf 7)", 2).find("leaf index"));
  EXPECT_NE(std::string::npos,
            unsupportedReason("(implies (leaf 0) (concat (5000 5000 (leaf 1))))", 2)
                .find("4096"));
  EXPECT_FALSE(unsupportedReason("(frobnicate (leaf 0))", 1).empty());
}

TEST_F(PropertyExpressionTests, SequencesUnderWeakOrAndIf) {
  // a |-> weak(##1 b): b is due one step after a.
  EXPECT_EQ("0010", violations("(implies (leaf 0) (weak (concat (1 1 (leaf 1)))))",
                               {"1100", "0100"}));
  // weak(a ##1 b) |-> a.
  EXPECT_EQ("0010",
            violations("(implies (weak (concat (0 0 (leaf 0)) (1 1 (leaf 1)))) (leaf 0))",
                       {"1100", "0110"}));
  // ((##1 a) or b) |-> a: either sequence starts the check.
  EXPECT_EQ("0010", violations("(implies (or (concat (1 1 (leaf 0))) (leaf 1)) (leaf 0))",
                               {"1000", "1010"}));
  // if (a) (a |=> b) else b.
  const char* conditional = "(if (leaf 0) (implies_next (leaf 0) (leaf 1)) (leaf 1))";
  EXPECT_EQ("0101", violations(conditional, {"1010", "0000"}));
  EXPECT_EQ("0000", violations(conditional, {"1010", "0101"}));
  // strong and weak of a Boolean are the Boolean.
  EXPECT_EQ("0100", violations("(implies (leaf 0) (strong (leaf 1)))", {"1100", "1011"}));

  // A cover accepts the same sequence forms.
  auto compiled = compile("(weak (concat (0 0 (leaf 0)) (1 1 (leaf 1))))", 2, true);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_EQ("0110", simulate(compiled, {"1100", "0110"}));
  compiled = compile("(or (concat (1 1 (leaf 0))) (leaf 1))", 2, true);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_EQ("0101", simulate(compiled, {"1100", "0001"}));

  // An antecedent that is never true is compiled without a monitor bit.
  size_t nextVar = kMonitorVarBase;
  PropertyCompiler compiler({BoolExpr::createFalse(), BoolExpr::Var(kLeafVarBase)},
                            [&nextVar]() { return nextVar++; });
  compiled = compiler.compileViolation(parsePropertyTerm("(implies_next (leaf 0) (leaf 1))"));
  EXPECT_TRUE(compiled.supported());
  EXPECT_EQ(0u, compiled.monitor.size());
  EXPECT_EQ(BoolExpr::createFalse(), compiled.signal);
}

TEST_F(PropertyExpressionTests, RefusesMalformedAndUnsupportedTerms) {
  struct Case {
    const char* term;
    const char* reason;
    bool cover = false;
  };
  const Case cases[] = {
      // Delays that are not numbers in range.
      {"(implies (concat ((leaf 0) 1 (leaf 0))) (leaf 1))", ": concat delay"},
      {"(implies (concat (x 1 (leaf 0))) (leaf 1))", ": concat delay"},
      {"(implies (concat (2000000 2000000 (leaf 0))) (leaf 1))", ": concat delay"},
      {"(implies (concat (2 1 (leaf 0))) (leaf 1))", ": concat delay"},
      {"(implies (leaf 0) (concat (x 1 (leaf 1)) (1 1 (leaf 0))))", ": concat delay"},
      {"(implies (concat (0 5000 (leaf 0))) (leaf 1))", "delay window wider"},
      // Lists of the wrong shape.
      {"(implies (concat x) (leaf 1))", ": concat element"},
      {"(implies (leaf 0) (concat x (1 1 (leaf 1))))", ": concat element"},
      {"(concat x)", ": concat element", true},
      {"(implies (strong (leaf 0) (leaf 1)) (leaf 0))", ": strong"},
      {"(implies (leaf 0) (weak (leaf 1) (leaf 0)))", ": weak"},
      {"(implies (or (concat (1 1 (leaf 0)))) (leaf 0))", ": or"},
      {"(implies (repeat consecutive 1 2) (leaf 0))", ": repeat"},
      {"(implies (repeat consecutive x 2 (leaf 0)) (leaf 1))", ": repeat range"},
      {"(implies (leaf 0) (repeat consecutive x 2 (leaf 1)))", ": repeat range"},
      {"(implies (leaf 0))", ": implies"},
      {"(if (leaf 0))", ": if"},
      {"(if (implies_next (leaf 0) (leaf 1)) (leaf 0))", ": if condition"},
      // Operators and operands outside the supported subset.
      {"((leaf 0) (leaf 1))", "operator `?`"},
      {"x", "operator `?`"},
      {"(not x)", "negation"},
      {"(implies ((leaf 0)) (leaf 1))", "`?` is not supported as a sequence"},
      {"(implies (frobnicate (leaf 0)) (leaf 1))",
       "`frobnicate` is not supported as a sequence"},
      {"(implies (leaf 0) (weak (frobnicate (leaf 1))))",
       "`frobnicate` is not supported in a consequent"},
      {"(implies (repeat consecutive 5000 5000 (leaf 0)) (leaf 1))",
       "repetition count above"},
      {"(implies (repeat sideways 1 1 (leaf 0)) (leaf 1))", ": repeat kind"},
      {"(implies (throughout (concat (1 1 (leaf 0))) (leaf 1)) (leaf 0))", ": throughout"},
      {"(implies (leaf 0) (repeat consecutive 5000 5000 (leaf 1)))", "this repetition count"},
      {"(implies (repeat goto 1 1 (concat (1 1 (leaf 0)))) (leaf 1))", ": repeat kind"},
      // A consequent whose matches have no upper bound on their length.
      {"(implies (leaf 0) (concat (0 0 (frobnicate (leaf 1))) (1 $ (leaf 0)) (1 1 (leaf 1))))",
       "`frobnicate` is not supported in a consequent"},
      // It has a size limit: of the automaton, and of the monitor.
      {"(implies (leaf 0) (repeat consecutive 3000 $ (concat (0 0 (leaf 1)) (1 1 (leaf 0)))))",
       "up to 4096 states"},
      {"(implies (leaf 0) (repeat consecutive 5000 $ (leaf 1)))", "repetition count above 4096"},
      {"(implies (leaf 0) (concat (0 $ (leaf 1)) (12 12 (leaf 0))))", "at most 1024 monitor bits"},
      // Lists of the wrong shape inside it.
      {"(implies (leaf 0) (concat (0 0 (repeat goto 1 1 (leaf 1))) x))", ": concat element"},
      {"(implies (leaf 0) (concat (0 0 (repeat goto 1 1 (leaf 1))) (x 1 (leaf 0))))",
       ": concat delay"},
      {"(implies (leaf 0) (concat (0 0 (repeat goto 1 1 (leaf 1))) (1 1 (repeat consecutive 1))))",
       ": repeat"},
      {"(implies (leaf 0) (concat (0 0 (repeat goto 1 1 (leaf 1))) "
       "(1 1 (repeat consecutive x 1 (leaf 0)))))",
       ": repeat range"},
      {"(implies (leaf 0) (concat (0 0 (repeat goto 1 1 (leaf 1))) "
       "(1 1 (repeat sideways 1 1 (leaf 0)))))",
       ": repeat kind"},
      {"(implies (leaf 0) (concat (0 0 (repeat goto 1 1 (leaf 1))) "
       "(1 1 (throughout (concat (1 1 (leaf 0))) (leaf 1)))))",
       ": throughout"},
      // A long one is followed through places, with their limits.
      {"(implies (leaf 0) (concat (1 100 (leaf 1)) (1 100 (leaf 0))))", "at most 1024 monitor bits"},
      {"(implies (leaf 0) (concat (0 0 (leaf 1)) (40 40 (leaf 0)) (1 100 (leaf 1)) (1 100 (leaf 0))))",
       "at most 1024 monitor bits"},
      // Short enough, but too large: a count over a long run of steps.
      {"(implies (intersect (repeat goto 1 8 (leaf 1)) (repeat consecutive 1 128 (leaf 0))) (leaf 0))",
       "at most 1024 monitor bits"},
      // Lists of the wrong shape inside such a sequence.
      {"(implies (intersect (leaf 0)) (leaf 1))", ": intersect"},
      {"(implies (first_match (leaf 0) (leaf 1)) (leaf 1))", ": first_match"},
      {"(implies (intersect (frobnicate (leaf 0)) (leaf 1)) (leaf 1))",
       "`frobnicate` is not supported as a sequence"},
      {"(implies (intersect (repeat consecutive 1) (leaf 1)) (leaf 1))", ": repeat"},
      {"(implies (intersect (repeat consecutive x 1 (leaf 0)) (leaf 1)) (leaf 1))",
       ": repeat range"},
      {"(implies (intersect (repeat sideways 1 1 (leaf 0)) (leaf 1)) (leaf 1))",
       ": repeat kind"},
      {"(implies (intersect (repeat consecutive 5000 5000 (leaf 0)) (leaf 1)) (leaf 1))",
       "repetition count above"},
      {"(implies (intersect (throughout (concat (1 1 (leaf 0))) (leaf 1)) (leaf 1)) (leaf 1))",
       ": throughout"},
      {"(implies (intersect (concat x) (leaf 0)) (leaf 1))", ": concat element"},
      {"(implies (concat (0 0 (concat x))) (leaf 1))", ": concat element"},
      {"(implies (concat (0 0 (intersect (leaf 0)))) (leaf 1))", ": intersect"},
      {"(implies (concat (0 0 (leaf 0)) (1 1 (repeat consecutive 1))) (leaf 1))", ": repeat"},
      {"(implies (intersect (concat (x 1 (leaf 0))) (leaf 0)) (leaf 1))", ": concat delay"},
      {"(nexttime 1 2 (leaf 0))", "nexttime with a range"},
      {"(always x 2 (leaf 0))", ": always range"},
      {"(always 0 5000 (leaf 0))", "delay window wider"},
      {"(s_eventually x 3 (leaf 0))", ": s_eventually range"},
      {"(s_eventually 1 (leaf 0))", ": s_eventually"},
      // The weak form has a bounded range.
      {"(eventually (leaf 0))", ": eventually range"},
      {"(eventually 1 $ (leaf 0))", ": eventually range"},
      {"(implies (leaf 0) (concat (1 5000 (leaf 1))))", "delay longer"},
      // Abort operators.
      {"(accept_on (leaf 0))", ": accept_on"},
      {"(accept_on (concat (1 1 (leaf 0))) (leaf 1))", ": abort condition"},
      // The gate belongs to the whole property.
      {"(implies (leaf 0) (clock_iff (leaf 1) (leaf 0)))", "`clock_iff`"},
      {"(clock_iff (concat (1 1 (leaf 0))) (leaf 1))", "`clock_iff`"},
  };
  for (const auto& entry : cases) {
    const auto reason = unsupportedReason(entry.term, 2, entry.cover);
    EXPECT_NE(std::string::npos, reason.find(entry.reason))
        << entry.term << ": " << reason;
  }
  // Long sequences on the left, and every sequence under `reject_on`, are
  // followed through places.
  for (const char* term :
       {"(implies (first_match (repeat consecutive 1 200 (leaf 0))) (leaf 1))",
        "(reject_on (leaf 0) (implies (leaf 1) (repeat goto 1 1 (leaf 0))))",
        "(reject_on (leaf 0) (implies (leaf 1) (concat (1 2 (leaf 0)) (1 1 (leaf 1)))))",
        "(reject_on (leaf 0) (implies (first_match (concat (0 0 (leaf 1)) (1 2 (leaf 1)))) "
        "(leaf 1)))",
        "(implies (leaf 0) (reject_on (leaf 1) (concat (1 $ (leaf 0)))))"}) {
    EXPECT_EQ("", unsupportedReason(term, 2)) << term;
  }
  // A property on the right of until or under a ranged eventually.
  for (const char* term :
       {"(eventually 1 2 (concat (1 2 (leaf 0))))",
        "(reject_on (leaf 0) (eventually 1 2 (concat (0 0 (leaf 1)) (1 1 (leaf 1)))))",
        "(until (leaf 0) (concat (1 1 (leaf 1))))", "(s_eventually 1 3 (always (leaf 0)))",
        "(eventually 1 3 (always (leaf 0)))"}) {
    EXPECT_EQ("", unsupportedReason(term, 2)) << term;
  }
  // The strong form of a choice of matches without an upper bound on their
  // length, `not` of such a sequence and a liveness part under `reject_on`
  // are followed for one attempt, on a clock that may stop too.
  for (const char* term :
       {"(implies (leaf 0) (strong (repeat goto 1 1 (leaf 1))))",
        "(implies (leaf 0) (strong (repeat consecutive 1 $ (concat (0 0 (leaf 1)) (1 1 (leaf 0))))))",
        "(implies (leaf 0) (strong (or (repeat goto 1 1 (leaf 1)) (concat (1 1 (leaf 0))))))",
        "(implies (leaf 0) (or (strong (repeat goto 1 1 (leaf 1))) (strong (concat (1 1 (leaf 0))))))",
        "(not (repeat goto 1 $ (leaf 0)))",
        "(not (concat (0 0 (leaf 0)) (1 1 (repeat nonconsecutive 1 $ (leaf 1)))))",
        "(reject_on (leaf 0) (s_eventually (leaf 1)))",
        "(reject_on (leaf 0) (implies (leaf 1) (s_until (leaf 1) (leaf 0))))"}) {
    EXPECT_EQ("", unsupportedReason(term, 2)) << term;
    EXPECT_EQ("", unsupportedReason(std::string("(clock_iff (leaf 2) ") + term + ")", 3))
        << term;
  }
  // s_eventually always (##1 a): from some step on a holds for good.
  const char* forGood = "(s_eventually (always (concat (1 1 (leaf 0)))))";
  EXPECT_FALSE(failsByWaiting(forGood, {"0011", "0000"}, 2));
  EXPECT_TRUE(failsByWaiting(forGood, {"0110", "0000"}, 0));
  EXPECT_FALSE(failsByWaitingAtTicks(forGood, {"0011", "0000"}, 2));
  EXPECT_TRUE(failsByWaitingAtTicks(forGood, {"0110", "0000"}, 0));
}

TEST_F(PropertyExpressionTests, AbortOperators) {
  // a |-> accept_on(c) (##2 b): a c while the attempt waits, or in the step
  // of its check, ends it as a success. One step later it comes too late.
  const char* accept = "(implies (leaf 0) (accept_on (leaf 2) (concat (2 2 (leaf 1)))))";
  EXPECT_EQ("00100", violations(accept, {"10000", "00000", "00000"}));
  EXPECT_EQ("00000", violations(accept, {"10000", "00000", "01000"}));
  EXPECT_EQ("00000", violations(accept, {"10000", "00000", "00100"}));
  EXPECT_EQ("00100", violations(accept, {"10000", "00000", "00010"}));
  // A c in the step of a: nothing is asked.
  EXPECT_EQ("00000", violations(accept, {"10000", "00000", "10000"}));

  // The same with reject_on: a c while the attempt is under way fails it,
  // also in the step where it begins and in the step where it would succeed.
  const char* reject = "(implies (leaf 0) (reject_on (leaf 2) (concat (2 2 (leaf 1)))))";
  EXPECT_EQ("00000", violations(reject, {"10000", "00100", "00000"}));
  EXPECT_EQ("01000", violations(reject, {"10000", "00100", "01000"}));
  EXPECT_EQ("00100", violations(reject, {"10000", "00100", "00100"}));
  EXPECT_EQ("00000", violations(reject, {"10000", "00100", "00010"}));
  EXPECT_EQ("10000", violations(reject, {"10000", "00100", "10000"}));
  // Without a there is no attempt to reject.
  EXPECT_EQ("00000", violations(reject, {"00000", "00000", "11111"}));

  // a |-> reject_on(c) ##[1:3] b: once b came nothing is under way.
  const char* window = "(implies (leaf 0) (reject_on (leaf 2) (concat (1 3 (leaf 1)))))";
  EXPECT_EQ("0000000", violations(window, {"1000000", "0100000", "0010000"}));
  EXPECT_EQ("0010000", violations(window, {"1000000", "0001000", "0010000"}));
  EXPECT_EQ("0100000", violations(window, {"1000000", "0100000", "0100000"}));
  EXPECT_EQ("0001000", violations(window, {"1000000", "0000000", "0000000"}));
  // a ##1 b[->2] |-> reject_on(c) d: the wait for b on the left is not under
  // the reject_on, and no monitor bit is left behind the second b.
  const char* afterWait =
      "(implies (concat (0 0 (leaf 0)) (1 1 (repeat goto 2 2 (leaf 1)))) "
      "(reject_on (leaf 2) (leaf 3)))";
  EXPECT_EQ("000000", violations(afterWait, {"100000", "010100", "001010", "000100"}));
  EXPECT_EQ("000100", violations(afterWait, {"100000", "010100", "000100", "000100"}));
  EXPECT_EQ(3u, compile("(implies (repeat goto 2 2 (leaf 0)) (leaf 1))", 2).monitor.size());
  // a |-> reject_on(c) b[->1], and a |-> reject_on(c) ##[1:$] b: a c before
  // the b fails the attempt, a c after it does not.
  const char* waitB = "(implies (leaf 0) (reject_on (leaf 2) (repeat goto 1 1 (leaf 1))))";
  EXPECT_EQ("0010000", violations(waitB, {"1000000", "0001000", "0010000"}));
  EXPECT_EQ("0000000", violations(waitB, {"1000000", "0001000", "0000100"}));
  const char* openB = "(implies (leaf 0) (reject_on (leaf 2) (concat (1 $ (leaf 1)))))";
  EXPECT_EQ("0001000", violations(openB, {"1000000", "0000010", "0001000"}));
  EXPECT_EQ("0000000", violations(openB, {"1000000", "0000010", "0000001"}));
  // An attempt whose left side can no longer match is not under way: the
  // left side is read on the letter that satisfies every Boolean
  // (IEEE 1800-2017, Annex F), and a b that is also b ##1 b never matches.
  EXPECT_EQ("00000", violations("(reject_on (leaf 2) (implies (intersect (leaf 0) (concat "
                                "(0 0 (leaf 0)) (1 1 (leaf 1)))) (leaf 3)))",
                                {"11111", "11111", "11111", "00000"}));
  EXPECT_EQ("00000", violations("(reject_on (leaf 2) (implies (concat (0 0 (leaf 0)) (1 1 "
                                "(intersect (leaf 1) (concat (0 0 (leaf 1)) (1 1 (leaf 1)))))) "
                                "(leaf 3)))",
                                {"11111", "11111", "01010", "00000"}));
  // A left side with first_match inside intersect is not read under an abort
  // operator: the property is refused, with the reason.
  const char* abortAroundFirstMatch =
      "an abort operator around `first_match` inside `intersect` or `within` is not supported";
  EXPECT_NE(std::string::npos,
            unsupportedReason("(implies (leaf 0) (reject_on (leaf 2) (implies (intersect "
                              "(first_match (concat (1 $ (leaf 1)))) (or (concat (1 1 (leaf 3))) "
                              "(concat (1 1 (repeat goto 2 2 (leaf 1)))))) (leaf 3))))",
                              4)
                .find(abortAroundFirstMatch));
  EXPECT_NE(std::string::npos,
            unsupportedReason("(implies (leaf 2) (reject_on (leaf 4) (implies (intersect (concat "
                              "(0 0 (leaf 0)) (2 $ (leaf 0))) (first_match (repeat goto 1 $ "
                              "(leaf 1)))) (leaf 3))))",
                              5)
                .find(abortAroundFirstMatch));

  const std::string a = "(leaf 0)";
  const std::string b = "(leaf 1)";
  const std::string c = "(leaf 2)";
  const std::string d = "(leaf 3)";
  const auto no = [](const std::string& x) { return "(not " + x + ")"; };
  const auto both = [](const std::string& x, const std::string& y) {
    return "(and " + x + " " + y + ")";
  };
  const auto either = [](const std::string& x, const std::string& y) {
    return "(or " + x + " " + y + ")";
  };
  const auto next = [](const std::string& x, const std::string& y) {
    return "(implies_next " + x + " " + y + ")";
  };
  // accept_on(c) (a |=> b): an a outside c asks for b or c in the next step.
  expectSameViolations("(accept_on " + c + " " + next(a, b) + ")",
                       next(both(a, no(c)), either(b, c)));
  // reject_on(c) (a |=> b): no c may come, in the next step either.
  expectSameViolations("(reject_on " + c + " " + next(a, b) + ")",
                       both(no(c), next(both(a, no(c)), both(b, no(c)))));
  // With every step a tick the sync forms are the same.
  expectSameViolations("(sync_accept_on " + c + " " + next(a, b) + ")",
                       "(accept_on " + c + " " + next(a, b) + ")");
  expectSameViolations("(sync_reject_on " + c + " " + next(a, b) + ")",
                       "(reject_on " + c + " " + next(a, b) + ")");
  // The outer operator wins when both conditions hold in one step.
  expectSameViolations(
      "(accept_on " + c + " (reject_on " + d + " " + next(a, b) + "))",
      either(c, both(no(d), next(both(a, both(no(c), no(d))), either(c, both(b, no(d)))))));
  expectSameViolations(
      "(reject_on " + d + " (accept_on " + c + " " + next(a, b) + "))",
      both(no(d), next(both(a, both(no(c), no(d))), both(no(d), either(c, b)))));
  // a |-> always b under each: b is due in the steps from a on that come
  // before a c. With accept_on the first c ends it; with reject_on that step
  // fails.
  const std::string before =
      "(concat (0 0 " + a + ") (0 0 (repeat consecutive 1 $ " + no(c) + ")))";
  const std::string firstC = "(concat (0 0 " + a + ") (0 0 (repeat goto 1 1 " + c + ")))";
  expectSameViolations("(implies " + a + " (accept_on " + c + " (always " + b + ")))",
                       "(implies " + before + " " + b + ")");
  expectSameViolations("(implies " + a + " (reject_on " + c + " (always " + b + ")))",
                       both("(implies " + before + " " + b + ")",
                            "(implies " + firstC + " (not (leaf 4)))"));

  // A window on a sequence under accept_on: a c after the step that settles
  // the failure comes too late. With one step to begin in, eventually [1:1] s
  // is the sequence ##1 s.
  expectSameViolations(
      "(implies " + a + " (accept_on " + c + " (eventually 1 1 (concat (0 0 " + b +
          ") (2 2 " + d + ")))))",
      "(implies " + a + " (accept_on " + c + " (concat (1 1 " + b + ") (2 2 " + d +
          "))))");

  // An accepted attempt owes nothing more: its target is met by c too.
  auto compiled = compile("(accept_on (leaf 1) (s_eventually (leaf 0)))", 2);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  ASSERT_EQ(1u, compiled.obligations.size());
  const auto value = [](BoolExpr* expr, bool first, bool second) {
    return expr->evaluate({{kLeafVarBase, first}, {kLeafVarBase + 1, second}});
  };
  EXPECT_TRUE(value(compiled.obligations[0].trigger, false, false));
  EXPECT_FALSE(value(compiled.obligations[0].trigger, false, true));
  EXPECT_FALSE(value(compiled.obligations[0].target, false, false));
  EXPECT_TRUE(value(compiled.obligations[0].target, true, false));
  EXPECT_TRUE(value(compiled.obligations[0].target, false, true));
}

TEST_F(PropertyExpressionTests, ClockWithAnIffCondition) {
  // @(clk iff g) a |=> b: b is due at the next step where g holds.
  const char* gated = "(clock_iff (leaf 2) (implies_next (leaf 0) (leaf 1)))";
  EXPECT_EQ("0000000", violations(gated, {"1000000", "0000100", "1000100"}));
  EXPECT_EQ("0000100", violations(gated, {"1000000", "0100000", "1000100"}));
  // An a outside a tick starts nothing.
  EXPECT_EQ("0000000", violations(gated, {"0100000", "0000000", "1000100"}));
  // A Boolean is checked at the ticks only.
  EXPECT_EQ("0010", violations("(clock_iff (leaf 1) (leaf 0))", {"0101", "0011"}));
  // A cover counts ticks too: a ##1 b.
  auto compiled = compile("(clock_iff (leaf 2) (concat (0 0 (leaf 0)) (1 1 (leaf 1))))", 3, true);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_EQ("0001", simulate(compiled, {"1000", "0001", "1001"}));
  EXPECT_EQ("0000", simulate(compiled, {"1000", "0001", "1011"}));

  const std::string a = "(leaf 0)";
  const std::string b = "(leaf 1)";
  const std::string c = "(leaf 2)";
  const std::string g = "(leaf 3)";
  const std::string ag = "(and " + a + " " + g + ")";
  // The n-th next step where g holds.
  const auto ticks = [&](int count) {
    return "(1 1 (repeat goto " + std::to_string(count) + " " + std::to_string(count) + " " +
           g + "))";
  };
  const auto under = [&](const std::string& property) {
    return "(clock_iff " + g + " " + property + ")";
  };
  // a |=> b and a |-> ##2 b.
  expectSameViolations(under("(implies_next " + a + " " + b + ")"),
                       "(implies (concat (0 0 " + ag + ") " + ticks(1) + ") " + b + ")");
  expectSameViolations(under("(implies " + a + " (concat (2 2 " + b + ")))"),
                       "(implies (concat (0 0 " + ag + ") " + ticks(2) + ") " + b + ")");
  // a |-> ##[1:2] b: it fails at the second tick, when b was false at both.
  expectSameViolations(under("(implies " + a + " (concat (1 2 " + b + ")))"),
                       "(implies (concat (0 0 " + ag + ") " + ticks(1) + " (0 0 (not " + b +
                           ")) " + ticks(1) + ") " + b + ")");
  // a ##1 c |-> b: the left side waits for its ticks as well.
  expectSameViolations(under("(implies (concat (0 0 " + a + ") (1 1 " + c + ")) " + b + ")"),
                       "(implies (concat (0 0 " + ag + ") " + ticks(1) + " (0 0 " + c + ")) " +
                           b + ")");
  // a |-> (b until c), and always.
  expectSameViolations(
      under("(implies " + a + " (until " + b + " " + c + "))"),
      "(implies " + ag + " (until (or (not " + g + ") " + b + ") (and " + g + " " + c + ")))");
  expectSameViolations(under("(implies " + a + " (always " + b + "))"),
                       "(implies " + ag + " (always (or (not " + g + ") " + b + ")))");
  // sync_accept_on(c) (a |=> b): c counts at a tick only.
  expectSameViolations(
      under("(sync_accept_on " + c + " (implies_next " + a + " " + b + "))"),
      "(implies (concat (0 0 (and " + ag + " (not " + c + "))) " + ticks(1) + ") (or " + b +
          " " + c + "))");

  // What is awaited has to come at a tick.
  compiled = compile("(clock_iff (leaf 1) (s_eventually (leaf 0)))", 2);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  ASSERT_EQ(1u, compiled.obligations.size());
  const auto value = [](BoolExpr* expr, bool first, bool second) {
    return expr->evaluate({{kLeafVarBase, first}, {kLeafVarBase + 1, second}});
  };
  EXPECT_TRUE(value(compiled.obligations[0].trigger, false, true));
  EXPECT_FALSE(value(compiled.obligations[0].trigger, true, false));
  EXPECT_TRUE(value(compiled.obligations[0].target, true, true));
  EXPECT_FALSE(value(compiled.obligations[0].target, true, false));
  // A gate that is always true is no gate.
  size_t nextVar = kMonitorVarBase;
  PropertyCompiler compiler({BoolExpr::Var(kLeafVarBase), BoolExpr::createTrue()},
                            [&nextVar]() { return nextVar++; });
  compiled = compiler.compileViolation(
      parsePropertyTerm("(clock_iff (leaf 1) (implies (leaf 0) (s_nexttime (leaf 0))))"));
  EXPECT_TRUE(compiled.supported()) << compiled.unsupportedReason;
}

// A property with parts on several clocks that the operators do not read one
// by one is followed as a whole, one step of the model at a time. Each part
// waits for the ticks of its own clock, as the rewrite rules for clocks give
// it (IEEE 1800-2017, Annex F): `b` under `c` is `!c[*0:$] ##1 c && b`,
// written below as `c[->1] ##0 b`.
TEST_F(PropertyExpressionTests, PartsOnSeveralClocksFollowedAsAWhole) {
  // go |-> @(c1) (a ##[1:2] b) ##1 @(c2) a: a choice of matches before a
  // change of clock. The leaves are go, a, b, c1 and c2.
  const char* choice =
      "(implies (leaf 0) (concat (0 0 (clock (leaf 3) (concat (0 0 (leaf 1)) (1 2 (leaf 2)))))"
      " (1 1 (clock (leaf 4) (leaf 1)))))";
  const std::string go = "1000000000";
  const std::string c1 = "0101010000";
  // b at the second tick of c1 only: a is due at the first tick of c2 after it.
  EXPECT_EQ("0000001000", violations(choice, {go, "0100000000", "0000010000", c1, "0000001010"}));
  EXPECT_EQ("0000000000", violations(choice, {go, "0100001000", "0000010000", c1, "0000001010"}));
  // b at both ticks: each match goes on to its own tick of c2, and the
  // attempt fails when the last one does.
  EXPECT_EQ("0000001000", violations(choice, {go, "0100000000", "0001010000", c1, "0000101000"}));
  EXPECT_EQ("0000000000", violations(choice, {go, "0100100000", "0001010000", c1, "0000101000"}));
  EXPECT_EQ("0000000000", violations(choice, {go, "0100001000", "0001010000", c1, "0000101000"}));
  // b at neither tick: it fails at the second one.
  EXPECT_EQ("0000010000", violations(choice, {go, "0100000000", "0000000000", c1, "0000001010"}));
  // c1 stops: the weak sequence waits, and nothing is reported.
  EXPECT_EQ("0000000000",
            violations(choice, {go, "0100000000", "0000010000", "0100000000", "0000001010"}));

  const std::string a = "(leaf 0)";
  const std::string b = "(leaf 1)";
  const std::string k1 = "(leaf 2)";
  const std::string k2 = "(leaf 3)";
  const std::string anyStep = "(leaf 4)";
  // x at the first tick of clock at or after this step, and x at one of the
  // ticks low to high after the step before.
  const auto at = [](const std::string& clock, const std::string& x) {
    return "(0 0 (repeat goto 1 1 " + clock + ")) (0 0 " + x + ")";
  };
  const auto after = [](const std::string& clock, const std::string& x, int low = 1,
                        int high = 1) {
    return "(1 1 (repeat goto " + std::to_string(low) + " " + std::to_string(high) + " " +
           clock + ")) (0 0 " + x + ")";
  };
  const auto under = [](const std::string& clock, const std::string& part) {
    return "(clock " + clock + " " + part + ")";
  };
  const auto top = [&](const std::string& property) {
    return "(clock_edge " + k1 + " " + property + ")";
  };
  const std::string ab = "(concat (0 0 " + a + ") (1 1 " + b + "))";
  const std::string abOnK2 = "(concat " + at(k2, a) + " " + after(k2, b) + ")";
  const std::string bOnK2 = "(concat " + at(k2, b) + ")";
  const std::string aOnK2 = "(concat " + at(k2, a) + ")";
  // a |-> @(k1) (b ##[1:2] a) ##1 @(k2) b.
  expectSameViolations(
      "(implies " + a + " (concat (0 0 " + under(k1, "(concat (0 0 " + b + ") (1 2 " + a + "))") +
          ") (1 1 " + under(k2, b) + ")))",
      "(implies " + a + " (concat " + at(k1, b) + " " + after(k1, a, 1, 2) + " " + after(k2, b) +
          "))");
  // @(k1) a |=> (b or @(k2) a): an operator right after a change of clock.
  // `|=>` leads to the step after the match, whatever the clocks.
  expectSameViolations(
      top("(implies_next " + a + " (or " + b + " " + under(k2, a) + "))"),
      "(implies (concat (0 0 (and " + a + " " + k1 + ")) (1 1 " + anyStep + ")) (or (concat " +
          at(k1, b) + ") " + aOnK2 + "))");
  // @(k1) a until @(k2) b: `(k1 implies a) until (k1 and b on k2)`.
  expectSameViolations(top("(until " + a + " " + under(k2, b) + ")"),
                       "(implies " + k1 + " (until (or (not " + k1 + ") " + a + ") (and " + k1 +
                           " " + bOnK2 + ")))");
  // @(k1) 1 |-> not @(k2) (a ##1 b), and a #-# @(k2) b. A property begins
  // on one clock, the one written in front of it (IEEE 1800-2017, 16.16):
  // the part on the other clock comes after a first part on that clock.
  // One tick of k1, in step 0, and ticks of k2 in steps 1 and 3.
  const std::string once = "10000000";
  const std::string twice = "01010000";
  const std::string notOnK2 = top("(implies " + anyStep + " (not " + under(k2, ab) + "))");
  EXPECT_EQ("00010000", violations(notOnK2, {"01000000", "00010000", once, twice, once}));
  EXPECT_EQ("00000000", violations(notOnK2, {"01000000", "00000000", once, twice, once}));
  expectSameViolations(top("(followed_by " + a + " " + under(k2, b) + ")"),
                       "(implies " + k1 + " (followed_by " + a + " " + bOnK2 + "))");
  // `or`, `iff` and `implies` with a property on each side, after a first
  // part on the clock of the property.
  expectSameViolations(
      top("(implies " + anyStep + " (or " + ab + " " +
          under(k2, "(concat (0 0 " + b + ") (1 1 " + a + "))") + "))"),
      "(implies " + k1 + " (or (weak (concat (0 0 " + a + ") " + after(k1, b) +
          ")) (weak (concat " + at(k2, b) + " " + after(k2, a) + "))))");
  // One side holds and the other one does not: in step 3, where a ##1 b
  // fails after b at the first tick, and in step 1, where a is 0 and b is 1.
  const std::string iffOnK2 =
      top("(implies " + anyStep + " (iff " + under(k2, ab) + " " + under(k2, b) + "))");
  EXPECT_EQ("00010000", violations(iffOnK2, {"01000000", "01000000", once, twice, once}));
  EXPECT_EQ("00000000", violations(iffOnK2, {"01000000", "01010000", once, twice, once}));
  EXPECT_EQ("01000000", violations(iffOnK2, {"00000000", "01000000", once, twice, once}));
  // The right side is a at the tick of k1: without it, a match of the left
  // side fails the property.
  const std::string impliesOnK2 =
      top("(implies " + anyStep + " (property_implies " + under(k2, ab) + " " + a + "))");
  EXPECT_EQ("00010000", violations(impliesOnK2, {"01000000", "00010000", once, twice, once}));
  EXPECT_EQ("00000000", violations(impliesOnK2, {"11000000", "00010000", once, twice, once}));
  // `nexttime` and `always` count the ticks of their own clock.
  expectSameViolations(
      top("(implies " + a + " (nexttime (or " + b + " " + under(k2, a) + ")))"),
      "(implies (concat (0 0 (and " + a + " " + k1 + ")) (1 1 (repeat goto 1 1 " + k1 +
          "))) (or " + b + " " + aOnK2 + "))");
  expectSameViolations(
      top("(implies " + a + " (always (or " + b + " " + under(k2, a) + ")))"),
      "(implies (and " + a + " " + k1 + ") (always (or (not " + k1 + ") (or " + b + " " + aOnK2 +
          "))))");
  // Two sequences on the same clock may be joined by `intersect`.
  expectSameViolations(
      "(implies " + a + " (intersect " + under(k1, "(concat (0 0 " + b + ") (1 1 " + a + "))") +
          " " + under(k1, ab) + "))",
      "(implies " + a + " (concat " + at(k1, "(and " + a + " " + b + ")") + " " +
          after(k1, "(and " + a + " " + b + ")") + "))");

  // What a property owes when a clock stops. A clock written with `clock`
  // never stops: waiting for its ticks asks nothing. One written with
  // `clock_gated` may stop, and a strong part that waits for it then fails.
  const auto owed = [](const std::string& term) {
    const auto compiled = compile(term, 4);
    EXPECT_TRUE(compiled.supported()) << term << ": " << compiled.unsupportedReason;
    return compiled.obligations.size();
  };
  const auto parts = [&](const std::string& node) {
    return "(concat (0 0 (" + node + " " + k2 + " (concat (0 0 " + b + ") (1 2 " + a +
           ")))) (1 1 " + b + "))";
  };
  EXPECT_EQ(0u, owed(top("(implies " + a + " " + parts("clock") + ")")));
  EXPECT_EQ(0u, owed(top("(implies " + a + " " + parts("clock_gated") + ")")));
  EXPECT_EQ(0u, owed(top("(implies " + a + " (strong " + parts("clock") + "))")));
  // The negation of a weak sequence is strong.
  EXPECT_EQ(0u, owed(top("(implies " + a + " (not (clock " + k2 + " " + ab + ")))")));
  // A strong part that waits for a clock that may stop can be violated by
  // waiting for ever, and so can `s_eventually` of a part on another clock.
  // One attempt is followed, and it owes. The clock of the property itself
  // may stop under `clock_iff`.
  const std::string strongGated = top("(implies " + a + " (strong " + parts("clock_gated") + "))");
  for (const std::string& term :
       {strongGated, top("(implies " + a + " (not (clock_gated " + k2 + " " + ab + ")))"),
        "(clock_iff " + k1 + " (implies " + a + " (strong " + parts("clock") + ")))",
        top("(implies " + a + " (s_eventually " + under(k2, ab) + "))")}) {
    EXPECT_EQ(1u, owed(term)) << term;
  }
  // a at the tick of k1 in step 0; b, then a, at the ticks of k2 in steps 1
  // and 2; b at the tick of k1 in step 3. It fails when k2 stops after its
  // first tick, or never ticks.
  const std::vector<std::string> met = {"10100", "01010", "10011", "01100"};
  EXPECT_FALSE(failsByWaiting(strongGated, met, 4));
  EXPECT_TRUE(failsByWaiting(strongGated, {met[0], met[1], met[2], "01000"}, 4));
  EXPECT_TRUE(failsByWaiting(strongGated, {met[0], met[1], met[2], "00000"}, 4));

  // What the standard does not allow stays refused, and the reason names the
  // clause (IEEE 1800-2017, 16.13.1).
  const std::string onK1 = under(k1, b);
  const std::string onK2 = under(k2, a);
  for (const std::string& term :
       {"(implies " + a + " (intersect " + onK1 + " " + onK2 + "))",
        "(not (within " + onK1 + " " + under(k2, ab) + "))",
        "(not (throughout " + a + " " + under(k2, ab) + "))",
        "(implies " + a + " (strong (or " + onK1 + " " + onK2 + ")))",
        "(implies " + a + " (concat (0 0 " + under(k1, "(concat (0 0 " + b + ") (1 2 " + a + "))") +
            ") (2 2 " + onK2 + ")))",
        "(implies " + a + " (concat (0 0 " + under(k1, "(concat (0 0 " + b + ") (1 2 " + a + "))") +
            ") (1 2 " + onK2 + ")))"}) {
    EXPECT_NE(std::string::npos,
              unsupportedReason(term, 4).find("the standard lets only ##0 and ##1 join"))
        << term;
  }
  // Two sequences on the same clock are allowed. `and` and `within` also
  // count ticks of the clock around them (Annex F.3.4.2.4), so they are
  // taken when that is their clock.
  for (const std::string op : {"within", "and"}) {
    const std::string joined = "(" + op + " " + onK2 + " " + under(k2, ab) + ")";
    for (const bool cover : {false, true}) {
      EXPECT_NE(std::string::npos,
                unsupportedReason(top("(implies " + a + " (concat (0 0 " + b + ") (1 1 " +
                                      joined + ")))"),
                                  4, cover)
                    .find("`" + op + "` of two sequences on one clock that is not the clock "
                          "around them"))
          << op;
    }
  }
  // The leading clock of an `intersect` is the one written on both sides.
  const PropertyTerm sameClock =
      parsePropertyTerm("(not (intersect " + onK2 + " " + under(k2, ab) + "))");
  ASSERT_NE(nullptr, leadingClock(sameClock));
  EXPECT_EQ(k2, "(leaf " + leadingClock(sameClock)->items[1].items[1].atom + ")");
  EXPECT_EQ(nullptr,
            leadingClock(parsePropertyTerm("(not (intersect " + onK1 + " " + onK2 + "))")));
  // For `or`, `intersect` and `first_match`, and for neighbours joined by
  // ##1, a clock written on each operand is the same as one written in
  // front of them (Annex F.5.1.1).
  const std::string ba = "(concat (0 0 " + b + ") (1 1 " + a + "))";
  const std::string bOrA = "(concat (0 0 " + a + ") (1 2 " + b + "))";
  const auto afterB = [&](const std::string& part) {
    return top("(implies " + a + " (concat (0 0 " + b + ") (1 1 " + part + ")))");
  };
  for (const std::string op : {"or", "intersect"}) {
    expectSameViolations(afterB("(" + op + " " + under(k2, ab) + " " + under(k2, ba) + ")"),
                         afterB(under(k2, "(" + op + " " + ab + " " + ba + ")")));
    expectSameViolations(afterB("(" + op + " (concat (0 0 " + under(k2, a) + ") (1 1 " +
                                under(k2, b) + ")) " + under(k2, ba) + ")"),
                         afterB(under(k2, "(" + op + " " + ab + " " + ba + ")")));
  }
  expectSameViolations(afterB("(intersect (first_match " + under(k2, bOrA) + ") " +
                              under(k2, ab) + ")"),
                       afterB(under(k2, "(intersect (first_match " + bOrA + ") " + ab + ")")));
  for (const std::string& term :
       {"(implies " + a + " (concat (0 0 " + under(k1, "(repeat consecutive 0 1 " + b + ")") +
            ") (1 1 " + onK2 + ")))",
        "(implies " + a + " (concat (0 0 " + onK1 + ") (1 1 " +
            under(k2, "(repeat consecutive 0 $ " + a + ")") + ")))"}) {
    EXPECT_NE(std::string::npos,
              unsupportedReason(term, 4).find("does not allow a part that can match empty"))
        << term;
  }
  // A property that begins on two clocks is refused, and the reason names the
  // clause (IEEE 1800-2017, 16.16).
  for (const std::string& term :
       {top("(or " + ab + " " + under(k2, "(concat (0 0 " + b + ") (1 1 " + a + "))") + ")"),
        top("(property_implies " + under(k2, ab) + " " + a + ")"),
        "(strong (or " + onK1 + " " + onK2 + "))"}) {
    EXPECT_NE(std::string::npos,
              unsupportedReason(term, 4).find("the standard asks that a property begins on one "
                                              "clock only (IEEE 1800-2017, 16.16)"))
        << term;
  }
  // One that begins on one clock, but not the one written in front of it, is
  // not read yet.
  for (const std::string& term :
       {top("(not " + under(k2, ab) + ")"),
        top("(iff " + under(k2, ab) + " " + under(k2, b) + ")"),
        top("(not (clock_gated " + k2 + " " + ab + "))")}) {
    EXPECT_NE(std::string::npos,
              unsupportedReason(term, 4).find("a property whose first part is on another clock "
                                              "than the one written in front of it is not "
                                              "supported yet"))
        << term;
  }
}

// Changes of clock as the standard reads them: after `|=>`, inside a part
// that begins on a clock of its own, and where the standard allows none. The
// leaves are a, b, k1 and k2; the fifth one is 1 in every step, or a third
// clock.
TEST_F(PropertyExpressionTests, ChangesOfClockByTheRulesOfTheStandard) {
  const std::string a = "(leaf 0)";
  const std::string b = "(leaf 1)";
  const std::string k1 = "(leaf 2)";
  const std::string k2 = "(leaf 3)";
  const std::string anyStep = "(leaf 4)";
  const std::string k3 = "(leaf 4)";
  const auto at = [](const std::string& clock, const std::string& x) {
    return "(0 0 (repeat goto 1 1 " + clock + ")) (0 0 " + x + ")";
  };
  const auto after = [](const std::string& clock, const std::string& x) {
    return "(1 1 (repeat goto 1 1 " + clock + ")) (0 0 " + x + ")";
  };
  const auto under = [](const std::string& clock, const std::string& part) {
    return "(clock " + clock + " " + part + ")";
  };
  const auto mayStop = [](const std::string& clock, const std::string& part) {
    return "(clock_gated " + clock + " " + part + ")";
  };
  const auto top = [&](const std::string& property) {
    return "(clock_edge " + k1 + " " + property + ")";
  };
  const auto owed = [](const std::string& term) {
    const auto compiled = compile(term, 5);
    EXPECT_TRUE(compiled.supported()) << term << ": " << compiled.unsupportedReason;
    return compiled.obligations.size();
  };
  const std::string aOnK1 = "(and " + a + " " + k1 + ")";

  // @(k1) a |=> @(k2) b: the right side begins one step after the match and
  // waits there for the first tick of its own clock (IEEE 1800-2017, Annex
  // F, derived forms). The same with the change of clock on the left side:
  // @(k1) a ##1 @(k2) b |=> a.
  expectSameViolations(top("(implies_next " + a + " " + under(k2, b) + ")"),
                       "(implies (concat (0 0 " + aOnK1 + ") (1 1 " + anyStep + ")) (concat " +
                           at(k2, b) + "))");
  expectSameViolations(
      top("(implies_next (concat (0 0 " + a + ") (1 1 " + under(k2, b) + ")) " + a + ")"),
      "(implies (concat (0 0 " + aOnK1 + ") " + after(k2, b) + " (1 1 " + anyStep +
          ")) (concat " + at(k1, a) + "))");
  // The right side waits by its own strength: a weak one owes nothing when
  // its clock stops. A strong one can be violated by waiting for ever: one
  // attempt is followed, and it owes that tick.
  const std::string strongNext =
      top("(implies_next " + a + " " + mayStop(k2, "(strong " + b + ")") + ")");
  EXPECT_EQ(1u, owed(strongNext));
  // a at the tick of k1 in step 0, and the tick of k2 in step 2.
  EXPECT_FALSE(failsByWaiting(strongNext, {"1000", "0010", "1001", "0010", "0000"}, 3));
  EXPECT_TRUE(failsByWaiting(strongNext, {"1000", "0010", "1001", "0000", "0000"}, 3));
  // A tick of k2 in the step of a comes too early for `|=>`.
  EXPECT_TRUE(failsByWaiting(strongNext, {"1000", "1000", "1001", "1000", "0000"}, 3));
  EXPECT_EQ(0u, owed(top("(implies_next " + a + " " + mayStop(k2, "(weak " + b + ")") + ")")));
  EXPECT_EQ(0u, owed(top("(implies_next " + a + " " + mayStop(k2, b) + ")")));
  EXPECT_EQ(0u, owed(top("(implies_next " + a + " " + under(k2, "(strong " + b + ")") + ")")));

  // @(k1) a |-> @(k2) (b |=> a): a `|=>` whose two sides have no clock
  // inside begins its right side at the next tick of the clock around it,
  // and the wait for that tick is part of its left side.
  const std::string next = "(implies_next " + b + " " + a + ")";
  expectSameViolations(top("(implies " + a + " " + under(k2, next) + ")"),
                       "(implies (concat (0 0 " + aOnK1 + ") " + at(k2, b) +
                           " (1 1 (repeat goto 1 1 " + k2 + "))) " + a + ")");
  expectSameViolations(
      top("(implies " + a + " (or " + b + " " + under(k2, next) + "))"),
      "(implies " + aOnK1 + " (or " + b + " (implies (concat " + at(k2, b) +
          " (1 1 (repeat goto 1 1 " + k2 + "))) " + a + ")))");
  // So a strong right side owes nothing when that clock stops. `#=#` asks
  // for the tick, and owes it.
  const std::string nextStrong = "(implies_next " + b + " (strong " + b + "))";
  EXPECT_EQ(0u, owed(top("(implies " + a + " " + mayStop(k2, nextStrong) + ")")));
  EXPECT_EQ(0u, owed(top("(implies " + a + " (or " + b + " " + mayStop(k2, nextStrong) + "))")));
  EXPECT_EQ(1u, owed(top("(implies " + a + " " +
                         mayStop(k2, "(followed_by_next " + b + " (strong " + b + "))") + ")")));

  // A part under k2 whose body begins on a clock of its own does not wait
  // for k2 first (IEEE 1800-2017, 16.16.1). With k1 as that clock, b is read
  // at the tick of k1 where a holds, and nothing is owed when k2 stops.
  for (const std::string& body :
       {under(k1, b), "(strong " + under(k1, b) + ")", "(weak " + under(k1, b) + ")"}) {
    expectSameViolations(top("(implies " + a + " " + under(k2, body) + ")"),
                         "(implies " + aOnK1 + " " + b + ")");
  }
  EXPECT_EQ(0u, owed(top("(implies " + a + " " +
                         mayStop(k2, "(strong " + under(k1, b) + ")") + ")")));
  EXPECT_EQ(1u, owed(top("(implies " + a + " " + mayStop(k2, "(strong " + b + ")") + ")")));
  // With a third clock: a at the tick of k1 in step 0, k3 ticks in steps 1
  // and 4, k2 in step 2. b is read in step 1, not at the tick of k3 after
  // the one of k2.
  for (const std::string& body :
       {under(k3, b), "(strong " + under(k3, b) + ")", "(weak " + under(k3, b) + ")"}) {
    const std::string term = top("(implies " + a + " " + under(k2, body) + ")");
    EXPECT_EQ("010000", violations(term, {"100000", "000010", "100000", "001000", "010010"}))
        << term;
    EXPECT_EQ("000000", violations(term, {"100000", "010000", "100000", "001000", "010010"}))
        << term;
  }
  // Without a clock of its own the part is read at the tick of k2.
  EXPECT_EQ("001000", violations(top("(implies " + a + " " + under(k2, b) + ")"),
                                 {"100000", "010010", "100000", "001000", "010010"}));
  // A part that begins on a clock of its own beside one that begins on k2,
  // right after the change of clock. `and` and `or` join two properties
  // there, and the clock in front of them goes on each side (IEEE 1800-2017,
  // Annex F.5.1.2). A cover reads them too.
  for (const std::string op : {"or", "and"}) {
    const std::string term =
        top("(implies " + a + " " + under(k2, "(" + op + " " + b + " " + under(k3, a) + ")") + ")");
    expectSameViolations(term, top("(implies " + a + " (" + op + " " + under(k2, b) + " " +
                                   under(k2, under(k3, a)) + "))"));
    EXPECT_EQ("", unsupportedReason(term, 5, true)) << term;
  }

  // A repetition or a first_match of a sequence on two clocks: the reason
  // names the clause (IEEE 1800-2017, 16.13.1).
  const std::string twoClocks =
      "(concat (0 0 " + under(k1, b) + ") (1 1 " + under(k2, a) + "))";
  for (const std::string& term :
       {top("(implies " + a + " (repeat consecutive 2 2 " + twoClocks + "))"),
        top("(implies " + a + " (repeat consecutive 1 2 " + twoClocks + "))"),
        top("(implies " + a + " (repeat goto 1 1 " + twoClocks + "))"),
        top("(implies " + a + " (first_match " + twoClocks + "))"),
        top("(implies (repeat consecutive 2 2 (concat (0 0 " + a + ") (1 1 " + under(k2, b) +
            "))) " + under(k2, b) + ")")}) {
    EXPECT_NE(std::string::npos,
              unsupportedReason(term, 5).find("the standard lets only ##0 and ##1 join "
                                              "sequences of different clocks (IEEE 1800-2017, "
                                              "16.13.1)"))
        << term;
  }
  // On one clock both are read.
  for (const std::string& term :
       {top("(implies " + a + " (repeat consecutive 2 2 " + under(k2, b) + "))"),
        top("(implies " + a + " (first_match " +
            under(k2, "(concat (0 0 " + b + ") (1 2 " + a + "))") + "))")}) {
    EXPECT_EQ("", unsupportedReason(term, 5)) << term;
  }

  // A property begins on one clock (IEEE 1800-2017, 16.16): the one written
  // in front of it.
  EXPECT_NE(std::string::npos,
            unsupportedReason(top("(and " + a + " " + under(k2, b) + ")"), 5)
                .find("the standard asks that a property begins on one clock only (IEEE "
                      "1800-2017, 16.16)"));
  for (const std::string& term :
       {top("(implies " + under(k2, a) + " " + b + ")"),
        top("(accept_on " + a + " " + under(k2, b) + ")"),
        top("(strong " + under(k2, b) + ")")}) {
    EXPECT_NE(std::string::npos,
              unsupportedReason(term, 5).find("a property whose first part is on another "
                                              "clock than the one written in front of it is "
                                              "not supported yet"))
        << term;
  }
  // Of two clocks in a row the second one is the clock of the property, and
  // `nexttime` counts ticks of k1 before the part on k2.
  for (const std::string& term :
       {top(under(k2, "(implies " + a + " " + b + ")")),
        top("(nexttime " + under(k2, b) + ")")}) {
    EXPECT_EQ("", unsupportedReason(term, 5)) << term;
  }
}

// Abort operators next to a change of clock, by the rewrite rules for clocks
// (IEEE 1800-2017, Annex F).
TEST_F(PropertyExpressionTests, AbortsNextToAChangeOfClock) {
  // @(k1) sync_accept_on(c) @(k2) (a ##1 b): the condition is read at the
  // ticks of k1, the clock it is written under, also between two ticks of
  // k2. The leaves are a, b, c, k1 and k2; k1 ticks in steps 0 and 2, k2 in
  // steps 1 and 3.
  const auto aroundPart = [](const std::string& op, const std::string& b,
                             const std::string& c) {
    return violations("(clock_edge (leaf 3) (" + op + " (leaf 2) (clock (leaf 4) (concat (0 0 "
                      "(leaf 0)) (1 1 (leaf 1))))))",
                      {"0101", b, c, "1010", "0101"});
  };
  // Without b at the second tick of k2 the attempt of step 0 fails there.
  EXPECT_EQ("0001", aroundPart("sync_accept_on", "0000", "0000"));
  // A c at the tick of k1 between the two accepts it. At a tick of k2 alone
  // it is not read.
  EXPECT_EQ("0000", aroundPart("sync_accept_on", "0000", "0010"));
  EXPECT_EQ("0001", aroundPart("sync_accept_on", "0000", "0100"));
  EXPECT_EQ("0001", aroundPart("sync_accept_on", "0000", "0001"));
  // The same with sync_reject_on, and b at the second tick of k2.
  EXPECT_EQ("0000", aroundPart("sync_reject_on", "0001", "0000"));
  EXPECT_EQ("0010", aroundPart("sync_reject_on", "0001", "0010"));
  EXPECT_EQ("0000", aroundPart("sync_reject_on", "0001", "0100"));
  EXPECT_EQ("0000", aroundPart("sync_reject_on", "0001", "0001"));

  // @(k1) a ##1 @(k2) b |-> reject_on(c) d: the match ends at a tick of k2,
  // and d is read at the next tick of k1. The abort is watched from the step
  // where the match ends, before that tick of k1 too. The leaves are a, b,
  // c, d, k1 and k2; k1 ticks in steps 0 and 4, k2 in step 1.
  const auto afterMatch = [](const std::string& op, const std::string& c,
                             const std::string& d) {
    return violations("(clock_edge (leaf 4) (implies (concat (0 0 (leaf 0)) (1 1 (clock (leaf 5) "
                      "(leaf 1)))) (" + op + " (leaf 2) (leaf 3))))",
                      {"100000", "010000", c, d, "100010", "010000"});
  };
  EXPECT_EQ("000010", afterMatch("reject_on", "000000", "000000"));
  EXPECT_EQ("000000", afterMatch("reject_on", "000000", "000010"));
  // A c between the end of the match and the tick of k1 rejects, and so does
  // one in the step where the match ends. One step earlier nothing is under
  // way.
  EXPECT_EQ("001000", afterMatch("reject_on", "001000", "000010"));
  EXPECT_EQ("010000", afterMatch("reject_on", "010000", "000010"));
  EXPECT_EQ("000000", afterMatch("reject_on", "100000", "000010"));
  // The same steps accept with accept_on, where d does not come.
  EXPECT_EQ("000000", afterMatch("accept_on", "001000", "000000"));
  EXPECT_EQ("000000", afterMatch("accept_on", "010000", "000000"));
  EXPECT_EQ("000010", afterMatch("accept_on", "100000", "000000"));
  EXPECT_EQ("000010", afterMatch("accept_on", "000001", "000000"));

  // @(k1) a |-> @(k2) sync_accept_on(c) @(k3) b: the operand begins in the
  // step of a, without a wait for k2. Only c is read at the ticks of k2. The
  // leaves are a, b, c, k1, k2 and k3; a holds at the tick of k1 in step 0,
  // and k2 ticks in step 3.
  const auto underClock = [](const std::string& op, const std::string& b,
                             const std::string& c, const std::string& k3) {
    return violations("(clock_edge (leaf 3) (implies (leaf 0) (clock (leaf 4) (" + op +
                          " (leaf 2) (clock (leaf 5) (leaf 1))))))",
                      {"100000", b, c, "100000", "000100", k3});
  };
  // k3 ticks in step 1, before the tick of k2: b is read there, and a c that
  // is seen in step 3 only comes too late.
  EXPECT_EQ("010000", underClock("sync_accept_on", "000000", "000000", "010000"));
  EXPECT_EQ("000000", underClock("sync_accept_on", "010000", "000000", "010000"));
  EXPECT_EQ("010000", underClock("sync_accept_on", "000000", "111111", "010000"));
  // k3 ticks in step 4: a c at the tick of k2 ends the attempt before it. In
  // a step without a tick of k2 it is not read.
  EXPECT_EQ("000000", underClock("sync_accept_on", "000000", "000100", "000010"));
  EXPECT_EQ("000100", underClock("sync_reject_on", "000010", "000100", "000010"));
  EXPECT_EQ("000000", underClock("sync_reject_on", "000010", "001000", "000010"));
}

// An abort operator around a first_match inside intersect or within is not
// read. The leaves are a, b and c; the fourth one stands for 1.
TEST_F(PropertyExpressionTests, AbortAroundFirstMatchInsideIntersectIsRefused) {
  const char* reason =
      "an abort operator around `first_match` inside `intersect` or `within` is not supported";
  const std::string first = "(first_match (concat (1 3 (leaf 1))))";
  const std::string shared = "(intersect " + first + " (concat (2 2 (leaf 3))))";
  const std::string inside = "(within " + first + " (concat (0 0 (leaf 3)) (4 4 (leaf 3))))";
  for (const std::string op : {"accept_on", "reject_on", "sync_accept_on", "sync_reject_on"}) {
    for (const std::string& part : {shared, inside, "(strong " + shared + ")"}) {
      const std::string term = "(implies (leaf 0) (" + op + " (leaf 2) " + part + "))";
      EXPECT_NE(std::string::npos, unsupportedReason(term, 4).find(reason)) << term;
    }
  }
  // Also with a negation between the two, with the sequence on the left of
  // an implication, and in a cover.
  EXPECT_NE(std::string::npos,
            unsupportedReason("(implies (leaf 0) (not (reject_on (leaf 2) (not (strong " + shared +
                                  ")))))",
                              4)
                .find(reason));
  EXPECT_NE(std::string::npos,
            unsupportedReason("(accept_on (leaf 2) (implies " + shared + " (leaf 0)))", 4)
                .find(reason));
  EXPECT_NE(std::string::npos,
            unsupportedReason("(accept_on (leaf 2) (strong " + shared + "))", 4, true)
                .find(reason));
  // The same parts are read without the abort, with first_match outside the
  // operator, without first_match, and beside the abort.
  for (const std::string& term :
       {"(implies (leaf 0) (strong " + shared + "))",
        "(implies (leaf 0) (strong " + inside + "))",
        "(implies (leaf 0) (accept_on (leaf 2) (strong " + first + ")))",
        std::string("(implies (leaf 0) (accept_on (leaf 2) (strong (intersect (concat (1 3 "
                    "(leaf 1))) (concat (2 2 (leaf 3)))))))"),
        "(implies " + shared + " (accept_on (leaf 2) (leaf 0)))"}) {
    EXPECT_EQ("", unsupportedReason(term, 4)) << term;
  }
}

TEST_F(PropertyExpressionTests, RepetitionWithoutAnUpperBound) {
  // s ##0 a[->2:$] |-> b: the second a after s ends a match, and so does
  // every later one.
  const auto from = [](const std::string& repetition) {
    return "(implies (concat (0 0 (leaf 2)) (0 0 " + repetition + ")) (leaf 1))";
  };
  const std::vector<std::string> waves = {"0110101", "0000000", "1000000"};
  EXPECT_EQ("0010000", violations(from("(repeat goto 2 2 (leaf 0))"), waves));
  EXPECT_EQ("0010100", violations(from("(repeat goto 2 3 (leaf 0))"), waves));
  EXPECT_EQ("0010101", violations(from("(repeat goto 2 $ (leaf 0))"), waves));
  // The nonconsecutive match lasts through every step after the second a.
  EXPECT_EQ("0011111", violations(from("(repeat nonconsecutive 2 $ (leaf 0))"), waves));
  // An attempt begins in every step: here every a ends a match.
  EXPECT_EQ("0110101", violations("(implies (repeat goto 1 $ (leaf 0)) (leaf 1))",
                                  {"0110101", "0000000"}));
  EXPECT_EQ("0111111", violations("(implies (repeat nonconsecutive 1 $ (leaf 0)) (leaf 1))",
                                  {"0110101", "0000000"}));

  const std::string a = "(leaf 0)";
  const std::string b = "(leaf 1)";
  const std::string one = "(leaf 4)";
  const auto property = [&](const std::string& left) {
    return "(implies " + left + " " + b + ")";
  };
  // a[->1:$] is ##[0:$] a, and a[->2:$] is a[->1] ##[1:$] a.
  expectSameViolations(property("(repeat goto 1 $ " + a + ")"),
                       property("(concat (0 $ " + a + "))"));
  expectSameViolations(property("(repeat goto 2 $ " + a + ")"),
                       property("(concat (0 0 (repeat goto 1 1 " + a + ")) (1 $ " + a + "))"));
  // a[=2:$] is a[->2] ##[0:$] 1.
  expectSameViolations(
      property("(repeat nonconsecutive 2 $ " + a + ")"),
      property("(concat (0 0 (repeat goto 2 2 " + a + ")) (0 $ " + one + "))"));
  // More follows the repetition: a[->2:$] ##1 c.
  expectSameViolations(
      property("(concat (0 0 (repeat goto 2 $ " + a + ")) (1 1 (leaf 2)))"),
      property("(concat (0 0 (repeat goto 1 1 " + a + ")) (1 $ " + a + ") (1 1 (leaf 2)))"));
}

TEST_F(PropertyExpressionTests, UntilWithAPropertyOnItsLeft) {
  // a |-> ((nexttime b) until c): b is due one step after every step before
  // c.
  const char* until = "(implies (leaf 0) (until (nexttime (leaf 1)) (leaf 2)))";
  EXPECT_EQ("000000", violations(until, {"100000", "011100", "000100"}));
  EXPECT_EQ("001000", violations(until, {"100000", "010100", "000100"}));
  EXPECT_EQ("000100", violations(until, {"100000", "011000", "000100"}));
  // until_with: in the step of c too.
  const char* untilWith = "(implies (leaf 0) (until_with (nexttime (leaf 1)) (leaf 2)))";
  EXPECT_EQ("000010", violations(untilWith, {"100000", "011100", "000100"}));
  EXPECT_EQ("000000", violations(untilWith, {"100000", "011110", "000100"}));
  // The strong forms add that c comes.
  auto compiled = compile("(implies (leaf 0) (s_until (nexttime (leaf 1)) (leaf 2)))", 3);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_EQ("001000", simulate(compiled, {"100000", "010100", "000100"}));
  ASSERT_EQ(1u, compiled.obligations.size());
  EXPECT_EQ(BoolExpr::Var(kLeafVarBase), compiled.obligations[0].trigger);
  EXPECT_EQ(BoolExpr::Var(kLeafVarBase + 2), compiled.obligations[0].target);
  EXPECT_TRUE(compile(until, 3).obligations.empty());

  const std::string a = "(leaf 0)";
  const std::string c = "(leaf 2)";
  const std::string one = "(leaf 4)";
  // The steps where the left side is due: a ##0 (!c)[*1:$], and for
  // until_with the step of a and the step after each of those.
  const std::string before = "(concat (0 0 " + a + ") (0 0 (repeat consecutive 1 $ (not " + c + "))))";
  const std::string after = "(concat (0 0 " + a + ") (0 0 (repeat consecutive 1 $ (not " + c +
                            "))) (1 1 " + one + "))";
  for (const std::string left :
       {"(nexttime (leaf 1))", "(concat (1 1 (leaf 1)))", "(implies_next (leaf 3) (leaf 1))"}) {
    expectSameViolations("(implies " + a + " (until " + left + " " + c + "))",
                         "(implies " + before + " " + left + ")");
    expectSameViolations("(implies " + a + " (until_with " + left + " " + c + "))",
                         "(and (implies " + a + " " + left + ") (implies " + after + " " + left +
                             "))");
  }
}

TEST_F(PropertyExpressionTests, EventuallyAlwaysIsAnObligationThatMayStay) {
  // a |-> s_eventually always b: no step meets it and no step violates it;
  // what meets it is that b stays.
  auto compiled = compile("(implies (leaf 0) (s_eventually (always (leaf 1))))", 2);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_EQ("0000", simulate(compiled, {"1100", "0000"}));
  EXPECT_TRUE(compiled.monitor.empty());
  ASSERT_EQ(1u, compiled.obligations.size());
  EXPECT_EQ(BoolExpr::Var(kLeafVarBase), compiled.obligations[0].trigger);
  EXPECT_EQ(BoolExpr::createFalse(), compiled.obligations[0].target);
  EXPECT_EQ(BoolExpr::Var(kLeafVarBase + 1), compiled.obligations[0].stay);
  // An obligation of the other kind has no such part.
  compiled = compile("(s_eventually (leaf 0))", 1);
  ASSERT_EQ(1u, compiled.obligations.size());
  EXPECT_EQ(nullptr, compiled.obligations[0].stay);
  // s_eventually [2:$] always b begins two steps later.
  compiled = compile("(s_eventually 2 $ (always (leaf 0)))", 1);
  ASSERT_TRUE(compiled.supported()) << compiled.unsupportedReason;
  EXPECT_EQ(2u, compiled.monitor.size());
  ASSERT_EQ(1u, compiled.obligations.size());
  EXPECT_EQ(BoolExpr::Var(compiled.monitor[1].var), compiled.obligations[0].trigger);
  EXPECT_EQ(BoolExpr::Var(kLeafVarBase), compiled.obligations[0].stay);
  // Under accept_on the condition meets it.
  compiled = compile("(accept_on (leaf 1) (s_eventually (always (leaf 0))))", 2);
  ASSERT_EQ(1u, compiled.obligations.size());
  EXPECT_EQ(BoolExpr::Var(kLeafVarBase + 1), compiled.obligations[0].target);
  EXPECT_EQ(BoolExpr::Var(kLeafVarBase), compiled.obligations[0].stay);
}

// A recursive property is an instance, `(recursive n body)`, and the calls
// of it, `(call n)`. It holds when every unrolling of it holds, so the
// instance begins its body again in each step where a call is reached.
TEST_F(PropertyExpressionTests, RecursiveInstancesBeginTheirBodyAgain) {
  const std::string a = "(leaf 0)";
  const std::string b = "(leaf 1)";
  const std::string c = "(leaf 2)";
  const std::string go = "(leaf 3)";
  const std::string one = "(leaf 4)";
  const auto under = [&](const std::string& property) {
    return "(implies " + go + " " + property + ")";
  };
  const auto run = [&](const std::string& term, const std::string& wa,
                       const std::string& wb, const std::string& wgo) {
    return violations(term, {wa, wb, std::string(wa.size(), '0'), wgo,
                             std::string(wa.size(), '1')});
  };

  // p = a and (1 |=> p) is `always a`: a is owed from the step of go on,
  // with the one register of `always`.
  const std::string always =
      "(recursive 0 (and " + a + " (implies_next " + one + " (call 0))))";
  EXPECT_EQ("00010010", run(under(always), "11101101", "00000000", "01000000"));
  EXPECT_EQ("00000000", run(under(always), "00111111", "00000000", "00100000"));
  EXPECT_EQ(compile(under("(always " + a + ")"), 5).monitor.size(),
            compile(under(always), 5).monitor.size());
  expectSameViolations(under(always), under("(always " + a + ")"));
  expectSameViolations(under("(recursive 0 (and " + a + " (nexttime (call 0))))"),
                       under("(always " + a + ")"));

  // q = b or (a and (1 |=> q)) is `a until b`: a is owed in every step
  // before the first b, and b need not come.
  const std::string until =
      "(recursive 0 (or " + b + " (and " + a + " (implies_next " + one + " (call 0)))))";
  EXPECT_EQ("0010000", run(under(until), "1101000", "0000100", "1000000"));
  EXPECT_EQ("0000000", run(under(until), "1111000", "0000100", "1000000"));
  EXPECT_EQ("0000000", run(under(until), "1111111", "0000000", "1000000"));
  EXPECT_EQ(run(under("(until " + a + " " + b + ")"), "1101000", "0000100", "1000000"),
            run(under(until), "1101000", "0000100", "1000000"));
  expectSameViolations(
      under(until),
      "(implies (concat (0 0 " + go + ") (0 0 (repeat consecutive 1 $ (not " + b + ")))) " +
          a + ")");

  // The steps that an attempt reaches, as the ends of a sequence: every
  // second step, and the steps of two properties that call each other.
  const std::string even = "(or " + one + " (concat (0 0 (repeat consecutive 1 $ (concat (0 0 " +
                           one + ") (1 1 " + one + ")))) (1 1 " + one + ")))";
  expectSameViolations(under("(recursive 0 (and " + a + " (nexttime (nexttime (call 0)))))"),
                       under("(implies " + even + " " + a + ")"));
  const std::string phases = "(recursive 0 (and " + a + " (nexttime (recursive 1 (and " + b +
                             " (nexttime (call 0)))))))";
  const std::string phasesFlat =
      "(and (implies " + even + " " + a + ") (implies_next " + even + " " + b + "))";
  EXPECT_EQ(2u, compile(under(phases), 5).monitor.size());
  expectSameViolations(under(phases), under(phasesFlat));
  // A call from outside the instance begins it too, before or after it.
  const std::string second =
      "(nexttime (and (implies " + even + " " + b + ") (implies_next " + even + " " + a + ")))";
  expectSameViolations(under("(and " + phases + " (nexttime (call 1)))"),
                       under("(and " + phasesFlat + " " + second + ")"));
  expectSameViolations(under("(and (nexttime (call 1)) " + phases + ")"),
                       under("(and " + phasesFlat + " " + second + ")"));
  // A call behind a sequence, and two calls.
  expectSameViolations(
      under("(recursive 0 (and " + a + " (implies_next (concat (0 0 " + b + ") (1 1 " + c +
            ")) (call 0))))"),
      under("(implies (or " + one + " (concat (0 0 (repeat consecutive 1 $ (concat (0 0 " + b +
            ") (1 1 " + c + ")))) (1 1 " + one + "))) " + a + ")"));
  expectSameViolations(
      under("(recursive 0 (and " + a + " (and (implies_next " + b + " (call 0)) (implies " + c +
            " (nexttime (nexttime (call 0)))))))"),
      under("(implies (or " + one + " (concat (0 0 (repeat consecutive 1 $ (or " + b +
            " (concat (0 0 " + c + ") (1 1 " + one + "))))) (1 1 " + one + "))) " + a + ")"));
  // A call under `until`, `always` and `if`.
  expectSameViolations(
      under("(recursive 0 (and " + a + " (implies_next " + one + " (until (call 0) " + b + "))))"),
      under("(implies (or " + one + " (concat (0 0 " + one +
            ") (1 1 (repeat consecutive 1 $ (not " + b + "))))) " + a + ")"));
  expectSameViolations(
      under("(recursive 0 (and " + a + " (implies_next " + one + " (always (call 0)))))"),
      under("(always " + a + ")"));
  expectSameViolations(
      under("(recursive 0 (if " + b + " " + a + " (nexttime (call 0))))"),
      under("(implies (or " + b + " (concat (0 0 (repeat consecutive 1 $ (not " + b +
            "))) (1 1 " + b + "))) " + a + ")"));
  // Under an abort operator, and on a clock with a condition.
  expectSameViolations(under("(accept_on " + c + " " + always + ")"),
                       under("(accept_on " + c + " (always " + a + "))"));
  expectSameViolations("(clock_iff " + c + " " + under(always) + ")",
                       "(clock_iff " + c + " " + under("(always " + a + ")") + ")");
  expectSameViolations("(clock_iff " + c + " " + under(until) + ")",
                       "(clock_iff " + c + " (implies (concat (0 0 " + go +
                           ") (0 0 (repeat consecutive 1 $ (not " + b + ")))) " + a + "))");
  // The same where the ticks are those of one clock among several.
  expectSameViolations("(clock_edge " + c + " " + under(always) + ")",
                       "(clock_edge " + c + " " + under("(always " + a + ")") + ")");
  expectSameViolations("(clock_edge " + c + " " + under(phases) + ")",
                       "(clock_edge " + c + " " + under(phasesFlat) + ")");

  // What a strong operator in the body owes, it owes for every unrolling.
  const auto live = compile("(recursive 0 (and (s_eventually " + a + ") (nexttime (call 0))))", 1);
  ASSERT_TRUE(live.supported()) << live.unsupportedReason;
  EXPECT_EQ(compile("(always (s_eventually " + a + "))", 1).obligations.size(),
            live.obligations.size());
  EXPECT_EQ("0000", simulate(live, {"0100"}));

  // Where each attempt is followed apart from the others: a name next to
  // another property under `or`, on the right of `implies` and of `until`,
  // after `#-#` of a sequence whose matches have a longest one, and under
  // `reject_on`.
  const std::string twice = "(concat (0 0 " + b + ") (1 1 " + b + "))";
  expectSameFailure(under("(or " + twice + " " + always + ")"),
                    under("(or " + twice + " (always " + a + "))"));
  expectSameFailure(under("(property_implies " + twice + " " + always + ")"),
                    under("(property_implies " + twice + " (always " + a + "))"));
  expectSameFailure(under("(until " + b + " " + always + ")"),
                    under("(until " + b + " (always " + a + "))"));
  expectSameFailure(
      under("(followed_by (repeat consecutive 1 2 " + c + ") " + always + ")"),
      under("(followed_by (repeat consecutive 1 2 " + c + ") (always " + a + "))"));
  expectSameFailure(under("(reject_on " + c + " " + always + ")"),
                    under("(reject_on " + c + " (always " + a + "))"));
  expectSameFailure(under("(sync_reject_on " + c + " " + until + ")"),
                    under("(sync_reject_on " + c + " (until " + a + " " + b + "))"));
  // A name under an abort operator that is written in the body: under the
  // same abort again nothing more can end it, as the outermost one takes
  // precedence (IEEE 1800-2017, 16.12.14).
  expectSameFailure(
      under("(recursive 0 (and " + a + " (nexttime (accept_on " + c + " (call 0)))))"),
      under("(and " + a + " (nexttime (accept_on " + c + " (always " + a + "))))"));
  expectSameFailure(
      under("(recursive 0 (and " + a + " (nexttime (reject_on " + c + " (call 0)))))"),
      under("(and " + a + " (nexttime (reject_on " + c + " (always " + a + "))))"));
  // A name under another clock than its instance is read by that clock, as
  // the body written in its place is.
  expectSameFailure(
      "(clock_edge " + one + " " +
          under("(recursive 0 (and " + a + " (nexttime (clock " + c + " (call 0)))))") + ")",
      "(clock_edge " + one + " " +
          under("(and " + a + " (nexttime (clock " + c + " (always " + a + "))))") + ")");

  // With a strong operator next to it the property is not safety: an
  // attempt may stay in the instance for ever, and has to leave what is
  // strong.
  const std::string either = "(or " + always + " (s_eventually " + b + "))";
  const std::string eitherFlat = "(or (always " + a + ") (s_eventually " + b + "))";
  const auto traces = [](const std::string& wa, const std::string& wb) {
    return std::vector<std::string>{wa, wb, "000", "000", "111"};
  };
  for (const auto& waves : {traces("111", "000"), traces("110", "000"), traces("110", "001"),
                            traces("011", "000"), traces("000", "010")}) {
    for (const size_t loop : {size_t{0}, size_t{1}, size_t{2}}) {
      EXPECT_EQ(failsByWaiting(eitherFlat, waves, loop), failsByWaiting(either, waves, loop))
          << waves[0] << " " << waves[1] << " from " << loop;
      // A hit of a cover is an attempt that goes round for ever.
      EXPECT_EQ(failsByWaiting("(always " + a + ")", waves, loop, true),
                failsByWaiting(always, waves, loop, true))
          << waves[0] << " from " << loop;
      EXPECT_EQ(failsByWaiting("(until " + a + " " + b + ")", waves, loop, true),
                failsByWaiting(until, waves, loop, true))
          << waves[0] << " " << waves[1] << " from " << loop;
    }
  }
  EXPECT_TRUE(failsByWaiting(either, traces("110", "000"), 1));
  EXPECT_FALSE(failsByWaiting(either, traces("111", "000"), 1));
  EXPECT_FALSE(failsByWaiting(either, traces("110", "001"), 1));
  EXPECT_TRUE(failsByWaiting(always, traces("111", "000"), 1, true));
  EXPECT_FALSE(failsByWaiting(always, traces("110", "000"), 1, true));

  // Outside the subset. Under a negation "every unrolling holds" is not the
  // complement of the instance (IEEE 1800-2017, 16.12.17 and Annex F.7).
  for (const std::string negated :
       {"(not " + always + ")", "(property_implies " + always + " " + b + ")",
        "(iff " + b + " " + always + ")"}) {
    EXPECT_NE(std::string::npos, unsupportedReason(negated, 5).find("is under a negation"))
        << negated;
    EXPECT_NE(std::string::npos,
              unsupportedReason(negated, 5, true).find("is under a negation"))
        << negated;
  }
  // After a part that has to find one of its steps, without a bound on when.
  EXPECT_NE(std::string::npos,
            unsupportedReason("(followed_by (repeat consecutive 1 $ " + c + ") " + always + ")", 5)
                .find("waits for one of its steps without a bound"));
  EXPECT_NE(std::string::npos,
            unsupportedReason("(recursive 0 (and " + a + " (followed_by_next (repeat consecutive 1 $ " +
                                  c + ") (call 0))))", 5)
                .find("waits for one of its steps without a bound"));
  // What makes an attempt not vacuous would be read through the name.
  EXPECT_NE(std::string::npos,
            unsupportedReason("(recursive 0 (implies_next " + a + " (call 0)))", 5, true)
                .find("not vacuous is read through its own name"));
  EXPECT_NE(std::string::npos,
            unsupportedReason(under("(recursive 0 (and " + a + " (call 0)))"), 5)
                .find("without a positive advance in time"));
  EXPECT_NE(std::string::npos,
            unsupportedReason(under("(or " + twice + " (recursive 0 (and " + a + " (implies " +
                                    one + " (call 0)))))"), 5)
                .find("without a positive advance in time"));
  EXPECT_NE(std::string::npos,
            unsupportedReason(under("(recursive 0 (and " + a + " (recursive 1 (and " + b +
                                    " (call 0)))))"), 5)
                .find("without a positive advance in time"));
  EXPECT_NE(std::string::npos, unsupportedReason("(nexttime (call 3))", 5)
                                   .find("call of an instance that is not written"));
  EXPECT_NE(std::string::npos,
            unsupportedReason("(and (recursive 0 " + a + ") (recursive 0 " + a + "))", 5)
                .find("an instance written twice"));
}

const char* kPaths = R"sv(
// Signals read by their path: in a generate block, one and two instances
// down; elements of unpacked arrays and members of unpacked structures.
module leaf(input logic clk, input logic rst, input logic d, output logic q);
  logic inner;
  always_ff @(posedge clk) inner <= rst ? 1'b0 : d;
  assign q = inner;
endmodule
module branch(input logic clk, input logic rst, input logic d, output logic q);
  leaf leaf_i(.clk, .rst, .d, .q);
endmodule
module blocks(input logic clk, input logic d, output logic q);
  if (1) begin : gen_stage
    logic hold;
    always_ff @(posedge clk) hold <= d;
  end
  logic hold;
  assign hold = !gen_stage.hold;
  assign q = hold;
endmodule
module top(input logic clk, input logic rst, input logic d, input logic [3:0] word [4],
           input logic [1:0] pick, output logic q, output logic r, output logic [3:0] out,
           output logic s, output logic t);
  logic hold;
  assign hold = d;
  blocks first(.clk, .d, .q(s));
  blocks second(.clk, .d(!d), .q(t));
  typedef struct { logic [3:0] head; logic [3:0] tail; } pair_t;
  pair_t pair;
  if (1) begin : gen_stage
    logic hold;
    always_ff @(posedge clk) hold <= rst ? 1'b0 : d;
  end
  leaf leaf_i(.clk, .rst, .d, .q);
  leaf twin_i(.clk, .rst, .d(!d), .q());
  branch branch_i(.clk, .rst, .d(!d), .q(r));
  assign pair.head = word[0];
  assign pair.tail = word[3];
  assign out = word[pick];
  p_block: assert property (@(posedge clk) disable iff (rst) d |=> gen_stage.hold);
  p_below: assert property (@(posedge clk) disable iff (rst) q == leaf_i.inner);
  p_twin: assert property (@(posedge clk) disable iff (rst)
                           1'b1 |=> leaf_i.inner != twin_i.inner);
  p_deep: assert property (@(posedge clk) disable iff (rst) d |=> !branch_i.leaf_i.inner);
  // A port of an instance below carries the name of a signal of this module.
  p_port: assert property (@(posedge clk) leaf_i.d == d && branch_i.leaf_i.q == r);
  p_port_in: assert property (@(posedge clk) branch_i.d == !d && branch_i.leaf_i.d == !d);
  // Two instances of one module, each with its generate block.
  p_first: assert property (@(posedge clk) first.gen_stage.hold == !s && first.hold == s);
  p_second: assert property (@(posedge clk) second.gen_stage.hold == !t && second.hold == t);
  p_own: assert property (@(posedge clk) !(hold ^ d));
  p_differ: assert property (@(posedge clk)
                             1'b1 |=> first.gen_stage.hold != second.gen_stage.hold);
  p_element: assert property (@(posedge clk) out == word[pick]);
  p_fixed: assert property (@(posedge clk) pick == 2'd1 |-> out == word[1]);
  p_member: assert property (@(posedge clk) pair.head == word[0] && pair.tail == word[3]);
  p_past: assert property (@(posedge clk) 1'b1 |=> $past(word[pick]) == $past(out));
  always_ff @(posedge clk) begin
    i_below: assert (leaf_i.q == q);
    i_element: assert (word[pick] == out);
  end
  bad_block: assert property (@(posedge clk) disable iff (rst) d |-> gen_stage.hold);
  bad_deep: assert property (@(posedge clk) disable iff (rst) d |=> branch_i.leaf_i.inner);
  bad_element: assert property (@(posedge clk) out == word[0]);
  bad_member: assert property (@(posedge clk) pair.head == pair.tail);
  bad_same_name: assert property (@(posedge clk) 1'b1 |=> first.hold == second.hold);
  whole: assert property (@(posedge clk) word == word);
endmodule
)sv";

const char* kFunctions = R"sv(
// Functions called from properties: one expression, statements, a loop, a
// case, an early return, a call inside a call, the name as the value.
package tools;
  localparam int Width = 4;
  function automatic logic [2:0] ones(logic [Width-1:0] x);
    logic [2:0] total = '0;
    for (int i = 0; i < Width; i++) total += x[i];
    return total;
  endfunction
endpackage

module top(input logic clk, input logic rst, input logic [3:0] a, input logic [3:0] b,
           input logic [1:0] sel, output logic [3:0] kept, output logic [3:0] mixed,
           output logic [3:0] chosen, output logic [2:0] lowest, output logic [3:0] both);
  import tools::*;
  localparam logic [3:0] Mask = 4'b0110;
  function automatic logic [3:0] larger(logic [3:0] x, logic [3:0] y);
    return (x > y) ? x : y;
  endfunction
  function automatic logic [3:0] blend(logic [3:0] x, logic [3:0] y);
    logic [3:0] work;
    logic low;
    work = x;
    if (y == 4'd0) begin
      work = 4'd9;
    end
    else begin
      low = work[0];
      work = work >> 1;
      if (low) work ^= y;
      work[3] = low;
    end
    return work;
  endfunction
  function automatic logic [3:0] choose(logic [1:0] which, logic [3:0] x, logic [3:0] y);
    case (which)
      2'd0: return x;
      2'd1: return y;
      2'd2: return x & y;
      default: begin
        $error("no such choice");
        return '0;
      end
    endcase
  endfunction
  // The place of the lowest set bit, or 4 when none is set.
  function automatic logic [2:0] first_set(logic [3:0] x);
    for (int i = 0; i < 4; i++) begin
      if (x[i]) return 3'(i);
    end
    return 3'd4;
  endfunction
  // Reads a signal and a parameter of the module, and calls another function.
  function automatic logic [3:0] masked(logic [3:0] x);
    logic [3:0] part;
    part[3:2] = x[3:2] & Mask[3:2];
    part[1:0] = b[1:0] & Mask[1:0];
    return (ones(part) > 3'd1) ? part : 4'd0;
  endfunction
  function automatic logic [3:0] named(logic [3:0] x);
    named = x;
    if (x[0]) named = ~x;
  endfunction
  // Writes to a member of a packed structure and to parts of a vector.
  typedef struct packed { logic [1:0] hi; logic [1:0] lo; } halves_t;
  function automatic logic [3:0] swapped(logic [3:0] x);
    halves_t h = x;
    h.hi = x[1:0];
    h.lo = x[3:2];
    return h;
  endfunction
  function automatic logic [3:0] pieces(logic [3:0] x);
    logic [3:0] out = '0;
    out[0 +: 2] = x[3:2];
    out[3 -: 2] = x[1:0];
    return out;
  endfunction
  function automatic logic [3:0] stepped(logic [3:0] x);
    logic [3:0] up = x;
    up++;
    up -= 4'd2;
    --up;
    return up;
  endfunction
  // A loop index declared before the loop.
  function automatic logic [3:0] reversed(logic [3:0] x);
    logic [3:0] out;
    int i;
    for (i = 0; i < 4; i++) out[3 - i] = x[i];
    return out;
  endfunction
  // A branch with nothing in it, and a step down after the use.
  function automatic logic [3:0] lowered(logic [3:0] x);
    logic [3:0] work = x;
    if (x == 4'd0) ;
    else work--;
    return work;
  endfunction
  // A vector whose indexes start below zero.
  function automatic logic [3:0] below_zero(logic [3:0] x);
    logic [1:-2] work;
    for (int i = -2; i < 2; i++) work[i] = ~x[i + 2];
    return work;
  endfunction
  // Nothing runs after a return that is always taken.
  function automatic logic [3:0] left_early(logic [3:0] x);
    if (Width == 4) return x;
    return ~x;
  endfunction

  always_ff @(posedge clk) kept <= rst ? '0 : larger(a, b);
  logic [3:0] moved;
  assign moved = a[0] ? ((a >> 1) ^ b) : (a >> 1);
  assign mixed = (b == 4'd0) ? 4'd9 : {a[0], moved[2:0]};
  always_comb
    unique case (sel)
      2'd0: chosen = a;
      2'd1: chosen = b;
      2'd2: chosen = a & b;
      default: chosen = '0;
    endcase
  assign lowest = a[0] ? 3'd0 : a[1] ? 3'd1 : a[2] ? 3'd2 : a[3] ? 3'd3 : 3'd4;
  logic [3:0] part;
  assign part = {a[3:2] & 2'b01, b[1:0] & 2'b10};
  assign both = (part == 4'b0110) ? part : 4'd0;

  f_bound: assert property (@(posedge clk) larger(a, b) >= a);
  f_earlier: assert property (@(posedge clk) disable iff (rst)
                              1'b1 |=> kept == larger($past(a), $past(b)));
  f_body: assert property (@(posedge clk) mixed == blend(a, b));
  f_loop: assert property (@(posedge clk)
      ones(a) == {2'b0, a[0]} + {2'b0, a[1]} + {2'b0, a[2]} + {2'b0, a[3]});
  f_case: assert property (@(posedge clk) chosen == choose(sel, a, b));
  f_early: assert property (@(posedge clk) lowest == first_set(a));
  f_nested: assert property (@(posedge clk) both == masked(a));
  f_twice: assert property (@(posedge clk) ones(choose(2'd2, a, b)) <= ones(a));
  f_name: assert property (@(posedge clk) named(a) == (a[0] ? ~a : a));
  f_step: assert property (@(posedge clk) stepped(a) == a - 4'd2);
  f_constant: assert property (@(posedge clk) larger(4'd3, 4'd5) == 4'd5);
  f_member: assert property (@(posedge clk) swapped(a) == {a[1:0], a[3:2]});
  f_parts: assert property (@(posedge clk) pieces(a) == swapped(a));
  f_index: assert property (@(posedge clk) reversed(a) == {a[0], a[1], a[2], a[3]});
  f_lowered: assert property (@(posedge clk) lowered(a) == (a == 4'd0 ? 4'd0 : a - 4'd1));
  f_negative: assert property (@(posedge clk) below_zero(a) == ~a);
  f_left: assert property (@(posedge clk) left_early(a) == a);
  always_ff @(posedge clk) i_call: assert (larger(a, b) >= b);
  bad_bound: assert property (@(posedge clk) larger(a, b) == a);
  bad_body: assert property (@(posedge clk) mixed == blend(b, a));
  bad_loop: assert property (@(posedge clk) ones(a) == ones(b));
  bad_early: assert property (@(posedge clk) lowest == first_set(~a));
  bad_nested: assert property (@(posedge clk) both == masked(b));
  bad_member: assert property (@(posedge clk) swapped(a) == a);
  bad_index: assert property (@(posedge clk) reversed(a) == a);
  bad_lowered: assert property (@(posedge clk) lowered(a) == a - 4'd1);
  bad_negative: assert property (@(posedge clk) below_zero(a) == a);
  bad_left: assert property (@(posedge clk) left_early(a) == ~a);
endmodule
)sv";

const char* kFunctionsRefused = R"sv(
// Calls outside the subset: each is reported, and the others still run.
module top(input logic clk, input logic [3:0] a, input logic [3:0] b, output logic [3:0] same);
  logic [3:0] store [4];
  logic [3:0] other [4];
  logic [3:0] scratch;
  logic [3:0] held;
  always_ff @(posedge clk) held <= a;
  // A static function keeps its variables between two calls: one
  // that is read before it is set holds what an earlier call left.
  function logic [3:0] unset(logic [3:0] x);
    logic [3:0] work;
    if (x[0]) work = x;
    return work;
  endfunction
  function logic [3:0] no_value(logic [3:0] x);
    if (x[0]) return x;
  endfunction
  function automatic logic [3:0] endless(logic [3:0] x);
    logic [3:0] work = x;
    while (work != 4'd1) work = work + 4'd2;
    return work;
  endfunction
  function automatic logic [3:0] again(logic [3:0] x);
    return x[0] ? again(x >> 1) : x;
  endfunction
  function automatic logic [3:0] indexed(logic [1:0] at);
    return store[at];
  endfunction
  function logic [3:0] seen(logic [3:0] x);
    static logic [3:0] so_far = '0;
    so_far = so_far | x;
    return so_far;
  endfunction
  function automatic logic [3:0] listed(logic [3:0] x);
    logic [3:0] parts [2];
    parts[0] = x;
    return parts[0];
  endfunction
  // A read from inside a branch and an assignment.
  function automatic logic [3:0] branch(logic [3:0] x);
    logic [3:0] work = x;
    if (x[0]) work = store[x[1:0]];
    return work;
  endfunction
  function automatic logic [3:0] whole(logic [3:0] x);
    other = store;
    return x;
  endfunction
  typedef struct packed { logic [1:0] hi; logic [1:0] lo; } pair_t;
  function automatic logic [1:0] named(pair_t x);
    if (x matches '{hi: .h, lo: .*}) return h;
    return 2'd0;
  endfunction
  function automatic logic [3:0] by_cases(logic [3:0] x);
    case (x) matches
      4'd1: return 4'd1;
      default: return 4'd0;
    endcase
  endfunction
  function automatic logic [3:0] mirrored(logic [3:0] x);
    return {<<{x}};
  endfunction
  function automatic logic [3:0] with_output(input logic [3:0] x, output logic [3:0] y);
    y = x;
    return x;
  endfunction
  function automatic logic [3:0] through(logic [3:0] x);
    logic [3:0] y;
    void'(with_output(x, y));
    return y;
  endfunction
  function automatic logic [3:0] leaks(logic [3:0] x);
    scratch = x;
    return x;
  endfunction
  assign same = a;
  for (genvar g = 0; g < 4; g++) begin : fill
    assign store[g] = a;
  end
  good: assert property (@(posedge clk) (same ^ a) == 4'd0);
  x_loop: assert property (@(posedge clk) endless(a) == 4'd1);
  x_unset: assert property (@(posedge clk) unset(a) == a);
  x_value: assert property (@(posedge clk) no_value(a) == a);
  x_again: assert property (@(posedge clk) again(a) == a);
  p_indexed: assert property (@(posedge clk) indexed(b[1:0]) == a);
  x_static: assert property (@(posedge clk) seen(a) == a);
  p_listed: assert property (@(posedge clk) listed(a) == a);
  p_branch: assert property (@(posedge clk) branch(a) == a);
  x_whole: assert property (@(posedge clk) whole(a) == a);
  // A pattern that names a part, `case ... matches` and a stream are read.
  p_named: assert property (@(posedge clk) named(a) == a[3:2]);
  p_cases: assert property (@(posedge clk) by_cases(a) == {3'd0, a == 4'd1});
  p_mirrored: assert property (@(posedge clk) mirrored(a) == {a[0], a[1], a[2], a[3]});
  p_output: assert property (@(posedge clk) through(a) == a);
  x_leaks: assert property (@(posedge clk) leaks(a) == a);
endmodule
)sv";

const char* kBranchVariables = R"sv(
// A variable declared in a branch that leaves the turn of its loop is gone
// where the paths meet again.
module top(input logic clk, input logic [3:0] a);
  function automatic logic [3:0] first_one(logic [3:0] x);
    logic [3:0] at = 4'd4;
    for (int i = 0; i < 4; i++) begin
      if (x[i]) begin
        logic [3:0] n = 4'(i);
        at = n;
        break;
      end
    end
    return at;
  endfunction
  function automatic logic [3:0] weighed(logic [3:0] x);
    logic [3:0] total = '0;
    for (int i = 0; i < 4; i++) begin
      if (!x[i]) begin
        for (int j = 0; j < 2; j++) total += 4'd1;
        continue;
      end
      total += 4'd3;
    end
    return total;
  endfunction
  f_break: assert property (@(posedge clk)
      first_one(a) == (a[0] ? 4'd0 : a[1] ? 4'd1 : a[2] ? 4'd2 : a[3] ? 4'd3 : 4'd4));
  bad_break: assert property (@(posedge clk) first_one(a) != 4'd2);
  // A turn that every path leaves, one by a return and one by a break, is
  // the last one.
  function automatic logic [3:0] up_to_nine(logic [3:0] x);
    logic [3:0] n = 4'd0;
    forever begin
      if (n == x) return n; else if (n == 4'd9) break;
      n = n + 4'd1;
    end
    return 4'd15;
  endfunction
  f_continue: assert property (@(posedge clk) weighed(a) == 4'd8 + 4'($countones(a)));
  bad_continue: assert property (@(posedge clk) weighed(a) != 4'd10);
  f_return: assert property (@(posedge clk) up_to_nine(a) == (a <= 4'd9 ? a : 4'd15));
  bad_return: assert property (@(posedge clk) up_to_nine(a) == a);
endmodule
)sv";

const char* kSystemCallsThatWrite = R"sv(
// A system call that writes one of its arguments changes a variable of the
// function: it cannot be passed over like a print.
module top(input logic clk, input logic [3:0] a);
  function automatic logic [3:0] printed(logic [3:0] x);
    $display("%d", x);
    return x;
  endfunction
  function automatic logic [3:0] copied(logic [3:0] x);
    logic [3:0] n = '0;
    $cast(n, x);
    return n;
  endfunction
  function automatic logic [3:0] drawn(logic [3:0] x);
    logic [3:0] n = x;
    void'(std::randomize(n));
    return n;
  endfunction
  f_print: assert property (@(posedge clk) printed(a) == a);
  x_cast: assert property (@(posedge clk) copied(a) == 4'd0);
  x_random: assert property (@(posedge clk) drawn(a) == a);
endmodule
)sv";

const char* kUnknownTests = R"sv(
// An unknown value made in the property, under the operators that tell an
// unknown from 0 and 1 (IEEE 1800-2017, 11.4.5 and 20.9).
module top(input logic clk, input logic [3:0] a, input logic [3:0] b,
           input logic [2:0] j);
  function automatic logic unset_is_x(logic [3:0] x);
    logic [3:0] v;
    return v === 4'bxxxx;
  endfunction
  function automatic logic is_zero(logic x);
    return x === 1'b0;
  endfunction
  default clocking cb @(posedge clk); endclocking
  // A bit of a logic vector at an index that can be outside it.
  k_index_bad: assert property (!$isunknown(a[j]));        // false: j = 4
  k_index:    assert property ($isunknown(a[j]) == (j > 3'd3));
  k_index_eq: assert property (a[j] === a[j]);
  k_index_any: assert property ((a[j] | 1'b1) == 1'b1);    // 1 decides the |
  // Through other operators and through the variables of a function.
  k_through:  assert property (((a[j] & b[0]) === 1'b0) || b[0]);
  k_call:     assert property (is_zero(a[j]) == (j < 3'd4 && !a[j[1:0]]));
  k_disable:  assert property (disable iff (b[0] !== 1'b0) (a[j] | 1'b1) == 1'b1);
  k_beside:   assert property ((a === a) && (a[j] | 1'b1) == 1'b1);
  k_plain:   assert property (!$isunknown(a));             // no unknown is made
  k_same:    assert property (a === a);
  // A constant with x, a variable that is not set and a division by zero.
  k_concat:  assert property (({a[0], 1'bx} === 2'b1x) == a[0]);
  k_unset:   assert property (unset_is_x(a));
  k_divide:  assert property ($isunknown(a / b) == (b == 4'd0));
  k_any_bad: assert property ((a / b) <= 4'd15);           // false: b = 0
endmodule
)sv";

const char* kWildcardsOutsideConstants = R"sv(
// A bit written x, z or ? is a wildcard on the right of ==?, in a set and in
// casez and casex, also inside an operand that is not a constant and in the
// selector (IEEE 1800-2017, 11.4.6, 11.4.13 and 12.5.1).
module top(input logic clk, input logic [3:0] a, input logic [3:0] b);
  function automatic logic by_item(logic [3:0] x);
    casez (x)
      4'b1??0: return 1'b1;
      default: return 1'b0;
    endcase
  endfunction
  function automatic logic by_selector(logic [3:0] x);
    casez ({x[3:1], 1'bz})
      4'b0000: return 1'b1;
      default: return 1'b0;
    endcase
  endfunction
  function automatic logic by_signal(logic [3:0] x, logic [3:0] y);
    casex (x)
      {1'bx, y[2:0]}: return 1'b1;
      default: return 1'b0;
    endcase
  endfunction
  f_item: assert property (@(posedge clk) by_item(a) == (a[3] && !a[0]));
  f_constant: assert property (@(posedge clk) (a ==? 4'b1?0?) == (a[3] && !a[1]));
  f_selector: assert property (@(posedge clk) by_selector(a) == (a[3:1] == 3'd0));
  f_signal: assert property (@(posedge clk) by_signal(a, b) == (a[2:0] == b[2:0]));
  f_equal: assert property (@(posedge clk) (a ==? {1'b?, b[2:0]}) == (a[2:0] == b[2:0]));
  f_set: assert property (@(posedge clk) (a inside {{b[3:1], 1'bz}}) == (a[3:1] == b[3:1]));
  bad_equal: assert property (@(posedge clk) (a ==? {1'b?, b[2:0]}) == (a == b));
endmodule
)sv";

const char* kFunctionStatements = R"sv(
// What a function can hold beyond assignments, branches and loops with
// constant bounds.
module top(input logic clk, input logic [3:0] a, input logic [3:0] b,
           output logic [3:0] held);
  always_ff @(posedge clk) held <= a;
  default clocking cb @(posedge clk); endclocking

  // A loop that a signal ends runs turn by turn, until no value of the
  // signal goes on.
  function automatic logic [3:0] to_signal(logic [3:0] x);
    logic [3:0] total = '0;
    for (logic [3:0] i = '0; i < x; i++) total += 4'd1;
    return total;
  endfunction
  function automatic logic [3:0] waits(logic [3:0] x);
    logic [3:0] work = x;
    while (work[0]) work = work >> 1;
    return work;
  endfunction
  function automatic logic [3:0] halves(logic [3:0] x);
    logic [3:0] work = x;
    do work = work >> 1; while (work > 4'd2);
    return work;
  endfunction
  function automatic logic [3:0] doubled(logic [1:0] n);
    logic [3:0] work = 4'd1;
    repeat (n) work = work << 1;
    return work;
  endfunction
  function automatic logic parity(logic [3:0] x);
    logic p = 1'b0;
    foreach (x[i]) p = p ^ x[i];
    return p;
  endfunction
  function automatic logic [2:0] first_set(logic [3:0] x);
    logic [2:0] at = 3'd4;
    for (int i = 0; i < 4; i++) begin
      if (!x[i]) continue;
      at = i[2:0];
      break;
    end
    return at;
  endfunction
  function automatic logic [3:0] ones(logic [3:0] x);
    logic [3:0] n = '0;
    logic [3:0] work = x;
    forever begin
      if (work == 4'd0) break;
      work = work & (work - 4'd1);
      n++;
    end
    return n;
  endfunction
  f_loop:       assert property (to_signal(a) == a);
  bad_loop:     assert property (to_signal(a) != 4'd9);
  f_while:      assert property (waits(a) ==
      (!a[0] ? a : !a[1] ? a >> 1 : !a[2] ? a >> 2 : !a[3] ? a >> 3 : 4'd0));
  bad_while:    assert property (waits(a) == a);               // false: an odd value is shifted
  f_do:         assert property (halves(a) <= 4'd2);
  bad_do:       assert property (halves(a) != 4'd0);           // false: the body runs once for 1
  f_repeat:     assert property (doubled(b[1:0]) == (4'd1 << b[1:0]));
  f_foreach:    assert property (parity(a) == ^a);
  f_first:      assert property (first_set(a) ==
      (a[0] ? 3'd0 : a[1] ? 3'd1 : a[2] ? 3'd2 : a[3] ? 3'd3 : 3'd4));
  bad_first:    assert property (first_set(a) != 3'd2);
  f_forever:    assert property (ones(a) == $countones(a));

  // An automatic variable starts each call from the default of its type: 0
  // for a two-state type and x for a four-state one (IEEE 1800-2017, Table
  // 6-7). The same for the value of a function that ends without one.
  function automatic logic [3:0] unset(logic [3:0] x);
    logic [3:0] work;
    if (x[0]) work = x;
    return work;
  endfunction
  function automatic bit [3:0] unset_bit(logic [3:0] x);
    bit [3:0] work;
    if (x[0]) work = x;
    return work;
  endfunction
  function automatic logic [3:0] no_value(logic [3:0] x);
    if (x[0]) return x;
  endfunction
  function automatic bit [3:0] no_value_bit(logic [3:0] x);
    if (x[0]) return x;
  endfunction
  f_unset:      assert property (a[0] |-> unset(a) == a);
  bad_unset:    assert property (unset(a) == a);
  f_unset_bit:  assert property (unset_bit(a) == (a[0] ? a : 4'd0));
  f_value:      assert property (a[0] |-> no_value(a) == a);
  bad_value:    assert property (no_value(a) == a);
  f_value_bit:  assert property (no_value_bit(a) == (a[0] ? a : 4'd0));

  // A write to an element or a part that a signal chooses. Outside the
  // vector it changes nothing.
  function automatic logic [3:0] by_signal(logic [3:0] x, logic [1:0] at);
    logic [3:0] work = x;
    work[at] = 1'b1;
    return work;
  endfunction
  function automatic logic [3:0] part_by_signal(logic [3:0] x, logic [1:0] at);
    logic [3:0] work = x;
    work[at +: 2] = 2'b11;
    return work;
  endfunction
  function automatic logic [3:0] past_end(logic [3:0] x);
    logic [3:0] work = x;
    for (int i = 0; i < 4; i++) work[i +: 2] = 2'b11;
    return work;
  endfunction
  function automatic logic [3:0] far(logic [3:0] x, logic [2:0] at);
    logic [3:0] work = x;
    work[at] = !work[0];
    work[9:6] = 4'hF;
    return work;
  endfunction
  f_place:      assert property (by_signal(a, b[1:0]) == (a | (4'd1 << b[1:0])));
  bad_place:    assert property (by_signal(a, b[1:0]) != 4'd8);
  f_part:       assert property (part_by_signal(a, b[1:0]) == (a | (4'd3 << b[1:0])));
  f_past_end:   assert property (past_end(a) == 4'hF);
  f_far:        assert property (b[2] |-> far(a, b[2:0]) == a);
  bad_far:      assert property (far(a, b[2:0]) == a);         // false: inside, a bit is written

  // `casez`, `casex`, `case inside` and conditions with patterns.
  function automatic logic [3:0] wild(logic [3:0] x);
    casez (x)
      4'b1???: return 4'd1;
      default: return 4'd0;
    endcase
  endfunction
  function automatic logic [1:0] top_x(logic [3:0] x);
    casex (x)
      4'b1xxx: return 2'd3;
      4'b01zz: return 2'd2;
      4'b001?: return 2'd1;
      default: return 2'd0;
    endcase
  endfunction
  function automatic logic in_set(logic [3:0] x);
    case (x) inside
      4'd1, [4'd4:4'd6]: return 1'b1;
      4'b1?1?: return 1'b1;
      default: return 1'b0;
    endcase
  endfunction
  function automatic logic [3:0] two_conditions(logic [3:0] x);
    if (x[0] &&& x[1]) return 4'd0;
    return x;
  endfunction
  function automatic logic is_six(logic [3:0] x);
    if (x matches 4'd6) return 1'b1;
    return 1'b0;
  endfunction
  f_wild:       assert property (wild(a) == {3'd0, a[3]});
  bad_wild:     assert property (wild(a) == 4'd0);
  f_casex:      assert property (top_x(a) == (a[3] ? 2'd3 : a[2] ? 2'd2 : a[1] ? 2'd1 : 2'd0));
  f_inside:     assert property (in_set(a) ==
      (a == 4'd1 || (a >= 4'd4 && a <= 4'd6) || (a[3] && a[1])));
  bad_inside:   assert property (!in_set(a));
  f_two:        assert property (two_conditions(a) == (a[0] && a[1] ? 4'd0 : a));
  f_matches:    assert property (is_six(a) == (a == 4'd6));

  // A call as a statement, an assertion as a branch, and an argument passed
  // by a reference that is read only.
  function automatic void note(logic [3:0] x);
    if (x[0]) return;
  endfunction
  function automatic logic [3:0] calls(logic [3:0] x);
    note(x);
    void'(wild(x));
    assert (x != 4'd3) else return 4'd0;
    return x;
  endfunction
  function automatic logic [3:0] acts(logic [3:0] x);
    logic [3:0] work = x;
    assert (x[0]) work = 4'd1; else work = 4'd2;
    cover (x[1]) work = work + 4'd4;
    return work;
  endfunction
  function automatic logic [3:0] plain(logic [3:0] x);
    case (x)
      4'b1x00: return 4'd1;                           // an x is equal to no bit
      4'd2: return 4'd2;
      default: return 4'd0;
    endcase
  endfunction
  function automatic logic [3:0] by_reference(const ref logic [3:0] x);
    return x;
  endfunction
  f_calls:      assert property (calls(a) == (a == 4'd3 ? 4'd0 : a));
  bad_calls:    assert property (calls(a) == a);
  f_acts:       assert property (acts(a) == ((a[0] ? 4'd1 : 4'd2) + (a[1] ? 4'd4 : 4'd0)));
  f_plain:      assert property (plain(a) == (a == 4'd2 ? 4'd2 : 4'd0));
  f_reference:  assert property (by_reference(held) == held);
  bad_reference: assert property (by_reference(held) != 4'd3);
endmodule
)sv";

const char* kFunctionsOverConstants = R"sv(
// For every value of its argument, a function run over a signal gives the
// value that the compiler computes for that constant.
`define ALL(f) {f(4'd15), f(4'd14), f(4'd13), f(4'd12), f(4'd11), f(4'd10), f(4'd9), f(4'd8), \
                f(4'd7), f(4'd6), f(4'd5), f(4'd4), f(4'd3), f(4'd2), f(4'd1), f(4'd0)}
module top(input logic clk, input logic [3:0] a, output logic q);
  always_ff @(posedge clk) q <= a[0];
  default clocking cb @(posedge clk); endclocking
  function automatic logic [3:0] f_mix(input logic [3:0] v);
    logic [3:0] r;
    r = 4'd0;
    for (int i = 0; i < 4; i++) begin
      if (v[i] && i == 2) break;
      if (!v[i]) begin r = r + 4'd3; continue; end
      r = r ^ {v[1:0], 2'b01};
      if (r[3]) break;
      r = r + 4'd1;
    end
    return r;
  endfunction
  function automatic logic [3:0] f_while(input logic [3:0] v);
    logic [3:0] r; logic [3:0] n;
    r = 4'd0; n = v;
    while (n != 4'd0) begin
      n = n & (n - 4'd1);
      r = r + 4'd1;
      if (r == 4'd3) break;
    end
    return r;
  endfunction
  function automatic logic [3:0] f_do(input logic [3:0] v);
    logic [3:0] r; logic [3:0] n;
    r = 4'd0; n = v;
    do begin
      r = r + 4'd1;
      if (n[0]) begin n = n >> 1; continue; end
      n = n - 4'd2;
    end while (n > 4'd1 && r < 4'd9);
    return r ^ n;
  endfunction
  function automatic logic [3:0] f_nest(input logic [3:0] v);
    logic [3:0] r;
    r = 4'd0;
    for (int i = 0; i < 4; i++) begin
      for (int j = 0; j < 4; j++) begin
        if (j > i) break;
        if (!v[j]) continue;
        r = r + 4'd1;
        if (v[i] ^ v[j]) break;
      end
      if (r > 4'd5) break;
      if (v[i]) continue;
      r = r + 4'd2;
    end
    return r;
  endfunction
  function automatic logic [3:0] f_bound(input logic [3:0] v);
    logic [3:0] r;
    r = 4'd1;
    for (int i = 0; i < v; i++) begin
      if (i == 11) break;
      r = r + r + {3'd0, v[0]};
      if (r == 4'd0) return 4'd9;
    end
    return r;
  endfunction
  function automatic logic [3:0] f_repeat(input logic [3:0] v);
    logic [3:0] r;
    r = 4'd1;
    repeat (v[2:0]) begin r = r + 4'd3; if (r[3] && v[3]) break; end
    return r;
  endfunction
  function automatic logic [3:0] f_foreach(input logic [3:0] v);
    logic [3:0] r;
    r = 4'd0;
    foreach (v[i]) begin if (v[i]) r = r + i[3:0]; else continue; if (i == 1) break; end
    return r;
  endfunction
  function automatic logic [3:0] f_casez(input logic [3:0] v);
    casez (v)
      4'b1??0: return 4'd1;
      4'b?1?1: return 4'd2;
      4'b00??: return 4'd3;
      default: return 4'd4;
    endcase
  endfunction
  function automatic logic [3:0] f_casex(input logic [3:0] v);
    casex (v)
      4'b1xz0: return 4'd1;
      4'bx1?1: return 4'd2;
      4'b00xx: return 4'd3;
      default: return 4'd4;
    endcase
  endfunction
  function automatic logic [3:0] f_inside(input logic [3:0] v);
    case (v) inside
      4'd3, [4'd9:4'd11]: return 4'd1;
      4'b?10?: return 4'd2;
      default: return 4'd4;
    endcase
  endfunction
  function automatic logic [3:0] f_store(input logic [3:0] v);
    logic [3:0] r;
    r = 4'b0101;
    r[v[1:0]] = v[3];
    r[v[3:2]] = !r[v[3:2]];
    return r;
  endfunction
  function automatic logic [3:0] f_store_part(input logic [3:0] v);
    logic [7:0] r;
    r = 8'h5a;
    r[v[2:0] +: 3] = v[3:1];
    r[v[1:0] -: 2] = 2'b11;
    return r[7:4] ^ r[3:0];
  endfunction
  function automatic logic [3:0] f_store_rows(input logic [3:0] v);
    logic [3:0][1:0] r;
    r = 8'h1b;
    r[v[1:0]] = v[3:2];
    r[v[3:2]][v[0]] = 1'b1;
    return r[3] ^ r[2] ^ {r[1], r[0]};
  endfunction
  function automatic logic [3:0] f_store_out(input logic [3:0] v);
    bit [3:0] r;
    r = 4'b0110;
    r[v[2:0]] = 1'b1;
    r[v[1:0] +: 3] = 3'b101;
    return r;
  endfunction
  function automatic logic [3:0] f_two_state(input logic [3:0] v);
    bit [3:0] r;
    if (v[0]) r = 4'd7;
    if (v[1]) r[2] = 1'b0;
    return r + v;
  endfunction
  function automatic logic [3:0] f_pattern(input logic [3:0] v);
    if (v matches 4'd6) return 4'd1;
    if (v[3:2] matches 2'd1 &&& v[0]) return 4'd2;
    return 4'd3;
  endfunction
  function automatic logic [3:0] f_steps(input logic [3:0] v);
    logic [3:0] r; int n;
    r = v; n = 0;
    while (r != 4'd0) begin r--; n++; if (n > 5) break; end
    r++;
    return r + n[3:0];
  endfunction
  function automatic logic [3:0] f_rows(input logic [3:0] v);
    logic [1:0][1:0] m;
    logic [3:0] r;
    m = v; r = 4'd0;
    foreach (m[i, j]) begin
      if (m[i][j]) r = r + {i[0], j[0]} + 4'd1;
      else if (i == 0 && j == 1) break;
    end
    return r;
  endfunction
  function automatic logic [3:0] f_count(input logic [3:0] v);
    logic [3:0] r;
    r = 4'd1;
    repeat ($signed(v[2:0])) r = r + r;               // a negative count runs nothing
    return r;
  endfunction
  localparam logic [63:0] T_ROWS = `ALL(f_rows);
  localparam logic [63:0] T_COUNT = `ALL(f_count);
  localparam logic [63:0] T_MIX = `ALL(f_mix);
  localparam logic [63:0] T_WHILE = `ALL(f_while);
  localparam logic [63:0] T_DO = `ALL(f_do);
  localparam logic [63:0] T_NEST = `ALL(f_nest);
  localparam logic [63:0] T_BOUND = `ALL(f_bound);
  localparam logic [63:0] T_REPEAT = `ALL(f_repeat);
  localparam logic [63:0] T_FOREACH = `ALL(f_foreach);
  localparam logic [63:0] T_CASEZ = `ALL(f_casez);
  localparam logic [63:0] T_CASEX = `ALL(f_casex);
  localparam logic [63:0] T_INSIDE = `ALL(f_inside);
  localparam logic [63:0] T_STORE = `ALL(f_store);
  localparam logic [63:0] T_STORE_PART = `ALL(f_store_part);
  localparam logic [63:0] T_STORE_ROWS = `ALL(f_store_rows);
  localparam logic [63:0] T_STORE_OUT = `ALL(f_store_out);
  localparam logic [63:0] T_TWO_STATE = `ALL(f_two_state);
  localparam logic [63:0] T_PATTERN = `ALL(f_pattern);
  localparam logic [63:0] T_STEPS = `ALL(f_steps);
  t_rows:       assert property (f_rows(a) == T_ROWS[{a, 2'b00} +: 4]);
  t_count:      assert property (f_count(a) == T_COUNT[{a, 2'b00} +: 4]);
  t_mix:        assert property (f_mix(a) == T_MIX[{a, 2'b00} +: 4]);
  t_while:      assert property (f_while(a) == T_WHILE[{a, 2'b00} +: 4]);
  t_do:         assert property (f_do(a) == T_DO[{a, 2'b00} +: 4]);
  t_nest:       assert property (f_nest(a) == T_NEST[{a, 2'b00} +: 4]);
  t_bound:      assert property (f_bound(a) == T_BOUND[{a, 2'b00} +: 4]);
  t_repeat:     assert property (f_repeat(a) == T_REPEAT[{a, 2'b00} +: 4]);
  t_foreach:    assert property (f_foreach(a) == T_FOREACH[{a, 2'b00} +: 4]);
  t_casez:      assert property (f_casez(a) == T_CASEZ[{a, 2'b00} +: 4]);
  t_casex:      assert property (f_casex(a) == T_CASEX[{a, 2'b00} +: 4]);
  t_inside:     assert property (f_inside(a) == T_INSIDE[{a, 2'b00} +: 4]);
  t_store:      assert property (f_store(a) == T_STORE[{a, 2'b00} +: 4]);
  t_store_part: assert property (f_store_part(a) == T_STORE_PART[{a, 2'b00} +: 4]);
  t_store_rows: assert property (f_store_rows(a) == T_STORE_ROWS[{a, 2'b00} +: 4]);
  t_store_out:  assert property (f_store_out(a) == T_STORE_OUT[{a, 2'b00} +: 4]);
  t_two_state:  assert property (f_two_state(a) == T_TWO_STATE[{a, 2'b00} +: 4]);
  t_pattern:    assert property (f_pattern(a) == T_PATTERN[{a, 2'b00} +: 4]);
  t_steps:      assert property (f_steps(a) == T_STEPS[{a, 2'b00} +: 4]);
  // The tables are those of the functions: against another one a check fails.
  bad_mix:      assert property (f_mix(a) == T_WHILE[{a, 2'b00} +: 4]);
  bad_store:    assert property (f_store(a) == T_STORE_OUT[{a, 2'b00} +: 4]);
endmodule
)sv";

const char* kPatternsSetsAndCounts = R"sv(
// Patterns, `dist`, assignment patterns, `let` and the bit counting
// functions.
package forms;
  let both(x, y) = x && y;
endpackage
module top(input logic clk, input logic en, input logic [3:0] a,
           input logic [7:0] w, output logic q);
  typedef struct packed { logic [1:0] hi; logic [1:0] lo; } pair_t;
  pair_t p;
  assign p = a;
  always_ff @(posedge clk) q <= en;
  default clocking cb @(posedge clk); endclocking

  // `value matches pattern`: a constant, a pattern for each member of a
  // packed structure with `.*` for any value, and `&&&` for one more condition.
  m_const:   assert property ((a matches 4'd3 ? 1'b1 : 1'b0) == (a == 4'd3));
  m_struct:  assert property ((p matches '{hi: 2'd1, lo: .*} ? 1'b1 : 1'b0) == (a[3:2] == 2'd1));
  m_and:     assert property ((a matches 4'd3 &&& en ? 1'b1 : 1'b0) == (a == 4'd3 && en));
  m_unknown: assert property ((a matches 4'b1x00 ? 1'b1 : 1'b0) == 1'b0);  // an x is equal to no bit
  bad_const: assert property ((a matches 4'd3 ? 1'b1 : 1'b0) == (a == 4'd2));
  // An item of a case property with an x bit is never selected.
  k_item:    assert property (case (a) 4'b1x00: 1'b0; default: 1'b1; endcase);
  // `dist` is `inside`: the weights say nothing to a proof.
  d_set:     assert property ((a dist {4'd1 := 2, [4'd4:4'd6] :/ 1}) ==
                              (a inside {4'd1, [4'd4:4'd6]}));
  bad_dist:  assert property (a dist {4'd1 := 2, [4'd4:4'd6] :/ 1});
  d_cover:   cover property (a dist {4'd9 := 1});
  // An assignment pattern of a packed type: its members in their order.
  p_named:   assert property (pair_t'{hi: a[3:2], lo: a[1:0]} == a);
  p_placed:  assert property (pair_t'{a[1:0], a[3:2]} == {a[1:0], a[3:2]});
  p_default: assert property (pair_t'{default: 2'd2} == 4'b1010);
  p_copies:  assert property (pair_t'{2{a[1:0]}} == {a[1:0], a[1:0]});
  bad_named: assert property (pair_t'{hi: a[3:2], lo: a[1:0]} == {a[1:0], a[3:2]});
  // A `let` of a package is replaced by its expression.
  l_both:    assert property (forms::both(en, q) == (en && q));
  bad_both:  assert property (forms::both(en, q) == en);
  // $countbits counts the bits equal to one of its control bits. No bit of
  // the design is x or z.
  c_ones:    assert property ($countbits(a, 1'b1) == $countones(a));
  c_zeros:   assert property ($countbits(a, 1'b0) == 4 - $countones(a));
  c_both:    assert property ($countbits(a, 1'b0, 1'b1) == 4);
  c_unknown: assert property ($countbits(a, 1'bx, 1'bz) == 0);
  c_signal:  assert property ($countbits(a, en) == (en ? $countones(a) : 4 - $countones(a)));
  bad_count: assert property ($countbits(a, 1'b1) < 4);
endmodule
)sv";

const char* kBlockOrder = R"sv(
// Each always_comb block writes its own bits of a shared vector and reads
// bits that blocks further down the text write.
module top(input logic clk, input logic [3:0] d, output logic [3:0] sum,
           output logic [1:0] v, output logic [3:0] mix);
  // From the top bit down: every bit is its input bit xor the bit above.
  logic [4:0] chain;
  for (genvar i = 0; i < 4; i++) begin : stage
    always_comb chain[i] = d[i] ^ chain[i+1];
  end
  assign chain[4] = 1'b0;
  assign sum = chain[3:0];
  always_comb v[0] = v[1];
  always_comb v[1] = d[0];
  // Two blocks that each write two bits and read the two of the other.
  always_comb begin
    mix[1] = mix[0] & d[1];
    mix[3] = mix[2] | d[3];
  end
  always_comb begin
    mix[0] = d[0];
    mix[2] = mix[1] ^ d[2];
  end
  o_chain: assert property (@(posedge clk) sum[0] == ^d && sum[3] == d[3]);
  o_pair: assert property (@(posedge clk) v == {d[0], d[0]});
  o_mix: assert property (@(posedge clk)
      mix == {((d[0] & d[1]) ^ d[2]) | d[3], (d[0] & d[1]) ^ d[2], d[0] & d[1], d[0]});
  bad_chain: assert property (@(posedge clk) sum[0] == d[0]);
endmodule
)sv";

const char* kFreeSignals = R"sv(
// A checker variable that nothing drives: a free value held by an
// assumption, one for each instance of the module.
module mirror(input logic clk, input logic [3:0] d, output logic [3:0] q);
  // The bits in the opposite order.
  assign q = {d[0], d[1], d[2], d[3]};
  logic [1:0] at;
  fixed: assume property (@(posedge clk) 1'b1 |=> $stable(at));
  swapped: assert property (@(posedge clk) q[at] == d[2'd3 - at]);
  wrong: assert property (@(posedge clk) q[at] == d[at]);
endmodule
module top(input logic clk, input logic [3:0] a, input logic [3:0] b,
           output logic [3:0] x, output logic [3:0] y);
  mirror first(.clk, .d(a), .q(x));
  mirror second(.clk, .d(b), .q(y));
  logic pick;
  top_free: assert property (@(posedge clk) (pick ? x[0] : y[0]) == (pick ? a[3] : b[3]));
endmodule
)sv";

// Free signals whose names are taken: an output that nothing drives has a
// port already, and the top has a net named like the path of `pick`.
const char* kFreeSignalsWithTakenNames = R"sv(
module below(input logic clk, output logic copy);
  logic pick;
  assign copy = pick;
  bad_pick: assert property (@(posedge clk) pick > 1'b0);
endmodule
module top(input logic clk, input logic a, output logic copy, output logic q);
  logic \one.pick ;
  assign \one.pick = a;
  below one(.clk, .copy);
  taken: assert property (@(posedge clk) !(\one.pick ^ a));
  either: assert property (@(posedge clk) q | ~q);
  bad_low: assert property (@(posedge clk) q < 1'b1);
  bad_high: assert property (@(posedge clk) q > 1'b0);
endmodule
)sv";

// Four words written on one clock, next to a register on another clock.
const char* kWordsAndTwoClocks = R"sv(
module top(input logic clk_a, input logic clk_b, input logic rst, input logic we,
           input logic [1:0] wa, input logic [3:0] wd, output logic t);
  logic [3:0] words [0:3];
  always_ff @(posedge clk_a) if (we) words[wa] <= wd;
  always_ff @(posedge clk_b) if (rst) t <= 1'b0; else t <= ~t;
  w_keep:   assert property (@(posedge clk_a) !we |=> words[0] == $past(words[0]));
  t_toggle: assert property (@(posedge clk_b) disable iff (rst) $past(!rst) |-> t != $past(t));
endmodule
)sv";

// Four words written on one clock and a register on another, with the
// properties on the clock of the register.
const char* kWordsOnAnotherClock = R"sv(
module top(input logic clk_a, input logic clk_b, input logic rst, input logic we,
           input logic [1:0] wa, input logic [3:0] wd, output logic t);
  logic [3:0] words [0:3];
  always_ff @(posedge clk_a) if (we) words[wa] <= wd;
  always_ff @(posedge clk_b) if (rst) t <= 1'b0; else t <= ~t;
  // Not true of the design: clk_a may write between two edges of clk_b.
  w_seen:   assert property (@(posedge clk_b) !we |=> words[0] == $past(words[0]));
  t_toggle: assert property (@(posedge clk_b) disable iff (rst) $past(!rst) |-> t != $past(t));
endmodule
)sv";

// The same words with a reset of their own.
const char* kWordsWithResetOnAnotherClock = R"sv(
module top(input logic clk_a, input logic clk_b, input logic rst, input logic we,
           input logic [1:0] wa, input logic [3:0] wd, output logic t);
  logic [3:0] words [0:3];
  always_ff @(posedge clk_a)
    if (rst) begin for (int i = 0; i < 4; i++) words[i] <= '0; end
    else if (we) words[wa] <= wd;
  always_ff @(posedge clk_b) if (rst) t <= 1'b0; else t <= ~t;
  w_seen:   assert property (@(posedge clk_b) disable iff (rst)
                             !we |=> words[0] == $past(words[0]));
  t_toggle: assert property (@(posedge clk_b) disable iff (rst) $past(!rst) |-> t != $past(t));
endmodule
)sv";

// Four words and no register: a property on the clock that writes them and
// one on another clock.
const char* kWordsAlone = R"sv(
module top(input logic clk_a, input logic clk_b, input logic we,
           input logic [1:0] wa, input logic [3:0] wd);
  logic [3:0] words [0:3];
  always_ff @(posedge clk_a) if (we) words[wa] <= wd;
  w_same:  assert property (@(posedge clk_a) !we |=> words[0] == $past(words[0]));
  w_other: assert property (@(posedge clk_b) !we |=> words[0] == $past(words[0]));
endmodule
)sv";

// Four words written on a clock that a register makes.
const char* kWordsOnAHalvedClock = R"sv(
module top(input logic clk, input logic rst, input logic we,
           input logic [1:0] wa, input logic [3:0] wd);
  logic half;
  logic [3:0] words [0:3];
  always_ff @(posedge clk) if (rst) half <= 1'b0; else half <= ~half;
  always_ff @(posedge half) if (we) words[wa] <= wd;
  // Not true of the design: the write may come a cycle of clk later.
  w_now:  assert property (@(posedge clk) disable iff (rst) we |=> words[wa] == $past(wd));
  h_half: assert property (@(posedge clk) disable iff (rst) $past(!rst) |-> half != $past(half));
endmodule
)sv";

// Four words read into two registers: one takes the word on every edge, the
// other under an enable and with a clear to a value.
const char* kWordsReadIntoARegister = R"sv(
module top(input logic clk, input logic we, input logic re, input logic clr,
           input logic [1:0] wa, input logic [1:0] ra, input logic [3:0] wd,
           output logic [3:0] late, output logic [3:0] held);
  logic [3:0] words [0:3];
  always_ff @(posedge clk) if (we) words[wa] <= wd;
  always_ff @(posedge clk) late <= words[ra];
  always_ff @(posedge clk) if (clr) held <= 4'h5; else if (re) held <= words[ra];
  l_late: assert property (@(posedge clk) 1'b1 |=> late == $past(words[ra]));
  // Not true of the design: the register is one cycle behind the words.
  l_now:  assert property (@(posedge clk) late == words[ra]);
  h_take: assert property (@(posedge clk) !clr && re |=> held == $past(words[ra]));
  h_keep: assert property (@(posedge clk) !clr && !re |=> held == $past(held));
  h_clr:  assert property (@(posedge clk) clr |=> held == 4'h5);
endmodule
)sv";

// Words read at the address that is written: one register takes the written
// data on a write, the other keeps its value on a write.
const char* kWordsReadWithTheWrite = R"sv(
module top(input logic clk, input logic we, input logic [1:0] a,
           input logic [3:0] wd, output logic [3:0] fresh, output logic [3:0] kept);
  logic [3:0] words [0:3];
  logic [3:0] others [0:3];
  always_ff @(posedge clk)
    if (we) begin words[a] <= wd; fresh <= wd; end
    else fresh <= words[a];
  always_ff @(posedge clk)
    if (we) others[a] <= wd;
    else kept <= others[a];
  f_new:  assert property (@(posedge clk) we |=> fresh == $past(wd));
  f_old:  assert property (@(posedge clk) !we |=> fresh == $past(words[a]));
  // Not true of the design: on a write the register takes the written data.
  f_word: assert property (@(posedge clk) 1'b1 |=> fresh == $past(words[a]));
  k_keep: assert property (@(posedge clk) we |=> kept == $past(kept));
  k_take: assert property (@(posedge clk) !we |=> kept == $past(others[a]));
endmodule
)sv";

// Two registers on two clocks that run at any rate against each other.
const char* kTwoClockDomains = R"sv(
module top(input logic clk_a, input logic clk_b, input logic rst, input logic d);
  logic qa, qb, qb2;
  always_ff @(posedge clk_a) if (rst) qa <= 1'b0; else qa <= d;
  always_ff @(posedge clk_b)
    if (rst) begin qb <= 1'b0; qb2 <= 1'b0; end
    else begin qb <= qa; qb2 <= qb; end
  default disable iff (rst);
  a_follow:      assert property (@(posedge clk_a) $past(!rst) |-> qa == $past(d));
  b_follow:      assert property (@(posedge clk_b) $past(!rst) |-> qb == $past(qa));
  b_two:         assert property (@(posedge clk_b) $past(!rst, 2) |-> qb2 == $past(qa, 2));
  a_sees_b_bad:  assert property (@(posedge clk_a) $past(!rst) |-> qb == $past(qa));
  b_now_bad:     assert property (@(posedge clk_b) (qb ^ qa) == 1'b0);
  // Each clock keeps running: the next edge of b gives qb what qa holds now.
  b_catches:     assert property (@(posedge clk_b) qa |-> s_eventually (qb != 1'b0));
  // qa may drop again before b has a single edge.
  a_catches_bad: assert property (@(posedge clk_a) qa |-> s_eventually (qb != 1'b0));
  // Just before its rising edge a clock is low; the other one need not be.
  b_stays:       assert property (@(posedge clk_b) s_eventually always !clk_b);
  b_stays_bad:   assert property (@(posedge clk_b) s_eventually always !clk_a);
endmodule
)sv";

// An asynchronous reset shared by two clocks, and a clock made by a register.
const char* kAsyncResetAndDividedClock = R"sv(
module top(input logic clk_a, input logic clk_b, input logic arst_n, input logic d);
  logic qa, qb, half, slow;
  always_ff @(posedge clk_a or negedge arst_n) if (!arst_n) qa <= 1'b0; else qa <= d;
  always_ff @(posedge clk_b or negedge arst_n) if (!arst_n) qb <= 1'b1; else qb <= qa;
  // half runs at half the rate of clk_a, and slow toggles on each rise of it.
  always_ff @(posedge clk_a or negedge arst_n) if (!arst_n) half <= 1'b0; else half <= ~half;
  always_ff @(posedge half or negedge arst_n) if (!arst_n) slow <= 1'b0; else slow <= ~slow;
  // The clear acts at once, whatever the clocks do.
  r_clear_a:    assert property (@(posedge clk_a) !arst_n |-> !qa);
  r_set_b:      assert property (@(posedge clk_b) !arst_n |-> qb);
  r_late_bad:   assert property (@(posedge clk_a) $fell(arst_n) |=> qa);
  // From the second tick on, slow changes exactly when half has just risen.
  d_toggle:     assert property (@(posedge clk_a) disable iff (!arst_n)
                                 (1'b1 ##1 $past(arst_n) && half) |-> $changed(slow));
  d_still:      assert property (@(posedge clk_a) disable iff (!arst_n)
                                 (1'b1 ##1 $past(arst_n) && !half) |-> $stable(slow));
  d_always_bad: assert property (@(posedge clk_a) disable iff (!arst_n)
                                 (1'b1 ##1 $past(arst_n)) |-> $changed(slow));
endmodule
)sv";

// Properties whose parts are on two clocks.
const char* kMultiClockedProperties = R"sv(
module top(input logic clk_a, input logic clk_b, input logic rst, input logic go);
  logic a_q, b_q, b_q2;
  always_ff @(posedge clk_a) if (rst) a_q <= 1'b0; else a_q <= a_q | go;
  always_ff @(posedge clk_b)
    if (rst) begin b_q <= 1'b0; b_q2 <= 1'b0; end
    else begin b_q <= a_q; b_q2 <= b_q; end
  sequence s_go; @(posedge clk_a) go; endsequence
  // |=> towards another clock: the first tick of clk_b strictly after.
  p_next_ok:  assert property (@(posedge clk_a) disable iff (rst) a_q |=> @(posedge clk_b) ##1 b_q);
  p_next_bad: assert property (@(posedge clk_a) disable iff (rst) a_q |=> @(posedge clk_b) b_q);
  // A sequence that changes clock on the left.
  p_seq_ok:   assert property (@(posedge clk_a) disable iff (rst)
                               (go ##1 @(posedge clk_b) 1'b1) |-> @(posedge clk_b) ##1 b_q);
  p_seq_bad:  assert property (@(posedge clk_a) disable iff (rst)
                               (go ##1 @(posedge clk_b) 1'b1) |-> b_q);
  // Sampled values on their own clock.
  p_past_ok:  assert property (@(posedge clk_b) disable iff (rst)
                               $past(a_q, 1, 1'b1, @(posedge clk_a)) |-> ##1 b_q);
  p_past_bad: assert property (@(posedge clk_b) disable iff (rst)
                               $past(a_q, 1, 1'b1, @(posedge clk_a)) |-> b_q);
  p_rose_ok:  assert property (@(posedge clk_b) disable iff (rst) $rose(a_q, @(posedge clk_a)) |-> ##1 b_q);
  p_rose_bad: assert property (@(posedge clk_b) disable iff (rst) $rose(a_q, @(posedge clk_a)) |-> !b_q);
  // End points of a sequence on another clock: an end is seen at the first
  // tick of clk_b after it, where a_q is already set.
  sequence s_run; @(posedge clk_a) go && !rst; endsequence
  p_matched_ok:  assert property (@(posedge clk_b) disable iff (rst) s_run.matched |-> ##1 b_q);
  p_matched_bad: assert property (@(posedge clk_b) disable iff (rst) s_run.matched |-> b_q);
  // `triggered` does not read an end point from another clock (IEEE
  // 1800-2017, 16.13.5).
  n_trig:        assert property (@(posedge clk_b) disable iff (rst) s_go.triggered |-> ##2 b_q);
  // Operands on two clocks.
  p_and_ok:      assert property (@(posedge clk_a) disable iff (rst) a_q |-> (a_q and @(posedge clk_b) ##1 b_q));
  p_nexttime_ok: assert property (@(posedge clk_a) disable iff (rst) a_q |-> nexttime (@(posedge clk_b) ##1 b_q));
  // Of two clocks in a row the second counts.
  p_twice_ok: assert property (@(posedge clk_a) disable iff (rst) @(posedge clk_b) b_q2 == $past(b_q));
  c_cross:    cover property (@(posedge clk_a) go ##1 @(posedge clk_b) b_q);
endmodule
)sv";

// Properties with parts on two clocks that are followed as a whole. `a` is set
// by `go` on c1 and stays; `b` follows `a` and `t` follows `b`, on c2.
const char* kPropertiesAcrossClocks = R"sv(
module top(input logic c1, input logic c2, input logic rst, input logic go);
  logic a, b, t;
  always_ff @(posedge c1) if (rst) a <= 1'b0; else a <= a | go;
  always_ff @(posedge c2)
    if (rst) begin b <= 1'b0; t <= 1'b0; end
    else begin b <= a; t <= b; end
  // A choice of matches before a change of clock. With a set, b is set from
  // the second tick of c2 on; t is not yet.
  p_choice_ok:  assert property (@(posedge c1) disable iff (rst)
                                 a |-> (@(posedge c2) ##[1:2] b) ##1 @(posedge c1) a);
  p_choice_bad: assert property (@(posedge c1) disable iff (rst)
                                 a |-> (@(posedge c2) ##[0:1] t) ##1 @(posedge c1) a);
  // An operator with a part on another clock right after a change of clock:
  // a is set at the tick of c1 after go.
  p_after_ok:   assert property (@(posedge c1) disable iff (rst) go |=> (a or @(posedge c2) b));
  p_after_bad:  assert property (@(posedge c1) disable iff (rst) go |=> (t or @(posedge c2) b));
  // A property on each side. t is set one tick of c2 after b, so t is clear
  // until a tick of c1 that sees b set; b is not clear until one sees t set.
  p_until_ok:   assert property (@(posedge c1) disable iff (rst)
                                 a |-> (!t s_until @(posedge c2) b));
  p_until_bad:  assert property (@(posedge c1) disable iff (rst)
                                 a |-> (!b s_until @(posedge c2) t));
  // b never falls, and it rises once.
  p_not_ok:     assert property (@(posedge c1) disable iff (rst)
                                 a |-> not (@(posedge c2) b ##1 !b));
  p_not_bad:    assert property (@(posedge c1) disable iff (rst)
                                 go |-> not (@(posedge c2) !b ##1 b));
  // From a tick of c1 that sees a set, t is set at the third tick of c2.
  p_follow_ok:  assert property (@(posedge c1) disable iff (rst)
                                 go |-> (a[->1] #-# @(posedge c2) ##2 t));
  p_follow_bad: assert property (@(posedge c1) disable iff (rst)
                                 go |-> (a[->1] #-# @(posedge c2) ##1 t));
  p_some_ok:    assert property (@(posedge c1) disable iff (rst)
                                 a |-> s_eventually (@(posedge c2) b ##1 t));
  p_some_bad:   assert property (@(posedge c1) disable iff (rst)
                                 a |-> s_eventually (@(posedge c2) !b ##1 t));
  // A strong sequence without an upper bound that changes clock.
  p_strong_ok:  assert property (@(posedge c1) disable iff (rst)
                                 a |-> strong(@(posedge c2) b[->1] ##1 @(posedge c1) a));
  p_strong_bad: assert property (@(posedge c1) disable iff (rst)
                                 a |-> strong(@(posedge c2) b[->1] ##1 @(posedge c1) !a));
  // b is set only after a is; b set does not mean that t is. A property
  // begins on one clock, the one written in front of it (IEEE 1800-2017,
  // 16.16): the parts on c2 come after a first part on c1.
  p_implies_ok:  assert property (@(posedge c1) disable iff (rst)
                                  1'b1 |-> ((@(posedge c2) b ##1 t) implies a));
  p_implies_bad: assert property (@(posedge c1) disable iff (rst)
                                  1'b1 |-> ((@(posedge c2) b ##1 b) implies (@(posedge c2) t)));
  // t is set one tick after b is seen set, and b stays.
  p_iff_ok:     assert property (@(posedge c1) disable iff (rst)
                                 1'b1 |-> ((@(posedge c2) b ##1 t) iff (@(posedge c2) b)));
  p_iff_bad:    assert property (@(posedge c1) disable iff (rst)
                                 1'b1 |-> ((@(posedge c2) b ##1 t) iff (@(posedge c2) t)));
  // A cover is hit in the step from which the property holds for sure: here
  // when b is clear at a tick of c2. The second sequence always matches.
  c_not:        cover property (@(posedge c1) 1'b1 #-# not (@(posedge c2) b ##1 !b));
  c_never:      cover property (@(posedge c1)
                                1'b1 #-# not (@(posedge c2) (b || !b) ##1 (t || !t)));
  // Not translated: a property that begins on c1 and on c2. Then properties
  // that begin at the ticks of c2, with c1 written in front of them.
  n_implies_two: assert property (@(posedge c1) disable iff (rst)
                                  (@(posedge c2) b ##1 t) implies a);
  n_implies_c2:  assert property (@(posedge c1) disable iff (rst)
                                  (@(posedge c2) b ##1 b) implies (@(posedge c2) t));
  n_iff_c2:      assert property (@(posedge c1) disable iff (rst)
                                  (@(posedge c2) b ##1 t) iff (@(posedge c2) b));
  n_iff_c2_t:    assert property (@(posedge c1) disable iff (rst)
                                  (@(posedge c2) b ##1 t) iff (@(posedge c2) t));
  n_cover_c2:    cover property (@(posedge c1) not (@(posedge c2) b ##1 !b));
  n_cover_c2_any: cover property (@(posedge c1) not (@(posedge c2) (b || !b) ##1 (t || !t)));
endmodule
)sv";

// A global clocking and clocking blocks named as clocking events.
const char* kGlobalClocking = R"sv(
module top(input logic clk, input logic other, input logic rst, input logic d,
           output logic r);
  logic q1, q2;
  always_ff @(posedge clk) q1 <= rst ? 1'b0 : d;
  always_ff @(posedge clk) q2 <= rst ? 1'b0 : q1;
  always_ff @(posedge other) r <= q2;
  global clocking gc @(posedge clk); endclocking
  clocking cb @(posedge clk); endclocking
  clocking ob @(posedge other); endclocking
  default clocking cb;
  default disable iff (rst);
  g_past_ok:   assert property (q2 == $past_gclk(q1));
  g_past_bad:  assert property (q2 == $past_gclk(q2));
  g_rose_ok:   assert property ($rose_gclk(q2) |-> $past(q1) && !$past(q2));
  g_fell_bad:  assert property ($fell_gclk(q1) |-> !q2);
  g_stable_ok: assert property ($stable_gclk(q1) || $changed_gclk(q1));
  g_event_ok:  assert property (@($global_clock) q2 == $past(q1));
  g_event_bad: assert property (@($global_clock) (q2 ^ q1) == 1'b0);
  g_block_ok:  assert property (@(cb) q1 |=> q2);
  g_other_ok:  assert property (@(ob) r == r);
  g_other_bad: assert property (@(ob) (r ^ q2) == 1'b0);
  g_gpast_other_ok: assert property (@(ob) $past_gclk(q2) == $past_gclk(q2));
endmodule
)sv";

// Clocks of other forms: made by a register, expressions, both edges, a
// list, a vector.
const char* kFirstTickOfAGatedClock = R"sv(
// A part that begins on a clock that may stop waits for the first tick of
// that clock. A strong part is violated when the tick never comes; a weak
// one holds.
module top(input logic c1, input logic c2, input logic rst, input logic a,
           input logic b, input logic en, output logic seen);
  always_ff @(posedge c1) seen <= rst ? 1'b0 : (seen | a);
  w_strong_bad: assert property (@(posedge c1) a |-> @(posedge c2 iff en) strong(b || !b));
  w_some_bad: assert property (@(posedge c1) a |-> @(posedge c2 iff en) s_eventually (b || !b));
  w_not_bad: assert property (@(posedge c1) a |-> @(posedge c2 iff en) not (b && !b));
  w_until_bad: assert property (@(posedge c1) a |-> @(posedge c2 iff en) (b s_until !b));
  w_weak_ok: assert property (@(posedge c1) a |-> @(posedge c2 iff en) (b || !b));
  w_weak_some_ok: assert property (@(posedge c1) a |-> @(posedge c2 iff en) weak(b[->1]));
  w_next_ok: assert property (@(posedge c1) a |=> @(posedge c2 iff en) (b || !b));
endmodule
)sv";

const char* kClocksOfOtherForms = R"sv(
module top(input logic clk, input logic rst, input logic en, input logic d,
           input logic [1:0] v, output logic half, output logic q, output logic h);
  always_ff @(posedge clk) half <= rst ? 1'b0 : ~half;
  always_ff @(posedge clk) q <= rst ? 1'b0 : d;
  // half rises after the registers of the clk edge have their new values.
  always_ff @(posedge half) h <= q;
  e_half_ok:   assert property (@(posedge clk) 1'b1 ##1 $rose(half) |-> h == q);
  e_half_bad:  assert property (@(posedge half) 1'b1 |=> h == $past(q));
  // The expression also rises when en rises while clk is high.
  e_gated_ok:  assert property (@(posedge (clk & en)) !(clk & en));
  e_gated_bad: assert property (@(posedge (clk & en)) en != 1'b0);
  e_any_ok:    assert property (@(clk) 1'b1 |=> clk != $past(clk));
  e_any_bad:   assert property (@(clk) clk != 1'b0);
  e_list_ok:   assert property (@(posedge clk or posedge half) 1'b1 |=> $past(half) || !$past(half));
  e_list_bad:  assert property (@(posedge clk or posedge half) clk != 1'b0);
  e_vec_ok:    assert property (@(posedge v) !v[0]);
  e_vec_bad:   assert property (@(posedge v) !v[1]);
  c_half:      cover property (@(posedge half) h ##1 !h);
endmodule
)sv";

// An assumption on a clock that a register makes.
const char* kAssumedOnADividedClock = R"sv(
module top(input logic clk, input logic rst, input logic d,
           output logic half, output logic q);
  always_ff @(posedge clk) half <= rst ? 1'b0 : ~half;
  always_ff @(posedge clk) q <= rst ? 1'b0 : d;
  m_half:  assume property (@(posedge half) !d);   // d is low at each rise of half
  a_ok:    assert property (@(posedge clk) disable iff (rst) $rose(half) |-> !q);
  a_bad:   assert property (@(posedge clk) disable iff (rst) $rose(half) |-> q);
  c_ok:    cover property (@(posedge clk) disable iff (rst) $rose(half) ##1 q);
  c_never: cover property (@(posedge clk) disable iff (rst) $rose(half) && q);
endmodule
)sv";

// Values of the next tick of the global clock.
const char* kFutureValues = R"sv(
module top(input logic clk, input logic rst, input logic d,
           output logic q, output logic q2);
  always_ff @(posedge clk) q <= rst ? 1'b0 : d;
  always_ff @(posedge clk) q2 <= rst ? 1'b0 : q;
  global clocking gc @(posedge clk); endclocking
  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);
  f_next_ok:     assert property ($future_gclk(q) == d);
  f_next_bad:    assert property ($future_gclk(q) == q);
  f_shift_ok:    assert property ($future_gclk(q2) == q);
  f_rising_ok:   assert property ($rising_gclk(q) |-> d && !q);
  f_rising_bad:  assert property ($rising_gclk(q) |-> q);
  f_steady_ok:   assert property ($steady_gclk(q) == (q == d));
  f_changing_ok: assert property ($changing_gclk(q2) == (q2 != q));
  f_falling_bad: assert property (!$falling_gclk(q));
  f_seq_ok:      assert property (d ##1 $steady_gclk(q) |-> d);
  f_cover:       cover property ($rising_gclk(q) ##1 $falling_gclk(q));
  f_event_ok:    assert property (@($global_clock) $future_gclk(q2) == q);
  f_other_clock: assert property (@(negedge clk) $future_gclk(q) == q);
endmodule
)sv";

// An assumption on the value of the next tick.
const char* kFutureAssumption = R"sv(
module top(input logic clk, input logic rst, input logic d, output logic q);
  always_ff @(posedge clk) begin
    if (rst) q <= 1'b0;
    else q <= d;
  end
  global clocking gc @(posedge clk); endclocking
  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);
  m_steady: assume property ($steady_gclk(d));   // d never changes
  a_ok:     assert property (1'b1 |=> q == d);
  a_bad:    assert property ((q ^ d) == 1'b0);
  c_change: cover property (d ##1 !d);
endmodule
)sv";

// Values of the next tick under an assumption on them, and in a property
// whose clock has a condition.
const char* kFutureValuesOnAConditionedClock = R"sv(
module top(input logic clk, input logic rst, input logic d, input logic go,
           input logic low, output logic q);
  always_ff @(posedge clk) q <= rst ? 1'b0 : d;
  global clocking gc @(posedge clk); endclocking
  default disable iff (rst);
  sequence pair; @(posedge clk) d ##1 go; endsequence
  m_low:      assume property (@(posedge clk) !low);
  f_low_ok:   assert property (@(posedge clk) !$future_gclk(low));
  f_low:      cover property (@(posedge clk) $future_gclk(low));
  f_go_ok:    assert property (@(posedge clk iff go) $future_gclk(q) == d);
  f_go_bad:   assert property (@(posedge clk iff go) $future_gclk(q));
  f_go_cover: cover property (@(posedge clk iff go) $rising_gclk(q) ##1 $falling_gclk(q));
  // A past value at the next tick is the value of this one.
  f_past_ok:  assert property (@(posedge clk) $future_gclk($past(d)) == d);
  f_past_bad: assert property (@(posedge clk) $future_gclk($past(d)) == $past(d));
  f_end_ok:   assert property (@(posedge clk) $future_gclk(pair.triggered) |-> d);
  f_end_bad:  assert property (@(posedge clk) $future_gclk(pair.triggered) |-> go);
  f_match:    assert property (@(posedge clk) (d, $display("d")) |-> $future_gclk(q));
  f_disable:  assert property (@(posedge clk) disable iff ($future_gclk(rst)) q || !q);
endmodule
)sv";

// A global clock on the falling edge.
const char* kFutureValuesOnTheFallingEdge = R"sv(
module top(input logic clk, input logic rst, input logic d, input logic go,
           output logic q, output logic q2);
  always_ff @(posedge clk) q <= rst ? 1'b0 : d;
  always_ff @(negedge clk) q2 <= rst ? 1'b0 : q;
  global clocking gc @(negedge clk); endclocking
  default disable iff (rst);
  f_next_ok:   assert property (@($global_clock) $future_gclk(q2) == q);
  f_next_bad:  assert property (@($global_clock) $future_gclk(q2) == !q);
  f_rising_ok: assert property (@(negedge clk) $rising_gclk(q2) |-> q && !q2);
  f_go_ok:     assert property (@(negedge clk iff go) $steady_gclk(q2) == (q2 == q));
  f_go_bad:    assert property (@(negedge clk iff go) $steady_gclk(q2));
  f_cover:     cover property (@(negedge clk) $rising_gclk(q2) ##1 $falling_gclk(q2));
  f_never:     cover property (@(negedge clk) $rising_gclk(q2) && !q);
  f_rising:    assert property (@(posedge clk) $future_gclk(q2) == q);
endmodule
)sv";

// A global clock that ticks where its condition holds: a property reads
// its values at those ticks.
const char* kFutureValuesOnAGatedGlobalClock = R"sv(
module top(input logic clk, input logic rst, input logic en, input logic d,
           output logic [1:0] c, output logic q);
  always_ff @(posedge clk) begin
    if (rst) c <= 2'd0;
    else if (en) c <= c + 2'd1;
  end
  always_ff @(posedge clk) q <= rst ? 1'b0 : d;
  global clocking gc @(posedge clk iff en); endclocking
  default disable iff (rst);
  g_next_ok:   assert property (@($global_clock) $future_gclk(c) == c + 2'd1);
  g_next_bad:  assert property (@($global_clock) $future_gclk(c) == c);
  g_change_ok: assert property (@(posedge clk iff en) $changing_gclk(c));
  g_part_ok:   assert property (@(posedge clk iff (en && d)) $future_gclk(c) == c + 2'd1);
  g_past_ok:   assert property (@($global_clock) ##1 $past_gclk(c) + 2'd1 == c);
  // q moves at the edges between two ticks of the global clock too.
  g_other_bad: assert property (@($global_clock) $future_gclk(q) == d);
  g_cover:     cover property (@($global_clock) $future_gclk(c) == 2'd3);
  g_never:     cover property (@($global_clock) $steady_gclk(c));
  g_every:     assert property (@(posedge clk) $future_gclk(c) == c + 2'd1);
  m_steady:    assume property (@($global_clock) $steady_gclk(d));
  g_live:      assert property (@($global_clock) $changing_gclk(c) |-> s_eventually d);
endmodule
)sv";

// The same on the falling edge.
const char* kFutureValuesOnAGatedFallingClock = R"sv(
module top(input logic clk, input logic rst, input logic e, input logic d,
           output logic en, output logic [1:0] c, output logic q);
  always_ff @(posedge clk) en <= rst ? 1'b0 : e;
  always_ff @(negedge clk) begin
    if (rst) c <= 2'd0;
    else if (en) c <= c + 2'd1;
  end
  always_ff @(negedge clk) q <= rst ? 1'b0 : d;
  global clocking gc @(negedge clk iff en); endclocking
  default disable iff (rst);
  g_next_ok:   assert property (@($global_clock) $future_gclk(c) == c + 2'd1);
  g_next_bad:  assert property (@($global_clock) $future_gclk(c) == c);
  g_other_bad: assert property (@($global_clock) $future_gclk(q) == d);
  g_cover:     cover property (@($global_clock) $future_gclk(c) == 2'd3);
  g_never:     cover property (@($global_clock) $steady_gclk(c));
endmodule
)sv";

// Two clocks, with the global clock on one of them.
const char* kFutureValuesWithTwoClocks = R"sv(
module top(input logic clk, input logic clk2, input logic rst, input logic d,
           output logic q, output logic q2);
  always_ff @(posedge clk) q <= rst ? 1'b0 : d;
  always_ff @(posedge clk2) q2 <= rst ? 1'b0 : q;
  global clocking gc @(posedge clk); endclocking
  default disable iff (rst);
  sequence twice; @(posedge clk) d ##1 d; endsequence
  sequence twice2; @(posedge clk2) d ##1 d; endsequence
  t_next_ok:   assert property (@(posedge clk) $future_gclk(q) == d);
  t_next_bad:  assert property (@(posedge clk) $future_gclk(q) == !d);
  t_rising_ok: assert property (@(posedge clk) $rising_gclk(q) |-> d && !q);
  t_seq_ok:    assert property (@(posedge clk) d ##1 $steady_gclk(q) |-> d);
  t_seq_bad:   assert property (@(posedge clk) d ##1 $steady_gclk(q) |-> !d);
  t_past_ok:   assert property (@(posedge clk) ##1 $past(d) == q && $future_gclk(q) == d);
  t_go_ok:     assert property (@(posedge clk iff d) $future_gclk(q));
  t_cover:     cover property (@(posedge clk) $falling_gclk(q) ##1 $rising_gclk(q));
  t_never:     cover property (@(posedge clk) $rising_gclk(q) && !d);
  t_other:     assert property (@(posedge clk2) $future_gclk(q2) == q);
  // Every clock of the property is to tick with the global clock.
  t_mixed:     assert property (@(posedge clk2) d |=> @(posedge clk) $future_gclk(q) == d);
  t_end:       assert property (@(posedge clk) twice2.matched |-> $future_gclk(q) == d);
  t_end_ok:    assert property (@(posedge clk) twice.triggered |-> $future_gclk(q) && d);
  t_end_bad:   assert property (@(posedge clk) twice.triggered |-> !$future_gclk(q));
  t_inner_ok:  assert property (@(posedge clk) $future_gclk($past(d)) == d);
  t_inner_bad: assert property (@(posedge clk) $future_gclk($past(d)) == $past(d));
  t_ends_ok:   assert property (@(posedge clk) $future_gclk(twice.triggered) |-> d);
  t_live_bad:  assert property (@(posedge clk) $rising_gclk(q) |=> s_eventually !d);
endmodule
)sv";

// A global clock that ticks at every edge of two clocks.
const char* kFutureValuesOnEveryEdge = R"sv(
module top(input logic clk, input logic clk2, input logic rst, input logic d,
           output logic q, output logic q2, output logic q3);
  always_ff @(posedge clk) q <= rst ? 1'b0 : d;
  always_ff @(posedge clk2) q2 <= rst ? 1'b0 : q;
  always_ff @(negedge clk) q3 <= rst ? 1'b0 : d;
  global clocking gc @(clk or clk2); endclocking
  default disable iff (rst);
  e_rise_ok:   assert property (@($global_clock) $changing_gclk(q) |-> $rising_gclk(clk));
  e_rise_bad:  assert property (@($global_clock) $changing_gclk(q) |-> $rising_gclk(clk2));
  e_two_ok:    assert property (@($global_clock) $changing_gclk(q2) |-> $rising_gclk(clk2));
  e_fall_ok:   assert property (@($global_clock) $changing_gclk(q3) |-> $falling_gclk(clk));
  e_fall_bad:  assert property (@($global_clock) $changing_gclk(q) |-> $falling_gclk(clk));
  e_edge_ok:   assert property (@(posedge clk) $future_gclk(q) == d);
  e_edge_bad:  assert property (@(posedge clk) $future_gclk(q) != d);
  e_every_bad: assert property (@($global_clock) $future_gclk(q) == d);
  e_both:      cover property (@($global_clock) $rising_gclk(clk) && $rising_gclk(clk2));
  e_still:     cover property (@($global_clock) $steady_gclk(clk) && $steady_gclk(clk2));
  e_twice:     cover property (@($global_clock) $rising_gclk(clk) ##1 $rising_gclk(clk));
  e_period:    cover property (@($global_clock) $rising_gclk(clk) ##1 $falling_gclk(clk) ##1 $rising_gclk(clk));
endmodule
)sv";

// Strong forms on a clock whose ticks may stop.
const char* kStrongFormsOnAGatedClock = R"sv(
module top(input logic clk, input logic rst, input logic en, input logic a,
           output logic [1:0] c);
  always_ff @(posedge clk) begin
    if (rst) c <= 2'd0;
    else if (en) c <= c + 2'd1;
  end
  default disable iff (rst);
  // The weak form holds also when en stays 0 for ever, the strong ones not.
  w_next:        assert property (@(posedge clk iff en) 1'b1 |-> nexttime (c == $past(c) + 2'd1));
  s_next_bad:    assert property (@(posedge clk iff en) 1'b1 |-> s_nexttime (c == $past(c) + 2'd1));
  s_next2_bad:   assert property (@(posedge clk iff en) a |-> s_nexttime [2] 1'b1);
  s_always_bad:  assert property (@(posedge clk iff en) a |-> s_always [1:2] 1'b1);
  s_ev_open_bad: assert property (@(posedge clk iff en) a |-> s_eventually [1:$] 1'b1);
  strong_bad:    assert property (@(posedge clk iff en) a |-> strong(##1 1'b1));
  not_bad:       assert property (@(posedge clk iff en) a |-> not (##1 1'b0));
  // If the ticks stop, the value must hold at the last one.
  stays_bad:     assert property (@(posedge clk iff en) s_eventually always (c != 2'd3));
  // Without the gate the clock never stops.
  s_next_ok:     assert property (@(posedge clk) 1'b1 |-> s_nexttime 1'b1);
  s_always_ok:   assert property (@(posedge clk) a |-> s_always [1:2] 1'b1);
  not_ok:        assert property (@(posedge clk) a |-> not (##1 1'b0));
endmodule
)sv";

// Two clocks, each the clock of a property: none of them is data for that.
const char* kTickTock = R"sv(
module top(input logic tick, input logic tock);
  logic left = 1'b0, right = 1'b0;
  always_ff @(posedge tick) left <= ~left;
  always_ff @(posedge tock) right <= ~right;
  on_tick: assert property (@(posedge tick) !(left ^ right));
  on_tock: assert property (@(posedge tock) !(left ^ right));
endmodule
)sv";

// The falling edge comes after the rising one, whatever the clock is called.
const char* kTickEdges = R"sv(
module top(input logic tick);
  logic left = 1'b0, right = 1'b0;
  always_ff @(posedge tick) left <= ~left;
  always_ff @(negedge tick) right <= ~right;
  at_rise: assert property (@(posedge tick) !(left ^ right));
  at_fall: assert property (@(negedge tick) left ^ right);
endmodule
)sv";

// `tock` is read as data too.
const char* kTockAsData = R"sv(
module top(input logic tick, input logic tock, output logic seen);
  logic left = 1'b0, right = 1'b0;
  always_ff @(posedge tick) left <= ~left;
  always_ff @(posedge tock) right <= ~right;
  assign seen = tock ^ left;
  on_tick: assert property (@(posedge tick) !(left ^ right));
endmodule
)sv";

// The same for the only clock: every register still has the property clock.
const char* kTickAsData = R"sv(
module top(input logic tick, output logic seen);
  logic left = 1'b0, right = 1'b0;
  always_ff @(posedge tick) left <= ~left;
  always_ff @(posedge tick) right <= ~right;
  assign seen = tick ^ left;
  on_tick: assert property (@(posedge tick) !(left ^ right));
endmodule
)sv";

// A clock made by a register is another clock.
const char* kHalvedTick = R"sv(
module top(input logic tick);
  logic half = 1'b0, left = 1'b0, right = 1'b0;
  always_ff @(posedge tick) half <= ~half;
  always_ff @(posedge tick) left <= ~left;
  always_ff @(posedge half) right <= ~right;
  on_tick: assert property (@(posedge tick) !(left ^ right));
endmodule
)sv";

// A gated clock is the same clock with an enable.
const char* kGatedTick = R"sv(
module top(input logic tick, input logic go);
  logic left = 1'b0, right = 1'b0, gated;
  assign gated = tick & go;
  always_ff @(posedge gated) left <= ~left;
  always_ff @(posedge tick) if (go) right <= ~right;
  on_tick: assert property (@(posedge tick) !(left ^ right));
endmodule
)sv";

const char* kStartupAndComparisons = R"sv(
// A start-up block that asks the simulator for command-line arguments, and
// the comparison operators of the design against the same relations written
// bit by bit.
module top(input logic clk, input logic [3:0] a, input logic [3:0] b,
           input logic signed [3:0] sa, input logic signed [3:0] sb,
           output logic lt, output logic le, output logic gt, output logic ge,
           output logic slt, output logic sge, output logic eq, output logic ne);
  initial begin
    logic show;
    void'($value$plusargs("show=%0b", show));
    if ($test$plusargs("verbose")) $display("verbose run");
  end
  assign lt = a < b;
  assign le = a <= b;
  assign gt = a > b;
  assign ge = a >= b;
  assign slt = sa < sb;
  assign sge = sa >= sb;
  assign eq = a == b;
  assign ne = a != b;
  logic [4:0] diff;
  assign diff = {1'b0, a} - {1'b0, b};
  u_lt: assert property (@(posedge clk) lt == diff[4]);
  u_le: assert property (@(posedge clk) le == (diff[4] | (diff[3:0] == 4'd0)));
  u_gt: assert property (@(posedge clk) gt == (~diff[4] & (diff[3:0] != 4'd0)));
  u_ge: assert property (@(posedge clk) ge == ~diff[4]);
  s_lt: assert property (@(posedge clk)
      slt == ((sa[3] & ~sb[3]) | (~(sa[3] ^ sb[3]) & (sa[2:0] < sb[2:0]))));
  s_ge: assert property (@(posedge clk) sge == ~slt);
  u_eq: assert property (@(posedge clk) eq == ~|(a ^ b));
  u_ne: assert property (@(posedge clk) ne == |(a ^ b));
  bad_sign: assert property (@(posedge clk) slt == (sa[3:0] < sb[3:0]));
  bad_order: assert property (@(posedge clk) !(lt ^ gt));
endmodule
)sv";

const char* kProcedural = R"sv(
// Concurrent assertions inside procedural code, next to the same properties
// written as module items.
module top(input logic clk, input logic rst, input logic a, input logic go,
           input logic stop, input logic [1:0] sel, input logic [3:0] v,
           output logic q, output logic t, output logic [3:0] w);
  // The clock of a block comes before the default clocking.
  default clocking @(negedge clk); endclocking
  always_ff @(posedge clk) begin
    if (rst) q <= 1'b0;
    else begin
      q <= a & go;
      if (go) p_if: assert property (a |=> q);
      bad_all: assert property (a |=> q) else $error("q does not follow a");
    end
  end
  m_if: assert property (@(posedge clk) (!rst && go) |-> (a |=> q));
  bad_all_m: assert property (@(posedge clk) !rst |-> (a |=> q));

  always_ff @(posedge clk) begin
    t <= a;
    case (sel)
      2'd0: ;
      2'd1: p_item: assert property (a |=> t);
      default: p_default: assert property (sel[1]);
    endcase
    case (sel)
      2'd2: bad_item: assert property (sel == 2'd3);
      default: ;
    endcase
    p_inferred: assert property (a |=> t);
    p_same: assert property (@(posedge clk) a |=> t);
    if (go) begin
      c_in: cover property (a ##1 t);
      m_in: assume property (v[0]);
      if (stop) c_never: cover property (a && go);
    end
  end
  bad_default: assert property (a |=> t);
  m_excl: assume property (@(posedge clk) !(go && stop));
  p_by_m: assert property (@(posedge clk) go |-> v[0]);
  bad_free: assert property (@(posedge clk) stop |-> v[0]);

  // One assertion for each turn of a loop.
  always_ff @(posedge clk) begin
    w <= rst ? 4'd0 : {v[3:1], 1'b0};
    for (int i = 0; i < 4; i++) begin
      if (!rst) p_each: assert property (v[i] |=> w[i]);
    end
    for (int i = 1; i < 3; i++)
      for (int j = 3; j >= 2; j--) begin
        p_pair: assert property (!rst && v[i] && v[j] |=> w[i] && w[j]);
        // A `const'` cast keeps the value that the variable has in its turn.
        p_cast: assert property (!rst && v[i] && v[j] |=> w[i] && w[const'(j)]);
      end
  end
  always p_item_form: assert property (@(posedge clk) a |=> t);
endmodule
)sv";

const char* kProceduralLoops = R"sv(
// A loop that holds assignments and assertions, and a block that holds
// assertions only.
module top(input logic clk, input logic rst, input logic [3:0] v,
           output logic [3:0] w, output logic [3:0] u);
  default disable iff (rst);
  always_ff @(posedge clk) begin
    for (int i = 0; i < 4; i++) begin
      w[i] <= rst ? 1'b0 : (i == 0 ? 1'b0 : v[i]);
      p_each: assert property (v[i] |=> w[i]);
    end
  end
  always_ff @(posedge clk) begin
    for (int i = 0; i < 4; i++) begin
      if (v[i]) begin
        u[i] <= 1'b1;
        p_set: assert property (##1 u[i]);
      end else if (i < 2) begin
        u[i] <= 1'b0;
        p_clear: assert property (##1 !u[i]);
        bad_keep: assert property (##1 u[i]);
      end
    end
  end
  always @(posedge clk) begin
    for (int i = 1; i < 3; i++)
      if (v[i]) p_only: assert property (##1 w[i]);
    if (v[0]) bad_only: assert property (##1 w[0]);
  end
endmodule
)sv";

const char* kProceduralRefused = R"sv(
module top(input logic clk, input logic rst, input logic [3:0] a,
           input logic [2:0] n, output logic [3:0] q, output logic r);
  default clocking cb @(posedge clk); endclocking
  logic t;
  integer k;
  always_comb begin
    x_comb: assert property (a[0] |=> q[0]);
  end
  always @(posedge clk) begin
    q <= a;
    bad_other: assert property (@(negedge clk) a[0] |=> q[0]);
    for (int i = 0; i < n; i++) begin
      p_bound: assert property (a[0] |=> q[0]);
    end
    for (k = 0; k < 2; k++) begin
      p_static: assert property (a[0] |=> q[0]);
    end
    t = a[1];
    if (t) p_blocking: assert property (a[1]);
    if (a[2]) p_plain: assert property (a[2]);
  end
  always @(posedge clk or posedge rst) begin
    p_two: assert property (a[3] |-> a[3]);
  end
  always @(a) begin
    p_event: assert property (a[0] |-> a[0]);
  end
  // Checked once, from the start state, also in a run with a reset
  // (IEEE 1800-2017, 9.2.1 and 16.14.6).
  initial p_initial: assert property (a[0] |-> a[0]);
endmodule
)sv";

const char* kRestrictAndCoverSequence = R"sv(
module top(input logic clk, input logic rst, input logic a, input logic b,
           output logic q, output logic p);
  always_ff @(posedge clk) q <= rst ? 1'b0 : a;
  always_ff @(posedge clk) p <= rst ? 1'b0 : b;
  r_low: restrict property (@(posedge clk) !a);
  p_low: assert property (@(posedge clk) disable iff (rst) 1'b1 |=> !q);
  p_free_bad: assert property (@(posedge clk) disable iff (rst) 1'b1 |=> !p);
  c_seq: cover sequence (@(posedge clk) !a ##1 !q);
  c_never: cover sequence (@(posedge clk) a ##1 !q);
  // A restriction with a liveness part.
  r_live: restrict property (@(posedge clk) s_eventually b);
  p_live: assert property (@(posedge clk) disable iff (rst) s_eventually p);
  p_dead_bad: assert property (@(posedge clk) disable iff (rst) s_eventually q);
endmodule
)sv";

const char* kAssertionsInFunctions = R"sv(
// Immediate assertions of functions: one property for each statement of a
// block that calls the function, checked with the values of that call.
module top(input logic clk, input logic rst, input logic [3:0] a,
           input logic [3:0] b, input logic go,
           output logic [4:0] s, output logic [4:0] t, output logic [4:0] u,
           output logic q, output logic r, output logic w);
  function automatic logic [4:0] add(input logic [3:0] x, input logic [3:0] y);
    f_nz: assert (x != 4'd15 || y == 4'd0);
    f_ok: assert ({1'b0, x} + {1'b0, y} <= 5'd30);
    if (x > y) begin
      f_gt: assert (x != 4'd0);
      f_bad: assert (y != 4'd0);
    end
    f_cov: cover (x == 4'd15 && y == 4'd2);
    return x + y;
  endfunction
  function automatic logic ok(input logic [3:0] x);
    f_pos: assert (x != 4'd0);
    return x[0];
  endfunction
  function automatic void each(input logic [3:0] x, input logic g);
    for (int i = 0; i < 4; i++) begin
      if (x[i] && !g) break;
      f_bit: assert (!x[i] || g);
    end
    f_last: assert (g || x == 4'd0);
  endfunction
  always_ff @(posedge clk) begin
    if (rst) begin
      s <= '0;
      t <= '0;
      u <= '0;
    end
    else begin
      s <= add(a, b);
      t <= add(a, 4'd0);
      u <= add(4'd3, b);
    end
  end
  // The right side of `&&` is evaluated only when the left side holds.
  always_ff @(posedge clk) begin
    q <= 1'b0;
    r <= 1'b0;
    if (a != 4'd0 && ok(a)) q <= 1'b1;
    if (go && ok(a)) r <= 1'b1;
  end
  always_comb begin
    w = a[0];
    each(a, go);
  end
endmodule
)sv";

const char* kStartAndEnd = R"sv(
// Immediate assertions of an initial block are checked on the start state;
// those of a final block are not checked.
module top(input logic clk, input logic rst, input logic a, output logic q);
  logic r = 1'b0;
  assign q = r;
  always_ff @(posedge clk) r <= 1'b1;
  initial begin
    i_ok: assert (r == 1'b0);
    i_bad: assert (a == 1'b0);
    if (a) i_cond: assert (!r) else $error("r is set");
    i_cov: cover (a && !r);
    i_never: cover (r);
  end
  final f_end: assert (r);
endmodule
)sv";

const char* kClockingBlockSignals = R"sv(
module top(input logic clk, input logic rst, input logic a, input logic b,
           output logic q);
  always_ff @(posedge clk) q <= rst ? 1'b0 : a;
  default clocking cb @(posedge clk);
    input a, q;
    input #2 b;
  endclocking
  p_ok: assert property (disable iff (rst) cb.a |=> cb.q);
  bad_back: assert property (disable iff (rst) cb.q |=> cb.a);
  p_mix: assert property (@(cb) disable iff (rst) cb.a |=> q);
  x_skew: assert property (cb.b |-> cb.b);
  p_clock: assert property (@(negedge clk) cb.a |-> cb.a);
  p_disable: assert property (disable iff (cb.a) q |-> q);
  always_comb x_block: assert (cb.a || !cb.a);
endmodule
)sv";

const char* kSequenceAsClock = R"sv(
module top(input logic clk, input logic a, input logic b, output logic q);
  always_ff @(posedge clk) q <= a;
  sequence s;
    @(posedge clk) a ##1 b;
  endsequence
  x_seq: assert property (@(s) q |-> q);
  p_edge: assert property (@(posedge clk) a |=> q);
endmodule
)sv";

const char* kLetDeclarations = R"sv(
package shared;
  let twice(x) = x + x;
endpackage
module top(input logic clk, input logic [3:0] a, input logic [3:0] b,
           output logic [3:0] s);
  let sum(x, y) = x + y;
  let both(x, y = b) = x & y;
  let more(x) = sum(x, x) == shared::twice(x);
  assign s = a + b;
  p_let: assert property (@(posedge clk) s == sum(a, b));
  p_default: assert property (@(posedge clk) both(a) == (a & b));
  p_nested: assert property (@(posedge clk) more(a));
  bad_let: assert property (@(posedge clk) sum(a, b) != 4'd3);
  always_comb i_let: assert (sum(a, b) == s);
  c_let: cover property (@(posedge clk) both(a) == 4'd5 ##1 sum(a, b) == 4'd0);
endmodule
)sv";

const char* kCheckers = R"sv(
// A checker instance is elaborated in the module that holds it: its
// variables are registers and wires of the module, a free variable is an
// input of the proof.
checker inner(logic v, event clock);
  a_in: assert property (@clock v || !v);
endchecker
checker follows(logic x, logic y, sequence s, property p, event clock, logic off);
  default clocking @clock; endclocking
  default disable iff off;
  logic seen = 1'b0;
  logic both;
  rand bit pick;
  assign both = x & y;
  always_ff @clock seen <= seen | x;
  a_follow: assert property (x |=> y);
  bad_back: assert property (y |=> x);
  a_seen: assert property (x |=> seen);
  a_seq: assert property (s |=> y);
  a_prop: assert property (1'b1 |-> p);
  c_pick: cover property (pick && seen);
  m_pick: assume property (pick |-> x);
  m_carried: assume property (both |-> x);
  a_pick: assert property (pick |=> seen);
  bad_free: assert property (pick == 1'b1);
  always_comb i_both: assert (both == (x & y));
  always_comb i_free: assert (!pick || x);
  final x_end: assert (seen);
  inner u_in(both, clock);
endchecker
checker late(logic x, event clock = $inferred_clock);
  a_inferred: assert property (@clock x |-> x);
endchecker
module top(input logic clk, input logic rst, input logic a, output logic q);
  default clocking ticks @(posedge clk); endclocking
  always_ff @(posedge clk) q <= rst ? 1'b0 : a;
  follows u_one(a, q, a, a |=> q, posedge clk, rst);
  for (genvar g = 0; g < 1; g++) begin : lane
    follows u_two(.x(a), .y(q), .s(a ##1 a), .p(q |=> a), .clock(posedge clk),
                  .off(rst));
  end
  late u_late(a);
endmodule
)sv";

const char* kPathsAbove = R"sv(
// Signals of the module above and of an instance next to this one, read by
// their path from the instance below.
module low(input logic clk, input logic a, output logic q);
  always_ff @(posedge clk) q <= a;
  p_up: assert property (@(posedge clk) top.go |=> q);
  p_side: assert property (@(posedge clk) top.go |=> !top.u_side.q);
  p_root: assert property (@(posedge clk) $root.top.go |=> q);
  bad_side: assert property (@(posedge clk) top.go |=> top.u_side.q);
  always_ff @(posedge clk) i_up: assert (top.go == a);
endmodule
module side(input logic clk, input logic a, output logic q);
  always_ff @(posedge clk) q <= !a;
endmodule
module top(input logic clk, input logic go, output logic q, output logic r);
  low u_low(.clk(clk), .a(go), .q(q));
  side u_side(.clk(clk), .a(go), .q(r));
endmodule
)sv";

const char* kRecursiveProperties = R"sv(
// Recursive properties (IEEE 1800-2017, 16.12.17). A property that names
// itself holds when every unrolling of it holds: each one below is written
// next to what it means.
module top(input logic clk, input logic rst, input logic a, input logic b,
           input logic go, output logic [2:0] t, output logic hold);
  always_ff @(posedge clk) begin
    if (rst) begin
      t <= 3'd0;
      hold <= 1'b0;
    end
    else begin
      t <= t + 3'd1;
      hold <= hold | go;
    end
  end
  wire kept = hold | go;

  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);

  property p_always(x); x and (1'b1 |=> p_always(x)); endproperty             // always x
  property p_next(x); x and nexttime p_next(x); endproperty                   // always x
  property p_until(x, y); y or (x and (1'b1 |=> p_until(x, y))); endproperty  // x until y
  property p_default(x, y = 1'b1); (x && y) and (1'b1 |=> p_default(x)); endproperty
  property p_typed(bit x); x and (1'b1 |=> p_typed(x)); endproperty
  property p_clocked(x); @(posedge clk) x and (1'b1 |=> p_clocked(x)); endproperty
  property p_prop(property q); q and (1'b1 |=> p_prop(q)); endproperty        // always q
  property p_wrap(y); go |-> p_always(y || go); endproperty
  // Two properties that name each other: x in this step, y in the next one.
  property phase1; (t[0] == 1'b0) and (1'b1 |=> phase2); endproperty
  property phase2; (t[0] == 1'b1) and (1'b1 |=> phase1); endproperty
  property turn1(x, y); x and (1'b1 |=> turn2(x, y)); endproperty
  property turn2(x, y); y and (1'b1 |=> turn1(x, y)); endproperty
  // Arguments that change from one instance to the next.
  property p_swap(x, y); x and (1'b1 |=> p_swap(y, x)); endproperty           // x, y, x, y, ...
  property p_const(x, y); (x || y) and (1'b1 |=> p_const(x, 1'b0)); endproperty // x or y, then always x
  property p_rotate(x, y, z); x and (1'b1 |=> p_rotate(y, z, x)); endproperty // x, y, z, x, ...
  // Steps of other lengths.
  property p_step(x); x and ((b ##1 a) |=> p_step(x)); endproperty
  property p_second(x); x and nexttime nexttime p_second(x); endproperty      // every second step
  property p_while(x); x and (1'b1 |=> (p_while(x) until b)); endproperty
  // A strong operator in the body is owed by every unrolling.
  property p_live(x); (s_eventually x) and (1'b1 |=> p_live(x)); endproperty  // always s_eventually x
  // On another clock, and one that changes its clock in every round.
  property p_falling(x); @(negedge clk) x and (1'b1 |=> p_falling(x)); endproperty
  property p_hop(x, y);
    @(posedge clk) x and (1'b1 |=> @(negedge clk) (y and (1'b1 |=> p_hop(x, y))));
  endproperty
  // An abort operator in the body, and two properties that name each other
  // through two of them: of the two the outer one is read first.
  property p_abort(x, c); x and (1'b1 |=> (accept_on (c) p_abort(x, c))); endproperty
  property guard1(x, c, d); x and (1'b1 |=> guard2(x, c, d)); endproperty
  property guard2(x, c, d); accept_on (c) reject_on (d) guard1(x, c, d); endproperty
  property p_either(x); x and (1'b1 |=> (p_either(x) or (b ##1 b))); endproperty
  // Outside the subset.
  property p_chain(x); x |=> p_chain(x); endproperty
  property p_some(x); x and (b[*1:$] #=# p_some(x)); endproperty
  // A local variable formal argument keeps the value it began with.
  property p_local(local input logic v, x); (x == v) and (1'b1 |=> p_local(v, x)); endproperty

  r_always:       assert property (hold |-> p_always(hold));                  // true: hold stays
  r_always_bad:   assert property (go |-> p_always(a));                       // false: a is free
  r_next:         assert property (go |=> p_next(hold));                      // true
  r_named:        assert property (p_always(.x(kept || !kept)));              // true
  r_default:      assert property (go |-> p_default(kept));                   // true
  r_typed:        assert property (go |-> p_typed(kept));                     // true
  r_typed_bad:    assert property (go |-> p_typed(a));                        // false
  r_clocked:      assert property (go |-> p_clocked(kept));                   // true: the clock of the property, written again
  r_clocked_bad:  assert property (go |-> p_clocked(b));                      // false
  r_prop:         assert property (p_prop(kept |=> hold));                    // true
  r_prop_bad:     assert property (p_prop(a |=> hold));                       // false: a without go
  r_wrap:         assert property (p_wrap(hold));                             // true
  r_wrap_bad:     assert property (p_wrap(a));                                // false: one step after go
  r_until:        assert property ((t == 3'd0) |-> p_until(t != 3'd7, t == 3'd6)); // true
  r_until_bad:    assert property ((t == 3'd0) |-> p_until(t < 3'd4, t == 3'd6));  // false: at 4
  r_until_open:   assert property (go |-> p_until(kept, 1'b0));               // true: what ends it need not come
  r_phase:        assert property ((t == 3'd0) |-> phase1);                   // true: the count changes its low bit in every step
  r_phase_bad:    assert property ((t == 3'd1) |-> phase1);                   // false
  r_phase_two:    assert property ((t == 3'd1) |-> phase2);                   // true
  r_turn:         assert property ((t == 3'd0) |-> turn1(!t[0], t[0]));       // true
  r_turn_bad:     assert property ((t == 3'd0) |-> turn1(!t[0], !t[0]));      // false: in the second step
  r_swap:         assert property ((t == 3'd0) |-> p_swap(!t[0], t[0]));      // true
  r_swap_bad:     assert property ((t == 3'd0) |-> p_swap(t[0], !t[0]));      // false
  r_swap_late:    assert property ((t == 3'd2) |=> p_swap(t[0], !t[0]));      // true
  r_const:        assert property (go |-> p_const(hold, go));                 // true
  r_const_bad:    assert property (go |-> p_const(a, go));                    // false: a is free one step later
  r_step:         assert property (go |-> p_step(kept));                      // true
  r_step_bad:     assert property (go |-> p_step(go));                        // false: go may fall behind b ##1 a
  r_second:       assert property ((t == 3'd0) |-> p_second(!t[0]));          // true
  r_second_bad:   assert property ((t == 3'd0) |-> p_second(t != 3'd4));      // false: at 4
  r_while:        assert property (go |-> p_while(kept));                     // true
  r_while_bad:    assert property (go |-> p_while(go));                       // false
  r_live:         assert property (p_live(t == 3'd3));                        // true: the count comes back to 3
  r_live_bad:     assert property (p_live(hold));                             // false: go may never come
  r_live_after:   assert property (go |-> p_live(hold));                      // true
  r_under_always: assert property (always (go |-> p_always(kept)));           // true
  r_if:           assert property (if (go) p_always(kept) else 1'b1);         // true
  r_accept:       assert property ((t == 3'd0) |-> accept_on (t == 3'd6) p_always(t < 3'd6)); // true
  r_accept_bad:   assert property ((t == 3'd0) |-> accept_on (t == 3'd6) p_always(t < 3'd5)); // false: at 5
  r_gated:        assert property (@(posedge clk iff !b) go |-> p_always(kept)); // true
  r_falling:      assert property (p_falling(kept || !kept));                 // true: the one clock of the property
  // As an assumption it constrains every step.
  m_always:       assume property (p_always(!b || a));
  r_assumed:      assert property (b |-> a);                                  // true under m_always

  // Next to another property: each attempt is followed apart from the others.
  r_either:       assert property (go |-> p_either(kept));                    // true
  r_either_bad:   assert property (go |-> p_either(go));                      // false
  r_or:           assert property ((t == 3'd0) |-> (p_always(t < 3'd4) or (1'b1 ##4 (t == 3'd4)))); // true: by the right side
  r_or_bad:       assert property ((t == 3'd0) |-> (p_always(t < 3'd4) or (1'b1 ##4 (t == 3'd5)))); // false
  r_implies:      assert property ((t == 3'd0) |-> ((1'b1 |=> (t == 3'd2)) implies p_always(t != 3'd5))); // true: the left side fails
  r_implies_bad:  assert property ((t == 3'd0) |-> ((1'b1 |=> (t == 3'd1)) implies p_always(t != 3'd5))); // false: at 5
  r_right:        assert property ((go && !hold) |-> ((!hold) until p_always(hold))); // true: from the next step on
  r_right_bad:    assert property ((go && !hold) |-> (hold until p_always(hold)));    // false: neither side at once
  r_after:        assert property ((go && !hold) |-> ((1'b1 ##1 1'b1) #-# p_always(hold))); // true
  r_after_some:   assert property ((go && !hold) |-> (1'b1[*1:2] #-# p_always(hold)));    // true: after the longer match
  r_after_bad:    assert property ((go && !hold) |-> (1'b1 #-# p_always(hold)));          // false: hold is one step later
  // Under abort operators, around the instance and in the body.
  r_reject:       assert property (go |-> reject_on (!kept) p_always(kept));  // true
  r_reject_bad:   assert property ((t == 3'd0) |-> reject_on (t == 3'd3) p_always(1'b1));      // false: at 3
  r_sync_bad:     assert property ((t == 3'd0) |-> sync_reject_on (t == 3'd3) p_always(1'b1)); // false: at 3
  r_abort:        assert property ((t == 3'd0) |-> p_abort(t < 3'd5, t == 3'd5)); // true: accepted at 5
  r_abort_bad:    assert property ((t == 3'd0) |-> p_abort(t < 3'd4, t == 3'd5)); // false: at 4
  r_guard:        assert property ((t == 3'd0) |-> guard2(t < 3'd5, t == 3'd5, 1'b0));      // true
  r_guard_first:  assert property ((t == 3'd0) |-> guard2(t < 3'd5, t == 3'd5, t == 3'd5)); // true: accept_on is the outer one
  r_guard_bad:    assert property ((t == 3'd0) |-> guard2(1'b1, 1'b0, t == 3'd3));          // false: rejected at 3
  // Next to a strong operator: the instance may last for ever, what is
  // strong has to come.
  r_stays:        assert property (p_always(!hold) or s_eventually hold);     // true
  r_stays_bad:    assert property (p_always(hold) or s_eventually go);        // false: go may never come
  // With a part on another clock.
  r_two_clocks:   assert property (@(posedge clk) go |=> p_falling(kept));    // true
  r_two_clocks_bad: assert property (@(posedge clk) go |=> p_falling(a));     // false
  r_hop:          assert property (go |-> p_hop(kept, kept));                 // true
  r_hop_bad:      assert property (go |-> p_hop(kept, a));                    // false: a at a falling edge
  // A hit is an attempt that holds: here by lasting for ever.
  c_always:       cover property (p_always(a));
  c_until:        cover property (p_until(a, b));
  c_after:        cover property (go |=> p_always(hold));
  c_none:         cover property ((t == 3'd0) and p_always(t != 3'd5));

  x_left:         assert property (p_always(a) implies b);
  x_iff:          assert property (p_always(a) iff b);
  x_open:         assert property (b[*1:$] #-# p_always(a));
  x_some:         assert property (p_some(a));
  x_vacuity:      cover property (p_chain(a));
  r_rotate:       assert property (go |-> p_rotate(kept, kept || a, hold || go)); // true: kept stays
  r_rotate_bad:   assert property (p_rotate(a, b, go));                       // false: all are free
  x_default:      assert property (go |-> p_default(kept, a));
  r_local:        assert property (go |-> p_local(kept, kept));               // true: kept stays
  r_local_bad:    assert property (p_local(a, b));                            // false: b is free
endmodule
)sv";

const char* kRecursiveExchange = R"sv(
// A recursive property whose instances pass their arguments on in another
// order (IEEE 1800-2017, 16.12.17). An instance is the declaration with each
// formal argument replaced by its actual argument (Annex F.4.1.1), at every
// depth (Annex F.7): the arguments come back after as many instances as the
// exchange is long.
module top(input logic clk, input logic rst, output logic [2:0] one,
           output logic [3:0] four, output logic [1:0] two, output logic [3:0] t);
  // One bit goes round three places, four places and two places.
  always_ff @(posedge clk) begin
    if (rst) begin
      one <= 3'b001;
      four <= 4'b0001;
      two <= 2'b01;
      t <= 4'd0;
    end
    else begin
      one <= {one[1:0], one[2]};
      four <= {four[2:0], four[3]};
      two <= {two[0], two[1]};
      t <= t + 4'd1;
    end
  end
  wire any = one[0] | one[1] | one[2];
  wire some = |one;

  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);

  property p_turn(a, b, c); a and nexttime p_turn(b, c, a); endproperty
  k_turn:      assert property (one[0] |-> p_turn(one[0], one[1], one[2]));
  k_turn_bad:  assert property (one[0] |-> p_turn(one[0], one[2], one[1]));
  k_third_bad: assert property (one[0] |-> p_turn(one[0], one[1], one[1]));
  k_late_bad:  assert property (one[0] |-> p_turn(one[0] && t < 4'd9, one[1], one[2]));
  // Two arguments that are always the same, written in two ways.
  k_twice:     assert property (p_turn(any, any, some));
  c_turn:      cover property (p_turn(one[0], one[1], one[2]));

  property p_step(x, y, z); x and (1'b1 |=> p_step(y, z, x)); endproperty
  k_step:      assert property (one[0] |-> p_step(one[0], one[1], one[2]));
  k_step_bad:  assert property (one[0] |-> p_step(one[1], one[2], one[0]));

  property p_four(a, b, c, d); a and nexttime p_four(b, c, d, a); endproperty
  k_four:      assert property (four[0] |-> p_four(four[0], four[1], four[2], four[3]));
  k_four_bad:  assert property (four[0] |-> p_four(four[0], four[1], four[2], four[2]));

  // Three places and two places together come back after six instances.
  property p_six(a, b, c, d, e); (a && d) and nexttime p_six(b, c, a, e, d); endproperty
  k_six:       assert property (one[0] && two[0] |-> p_six(one[0], one[1], one[2], two[0], two[1]));
  k_six_bad:   assert property (one[0] && two[0] |-> p_six(one[0], one[1], one[2], two[0], two[0]));

  // An argument that keeps its place, which can be a sequence.
  property p_kept(k, a, b, c); (a || !k) and nexttime p_kept(k, b, c, a); endproperty
  k_kept:      assert property (one[0] |-> p_kept(any, one[0], one[1], one[2]));
  k_kept_bad:  assert property (one[0] |-> p_kept(any, one[0], one[2], one[1]));
  sequence s_any; any; endsequence
  property p_seq(sequence s, untyped a, untyped b, untyped c);
    (s |-> a) and nexttime p_seq(s, b, c, a);
  endproperty
  k_seq:       assert property (one[0] |-> p_seq(s_any, one[0], one[1], one[2]));
  k_seq_bad:   assert property (one[0] |-> p_seq(s_any, one[0], one[2], one[1]));

  // More than one argument in a step, a sampled value, a select.
  property p_expr(a, b, c); (a && !b) and nexttime p_expr(b, c, a); endproperty
  k_expr:      assert property (one[0] |-> p_expr(one[0], one[1], one[2]));
  property p_both(a, b, c); (a && b) and nexttime p_both(b, c, a); endproperty
  k_both_bad:  assert property (one[0] |-> p_both(one[0], one[1], one[2]));
  property p_past(a, b, c); (a && !$past(b)) and nexttime p_past(b, c, a); endproperty
  k_past:      assert property (one[0] && t != 4'd0 |-> p_past(one[0], one[1], one[2]));
  property p_fell(a, b, c); (!a || $fell(a)) and nexttime p_fell(b, c, a); endproperty
  k_fell_bad:  assert property (t != 4'd0 |-> p_fell(one[0], one[1], one[2]));

  // Typed formal arguments: of the type of the actual ones, and wider, where
  // the cast to the type of the formal argument stays around each use.
  property p_typed(logic a, logic b, logic c); a and nexttime p_typed(b, c, a); endproperty
  k_typed:     assert property (one[0] |-> p_typed(one[0], one[1], one[2]));
  k_typed_bad: assert property (one[0] |-> p_typed(one[0], one[1], one[1]));
  property p_bit(logic [2:0] a, logic [2:0] b, logic [2:0] c);
    a[0] and nexttime p_bit(b, c, a);
  endproperty
  k_bit:       assert property (one[0] |-> p_bit(one, {1'b0, one[2:1]}, {2'b00, one[2]}));
  k_bit_bad:   assert property (one[0] |-> p_bit(one, {2'b00, one[2]}, {1'b0, one[2:1]}));
  property p_cast(logic [3:0] a, logic [3:0] b, logic [3:0] c);
    (a == 4'd1) and nexttime p_cast(b, c, a);
  endproperty
  k_cast:      assert property (one[0] |-> p_cast(one, {1'b0, one[2:1]}, {2'b00, one[2]}));
  k_cast_bad:  assert property (one[0] |-> p_cast(one, {2'b00, one[2]}, {1'b0, one[2:1]}));

  // From a property that has formal arguments of its own.
  property p_outer(x, y, z); x |-> p_turn(x, y, z); endproperty
  k_outer:     assert property (p_outer(one[0], one[1], one[2]));
  k_outer_bad: assert property (p_outer(one[0], one[2], one[1]));

  // Not followed: the body was read with the arguments of one instance.
  property p_const(a, b, c); a and nexttime p_const(b, c, 1'b1); endproperty
  x_const:     assert property (one[0] |-> p_const(one[0], one[1], one[2]));
  property p_types(a, b, c); (a != 0) and nexttime p_types(b, c, a); endproperty
  x_types:     assert property (one[0] |-> p_types(one[0], one[1:0] + 2'd1, t + 4'd1));
  sequence s_one(u); u; endsequence
  property p_given(a, b, c); s_one(a) and nexttime p_given(b, c, a); endproperty
  x_given:     assert property (one[0] |-> p_given(one[0], one[1], one[2]));
  property p_inside(a, b, c); s_one(any ##1 a) and nexttime p_inside(b, c, a); endproperty
  x_inside:    assert property (one[0] |-> p_inside(one[0], one[1], one[2]));
  property p_clock(a, b, c); @(posedge a) b and nexttime p_clock(b, c, a); endproperty
  x_clock:     assert property (p_clock(one[0], one[1], one[2]));
  property p_parts(sequence a, sequence b, sequence c); a and nexttime p_parts(b, c, a); endproperty
  x_parts:     assert property (p_parts(s_any, s_any ##1 1'b1, 1'b1));
  property p_wide(a, b, c); (a + 4'd1 != 4'd0) and nexttime p_wide(b, c, a); endproperty
  x_wide:      assert property (p_wide(one[1:0] + 2'd1, one[2:1] + 2'd1, {one[0], one[2]} + 2'd1));
  property p_first(a, b, c); a and nexttime p_second(b, c, a); endproperty
  property p_second(a, b, c); a and nexttime p_first(b, c, a); endproperty
  x_pair:      assert property (one[0] |-> p_first(one[0], one[1], one[2]));
  // A variable of its own, which is new in each instance: what the second
  // argument is at a step, the third is one step later.
  property p_own(a, b, c);
    logic v;
    (a, v = b) |=> (!(v ^ c) and p_own(b, c, a));
  endproperty
  k_var:       assert property (one[0] |-> p_own(one[0], one[1], one[2]));
  k_var_bad:   assert property (one[0] |-> p_own(one[0], one[1], one[1]));
  // An argument that is given to a let leaves no place where it is read.
  let as_given(v) = v;
  property p_let(a, b, c); as_given(a) and nexttime p_let(b, c, a); endproperty
  x_let:       assert property (one[0] |-> p_let(one[0], one[1], one[2]));
  // A let with a wider formal argument around an exchanged argument: the sum
  // is computed in four bits, of the argument that is given now.
  let in_four(logic [3:0] v) = v;
  property p_lift(a, b); (in_four(a + a) == 4'd4) and nexttime p_lift(b, a); endproperty
  k_lift:      assert property (two[0] |-> p_lift({two[0], 1'b0}, {two[1], 1'b0}));
  k_lift_bad:  assert property (two[0] |-> p_lift({two[0], 1'b0}, {two[0], 1'b0}));
  // Places of four, five and seven come back after 140 instances.
  property p_long(a0, a1, a2, a3, b0, b1, b2, b3, b4, c0, c1, c2, c3, c4, c5, c6);
    a0 and nexttime p_long(a1, a2, a3, a0, b1, b2, b3, b4, b0, c1, c2, c3, c4, c5, c6, c0);
  endproperty
  x_long:      assert property (p_long(any, t[0], t[1], t[2], t[3], one[0], one[1], one[2],
                                       two[0], two[1], four[0], four[1], four[2], four[3],
                                       some, rst));
endmodule
)sv";

const char* kArgumentCasts = R"sv(
// A reference to a formal argument of a named sequence or property stands
// for the actual argument cast to its own type, or to the type of a typed
// formal argument (IEEE 1800-2017, Annex F.4.1.1, steps 3 and 4). The same
// holds in a checker (Annex F.4.2.1) and for a typed formal argument of a
// let (11.12). A cast gives the value after an assignment to a variable of
// its type (6.24.1): the operator around a reference does not widen the
// operators of the argument (11.8.2), and a wider type of the formal
// argument does (11.8.3).
package lets;
  let below(logic [3:0] a) = a < 4'd4;
  let below_own(logic [1:0] a) = (a + 4'd0) < 4'd4;
endpackage
checker limits(a, logic [1:0] b, logic [3:0] c, event ck);
  default clocking @ck; endclocking
  q_own:      assert property ((a + 4'd0) < 4'd4);   // true: two bits
  q_same:     assert property ((b + 4'd0) < 4'd4);   // true: two bits
  q_wide_bad: assert property (c < 4'd4);            // false: four bits
endchecker
module top(input logic clk, input logic rst, input logic [1:0] x, input logic [1:0] y,
           input logic [2:0] z, input logic c, input logic signed [1:0] sx,
           input logic signed [1:0] sy, input logic signed [3:0] sw);
  import lets::*;
  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);

  // An untyped formal argument: the argument in its own type.
  property p_own(a, logic [5:0] b); (a + 6'd0) == b; endproperty
  sequence s_own(a, logic [5:0] b); (a + 6'd0) == b; endsequence
  o_add:       assert property (p_own(x + y, 6'(2'(x + y))));
  o_mul:       assert property (p_own(x * y, 6'(2'(x * y))));
  o_not:       assert property (p_own(~x, 6'(2'(~x))));
  o_neg:       assert property (p_own(-x, 6'(2'(-x))));
  o_cond:      assert property (p_own(c ? x + y : x, 6'(2'(c ? x + y : x))));
  o_shift:     assert property (p_own(x << 1, 6'(2'(x << 1))));
  o_plain:     assert property (p_own(x, 6'(x)));
  o_seq:       assert property (s_own(x + y, 6'(2'(x + y))));
  o_carry_bad: assert property (p_own(x + y, 6'(x + y)));          // false: two bits only
  property p_signed(a, logic signed [5:0] b); (a + 6'sd0) == b; endproperty
  o_signed:    assert property (p_signed(sx + sy, 6'($signed(2'(sx + sy)))));
  property p_never(a); not ((a * 4'd1) == 4'd6); endproperty
  o_never:     assert property (p_never(x + y));                   // true: at most 3
  // An unsized single-bit literal has one bit by itself.
  property p_one(a); (a + 4'd0) == 4'd1; endproperty
  o_literal:   assert property (p_one('1));

  // A typed formal argument of the type of the argument.
  property p_same(logic [1:0] a, logic [5:0] b); (a + 6'd0) == b; endproperty
  t_same:      assert property (p_same(x + y, 6'(2'(x + y))));
  t_same_bad:  assert property (p_same(x + y, 6'(x + y)));

  // A typed formal argument that is wider: the argument is computed in it.
  property p_wide(logic [5:0] a, logic [5:0] b); a == b; endproperty
  sequence s_wide(logic [5:0] a, logic [5:0] b); a == b; endsequence
  w_add:       assert property (p_wide(x + y, 6'(x + y)));
  w_sub:       assert property (p_wide(x - y, 6'(x - y)));
  w_mul:       assert property (p_wide(x * y, 6'(x * y)));
  w_and:       assert property (p_wide(x & y, 6'(x & y)));
  w_or:        assert property (p_wide(x | y, 6'(x | y)));
  w_xor:       assert property (p_wide(x ^ y, 6'(x ^ y)));
  w_xnor:      assert property (p_wide(x ~^ y, 6'(x ~^ y)));
  w_not:       assert property (p_wide(~x, 6'(~x)));
  w_neg:       assert property (p_wide(-x, 6'(-x)));
  w_cond:      assert property (p_wide(c ? x + y : x - y, 6'(c ? x + y : x - y)));
  w_shl:       assert property (p_wide(x << y, 6'(x << y)));
  w_shr:       assert property (p_wide(x >> 1, 6'(x >> 1)));
  w_ashr:      assert property (p_wide(sx >>> 1, 6'(sx >>> 1)));
  w_nest:      assert property (p_wide((x + y) + z, 6'((x + y) + z)));
  w_sign:      assert property (p_wide(sx + sy, 6'(sx + sy)));
  w_mixed:     assert property (p_wide(sx + x, 6'(sx + x)));
  w_pow:       assert property (p_wide(x ** 2'd2, 6'(x ** 2'd2)));
  w_fill:      assert property (p_wide(x + '1, 6'(x + '1)));
  w_div:       assert property (p_wide(x / 2'd3, 6'(x / 2'd3)));
  w_mod:       assert property (p_wide(x % 2'd3, 6'(x % 2'd3)));
  w_cat:       assert property (p_wide({x, y} + {y, x}, 6'({x, y} + {y, x})));
  w_cmp:       assert property (p_wide((x == y) + x, 6'((x == y) + x)));
  w_plain:     assert property (p_wide(x, 6'(x)));
  w_seq:       assert property (s_wide(x + y, 6'(x + y)));
  w_carry_bad: assert property (p_wide(x + y, 6'(2'(x + y))));     // false: the carry is kept
  property p_wide_signed(logic signed [5:0] a, logic signed [5:0] b); a == b; endproperty
  w_signed:    assert property (p_wide_signed(sx + sy, $signed(6'(sx + sy))));
  // Constant arguments.
  k_own:       assert property (p_own(2'd3 + 2'd3, 6'd2));
  k_wide:      assert property (p_wide(2'd3 + 2'd3, 6'd6));

  // A reference inside the argument of another instance.
  property p_in(a); p_wide(a + 2'd1, 6'(2'(x + y) + 2'd1)); endproperty
  n_wide:      assert property (p_in(x + y));
  property p_on(a); p_own(a, 6'(2'(x + y))); endproperty
  n_own:       assert property (p_on(x + y));

  // Where a reference is read: an end point, a disable condition, a
  // sampled value and a local variable.
  sequence s_small(a); (a + 4'd0) < 4'd4; endsequence
  e_end:       assert property (s_small(x + y).triggered);
  property p_off(a); disable iff ((a + 4'd0) >= 4'd4) 1'b0; endproperty
  e_off_bad:   assert property (@(posedge clk) p_off(x + y));      // false: never disabled
  sequence s_past(a); $past(a + 4'd0) < 4'd4; endsequence
  e_past:      assert property (s_past(x + y));
  property p_kept(a); logic [3:0] v; (1'b1, v = a + 4'd0) |-> v < 4'd4; endproperty
  e_kept:      assert property (p_kept(x + y));

  // A checker.
  limits in_checker(x + y, x + y, x + y, posedge clk);

  // A let: a typed formal argument is a cast, an untyped one is the
  // argument as it is written.
  let cut(logic [1:0] a) = a;
  l_bare:      assert property ((cut(x + y) + 4'd0) < 4'd4);
  let same(logic [1:0] a, logic [5:0] b) = (a + 6'd0) == b;
  l_same:      assert property (same(x * y, 6'(2'(x * y))));
  l_div:       assert property (same(x / 2'd3, 6'(2'(x / 2'd3))));
  l_shr:       assert property (same(~x >> 1, 6'(2'(~x >> 1))));
  l_cond:      assert property (same(x[0] ? x + y : x - y, 6'(2'(x[0] ? x + y : x - y))));
  l_const:     assert property (same(2'd3 + 2'd3, 6'd2));
  let wide(logic [5:0] a, logic [5:0] b) = a == b;
  l_wide:      assert property (wide(x * y, 6'(x * y)));
  l_wide_bad:  assert property (wide(x * y, 6'(2'(x * y))));
  let same_signed(logic signed [3:0] a, logic [7:0] b) = (a + 8'd0) == b;
  // The sum is signed: its narrow operand is sign-extended to four bits, and
  // the cast is zero-extended by the unsigned operator around the reference.
  l_signed:    assert property (same_signed(sx + sw, {4'b0000, 4'(sx + sw)}));
  l_signed_bad: assert property (same_signed(sx + sw, {4'b0000, 4'({2'b00, sx} + sw)}));
  l_package:   assert property (below_own(x + y));
  l_package_bad: assert property (below(x + y));
  let inner(logic [1:0] a) = cut(a) + 4'd0;
  l_nested:    assert property (inner(x + y) < 4'd4);
  let as_written(a) = (a + 4'd0) < 4'd4;
  l_written_bad: assert property (as_written(x + y));              // false: computed in four bits
  // The same in an immediate assertion.
  always_comb begin
    i_same: assert (same(x * y, 6'(2'(x * y))));
    i_wide: assert (wide(x * y, 6'(x * y)));
  end
endmodule
)sv";

const char* kRecursiveAssumption = R"sv(
// A recursive property with a strong operator in its body, as an
// assumption: it is read with each liveness claim, like any other liveness
// assumption that is not in one of the two plain forms.
module top(input logic clk, input logic rst, input logic a, input logic c,
           output logic seen);
  always_ff @(posedge clk) begin
    if (rst) seen <= 1'b0;
    else seen <= seen | c;
  end

  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);

  // always (x or s_eventually y)
  property p_comes(x, y); (x or s_eventually y) and (1'b1 |=> p_comes(x, y)); endproperty

  m_comes:     assume property (p_comes(a, c));
  r_comes:     assert property ((!a) |-> s_eventually c);       // true under m_comes
  r_seen:      assert property (s_eventually (a || seen || c)); // true under m_comes
  r_other_bad: assert property (s_eventually a);                // false: c in every step keeps m_comes
endmodule
)sv";

const char* kRecursiveAfterATick = R"sv(
// A recursive property after `#=#` on a clock that stops. The step that
// `#=#` asks for is a tick of that clock, as it is in the property written
// without the name: both are written below.
module top(input logic clk, input logic rst);
  logic [2:0] n;
  always_ff @(posedge clk) n <= rst ? 3'd0 : (n == 3'd7 ? n : n + 3'd1);
  wire slow = n[0];  // rises four times, then stays 1

  default disable iff (rst);

  property p_always(x); x and (1'b1 |=> p_always(x)); endproperty  // always x

  r_tick:       assert property (@(posedge clk) (n < 3'd2) |=> @(posedge slow) (1'b1 #=# p_always(1'b1)));  // true: slow ticks again
  r_stops_bad:  assert property (@(posedge clk) 1'b1 |=> @(posedge slow) (1'b1 #=# p_always(1'b1)));        // false: after the last tick
  f_stops_bad:  assert property (@(posedge clk) 1'b1 |=> @(posedge slow) (1'b1 #=# always 1'b1));
  r_either:     assert property (@(posedge clk) (n < 3'd2) |=> @(posedge slow) (p_always(1'b0) or (1'b1 #=# p_always(1'b1))));
  r_either_bad: assert property (@(posedge clk) 1'b1 |=> @(posedge slow) (p_always(1'b0) or (1'b1 #=# p_always(1'b1))));
  f_either_bad: assert property (@(posedge clk) 1'b1 |=> @(posedge slow) ((always 1'b0) or (1'b1 #=# always 1'b1)));
endmodule
)sv";

const char* kActionBlocksThatWrite = R"sv(
// An action block is not run. The result names the variables that the block
// writes, itself or in a task that it calls: they keep the values that the
// rest of the design gives them.
module top(input logic clk, input logic rst, input logic a, input logic b);
  logic seen = 1'b0;
  logic [3:0] misses = 4'd0;
  logic [1:0] marks;
  logic late;
  task automatic mark(input logic x);
    marks[0] = x;
  endtask
  w_sets: assert property (@(posedge clk) a && b) else begin
    seen = 1'b1;
    misses++;
  end
  w_calls: assert property (@(posedge clk) a || b) else mark(a);
  w_own: assert property (@(posedge clk) a || b) else begin
    logic own;
    own = a;
    $error("neither: %b", own);
  end
  always_comb w_now: assert (a || b) else late = 1'b1;
  a_reads: assert property (@(posedge clk) !seen);
endmodule
)sv";

const char* kAssignedFreeVariable = R"sv(
// A free variable of a checker that the checker assigns follows the
// assignment: only what nothing drives is an input of the proof.
checker driven(logic x, event clock);
  rand bit pick;
  rand bit loose;
  always_ff @clock pick <= x;
  a_same: assert property (@clock x |=> pick);
  c_other: cover property (@clock x ##1 !pick);
  c_loose: cover property (@clock x ##1 !loose);
endchecker
module top(input logic clk, input logic rst, input logic a);
  driven u_driven(a, posedge clk);
endmodule
)sv";

const char* kFreeVariablesOfACheckerThatKeepOrStart = R"sv(
// Free variables of a checker (IEEE 1800-2017, 17.7). A constant one has any
// value, the same in every step; with an initial value it is that constant.
// One that is not constant, with an initial value that nothing assigns, has
// the value in the first step and any value afterwards (Annex F.3.4.6).
checker holds(logic x, event clock);
  default clocking @clock; endclocking
  rand const bit [2:0] k;
  rand const bit [2:0] five = 3'd5;
  rand bit [2:0] w = 3'd5;
  rand bit u;
  logic first = 1'b1;
  always_ff @clock first <= 1'b0;
  r_keep: assert property (##1 k == $past(k));
  r_any: cover property (k == 3'd2);
  bad_k: assert property (k != 3'd6);
  r_five: assert property (five == 3'd5);
  s_first: assert property (first |-> w == 3'd5);
  s_later: cover property (!first && w == 3'd2);
  bad_later: assert property (w == 3'd5);
  m_u: assume property (u |-> x);
  a_u: assert property (u |-> x);
  always_comb i_u: assert (!u || x);
endchecker
module top(input logic clk, input logic rst, input logic a);
  holds u_h(a, posedge clk);
  holds u_g(!a, posedge clk);
endmodule
)sv";

const char* kOutputsOfAChecker = R"sv(
// An output of a checker is a variable of the checker, which starts with the
// initial value written at the port and drives what is connected to it, as
// a continuous assignment does (IEEE 1800-2017, 17.2 and 17.3).
checker steps(logic in, logic en, event clock, output logic [2:0] total = 3'd2,
              output logic now);
  default clocking @clock; endclocking
  always_ff @clock if (en && in) total <= total + 3'd1;
  assign now = in & en;
  a_in: assert property (now |=> total == $past(total) + 3'd1);
endchecker
module top(input logic clk, input logic rst, input logic a, input logic b);
  logic [2:0] n;
  logic h;
  logic [2:0] n_q;
  steps u_s(a, b, posedge clk, n, h);
  logic first = 1'b1;
  always_ff @(posedge clk) n_q <= n;
  always_ff @(posedge clk) first <= 1'b0;
  default clocking cb @(posedge clk); endclocking
  o_first: assert property (first |-> n == 3'd2);
  o_now: assert property (h == (a & b));
  o_step: assert property ((a && b) |=> n == $past(n) + 3'd1);
  o_hold: assert property (!(a && b) |=> n == $past(n));
  o_late: assert property (##1 n_q == $past(n));
  bad_o: assert property (n != 3'd5);
  o_start: cover property (n == 3'd2 ##1 n == 3'd3);
  o_other: cover property ($past(n) == 3'd2 && n == 3'd4);
endmodule
)sv";

const char* kCheckersInsideProcedures = R"sv(
// A checker instance inside a procedure (IEEE 1800-2017, 17.3). Its
// variables, its procedures and its outputs exist in every step. An
// assertion that the checker holds outside its own procedures is tried
// each time the procedure reaches the instance, with the values that the
// procedure has there: under the conditions around the instance, once for
// each turn of a loop, and once in an initial block.
checker inner(logic v, event clock);
  n_v: assert property (@clock v);
endchecker
checker pair(logic [3:0] x, logic [3:0] y, event clock, output logic over);
  logic [3:0] last;
  always_ff @clock last <= x;
  assign over = x > y;
  p_le: assert property (@clock x <= y);
  p_eq: cover property (@clock x == y);
  p_9: cover property (@clock x == 4'd9);
  p_last: assert property (@clock ##1 last == $past(x));
  p_now: assert #0 (x <= y);
  inner u_n(x != 4'd9, clock);
endchecker
checker under(logic [3:0] x, logic [3:0] y, event clock = $inferred_clock);
  u_le: assert property (@clock x <= y);
  bad_lt: assert property (@clock x < y);
  u_8: cover property (@clock x == 4'd8);
  u_plain: assert property (x <= y);
endchecker
checker once(logic v, event clock);
  q_v: assert property (@clock v);
  q_now: assert #0 (v);
endchecker
module top(input logic clk, input logic rst, input logic rst_n, input logic en,
           input logic [3:0] a);
  logic w;
  logic o1;
  logic o2;
  pair u_out(a, 4'd8, posedge clk, w);
  always_ff @(posedge clk) if (en && a <= 4'd8) pair u_plain(a, 4'd8, posedge clk, o1);
  always @(posedge clk) begin
    automatic logic [3:0] bound = 4'd3;
    bound = bound + 4'd4;
    if (a <= 4'd7) begin
      under u_auto(a, bound);
      pair u_two(a, 4'd7, posedge clk, o2);
    end
  end
  always_ff @(posedge clk or negedge rst_n) begin
    if (!rst_n) begin
    end else if (a == 4'd2) begin
      inner u_rst(a[1], posedge clk);
    end
  end
  always @(posedge clk) begin
    for (int i = 0; i < 3; i++) begin
      if (a <= 4'd1 + i[3:0]) begin
        under u_loop(a, 4'd1 + i[3:0], posedge clk);
      end
    end
  end
  always_comb begin
    if (a[0]) begin
      once u_comb(a[0], posedge clk);
    end
  end
  initial begin
    once u_init(a[0], posedge clk);
  end
  t_o1: assert property (@(posedge clk) o1 == (a > 4'd8));
  t_o2: assert property (@(posedge clk) o2 == (a > 4'd7));
endmodule
)sv";

const char* kInferredArgumentsOfACheckerInAProcedure = R"sv(
// The default values of the arguments of a checker instance inside a
// procedure: the clock is the clock of the procedure, and the disable
// condition the default one in force there (IEEE 1800-2017, 17.4).
checker ctx(logic v, logic w, event clock = $inferred_clock,
            logic off = $inferred_disable);
  x_v: assert property (@clock disable iff (off) v);
  bad_w: assert property (@clock disable iff (off) w);
  x_off: cover property (@clock disable iff (off) w);
  x_on: cover property (@clock disable iff (off) !w);
endchecker
module top(input logic clk, input logic rst, input logic stop, input logic a,
           input logic b);
  default disable iff (stop);
  always_ff @(posedge clk) begin
    if (a) begin
      ctx u_ctx(a | b, stop);
    end
  end
endmodule
)sv";

const char* kCallsOnAMatch = R"sv(
// Subroutine calls on a match of a sequence (IEEE 1800-2017, 16.11): one
// that only writes a message or that ends the run is passed over, any other
// is not supported.
module top(input logic clk, input logic rst, input logic a, input logic b,
           output logic q);
  always_ff @(posedge clk) begin
    if (rst) q <= 1'b0;
    else q <= a;
  end
  function automatic void note(input logic x);
    logic y;
    y = !x;
    $display("note %b", y);
  endfunction
  task automatic show(input logic x);
    $display("show %b", x);
  endtask
  task automatic give_up(input logic x);
    $display("give up %b", x);
    $fatal(1, "g");
  endtask

  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);

  // A system task that only writes a message is passed over.
  k_print:     assert property ((a, $display("a at %0t", $time)) |=> q);
  k_print_bad: assert property ((a, $display("a")) |=> !q);
  k_two:       assert property ((a ##1 b, $display("x"), $error("y")) |-> q);
  k_first:     assert property (first_match(a ##[1:2] 1'b1, $display("m")) |-> q);
  k_repeat:    assert property ((a, $display("r"))[*2] |=> q);
  c_cover:     cover property ((a, $display("c")) ##1 q);
  // So is a task of the design that does nothing but write messages.
  k_task:      assert property ((a, show(b)) |=> q);
  // So is a task that ends or halts a simulation (20.2 and 20.10): a proof
  // has no end of run, and the checks go on after the match.
  k_ends:      assert property ((a, $fatal(1, "f")) |=> q);
  k_ends_bad:  assert property ((a, $finish) |=> !q);
  k_halts:     assert property ((a, $stop) |=> q);
  k_gives_up:  assert property ((a, give_up(b)) |=> q);
  // Anything else that is called, a task that switches assertions too (20.12).
  x_function:  assert property ((a, note(b)) |=> q);
  x_switch:    assert property ((a, $assertoff) |=> q);
endmodule
)sv";

const char* kEndPointsOutsideTheBody = R"sv(
// `triggered` in a disable condition, on a sequence with a clocking event of
// its own. s_ends ends in a step where pa && b holds, and in no other step.
module top(input logic clk, input logic rst, input logic a, input logic b,
           output logic pa, output logic pb, output logic ppa, output logic [2:0] t);
  always_ff @(posedge clk) begin
    pa <= a;
    pb <= b;
    ppa <= pa;
  end
  always_ff @(posedge clk) begin
    if (rst) t <= 3'd0;
    else t <= t + 3'd1;
  end
  sequence s_ends; @(posedge clk) a ##1 b; endsequence
  sequence s_from(x); @(posedge clk) x ##1 b; endsequence
  sequence s_plain; a ##1 b; endsequence
  sequence s_falling; @(negedge clk) a ##1 b; endsequence
  // Sequences whose matches have no upper bound on their length. The count
  // can be anything before the reset, and a detector runs during the reset
  // too, so the ones that begin at a count begin outside the reset.
  sequence s_goto; (!rst && t == 3'd1) ##1 t[0][->2]; endsequence
  sequence s_meet; ((t == 3'd2) ##[1:$] (t == 3'd6)) intersect ((t != 3'd7)[*1:$]); endsequence
  sequence s_first; first_match((!rst && t == 3'd1) ##[1:$] t[0]); endsequence
  sequence s_any; (!rst && t == 3'd1) ##[1:$] t[0]; endsequence
  sequence s_within; ((t == 3'd3) ##1 (t == 3'd4)) within ((t >= 3'd2)[*1:$]); endsequence

  default clocking cb @(posedge clk); endclocking

  e_plain_bad:    assert property (!(pa && b));                                        // false
  e_disable:      assert property (disable iff (s_ends.triggered) !(pa && b));         // true: disabled in each step that would fail
  e_other_bad:    assert property (disable iff (s_ends.triggered) !(pa && a));         // false
  e_way:          assert property (disable iff (s_ends.triggered) a |-> ##2 !pb);      // true: disabled on the way
  e_way_plain_bad: assert property (a |-> ##2 !pb);                                    // false
  e_same_step:    assert property (disable iff (s_ends.triggered) a |-> ##1 !b);       // true: disabled in the step of the check
  e_late_bad:     assert property (disable iff (s_ends.triggered) !(ppa && pb));       // false: one step after the end
  e_with_reset:   assert property (disable iff (rst || s_ends.triggered) !(pa && b));  // true
  e_argument:     assert property (disable iff (s_from(a).triggered) !(pa && b));      // true
  e_only:         assert property (disable iff (!s_ends.triggered) pa && b);           // true: checked where it ends only
  e_only_bad:     assert property (disable iff (!s_ends.triggered) pa && a);           // false
  e_never:        cover property (disable iff (s_ends.triggered) pa && b);             // unreachable
  e_cover:        cover property (disable iff (s_ends.triggered) pa && a);             // covered
  // The end on a falling edge is over at the next rising edge.
  e_falling_bad:  assert property (disable iff (s_falling.triggered) !(pa && a && b)); // false
  x_no_clock:     assert property (disable iff (s_plain.triggered) !(pa && b));

  n_goto:         assert property (s_goto.triggered |-> t == 3'd5);                    // true: the second odd count after 1
  n_goto_bad:     assert property (s_goto.triggered |-> t == 3'd3);                    // false
  n_meet:         assert property (s_meet.triggered |-> t == 3'd6);                    // true
  n_meet_back:    assert property ((t == 3'd6) |-> s_meet.triggered);                  // true
  n_meet_bad:     assert property (s_meet.triggered |-> t == 3'd5);                    // false
  n_first:        assert property (s_first.triggered |-> t == 3'd3);                   // true: the first odd count after 1
  n_any_bad:      assert property (s_any.triggered |-> t == 3'd3);                     // false: 5 and 7 end a match too
  n_within:       assert property (s_within.triggered |-> t >= 3'd4);                  // true
  n_within_bad:   assert property (s_within.triggered |-> t == 3'd4);                  // false: the longer one goes on
endmodule
)sv";

const char* kEndPointsOutsideTheBodyOnTwoClocks = R"sv(
// The same with a second clock in the design: a step is then not a tick.
module top(input logic clk, input logic tock, input logic rst, input logic a,
           input logic b, output logic pa, output logic pb, output logic ppa,
           output logic other);
  always_ff @(posedge clk) begin
    pa <= a;
    pb <= b;
    ppa <= pa;
  end
  always_ff @(posedge tock) other <= rst ? 1'b0 : a;
  sequence s_ends; @(posedge clk) a ##1 b; endsequence
  default clocking cb @(posedge clk); endclocking
  default disable iff (s_ends.triggered);
  e_default:      assert property (!(pa && b));                                        // true: the default condition
  e_default_bad:  assert property (!(pa && a));                                        // false
  e_disable:      assert property (disable iff (s_ends.triggered) !(pa && b));         // true
  e_other_bad:    assert property (disable iff (s_ends.triggered) !(pa && a));         // false
  e_way:          assert property (disable iff (s_ends.triggered) a |-> ##2 !pb);      // true
  e_late_bad:     assert property (disable iff (s_ends.triggered) !(ppa && pb));       // false
endmodule
)sv";

const char* kEndPointsOnTheOtherEdge = R"sv(
// A sequence on the falling edge in the disable condition of a property on
// the rising one. pa and pb change at rising edges only. When a rising edge
// sees a and the next one sees b, the sequence ends at the falling edge
// after that one: before the rising edge where pb is 1.
module top(input logic clk, input logic rst, input logic a, input logic b,
           output logic pa, output logic pb, output logic ppa);
  always_ff @(posedge clk) begin
    pa <= a;
    pb <= b;
    ppa <= pa;
  end
  sequence s_falling; @(negedge clk) pa ##1 pb; endsequence
  default clocking cb @(posedge clk); endclocking
  o_way:          assert property (disable iff (s_falling.triggered) a |-> ##2 !pb);   // true: the end drops the attempt under way
  o_way_plain_bad: assert property (a |-> ##2 !pb);                                    // false
  o_early_bad:    assert property (disable iff (s_falling.triggered) a |-> ##1 !b);    // false: no end on the way
  o_over_bad:     assert property (disable iff (s_falling.triggered) !(ppa && pb));    // false: the end is over at the rising edge
  o_never:        assert property (!s_falling.triggered);                              // unsupported: not the clock of the property
  o_none:         cover property (disable iff (s_falling.triggered) a ##2 pb);         // unreachable
  o_cover:        cover property (disable iff (s_falling.triggered) a ##2 !pb);        // covered
endmodule
)sv";

// `triggered` in the `iff` condition of a clocking event, on a sequence with
// a clocking event of its own (IEEE 1800-2017, 16.13.6 with 16.9.3): the
// event happens only where a match of the sequence ends (Annex F.3.1 and
// F.6.1). q is a, one step later. With it, the places where the standard
// does not let `triggered` stand, and those where it gives no step of a
// proof.
const char* kEndPointsInAClockCondition = R"sv(
module top(input logic clk, input logic rst, input logic a, input logic b, input logic c,
           output logic q);
  always_ff @(posedge clk) q <= rst ? 1'b0 : a;
  sequence s_ends; @(posedge clk) a ##1 b; endsequence
  sequence s_plain; a ##1 b; endsequence
  sequence s_falling; @(negedge clk) a ##1 b; endsequence
  sequence s_any; @(edge clk) a ##1 b; endsequence
  sequence s_gated; @(posedge clk iff c) a ##1 b; endsequence
  sequence s_inner; @(posedge clk) c ##1 s_ends.triggered; endsequence
  sequence s_mixed; @(posedge clk) c ##1 s_falling.triggered; endsequence
  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);
  g_end:        assert property (@(posedge clk iff s_ends.triggered) b);              // true: the last step of a match
  g_first_bad:  assert property (@(posedge clk iff s_ends.triggered) a);              // false
  g_none:       cover property (@(posedge clk iff s_ends.triggered) !b);              // unreachable
  g_past:       assert property (@(posedge clk iff s_ends.triggered) ##1 $past(b));   // true: the tick before is the end before
  g_body:       assert property (s_ends.triggered |-> b);                             // true: the same in the body
  g_next_bad:   assert property (@(posedge clk iff s_ends.triggered) c |=> c);        // false: at the next end
  g_two:        cover property (@(posedge clk iff s_ends.triggered) c ##1 !c);        // covered
  g_both:       assert property (@(posedge clk iff (s_ends.triggered && c)) b && c);  // true
  g_both_some:  cover property (@(posedge clk iff (s_ends.triggered && c)) 1'b1);     // covered
  g_other:      cover property (@(posedge clk iff s_falling.triggered) 1'b1);         // unreachable: no end at a rising edge
  x_no_clock:   assert property (@(posedge clk iff s_plain.triggered) b);
  x_signal:     cover property (@(s_ends.triggered) c);
  x_edge:       cover property (@(posedge s_ends.triggered) c);
  // A disable condition under a clock with a condition.
  d_ends:       assert property (@(posedge clk iff c) disable iff (s_ends.triggered) !(q && b));  // true
  d_first_bad:  assert property (@(posedge clk iff c) disable iff (s_ends.triggered) !(q && a));  // false
  d_none:       cover property (@(posedge clk iff c) disable iff (s_ends.triggered) q && b);      // unreachable
  d_some:       cover property (@(posedge clk iff c) disable iff (s_ends.triggered) q && a);      // covered
  // An abort condition does not read an end point (16.12.14).
  x_accept:     assert property (accept_on (s_ends.triggered) c);
  x_reject:     assert property (sync_reject_on (s_ends.triggered) c);
  // In the body under a clock that is not one edge.
  g_any:        assert property (@(edge clk) s_any.triggered |-> $past(a));           // true
  g_any_plain:  assert property (@(edge clk) s_plain.triggered |-> $past(a));         // true
  g_any_bad:    assert property (@(edge clk) s_any.triggered |-> a);                  // false
  // The clock of the sequence is the one in force (16.13.5); `matched` reads
  // an end point from another clock.
  x_other:      assert property (s_falling.triggered |-> b);
  g_cross:      cover property (s_falling.matched);                                   // covered
  g_same:       assert property (@(posedge clk iff c) s_gated.triggered |-> b);       // true: one clock on both sides
  g_same_bad:   assert property (@(posedge clk iff c) s_gated.triggered |-> a);       // false
  // The rule also holds for what a sequence with a clock of its own reads.
  g_inner:      assert property (@(posedge clk iff s_inner.triggered) b);             // true
  x_mixed:      cover property (@(posedge clk iff s_mixed.triggered) 1'b1);
  x_mixed_off:  assert property (disable iff (s_mixed.triggered) c);
  // A block runs before the end points of its time step are set, and a
  // block that waits for a sequence is a process of a simulation.
  always @(posedge clk) begin
    x_block: assert (!s_ends.triggered);
  end
  always @(s_ends) begin
    x_waits: assert (c);
  end
endmodule
)sv";

const char* kCaseWidths = R"sv(
// The expressions of a case are compared at the width of the widest one,
// signed only when all are (IEEE 1800-2017, 12.5.1). A narrower one is
// evaluated at that width: its operators do not wrap at its own.
module top(input logic clk, input logic rst, input logic a, input logic b,
           input logic signed [2:0] s, input logic signed [3:0] w,
           output logic [2:0] t, output logic r);
  always_ff @(posedge clk) begin
    if (rst) t <= 3'd0;
    else t <= t + 3'd1;
  end

  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);

  w_sum:        assert property (case (a + b) 2'd2: a && b; default: !(a && b); endcase);        // true: 1 + 1 is 2 at two bits
  w_sum_bad:    assert property (case (a + b) 2'd2: !a; default: 1'b1; endcase);                 // false
  w_carry:      assert property (case (t + 3'd1) 4'd8: t == 3'd7; default: t != 3'd7; endcase);  // true: 7 + 1 is 8 at four bits
  w_carry_bad:  assert property (case (t + 3'd1) 4'd8: 1'b0; default: 1'b1; endcase);            // false: at 7
  w_wrap:       assert property (case (t + 3'd1) 4'd0: 1'b0; default: 1'b1; endcase);            // true: no wrap to 0
  w_concat:     assert property (case ({a, b}) 3'd4: 1'b0; default: 1'b1; endcase);              // true
  // All signed: the narrower one is extended by its sign.
  w_signed:     assert property (case (s) w: (w[3] == s[2]) && (w[2] == s[2]); default: 1'b1; endcase); // true
  w_signed_bad: assert property (case (s) w: w[3] == 1'b0; default: 1'b1; endcase);              // false: -1 is -1
  // One unsigned: all are unsigned, and the narrower one is extended by zeros.
  w_mixed:      assert property (case (s) 4'd15: 1'b0; default: 1'b1; endcase);                  // true: s is 7 at most
  w_mixed_bad:  assert property (case (s) 4'd7: 1'b0; default: 1'b1; endcase);                   // false

  // The same for a case statement around an immediate assertion.
  always_ff @(posedge clk) begin
    case (a + b)
      2'd2: begin
        r <= 1'b1;
        i_sum: assert (a && b);                                                                 // true
      end
      default: begin
        r <= 1'b0;
        i_rest: assert (!(a && b));                                                             // true
      end
    endcase
    case (t + 3'd1)
      4'd8: i_carry: assert (t == 3'd7);                                                         // true
      default: i_carry_bad: assert (t != 3'd6);                                                  // false: at 6
    endcase
  end
endmodule
)sv";

class PropertyCheckTests : public ::testing::Test {
 protected:
  void TearDown() override {
    naja::DNL::destroy();
    if (auto* universe = NLUniverse::get()) {
      universe->destroy();
    }
    Tree2BoolExpr::iso2boolExpr_.clear();
    BoolExprCache::destroy();
  }

  // Loads the SystemVerilog text with its assertions kept.
  SNLDesign* load(const std::string& text, bool keepASTLink = true) {
    TearDown();
    const auto* info = ::testing::UnitTest::GetInstance()->current_test_info();
    const auto path = std::filesystem::temp_directory_path() /
                      ("kepler_fpv_" + std::string(info->name()) + "_" +
                       std::to_string(::getpid()) + "_" +
                       std::to_string(counter_++) + ".sv");
    {
      std::ofstream file(path);
      file << text;
    }
    NLUniverse::create();
    auto* db = NLDB::create(NLUniverse::get());
    auto* library = NLLibrary::create(db, NLName("DESIGN"));
    SNLSVConstructor constructor(library);
    SNLSVConstructor::ConstructOptions options;
    options.preserveAssertions = true;
    options.keepASTLink = keepASTLink;
    options.diagnosticsReportPath.reset();
    try {
      constructor.construct(path, options);
    } catch (...) {
      std::filesystem::remove(path);
      throw;
    }
    std::filesystem::remove(path);
    auto* top = SNLUtils::findTop(library);
    EXPECT_NE(top, nullptr);
    db->setTopDesign(top);
    return top;
  }

  // Loads the text and checks its assertions.
  std::map<std::string, Outcome> check(const std::string& text,
                                       const SecResetSpec& reset,
                                       SecEngine engine = SecEngine::Pdr,
                                       std::string* error = nullptr,
                                       size_t maxK = 32) {
    PropertyCheckStrategy strategy(load(text), makeSvaPropertyTranslator(),
                                   Config::SolverType::KISSAT, engine, reset);
    strategy.setWaveforms(waveforms_);
    strategy.setMaxCycles(maxCycles_);
    const auto result = strategy.run(maxK);
    if (error != nullptr) {
      *error = result.error;
    } else {
      EXPECT_TRUE(result.error.empty()) << result.error;
    }
    std::map<std::string, Outcome> outcomes;
    for (const auto& property : result.properties) {
      outcomes[property.name] = {property.status, property.bound, property.detail,
                                 property.waveform, property.testbench,
                                 property.vacuous};
    }
    return outcomes;
  }

  static void expectStatuses(const std::map<std::string, Outcome>& outcomes,
                             const Expected& expected) {
    EXPECT_EQ(expected.size(), outcomes.size());
    for (const auto& [name, status] : expected) {
      const auto found = outcomes.find(name);
      if (found == outcomes.end()) {
        ADD_FAILURE() << "missing property " << name;
        continue;
      }
      EXPECT_STREQ(propertyStatusName(status),
                   propertyStatusName(found->second.status))
          << name << ": " << found->second.detail;
    }
  }

  // Every property named in `refused` is unsupported for the given reason and
  // every one named in `failed` fails; all the others are proved.
  static void expectProvedExcept(const std::map<std::string, Outcome>& outcomes,
                                 const std::map<std::string, std::string>& refused,
                                 const std::set<std::string>& failed = {}) {
    for (const auto& [name, reason] : refused) {
      EXPECT_EQ(1u, outcomes.count(name)) << name;
    }
    for (const auto& name : failed) {
      EXPECT_EQ(1u, outcomes.count(name)) << name;
    }
    for (const auto& [name, outcome] : outcomes) {
      const auto reason = refused.find(name);
      if (reason == refused.end()) {
        EXPECT_STREQ(failed.count(name) != 0 ? "failed" : "proved",
                     propertyStatusName(outcome.status))
            << name << ": " << outcome.detail;
        continue;
      }
      EXPECT_STREQ("unsupported", propertyStatusName(outcome.status)) << name;
      EXPECT_NE(std::string::npos, outcome.detail.find(reason->second))
          << name << ": " << outcome.detail;
    }
  }

  size_t counter_ = 0;
  // Asks every check for the waveforms of its failed assertions.
  bool waveforms_ = false;
  size_t maxCycles_ = 0;
};

TEST_F(PropertyCheckTests, CounterInvariantsImplicationsAndCovers) {
  const auto outcomes = check(kCounter, resetBy("rst", true, 1));
  expectStatuses(outcomes, {{"a_range", kProved},
                            {"a_range_bad", kFailed},
                            {"a_impl", kProved},
                            {"a_next", kProved},
                            {"a_next_bad", kFailed},
                            {"c_limit", kCovered},
                            {"c_never", kUnreachable}});
  // Steps are counted from the first cycle after reset.
  EXPECT_EQ(5u, outcomes.at("a_range_bad").bound);
  EXPECT_EQ(2u, outcomes.at("a_next_bad").bound);
  EXPECT_EQ(5u, outcomes.at("c_limit").bound);
  const auto& trace = outcomes.at("a_range_bad").detail;
  EXPECT_NE(std::string::npos, trace.find("  reset cycle 0:")) << trace;
  EXPECT_NE(std::string::npos, trace.find("  cycle 4: en[0]=1")) << trace;
  // The reset port is driven by the reset sequence and the clock is implicit.
  EXPECT_EQ(std::string::npos, trace.find("rst")) << trace;
  EXPECT_EQ(std::string::npos, trace.find("clk")) << trace;
}

TEST_F(PropertyCheckTests, SequencesWindowsAndSampledValues) {
  expectStatuses(check(kHandshake, resetBy("rst_n", false, 2)),
                 {{"a_seq", kProved},
                  {"a_rep", kProved},
                  {"a_window", kProved},
                  {"a_window_bad", kFailed},
                  {"a_until", kProved},
                  {"a_until_bad", kFailed},
                  {"a_pulse", kProved},
                  {"a_never", kProved},
                  {"a_ante_seq", kProved},
                  {"a_ante_bad", kFailed},
                  {"a_nexttime", kProved},
                  {"a_goto", kProved},
                  {"c_txn", kCovered},
                  {"c_double", kUnreachable},
                  {"a_live", kProved},
                  {"a_rose", kProved}});
}

TEST_F(PropertyCheckTests, OperatorCorners) {
  expectStatuses(check(kSemantics, resetBy("rst", true, 4)),
                 {{"a_truthy", kProved},
                  {"a_truthy_bad", kFailed},
                  {"a_rep4", kProved},
                  {"a_rep5_bad", kFailed},
                  {"a_rep3_bad", kFailed},
                  {"a_ante_rep", kProved},
                  {"a_ante_rep_bad", kFailed},
                  {"a_ante_range", kProved},
                  {"a_ante_range_bad", kFailed},
                  {"a_ante_unb", kProved},
                  {"a_win", kProved},
                  {"a_win_exact", kProved},
                  {"a_win_bad", kFailed},
                  {"a_next3", kProved},
                  {"a_next3_bad", kFailed},
                  {"a_always_bad", kFailed},
                  {"a_always", kProved},
                  {"a_until_with", kProved},
                  {"a_until_with_bad", kFailed},
                  {"a_and", kProved},
                  {"a_and_bad", kFailed},
                  {"a_if", kProved},
                  {"a_if_bad", kFailed},
                  {"a_goto2", kProved},
                  {"a_goto2_bad", kFailed},
                  {"a_never_seq", kProved},
                  {"a_never_bad", kFailed},
                  {"c_seq", kCovered},
                  {"c_seq_bad", kUnreachable},
                  {"c_impl", kUnreachable},
                  {"c_impl_next", kCovered},
                  {"c_impl_range", kCovered},
                  {"a_past3", kProved},
                  {"a_past3_bad", kFailed},
                  {"a_stable", kProved},
                  {"a_changed", kProved},
                  {"a_changed_bad", kFailed},
                  {"a_fell", kProved}});
}

TEST_F(PropertyCheckTests, AssumptionsConstrainEveryTrace) {
  const auto outcomes = check(kAssumptions, resetBy("rst", true, 1));
  expectStatuses(outcomes, {{"m_small", kAssumed},
                            {"m_gap", kAssumed},
                            {"a_acc", kProved},
                            {"a_stable", kProved},
                            {"a_bad", kFailed},
                            {"c_nine", kCovered},
                            {"c_big", kUnreachable}});
  // The failing trace loads 9, the largest value the assumption allows.
  const auto& trace = outcomes.at("a_bad").detail;
  EXPECT_NE(std::string::npos, trace.find("d[0]=1, d[1]=0, d[2]=0, d[3]=1")) << trace;

  // Without the assumptions the same assertions fail.
  std::string unconstrained = kAssumptions;
  for (const char* keyword : {"m_small:  assume", "m_gap:    assume"}) {
    const auto position = unconstrained.find(keyword);
    ASSERT_NE(std::string::npos, position);
    unconstrained.replace(position, std::string(keyword).size(),
                          std::string(keyword).substr(0, 10) + "cover ");
  }
  const auto free = check(unconstrained, resetBy("rst", true, 1));
  EXPECT_EQ(kFailed, free.at("a_acc").status);
  EXPECT_EQ(kFailed, free.at("a_stable").status);
  EXPECT_EQ(kCovered, free.at("c_big").status);
}

TEST_F(PropertyCheckTests, LivenessObligationsAndAssumptions) {
  const auto outcomes = check(kLiveness, resetBy("rst", true, 1));
  expectStatuses(outcomes, {{"l_tick", kProved},
                            {"l_tick_after", kProved},
                            {"l_seq", kProved},
                            {"l_go_bad", kFailed},
                            {"l_both_bad", kFailed},
                            {"m_release", kAssumed},
                            {"l_done", kProved},
                            {"l_idle", kProved},
                            {"l_disable", kProved},
                            {"a_left", kProved},
                            {"a_done_bad", kFailed}});
  // A liveness failure is a trace that ends in a loop where go stays low.
  const auto& loop = outcomes.at("l_go_bad").detail;
  EXPECT_NE(std::string::npos, loop.find("Loop: cycle ")) << loop;
  EXPECT_NE(std::string::npos, loop.find("go[0]=0")) << loop;
  // The variables added for the check are not part of the trace.
  EXPECT_EQ(std::string::npos, loop.find("__kepler")) << loop;
  EXPECT_GE(outcomes.at("l_go_bad").bound, 1u);
  // A liveness assumption says nothing about a finite trace.
  EXPECT_NE(std::string::npos,
            outcomes.at("a_done_bad").detail.find("liveness assumption"));
  EXPECT_EQ(std::string::npos, outcomes.at("a_done_bad").detail.find("Loop:"));

  // Without the assumption the job may be held forever.
  std::string unconstrained = kLiveness;
  const std::string keyword = "m_release:    assume";
  const auto position = unconstrained.find(keyword);
  ASSERT_NE(std::string::npos, position);
  unconstrained.replace(position, keyword.size(), "m_release:    cover ");
  const auto free = check(unconstrained, resetBy("rst", true, 1));
  EXPECT_EQ(kFailed, free.at("l_done").status);
  EXPECT_EQ(kFailed, free.at("l_idle").status);
  EXPECT_NE(std::string::npos, free.at("l_done").detail.find("hold[0]=1"));
  EXPECT_EQ(kProved, free.at("l_disable").status);
  EXPECT_EQ(kProved, free.at("l_tick").status);
  EXPECT_EQ(kCovered, free.at("m_release").status);
}

TEST_F(PropertyCheckTests, LivenessLoopIgnoresUnrelatedRegisters) {
  // The counter takes 2^24 steps to repeat: a loop of the whole design is out
  // of reach, a loop of the lamp is not.
  const auto outcomes =
      check(kLivenessBesideACounter, resetBy("rst", true, 1));
  expectStatuses(outcomes, {{"b_off_bad", kFailed},
                            {"b_late_bad", kFailed},
                            {"b_dimmed", kProved},
                            {"b_count", kProved}});
  EXPECT_LE(outcomes.at("b_off_bad").bound, 4u);
  // This one does read two bits of the counter, so its loop is a multiple of
  // four steps.
  const auto& loop = outcomes.at("b_late_bad").detail;
  const std::regex cycles("Loop: cycle ([0-9]+) repeats cycle ([0-9]+),");
  std::smatch match;
  ASSERT_TRUE(std::regex_search(loop, match, cycles)) << loop;
  EXPECT_EQ(0, (std::stoi(match[1]) - std::stoi(match[2])) % 4) << loop;
}

TEST_F(PropertyCheckTests, InterpolationEngineFindsLivenessFailures) {
  const auto outcomes = check(kLiveness, resetBy("rst", true, 1), SecEngine::Imc);
  EXPECT_EQ(kFailed, outcomes.at("l_go_bad").status);
  EXPECT_EQ(kFailed, outcomes.at("l_both_bad").status);
  EXPECT_NE(std::string::npos, outcomes.at("l_go_bad").detail.find("Loop: cycle "));
  // A true liveness property is proved or left open, never failed.
  for (const char* name :
       {"l_tick", "l_tick_after", "l_seq", "l_done", "l_idle", "l_disable"}) {
    const auto actual = outcomes.at(name).status;
    EXPECT_TRUE(actual == kProved || actual == PropertyStatus::Inconclusive)
        << name << ": " << propertyStatusName(actual);
  }
}

TEST_F(PropertyCheckTests, LivenessFormsOutsideTheSubset) {
  const auto outcomes = check(kLivenessForms, resetBy("rst", true, 1));
  // An assumed obligation that needs a monitor register is read in one
  // property with each liveness claim.
  expectStatuses(outcomes, {{"m_next", kAssumed},
                            {"m_from", kAssumed},
                            {"l_seq", kFailed},
                            {"l_vary", kFailed},
                            {"m_until", kAssumed},
                            {"l_q", kProved},
                            {"l_drop", kProved}});
  // A sequence is an operand; its failure is a loop without a match of it.
  EXPECT_NE(std::string::npos, outcomes.at("l_seq").detail.find("Loop: cycle "));
  // With a choice of matches too.
  EXPECT_NE(std::string::npos, outcomes.at("l_vary").detail.find("Loop: cycle "));
  // The variables added for the reading are not part of the trace.
  EXPECT_EQ(std::string::npos, outcomes.at("l_seq").detail.find("__kepler"));

  // Without the assumptions a may stay for ever.
  std::string unconstrained = kLivenessForms;
  const std::string keyword = "assume property";
  for (auto position = unconstrained.find(keyword); position != std::string::npos;
       position = unconstrained.find(keyword)) {
    unconstrained.replace(position, keyword.size(), "cover property ");
  }
  const auto free = check(unconstrained, resetBy("rst", true, 1));
  EXPECT_EQ(kFailed, free.at("l_drop").status);
  EXPECT_NE(std::string::npos, free.at("l_drop").detail.find("Loop: cycle "));
  EXPECT_EQ(kProved, free.at("l_q").status);
}

TEST_F(PropertyCheckTests, LivenessAssumptionsReadWithEachClaim) {
  const auto outcomes = check(kLivenessTogether, resetBy("rst", true, 1));
  expectStatuses(outcomes, {{"m_pause", kAssumed},
                            {"m_release", kAssumed},
                            {"m_some", kAssumed},
                            {"t_off", kProved},
                            {"t_off_late", kProved},
                            {"t_stop", kProved},
                            {"t_go_bad", kFailed},
                            {"t_stay_bad", kFailed},
                            {"t_late_bad", kFailed},
                            {"c_off", kCovered}});
  for (const char* name : {"t_go_bad", "t_stay_bad", "t_late_bad"}) {
    const auto& detail = outcomes.at(name).detail;
    EXPECT_NE(std::string::npos, detail.find("Loop: cycle ")) << name;
    EXPECT_EQ(std::string::npos, detail.find("__kepler")) << name;
    EXPECT_EQ(std::string::npos, detail.find("Note:")) << name << ": " << detail;
  }

  // An assumption that takes more monitor bits than one attempt is followed
  // with is left out of the liveness check, which says so.
  const auto wide = check(kLivenessTooWide, resetBy("rst", true, 1));
  expectStatuses(wide, {{"m_wide", kAssumed}, {"w_drop", kFailed}});
  EXPECT_NE(std::string::npos,
            wide.at("w_drop").detail.find(
                "1 liveness assumption(s) could not be read together with this property"))
      << wide.at("w_drop").detail;

  // On a clock with a condition, and in a design with several clocks, the
  // other forms are read at the ticks of their clock.
  const auto gated = check(kLivenessGatedAssumption, resetBy("rst", true, 1));
  expectStatuses(gated, {{"m_gated", kAssumed},
                         {"m_gated_plain", kAssumed},
                         {"g_drop_bad", kFailed},
                         {"g_fall", kProved},
                         {"g_fall_bad", kFailed},
                         {"g_rise_bad", kFailed},
                         {"x_late", kUnsupported}});
  for (const char* name : {"g_fall_bad", "g_rise_bad"}) {
    EXPECT_NE(std::string::npos, gated.at(name).detail.find("Loop: cycle ")) << name;
  }
  EXPECT_NE(std::string::npos,
            gated.at("x_late").detail.find("falling edge of a design clock when another clock"));
  // With several clocks a falling edge is a step like any other: a liveness
  // part on it is checked there.
  const auto clocks = check(kLivenessTwoClocks, resetBy("rst", true, 1));
  expectStatuses(clocks, {{"m_two", kAssumed},
                          {"m_plain", kAssumed},
                          {"k_drop", kProved},
                          {"k_fall", kProved},
                          {"k_fall_bad", kFailed},
                          {"k_stay", kUnreachable}});
  EXPECT_NE(std::string::npos, clocks.at("k_fall_bad").detail.find("Loop: cycle "));
  // Each such assumption alone, on its own clock.
  const auto alone = check(kLivenessAssumptionsOnTheirClocks, resetBy("rst", true, 1));
  expectStatuses(alone, {{"m_next", kAssumed},  {"m_gated", kAssumed},
                         {"o_drop", kProved},   {"o_gated", kProved},
                         {"o_fall", kProved},   {"o_bad", kFailed},
                         {"o_stop_bad", kFailed}});
  for (const char* name : {"o_bad", "o_stop_bad"}) {
    const auto& detail = alone.at(name).detail;
    EXPECT_NE(std::string::npos, detail.find("Loop: cycle ")) << name;
    EXPECT_EQ(std::string::npos, detail.find("Note:")) << name << ": " << detail;
  }
}

TEST_F(PropertyCheckTests, StrongAndRangedForms) {
  const auto outcomes = check(kStrongForms, resetBy("rst", true, 1));
  expectStatuses(outcomes, {{"n_strong", kProved},
                            {"n_strong_bad", kFailed},
                            {"w_always", kProved},
                            {"w_always_bad", kFailed},
                            {"w_open", kProved},
                            {"w_open_bad", kFailed},
                            {"w_within", kProved},
                            {"w_within_bad", kFailed},
                            {"m_release", kAssumed},
                            {"l_until", kProved},
                            {"l_until_with", kProved},
                            {"l_until_bad", kFailed},
                            {"l_later", kProved},
                            {"l_later_bad", kFailed},
                            {"q_strong", kProved},
                            {"q_strong_bad", kFailed},
                            {"l_strong", kProved},
                            {"w_seq", kProved},
                            {"w_seq_bad", kFailed},
                            {"l_seq", kProved},
                            {"l_seq_bad", kFailed},
                            {"b_or", kProved},
                            {"b_or_bad", kFailed},
                            {"b_implies", kProved},
                            {"b_implies_bad", kFailed},
                            {"b_case", kProved},
                            {"b_case_bad", kFailed},
                            {"r_goto", kProved},
                            {"r_nonconsec", kProved},
                            {"r_nonconsec_bad", kFailed},
                            {"r_kept", kProved},
                            {"r_kept_bad", kFailed},
                            {"c_kept", PropertyStatus::Covered}});
  // A bounded range fails in a step. So does the safety part of a strong
  // until or of a strong sequence. Only an unmet obligation ends in a loop.
  for (const char* name : {"w_within_bad", "l_until_bad", "q_strong_bad", "w_seq_bad"}) {
    EXPECT_EQ(std::string::npos, outcomes.at(name).detail.find("Loop:")) << name;
  }
  for (const char* name : {"l_later_bad", "l_seq_bad"}) {
    EXPECT_NE(std::string::npos, outcomes.at(name).detail.find("Loop: cycle ")) << name;
  }

  // Without the assumption a hold may last for ever.
  std::string unconstrained = kStrongForms;
  const std::string keyword = "m_release:     assume";
  const auto position = unconstrained.find(keyword);
  ASSERT_NE(std::string::npos, position);
  unconstrained.replace(position, keyword.size(), "m_release:     cover ");
  const auto free = check(unconstrained, resetBy("rst", true, 1));
  for (const char* name : {"l_until", "l_until_with", "l_later", "l_strong", "l_seq"}) {
    EXPECT_EQ(kFailed, free.at(name).status) << name;
    EXPECT_NE(std::string::npos, free.at(name).detail.find("Loop: cycle ")) << name;
    EXPECT_NE(std::string::npos, free.at(name).detail.find("hold[0]=1")) << name;
  }
  for (const char* name : {"w_always", "n_strong", "q_strong", "w_seq", "r_kept"}) {
    EXPECT_EQ(kProved, free.at(name).status) << name;
  }
}

// A failure stands once a step has settled it: a later disabled step does
// not drop the attempt.
TEST_F(PropertyCheckTests, DisableAfterASettledFailure) {
  const auto outcomes = check(kSettledFailure, resetBy("rst", true, 1));
  expectStatuses(outcomes, {{"d_plain", kFailed},
                            {"d_late", kFailed},
                            {"d_sequence", kFailed},
                            {"d_early", kProved},
                            {"d_accept", kFailed},
                            {"d_accepted", kProved}});
  for (const char* name : {"d_plain", "d_late", "d_sequence", "d_accept"}) {
    EXPECT_EQ(1u, outcomes.at(name).bound) << name;
  }
}

// $past with a gating expression reads the last step where the gate held.
TEST_F(PropertyCheckTests, GatedPastValue) {
  const auto outcomes = check(kGatedHistory, resetBy("rst", true, 1));
  expectStatuses(outcomes, {{"h_last", kProved},
                            {"h_older", kProved},
                            {"h_free_bad", kFailed},
                            {"h_plain_bad", kFailed}});
}

TEST_F(PropertyCheckTests, HierarchyBothEdgesAndAnImmediateAssertion) {
  // An assertion without a label is named after its kind and line.
  const std::string text = kHierarchy;
  const auto position = text.find("  assert property");
  ASSERT_NE(std::string::npos, position);
  const auto line = 1 + std::count(text.begin(), text.begin() + position, '\n');
  const auto outcomes = check(kHierarchy, resetBy("rst_ni", false, 1));
  expectStatuses(outcomes, {{"u_x/QFollowsA_A", kProved},
                            {"u_x/Neg_A", kProved},
                            {"u_y/QFollowsA_A", kProved},
                            {"u_y/Neg_A", kProved},
                            {"Imm_A", kProved},
                            {"Both_A", kProved},
                            {"assert_line" + std::to_string(line), kProved}});
}

// Operands are compiled by SystemVerilog's width and sign rules.
TEST_F(PropertyCheckTests, OperandExpressions) {
  const auto outcomes = check(kExpressions, SecResetSpec{});
  expectStatuses(outcomes, {{"x_add", kProved},
                            {"x_add_bad", kFailed},
                            {"x_sub", kProved},
                            {"x_neg", kProved},
                            {"x_unsigned", kProved},
                            {"x_signed", kProved},
                            {"x_signed_bad", kFailed},
                            {"x_zext", kProved},
                            {"x_zext_bad", kFailed},
                            {"x_sext", kProved},
                            {"x_shl", kProved},
                            {"x_shr_var", kProved},
                            {"x_shr_bad", kFailed},
                            {"x_ashr", kProved},
                            {"x_lshr_bad", kFailed},
                            {"x_part", kProved},
                            {"x_indexed", kProved},
                            {"x_bit_var", kProved},
                            {"x_field", kProved},
                            {"x_field_bad", kFailed},
                            {"x_be_bit", kProved},
                            {"x_be_part", kProved},
                            {"x_be_var", kProved},
                            {"x_md", kProved},
                            {"x_md_var", kProved},
                            {"x_md_bad", kFailed},
                            {"x_cond", kProved},
                            {"x_inside", kProved},
                            {"x_inside_mix", kProved},
                            {"x_inside_mix_bad", kFailed},
                            {"x_and_red", kProved},
                            {"x_xor_red", kProved},
                            {"x_repl", kProved},
                            {"x_onehot", kProved},
                            {"x_onehot0", kProved},
                            {"x_countones", kProved},
                            {"x_count_bad", kFailed},
                            {"x_known", kProved},
                            {"x_sampled", kProved},
                            {"x_mul", kProved},
                            {"x_mul_const", kProved},
                            {"x_mul_step", kProved},
                            {"x_mul_bad", kFailed},
                            {"x_mul_signed", kProved},
                            {"x_div", kProved},
                            {"x_div_shift", kProved},
                            {"x_div_signed", kProved},
                            {"x_mod_sign", kProved},
                            {"x_div_neg", kProved},
                            {"x_div_bad", kFailed},
                            {"x_wild", kProved},
                            {"x_wild_ne", kProved},
                            {"x_wild_plain", kProved},
                            {"x_wild_wide", kProved},
                            {"x_wild_bad", kFailed},
                            {"x_inside_wild", kProved},
                            {"x_inside_wild_wide", kProved},
                            {"x_inside_wild_signed", kProved},
                            {"x_part_var", kProved},
                            {"x_part_mul", kProved},
                            {"x_part_down", kProved},
                            {"x_part_var_bad", kFailed},
                            {"x_be_part_var", kProved},
                            {"x_md_part_var", kProved},
                            {"x_case", kProved},
                            {"x_case_open", kProved},
                            {"x_case_bad", kFailed},
                            {"x_case_zext", kProved},
                            {"x_case_sext", kProved},
                            {"x_case_op", kProved},
                            {"x_case_op_bad", kFailed},
                            {"x_div_odd", kProved},
                            {"x_div_odd_ok", kProved},
                            {"x_mod_odd_bad", kFailed},
                            {"x_div_odd_bad", kFailed},
                            {"x_div_odd_signed", kProved},
                            {"x_mod_odd_sign", kProved},
                            {"x_mod_odd_sign_bad", kFailed},
                            {"x_div_high", kProved},
                            {"x_div_var", kFailed},
                            {"x_div_var_ok", kProved},
                            {"x_mod_var_bad", kFailed},
                            {"x_div_zero_bad", kFailed},
                            {"x_div_var_signed", kProved},
                            {"x_mod_var_sign", kProved},
                            {"x_mod_var_sign_bad", kFailed},
                            {"x_mul_wide", kProved},
                            {"x_mul_wide_sum", kProved},
                            {"x_mul_wide_bad", kFailed},
                            {"x_div_wide_odd", kProved},
                            {"x_div_wide", kProved},
                            {"x_div_wide_bad", kFailed},
                            {"x_pow", kProved},
                            {"x_pow3", kProved},
                            {"x_pow_signed", kProved},
                            {"x_pow_bad", kFailed},
                            {"x_pow_var", kProved},
                            {"x_pow_var_shift", kProved},
                            {"x_pow_var_base", kProved},
                            {"x_pow_var_bad", kFailed},
                            {"x_pow_neg_odd", kProved},
                            {"x_pow_neg_odd_bad", kFailed},
                            {"x_pow_neg_odd_signed", kProved},
                            {"x_pow_neg_odd_var", kProved},
                            {"x_pow_neg", kFailed},
                            {"x_pow_neg_ok", kProved},
                            {"x_pow_neg_signed", kProved},
                            {"x_pow_neg_var", kProved},
                            {"x_pow_wide", kProved},
                            {"x_pow_wide_mul", kProved},
                            {"x_index_wide_bad", kFailed}});
}

// The multiplier, the divider and the power of the translator against the
// operators of C++: for every pair of 4-bit operands, and for fixed operands
// of 64 bits. The expected values are written into the file as tables, and
// the operands are signals, so the logic is built and not folded away. C++
// has no power operator: its values are repeated products, and for a
// negative exponent the table of IEEE 1800-2017, 11.4.3. A division is made
// only by a divisor that is never zero, so each divisor has one bit tied to
// 1, at each place in turn.
TEST_F(PropertyCheckTests, ArithmeticAgreesWithCppOperators) {
  // A constant that holds `values`, each at `digits` hexadecimal digits, the
  // first one in the lowest place.
  const auto table = [](const std::vector<uint64_t>& values, int digits) {
    std::string text = std::to_string(values.size() * digits * 4) + "'h";
    for (auto value = values.rbegin(); value != values.rend(); ++value) {
      char buffer[17];
      std::snprintf(buffer, sizeof buffer, "%0*llx", digits,
                    static_cast<unsigned long long>(*value));
      text += buffer;
    }
    return text;
  };
  const auto parameter = [&](const std::string& name,
                             const std::vector<uint64_t>& values, int digits) {
    const size_t bits = values.size() * digits * 4;
    return "  localparam logic [" + std::to_string(bits - 1) + ":0] " + name +
           " = " + table(values, digits) + ";\n";
  };
  // The vector `name` of `width` bits with its bit `bit` tied to 1.
  const auto tied = [](const std::string& name, int bit, int width) {
    std::string text = "{";
    if (bit < width - 1) {
      text += name + "[" + std::to_string(width - 1) + ":" + std::to_string(bit + 1) + "], ";
    }
    text += "1'b1";
    if (bit > 0) {
      text += ", " + name + "[" + std::to_string(bit - 1) + ":0]";
    }
    return text + "}";
  };
  // Every pair of 4-bit operands, unsigned and signed.
  std::vector<uint64_t> uMul, uDiv, uMod, uPow, sMul, sDiv, sMod, sPow;
  // A power with one signed operand only.
  std::vector<uint64_t> uPowSigned, sPowUnsigned;
  for (unsigned a = 0; a < 16; ++a) {
    for (unsigned b = 0; b < 16; ++b) {
      uMul.push_back((a * b) & 15u);
      uDiv.push_back(b != 0 ? a / b : 0);
      uMod.push_back(b != 0 ? a % b : 0);
      unsigned power = 1;
      for (unsigned i = 0; i < b; ++i) {
        power = (power * a) & 15u;
      }
      uPow.push_back(power);
      const int s = a < 8 ? static_cast<int>(a) : static_cast<int>(a) - 16;
      const int t = b < 8 ? static_cast<int>(b) : static_cast<int>(b) - 16;
      sMul.push_back(static_cast<unsigned>(s * t) & 15u);
      sDiv.push_back(t != 0 ? static_cast<unsigned>(s / t) & 15u : 0);
      sMod.push_back(t != 0 ? static_cast<unsigned>(s % t) & 15u : 0);
      int signedPower = 1;
      for (int i = 0; i < t; ++i) {
        signedPower *= s;
      }
      if (t < 0) {
        signedPower = s == 1 ? 1 : s == -1 ? (t % 2 != 0 ? -1 : 1) : 0;
      }
      sPow.push_back(static_cast<unsigned>(signedPower) & 15u);
      unsigned mixed = 1;
      for (int i = 0; i < t; ++i) {
        mixed = (mixed * a) & 15u;
      }
      uPowSigned.push_back(t < 0 ? (a == 1 ? 1 : 0) : mixed);
      long long wide = 1;
      for (unsigned i = 0; i < b; ++i) {
        wide *= s;
      }
      sPowUnsigned.push_back(static_cast<unsigned long long>(wide) & 15u);
    }
  }
  // One wrong entry: the check of a table reads every entry.
  auto uPowWrong = uPow;
  uPowWrong.back() ^= 1;
  auto sDivWrong = sDiv;
  sDivWrong[8 * 16 + 15] ^= 1;  // -8 / -1
  // Divisions by a divisor with one bit tied to 1: the four places together
  // take every divisor but zero. The same for the base of a power whose
  // exponent can be negative.
  std::string tiedChecks;
  for (int bit = 0; bit < 4; ++bit) {
    const std::string n = std::to_string(bit);
    const std::string divisor = tied("b", bit, 4);
    const std::string signedDivisor = "$signed(" + tied("t", bit, 4) + ")";
    const std::string base = tied("a", bit, 4);
    const std::string signedBase = "$signed(" + tied("s", bit, 4) + ")";
    tiedChecks +=
        "  u_div_" + n + ": assert property ({a / " + divisor + "} == U_DIV[{a, " + divisor +
        ", 2'b00} +: 4]);\n"
        "  u_mod_" + n + ": assert property ({a % " + divisor + "} == U_MOD[{a, " + divisor +
        ", 2'b00} +: 4]);\n"
        "  s_div_" + n + ": assert property ({s / " + signedDivisor + "} == S_DIV[{s, " +
        signedDivisor + ", 2'b00} +: 4]);\n"
        "  s_mod_" + n + ": assert property ({s % " + signedDivisor + "} == S_MOD[{s, " +
        signedDivisor + ", 2'b00} +: 4]);\n"
        "  s_pow_" + n + ": assert property ({" + signedBase + " ** t} == S_POW[{" + signedBase +
        ", t, 2'b00} +: 4]);\n"
        "  u_pow_s_" + n + ": assert property ({" + base + " ** t} == U_POW_S[{" + base +
        ", t, 2'b00} +: 4]);\n";
  }
  const std::string small =
      "module top(input logic clk, input logic [3:0] a, input logic [3:0] b,\n"
      "           input logic signed [3:0] s, input logic signed [3:0] t,\n"
      "           output logic q);\n"
      "  always_ff @(posedge clk) q <= a[0];\n"
      "  default clocking cb @(posedge clk); endclocking\n" +
      parameter("U_MUL", uMul, 1) + parameter("U_DIV", uDiv, 1) +
      parameter("U_MOD", uMod, 1) + parameter("U_POW", uPow, 1) +
      parameter("S_MUL", sMul, 1) + parameter("S_DIV", sDiv, 1) +
      parameter("S_MOD", sMod, 1) + parameter("S_POW", sPow, 1) +
      parameter("U_POW_S", uPowSigned, 1) + parameter("S_POW_U", sPowUnsigned, 1) +
      parameter("U_POW_WRONG", uPowWrong, 1) +
      parameter("S_DIV_WRONG", sDivWrong, 1) +
      R"sv(
  // A concatenation keeps each operator at the width and the sign of its
  // own operands.
  u_mul: assert property ({a * b} == U_MUL[{a, b, 2'b00} +: 4]);
  u_pow: assert property ({a ** b} == U_POW[{a, b, 2'b00} +: 4]);
  s_mul: assert property ({s * t} == S_MUL[{s, t, 2'b00} +: 4]);
  s_pow_u: assert property ({s ** b} == S_POW_U[{s, b, 2'b00} +: 4]);
  // Any base, zero too, with a signed exponent that is never negative.
  s_pow_up: assert property ({s ** $signed({1'b0, t[2:0]})} ==
                             S_POW[{s, 1'b0, t[2:0], 2'b00} +: 4]);
  u_pow_s_up: assert property ({a ** $signed({1'b0, t[2:0]})} ==
                               U_POW_S[{a, 1'b0, t[2:0], 2'b00} +: 4]);
  bad_pow:      assert property ({a ** b} == U_POW_WRONG[{a, b, 2'b00} +: 4]);
  bad_div_tied: assert property ({s / $signed({t[3:1], 1'b1})} ==
                                 S_DIV_WRONG[{s, t[3:1], 1'b1, 2'b00} +: 4]);
  // By zero the quotient is unknown, and so is 0 to a negative power (IEEE
  // 1800-2017, 11.4.3): a property that rules these out holds, and one that
  // does not fails there.
  u_div: assert property (b != 4'd0 |-> {a / b} == U_DIV[{a, b, 2'b00} +: 4]);
  u_mod: assert property (b != 4'd0 |-> {a % b} == U_MOD[{a, b, 2'b00} +: 4]);
  s_div: assert property (t != 4'sd0 |-> {s / t} == S_DIV[{s, t, 2'b00} +: 4]);
  s_mod: assert property (t != 4'sd0 |-> {s % t} == S_MOD[{s, t, 2'b00} +: 4]);
  s_pow: assert property (!(s == 4'sd0 && t < 4'sd0) |->
                          {s ** t} == S_POW[{s, t, 2'b00} +: 4]);
  u_pow_s: assert property (!(a == 4'd0 && t < 4'sd0) |->
                            {a ** t} == U_POW_S[{a, t, 2'b00} +: 4]);
  bad_div_zero: assert property ({a / b} == U_DIV[{a, b, 2'b00} +: 4]);
  bad_mod_zero: assert property ({a % b} == U_MOD[{a, b, 2'b00} +: 4]);
  bad_pow_zero: assert property ({s ** t} == S_POW[{s, t, 2'b00} +: 4]);
  bad_div:      assert property (t != 4'sd0 |-> {s / t} == S_DIV_WRONG[{s, t, 2'b00} +: 4]);
)sv" + tiedChecks +
      "endmodule\n";
  auto outcomes = check(small, SecResetSpec{});
  EXPECT_EQ(42u, outcomes.size());
  expectProvedExcept(outcomes, {},
                     {"bad_pow", "bad_div_tied", "bad_div_zero", "bad_mod_zero",
                      "bad_pow_zero", "bad_div"});

  // 64 pairs of 64-bit operands: the corners, then fixed pseudo-random ones
  // with divisors of every length.
  std::vector<uint64_t> x = {0, 1, ~0ull, 1ull << 63, (1ull << 63) - 1, ~0ull,
                             1ull << 63, 12345};
  std::vector<uint64_t> y = {5, ~0ull, ~0ull, ~0ull, 3, 2, 1ull << 63, 1};
  std::mt19937_64 random(1800);
  while (x.size() < 64) {
    x.push_back(random());
    const unsigned length = 1 + static_cast<unsigned>(random() % 64);
    y.push_back((random() >> (64 - length)) | 1);
  }
  std::vector<uint64_t> mul, pow;
  for (size_t i = 0; i < x.size(); ++i) {
    mul.push_back(x[i] * y[i]);
    uint64_t power = 1;
    for (uint64_t e = 0; e < (y[i] & 15); ++e) {
      power *= x[i];
    }
    pow.push_back(power);
  }
  auto mulWrong = mul;
  mulWrong.back() ^= 1ull << 40;
  // The divisors with their bit 0, 1 or 63 tied to 1: together they keep
  // every divisor of the list as it is.
  std::string tables;
  std::string tiedDivisions;
  // And the divisors as they are, under the name ANY: none of them is zero.
  for (const int bit : {-1, 0, 1, 63}) {
    std::vector<uint64_t> div, mod, signedDiv, signedMod;
    for (size_t i = 0; i < x.size(); ++i) {
      const uint64_t divisor = bit < 0 ? y[i] : y[i] | (1ull << bit);
      div.push_back(x[i] / divisor);
      mod.push_back(x[i] % divisor);
      const auto sx = static_cast<int64_t>(x[i]);
      const auto sy = static_cast<int64_t>(divisor);
      // C++ leaves the least value divided by -1 undefined. At 64 bits its
      // quotient is the least value again, with no remainder.
      const bool overflow = sx == INT64_MIN && sy == -1;
      signedDiv.push_back(overflow ? x[i] : static_cast<uint64_t>(sx / sy));
      signedMod.push_back(overflow ? 0 : static_cast<uint64_t>(sx % sy));
    }
    const std::string n = bit < 0 ? "ANY" : std::to_string(bit);
    tables += parameter("DIV_" + n, div, 16) + parameter("MOD_" + n, mod, 16) +
              parameter("S_DIV_" + n, signedDiv, 16) + parameter("S_MOD_" + n, signedMod, 16);
    if (bit < 0) {
      continue;
    }
    const std::string divisor = tied("y", bit, 64);
    const std::string signedDivisor = "$signed(" + divisor + ")";
    tiedDivisions +=
        "  w_div_" + n + ": assert property ({x / " + divisor + "} == DIV_" + n +
        "[{k, 6'd0} +: 64] && {x % " + divisor + "} == MOD_" + n + "[{k, 6'd0} +: 64]);\n"
        "  w_sdiv_" + n + ": assert property ({sx / " + signedDivisor + "} == S_DIV_" + n +
        "[{k, 6'd0} +: 64] && {sx % " + signedDivisor + "} == S_MOD_" + n +
        "[{k, 6'd0} +: 64]);\n";
    if (bit == 0) {
      auto divWrong = div;
      divWrong.back() ^= 1;
      tables += parameter("DIV_WRONG", divWrong, 16);
    }
  }
  const std::string wide =
      "module top(input logic clk, input logic [5:0] k, output logic q);\n"
      "  always_ff @(posedge clk) q <= k[0];\n"
      "  default clocking cb @(posedge clk); endclocking\n" +
      parameter("X", x, 16) + parameter("Y", y, 16) + parameter("MUL", mul, 16) +
      parameter("POW", pow, 16) + parameter("MUL_WRONG", mulWrong, 16) + tables +
      R"sv(
  logic [63:0] x, y;
  logic signed [63:0] sx, sy;
  assign x = X[{k, 6'd0} +: 64];
  assign y = Y[{k, 6'd0} +: 64];
  assign sx = x;
  assign sy = y;
  w_mul:   assert property ({x * y} == MUL[{k, 6'd0} +: 64]);
  w_pow:   assert property ({x ** y[3:0]} == POW[{k, 6'd0} +: 64]);
  bad_mul: assert property ({x * y} == MUL_WRONG[{k, 6'd0} +: 64]);
  bad_div_tied: assert property ({x / {y[63:1], 1'b1}} == DIV_WRONG[{k, 6'd0} +: 64]);
  // The divisor as it is: a signal, which the property does not know to be
  // other than zero.
  w_div:   assert property ({x / y} == DIV_ANY[{k, 6'd0} +: 64] &&
                            {x % y} == MOD_ANY[{k, 6'd0} +: 64]);
  w_sdiv:  assert property ({sx / sy} == S_DIV_ANY[{k, 6'd0} +: 64] &&
                            {sx % sy} == S_MOD_ANY[{k, 6'd0} +: 64]);
  bad_div: assert property ({x / y} == DIV_WRONG[{k, 6'd0} +: 64]);
)sv" + tiedDivisions +
      "endmodule\n";
  outcomes = check(wide, SecResetSpec{});
  EXPECT_EQ(13u, outcomes.size());
  expectProvedExcept(outcomes, {}, {"bad_mul", "bad_div_tied", "bad_div"});
}

// Operands of 128 bits. C++ has no operator that wide: the product of two
// 64-bit values is made from the products of their halves, and a dividend
// is made as quotient * divisor + remainder.
TEST_F(PropertyCheckTests, ArithmeticWiderThan64Bits) {
  std::mt19937_64 random(2017);
  std::string a = "256'h", b = "256'h", r = "256'h", product = "512'h",
              dividend = "512'h";
  const auto word = [](uint64_t value) {
    char buffer[17];
    std::snprintf(buffer, sizeof buffer, "%016llx",
                  static_cast<unsigned long long>(value));
    return std::string(buffer);
  };
  for (int i = 0; i < 4; ++i) {
    // The first pair written lands in the highest place: the widest values.
    const uint64_t x = i == 0 ? ~0ull : random();
    const unsigned length = 2 + static_cast<unsigned>(random() % 63);
    const uint64_t y = i == 0 ? ~0ull : (random() >> (64 - length)) | 1;
    const uint64_t rest = i == 0 ? y - 1 : random() % y;
    // x * y + add, as its high and low halves.
    const auto wide = [&](uint64_t add) {
      const uint64_t x0 = x & 0xffffffffull, x1 = x >> 32;
      const uint64_t y0 = y & 0xffffffffull, y1 = y >> 32;
      const uint64_t middle =
          ((x0 * y0) >> 32) + ((x0 * y1) & 0xffffffffull) + ((x1 * y0) & 0xffffffffull);
      uint64_t low = ((x0 * y0) & 0xffffffffull) | (middle << 32);
      uint64_t high = x1 * y1 + ((x0 * y1) >> 32) + ((x1 * y0) >> 32) + (middle >> 32);
      low += add;
      high += low < add ? 1 : 0;
      return word(high) + word(low);
    };
    a += word(x);
    b += word(y);
    r += word(rest);
    product += wide(0);
    dividend += wide(rest);
  }
  const std::string text =
      "module top(input logic clk, input logic [1:0] k, output logic q);\n"
      "  always_ff @(posedge clk) q <= k[0];\n"
      "  default clocking cb @(posedge clk); endclocking\n"
      "  localparam logic [255:0] A = " + a + ";\n"
      "  localparam logic [255:0] B = " + b + ";\n"
      "  localparam logic [255:0] R = " + r + ";\n"
      "  localparam logic [511:0] PRODUCT = " + product + ";\n"
      "  localparam logic [511:0] DIVIDEND = " + dividend + ";\n" +
      R"sv(
  logic [63:0] x, y, r;
  logic [127:0] n;
  assign x = A[{k, 6'd0} +: 64];
  assign y = B[{k, 6'd0} +: 64];
  assign r = R[{k, 6'd0} +: 64];
  assign n = DIVIDEND[{k, 7'd0} +: 128];
  w_mul:   assert property (({64'd0, x} * {64'd0, y}) == PRODUCT[{k, 7'd0} +: 128]);
  w_div:   assert property ((n / {64'd0, y}) == {64'd0, x} &&
                            (n % {64'd0, y}) == {64'd0, r});
  w_pow:   assert property (({64'd0, x} ** 2) == ({64'd0, x} * {64'd0, x}));
  bad_mul: assert property (({64'd0, x} * {64'd0, y}) != PRODUCT[{k, 7'd0} +: 128] || k != 2'd1);
  bad_div: assert property ((n / {64'd0, y}) != {64'd0, x} || k != 2'd2);
  // More one-bit adders than one operator may take.
  x_large: assert property (({8{n}} / {8{n}}) == 1024'd1);
endmodule
)sv";
  const auto outcomes = check(text, SecResetSpec{});
  EXPECT_EQ(6u, outcomes.size());
  expectProvedExcept(outcomes,
                     {{"x_large", "an arithmetic operator that needs more than 524288 "
                                  "one-bit adders"}},
                     {"bad_mul", "bad_div"});
}

// The first cycle after reset is checked like any other: nothing is assumed
// about it, whatever the registers hold then.
TEST_F(PropertyCheckTests, FirstCycleAfterResetIsChecked) {
  for (const auto engine : {SecEngine::Pdr, SecEngine::KInduction}) {
    const auto first = check(kFirstCycle, resetBy("rst", true, 1), engine);
    expectStatuses(first, {{"a_first_bad", kFailed},
                           {"a_first_ok", kProved},
                           {"a_input_bad", kFailed},
                           {"a_comb_ok", kProved},
                           {"c_first", kCovered},
                           {"c_second", kUnreachable},
                           {"a_second_bad", kFailed}});
    EXPECT_EQ(0u, first.at("a_first_bad").bound);
    EXPECT_EQ(0u, first.at("a_input_bad").bound);
    EXPECT_EQ(1u, first.at("a_second_bad").bound);

    expectStatuses(check(kFirstCycleInput, resetBy("rst", true, 2), engine),
                   {{"a_first_input_bad", kFailed},
                    {"c_first_input", kCovered},
                    {"a_first_input_ok", kProved}});

    // Registers without reset keep what they sampled during the reset window.
    const auto history = check(kFirstCycleHistory, resetBy("rst", true, 2), engine);
    expectStatuses(history, {{"a_q_bad", kFailed},
                             {"a_q_bad2", kFailed},
                             {"c_q_one", kCovered},
                             {"c_q_zero", kCovered},
                             {"a_past_bad", kFailed},
                             {"a_past_ok", kProved},
                             {"a_past2_ok", kProved}});
    const auto& trace = history.at("a_past_bad").detail;
    EXPECT_NE(std::string::npos, trace.find("initial ")) << trace;
  }
}

TEST_F(PropertyCheckTests, StopAtMaxKSaysHowFarTheSearchWent) {
  // A counter that wraps at 7: PDR needs 8 frames to prove that it never
  // reaches 15, and the cover is hit at cycle 7.
  const char* text = R"sv(
module top(input logic clk, input logic rst, output logic [3:0] cnt);
  always_ff @(posedge clk) begin
    if (rst) cnt <= 4'd0;
    else if (cnt == 4'd7) cnt <= 4'd0;
    else cnt <= cnt + 4'd1;
  end
  a_low: assert property (@(posedge clk) disable iff (rst) cnt != 4'd15);
  c_top: cover property (@(posedge clk) disable iff (rst) cnt == 4'd7);
endmodule
)sv";
  const auto reset = resetBy("rst", true, 1);
  for (const SecEngine engine :
       {SecEngine::Pdr, SecEngine::KInduction, SecEngine::Imc}) {
    SCOPED_TRACE(static_cast<int>(engine));
    // Three steps from power-up: the reset cycle, then cycles 0 to 2.
    auto outcomes = check(text, reset, engine, nullptr, 3);
    expectStatuses(outcomes, {{"a_low", PropertyStatus::Inconclusive},
                              {"c_top", PropertyStatus::Inconclusive}});
    EXPECT_EQ("No failure found up to cycle 2. Raise max_k to finish the "
              "proof.",
              outcomes.at("a_low").detail);
    EXPECT_EQ("Not covered up to cycle 2. Raise max_k to finish the search.",
              outcomes.at("c_top").detail);
    // One step short of the hit.
    outcomes = check(text, reset, engine, nullptr, 7);
    EXPECT_EQ("Not covered up to cycle 6. Raise max_k to finish the search.",
              outcomes.at("c_top").detail);
    // Deep enough.
    outcomes = check(text, reset, engine, nullptr, 8);
    expectStatuses(outcomes, {{"a_low", kProved}, {"c_top", kCovered}});
    EXPECT_EQ(7u, outcomes.at("c_top").bound);
  }
  // No step after the reset.
  const auto outcomes = check(text, reset, SecEngine::Pdr, nullptr, 0);
  EXPECT_EQ("No cycle after the reset was checked. Raise max_k to finish the "
            "proof.",
            outcomes.at("a_low").detail);
}

TEST_F(PropertyCheckTests, LimitInCyclesAfterTheReset) {
  // Each assertion fails when the counter is 3. The model has one step per
  // cycle for the first two, and one per clock edge for the others, where
  // the last is read one step late.
  const auto counter = [](const std::string& property) {
    return R"sv(
module top(input logic clk, input logic clk2, input logic rst, input logic a,
           output logic [3:0] n, output logic m);
  always_ff @(posedge clk) if (rst) n <= 4'd0; else n <= n + 4'd1;
  )sv" + property + "\nendmodule\n";
  };
  const std::string other =
      "always_ff @(posedge clk2) if (rst) m <= 1'b0; else m <= !m;\n  ";
  const std::vector<std::string> designs = {
      counter("a_bad: assert property (@(posedge clk) n != 4'd3);"),
      counter("a_bad: assert property (@(negedge clk) n != 4'd3);"),
      counter(other + "a_bad: assert property (@(posedge clk) n != 4'd3);"),
      counter("a_bad: assert property (@(posedge (clk & a)) n != 4'd3);")};
  for (const auto& design : designs) {
    for (const size_t resetCycles : {size_t{1}, size_t{3}}) {
      SCOPED_TRACE(design + std::to_string(resetCycles));
      const auto reset = resetBy("rst", true, resetCycles);
      maxCycles_ = 0;
      const auto shortest = check(design, reset, SecEngine::Bmc).at("a_bad");
      ASSERT_EQ(kFailed, shortest.status);
      const size_t cycle = shortest.bound;
      ASSERT_NE(0u, cycle);
      for (const SecEngine engine :
           {SecEngine::Bmc, SecEngine::KInduction, SecEngine::Imc,
            SecEngine::Pdr}) {
        SCOPED_TRACE(static_cast<int>(engine));
        if (engine == SecEngine::Imc && resetCycles != 1) {
          continue;  // Its proof attempts take 17 s with two clocks.
        }
        // Cycles 0 to `cycle`, whatever the length of the reset.
        maxCycles_ = cycle + 1;
        const auto found = check(design, reset, engine).at("a_bad");
        EXPECT_EQ(kFailed, found.status);
        if (engine == SecEngine::Pdr) {
          continue;  // It may find a longer trace, also beyond the limit.
        }
        EXPECT_EQ(cycle, found.bound);
        maxCycles_ = cycle;
        const auto open = check(design, reset, engine).at("a_bad");
        EXPECT_EQ(PropertyStatus::Inconclusive, open.status);
        EXPECT_EQ("No failure found up to cycle " + std::to_string(cycle - 1) +
                      "." +
                      (engine == SecEngine::Bmc
                           ? ""
                           : " Raise max_cycles to finish the proof."),
                  open.detail);
      }
    }
  }
}

TEST_F(PropertyCheckTests, BoundedSearchFindsFailuresAndProvesNothing) {
  const char* text = R"sv(
module top(input logic clk, input logic rst, input logic a, input logic b,
           output logic [3:0] n);
  always_ff @(posedge clk) begin
    if (rst) n <= 4'd0;
    else if (n != 4'd5) n <= n + 4'd1;
  end
  default clocking cb @(posedge clk); endclocking
  a_true:  assert property (n <= 4'd5);
  a_bad:   assert property (n != 4'd4);
  a_logic: assert property (a || !a);
  c_hit:   cover property (n == 4'd2);
  c_never: cover property (n == 4'd9);
  l_bad:   assert property (s_eventually b);
  l_true:  assert property (s_eventually n == 4'd5);
  // A safety part that has no answer yet and a liveness part that has one.
  l_open:  assert property (n <= 4'd5 and s_eventually (a || !a));
  // The failure is a trace on which n == 5 lasts and b never comes.
  l_both:  assert property (n == 4'd5 |-> n == 4'd5 s_until b);
endmodule
)sv";
  maxCycles_ = 8;
  const auto outcomes =
      check(text, resetBy("rst", true, 2), SecEngine::Bmc);
  expectStatuses(outcomes, {{"a_true", PropertyStatus::Inconclusive},
                            {"a_bad", kFailed},
                            {"a_logic", kProved},
                            {"c_hit", kCovered},
                            {"c_never", PropertyStatus::Inconclusive},
                            {"l_bad", kFailed},
                            {"l_true", PropertyStatus::Inconclusive},
                            {"l_open", PropertyStatus::Inconclusive},
                            {"l_both", kFailed}});
  EXPECT_EQ("No failure found up to cycle 7.", outcomes.at("a_true").detail);
  EXPECT_EQ("Not covered up to cycle 7.", outcomes.at("c_never").detail);
  EXPECT_EQ("No failure found up to cycle 7.", outcomes.at("l_open").detail);
  EXPECT_EQ(outcomes.at("a_true").bound, outcomes.at("l_open").bound);
  EXPECT_EQ(4u, outcomes.at("a_bad").bound);
  EXPECT_EQ(2u, outcomes.at("c_hit").bound);
  EXPECT_NE(std::string::npos, outcomes.at("l_both").detail.find("Loop: "))
      << outcomes.at("l_both").detail;
}

TEST_F(PropertyCheckTests, DepthOfAPropertyReadOneStepLate) {
  // One reset cycle is two steps here, and the check of cycle 5 ends one step
  // after it: the bound of step 8 finds the failure and step 7 does not.
  const char* text = R"sv(
module top(input logic clk, input logic rst, input logic a,
           output logic [3:0] n);
  always_ff @(posedge clk) if (rst) n <= 4'd0; else n <= n + 4'd1;
  a_bad: assert property (@(posedge (clk & a)) n != 4'd3);
endmodule
)sv";
  const auto reset = resetBy("rst", true, 1);
  const auto open = check(text, reset, SecEngine::KInduction, nullptr, 7);
  EXPECT_EQ("No failure found up to cycle 4. Raise max_k to finish the proof.",
            open.at("a_bad").detail);
  const auto found = check(text, reset, SecEngine::KInduction, nullptr, 8);
  EXPECT_EQ(kFailed, found.at("a_bad").status);
  EXPECT_EQ(5u, found.at("a_bad").bound);
}

TEST_F(PropertyCheckTests, VacuityCheckStopsAtItsQueryLimit) {
  // A counter that wraps at 7 and never reaches 15: the assertion is proved,
  // and PDR needs 8 frames to tell that its left side never matches.
  const char* text = R"sv(
module top(input logic clk, input logic rst, output logic [3:0] cnt);
  always_ff @(posedge clk) begin
    if (rst) cnt <= 4'd0;
    else if (cnt == 4'd7) cnt <= 4'd0;
    else cnt <= cnt + 4'd1;
  end
  a_never: assert property (@(posedge clk) disable iff (rst)
                            cnt == 4'd15 |-> cnt[0]);
endmodule
)sv";
  const auto run = [&](std::optional<size_t> queries) {
    PropertyCheckStrategy strategy(load(text), makeSvaPropertyTranslator(),
                                   Config::SolverType::KISSAT, SecEngine::Pdr,
                                   resetBy("rst", true, 1));
    if (queries.has_value()) {
      strategy.setVacuityQueryLimit(*queries);
    }
    const auto result = strategy.run(32);
    EXPECT_TRUE(result.error.empty()) << result.error;
    EXPECT_EQ(1u, result.properties.size());
    return result.properties.empty() ? PropertyResult{} : result.properties[0];
  };
  // Too few queries for the extra check: the proof stays, without the note.
  for (const size_t queries : {1u, 16u}) {
    SCOPED_TRACE(queries);
    const auto stopped = run(queries);
    EXPECT_STREQ(propertyStatusName(kProved),
                 propertyStatusName(stopped.status));
    EXPECT_FALSE(stopped.vacuous);
    EXPECT_EQ(0u, stopped.detail.find("vacuity not decided: "))
        << stopped.detail;
  }
  // The limit that is set without asking, and no limit.
  for (const std::optional<size_t> queries :
       {std::optional<size_t>(), std::optional<size_t>(0)}) {
    const auto decided = run(queries);
    EXPECT_STREQ(propertyStatusName(kProved),
                 propertyStatusName(decided.status));
    EXPECT_TRUE(decided.vacuous);
    EXPECT_EQ("the left side of the implication never matches", decided.detail);
  }
}

TEST_F(PropertyCheckTests, CoverThatIsAlwaysDisabledSaysSo) {
  const char* text = R"sv(
module top(input logic clk, input logic rst_n, output logic [1:0] cnt);
  always_ff @(posedge clk) begin
    if (!rst_n) cnt <= 2'd0;
    else cnt <= cnt + 2'd1;
  end
  c_two: cover property (@(posedge clk) disable iff (!rst_n) cnt == 2'd2);
  c_never: cover property (@(posedge clk) disable iff (!rst_n)
                           cnt == 2'd2 && cnt == 2'd3);
endmodule
)sv";
  // The wrong active value: the reset port stays at 0 after the reset cycle.
  auto outcomes = check(text, resetBy("rst_n", true, 1));
  for (const char* name : {"c_two", "c_never"}) {
    EXPECT_EQ(kUnreachable, outcomes.at(name).status) << name;
    EXPECT_EQ("the cover is always disabled, so nothing was searched",
              outcomes.at(name).detail)
        << name;
  }
  // The right one.
  outcomes = check(text, resetBy("rst_n", false, 1));
  expectStatuses(outcomes, {{"c_two", kCovered}, {"c_never", kUnreachable}});
  EXPECT_EQ("", outcomes.at("c_never").detail);
}

TEST_F(PropertyCheckTests, FileNamesAreSafeAndUnique) {
  const char* text = R"sv(
module leaf(input logic clk, input logic a);
  p: assert property (@(posedge clk) a || !a);
endmodule
module top(input logic clk, input logic a);
  leaf u_a(.clk(clk), .a(a));
  leaf U_a(.clk(clk), .a(a));
  q: assert property (@(posedge clk) a || !a);
endmodule
)sv";
  PropertyCheckStrategy strategy(load(text), makeSvaPropertyTranslator(),
                                 Config::SolverType::KISSAT, SecEngine::Pdr,
                                 SecResetSpec{});
  std::map<std::string, std::string> names;
  for (const auto& property : strategy.run(4).properties) {
    names[property.name] = property.fileName;
  }
  ASSERT_EQ(3u, names.size());
  EXPECT_EQ("q", names.at("q"));
  // A level of the hierarchy becomes `.`; the two names that differ only by
  // case get one file each.
  const std::set<std::string> leaves = {names.at("u_a/p"), names.at("U_a/p")};
  EXPECT_TRUE((leaves == std::set<std::string>{"u_a.p", "U_a.p_"}) ||
              (leaves == std::set<std::string>{"u_a.p_", "U_a.p"}))
      << names.at("u_a/p") << " " << names.at("U_a/p");
}

TEST_F(PropertyCheckTests, WithoutResetEveryRegisterStartsFree) {
  const auto outcomes = check(kCounter, SecResetSpec{});
  // From an arbitrary start the counter may already be above its limit.
  EXPECT_EQ(kFailed, outcomes.at("a_range").status);
  EXPECT_EQ(0u, outcomes.at("a_range").bound);
  EXPECT_EQ(kCovered, outcomes.at("c_never").status);
  EXPECT_EQ(kProved, outcomes.at("a_impl").status);
}

TEST_F(PropertyCheckTests, InterpolationEngineNeverContradicts) {
  const auto outcomes = check(kCounter, resetBy("rst", true, 1), SecEngine::Imc);
  const Expected expected = {{"a_range", kProved},
                             {"a_range_bad", kFailed},
                             {"a_impl", kProved},
                             {"a_next", kProved},
                             {"a_next_bad", kFailed},
                             {"c_limit", kCovered},
                             {"c_never", kUnreachable}};
  for (const auto& [name, status] : expected) {
    const auto actual = outcomes.at(name).status;
    EXPECT_TRUE(actual == status || actual == PropertyStatus::Inconclusive)
        << name << ": " << propertyStatusName(actual);
  }
}

TEST_F(PropertyCheckTests, ReportsDesignLevelProblems) {
  std::string error;
  auto outcomes = check(kCounter, resetBy("no_such_port", true, 1), SecEngine::Pdr, &error);
  EXPECT_TRUE(outcomes.empty());
  EXPECT_NE(std::string::npos, error.find("no_such_port")) << error;

  outcomes = check(kCounter, resetBy("rst", true, 100000), SecEngine::Pdr, &error);
  EXPECT_NE(std::string::npos, error.find("reset window")) << error;

  // A design without properties gives an empty, error-free result.
  outcomes = check("module top(input logic a, output logic b); assign b = a; endmodule",
                   SecResetSpec{}, SecEngine::Pdr, &error);
  EXPECT_TRUE(outcomes.empty());
  EXPECT_TRUE(error.empty()) << error;
}

TEST_F(PropertyCheckTests, MoreOperandFormsAndTheirLimits) {
  const auto outcomes = check(kOperandForms, SecResetSpec{});
  EXPECT_EQ(38u, outcomes.size());
  expectProvedExcept(outcomes, {{"n_far", "number of ticks"},
                                {"n_wide", "unsupported width"},
                                {"n_bare_call", "without an argument"}},
                     {"y_gated_bad", "y_var_part_bad", "y_neg_base_bad",
                      "y_base_wrap_bad", "y_past_clock_bad", "y_own_clock_bad",
                      "y_const_index_bad", "y_const_part_bad", "y_x_index_bad",
                      "y_unknown_bad", "y_unknown_eq_bad"});
}

TEST_F(PropertyCheckTests, ReadsOutsideAVector) {
  const auto outcomes = check(R"sv(
module top(input logic tick, input logic [2:0] j, input logic [31:0] k,
           input logic [3:0] a, input bit [3:0] b, input logic [0:3] u);
  default clocking cb @(posedge tick); endclocking
  o_range:         assume property (k < 4);
  o_kept:          assert property (a[k] == a[k[1:0]]);   // the assumption keeps k inside
  o_two_state:     assert property (j >= 4 |-> !b[j]);    // a bit vector reads 0 outside
  o_four_state_bad: assert property (j >= 4 |-> !a[j]);   // a logic vector reads x
  o_part_edge:     assert property (j == 3 |-> (a[j +: 2] & 2'b01) == {1'b0, a[3]});
  o_part_up:       assert property (j == 1 |-> u[j +: 2] == u[1:2]);
  o_part_up_edge:  assert property (j == 3 |-> (u[j +: 2] & 2'b10) == {u[3], 1'b0});
  o_part_up_bad:   assert property (j == 3 |-> u[j +: 2] == {u[3], 1'b0});
  // A constant index or part select outside a bit vector reads 0 too.
  o_const_two_state:  assert property (!b[5] && b[6:5] == 2'd0);
  o_const_part:       assert property (b[5:2] == {2'b00, b[3:2]} && b[1 -: 4] == {b[1:0], 2'b00});
  // Outside a logic vector it reads x (IEEE 1800-2017, 11.5.1).
  o_const_up:         assert property (u[2:5] == {u[2:3], 2'b00} || u[2:5] != {u[2:3], 2'b00});
  o_const_four_state_bad: assert property (!a[5]);
  o_const_part_bad:   assert property (a[5:2] == {2'b00, a[3:2]});
  o_const_cover:      cover property (a[5] && !a[4]);
endmodule
)sv",
                              SecResetSpec{});
  expectStatuses(outcomes, {{"o_const_two_state", kProved},
                            {"o_const_part", kProved},
                            {"o_const_up", kFailed},
                            {"o_const_four_state_bad", kFailed},
                            {"o_const_part_bad", kFailed},
                            {"o_const_cover", kUnreachable},
                            {"o_range", kAssumed},
                            {"o_kept", kProved},
                            {"o_two_state", kProved},
                            {"o_four_state_bad", kFailed},
                            {"o_part_edge", kProved},
                            {"o_part_up", kProved},
                            {"o_part_up_edge", kProved},
                            {"o_part_up_bad", kFailed}});
}

TEST_F(PropertyCheckTests, TemporalFormsAndClockingEvents) {
  const auto outcomes = check(kTemporalForms, resetBy("rst", true, 1));
  EXPECT_EQ(41u, outcomes.size());
  expectProvedExcept(outcomes, {},
                     {"t_case_bad", "t_nonconsec_bad", "t_any_edge_bad", "t_or_events_bad",
                      "t_wide_clock_bad", "t_gated_bad", "t_iff_strong_bad", "u_follow",
                      "u_follow_n", "u_recursive"});
}

TEST_F(PropertyCheckTests, AbortsOpenRepetitionsUntilAndEndPoints) {
  const auto outcomes = check(kMoreForms, resetBy("rst", true, 1));
  const std::map<std::string, std::string> refused = {
      {"tr_disable", "`triggered` outside the body of the property"},
      // IEEE 1800-2017, 16.13.5: the clock of the sequence is the one in
      // force where `triggered` is read.
      {"tr_falling", "not the one in force where it is read"},
      {"tr_events", "not the one in force where it is read"},
      {"tr_assumed", "liveness assumption"}};
  const std::map<std::string, PropertyStatus> covers = {{"tr_cover", kCovered},
                                                        {"cv_impl", kCovered},
                                                        {"cv_next", kCovered},
                                                        {"cv_never", kUnreachable},
                                                        {"cv_seq", kCovered},
                                                        {"cv_range", kCovered},
                                                        {"cv_range_never", kUnreachable},
                                                        {"cv_prop", kCovered},
                                                        {"cv_prop_never", kUnreachable},
                                                        {"cv_not", kUnreachable},
                                                        {"cv_or", kCovered},
                                                        {"cv_abort", kCovered},
                                                        {"cv_abort_never", kUnreachable},
                                                        {"cv_implies", kCovered},
                                                        {"cv_until", kCovered},
                                                        {"cv_until_with", kCovered},
                                                        {"cv_always", kCovered},
                                                        {"cv_always_never", kUnreachable},
                                                        {"ps_assumed", kAssumed}};
  EXPECT_EQ(86u, outcomes.size());
  for (const auto& [name, outcome] : outcomes) {
    if (const auto reason = refused.find(name); reason != refused.end()) {
      EXPECT_STREQ("unsupported", propertyStatusName(outcome.status)) << name;
      EXPECT_NE(std::string::npos, outcome.detail.find(reason->second))
          << name << ": " << outcome.detail;
    } else if (const auto cover = covers.find(name); cover != covers.end()) {
      EXPECT_STREQ(propertyStatusName(cover->second), propertyStatusName(outcome.status))
          << name << ": " << outcome.detail;
    } else {
      // The name says which assertions fail.
      const bool bad = name.size() > 4 && name.compare(name.size() - 4, 4, "_bad") == 0;
      EXPECT_STREQ(bad ? "failed" : "proved", propertyStatusName(outcome.status))
          << name << ": " << outcome.detail;
    }
  }
  for (const auto& [name, reason] : refused) {
    EXPECT_EQ(1u, outcomes.count(name)) << name;
  }
  for (const auto& [name, status] : covers) {
    EXPECT_EQ(1u, outcomes.count(name)) << name;
  }
  // What never stays is shown by a loop on which it keeps dropping.
  for (const char* name : {"ps_bad", "ps_q_bad", "ab_live_bad", "un_strong_bad"}) {
    EXPECT_NE(std::string::npos, outcomes.at(name).detail.find("Loop: cycle ")) << name;
  }
  // A hit of what holds by lasting for ever is a loop too.
  for (const char* name : {"cv_until", "cv_until_with", "cv_always"}) {
    EXPECT_NE(std::string::npos, outcomes.at(name).detail.find("Loop: cycle ")) << name;
    EXPECT_EQ(std::string::npos, outcomes.at(name).detail.find("__kepler_")) << name;
  }
  // So is what one attempt violates by waiting for ever, and the variables
  // that its monitor leaves free are not printed.
  for (const char* name : {"pl_wait_bad", "ab_reject_live_bad", "rp_not_bad", "pl_mixed_bad",
                           "pl_not_always_bad", "pl_ev_seq_bad"}) {
    EXPECT_NE(std::string::npos, outcomes.at(name).detail.find("Loop: cycle ")) << name;
    EXPECT_EQ(std::string::npos, outcomes.at(name).detail.find("__kepler_")) << name;
  }
}

// What one attempt violates by waiting for ever, in forms that are not
// followed step by step: the failure is a loop, and the refused use keeps
// its reason.
TEST_F(PropertyCheckTests, OneAttemptThatWaitsForEver) {
  const auto outcomes = check(kOneAttempt, resetBy("rst", true, 1));
  const std::map<std::string, std::string> refused = {};
  const std::map<std::string, PropertyStatus> others = {
      {"a_assumed", kAssumed}, {"c_either", kCovered}, {"c_never", kUnreachable}};
  EXPECT_EQ(25u, outcomes.size());
  for (const auto& [name, outcome] : outcomes) {
    if (const auto other = others.find(name); other != others.end()) {
      EXPECT_STREQ(propertyStatusName(other->second), propertyStatusName(outcome.status))
          << name << ": " << outcome.detail;
      continue;
    }
    if (const auto reason = refused.find(name); reason != refused.end()) {
      EXPECT_STREQ("unsupported", propertyStatusName(outcome.status)) << name;
      EXPECT_NE(std::string::npos, outcome.detail.find(reason->second))
          << name << ": " << outcome.detail;
      continue;
    }
    // The name says which assertions fail.
    const bool bad = name.size() > 4 && name.compare(name.size() - 4, 4, "_bad") == 0;
    EXPECT_STREQ(bad ? "failed" : "proved", propertyStatusName(outcome.status))
        << name << ": " << outcome.detail;
    if (bad) {
      EXPECT_NE(std::string::npos, outcome.detail.find("Loop: cycle ")) << name;
      EXPECT_EQ(std::string::npos, outcome.detail.find("__kepler_")) << name;
    }
  }
  for (const auto& [name, reason] : refused) {
    EXPECT_EQ(1u, outcomes.count(name)) << name;
  }
  for (const auto& [name, status] : others) {
    EXPECT_EQ(1u, outcomes.count(name)) << name;
  }
  EXPECT_NE(std::string::npos, outcomes.at("c_either").detail.find("Loop: cycle "));

  // Without the assumption no x need follow a y.
  std::string unconstrained = kOneAttempt;
  const std::string keyword = "a_assumed:       assume";
  const auto position = unconstrained.find(keyword);
  ASSERT_NE(std::string::npos, position);
  unconstrained.replace(position, keyword.size(), "a_assumed:       cover ");
  const auto free = check(unconstrained, resetBy("rst", true, 1));
  EXPECT_EQ(kFailed, free.at("a_disabled").status);
  EXPECT_NE(std::string::npos, free.at("a_disabled").detail.find("Loop: cycle "));
}

// The sequence operators that are followed by the length of a match: on both
// sides of an implication, under `not` and in a cover.
TEST_F(PropertyCheckTests, SequenceOperatorsOnBothSides) {
  const auto outcomes = check(kSequenceOperators, resetBy("rst", true, 1));
  const std::map<std::string, std::string> refused = {
      {"u_long", "is supported when at most 1024 monitor bits follow"}};
  const std::map<std::string, PropertyStatus> covers = {{"c_four", kCovered},
                                                        {"c_never", kUnreachable},
                                                        {"c_again", kCovered}};
  EXPECT_EQ(63u, outcomes.size());
  for (const auto& [name, outcome] : outcomes) {
    if (const auto reason = refused.find(name); reason != refused.end()) {
      EXPECT_STREQ("unsupported", propertyStatusName(outcome.status)) << name;
      EXPECT_NE(std::string::npos, outcome.detail.find(reason->second))
          << name << ": " << outcome.detail;
    } else if (const auto cover = covers.find(name); cover != covers.end()) {
      EXPECT_STREQ(propertyStatusName(cover->second), propertyStatusName(outcome.status))
          << name << ": " << outcome.detail;
    } else {
      // The name says which assertions fail.
      const bool bad = name.size() > 4 && name.compare(name.size() - 4, 4, "_bad") == 0;
      EXPECT_STREQ(bad ? "failed" : "proved", propertyStatusName(outcome.status))
          << name << ": " << outcome.detail;
    }
  }
  for (const auto& [name, reason] : refused) {
    EXPECT_EQ(1u, outcomes.count(name)) << name;
  }
  for (const auto& [name, status] : covers) {
    EXPECT_EQ(1u, outcomes.count(name)) << name;
  }
}

TEST_F(PropertyCheckTests, ClockWithAnIffCondition) {
  const auto outcomes = check(kGatedClock, resetBy("rst", true, 1));
  expectStatuses(outcomes, {{"m_en", kAssumed},
                            {"ck_step", kProved},
                            {"ck_step_bad", kFailed},
                            {"ck_past", kProved},
                            {"ck_past_bad", kFailed},
                            {"ck_seq", kProved},
                            {"ck_window", kProved},
                            {"ck_window_bad", kFailed},
                            {"ck_cover", kCovered},
                            {"ck_cover_never", kUnreachable},
                            {"ck_end", kProved},
                            {"ck_end_bad", kFailed},
                            {"ck_live", kProved},
                            {"ck_live_bad", kFailed},
                            {"ck_until", kProved},
                            {"ck_sync_abort", kProved},
                            {"ck_strong", kProved},
                            {"ck_strong_bad", kFailed},
                            {"ck_always", kProved},
                            {"ck_always_bad", kFailed},
                            {"ck_seq_strong", kProved},
                            {"ck_seq_strong_bad", kFailed},
                            {"ck_within", kProved},
                            {"ck_within_bad", kFailed},
                            {"ck_stays_bad", kFailed},
                            {"ck_not", kProved},
                            {"ck_not_bad", kFailed},
                            {"ck_abort", kProved},
                            {"ck_abort_bad", kFailed},
                            {"ck_reject_bad", kFailed},
                            {"ck_past_gate", kUnsupported},
                            {"ck_past_off", kUnsupported},
                            {"ck_plain", kProved}});
  const std::map<std::string, std::string> reasons = {
      {"ck_past_gate", "a past value without a clocking event of its own"},
      {"ck_past_off", "a past value without a clocking event of its own"}};
  for (const auto& [name, reason] : reasons) {
    EXPECT_NE(std::string::npos, outcomes.at(name).detail.find(reason))
        << name << ": " << outcomes.at(name).detail;
  }
  // Without ticks nothing awaited at a tick comes.
  EXPECT_NE(std::string::npos, outcomes.at("ck_live_bad").detail.find("Loop: cycle "));
}

// A strong form waits for ticks: when they stop it fails with a loop.
TEST_F(PropertyCheckTests, StrongFormsOnAClockThatMayStop) {
  const auto outcomes = check(kStrongFormsOnAGatedClock, resetBy("rst", true, 1));
  expectProvedExcept(outcomes, {},
                     {"s_next_bad", "s_next2_bad", "s_always_bad", "s_ev_open_bad",
                      "strong_bad", "not_bad", "stays_bad"});
  for (const char* name : {"s_next_bad", "not_bad", "stays_bad"}) {
    EXPECT_NE(std::string::npos, outcomes.at(name).detail.find("Loop: cycle ")) << name;
  }
}

TEST_F(PropertyCheckTests, ClockOfAPropertyAndTwoClockDomains) {
  expectProvedExcept(check(kStateless, SecResetSpec{}),
                     {{"k_none", "no clocking event"}});
  // With two clocks an assertion of a block without a clock is read in every
  // step of the model, where any clock may change.
  expectProvedExcept(check(kTwoClocks, SecResetSpec{}), {});
}

TEST_F(PropertyCheckTests, ClocksThatPropertiesNameOrTheDesignReadsAsData) {
  // The two clocks run apart, and so do the registers.
  expectProvedExcept(check(kTickTock, SecResetSpec{}), {}, {"on_tick", "on_tock"});
  expectProvedExcept(check(kTickEdges, SecResetSpec{}), {});
  expectProvedExcept(check(kTockAsData, SecResetSpec{}), {}, {"on_tick"});
  expectProvedExcept(check(kTickAsData, SecResetSpec{}), {});
  expectProvedExcept(check(kHalvedTick, SecResetSpec{}), {}, {"on_tick"});
  expectProvedExcept(check(kGatedTick, SecResetSpec{}), {});
}

// With several clocks a step of the model is an instant where any clock may
// change.
TEST_F(PropertyCheckTests, TwoClockDomains) {
  const auto outcomes = check(kTwoClockDomains, resetBy("rst", true, 2));
  expectProvedExcept(outcomes, {},
                     {"a_sees_b_bad", "b_now_bad", "a_catches_bad", "b_stays_bad"});
  EXPECT_NE(std::string::npos, outcomes.at("b_now_bad").detail.find("With several clocks"));
  EXPECT_NE(std::string::npos, outcomes.at("a_catches_bad").detail.find("Loop: cycle "));
}

// A memory next to a register on another clock.
TEST_F(PropertyCheckTests, MemoryInADesignWithTwoClocks) {
  expectProvedExcept(check(kWordsAndTwoClocks, resetBy("rst", true, 2)), {});
}

// A memory is state on the clock that writes it: a property on another clock
// sees each write at its next tick.
TEST_F(PropertyCheckTests, MemoryWrittenOnAnotherClockThanTheProperty) {
  expectProvedExcept(check(kWordsOnAnotherClock, resetBy("rst", true, 2)), {},
                     {"w_seen"});
  expectProvedExcept(check(kWordsWithResetOnAnotherClock, resetBy("rst", true, 2)),
                     {}, {"w_seen"});
  expectProvedExcept(check(kWordsAlone, SecResetSpec{}), {}, {"w_other"});
  expectProvedExcept(check(kWordsOnAHalvedClock, resetBy("rst", true, 2)), {},
                     {"w_now"});
}

// A register that takes the read data of a memory is a register: its value is
// the word of the cycle before, under its enable and its clear, and a write at
// the address it reads passes the written data or leaves it, as the design
// says.
TEST_F(PropertyCheckTests, MemoryReadIntoARegister) {
  expectProvedExcept(check(kWordsReadIntoARegister, SecResetSpec{}), {}, {"l_now"});
  expectProvedExcept(check(kWordsReadWithTheWrite, SecResetSpec{}), {}, {"f_word"});
}

TEST_F(PropertyCheckTests, AsynchronousResetAndADividedClock) {
  expectProvedExcept(check(kAsyncResetAndDividedClock, SecResetSpec{}), {},
                     {"r_late_bad", "d_always_bad"});
}

TEST_F(PropertyCheckTests, PropertiesWithPartsOnTwoClocks) {
  const auto outcomes = check(kMultiClockedProperties, resetBy("rst", true, 2));
  expectStatuses(outcomes, {{"p_next_ok", kProved},     {"p_next_bad", kFailed},
                            {"p_seq_ok", kProved},      {"p_seq_bad", kFailed},
                            {"p_past_ok", kProved},     {"p_past_bad", kFailed},
                            {"p_rose_ok", kProved},     {"p_rose_bad", kFailed},
                            {"p_matched_ok", kProved},  {"p_matched_bad", kFailed},
                            {"n_trig", kUnsupported},   {"p_and_ok", kProved},
                            {"p_nexttime_ok", kProved}, {"p_twice_ok", kProved},
                            {"c_cross", kCovered}});
  ASSERT_EQ(1u, outcomes.count("n_trig"));
  EXPECT_NE(std::string::npos,
            outcomes.at("n_trig").detail.find("`matched` reads an end point from another clock"))
      << outcomes.at("n_trig").detail;
}

TEST_F(PropertyCheckTests, PropertiesAcrossClocksFollowedAsAWhole) {
  const auto outcomes = check(kPropertiesAcrossClocks, resetBy("rst", true, 2));
  expectStatuses(outcomes, {{"p_choice_ok", kProved},  {"p_choice_bad", kFailed},
                            {"p_after_ok", kProved},   {"p_after_bad", kFailed},
                            {"p_until_ok", kProved},   {"p_until_bad", kFailed},
                            {"p_not_ok", kProved},     {"p_not_bad", kFailed},
                            {"p_follow_ok", kProved},  {"p_follow_bad", kFailed},
                            {"p_some_ok", kProved},    {"p_some_bad", kFailed},
                            {"p_strong_ok", kProved},  {"p_strong_bad", kFailed},
                            {"p_implies_ok", kProved}, {"p_implies_bad", kFailed},
                            {"p_iff_ok", kProved},     {"p_iff_bad", kFailed},
                            {"c_not", kCovered},       {"c_never", kUnreachable},
                            {"n_implies_two", kUnsupported},
                            {"n_implies_c2", kFailed},
                            {"n_iff_c2", kProved},
                            {"n_iff_c2_t", kFailed},
                            {"n_cover_c2", kCovered},
                            {"n_cover_c2_any", kUnreachable}});
  // A strong part across a change of clock fails on a trace without an end.
  for (const char* name : {"p_until_bad", "p_some_bad", "p_strong_bad"}) {
    ASSERT_EQ(1u, outcomes.count(name)) << name;
    EXPECT_NE(std::string::npos, outcomes.at(name).detail.find("Loop: cycle "))
        << name << ": " << outcomes.at(name).detail;
  }
  ASSERT_EQ(1u, outcomes.count("n_implies_two"));
  EXPECT_NE(std::string::npos,
            outcomes.at("n_implies_two")
                .detail.find("the standard asks that a property begins on one clock only "
                             "(IEEE 1800-2017, 16.16)"))
      << outcomes.at("n_implies_two").detail;
}

// The wait for the first tick of a clock that may stop is owed by a strong
// part: the failure is a loop where that clock has stopped.
TEST_F(PropertyCheckTests, PartsThatWaitForTheFirstTickOfAGatedClock) {
  const auto outcomes = check(kFirstTickOfAGatedClock, resetBy("rst", true, 2));
  expectStatuses(outcomes, {{"w_strong_bad", kFailed},  {"w_some_bad", kFailed},
                            {"w_not_bad", kFailed},     {"w_until_bad", kFailed},
                            {"w_weak_ok", kProved},     {"w_weak_some_ok", kProved},
                            {"w_next_ok", kProved}});
  for (const char* name : {"w_strong_bad", "w_some_bad", "w_not_bad", "w_until_bad"}) {
    EXPECT_NE(std::string::npos, outcomes.at(name).detail.find("Loop: cycle "))
        << name << ": " << outcomes.at(name).detail;
  }
}

TEST_F(PropertyCheckTests, GlobalClockingAndClockingBlocks) {
  expectProvedExcept(check(kGlobalClocking, resetBy("rst", true, 2)), {},
                     {"g_past_bad", "g_fell_bad", "g_event_bad", "g_other_bad"});
}

// A property on a clock that is not one of the model reads every value one
// step late, and sees the edges of that clock between the two.
TEST_F(PropertyCheckTests, ClocksOfOtherForms) {
  const auto outcomes = check(kClocksOfOtherForms, SecResetSpec{});
  expectStatuses(outcomes, {{"e_half_ok", kProved},  {"e_half_bad", kFailed},
                            {"e_gated_ok", kProved}, {"e_gated_bad", kFailed},
                            {"e_any_ok", kProved},   {"e_any_bad", kFailed},
                            {"e_list_ok", kProved},  {"e_list_bad", kFailed},
                            {"e_vec_ok", kProved},   {"e_vec_bad", kFailed},
                            {"c_half", kCovered}});
  EXPECT_NE(std::string::npos, outcomes.at("e_gated_bad").detail.find("one step late"));
  EXPECT_EQ(std::string::npos, outcomes.at("e_any_bad").detail.find("one step late"));
}

// An assumption read one step late: every property is then read one step
// late.
TEST_F(PropertyCheckTests, AssumptionOnADividedClock) {
  expectStatuses(check(kAssumedOnADividedClock, resetBy("rst", true, 1)),
                 {{"m_half", kAssumed}, {"a_ok", kProved}, {"a_bad", kFailed},
                  {"c_ok", kCovered}, {"c_never", kUnreachable}});
}

TEST_F(PropertyCheckTests, ValuesOfTheNextTickOfTheGlobalClock) {
  const auto outcomes = check(kFutureValues, resetBy("rst", true, 1));
  expectStatuses(outcomes, {{"f_next_ok", kProved},     {"f_next_bad", kFailed},
                            {"f_shift_ok", kProved},    {"f_rising_ok", kProved},
                            {"f_rising_bad", kFailed},  {"f_steady_ok", kProved},
                            {"f_changing_ok", kProved}, {"f_falling_bad", kFailed},
                            {"f_seq_ok", kProved},      {"f_cover", kCovered},
                            {"f_event_ok", kProved},    {"f_other_clock", kUnsupported}});
  EXPECT_NE(std::string::npos,
            outcomes.at("f_other_clock").detail.find("Annex F.3.1"));
  // The failure is in the cycle where q rises, read one step later.
  EXPECT_EQ(1u, outcomes.at("f_falling_bad").bound);
  expectStatuses(check(kFutureAssumption, resetBy("rst", true, 1)),
                 {{"m_steady", kAssumed}, {"a_ok", kProved}, {"a_bad", kFailed},
                  {"c_change", kUnreachable}});
}

// A value of the next tick is one of the step where the verdict comes: an
// assumption on it holds there. The clock of the property may have a
// condition; the uses that the standard forbids are refused.
TEST_F(PropertyCheckTests, NextTickValuesOnAConditionedClock) {
  for (const SecEngine engine : {SecEngine::Pdr, SecEngine::KInduction}) {
    const auto outcomes =
        check(kFutureValuesOnAConditionedClock, resetBy("rst", true, 1), engine);
    expectStatuses(outcomes,
                   {{"m_low", kAssumed},        {"f_low_ok", kProved},
                    {"f_low", kUnreachable},    {"f_go_ok", kProved},
                    {"f_go_bad", kFailed},      {"f_go_cover", kCovered},
                    {"f_past_ok", kProved},     {"f_past_bad", kFailed},
                    {"f_end_ok", kProved},      {"f_end_bad", kFailed},
                    {"f_match", kUnsupported},  {"f_disable", kUnsupported}});
    EXPECT_NE(std::string::npos,
              outcomes.at("f_match").detail.find("the match of a sequence"));
    EXPECT_NE(std::string::npos,
              outcomes.at("f_disable").detail.find("in a disable condition"));
  }
}

TEST_F(PropertyCheckTests, NextTickValuesOnAFallingGlobalClock) {
  for (const SecEngine engine : {SecEngine::Pdr, SecEngine::KInduction}) {
    const auto outcomes =
        check(kFutureValuesOnTheFallingEdge, resetBy("rst", true, 1), engine);
    expectStatuses(outcomes,
                   {{"f_next_ok", kProved},   {"f_next_bad", kFailed},
                    {"f_rising_ok", kProved}, {"f_go_ok", kProved},
                    {"f_go_bad", kFailed},    {"f_cover", kCovered},
                    {"f_never", kUnreachable}, {"f_rising", kUnsupported}});
    EXPECT_NE(std::string::npos,
              outcomes.at("f_rising").detail.find("Annex F.3.1"));
  }
}

// The property is read at the ticks of the global clock, one tick late.
TEST_F(PropertyCheckTests, NextTickValuesOnAGatedGlobalClock) {
  for (const SecEngine engine : {SecEngine::Pdr, SecEngine::KInduction}) {
    const auto outcomes =
        check(kFutureValuesOnAGatedGlobalClock, resetBy("rst", true, 1), engine);
    expectStatuses(outcomes,
                   {{"g_next_ok", kProved},     {"g_next_bad", kFailed},
                    {"g_change_ok", kProved},   {"g_part_ok", kProved},
                    {"g_past_ok", kProved},     {"g_other_bad", kFailed},
                    {"g_cover", kCovered},      {"g_never", kUnreachable},
                    {"g_every", kUnsupported},  {"m_steady", kUnsupported},
                    {"g_live", kUnsupported}});
    EXPECT_NE(std::string::npos,
              outcomes.at("g_every").detail.find("Annex F.3.1"));
    EXPECT_NE(std::string::npos,
              outcomes.at("m_steady").detail.find("a global clock that may stop"));
    EXPECT_NE(std::string::npos,
              outcomes.at("g_live").detail.find("a global clock that may stop"));
    // The cycle reported is the one of the tick where the value is known.
    EXPECT_NE(std::string::npos,
              outcomes.at("g_next_bad").detail.find("where the value is known"));
    expectStatuses(check(kFutureValuesOnAGatedFallingClock,
                         resetBy("rst", true, 1), engine),
                   {{"g_next_ok", kProved},   {"g_next_bad", kFailed},
                    {"g_other_bad", kFailed}, {"g_cover", kCovered},
                    {"g_never", kUnreachable}});
  }
}

TEST_F(PropertyCheckTests, NextTickValuesWithSeveralClocks) {
  for (const SecEngine engine : {SecEngine::Pdr, SecEngine::KInduction}) {
    const auto outcomes =
        check(kFutureValuesWithTwoClocks, resetBy("rst", true, 1), engine);
    expectStatuses(outcomes,
                   {{"t_next_ok", kProved},   {"t_next_bad", kFailed},
                    {"t_rising_ok", kProved}, {"t_seq_ok", kProved},
                    {"t_seq_bad", kFailed},   {"t_past_ok", kProved},
                    {"t_go_ok", kProved},     {"t_cover", kCovered},
                    {"t_never", kUnreachable}, {"t_other", kUnsupported},
                    {"t_mixed", kUnsupported}, {"t_end", kUnsupported},
                    {"t_end_ok", kProved},    {"t_end_bad", kFailed},
                    {"t_inner_ok", kProved},  {"t_inner_bad", kFailed},
                    {"t_ends_ok", kProved},
                    {"t_live_bad", kFailed}});
    for (const char* refused : {"t_other", "t_mixed", "t_end"}) {
      EXPECT_NE(std::string::npos,
                outcomes.at(refused).detail.find("Annex F.3.1"));
    }
    expectStatuses(check(kFutureValuesOnEveryEdge, resetBy("rst", true, 1), engine),
                   {{"e_rise_ok", kProved},   {"e_rise_bad", kFailed},
                    {"e_two_ok", kProved},    {"e_fall_ok", kProved},
                    {"e_fall_bad", kFailed},  {"e_edge_ok", kProved},
                    {"e_edge_bad", kFailed},  {"e_every_bad", kFailed},
                    {"e_both", kCovered},     {"e_still", kUnreachable},
                    {"e_twice", kUnreachable}, {"e_period", kCovered}});
  }
}

TEST_F(PropertyCheckTests, PropertiesOnTheFallingClockEdge) {
  waveforms_ = true;
  const auto outcomes = check(kFallingEdge, resetBy("rst", true, 1));
  expectStatuses(outcomes, {{"r_follow", kProved},
                            {"f_now", kProved},
                            {"f_past", kProved},
                            {"f_seq", kProved},
                            {"f_cover", kCovered},
                            {"f_follow_bad", kFailed},
                            {"f_live", kProved},
                            {"f_live_bad", kFailed},
                            {"f_stay", kUnreachable},
                            {"f_stay_low", kCovered}});
  // Its failure is a loop, and so is the hit of what lasts for ever.
  for (const char* name : {"f_live_bad", "f_stay_low"}) {
    EXPECT_NE(std::string::npos, outcomes.at(name).detail.find("Loop: cycle ")) << name;
  }

  // The trace of a failure on that edge says how to read it, and its replay
  // changes the inputs after the falling edge and runs past the last one.
  const auto& failure = outcomes.at("f_follow_bad");
  ASSERT_EQ(0u, failure.bound);
  const std::string note =
      "The property is sampled on the falling clock edge that ends a clock "
      "period: a register that the rising edge updates is read with its value "
      "of the next period.\n";
  EXPECT_NE(std::string::npos, failure.waveform.find("  " + note)) << failure.waveform;
  const auto& replay = failure.testbench;
  EXPECT_NE(std::string::npos, replay.find("// " + note)) << replay;
  EXPECT_NE(std::string::npos, replay.find("    // Step 1.\n    #10;\n    rst = 1'b0;\n"))
      << replay;
  EXPECT_NE(std::string::npos, replay.find("    #3;\n    if (dut.q !== 1'b")) << replay;
  EXPECT_NE(std::string::npos, replay.find("    #7;\n    $finish;\n")) << replay;
  // In cycle 0 d is 1 and both registers are 0: the rising edge at 15 ns
  // gives q the 1, and the falling edge after it still finds n at 0.
  const Dump dump = readVcd(failure.waveform);
  EXPECT_EQ("1", dump.before("top.d", 15));
  EXPECT_EQ("0", dump.before("top.q", 15));
  EXPECT_EQ("0", dump.before("top.n", 15));
  waveforms_ = false;

  // A design with all its state on the falling edge.
  expectProvedExcept(check(kAllFalling, resetBy("rst", true, 1)), {}, {"n_step_bad"});

  // Next to a latch.
  expectProvedExcept(check(kLatchBesideARegister, SecResetSpec{}), {});
  expectProvedExcept(check(kLatchAlone, SecResetSpec{}), {});
}

TEST_F(PropertyCheckTests, LatchOpenedByAnInputWithoutAnEdge) {
  expectProvedExcept(check(kLatchByLevel, SecResetSpec{}), {},
                     {"open_bad", "late_bad"});
  expectProvedExcept(check(kLatchClocksTheProperty, SecResetSpec{}), {});
  // Not true of the design: clk may rise while clk2 is high.
  expectProvedExcept(check(kLatchOnAnotherClock, SecResetSpec{}), {}, {"c_open"});
}

TEST_F(PropertyCheckTests, VacuityOfProvedImplications) {
  const auto reset = resetBy("rst", true, 1);
  const auto outcomes = check(kVacuity, reset);
  expectStatuses(outcomes, {{"v_live", kProved},
                            {"v_never", kProved},
                            {"v_seq", kProved},
                            {"v_const", kProved},
                            {"v_bad", kFailed},
                            {"v_plain", kProved},
                            {"m_near", kAssumed},
                            {"v_assumed", kProved},
                            {"v_wait", kProved},
                            {"v_wait_live", kProved},
                            {"v_gate", kProved},
                            {"v_gate_live", kProved},
                            {"m_never", kAssumed},
                            {"v_off", kProved},
                            {"v_off_left", kProved},
                            {"v_off_wait", kProved},
                            {"v_part", kProved},
                            {"v_in", kProved},
                            {"v_in_live", kProved},
                            {"v_both", kProved},
                            {"v_both_live", kProved},
                            {"v_if", kProved},
                            {"v_if_live", kProved},
                            {"v_range", kProved},
                            {"v_next", kProved},
                            {"v_always", kProved},
                            {"v_until", kProved},
                            {"v_until_live", kProved},
                            {"v_abort", kProved},
                            {"v_abort_live", kProved},
                            {"v_open", kProved}});
  // Proved for the one reason that the left side never matches.
  for (const char* name : {"v_never", "v_seq", "v_const", "v_assumed", "v_wait", "v_gate"}) {
    EXPECT_EQ(std::optional<bool>(true), outcomes.at(name).vacuous) << name;
    EXPECT_EQ("the left side of the implication never matches", outcomes.at(name).detail)
        << name;
  }
  // Proved for the one reason that the property is disabled in every step.
  for (const char* name : {"v_off", "v_off_left", "v_off_wait"}) {
    EXPECT_EQ(std::optional<bool>(true), outcomes.at(name).vacuous) << name;
    EXPECT_EQ("the property is always disabled, so nothing was checked",
              outcomes.at(name).detail)
        << name;
  }
  // Proved for the one reason that a condition inside is never met.
  for (const char* name :
       {"v_in", "v_both", "v_if", "v_range", "v_next", "v_always", "v_until", "v_abort"}) {
    EXPECT_EQ(std::optional<bool>(true), outcomes.at(name).vacuous) << name;
    EXPECT_EQ("no attempt meets the conditions inside the property (left sides of "
              "implications, `if` conditions)",
              outcomes.at(name).detail)
        << name;
  }
  // Proved, and the left side matches.
  for (const char* name : {"v_live", "v_wait_live", "v_gate_live", "v_in_live", "v_both_live",
                           "v_if_live", "v_until_live", "v_abort_live"}) {
    EXPECT_EQ(std::optional<bool>(false), outcomes.at(name).vacuous) << name;
  }
  // Nothing to tell: not an implication, not proved, or not an assertion.
  for (const char* name : {"v_plain", "v_part", "v_bad", "m_near", "m_never", "v_open"}) {
    EXPECT_FALSE(outcomes.at(name).vacuous.has_value()) << name;
  }

  // A proof by induction that is too short to tell whether the left side
  // matches leaves the property proved, and says so.
  const auto open = check(kDeepTrigger, reset, SecEngine::KInduction, nullptr, 3);
  EXPECT_EQ(kProved, open.at("d_deep").status);
  EXPECT_FALSE(open.at("d_deep").vacuous.has_value());
  EXPECT_EQ(0u, open.at("d_deep").detail.find("vacuity not decided: "))
      << open.at("d_deep").detail;
  // The same for a property that is enabled in the sixth step only.
  EXPECT_EQ(kProved, open.at("d_late").status);
  EXPECT_FALSE(open.at("d_late").vacuous.has_value());
  EXPECT_EQ(0u, open.at("d_late").detail.find("vacuity not decided: "))
      << open.at("d_late").detail;
  const auto decided = check(kDeepTrigger, reset);
  EXPECT_EQ(std::optional<bool>(false), decided.at("d_deep").vacuous);
  EXPECT_FALSE(decided.at("d_late").vacuous.has_value());
  EXPECT_EQ("", decided.at("d_late").detail);
}

TEST_F(PropertyCheckTests, ImmediateAssertionsInProceduralBlocks) {
  // An assertion without a label of its own is named after its kind and
  // line: of the macro that writes it, or of the statement.
  const std::string text = kImmediate;
  const auto lineOf = [&](const std::string& part) {
    const auto position = text.find(part);
    EXPECT_NE(std::string::npos, position) << part;
    return std::to_string(1 + std::count(text.begin(), text.begin() + position, '\n'));
  };
  const std::string twice = "assert_line" + lineOf("`define TWICE");
  const std::string holds = "assert_line" + lineOf("`define HOLDS");
  // The second of two assertions with one label loses the label.
  const std::string secondTwin = "assert_line" + lineOf("    twin: assert (left");
  const std::string bare = "assert_line" + lineOf("  always_comb assert");
  const auto reset = resetBy("rst", true, 1);
  const auto outcomes = check(kImmediate, reset);
  expectStatuses(outcomes, {{"u_low/lo_ok", kProved},
                            {"i_ff", kProved},
                            {"i_ff_bad", kFailed},
                            {"i_ff_assume", kAssumed},
                            {"i_ff_cover", kCovered},
                            {"i_async", kProved},
                            {"i_async_bad", kFailed},
                            {"i_path", kProved},
                            {"i_comb", kProved},
                            {"i_comb_bad", kFailed},
                            {"i_then", kProved},
                            {"i_else_bad", kFailed},
                            {"i_item", kProved},
                            {"i_item_bad", kFailed},
                            {"i_dead", kProved},
                            {"i_default", kProved},
                            {"i_hit", kCovered},
                            {"i_miss", kUnreachable},
                            {"i_deferred", kProved},
                            {"i_final", kProved},
                            {twice, kProved},
                            {twice + "_1", kProved},
                            {holds, kProved},
                            {holds + "_1", kFailed},
                            {"i_star", kProved},
                            {"i_module", kProved},
                            {"twin", kProved},
                            {secondTwin, kProved},
                            {bare, kProved},
                            {"top_gen_0_i_gen", kProved},
                            {"top_gen_1_i_gen", kProved},
                            {"c_far", kProved}});
  // An assertion that is never reached is proved vacuously; one that is
  // always reached is no implication.
  EXPECT_EQ(std::optional<bool>(true), outcomes.at("i_dead").vacuous);
  EXPECT_EQ("the assertion is never reached", outcomes.at("i_dead").detail);
  EXPECT_EQ(std::optional<bool>(false), outcomes.at("i_then").vacuous);
  EXPECT_FALSE(outcomes.at("i_comb").vacuous.has_value());

  // With state on both clock edges, an assertion of a block without a clock
  // is read in every step of the model of several clocks.
  expectProvedExcept(check(kImmediateEdges, reset), {}, {"e_fall_bad", "e_iff_bad"});

  // The rules of a case statement: only the item that cannot be selected is
  // never reached.
  const auto selected = check(kImmediateCase, reset);
  EXPECT_EQ(17u, selected.size());
  for (const auto& [name, outcome] : selected) {
    EXPECT_EQ(kProved, outcome.status) << name << ": " << outcome.detail;
    EXPECT_EQ(name == "w_dead", outcome.vacuous.value_or(false)) << name;
  }
}

TEST_F(PropertyCheckTests, ImmediateAssertionsOutsideTheSubset) {
  expectProvedExcept(
      check(kImmediateRefused, resetBy("rst", true, 1)),
      {{"x_before", "variable `w` read before it is set"},
       {"x_nonblocking", "an immediate assertion that reads `n`, which its block assigns "
                         "with a nonblocking assignment"},
       {"x_fork", "an immediate assertion inside a fork"},
       {"x_side", "an increment or decrement operator"},
       {"x_bare", "an always block without an event control"},
       {"x_delay", "a block whose event control is not a list of signals"}});
}

TEST_F(PropertyCheckTests, ConcurrentAssertionsInProceduralCode) {
  // The clock is the one of the block, the conditions around the assertion
  // are the left side of an implication, and a loop gives one assertion for
  // each turn, named after the values of the loop variables.
  const auto outcomes = check(kProcedural, resetBy("rst", true, 1));
  expectStatuses(outcomes, {{"p_if", kProved},
                            {"bad_all", kFailed},
                            {"m_if", kProved},
                            {"bad_all_m", kFailed},
                            {"p_item", kProved},
                            {"p_default", kProved},
                            {"bad_item", kFailed},
                            {"p_inferred", kProved},
                            {"p_same", kProved},
                            {"c_in", kCovered},
                            {"m_in", kAssumed},
                            {"c_never", kUnreachable},
                            {"bad_default", kFailed},
                            {"m_excl", kAssumed},
                            {"p_by_m", kProved},
                            {"bad_free", kFailed},
                            {"p_each_0", kFailed},
                            {"p_each_1", kProved},
                            {"p_each_2", kProved},
                            {"p_each_3", kProved},
                            {"p_pair_1_3", kProved},
                            {"p_pair_1_2", kProved},
                            {"p_pair_2_3", kProved},
                            {"p_pair_2_2", kProved},
                            {"p_cast_1_3", kProved},
                            {"p_cast_1_2", kProved},
                            {"p_cast_2_3", kProved},
                            {"p_cast_2_2", kProved},
                            {"p_item_form", kProved}});
  // The procedural assertion and the module item fail in the same cycle.
  EXPECT_EQ(outcomes.at("bad_all_m").bound, outcomes.at("bad_all").bound);
  // An assertion under a condition that never holds is proved vacuously.
  EXPECT_EQ(std::optional<bool>(false), outcomes.at("p_if").vacuous);

  // A condition on the loop variable alone is decided for each turn.
  const auto loops = check(kProceduralLoops, resetBy("rst", true, 1));
  EXPECT_EQ(19u, loops.size());
  expectProvedExcept(loops, {},
                     {"p_each_0", "bad_keep_0", "bad_keep_1", "bad_only"});
  for (const char* name : {"p_clear_2", "p_clear_3", "bad_keep_2", "bad_keep_3"}) {
    EXPECT_EQ(std::optional<bool>(true), loops.at(name).vacuous) << name;
  }
  EXPECT_EQ(std::optional<bool>(false), loops.at("p_clear_1").vacuous);

  expectProvedExcept(
      check(kProceduralRefused, resetBy("rst", true, 1)),
      {{"x_comb", "block that names `a` only as a sampled value"}},
      {"bad_other"});
}

TEST_F(PropertyCheckTests, RestrictPropertyAndCoverSequence) {
  // `restrict property` limits the traces of the proof as `assume property`
  // does (IEEE 1800-2017, 16.14.4): the assertion on what it limits is
  // proved, and a cover that needs a trace it rules out is not reached. A
  // cover of a sequence is hit by any match.
  const auto outcomes = check(kRestrictAndCoverSequence, resetBy("rst", true, 1));
  expectStatuses(outcomes, {{"r_low", kAssumed},
                            {"p_low", kProved},
                            {"p_free_bad", kFailed},
                            {"c_seq", kCovered},
                            {"c_never", kUnreachable},
                            {"r_live", kAssumed},
                            {"p_live", kProved},
                            {"p_dead_bad", kFailed}});
  EXPECT_NE(std::string::npos, outcomes.at("p_dead_bad").detail.find("Loop: cycle "));
}

TEST_F(PropertyCheckTests, ImmediateAssertionsInFunctions) {
  const auto outcomes = check(kAssertionsInFunctions, resetBy("rst", true, 1));
  expectStatuses(outcomes, {// s <= add(a, b)
                            {"f_nz", kFailed},
                            {"f_ok", kProved},
                            {"f_gt", kProved},
                            {"f_bad", kFailed},
                            {"f_cov", kCovered},
                            // t <= add(a, 4'd0)
                            {"f_nz_1", kProved},
                            {"f_ok_1", kProved},
                            {"f_gt_1", kProved},
                            {"f_bad_1", kFailed},
                            {"f_cov_1", kUnreachable},
                            // u <= add(4'd3, b)
                            {"f_nz_2", kProved},
                            {"f_ok_2", kProved},
                            {"f_gt_2", kProved},
                            {"f_bad_2", kFailed},
                            {"f_cov_2", kUnreachable},
                            // if (a != 4'd0 && ok(a)), then if (go && ok(a))
                            {"f_pos", kProved},
                            {"f_pos_1", kFailed},
                            // each(a, go): the turns after a `break` do not run
                            {"f_bit", kProved},
                            {"f_last", kFailed}});
}

TEST_F(PropertyCheckTests, ImmediateAssertionsOfInitialAndFinalBlocks) {
  const auto outcomes = check(kStartAndEnd, SecResetSpec{});
  expectStatuses(outcomes, {{"i_ok", kProved},
                            {"i_bad", kFailed},
                            {"i_cond", kProved},
                            {"i_cov", kCovered},
                            {"i_never", kUnreachable},
                            {"f_end", kUnsupported}});
  EXPECT_EQ(0u, outcomes.at("i_bad").bound);
  EXPECT_NE(std::string::npos, outcomes.at("f_end").detail.find("final block"));

  // A reset window begins with the start state, where an initial block runs
  // (IEEE 1800-2017, 9.2.1): the same verdicts, and the failure in a reset
  // cycle.
  const auto window = check(kStartAndEnd, resetBy("rst", true, 1));
  EXPECT_EQ(outcomes.size(), window.size());
  for (const auto& [name, outcome] : outcomes) {
    EXPECT_STREQ(propertyStatusName(outcome.status),
                 propertyStatusName(window.at(name).status))
        << name << ": " << window.at(name).detail;
  }
  EXPECT_EQ(0u, window.at("i_bad").bound);
  EXPECT_NE(std::string::npos,
            window.at("i_bad").detail.find("the cycle reported is a reset cycle"))
      << window.at("i_bad").detail;
}

TEST_F(PropertyCheckTests, SignalsOfClockingBlocks) {
  expectProvedExcept(
      check(kClockingBlockSignals, resetBy("rst", true, 1)),
      {{"x_skew", "signal `b` of a clocking block with another input skew than #1step"},
       {"x_block", "of a clocking block in an immediate assertion"}},
      {"bad_back"});
}

TEST_F(PropertyCheckTests, ClockingEventThatIsASequence) {
  expectProvedExcept(check(kSequenceAsClock, SecResetSpec{}),
                     {{"x_seq", "a clocking event that is a sequence or a named event"}});
}

TEST_F(PropertyCheckTests, LetDeclarations) {
  const auto outcomes = check(kLetDeclarations, SecResetSpec{});
  expectStatuses(outcomes, {{"p_let", kProved},
                            {"p_default", kProved},
                            {"p_nested", kProved},
                            {"bad_let", kFailed},
                            {"i_let", kProved},
                            {"c_let", kCovered}});
}

TEST_F(PropertyCheckTests, CheckerInstances) {
  const auto outcomes = check(kCheckers, resetBy("rst", true, 1));
  EXPECT_EQ(29u, outcomes.size());
  for (const std::string instance : {"top_u_one_", "top_lane_0_u_two_"}) {
    const auto status = [&](const char* name) {
      const auto found = outcomes.find(instance + name);
      EXPECT_NE(outcomes.end(), found) << instance << name;
      return found == outcomes.end() ? kUnsupported : found->second.status;
    };
    EXPECT_EQ(kProved, status("a_follow")) << instance;
    EXPECT_EQ(kFailed, status("bad_back")) << instance;
    EXPECT_EQ(kProved, status("a_seen")) << instance;
    EXPECT_EQ(kProved, status("a_seq")) << instance;
    // The property given to the second instance does not hold.
    EXPECT_EQ(instance == "top_u_one_" ? kProved : kFailed, status("a_prop")) << instance;
    EXPECT_EQ(kCovered, status("c_pick")) << instance;
    // An assumption limits a free variable (IEEE 1800-2017, 17.7): `pick`
    // is 1 only with `x`, in a concurrent assertion and in an immediate one.
    EXPECT_EQ(kAssumed, status("m_pick")) << instance;
    EXPECT_EQ(kAssumed, status("m_carried")) << instance;
    EXPECT_EQ(kProved, status("a_pick")) << instance;
    EXPECT_EQ(kFailed, status("bad_free")) << instance;
    EXPECT_EQ(kProved, status("i_both")) << instance;
    EXPECT_EQ(kProved, status("u_in_a_in")) << instance;
    EXPECT_EQ(kProved, status("i_free")) << instance;
    EXPECT_EQ(kUnsupported, status("x_end")) << instance;
  }
  // The default value of the clock argument is the default clocking where
  // the checker is instantiated.
  EXPECT_EQ(kProved, outcomes.at("top_u_late_a_inferred").status);
}

TEST_F(PropertyCheckTests, ImmediateAssertionsUnderWildcardCasesAndPatterns) {
  const auto outcomes = check(kImmediateSelections, SecResetSpec{});
  EXPECT_EQ(19u, outcomes.size());
  expectProvedExcept(outcomes, {},
                     {"bad_z1", "bad_zx", "bad_x_rest", "bad_in0", "bad_pat"});
}

TEST_F(PropertyCheckTests, SignalsReadByPathAndElementsOfUnpackedValues) {
  expectProvedExcept(check(kPaths, resetBy("rst", true, 1)), {},
                     {"bad_block", "bad_deep", "bad_element", "bad_member", "bad_same_name"});
}

TEST_F(PropertyCheckTests, SignalsOfTheModulesAbove) {
  expectProvedExcept(check(kPathsAbove, SecResetSpec{}), {}, {"u_low/bad_side"});
}

TEST_F(PropertyCheckTests, FunctionsCalledFromProperties) {
  const auto outcomes = check(kFunctions, resetBy("rst", true, 1));
  EXPECT_EQ(28u, outcomes.size());
  expectProvedExcept(outcomes, {},
                     {"bad_bound", "bad_body", "bad_loop", "bad_early", "bad_nested",
                      "bad_member", "bad_index", "bad_lowered", "bad_negative",
                      "bad_left"});

  expectProvedExcept(
      check(kFunctionsRefused, SecResetSpec{}),
      {{"x_loop", "a loop that is not known to end after 4096 turns"},
       {"x_unset", "function variable `work` read before it is set"},
       {"x_value", "function `no_value` can end without a value"},
       {"x_again", "a call to `again`"},
       {"x_static", "a static function variable with a start value"},
       {"x_whole", "a function that writes outside its own variables"},
       {"x_leaks", "a function that writes outside its own variables"}});
}

TEST_F(PropertyCheckTests, LoopsDefaultsAndWritesInFunctions) {
  const auto outcomes = check(kFunctionStatements, SecResetSpec{});
  EXPECT_EQ(36u, outcomes.size());
  expectProvedExcept(outcomes, {},
                     {"bad_loop", "bad_while", "bad_do", "bad_first", "bad_place", "bad_far",
                      "bad_wild", "bad_inside", "bad_calls", "bad_reference", "bad_unset",
                      "bad_value"});
}

// A `for` loop or a variable inside a branch that ends with `break` or
// `continue`: the paths that left do not bring it back.
TEST_F(PropertyCheckTests, VariablesOfABranchThatLeavesItsLoop) {
  const auto outcomes = check(kBranchVariables, SecResetSpec{});
  EXPECT_EQ(6u, outcomes.size());
  expectProvedExcept(outcomes, {}, {"bad_break", "bad_continue", "bad_return"});
}

TEST_F(PropertyCheckTests, SystemCallsThatWriteAnArgumentAreRefused) {
  const auto outcomes = check(kSystemCallsThatWrite, SecResetSpec{});
  EXPECT_EQ(3u, outcomes.size());
  expectProvedExcept(outcomes,
                     {{"x_cast", "`$cast` on something else than a variable of an "
                                 "enumerated type"},
                      {"x_random", "a system call that can write its arguments"}});
}

TEST_F(PropertyCheckTests, WildcardBitsOutsideAConstant) {
  const auto outcomes = check(kWildcardsOutsideConstants, SecResetSpec{});
  EXPECT_EQ(7u, outcomes.size());
  expectProvedExcept(outcomes, {}, {"bad_equal"});
}

TEST_F(PropertyCheckTests, TestsForUnknownOnAnUnknownValue) {
  const auto outcomes = check(kUnknownTests, SecResetSpec{});
  EXPECT_EQ(14u, outcomes.size());
  expectProvedExcept(outcomes, {}, {"k_index_bad", "k_any_bad"});
}

// The compiler computes a function of constants by itself, statement by
// statement. The logic built for the same function over a signal has to give
// the same value for each of the 16 values of the signal.
TEST_F(PropertyCheckTests, FunctionsOverSignalsMatchConstantEvaluation) {
  const auto outcomes = check(kFunctionsOverConstants, SecResetSpec{});
  EXPECT_EQ(21u, outcomes.size());
  expectProvedExcept(outcomes, {}, {"bad_mix", "bad_store"});
}

TEST_F(PropertyCheckTests, PatternsDistAssignmentPatternsAndBitCounts) {
  auto outcomes = check(kPatternsSetsAndCounts, SecResetSpec{});
  EXPECT_EQ(22u, outcomes.size());
  EXPECT_STREQ("covered", propertyStatusName(outcomes.at("d_cover").status));
  outcomes.erase("d_cover");
  expectProvedExcept(outcomes, {},
                     {"bad_const", "bad_dist", "bad_named", "bad_both", "bad_count"});
}

TEST_F(PropertyCheckTests, StartupBlocksAndComparisonsOfTheDesign) {
  expectProvedExcept(check(kStartupAndComparisons, SecResetSpec{}), {},
                     {"bad_sign", "bad_order"});
}

TEST_F(PropertyCheckTests, UndrivenSignalsThatPropertiesReadAreFreeInputs) {
  auto* top = load(kFreeSignals);
  PropertyCheckStrategy strategy(top, makeSvaPropertyTranslator(),
                                 Config::SolverType::KISSAT, SecEngine::Pdr,
                                 SecResetSpec{});
  const auto result = strategy.run(32);
  EXPECT_TRUE(result.error.empty()) << result.error;
  // A second check of the same design knows the same free signals, and so
  // does a check that starts from the module below.
  EXPECT_EQ(result.freeSignals, strategy.run(32).freeSignals);
  auto* mirror = top->getInstance(NLName("first"))->getModel();
  EXPECT_EQ(std::vector<std::string>{"at"},
            PropertyCheckStrategy(mirror, makeSvaPropertyTranslator(),
                                  Config::SolverType::KISSAT, SecEngine::Pdr,
                                  SecResetSpec{})
                .run(32)
                .freeSignals);
  EXPECT_EQ((std::set<std::string>{"first.at", "second.at", "pick"}),
            std::set<std::string>(result.freeSignals.begin(), result.freeSignals.end()));
  std::map<std::string, std::string> statuses;
  for (const auto& property : result.properties) {
    statuses[property.name] = propertyStatusName(property.status);
  }
  EXPECT_EQ((std::map<std::string, std::string>{{"first/fixed", "assumed"},
                                                {"first/swapped", "proved"},
                                                {"first/wrong", "failed"},
                                                {"second/fixed", "assumed"},
                                                {"second/swapped", "proved"},
                                                {"second/wrong", "failed"},
                                                {"top_free", "proved"}}),
            statuses);

  // A replay on the source holds each free signal by its path: none of them
  // is a port of the top.
  waveforms_ = true;
  const auto text = check(kFreeSignals, SecResetSpec{}).at("second/wrong").testbench;
  EXPECT_NE(std::string::npos, text.find("  top dut(.clk(clk), .a(a), .b(b));\n")) << text;
  EXPECT_NE(std::string::npos, text.find("    force dut.pick = 1'b")) << text;
  EXPECT_NE(std::string::npos, text.find("    force dut.first.at = 2'b")) << text;
  EXPECT_NE(std::string::npos, text.find("    force dut.second.at = 2'b")) << text;
}

TEST_F(PropertyCheckTests, FreeSignalsWhoseNamesAreTaken) {
  const auto outcomes = check(kFreeSignalsWithTakenNames, SecResetSpec{});
  EXPECT_EQ(5u, outcomes.size());
  expectProvedExcept(outcomes, {}, {"one/bad_pick", "bad_low", "bad_high"});

  // Whatever the added inputs are called, the signals go by their own paths.
  const auto result =
      PropertyCheckStrategy(load(kFreeSignalsWithTakenNames), makeSvaPropertyTranslator()).run(8);
  EXPECT_EQ((std::set<std::string>{"one.pick", "q"}),
            std::set<std::string>(result.freeSignals.begin(), result.freeSignals.end()));
  waveforms_ = true;
  const auto low = check(kFreeSignalsWithTakenNames, SecResetSpec{}).at("bad_low");
  EXPECT_NE(std::string::npos, low.detail.find("q[0]=1")) << low.detail;
  EXPECT_NE(std::string::npos, low.testbench.find("    force dut.q = 1'b1;\n")) << low.testbench;
  EXPECT_NE(std::string::npos, low.testbench.find("    force dut.one.pick = 1'b")) << low.testbench;
  EXPECT_EQ(std::string::npos, low.waveform.find("q_")) << low.waveform;
}

TEST_F(PropertyCheckTests, CombinationalBlocksThatReadBitsWrittenFurtherDown) {
  const auto outcomes = check(kBlockOrder, SecResetSpec{});
  EXPECT_EQ(4u, outcomes.size());
  expectProvedExcept(outcomes, {}, {"bad_chain"});
}

TEST_F(PropertyCheckTests, NamesOfUnlabelledAndNestedProperties) {
  // Two assertions without a label on one line get distinct names.
  expectStatuses(check(kNames, SecResetSpec{}),
                 {{"u/v/assert_line4", kProved}, {"u/v/assert_line4_1", kProved}});

  // Properties below an instance without a name cannot be addressed.
  auto* top = load(kNames);
  SNLInstance* nested = nullptr;
  for (auto* instance : top->getInstances()) {
    nested = instance;
  }
  ASSERT_NE(nullptr, nested);
  nested->setName(NLName());
  const auto result = PropertyCheckStrategy(top, makeSvaPropertyTranslator()).run(8);
  ASSERT_EQ(1u, result.properties.size());
  EXPECT_EQ(kUnsupported, result.properties[0].status);
  EXPECT_EQ("<unnamed instance of leaf>", result.properties[0].name);
  EXPECT_NE(std::string::npos, result.properties[0].detail.find("cannot be addressed"));
}

TEST_F(PropertyCheckTests, ReportsWhatTheStrategyCannotUse) {
  EXPECT_EQ("no top design",
            PropertyCheckStrategy(nullptr, makeSvaPropertyTranslator()).run(8).error);

  // Without a translator every property is unsupported.
  auto result = PropertyCheckStrategy(load(kCounter), PropertyTranslator{}).run(8);
  EXPECT_EQ(7u, result.count(kUnsupported));
  EXPECT_NE(std::string::npos, result.properties.at(0).detail.find("no translator"));

  // So is a property whose translation the compiler cannot read.
  const auto translator = makeSvaPropertyTranslator();
  result = PropertyCheckStrategy(load(kCounter),
                                 [&](const PropertyTranslationRequest& request) {
                                   auto translated = translator(request);
                                   translated.expression = "(leaf";
                                   return translated;
                                 })
               .run(8);
  EXPECT_EQ(7u, result.count(kUnsupported));
  EXPECT_NE(std::string::npos,
            result.properties.at(0).detail.find("malformed property expression"));

  // An end point whose sequence cannot be read gives its reason back.
  result = PropertyCheckStrategy(load(kCounter),
                                 [](const PropertyTranslationRequest& request) {
                                   TranslatedProperty translated;
                                   std::string problem;
                                   EXPECT_EQ(nullptr, request.endpoint("(leaf", {}, problem));
                                   translated.unsupportedReason = "end point: " + problem;
                                   return translated;
                                 })
               .run(8);
  EXPECT_EQ(7u, result.count(kUnsupported));
  EXPECT_NE(std::string::npos,
            result.properties.at(0).detail.find("end point: malformed property expression"));

  // The translator needs the parsed assertions the frontend can keep.
  result = PropertyCheckStrategy(load(kCounter, false), translator).run(8);
  EXPECT_EQ(7u, result.count(kUnsupported));
  EXPECT_NE(std::string::npos, result.properties.at(0).detail.find("keepASTLink"));

  // A property that reads logic the model does not have is unsupported alone.
  expectProvedExcept(check(kHollow, SecResetSpec{}), {{"a_open", "is not modelled"}});

  // A design the sequential model cannot represent stops the whole check.
  std::string error;
  EXPECT_EQ(0u, check(kReadLoop, SecResetSpec{}, SecEngine::Pdr, &error).size());
  EXPECT_NE(std::string::npos, error.find("Combinational loop")) << error;

  // A signal that nothing drives does not: it is a free input.
  EXPECT_EQ(kProved, check(kFloating, SecResetSpec{}).at("a_float").status);
}

TEST_F(PropertyCheckTests, ShortInductionLeavesADeepPropertyOpen) {
  const auto reset = resetBy("rst", true, 1);
  const auto open = check(kDeepInduction, reset, SecEngine::KInduction, nullptr, 4);
  EXPECT_STREQ("inconclusive", propertyStatusName(open.at("n_top").status));
  EXPECT_NE(std::string::npos, open.at("n_top").detail.find("max_k"));
  EXPECT_EQ(kProved, check(kDeepInduction, reset).at("n_top").status);
}

TEST_F(PropertyCheckTests, AssumptionsWithHistoryAndSharedEvents) {
  expectStatuses(check(kAssumedHistory, resetBy("rst", true, 1)),
                 {{"m_hold", kAssumed},
                  {"a_stay", kProved},
                  {"m_often", kAssumed},
                  {"l_rise", kProved}});

  // Reset ports without a reset window are not driven.
  const auto free = check(kCounter, resetBy("rst", true, 0));
  EXPECT_EQ(kFailed, free.at("a_range").status);
  EXPECT_EQ(0u, free.at("a_range").bound);
}

TEST_F(PropertyCheckTests, DiagnosticOutputNamesEveryCompiledProperty) {
  ::setenv("KEPLER_FPV_DIAG", "1", 1);
  ::testing::internal::CaptureStderr();
  const auto outcomes = check(kAssumptions, resetBy("rst", true, 1));
  const std::string diagnostics = ::testing::internal::GetCapturedStderr();
  ::unsetenv("KEPLER_FPV_DIAG");
  EXPECT_EQ(7u, outcomes.size());
  EXPECT_NE(std::string::npos, diagnostics.find("FPV diag: property=m_small kind=assume"))
      << diagnostics;
  EXPECT_NE(std::string::npos, diagnostics.find("FPV diag: property=c_nine kind=cover"))
      << diagnostics;
}

namespace {

// Time of the rising clock edge that samples a step of a waveform.
size_t edgeOf(size_t step) {
  return 10 * step + 5;
}

}  // namespace

TEST_F(PropertyCheckTests, FailedAssertionsAndCoversGetAWaveformOnRequest) {
  // Not without the request.
  EXPECT_TRUE(
      check(kCounter, resetBy("rst", true, 1)).at("a_range_bad").waveform.empty());

  waveforms_ = true;
  for (const auto engine :
       {SecEngine::Pdr, SecEngine::KInduction, SecEngine::Imc}) {
    const auto outcomes = check(kCounter, resetBy("rst", true, 1), engine);
    // Failed assertions and covered covers only: no proof.
    for (const auto& [name, outcome] : outcomes) {
      EXPECT_EQ(outcome.status == kFailed || outcome.status == kCovered,
                outcome.waveform.rfind("$version kepler-formal $end", 0) == 0)
          << name;
    }
    // The cover's trace ends in the step where the counter reaches 5.
    const auto& hit = outcomes.at("c_limit");
    ASSERT_EQ(kCovered, hit.status);
    EXPECT_NE(std::string::npos, hit.waveform.find(": covered at cycle 5.\n"))
        << hit.waveform;
    const Dump covered = readVcd(hit.waveform);
    EXPECT_EQ(1u, covered.names.count("top.c_limit.covered")) << hit.waveform;
    EXPECT_EQ(0u, covered.names.count("top.c_limit.failed")) << hit.waveform;
    for (size_t cycle = 0; cycle <= 5; ++cycle) {
      EXPECT_EQ(cycle == 5 ? "1" : "0",
                covered.before("top.c_limit.covered", edgeOf(cycle + 1)))
          << cycle;
    }
    EXPECT_EQ("101", covered.before("top.cnt [2:0]", edgeOf(6)));
    const auto& failure = outcomes.at("a_range_bad");
    ASSERT_EQ(kFailed, failure.status);
    ASSERT_EQ(5u, failure.bound);
    const auto& text = failure.waveform;
    EXPECT_EQ(0u, text.find("$version kepler-formal $end\n$comment\n"
                            "  Property a_range_bad [assert] "))
        << text;
    EXPECT_NE(std::string::npos, text.find(": failed at cycle 5.\n"
                                           "  The first 1 clock period(s) are "
                                           "the reset cycles; cycle 0 follows "
                                           "them.\n"))
        << text;
    EXPECT_NE(std::string::npos,
              text.find("  The rising edge at 65 ns samples the last step.\n"
                        "$end\n$timescale 1ns $end\n$scope module top $end\n"))
        << text;

    const Dump dump = readVcd(text);
    // The clock, the inputs, the register as one vector and the marker.
    EXPECT_EQ((std::set<std::string>{"top.clk", "top.rst", "top.en",
                                     "top.cnt [2:0]", "top.a_range_bad.failed"}),
              dump.names)
        << text;
    // One reset cycle, then the counter goes from 0 to 5 while en is 1; the
    // assertion fails in the step where it is 5.
    EXPECT_EQ("1", dump.before("top.rst", edgeOf(0)));
    const char* const counts[] = {"000", "001", "010", "011", "100", "101"};
    for (size_t cycle = 0; cycle <= 5; ++cycle) {
      const size_t edge = edgeOf(cycle + 1);
      EXPECT_EQ("0", dump.before("top.rst", edge)) << cycle;
      EXPECT_EQ(counts[cycle], dump.before("top.cnt [2:0]", edge)) << cycle;
      EXPECT_EQ(cycle == 5 ? "1" : "0",
                dump.before("top.a_range_bad.failed", edge))
          << cycle;
      if (cycle < 5) {
        EXPECT_EQ("1", dump.before("top.en", edge)) << cycle;
      }
      // The clock is low before its rising edge and high after it.
      EXPECT_EQ("0", dump.before("top.clk", edge)) << cycle;
      EXPECT_EQ("1", dump.before("top.clk", edge + 5)) << cycle;
    }
    EXPECT_EQ(edgeOf(6) + 5, dump.end);
  }
}

TEST_F(PropertyCheckTests, WaveformsFollowTheHierarchy) {
  waveforms_ = true;
  const auto outcomes = check(kStages, resetBy("rst", true, 1));
  expectStatuses(outcomes, {{"u_a/a_low_bad", kFailed}, {"u_b/a_low_bad", kFailed}});
  const auto& failure = outcomes.at("u_b/a_low_bad");
  ASSERT_EQ(1u, failure.bound);
  const Dump dump = readVcd(failure.waveform);
  // Both registers, each in the scope of its instance; of the property, the
  // nets it reads and its marker. The input is one vector.
  EXPECT_EQ((std::set<std::string>{"top.clk", "top.rst", "top.in [1:0]",
                                   "top.u_a.q", "top.u_b.q", "top.u_b.clk",
                                   "top.u_b.rst", "top.u_b.a_low_bad.failed"}),
            dump.names)
      << failure.waveform;
  // Cycle 0 loads the 1 that cycle 1 shows.
  EXPECT_EQ('1', dump.before("top.in [1:0]", edgeOf(1)).front());
  EXPECT_EQ("0", dump.before("top.u_b.q", edgeOf(1)));
  EXPECT_EQ("1", dump.before("top.u_b.q", edgeOf(2)));
  EXPECT_EQ("0", dump.before("top.u_b.a_low_bad.failed", edgeOf(1)));
  EXPECT_EQ("1", dump.before("top.u_b.a_low_bad.failed", edgeOf(2)));
  // Inside the instance the reset and the clock are the ones of the top.
  for (size_t step = 0; step <= 2; ++step) {
    EXPECT_EQ(dump.before("top.rst", edgeOf(step)),
              dump.before("top.u_b.rst", edgeOf(step)))
        << step;
    EXPECT_EQ("0", dump.before("top.u_b.clk", edgeOf(step))) << step;
    EXPECT_EQ("1", dump.before("top.u_b.clk", edgeOf(step) + 5)) << step;
  }
}

TEST_F(PropertyCheckTests, WaveformsShowMemoriesWordByWord) {
  waveforms_ = true;
  const auto outcomes = check(kWords, resetBy("rst", true, 1));
  const auto& failure = outcomes.at("a_five_bad");
  ASSERT_EQ(kFailed, failure.status);
  ASSERT_EQ(1u, failure.bound);
  const Dump dump = readVcd(failure.waveform);
  // The four words are four vectors in the scope of the memory.
  const std::regex wordName(R"(^(top\.[^. /]+\.[^. \[/]+)\[([0-3])\] \[3:0\]$)");
  std::string cell;
  size_t words = 0;
  for (const auto& name : dump.names) {
    EXPECT_EQ(std::string::npos, name.find('/')) << name;
    std::smatch match;
    if (std::regex_match(name, match, wordName)) {
      cell = match[1];
      ++words;
    }
  }
  ASSERT_EQ(4u, words) << failure.waveform;
  // Cycle 0 writes 5 into the word that cycle 1 reads.
  EXPECT_EQ("1", dump.before("top.we", edgeOf(1)));
  EXPECT_EQ("0101", dump.before("top.wd [3:0]", edgeOf(1)));
  const std::string address = dump.before("top.wa [1:0]", edgeOf(1));
  EXPECT_EQ(address, dump.before("top.ra [1:0]", edgeOf(2)));
  const std::string word =
      cell + "[" + std::to_string(std::stoul(address, nullptr, 2)) + "] [3:0]";
  EXPECT_EQ("0101", dump.before(word, edgeOf(2))) << word;
  EXPECT_EQ("0101", dump.before("top.rd [3:0]", edgeOf(2)));
  EXPECT_EQ("1", dump.before("top.a_five_bad.failed", edgeOf(2)));
}

TEST_F(PropertyCheckTests, WaveformsComeWithATestbenchForTheSource) {
  // Not without the request.
  EXPECT_TRUE(
      check(kCounter, resetBy("rst", true, 1)).at("a_range_bad").testbench.empty());

  waveforms_ = true;
  auto outcomes = check(kCounter, resetBy("rst", true, 1));
  // Failed assertions and covered covers only, like the waveform.
  for (const auto& [name, outcome] : outcomes) {
    EXPECT_EQ(outcome.status == kFailed || outcome.status == kCovered,
              outcome.testbench.rfind("// Written by kepler-formal.\n", 0) == 0)
        << name;
  }
  std::string text = outcomes.at("a_range_bad").testbench;
  const auto has = [&](const std::string& part) {
    return text.find(part) != std::string::npos;
  };
  EXPECT_EQ(0u, text.find("// Written by kepler-formal.\n"
                          "// Property a_range_bad [assert] "))
      << text;
  // The inputs of the top design, the clock running, the design under them.
  EXPECT_TRUE(has("module kepler_formal_replay;\n"
                  "  logic clk = 1'b0;\n"
                  "  always #5 clk = ~clk;\n"
                  "  logic rst;\n"
                  "  logic en;\n"
                  "  top dut(.clk(clk), .rst(rst), .en(en));\n"))
      << text;
  // One reset cycle. The register gets its first value after the design has
  // run its own initial statements.
  EXPECT_TRUE(has("    // Step 0.\n    rst = 1'b1;\n")) << text;
  EXPECT_TRUE(has("    #1;\n    {>>{dut.cnt}} = 3'b")) << text;
  EXPECT_TRUE(has("    // Step 1.\n    #9;\n    rst = 1'b0;\n")) << text;
  // The failure is in step 6: the count is compared with 5 before the rising
  // edge at 65 ns, and the run ends with the period.
  EXPECT_TRUE(has("    // Step 6.\n    #10;\n")) << text;
  EXPECT_FALSE(has("    // Step 7.\n")) << text;
  EXPECT_TRUE(has("    #4;\n    begin logic [2:0] seen; seen = {>>{dut.cnt}}; "
                  "if (seen !== 3'b101) differs(\"dut.cnt\"); end\n"))
      << text;
  EXPECT_TRUE(has("    #6;\n    $finish;\n  end\nendmodule\n")) << text;

  // A register of an instance is named through the instance.
  outcomes = check(kStages, resetBy("rst", true, 1));
  text = outcomes.at("u_b/a_low_bad").testbench;
  EXPECT_TRUE(has("  logic [1:0] in;\n  top dut(.clk(clk), .rst(rst), .in(in));\n"))
      << text;
  EXPECT_TRUE(has("    dut.u_a.q = 1'b")) << text;
  EXPECT_TRUE(has("    if (dut.u_b.q !== 1'b1) differs(\"dut.u_b.q\");\n")) << text;

  // A word of a memory is a word of the array of the source.
  outcomes = check(kWords, resetBy("rst", true, 1));
  text = outcomes.at("a_five_bad").testbench;
  EXPECT_TRUE(has("    {>>{dut.written}} = 4'b")) << text;
  size_t fives = 0;
  for (size_t word = 0; word < 4; ++word) {
    const std::string name = "dut.words[" + std::to_string(word) + "]";
    EXPECT_TRUE(has("    " + name + " = 4'b")) << text;
    EXPECT_TRUE(has(") differs(\"" + name + "\");\n")) << text;
    fives += has("    if (" + name + " !== 4'b0101)") ? 1 : 0;
  }
  EXPECT_EQ(1u, fives) << text;
}

TEST_F(PropertyCheckTests, LivenessWaveformsMarkTheLoop) {
  waveforms_ = true;
  const auto outcomes = check(kLiveness, resetBy("rst", true, 1));
  // Proved liveness properties and assumptions get none.
  EXPECT_TRUE(outcomes.at("l_tick").waveform.empty());
  EXPECT_TRUE(outcomes.at("m_release").waveform.empty());
  const auto& failure = outcomes.at("l_go_bad");
  ASSERT_EQ(kFailed, failure.status);
  EXPECT_NE(std::string::npos,
            failure.waveform.find("  The steps where `loop` is 1 go on "
                                  "forever: in the signals that the property "
                                  "depends on, the last step repeats the "
                                  "first of them.\n"))
      << failure.waveform;
  const Dump dump = readVcd(failure.waveform);
  EXPECT_EQ(1u, dump.names.count("top.l_go_bad.failed"));
  EXPECT_EQ(1u, dump.names.count("top.l_go_bad.loop"));
  EXPECT_EQ(1u, dump.names.count("top.div [1:0]"));
  // The text names the loop as "cycle <last> repeats cycle <first>".
  const std::string marker = " repeats cycle ";
  const auto position = failure.detail.find(marker);
  ASSERT_NE(std::string::npos, position) << failure.detail;
  const size_t first = std::stoul(failure.detail.substr(position + marker.size()));
  const size_t last = failure.bound;
  ASSERT_LT(first, last);
  // One reset cycle comes before cycle 0.
  for (size_t cycle = 0; cycle <= last; ++cycle) {
    const size_t edge = edgeOf(cycle + 1);
    EXPECT_EQ(cycle >= first ? "1" : "0", dump.before("top.l_go_bad.loop", edge))
        << cycle;
    EXPECT_EQ(cycle == last ? "1" : "0", dump.before("top.l_go_bad.failed", edge))
        << cycle;
    if (cycle >= first) {
      // In the loop go stays low.
      EXPECT_EQ("0", dump.before("top.go", edge)) << cycle;
    }
  }
  // In what the property depends on, the last step repeats the first step of
  // the loop: this one reads the divider.
  const auto& both = outcomes.at("l_both_bad");
  ASSERT_EQ(kFailed, both.status);
  const Dump bothDump = readVcd(both.waveform);
  const auto bothPosition = both.detail.find(marker);
  ASSERT_NE(std::string::npos, bothPosition) << both.detail;
  const size_t bothFirst =
      std::stoul(both.detail.substr(bothPosition + marker.size()));
  for (const char* name : {"top.div [1:0]", "top.go"}) {
    EXPECT_EQ(bothDump.before(name, edgeOf(bothFirst + 1)),
              bothDump.before(name, edgeOf(both.bound + 1)))
        << name;
  }
  // A safety failure of the same design has no loop.
  EXPECT_EQ(std::string::npos, outcomes.at("a_done_bad").waveform.find("loop"));
}

namespace {

// A hand-made model: a two-bit count of the steps where the input is 1.
struct CountModel {
  SequentialDesignModel model;
  BoolExpr* a = nullptr;
  BoolExpr* low = nullptr;
  BoolExpr* high = nullptr;
};

CountModel makeCountModel() {
  CountModel made;
  const SignalKey inputKey{{1}, {0}};
  const SignalKey namelessKey{{2}, {0}};
  const SignalKey lowKey{{3}, {0}};
  const SignalKey highKey{{4}, {0}};
  made.a = BoolExpr::Var(2);
  made.low = BoolExpr::Var(4);
  made.high = BoolExpr::Var(5);
  auto& model = made.model;
  model.environmentInputs = {inputKey, namelessKey};
  model.stateBits = {lowKey, highKey};
  model.inputVarByKey = {{inputKey, 2}, {namelessKey, 3}, {lowKey, 4}, {highKey, 5}};
  // An input without a name cannot be driven by a trace.
  model.displayNameByKey = {{inputKey, "a[0]"}};
  BoolExpr* carry = BoolExpr::And(made.low, made.a);
  model.nextStateExprByStateKey = {
      {lowKey, BoolExpr::Xor(made.low, made.a)},
      {highKey, BoolExpr::Or(BoolExpr::And(made.high, BoolExpr::Not(carry)),
                             BoolExpr::And(BoolExpr::Not(made.high), carry))}};
  // `high` has no initial value: it starts at 0.
  model.initialStateValueByKey = {{lowKey, false}};
  return made;
}

// The input is 1 in the steps 0, 1 and 3; step 2 is not in the trace.
KInductionResult::CounterexampleWitness makeCountTrace(size_t lastStep) {
  KInductionResult::CounterexampleWitness witness;
  witness.badFrame = lastStep;
  witness.inputTrace = {{0, {{"a[0]", true}}},
                        {1, {{"a[0]", true}, {"no_such_input", true}}},
                        {3, {{"a[0]", true}}},
                        {7, {{"a[0]", true}}}};
  return witness;
}

}  // namespace

TEST_F(PropertyCheckTests, WaveformWriterLaysOutScopesVectorsAndTime) {
  const CountModel made = makeCountModel();
  WaveformRequest request;
  request.top = "top level";
  request.signals = {
      {"clk", nullptr, true},
      {"a", made.a, false},
      {"u.count[0]", made.low, false},
      {"u.count[1]", made.high, false},
      // Bit 3 is apart from the bits 1 and 0; its variable is not in the model.
      {"u.count[3]", BoolExpr::Var(99), false},
      // A scalar next to the vector of the same name.
      {"u.count", BoolExpr::createTrue(), false},
      {"u.v.deep", BoolExpr::Not(made.a), false},
      // A name that is already there, and no name at all.
      {"a", made.low, false},
      {"", made.low, false},
  };
  request.bad = BoolExpr::And(made.high, made.a);
  request.comment = {"A hand-made trace."};
  // The count is 0, 1, 2 and 2 in the four steps.
  EXPECT_EQ(R"vcd($version kepler-formal $end
$comment
  A hand-made trace.
  One clock period is one step. A rising clock edge samples the values shown before it.
  The rising edge at 35 ns samples the last step.
$end
$timescale 1ns $end
$scope module top_level $end
$var wire 1 ! clk $end
$var wire 1 " a $end
$scope module u $end
$var wire 1 # count [3] $end
$var wire 2 $ count [1:0] $end
$var wire 1 % count $end
$scope module v $end
$var wire 1 & deep $end
$upscope $end
$upscope $end
$upscope $end
$enddefinitions $end
#0
$dumpvars
0!
1"
0#
b00 $
1%
0&
$end
#5
1!
b01 $
#10
0!
#15
1!
0"
b10 $
1&
#20
0!
#25
1!
1"
0&
#30
0!
#35
1!
#40
0!
)vcd",
            buildVcd(made.model, makeCountTrace(3), request));

  // Step 2 does not make `bad` 1: a trace that ends there shows no failure.
  EXPECT_EQ("", buildVcd(made.model, makeCountTrace(2), request));

  // Without a clock the signals still change every 10 ns.
  request.top = "top";
  request.signals = {{"a", made.a, false}, {"u.count[0]", made.low, false}};
  request.comment.clear();
  EXPECT_EQ(R"vcd($version kepler-formal $end
$comment
  One clock period is one step. A rising clock edge samples the values shown before it.
  The rising edge at 35 ns samples the last step.
$end
$timescale 1ns $end
$scope module top $end
$var wire 1 ! a $end
$scope module u $end
$var wire 1 " count [0] $end
$upscope $end
$upscope $end
$enddefinitions $end
#0
$dumpvars
1!
0"
$end
#5
1"
#15
0!
0"
#25
1!
#35
#40
)vcd",
            buildVcd(made.model, makeCountTrace(3), request));

  // Past 94 variables the identifier codes take a second character.
  request.signals.clear();
  for (size_t i = 0; i < 100; ++i) {
    request.signals.push_back({"s" + std::to_string(i), made.a, false});
  }
  const std::string many = buildVcd(made.model, makeCountTrace(3), request);
  EXPECT_NE(std::string::npos, many.find("$var wire 1 ~ s93 $end\n$var wire 1 !\" s94 $end\n"))
      << many;
  EXPECT_NE(std::string::npos, many.find("\n1!\"\n")) << many;
  EXPECT_EQ(35u, waveformSampleTime(3));
}

TEST_F(PropertyCheckTests, WaveformWriterWritesATestbenchForTheSource) {
  const CountModel made = makeCountModel();
  using Role = WaveformSignal::Role;
  WaveformRequest request;
  request.top = "top";
  request.signals = {
      {"clk", nullptr, true, Role::Input, {}},
      {"a", made.a, false, Role::Input, {}},
      // Of a port declared [0:2], only bit 1 is in the model.
      {"bus[1]", made.a, false, Role::Input, std::make_pair(0, 2)},
      // A port whose range is not known.
      {"wide[4]", made.low, false, Role::Input, {}},
      // Not the names of ports: left out.
      {"2x", made.a, false, Role::Input, {}},
      {"p.q", made.a, false, Role::Input, {}},
      // A register known in full, and one of which some bits are known.
      {"u.count[0]", made.low, false, Role::Register, std::make_pair(1, 0)},
      {"u.count[1]", made.high, false, Role::Register, std::make_pair(1, 0)},
      {"u.part[2]", made.low, false, Role::Register, std::make_pair(7, 0)},
      {"u.part[3]", made.high, false, Role::Register, std::make_pair(7, 0)},
      {"u.part[5]", made.high, false, Role::Register, std::make_pair(7, 0)},
      // Declared [0:1] and [0:3]: index 0 is the most significant bit.
      {"up[0]", made.high, false, Role::Register, std::make_pair(0, 1)},
      {"up[1]", made.low, false, Role::Register, std::make_pair(0, 1)},
      {"some[1]", made.high, false, Role::Register, std::make_pair(0, 3)},
      {"some[2]", made.low, false, Role::Register, std::make_pair(0, 3)},
      {"flag", made.high, false, Role::Register, {}},
      // Two words of a memory: one known in full, one bit of the other.
      {"u.store_mem.__MEM_CELL[2][0]", made.low, false, Role::Register, {}},
      {"u.store_mem.__MEM_CELL[2][1]", made.high, false, Role::Register, {}},
      {"u.store_mem.__MEM_CELL[3][1]", made.high, false, Role::Register, {}},
      // Not a name a source has.
      {"u.9lives[0]", made.low, false, Role::Register, {}},
      // In the waveform only.
      {"u.v.deep", made.a, false, Role::Shown, {}},
      {"", made.a, false, Role::Register, {}},
  };
  request.bad = BoolExpr::And(made.high, made.a);
  request.comment = {"A hand-made trace."};
  // The input is 1, 1, 0 and 1 in the four steps; the count is 0, 1, 2 and 2.
  std::string testbench;
  EXPECT_FALSE(buildVcd(made.model, makeCountTrace(3), request, &testbench).empty());
  EXPECT_EQ(R"sv(// Written by kepler-formal.
// A hand-made trace.
//
// Replays the trace on the source design: drives the inputs step by step,
// starts the registers at their first values and records every signal in
// replay.vcd. It then tells whether the registers end as in the trace.
`timescale 1ns/1ns
module kepler_formal_replay;
  logic clk = 1'b0;
  always #5 clk = ~clk;
  logic a;
  logic [0:2] bus;
  logic [4:4] wide;
  top dut(.clk(clk), .a(a), .bus(bus), .wide(wide));
  int differences = 0;
  task differs(input string name);
    differences++;
    $display("kepler-formal replay: %s differs from the trace.", name);
  endtask
  initial begin
    $dumpfile("replay.vcd");
    $dumpvars(0, kepler_formal_replay);
    // Step 0.
    a = 1'b1;
    bus = 3'b010;
    wide = 1'b0;
    #1;
    // 1 register bit(s) have no name in the source: they start as the simulator leaves them.
    {>>{dut.up}} = 2'b00;
    dut.some[1:2] = 2'b00;
    dut.flag = 1'b0;
    {>>{dut.u.count}} = 2'b00;
    dut.u.part[5] = 1'b0;
    dut.u.part[3:2] = 2'b00;
    dut.u.store[2] = 2'b00;
    dut.u.store[3][1] = 1'b0;
    // Step 1.
    #9;
    wide = 1'b1;
    // Step 2.
    #10;
    a = 1'b0;
    bus = 3'b000;
    wide = 1'b0;
    // Step 3.
    #10;
    a = 1'b1;
    bus = 3'b010;
    // The last step, before the rising edge that samples it.
    #4;
    begin logic [1:0] seen; seen = {>>{dut.up}}; if (seen !== 2'b10) differs("dut.up"); end
    if (dut.some[1:2] !== 2'b10) differs("dut.some[1:2]");
    if (dut.flag !== 1'b1) differs("dut.flag");
    begin logic [1:0] seen; seen = {>>{dut.u.count}}; if (seen !== 2'b10) differs("dut.u.count"); end
    if (dut.u.part[5] !== 1'b1) differs("dut.u.part[5]");
    if (dut.u.part[3:2] !== 2'b10) differs("dut.u.part[3:2]");
    if (dut.u.store[2] !== 2'b10) differs("dut.u.store[2]");
    if (dut.u.store[3][1] !== 1'b1) differs("dut.u.store[3][1]");
    if (differences == 0) $display("kepler-formal replay: the simulation follows the trace.");
    else $display("kepler-formal replay: the simulation does not follow the trace.");
    #6;
    $finish;
  end
endmodule
)sv",
            testbench);

  // A trace that does not show the failure gets no testbench either.
  testbench = "untouched";
  EXPECT_EQ("", buildVcd(made.model, makeCountTrace(2), request, &testbench));
  EXPECT_EQ("untouched", testbench);

  // Nor does a top design whose name a source cannot have.
  request.top = "top level";
  EXPECT_FALSE(buildVcd(made.model, makeCountTrace(3), request, &testbench).empty());
  EXPECT_EQ("", testbench);

  // Without a clock the steps are still 10 ns apart, and without registers
  // there is nothing to start or to compare.
  request.top = "top";
  request.signals = {{"a", made.a, false, Role::Input, {}}};
  buildVcd(made.model, makeCountTrace(3), request, &testbench);
  EXPECT_EQ(std::string::npos, testbench.find("always")) << testbench;
  EXPECT_NE(std::string::npos,
            testbench.find("    // Step 0.\n    a = 1'b1;\n    #1;\n"
                           "    // Step 1.\n    #9;\n"
                           "    // Step 2.\n    #10;\n    a = 1'b0;\n"
                           "    // Step 3.\n    #10;\n    a = 1'b1;\n"
                           "    // The last step, before the rising edge that "
                           "samples it.\n    #4;\n"
                           "    if (differences == 0) "))
      << testbench;
}

namespace {

// A hand-made design for a comparison: the register `r`, which the input
// `rst` clears and which takes the input `d` otherwise, and the register
// `hold`, which nothing ever writes. Nine outputs `y` show `r`, inverted on
// request, and the output `z` shows `hold`.
SequentialDesignModel makeClearedModel(bool inverted) {
  SequentialDesignModel model;
  const SignalKey rstKey{{1}, {0}};
  const SignalKey dKey{{2}, {0}};
  const SignalKey regKey{{3}, {0}};
  const SignalKey holdKey{{4}, {0}};
  BoolExpr* reg = BoolExpr::Var(4);
  BoolExpr* hold = BoolExpr::Var(5);
  model.environmentInputs = {rstKey, dKey};
  model.stateBits = {regKey, holdKey};
  model.inputVarByKey = {{rstKey, 2}, {dKey, 3}, {regKey, 4}, {holdKey, 5}};
  model.displayNameByKey = {{rstKey, "rst[0]"},
                            {dKey, "d[0]"},
                            {regKey, "r"},
                            {holdKey, "hold"}};
  model.nextStateExprByStateKey = {
      {regKey, BoolExpr::And(BoolExpr::Not(BoolExpr::Var(2)), BoolExpr::Var(3))},
      {holdKey, hold}};
  for (size_t bit = 0; bit < 10; ++bit) {
    const SignalKey key{{10 + bit}, {0}};
    model.allObservedOutputs.push_back(key);
    model.displayNameByKey[key] =
        bit == 9 ? "z[0]" : "y[" + std::to_string(bit) + "]";
    model.observedOutputExprByKey[key] =
        bit == 9 ? hold : inverted ? BoolExpr::Not(reg) : reg;
  }
  return model;
}

}  // namespace

TEST_F(PropertyCheckTests, ComparisonWaveformShowsTheTwoDesigns) {
  const SequentialDesignModel first = makeClearedModel(false);
  const SequentialDesignModel second = makeClearedModel(true);
  ComparisonWaveformRequest request;
  request.designs = {{{&first, nullptr}, {&second, nullptr}}};
  for (size_t bit = 0; bit < 9; ++bit) {
    request.comparedOutputs.push_back("y[" + std::to_string(bit) + "]");
  }
  request.comparedOutputs.push_back("z[0]");
  request.resetPorts = {{"rst", true}};

  // One reset cycle, then the cycle of the difference. The reset port is
  // held active through the reset cycle and released after it, whatever the
  // trace says of it.
  KInductionResult::CounterexampleWitness witness;
  witness.badFrame = 0;
  witness.resetInputTrace = {{0, {{"rst[0]", false}, {"d[0]", true}}}};
  witness.inputTrace = {{0, {{"rst[0]", true}, {"d[0]", true}}},
                        {3, {{"d[0]", false}}}};
  for (const auto& output : request.comparedOutputs) {
    if (output != "z[0]") {
      witness.outputMismatches.push_back({output, false, true});
    }
  }
  std::string testbench = "untouched";
  const std::string vcd = buildComparisonVcd(request, witness, &testbench);
  // Without the elaborated designs there is no testbench.
  EXPECT_EQ("untouched", testbench);
  EXPECT_EQ(vcd.find("$version kepler-formal $end\n$comment\n"
                     "  The two designs differ at cycle 0. design1 is the "
                     "first design of the run and design2 the second.\n"
                     "  Output y[0] is 0 in design1 and 1 in design2.\n"),
            0u)
      << vcd;
  EXPECT_NE(vcd.find("  Output y[7] is 0 in design1 and 1 in design2.\n"
                     "  And 1 more output bit(s) differ.\n"
                     "  The first 1 clock period(s) are the reset cycles; "
                     "cycle 0 follows them.\n"
                     "  x is a value that is not known: a register starts as "
                     "x when the design gives it no first value.\n"),
            std::string::npos)
      << vcd;
  const Dump dump = readVcd(vcd);
  EXPECT_EQ((std::set<std::string>{
                "design1.rst [0]", "design1.d [0]", "design1.r", "design1.hold",
                "design1.y [8:0]", "design1.z [0]", "design2.rst [0]",
                "design2.d [0]", "design2.r", "design2.hold", "design2.y [8:0]",
                "design2.z [0]"}),
            dump.names);
  // The reset cycle: the registers are not known yet.
  EXPECT_EQ("1", dump.before("design1.rst [0]", edgeOf(0)));
  EXPECT_EQ("x", dump.before("design1.r", edgeOf(0)));
  EXPECT_EQ("xxxxxxxxx", dump.before("design2.y [8:0]", edgeOf(0)));
  // The cycle of the difference: the reset has cleared `r` in both designs.
  EXPECT_EQ("0", dump.before("design2.rst [0]", edgeOf(1)));
  EXPECT_EQ("0", dump.before("design1.r", edgeOf(1)));
  EXPECT_EQ("000000000", dump.before("design1.y [8:0]", edgeOf(1)));
  EXPECT_EQ("111111111", dump.before("design2.y [8:0]", edgeOf(1)));
  EXPECT_EQ("x", dump.before("design1.hold", edgeOf(1)));
  EXPECT_EQ("x", dump.before("design2.z [0]", edgeOf(1)));

  // A trace that names no output is shown when a compared output differs.
  witness.outputMismatches.clear();
  EXPECT_FALSE(buildComparisonVcd(request, witness).empty());
  request.comparedOutputs = {"z[0]"};
  EXPECT_EQ("", buildComparisonVcd(request, witness));

  // Without reset cycles the inputs follow the trace: here it clears `r`
  // itself, so the designs differ one cycle later. No waveform is written
  // for values the replay does not show.
  request.comparedOutputs = {"y[0]"};
  witness.resetInputTrace.clear();
  witness.badFrame = 1;
  witness.inputTrace = {{0, {{"rst[0]", true}}}, {1, {{"d[0]", true}}}};
  witness.outputMismatches = {{"y[0]", false, true}};
  const std::string later = buildComparisonVcd(request, witness);
  EXPECT_EQ(later.find("reset cycles"), std::string::npos) << later;
  EXPECT_EQ("111111111", readVcd(later).before("design2.y [8:0]", edgeOf(1)));
  witness.outputMismatches = {{"y[0]", true, false}};
  EXPECT_EQ("", buildComparisonVcd(request, witness));
  witness.outputMismatches = {{"no_such_output", false, true}};
  EXPECT_EQ("", buildComparisonVcd(request, witness));
}
// Every property named in `refused` is unsupported for the given reason and
// every cover has the status that `covers` gives. Of the others, an
// assumption is assumed, an assertion whose name ends in `_bad` fails and
// any other one is proved.
void expectByName(const std::map<std::string, Outcome>& outcomes,
                  const std::map<std::string, std::string>& refused,
                  const std::map<std::string, PropertyStatus>& covers = {}) {
  for (const auto& [name, outcome] : outcomes) {
    if (const auto reason = refused.find(name); reason != refused.end()) {
      EXPECT_STREQ("unsupported", propertyStatusName(outcome.status)) << name;
      EXPECT_NE(std::string::npos, outcome.detail.find(reason->second))
          << name << ": " << outcome.detail;
    } else if (const auto cover = covers.find(name); cover != covers.end()) {
      EXPECT_STREQ(propertyStatusName(cover->second), propertyStatusName(outcome.status))
          << name << ": " << outcome.detail;
    } else {
      const bool bad = name.size() > 4 && name.compare(name.size() - 4, 4, "_bad") == 0;
      EXPECT_STREQ(name.compare(0, 2, "m_") == 0 ? "assumed" : bad ? "failed" : "proved",
                   propertyStatusName(outcome.status))
          << name << ": " << outcome.detail;
    }
  }
  for (const auto& [name, reason] : refused) {
    EXPECT_EQ(1u, outcomes.count(name)) << name;
  }
  for (const auto& [name, status] : covers) {
    EXPECT_EQ(1u, outcomes.count(name)) << name;
  }
}

TEST_F(PropertyCheckTests, RecursiveProperties) {
  const auto outcomes = check(kRecursiveProperties, resetBy("rst", true, 1));
  EXPECT_EQ(82u, outcomes.size());
  expectByName(
      outcomes,
      {{"x_left", "is under a negation"},
       {"x_iff", "is under a negation"},
       {"x_open", "waits for one of its steps without a bound"},
       {"x_some", "waits for one of its steps without a bound"},
       {"x_vacuity", "not vacuous is read through its own name"},
       {"x_default", "or that are not given in order"}},
      {{"c_always", kCovered},
       {"c_until", kCovered},
       {"c_after", kCovered},
       {"c_none", kUnreachable}});
  // What never comes is shown by a loop without it.
  EXPECT_NE(std::string::npos, outcomes.at("r_live_bad").detail.find("Loop: cycle "));
  EXPECT_NE(std::string::npos, outcomes.at("r_stays_bad").detail.find("Loop: cycle "));

  const auto assumed = check(kRecursiveAssumption, resetBy("rst", true, 1));
  EXPECT_EQ(4u, assumed.size());
  expectByName(assumed, {});
  EXPECT_EQ(std::string::npos, assumed.at("r_other_bad").detail.find("could not be read"))
      << assumed.at("r_other_bad").detail;

  const auto ticks = check(kRecursiveAfterATick, resetBy("rst", true, 1));
  EXPECT_EQ(6u, ticks.size());
  expectByName(ticks, {});
}

TEST_F(PropertyCheckTests, RecursivePropertiesWithExchangedArguments) {
  const auto outcomes = check(kRecursiveExchange, resetBy("rst", true, 1));
  EXPECT_EQ(42u, outcomes.size());
  const char* fixed = "exchange arguments that are not values of one type";
  expectByName(
      outcomes,
      {{"x_const", fixed},
       {"x_let", fixed},
       {"x_types", fixed},
       {"x_given", fixed},
       {"x_inside", fixed},
       {"x_clock", fixed},
       {"x_parts", fixed},
       {"x_wide", "where the operator around one of them widens it"},
       {"x_pair", "whose innermost instance has arguments that no instance around it has"},
       {"x_long", "more than 128 instances inside one another"}},
      {{"c_turn", kCovered}});
}

TEST_F(PropertyCheckTests, ArgumentsAreCasts) {
  const auto outcomes = check(kArgumentCasts, resetBy("rst", true, 1));
  EXPECT_EQ(67u, outcomes.size());
  expectByName(outcomes, {});
}

// A typed argument of a `let` in the code of the design, where the frontend
// builds the logic: it is accepted when the frontend reads it as IEEE
// 1800-2017, 11.12 does.
const char* kLetArgumentsOfTheDesign = R"sv(
package lets;
  let twice(logic [3:0] a) = a + a;
endpackage
module top(input logic clk, input logic rst, input logic [1:0] x, input logic [1:0] y);
  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);
  let low2(logic [1:0] a) = a;
  let add0(logic [1:0] a) = a + 4'd0;
  let w4(logic [3:0] a) = a;
  let one(logic a) = a + 4'd0;
  // A plain signal, a receiver as wide as the argument, an argument as wide
  // as the formal argument, a single bit.
  wire [3:0] plain = add0(x);
  wire [1:0] same = low2(x + y);
  wire [3:0] wide = w4({2'b00, x} + {2'b00, y});
  wire [3:0] pkg = lets::twice({2'b00, x});
  wire [3:0] bit1 = one('1);
  // An untyped argument is put in as it is written.
  let any(a) = a;
  wire [3:0] pasted = any(x + y);
  // An assertion is read by the translator.
  let under4(logic [1:0] a) = (a + 4'd0) < 4'd4;
  h_plain: assert property (plain == {2'b00, x});
  h_same: assert property (same == 2'(x + y));
  h_wide: assert property (wide == 4'(x + y));
  h_pkg: assert property (pkg == 4'({2'b00, x} + {2'b00, x}));
  h_bit1: assert property (bit1 == 4'd1);
  h_pasted: assert property (pasted == 4'(x + y));
  h_inside: assert property (under4(x + y));
  always_comb h_now: assert (under4(x + y));
endmodule
)sv";

TEST_F(PropertyCheckTests, LetArgumentsInTheCodeOfTheDesign) {
  const auto outcomes = check(kLetArgumentsOfTheDesign, resetBy("rst", true, 1));
  EXPECT_EQ(8u, outcomes.size());
  expectByName(outcomes, {});

  // Refused where the frontend gives the argument another width: the sum is
  // not cut to the formal argument, or it is cut before it is put into a
  // wider one. No property of such a design gets a verdict.
  const char* reason =
      "an expression given to a typed argument of a `let` in the code of the design (";
  for (const std::string use :
       {"let low2(logic [1:0] a) = a; wire [3:0] v = low2(x + y);",
        "let add0(logic [1:0] a) = a + 4'd0; wire [3:0] v = add0(x + y);",
        "let w4(logic [3:0] a) = a; wire [3:0] v = w4(x + y);",
        "let w4(logic [3:0] a) = a; wire [3:0] v = w4('1);",
        "let low2(logic [1:0] a) = a; logic [3:0] v; always_comb v = low2(x - y);"}) {
    const auto refused = check(
        "module top(input logic clk, input logic rst,\n"
        "           input logic [1:0] x, input logic [1:0] y);\n"
        "  default clocking cb @(posedge clk); endclocking\n  " +
            use +
            "\n  r_reads: assert property (v == v);\n"
            "  r_other: assert property (x == x);\n"
            "endmodule\n",
        resetBy("rst", true, 1));
    EXPECT_EQ(2u, refused.size()) << use;
    expectByName(refused, {{"r_reads", reason}, {"r_other", reason}});
  }
}

TEST_F(PropertyCheckTests, SubroutineCallsOnAMatch) {
  const auto outcomes = check(kCallsOnAMatch, resetBy("rst", true, 1));
  EXPECT_EQ(13u, outcomes.size());
  const char* reason = "a subroutine call on a match of a sequence, other than a system "
                       "task that only writes a message";
  expectByName(outcomes, {{"x_function", reason}, {"x_switch", reason}},
               {{"c_cover", kCovered}});
  // The run names the tasks that it passed over.
  PropertyCheckStrategy strategy(load(kCallsOnAMatch), makeSvaPropertyTranslator(),
                                 Config::SolverType::KISSAT, SecEngine::Pdr,
                                 resetBy("rst", true, 1));
  std::map<std::string, std::vector<std::string>> calls;
  for (const auto& property : strategy.run(32).properties) {
    calls[property.name] = property.callsNotRun;
  }
  EXPECT_EQ(std::vector<std::string>{"$display"}, calls.at("k_print"));
  EXPECT_EQ((std::vector<std::string>{"$display", "$error"}), calls.at("k_two"));
  EXPECT_EQ(std::vector<std::string>{"show"}, calls.at("k_task"));
  EXPECT_EQ(std::vector<std::string>{"$fatal"}, calls.at("k_ends"));
  EXPECT_EQ(std::vector<std::string>{"$finish"}, calls.at("k_ends_bad"));
  EXPECT_EQ(std::vector<std::string>{"$stop"}, calls.at("k_halts"));
  EXPECT_EQ(std::vector<std::string>{"give_up"}, calls.at("k_gives_up"));
  EXPECT_TRUE(calls.at("x_function").empty());
}

// An assertion action control task changes which action blocks run, and no
// verdict (IEEE 1800-2017, 20.12): in an initial block it is passed over.
TEST_F(PropertyCheckTests, ActionControlTasksInAnInitialBlock) {
  const auto outcomes = check(R"sv(
module top(input logic clk, input logic a);
  initial begin $assertpassoff; $assertfailoff; $assertvacuousoff; end
  initial $assertcontrol(7);
  initial begin $assertpasson(0, top); $assertfailon; $assertnonvacuouson; end
  default clocking at_clk @(posedge clk); endclocking
  p_holds: assert property (a || !a) $display("pass");
  p_bad:   assert property (a) else $error("fail");
endmodule
)sv", SecResetSpec{});
  EXPECT_EQ(2u, outcomes.size());
  expectByName(outcomes, {});
}

TEST_F(PropertyCheckTests, ActionBlocksThatWriteAreNamed) {
  PropertyCheckStrategy strategy(load(kActionBlocksThatWrite), makeSvaPropertyTranslator(),
                                 Config::SolverType::KISSAT, SecEngine::Pdr,
                                 resetBy("rst", true, 1));
  std::map<std::string, std::vector<std::string>> writes;
  std::map<std::string, PropertyStatus> statuses;
  for (const auto& property : strategy.run(32).properties) {
    writes[property.name] = property.actionWrites;
    statuses[property.name] = property.status;
  }
  EXPECT_EQ((std::vector<std::string>{"misses", "seen"}), writes.at("w_sets"));
  EXPECT_EQ(std::vector<std::string>{"marks"}, writes.at("w_calls"));
  EXPECT_TRUE(writes.at("w_own").empty());
  EXPECT_EQ(std::vector<std::string>{"late"}, writes.at("w_now"));
  EXPECT_TRUE(writes.at("a_reads").empty());
  // The block of `w_sets` is not run: `seen` stays 0 for `a_reads`.
  EXPECT_EQ(kFailed, statuses.at("w_sets"));
  EXPECT_EQ(kProved, statuses.at("a_reads"));
}

TEST_F(PropertyCheckTests, AssignedFreeVariableOfAChecker) {
  const auto outcomes = check(kAssignedFreeVariable, resetBy("rst", true, 1));
  EXPECT_EQ(3u, outcomes.size());
  expectStatuses(outcomes, {{"top_u_driven_a_same", kProved},
                            {"top_u_driven_c_other", kUnreachable},
                            {"top_u_driven_c_loose", kCovered}});
}

TEST_F(PropertyCheckTests, FreeVariablesOfACheckerThatKeepOrStart) {
  const auto outcomes = check(kFreeVariablesOfACheckerThatKeepOrStart, SecResetSpec{});
  EXPECT_EQ(24u, outcomes.size());
  for (const std::string instance : {"top_u_h_", "top_u_g_"}) {
    const auto status = [&](const char* name) {
      const auto found = outcomes.find(instance + name);
      EXPECT_NE(outcomes.end(), found) << instance << name;
      return found == outcomes.end() ? kUnsupported : found->second.status;
    };
    EXPECT_EQ(kProved, status("r_keep")) << instance;
    EXPECT_EQ(kCovered, status("r_any")) << instance;
    EXPECT_EQ(kFailed, status("bad_k")) << instance;
    EXPECT_EQ(kProved, status("r_five")) << instance;
    EXPECT_EQ(kProved, status("s_first")) << instance;
    EXPECT_EQ(kCovered, status("s_later")) << instance;
    EXPECT_EQ(kFailed, status("bad_later")) << instance;
    EXPECT_EQ(kAssumed, status("m_u")) << instance;
    EXPECT_EQ(kProved, status("a_u")) << instance;
    EXPECT_EQ(kProved, status("i_u")) << instance;
    // What the declarations say about the values, as assumptions.
    EXPECT_EQ(kAssumed, status("k_constant")) << instance;
    EXPECT_EQ(kAssumed, status("w_initial_value")) << instance;
  }

  // A reset window begins with the start state, where the initial value
  // holds as well.
  const auto window = check(kFreeVariablesOfACheckerThatKeepOrStart, resetBy("rst", true, 1));
  EXPECT_EQ(24u, window.size());
  for (const std::string instance : {"top_u_h_", "top_u_g_"}) {
    EXPECT_EQ(kAssumed, window.at(instance + "w_initial_value").status) << instance;
    EXPECT_EQ(kProved, window.at(instance + "r_keep").status) << instance;
    EXPECT_EQ(kFailed, window.at(instance + "bad_k").status) << instance;
    EXPECT_EQ(kProved, window.at(instance + "r_five").status) << instance;
    EXPECT_EQ(kProved, window.at(instance + "a_u").status) << instance;
  }
}

TEST_F(PropertyCheckTests, OutputsOfAChecker) {
  const auto outcomes = check(kOutputsOfAChecker, SecResetSpec{});
  expectStatuses(outcomes, {{"top_u_s_a_in", kProved},
                            // The initial value written at the port.
                            {"o_first", kProved},
                            {"o_now", kProved},
                            {"o_step", kProved},
                            {"o_hold", kProved},
                            {"o_late", kProved},
                            {"bad_o", kFailed},
                            {"o_start", kCovered},
                            {"o_other", kUnreachable}});
}

TEST_F(PropertyCheckTests, CheckerInstancesInsideProcedures) {
  const auto outcomes = check(kCheckersInsideProcedures, SecResetSpec{});
  EXPECT_EQ(41u, outcomes.size());
  expectByName(outcomes, {},
               {// In a block without a clock, the run that a change of `a`
                // makes reaches the instance where the new `a[0]` is 1; its
                // attempt begins at the tick that samples the old one.
                {"top_u_comb_q_v", kFailed},
                // Outside a procedure every assertion is tried in every step.
                {"top_u_out_p_le", kFailed},
                {"top_u_out_p_eq", kCovered},
                {"top_u_out_p_9", kCovered},
                {"top_u_out_p_now", kFailed},
                {"top_u_out_u_n_n_v", kFailed},
                // Under the condition around the instance.
                {"top_u_plain_p_eq", kCovered},
                {"top_u_plain_p_9", kUnreachable},
                {"top_u_auto_bad_lt", kFailed},
                {"top_u_auto_u_8", kUnreachable},
                {"top_u_two_p_eq", kCovered},
                {"top_u_two_p_9", kUnreachable},
                // One assertion for each turn of the loop.
                {"top_u_loop_bad_lt_0", kFailed},
                {"top_u_loop_bad_lt_1", kFailed},
                {"top_u_loop_bad_lt_2", kFailed},
                {"top_u_loop_u_8_0", kUnreachable},
                {"top_u_loop_u_8_1", kUnreachable},
                {"top_u_loop_u_8_2", kUnreachable},
                // Tried once, in the first step.
                {"top_u_init_q_v", kFailed},
                {"top_u_init_q_now", kFailed}});
}

TEST_F(PropertyCheckTests, InferredArgumentsOfACheckerInAProcedure) {
  const auto outcomes = check(kInferredArgumentsOfACheckerInAProcedure, SecResetSpec{});
  expectStatuses(outcomes, {{"top_u_ctx_x_v", kProved},
                            {"top_u_ctx_bad_w", kFailed},
                            {"top_u_ctx_x_off", kUnreachable},
                            {"top_u_ctx_x_on", kCovered}});
}

TEST_F(PropertyCheckTests, EndPointsInADisableCondition) {
  const std::map<std::string, std::string> refused = {
      {"x_no_clock", "`triggered` outside the body of the property, on a sequence without a "
                     "clocking event of its own"}};
  const auto outcomes = check(kEndPointsOutsideTheBody, resetBy("rst", true, 1));
  EXPECT_EQ(24u, outcomes.size());
  expectByName(outcomes, refused, {{"e_never", kUnreachable}, {"e_cover", kCovered}});

  const auto twoClocks = check(kEndPointsOutsideTheBodyOnTwoClocks, resetBy("rst", true, 1));
  EXPECT_EQ(6u, twoClocks.size());
  expectByName(twoClocks, {});

  const auto otherEdge = check(kEndPointsOnTheOtherEdge, resetBy("rst", true, 1));
  EXPECT_EQ(7u, otherEdge.size());
  expectByName(otherEdge, {{"o_never", "not the one in force where it is read"}},
               {{"o_none", kUnreachable}, {"o_cover", kCovered}});
}

TEST_F(PropertyCheckTests, EndPointsInTheConditionOfAClock) {
  const std::map<std::string, std::string> refused = {
      {"x_no_clock", "on a sequence without a clocking event of its own, which the standard "
                     "asks for there (IEEE 1800-2017, 16.9.3)"},
      {"x_signal", "`triggered` as the signal of a clocking event"},
      {"x_edge", "`triggered` as the signal of a clocking event"},
      {"x_accept", "`triggered` in the condition of `accept_on`"},
      {"x_reject", "`triggered` in the condition of `sync_reject_on`"},
      {"x_other", "not the one in force where it is read"},
      {"x_mixed", "not the one in force where it is read"},
      {"x_mixed_off", "not the one in force where it is read"},
      {"x_block", "a block reads it as it runs"},
      {"x_waits", "a block that waits for a sequence or for a named event"}};
  const std::map<std::string, PropertyStatus> covers = {
      {"g_none", kUnreachable}, {"g_two", kCovered},   {"g_both_some", kCovered},
      {"g_other", kUnreachable}, {"d_none", kUnreachable}, {"d_some", kCovered},
      {"g_cross", kCovered}};
  for (const SecEngine engine : {SecEngine::Pdr, SecEngine::KInduction}) {
    const auto outcomes = check(kEndPointsInAClockCondition, resetBy("rst", true, 1), engine);
    EXPECT_EQ(31u, outcomes.size());
    expectByName(outcomes, refused, covers);
  }
}

TEST_F(PropertyCheckTests, CaseExpressionsOfDifferentWidths) {
  const auto outcomes = check(kCaseWidths, resetBy("rst", true, 1));
  EXPECT_EQ(14u, outcomes.size());
  expectByName(outcomes, {});
}

// Changes of clock as the standard reads them. clk2 is read by the properties
// only, so it may stop for ever. q is set by a at a tick of clk and stays; c
// is never 1 at a tick of clk2.
const char* kChangesOfClock = R"sv(
module top(input logic clk, input logic clk2, input logic rst, input logic a,
           input logic b, input logic c, output logic q);
  always_ff @(posedge clk) q <= rst ? 1'b0 : (q | a);

  // After |=> the right side begins one step after the match and waits for
  // its own clock by its own strength: a strong one is violated when clk2
  // stops; a weak one holds. q is set by then; after |-> the tick of clk2
  // can come in the step of a.
  n_strong_bad: assert property (@(posedge clk) disable iff (rst)
                                 a |=> @(posedge clk2) strong(b || !b));
  n_some_bad:   assert property (@(posedge clk) disable iff (rst)
                                 a |=> @(posedge clk2) s_eventually (b || !b));
  n_weak:       assert property (@(posedge clk) disable iff (rst)
                                 a |=> @(posedge clk2) (b || !b));
  n_after:      assert property (@(posedge clk) disable iff (rst)
                                 a |=> @(posedge clk2) q);
  n_same_bad:   assert property (@(posedge clk) disable iff (rst)
                                 a |-> @(posedge clk2) q);
  // The same after #=#.
  n_followed_bad: assert property (@(posedge clk) disable iff (rst)
                                   a |-> ((b || !b) #=# @(posedge clk2) strong(b || !b)));
  n_followed:   assert property (@(posedge clk) disable iff (rst)
                                 a |-> ((b || !b) #=# @(posedge clk2) (b || !b)));

  // A part under clk2 that begins on a clock of its own does not wait for
  // clk2: a is read at the tick of clk where the left side matched.
  o_plain:      assert property (@(posedge clk) disable iff (rst)
                                 a |-> @(posedge clk2) (@(posedge clk) a));
  o_strong:     assert property (@(posedge clk) disable iff (rst)
      a |-> @(posedge clk2) strong(@(posedge clk) a ##1 @(posedge clk) q));
  o_weak:       assert property (@(posedge clk) disable iff (rst)
      a |-> @(posedge clk2) weak(@(posedge clk) a ##1 @(posedge clk) q));
  // Without a clock of its own it is read at a tick of clk2.
  o_outer_bad:  assert property (@(posedge clk) disable iff (rst)
                                 a |-> @(posedge clk2) a);
  // Such a part beside one that begins on clk2 is followed in an assertion
  // and in a cover.
  o_beside:     assert property (@(posedge clk) disable iff (rst)
                                 a |-> @(posedge clk2) ((b || !b) and @(posedge clk) a));
  c_beside:     cover property (@(posedge clk)
                                a |-> @(posedge clk2) ((b || !b) and @(posedge clk) a));

  // Not translated: a repetition and a first_match of a sequence on two
  // clocks, and a property that begins on two clocks.
  x_repeat:     assert property (@(posedge clk) disable iff (rst)
                                 a |-> (@(posedge clk) b ##1 @(posedge clk2) b)[*2]);
  x_first:      assert property (@(posedge clk) disable iff (rst)
                                 a |-> first_match(@(posedge clk) b ##1 @(posedge clk2) b));
  x_two:        assert property (@(posedge clk) disable iff (rst)
                                 (a |-> b) and (@(posedge clk2) (a |-> b)));

  // |=> with no clock inside its two sides: the wait for the next tick of
  // clk2 is part of its left side, so nothing is owed when clk2 stops. #=#
  // asks for that tick.
  i_next:       assert property (@(posedge clk) disable iff (rst)
                                 a |-> @(posedge clk2) ((b || !b) |=> strong(b || !b)));
  i_whole:      assert property (@(posedge clk) disable iff (rst)
      a |-> ((a && !a) or @(posedge clk2) ((b || !b) |=> strong(b || !b))));
  i_followed_bad: assert property (@(posedge clk) disable iff (rst)
                                   a |-> @(posedge clk2) ((b || !b) #=# strong(b || !b)));

  // Aborts next to a change of clock. An asynchronous one is watched from
  // the step where the attempt reaches it, before the first tick of clk2
  // too. A synchronous one reads c at the ticks of the clock it is written
  // under, and its operand does not wait for that clock.
  m_c:          assume property (@(posedge clk2) !c);
  r_reject_bad: assert property (@(posedge clk) disable iff (rst)
                                 a |-> @(posedge clk2) reject_on(c) (b || !b));
  r_next_bad:   assert property (@(posedge clk) disable iff (rst)
                                 a |=> @(posedge clk2) reject_on(c) (b || !b));
  r_sync:       assert property (@(posedge clk) disable iff (rst)
      a |-> @(posedge clk2) sync_reject_on(c) ((b || !b) ##1 (b || !b)));
  r_sync_outer_bad: assert property (@(posedge clk) disable iff (rst)
      a |-> sync_reject_on(c) @(posedge clk2) ((b || !b) ##1 (b || !b)));
  r_sync_own:   assert property (@(posedge clk) disable iff (rst)
                                 a |-> @(posedge clk2) sync_reject_on(c) @(posedge clk) a);
endmodule
)sv";

TEST_F(PropertyCheckTests, ChangesOfClockInProperties) {
  const auto outcomes = check(kChangesOfClock, resetBy("rst", true, 2));
  EXPECT_EQ(25u, outcomes.size());
  const char* twoClocks = "the standard lets only ##0 and ##1 join sequences of different "
                          "clocks (IEEE 1800-2017, 16.13.1)";
  expectByName(outcomes,
               {{"x_repeat", twoClocks},
                {"x_first", twoClocks},
                {"x_two", "the standard asks that a property begins on one clock only (IEEE "
                          "1800-2017, 16.16)"}},
               {{"c_beside", kCovered}});
}

// An abort operator around a first_match that is inside intersect or within.
const char* kAbortAroundFirstMatch = R"sv(
module top(input logic clk, input logic rst, input logic a, input logic b,
           input logic c, output logic q);
  always_ff @(posedge clk) q <= rst ? 1'b0 : a;
  default clocking cb @(posedge clk); endclocking
  x_accept: assert property (a |-> accept_on(c) strong(first_match(##[1:6] b) intersect ##3 1'b1));
  x_reject: assert property (
      a |-> not reject_on(c) not strong(first_match(##[1:6] b) intersect ##3 1'b1));
  x_sync:   assert property (
      a |-> sync_accept_on(c) weak(first_match(##[1:6] b) intersect ##3 1'b1));
  x_within: assert property (
      a |-> accept_on(c) strong(first_match(##[1:2] b) within (1'b1 ##4 1'b1)));
  x_cover:  cover property (accept_on(c) strong(first_match(##[1:6] b) intersect ##3 1'b1));
  // Without the abort the sequence is read: b need not come in the third
  // step first.
  p_plain_bad: assert property (a |-> strong(first_match(##[1:6] b) intersect ##3 1'b1));
  // The abort is read around the same operator without first_match, and
  // around a first_match outside it.
  p_no_first: assert property (a |-> accept_on(c) weak((##[1:6] (b || !b)) intersect ##3 1'b1));
  p_no_first_bad: assert property (a |-> accept_on(c) strong((##[1:6] b) intersect ##3 1'b1));
  p_outside:  assert property (a |-> accept_on(c) weak(first_match(##[1:6] (b || !b))));
endmodule
)sv";

TEST_F(PropertyCheckTests, AbortAroundFirstMatchInsideIntersect) {
  const auto outcomes = check(kAbortAroundFirstMatch, resetBy("rst", true, 1));
  EXPECT_EQ(9u, outcomes.size());
  const char* reason =
      "an abort operator around `first_match` inside `intersect` or `within` is not supported";
  expectByName(outcomes, {{"x_accept", reason},
                          {"x_reject", reason},
                          {"x_sync", reason},
                          {"x_within", reason},
                          {"x_cover", reason}});
}

// What makes a success more than a vacuous one under an abort operator. q
// stays 0 after the reset, so `q |-> c` holds only vacuously.
const char* kNotVacuousUnderAbort = R"sv(
module top(input logic clk, input logic rst, input logic a, input logic b,
           input logic c, input logic d, input logic en, output logic q);
  always_ff @(posedge clk) q <= rst ? 1'b0 : q;
  default clocking cb @(posedge clk); endclocking
  // The operand holds from its first step on, and what makes it more than
  // vacuous is d in the next step, which is the abort condition too. The
  // operand is not vacuous on the trace as it is, and it is decided before
  // the abort condition holds (IEEE 1800-2017, F.5.3.3).
  c_plain:  cover property ((q |-> c) or (nexttime (d |-> c)));
  c_abort:  cover property (accept_on (d) ((q |-> c) or (nexttime (d |-> c))));
  c_reject: cover property (reject_on (d) ((q |-> c) or (nexttime (d |-> c))));
  c_sync:   cover property (sync_accept_on (d) ((q |-> c) or (nexttime (d |-> c))));
  // An operand that holds only vacuously stays so under the abort.
  c_never:  cover property (accept_on (d) (q |-> c));
  // The same two as assertions: the report tells them apart.
  v_abort:  assert property (accept_on (d) ((q |-> c) or (nexttime (d |-> c))));
  v_never:  assert property (accept_on (d) (q |-> c));
  // An operator that reads a later tick is not vacuous only when that tick
  // comes: on a clock that may stop the hit shows it.
  g_next:   cover property (@(posedge clk iff en) nexttime (q || a));
  g_range:  cover property (@(posedge clk iff en) always [2:3] (q || a));
  g_abort:  cover property (@(posedge clk iff en) accept_on (d) nexttime (q || a));
  g_impl:   cover property (@(posedge clk iff en) accept_on (d) (a |=> b));
  // On a clock that never stops it always comes, and an operator may read
  // no later tick.
  c_next:   cover property (nexttime (q || a));
  c_now:    cover property (@(posedge clk iff en) nexttime [0] (q || a));
endmodule
)sv";

TEST_F(PropertyCheckTests, NotVacuousUnderAnAbortOperator) {
  const auto outcomes = check(kNotVacuousUnderAbort, resetBy("rst", true, 1));
  EXPECT_EQ(13u, outcomes.size());
  expectByName(outcomes, {},
               {{"c_plain", kCovered},
                {"c_abort", kCovered},
                {"c_reject", kCovered},
                {"c_sync", kCovered},
                {"c_never", kUnreachable},
                {"g_next", kCovered},
                {"g_range", kCovered},
                {"g_abort", kCovered},
                {"g_impl", kCovered},
                {"c_next", kCovered},
                {"c_now", kCovered}});
  ASSERT_EQ(1u, outcomes.count("v_abort"));
  ASSERT_EQ(1u, outcomes.count("v_never"));
  EXPECT_EQ(std::optional<bool>(false), outcomes.at("v_abort").vacuous);
  EXPECT_EQ(std::optional<bool>(true), outcomes.at("v_never").vacuous);
}

// What makes an attempt not vacuous counts the events of the clock of each
// part (IEEE 1800-2017, 16.14.8, 16.13.2). `once` gives its clock one tick
// after the reset and `twice` two, so an event that a rule asks for may
// never come: the property then holds, and only vacuously.
const char* kNotVacuousOnAClockThatStops = R"sv(
module top(input logic clk, input logic rst, input logic a, input logic b);
  logic q;
  logic [1:0] cnt;
  always_ff @(posedge clk) q <= rst ? 1'b0 : a;
  always_ff @(posedge clk) cnt <= rst ? 2'd0 : (cnt == 2'd3 ? cnt : cnt + 2'd1);
  wire once = cnt == 2'd0;
  wire twice = cnt <= 2'd1;
  default disable iff (rst);
  // One more tick of the clock of the property.
  o_next:    cover property (@(posedge clk iff once) nexttime a);
  t_next:    cover property (@(posedge clk iff twice) nexttime a);
  t_next2:   cover property (@(posedge clk iff twice) nexttime [2] a);
  o_impl:    cover property (@(posedge clk iff once) a |=> (b or always b));
  t_impl:    cover property (@(posedge clk iff twice) a |=> (b or always b));
  o_range:   cover property (@(posedge clk iff once) always [1:2] a);
  t_range:   cover property (@(posedge clk iff twice) always [1:2] a);
  t_strong:  cover property (@(posedge clk iff twice) s_always [1:2] a);
  o_some:    cover property (@(posedge clk iff once) s_eventually [1:2] a);
  t_some:    cover property (@(posedge clk iff twice) s_eventually [1:2] a);
  o_now:     cover property (@(posedge clk iff once) always [0:1] a);
  // A part that is not a sequence, on a clock of its own.
  g_none:    cover property (@(posedge clk) a |=> @(posedge clk iff once) always !q);
  g_some:    cover property (@(posedge clk) a |=> @(posedge clk iff twice) always q);
  g_now:     cover property (@(posedge clk) a |-> @(posedge clk iff once) always !q);
  g_late:    cover property (@(posedge clk) (a && cnt != 2'd0) |->
                             @(posedge clk iff once) always !q);
  g_if:      cover property (@(posedge clk) (cnt == 2'd0) |-> @(posedge clk iff once) if (a) b);
  g_if_late: cover property (@(posedge clk) (cnt != 2'd0) |-> @(posedge clk iff once) if (a) b);
  // A sequence is never vacuous (16.14.8), so neither is an `or` with one.
  g_or:      cover property (@(posedge clk) (cnt != 2'd0) |->
                             @(posedge clk iff once) (b or always b));
  // The tick after `|=>` or `#=#` is one of the clock of the right side.
  g_fb_none: cover property (@(posedge clk) a #=# @(posedge clk iff once) (q || !q));
  g_fb_some: cover property (@(posedge clk) a #=# @(posedge clk iff twice) (q || !q));
  // A right side that begins on two clocks: the standard names no such tick.
  x_parts:   cover property (@(posedge clk iff twice) a |=>
                             ((@(posedge clk) always b) or
                              (@(posedge clk iff once) always b)));
  // The report of a proof tells the two apart.
  v_once:    assert property (@(posedge clk iff once) a |=> (q || !q));
  v_twice:   assert property (@(posedge clk iff twice) a |=> (q || !q));
  v_part_once:  assert property (@(posedge clk) a |=> @(posedge clk iff once) (q || !q));
  v_part_twice: assert property (@(posedge clk) a |=> @(posedge clk iff twice) (q || !q));
endmodule
)sv";

// The same on a second clock of the design, which never stops.
const char* kNotVacuousOnAnotherDesignClock = R"sv(
module top(input logic clk, input logic clk2, input logic rst, input logic a,
           output logic q, output logic p);
  always_ff @(posedge clk) q <= rst ? 1'b0 : a;
  always_ff @(posedge clk2) p <= rst ? 1'b0 : q;
  default disable iff (rst);
  c_always:      cover property (@(posedge clk) a |=> @(posedge clk2) always !p);
  c_always_none: cover property (@(posedge clk) (a && !a) |=> @(posedge clk2) always !p);
  c_inner:       cover property (@(posedge clk) a |-> @(posedge clk2) (q |-> p));
  c_inner_none:  cover property (@(posedge clk) a |-> @(posedge clk2) ((q && !q) |-> p));
  c_next:        cover property (@(posedge clk) a |-> @(posedge clk2) nexttime p);
  v_inner:       assert property (@(posedge clk) a |-> @(posedge clk2) ((q && !q) |-> p));
  v_some:        assert property (@(posedge clk) a |-> @(posedge clk2) (q |-> (p || !p)));
endmodule
)sv";

TEST_F(PropertyCheckTests, NotVacuousOnAClockOfThePart) {
  const auto outcomes = check(kNotVacuousOnAClockThatStops, resetBy("rst", true, 1));
  EXPECT_EQ(25u, outcomes.size());
  expectByName(outcomes,
               {{"x_parts", "the right side begins on more than one clock, where the "
                            "standard does not say which event that is (IEEE 1800-2017, "
                            "16.14.8)"}},
               {{"o_next", kUnreachable},
                {"t_next", kCovered},
                {"t_next2", kUnreachable},
                {"o_impl", kUnreachable},
                {"t_impl", kCovered},
                {"o_range", kUnreachable},
                {"t_range", kCovered},
                {"t_strong", kUnreachable},
                {"o_some", kUnreachable},
                {"t_some", kCovered},
                {"o_now", kCovered},
                {"g_none", kUnreachable},
                {"g_some", kCovered},
                {"g_now", kCovered},
                {"g_late", kUnreachable},
                {"g_if", kCovered},
                {"g_if_late", kUnreachable},
                {"g_or", kCovered},
                {"g_fb_none", kUnreachable},
                {"g_fb_some", kCovered},
                {"v_once", kProved},
                {"v_twice", kProved},
                {"v_part_once", kProved},
                {"v_part_twice", kProved}});
  EXPECT_EQ(std::optional<bool>(true), outcomes.at("v_once").vacuous);
  EXPECT_EQ(std::optional<bool>(false), outcomes.at("v_twice").vacuous);
  EXPECT_EQ(std::optional<bool>(true), outcomes.at("v_part_once").vacuous);
  EXPECT_EQ(std::optional<bool>(false), outcomes.at("v_part_twice").vacuous);

  const auto clocks = check(kNotVacuousOnAnotherDesignClock, resetBy("rst", true, 1));
  EXPECT_EQ(7u, clocks.size());
  expectByName(clocks, {},
               {{"c_always", kCovered},
                {"c_always_none", kUnreachable},
                {"c_inner", kCovered},
                {"c_inner_none", kUnreachable},
                {"c_next", kCovered},
                {"v_inner", kProved},
                {"v_some", kProved}});
  // A hit of `always` is a trace without an end.
  EXPECT_NE(std::string::npos, clocks.at("c_always").detail.find("Loop: cycle "));
  EXPECT_EQ(std::optional<bool>(true), clocks.at("v_inner").vacuous);
  EXPECT_EQ(std::optional<bool>(false), clocks.at("v_some").vacuous);
}

// Covers of parts on two clocks. `and` and `or` of parts that begin on
// different clocks join two properties (IEEE 1800-2017, 16.13.2): in a cover
// each side is strong on its own (16.12.2), and a clock written in front of
// them goes on each side (Annex F.5.1.2). A clock written on each operand of
// `or`, `intersect` or `first_match`, or on neighbours joined by ##1, is the
// same as one written in front of them (Annex F.5.1.1).
const char* kCoversOnTwoClocks = R"sv(
module top(input logic clk, input logic clk2, input logic rst, input logic a,
           input logic b, input logic c, output logic q, output logic r);
  always_ff @(posedge clk) q <= rst ? 1'b0 : (q | a);
  always_ff @(posedge clk2) r <= rst ? 1'b0 : b;
  wire never = q & !q;
  default disable iff (rst);
  // Two properties side by side.
  c_or_hit:       cover property (@(posedge clk) a |-> ((@(posedge clk) b) or (@(posedge clk2) c)));
  c_and_hit:      cover property (@(posedge clk)
                                  a |-> ((@(posedge clk) b) and (@(posedge clk2) c)));
  c_or_one_hit:   cover property (@(posedge clk)
                                  a |-> ((@(posedge clk) never) or (@(posedge clk2) c)));
  c_and_never:    cover property (@(posedge clk)
                                  a |-> ((@(posedge clk) never) and (@(posedge clk2) c)));
  c_or_never:     cover property (@(posedge clk)
                                  a |-> ((@(posedge clk) never) or (@(posedge clk2) never)));
  c_same_never:   cover property (@(posedge clk)
                                  a |-> ((@(posedge clk) !a) or (@(posedge clk2) never)));
  c_next_hit:     cover property (@(posedge clk) a |=> (b or (@(posedge clk2) c)));
  c_next_never:   cover property (@(posedge clk) a |=> (!q or (@(posedge clk2) never)));
  c_nexttime_hit: cover property (@(posedge clk) nexttime (b or (@(posedge clk2) c)));
  c_until_hit:    cover property (@(posedge clk) a until (b and (@(posedge clk2) c)));
  // Each side changes its clock.
  c_two_hit:      cover property (@(posedge clk) (a ##1 @(posedge clk2) b) or
                                                 (c ##1 @(posedge clk2) never));
  c_two_never:    cover property (@(posedge clk) (a ##1 @(posedge clk2) never) or
                                                 (c ##1 @(posedge clk2) never));
  c_two_and_never: cover property (@(posedge clk) (a ##1 @(posedge clk2) b) and
                                                  (c ##1 @(posedge clk2) never));
  // A clock in front of the two.
  c_front_hit:    cover property (@(posedge clk)
                                  a |=> (@(posedge clk2) (b and (@(posedge clk) c))));
  c_front_never:  cover property (@(posedge clk)
                                  a |=> (@(posedge clk2) (b and (@(posedge clk) !q))));
  c_front_or_hit: cover property (@(posedge clk)
                                  a |=> (@(posedge clk2) (never or (@(posedge clk) c))));
  c_beside_never: cover property (@(posedge clk)
                                  a |-> @(posedge clk2) ((b || !b) and @(posedge clk) !a));
  // A sequence inside a property under a clock is strong in a cover as well.
  c_under_hit:    cover property (@(posedge clk) a |=> @(posedge clk2) (b |-> ##[1:$] c));
  c_under_never:  cover property (@(posedge clk) a |=> @(posedge clk2) (b |-> ##[1:$] never));
  c_under_if_never: cover property (@(posedge clk)
                                    a |=> @(posedge clk2) (if (b) ##[1:$] never));
  // The same clock on each operand of a sequence operator.
  s_or_hit:       cover property (@(posedge clk)
                                  a ##1 ((@(posedge clk2) b ##1 c) or (@(posedge clk2) never)));
  s_or_never:     cover property (@(posedge clk)
      a ##1 ((@(posedge clk2) never ##1 c) or (@(posedge clk2) never)));
  s_int_hit:      cover property (@(posedge clk)
      a ##1 ((@(posedge clk2) b ##1 c) intersect (@(posedge clk2) c ##1 b)));
  s_int_never:    cover property (@(posedge clk)
      a ##1 ((@(posedge clk2) b ##1 c) intersect (@(posedge clk2) c)));
  s_first_hit:    cover property (@(posedge clk)
      a ##1 (first_match(@(posedge clk2) 1 ##[1:2] 1) intersect (@(posedge clk2) 1 ##1 1)));
  s_first_never:  cover property (@(posedge clk)
      a ##1 (first_match(@(posedge clk2) 1 ##[1:2] 1) intersect (@(posedge clk2) 1 ##2 1)));
  s_join_hit:     cover property (@(posedge clk)
                                  a ##1 (@(posedge clk2) b[*0:1]) ##1 (@(posedge clk2) c));
  s_join_never:   cover property (@(posedge clk)
                                  a ##1 (@(posedge clk2) b[*0:1]) ##1 (@(posedge clk2) never));
  s_or_ok:        assert property (@(posedge clk)
                                   a |=> ((@(posedge clk2) r ##1 1) or (@(posedge clk2) !r)));
  s_or_bad:       assert property (@(posedge clk)
                                   a |=> ((@(posedge clk2) b ##1 1) or (@(posedge clk2) c)));
  s_int_ok:       assert property (@(posedge clk)
      a |=> ((@(posedge clk2) 1 ##1 1) intersect (@(posedge clk2) (b || !b) ##1 1)));
  s_int_bad:      assert property (@(posedge clk)
      a |=> ((@(posedge clk2) b ##1 1) intersect (@(posedge clk2) 1 ##1 c)));
  s_left_bad:     assert property (@(posedge clk)
      a ##1 ((@(posedge clk2) b ##1 c) or (@(posedge clk2) c)) |-> @(posedge clk2) never);
  s_left_ok:      assert property (@(posedge clk)
      a ##1 ((@(posedge clk2) never ##1 c) or (@(posedge clk2) never)) |-> @(posedge clk2) never);
  // The leading clock of such a sequence is its own, not the one in front.
  s_lead_bad:     assert property (@(posedge clk)
                                   (@(posedge clk2) b) intersect (@(posedge clk2) c));
  l_not_bad:      assert property (@(posedge clk)
      not ((@(posedge clk2) b) intersect (@(posedge clk2) c)));
  l_not_ok:       assert property (@(posedge clk)
      not ((@(posedge clk2) b) intersect (@(posedge clk2) !b)));
  l_lhs_bad:      assert property (@(posedge clk)
      (@(posedge clk2) b) intersect (@(posedge clk2) c) |-> never);
  l_lhs_ok:       assert property (@(posedge clk)
      (@(posedge clk2) b) intersect (@(posedge clk2) c) |-> @(posedge clk2) (b && c));
  l_next_bad:     assert property (@(posedge clk)
      (@(posedge clk2) b) intersect (@(posedge clk2) c) |=> never);
  l_next_ok:      assert property (@(posedge clk)
      (@(posedge clk2) b) intersect (@(posedge clk2) c) |=> @(posedge clk2) r);
  l_first_bad:    assert property (@(posedge clk)
      not first_match((@(posedge clk2) b) intersect (@(posedge clk2) c)));
  l_cov_hit:      cover property (@(posedge clk)
      not ((@(posedge clk2) b) intersect (@(posedge clk2) c)));
  l_cov_never:    cover property (@(posedge clk)
      not ((@(posedge clk2) b) intersect (@(posedge clk2) (b || !b))) and (@(posedge clk2) b));
  // `and` and `within` also count ticks of the clock around them, and the
  // standard lets no other operator join sequences of two clocks.
  x_and:          cover property (@(posedge clk)
                                  a ##1 ((@(posedge clk2) b ##1 c) and (@(posedge clk2) c)));
  x_within:       cover property (@(posedge clk)
                                  a ##1 ((@(posedge clk2) b) within (@(posedge clk2) c ##1 c)));
  x_other:        cover property (@(posedge clk)
      a ##1 ((@(posedge clk2) b ##1 c) intersect (@(posedge clk) c ##1 b)));
  x_delay:        cover property (@(posedge clk)
                                  a ##1 ((@(posedge clk2) b) ##2 (@(posedge clk2) c)));
  x_mixed:        assert property (@(posedge clk)
                                   not ((@(posedge clk2) b) intersect (@(posedge clk) c)));
endmodule
)sv";

// The clock event after `|=>` or `#=#` is an event of the one clock that
// the right side begins on (IEEE 1800-2017, 16.14.8, 16.16.1), also when
// that clock is written under an operator or the right side changes clock
// later. With two such clocks, of which one may stop, the standard names no
// event.
const char* kNotVacuousOnTheLeadingClock = R"sv(
module top(input logic clk, input logic rst, input logic a, input logic b);
  logic [1:0] cnt;
  always_ff @(posedge clk) cnt <= rst ? 2'd0 : (cnt == 2'd3 ? cnt : cnt + 2'd1);
  wire once = cnt == 2'd0;
  wire twice = cnt <= 2'd1;
  default disable iff (rst);
  // The property is on a clock that stops.
  d_clk_hit:      cover property (@(posedge clk iff twice) (a ##[0:1] a) |=> (@(posedge clk) b));
  d_clk_once_hit: cover property (@(posedge clk iff once) (a ##[0:1] a) |=> (@(posedge clk) b));
  d_seq_hit:      cover property (@(posedge clk iff twice)
                                  (a ##[0:1] a) |=> (b ##1 @(posedge clk) b));
  d_seq_never:    cover property (@(posedge clk iff once)
                                  (a ##[0:1] a) |=> (b ##1 @(posedge clk) b));
  d_weak_hit:     cover property (@(posedge clk iff twice)
                                  (a ##[0:1] a) |=> weak(b ##1 @(posedge clk) b));
  d_weak_never:   cover property (@(posedge clk iff once)
                                  (a ##[0:1] a) |=> weak(b ##1 @(posedge clk) b));
  d_if_hit:       cover property (@(posedge clk iff twice)
                                  a |=> (if (b) (@(posedge clk) b) else a));
  d_if_never:     cover property (@(posedge clk iff once)
                                  a |=> (if (b) (@(posedge clk) b) else a));
  d_not_hit:      cover property (@(posedge clk iff once) a |=> not (@(posedge clk) b));
  d_not_never:    cover property (@(posedge clk iff once) a |=> not (@(posedge clk) (b || !b)));
  // The right side is on a clock that stops: the same verdict with that
  // clock in front and under an operator.
  h_front_never:  cover property (@(posedge clk) a |=> @(posedge clk iff once) (not b));
  h_under_never:  cover property (@(posedge clk) a |=> not (@(posedge clk iff once) b));
  h_front_hit:    cover property (@(posedge clk) a |=> @(posedge clk iff twice) (not b));
  h_under_hit:    cover property (@(posedge clk) a |=> not (@(posedge clk iff twice) b));
  h_weak_never:   cover property (@(posedge clk)
      a |=> weak((@(posedge clk iff once) b) ##1 @(posedge clk) b));
  h_weak_hit:     cover property (@(posedge clk)
      a |=> weak((@(posedge clk iff twice) b) ##1 @(posedge clk) b));
  h_fb_never:     cover property (@(posedge clk) a #=# not (@(posedge clk iff once) b));
  h_fb_hit:       cover property (@(posedge clk) a #=# not (@(posedge clk iff twice) b));
  x_two:          cover property (@(posedge clk)
      a |=> ((not (@(posedge clk iff once) b)) or (@(posedge clk iff twice) b)));
endmodule
)sv";

// The status that the name of each cover asks for: `_hit` is covered and
// `_never` is unreachable.
std::map<std::string, PropertyStatus> coversByName(const std::map<std::string, Outcome>& outcomes) {
  std::map<std::string, PropertyStatus> covers;
  for (const auto& [name, outcome] : outcomes) {
    if (name.ends_with("_hit")) {
      covers[name] = kCovered;
    } else if (name.ends_with("_never")) {
      covers[name] = kUnreachable;
    }
  }
  return covers;
}

TEST_F(PropertyCheckTests, CoversOfPartsOnTwoClocks) {
  const auto outcomes = check(kCoversOnTwoClocks, resetBy("rst", true, 1));
  EXPECT_EQ(49u, outcomes.size());
  const auto covers = coversByName(outcomes);
  EXPECT_EQ(30u, covers.size());
  const char* twoClocks = "the standard lets only ##0 and ##1 join sequences of different "
                          "clocks (IEEE 1800-2017, 16.13.1)";
  expectByName(outcomes,
               {{"x_and", "`and` of two sequences on one clock that is not the clock around "
                          "them is not supported yet"},
                {"x_within", "`within` of two sequences on one clock that is not the clock "
                             "around them is not supported yet"},
                {"x_other", twoClocks},
                {"x_delay", twoClocks},
                {"x_mixed", twoClocks}},
               covers);
}

TEST_F(PropertyCheckTests, NotVacuousOnTheLeadingClockOfTheRightSide) {
  const auto outcomes = check(kNotVacuousOnTheLeadingClock, resetBy("rst", true, 1));
  EXPECT_EQ(19u, outcomes.size());
  const auto covers = coversByName(outcomes);
  EXPECT_EQ(18u, covers.size());
  expectByName(outcomes,
               {{"x_two", "the right side begins on more than one clock, where the standard "
                          "does not say which event that is (IEEE 1800-2017, 16.14.8)"}},
               covers);
}

// The values that a property makes unknown: an operator that reads one gives
// what its table says (IEEE 1800-2017, 11.4), and a condition that is unknown
// does not hold (16.6).
const char* kUnknownValuesWhereTheyAreMade = R"sv(
module top(input logic clk, input logic [3:0] a, input logic [3:0] b,
           input logic signed [3:0] s, input logic [2:0] j, output logic q);
  always_ff @(posedge clk) q <= a[0];
  function automatic logic [3:0] unset(logic [3:0] x);
    logic [3:0] v;
    if (x[0]) v = x;
    return v;
  endfunction
  function automatic logic [3:0] no_value(logic [3:0] x);
    if (x[0]) return x;
  endfunction
  function automatic logic by_casex(logic x);
    casex (x)
      1'b1: return 1'b1;
      default: return 1'b0;
    endcase
  endfunction
  default clocking cb @(posedge clk); endclocking
  // A property that rules the unknown value out holds.
  x_constant: assert property ((a & 4'b00xx) == 4'd0 || a != 4'd0);
  x_divide:   assert property (b != 4'd0 |-> (a / b) <= a);
  x_modulo:   assert property (b != 4'd0 |-> (a % b) < b);
  x_power:    assert property (s != 4'sd0 |-> (s ** s) != 4'sd2);
  x_index_bad: assert property (a[5] || !a[5]);
  x_unset:    assert property (a[0] |-> unset(a) == a);
  x_value:    assert property (a[0] |-> no_value(a) == a);
  // A divisor, or the base of a power, with a bit that is the constant 1 is
  // never zero.
  d_high:     assert property ((a / {1'b1, b}) == 5'd0 && (a % {1'b1, b}) == a);
  d_low:      assert property ((a / {b[3:1], 1'b1}) <= a);
  d_low_bad:  assert property ((a / {b[3:1], 1'b1}) < a);       // false: a / 1
  d_power:    assert property (({s[3:1], 1'b1} ** -1) <= 4'd1);
  // A read at an index that varies, outside a logic vector, is x.
  r_twice_bad: assert property (a[j] == a[j]);
  r_inside:   assert property (j < 3'd4 |-> a[j] == a[j[1:0]]);
  // $countbits with x or z among its controls, casex, and ==? with a right
  // side that is not a constant tell an unknown from 0 and 1, as === does.
  x_case_eq:   assert property (a[j] === a[j]);
  x_countbits_bad: assert property ($countbits(a[j], 1'bx, 1'bz) == 0);
  x_countbits: assert property ($countbits(a[j], 1'bx, 1'bz) == (j > 3'd3));
  x_casex:     assert property (by_casex(a[j]) || !a[j] || j > 3'd3);
  x_wild:      assert property ((b[0] ==? a[j]) || (b[0] != a[j]) || j > 3'd3);
  // The same on values that are never unknown.
  t_countbits: assert property ($countbits(a, 1'bx, 1'bz) == 0);
  t_casex:     assert property (by_casex(a[0]) == a[0]);
  t_wild:      assert property ((a ==? b) == (a == b));
  t_ones:      assert property (j < 3'd4 |-> $countbits(a[j], 1'b1, 1'b0) == 1);
  // ==? with a constant right side that has no wildcard bit is == itself.
  t_wild_const: assert property (j < 3'd4 |-> (a[j] ==? 1'b1) == a[j]);
endmodule
)sv";

TEST_F(PropertyCheckTests, UnknownValuesWhereTheyAreMade) {
  const auto outcomes = check(kUnknownValuesWhereTheyAreMade, SecResetSpec{});
  EXPECT_EQ(23u, outcomes.size());
  expectByName(outcomes, {});
}

// Each operator on a value with bits that are x or z gives what its table in
// the standard says (IEEE 1800-2017, 11.4.3 to 11.4.13 and 11.5.1). The
// expected value of each line is worked out by hand from those tables, with
// the constant M, whose two low bits are x and z.
const char* kOperatorTablesOnUnknownValues = R"sv(
module top(input logic clk, input logic [3:0] a, input logic [3:0] b, input logic c,
           input logic [2:0] j, output logic q);
  always_ff @(posedge clk) q <= a[0];
  default clocking cb @(posedge clk); endclocking
  localparam logic [3:0] M = 4'b10xz;
  function automatic logic [3:0] hold(logic [3:0] v);
    return v;
  endfunction
  function automatic bit [3:0] hold_bit(bit [3:0] v);
    return v;
  endfunction
  function automatic logic [1:0] branch(logic v);
    if (v) return 2'd1;
    else return 2'd2;
  endfunction
  function automatic logic [1:0] by_case(logic v);
    case (v)
      1'b0: return 2'd0;
      1'bx: return 2'd3;
      default: return 2'd1;
    endcase
  endfunction
  // Bit by bit: a 0 decides `&` and a 1 decides `|`.
  u_and:   assert property ((a & M) === {a[3], 1'b0, (a[1] ? 1'bx : 1'b0), (a[0] ? 1'bx : 1'b0)});
  u_or:    assert property ((a | M) === {1'b1, a[2], (a[1] ? 1'b1 : 1'bx), (a[0] ? 1'b1 : 1'bx)});
  u_xor:   assert property ((a ^ M) === {!a[3], a[2], 2'bxx});
  u_not:   assert property ((~(a | M)) ===
                            {1'b0, !a[2], (a[1] ? 1'b0 : 1'bx), (a[0] ? 1'b0 : 1'bx)});
  // An arithmetic operator gives x on every bit, and a relational one x.
  u_add:   assert property ((a + M) === 4'bxxxx);
  u_minus: assert property ((-(a & M)) === (a[1:0] == 2'd0 ? -(a & 4'b1000) : 4'bxxxx));
  u_less:  assert property ((a < M) === 1'bx);
  u_less_bad: assert property (a < M || a >= M);
  u_divide: assert property ((a / b) === (b == 4'd0 ? 4'bxxxx : a / (b | {3'd0, b == 4'd0})));
  // An equality is decided by two known bits that differ, and is x otherwise.
  u_equal: assert property ((a == M) === (a[3:2] == 2'b10 ? 1'bx : 1'b0));
  u_differ: assert property ((a != M) === (a[3:2] == 2'b10 ? 1'bx : 1'b1));
  u_same:  assert property (!(a === M) && ({a[3], M[2:0]} === {a[3], 3'b0xz}));
  // On the right of ==? an x or a z is a wildcard, and on the left it is not.
  u_wild:  assert property ((a ==? M) == (a[3:2] == 2'b10));
  u_wild_left: assert property (((a & M) ==? 4'b1000) ===
                                (!a[3] ? 1'b0 : a[1:0] == 2'd0 ? 1'b1 : 1'bx));
  // The logical operators.
  u_land:  assert property (((a[0] & 1'bx) && c) === (a[0] && c ? 1'bx : 1'b0));
  u_lor:   assert property (((a[0] & 1'bx) || c) === (c ? 1'b1 : a[0] ? 1'bx : 1'b0));
  u_lnot:  assert property ((!(a[0] & 1'bx)) === (a[0] ? 1'bx : 1'b1));
  u_implies: assert property (((a[0] & 1'bx) -> c) === (c || !a[0] ? 1'b1 : 1'bx));
  u_equivalent: assert property (((a[0] & 1'bx) <-> c) === (a[0] ? 1'bx : !c));
  // The reductions.
  u_all:   assert property ((&(a | M)) === (!a[2] ? 1'b0 : a[1] && a[0] ? 1'b1 : 1'bx));
  u_any:   assert property ((|(a & M)) === (a[3] ? 1'b1 : a[1:0] != 2'd0 ? 1'bx : 1'b0));
  u_parity: assert property ((^(a & M)) === (a[1:0] != 2'd0 ? 1'bx : a[3]));
  // A shift moves the bits as they are. An amount with an x gives x.
  u_shift: assert property (((a & M) << 2) === {(a[1] ? 1'bx : 1'b0), (a[0] ? 1'bx : 1'b0), 2'b00});
  u_amount: assert property ((a << (b & M)) ===
                             (b[1:0] != 2'd0 ? 4'bxxxx : b[3] ? 4'd0 : a));
  // A condition that is x combines the two values bit by bit.
  u_choice: assert property (((a[0] & 1'bx) ? b : 4'b1100) ===
      (!a[0] ? 4'b1100 : {(b[3] ? 1'b1 : 1'bx), (b[2] ? 1'b1 : 1'bx),
                          (b[1] ? 1'bx : 1'b0), (b[0] ? 1'bx : 1'b0)}));
  // A set: a value of it with x is a wildcard, and x in the value is not.
  u_inside: assert property ((a inside {4'b1x0z, 4'd3}) == ((a[3] && !a[1]) || a == 4'd3));
  u_inside_left: assert property (({a & M} inside {4'd0, 4'd8}) ===
                                  (a[1:0] == 2'd0 ? 1'b1 : 1'bx));
  // A read outside its vector, and at an index with an x.
  u_index: assert property (a[j] === (j > 3'd3 ? 1'bx : a[j[1:0]]));
  u_index_x: assert property (a[j[0] & 1'bx] === (j[0] ? 1'bx : a[0]));
  u_part:  assert property (a[5:2] === {2'bxx, a[3:2]});
  // A condition that is x does not hold (16.6): in a property, in a sequence
  // and in the `if` of a function, where a case finds the item written x.
  u_holds_bad: assert property ((a[0] & 1'bx) | !a[0]);
  u_holds: assert property (!a[0] |-> ((a[0] & 1'bx) === 1'b0));
  u_step_cover: cover property ((a[0] & 1'bx) ##1 1'b1);
  u_if:    assert property (branch(a[0] & 1'bx) == 2'd2);
  u_case:  assert property (by_case(a[0] & 1'bx) == (a[0] ? 2'd3 : 2'd0));
  // A variable of a four-state type keeps the value, and one of a two-state
  // type takes 0 for a bit that is x or z (6.11.2). So does a cast.
  u_keeps: assert property (hold(a & M) === (a & M));
  u_two_state: assert property (hold_bit(a & M) === (a & 4'b1000));
  u_cast:  assert property (bit'(a[0] & 1'bx) === 1'b0);
  // The bit counts (20.9).
  u_count: assert property ($countbits(a & M, 1'bx) == $countones(a[1:0]) &&
                            $countones(a & M) == a[3]);
  u_onehot: assert property ($onehot(a | M) == (a[2:0] == 3'd0));
  u_unknown: assert property ($isunknown(a & M) == (a[1:0] != 2'd0));
  // The values of the tick before (16.9.3): x is a value of its own there.
  u_past:  assert property (##1 1'b1 |-> $past(a[1:0] & 2'bxx) === ($past(a[1:0]) & 2'bxx));
  u_rose:  assert property (##1 1'b1 |-> $rose(a[0] | 1'bx) == (a[0] && !$past(a[0])));
  u_fell:  assert property (##1 1'b1 |-> $fell(a[0] & 1'bx) == (!a[0] && $past(a[0])));
  u_stable: assert property (##1 1'b1 |-> $stable(a[0] & 1'bx) == (a[0] == $past(a[0])));
  // A local variable keeps the value too (16.10).
  sequence kept;
    logic [1:0] v;
    (1'b1, v = a[1:0] & 2'bxx) ##1 (v === ($past(a[1:0]) & 2'bxx));
  endsequence
  u_local: assert property (kept);
  // Not followed: a clocking event on a value that can be x, and a local
  // variable with such a value where the property is written once for each
  // of its values.
  sequence grown;
    logic [3:0] v;
    (1'b1, v = a & M) ##1 (c, v = v | 4'd1)[*1:$] ##1 (v[2] === 1'b0);
  endsequence
  x_clock: assert property (@(posedge (clk & (c | 1'bx))) 1'b1);
  x_local: cover property (grown);
endmodule
)sv";

TEST_F(PropertyCheckTests, OperatorTablesOnUnknownValues) {
  const auto outcomes = check(kOperatorTablesOnUnknownValues, SecResetSpec{});
  EXPECT_EQ(48u, outcomes.size());
  expectByName(outcomes,
               {{"x_clock", "a clocking event on a value that can be unknown"},
                {"x_local", "with a value that can be unknown, read at a distance from its "
                            "assignment that is not fixed"}},
               {{"u_step_cover", kUnreachable}});
}

// The right side of a logical operator, and the first value of `?:`, are
// evaluated after a left side that is x, which does not decide the result
// (IEEE 1800-2017, 11.4.7 and 11.4.11): the assertion of a function called
// there is checked.
const char* kCallsAfterAnUnknownValue = R"sv(
module top(input logic clk, input logic a, input logic b, input logic c,
           output logic [3:0] q);
  function automatic logic seen(logic v);
    r_and_bad: assert (v);
    return 1'b1;
  endfunction
  function automatic logic decided(logic v);
    r_and: assert (v);
    return 1'b1;
  endfunction
  function automatic logic either(logic v);
    r_or: assert (v);
    return 1'b1;
  endfunction
  function automatic logic given(logic v);
    r_if_bad: assert (v);
    return 1'b1;
  endfunction
  always_ff @(posedge clk) begin
    q[0] <= ((a & 1'bx) && seen(b)) === 1'bx;
    q[1] <= ((a & 1'bx) && decided(a)) === 1'bx;
    q[2] <= ((a | 1'bx) || either(!a)) === 1'b1;
    q[3] <= ((a & 1'bx) ? given(c) : 1'b0) === 1'b0;
  end
endmodule
)sv";

TEST_F(PropertyCheckTests, CallsAfterAnUnknownValue) {
  const auto outcomes = check(kCallsAfterAnUnknownValue, SecResetSpec{});
  EXPECT_EQ(4u, outcomes.size());
  expectByName(outcomes, {});
}

// A pattern that names a part gives the name the value of that part (IEEE
// 1800-2017, 12.6). A packed tagged union has its tag in its highest bits,
// the first member being 0, and its member in the lowest ones (7.3.2).
const char* kPatternNamesAndTaggedUnions = R"sv(
typedef union tagged packed { logic [3:0] Low; logic [3:0] High; } side_t;
typedef union tagged packed { void None; logic [3:0] Some; } maybe_t;
module top(input logic clk, input logic [3:0] a, input logic [3:0] b, input side_t s,
           input maybe_t m, output logic q);
  typedef struct packed { logic [1:0] hi; logic [1:0] lo; } pair_t;
  always_ff @(posedge clk) q <= a[0];
  default clocking cb @(posedge clk); endclocking
  pair_t p;
  assign p = a;
  function automatic side_t make(logic high, logic [3:0] v);
    side_t made;
    if (high) made = tagged High (v);
    else made = tagged Low (v);
    return made;
  endfunction
  function automatic maybe_t nothing(logic v);
    maybe_t made;
    made = tagged None;
    return made;
  endfunction
  function automatic logic [3:0] kind(side_t v);
    case (v) matches
      tagged Low 4'd0: return 4'd1;
      tagged Low .n &&& (n > 4'd9): return 4'd2;
      tagged High .n: return n;
      default: return 4'd3;
    endcase
  endfunction
  function automatic logic wild(logic [3:0] v);
    casez (v) matches
      4'b1??0: return 1'b1;
      default: return 1'b0;
    endcase
  endfunction
  p_name:   assert property ((p matches '{hi: .h, lo: 2'd0} ? h : 2'd3) ==
                             (a[1:0] == 2'd0 ? a[3:2] : 2'd3));
  p_filter: assert property ((a matches .v &&& v > 4'd9 ? v : 4'd0) == (a > 4'd9 ? a : 4'd0));
  p_both_bad: assert property ((p matches '{hi: .h, lo: .l} ? h == l : 1'b1));
  p_low:    assert property ((s matches tagged Low .v ? {1'b0, v} : 5'd16) ==
                             (s[4] ? 5'd16 : {1'b0, s[3:0]}));
  p_high:   assert property ((s matches tagged High .v ? v : 4'd0) == (s[4] ? s[3:0] : 4'd0));
  p_none:   assert property ((m matches tagged None &&& 1'b1 ? 1'b1 : 1'b0) == !m[4]);
  p_some:   assert property ((m matches tagged Some .v &&& v != 4'd0 ? v : 4'd0) ==
                             (m[4] ? m[3:0] : 4'd0));
  p_make:   assert property (make(b[0], a) == {b[0], a});
  p_cases:  assert property (kind(s) == (s[4] ? s[3:0] : s[3:0] == 4'd0 ? 4'd1 :
                                         s[3:0] > 4'd9 ? 4'd2 : 4'd3));
  p_cases_bad: assert property (kind(s) != 4'd2);
  // `casez ... matches` leaves a z of the pattern out (12.6.1). A condition
  // compares it as it is written, and no bit of the design is z.
  p_wild:   assert property (wild(a) == (a[3] && !a[0]));
  p_exact:  assert property ((a matches 4'b1??0 ? 1'b1 : 1'b0) == 1'b0);
  // A name of a pattern belongs to one call of its function.
  function automatic logic [3:0] nested(logic [3:0] v, int turns);
    if (v matches .mine &&& turns > 0) begin
      logic [3:0] inner;
      inner = nested(4'd0, turns - 1);
      return mine | inner;
    end
    return 4'd0;
  endfunction
  p_nested: assert property (nested(a, 2) == a);
  // Reading a member of two-state bits gives 0 for an unknown bit, also when
  // another member makes the structure a four-state one (7.2.1 and 7.3.1).
  typedef struct packed { logic [1:0] four; bit [1:0] two; } mixed_t;
  typedef union packed { logic [1:0] four; bit [1:0] two; } either_t;
  function automatic logic [3:0] members(logic [3:0] v);
    mixed_t mixed;
    mixed = v;
    return {mixed.four, mixed.two};
  endfunction
  function automatic logic [1:0] matched(logic [3:0] v);
    mixed_t mixed;
    mixed = v;
    if (mixed matches '{four: .*, two: .t}) return t;
    return 2'b11;
  endfunction
  function automatic logic [1:0] either(logic [1:0] v);
    either_t e;
    e.four = v;
    return e.two;
  endfunction
  p_members: assert property (members({a[3], a[2] | 1'bx, a[1] | 1'bx, a[0]}) ===
                              {a[3], a[2] ? 1'b1 : 1'bx, a[1], a[0]});
  p_matched: assert property (matched({a[3:1], a[0] & 1'bx}) === {a[1], 1'b0});
  p_either:  assert property (either({a[1] & 1'bx, a[0]}) === {1'b0, a[0]});
  // The bits between the tag and a member that is narrower are not defined.
  x_none:   assert property ((nothing(a[0]) matches tagged Some .v ? v : 4'd0) == 4'd0);
endmodule
)sv";

TEST_F(PropertyCheckTests, PatternNamesAndTaggedUnions) {
  const auto outcomes = check(kPatternNamesAndTaggedUnions, SecResetSpec{});
  EXPECT_EQ(17u, outcomes.size());
  expectByName(outcomes, {{"x_none", "a `tagged` value of a member that does not fill the "
                                     "union"}});
}

// A stream under a cast or as the source of an assignment (IEEE 1800-2017,
// 11.4.14), `next` and `prev` of an enumeration (6.19.5), `$clog2` of a
// signal (20.8.1) and a `disable` of a named block of a function (9.6.2).
const char* kStreamsEnumStepsAndDisable = R"sv(
module top(input logic clk, input logic [7:0] a, input logic [7:0] b, input logic [1:0] n,
           output logic q);
  typedef logic [3:0] nibble_t;
  typedef logic [5:0] six_t;
  typedef logic [7:0] byte_t;
  typedef logic [15:0] word_t;
  typedef enum logic [1:0] {RED, GREEN, BLUE} color_t;
  typedef enum bit [2:0] {ONE = 3'd1, TWO = 3'd2, FOUR = 3'd4} power_t;
  always_ff @(posedge clk) q <= a[0];
  default clocking cb @(posedge clk); endclocking
  color_t col;
  power_t pw;
  assign col = color_t'(a[1:0]);
  assign pw = power_t'(a[4:2]);
  // `>>` keeps the order of a concatenation. `<<` reverses the blocks of the
  // slice size, which are cut from the right: the leftmost one can be short.
  s_reverse: assert property (byte_t'({<<{a}}) ==
                              {a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7]});
  s_plain:   assert property (word_t'({>>{a, b}}) == {a, b});
  s_bytes:   assert property (word_t'({<<8{a, b}}) == {b, a});
  s_short:   assert property (six_t'({<<4{a[5:0]}}) == {a[3:0], a[5:4]});
  s_nested:  assert property (nibble_t'({<<2{{<<{a[3:0]}}}}) == {a[2], a[3], a[0], a[1]});
  s_blocks_bad: assert property (byte_t'({<<4{a}}) == a);
  // In a variable that is wider the stream is on the left, with zeros after.
  function automatic logic [7:0] aligned(logic [3:0] v);
    logic [7:0] wide;
    wide = {<<{v}};
    return wide;
  endfunction
  s_aligned: assert property (aligned(a[3:0]) == {a[0], a[1], a[2], a[3], 4'd0});
  // The member after or before, around the ends. A value that is no member
  // gives the default of the type: x, or 0 for a two-state type.
  e_next:    assert property (col.next() === (a[1:0] == 2'd0 ? 2'd1 : a[1:0] == 2'd1 ? 2'd2 :
                                              a[1:0] == 2'd2 ? 2'd0 : 2'bxx));
  e_prev:    assert property (col.prev() === (a[1:0] == 2'd0 ? 2'd2 : a[1:0] == 2'd1 ? 2'd0 :
                                              a[1:0] == 2'd2 ? 2'd1 : 2'bxx));
  e_twice:   assert property (a[1:0] != 2'd3 |-> col.next(2) == col.prev());
  e_count:   assert property (a[1:0] != 2'd3 |-> col.next(n) ==
      (n == 2'd1 ? col.next() : n == 2'd2 ? col.prev() : col));
  e_two_state: assert property (pw.next() == (a[4:2] == 3'd1 ? 3'd2 : a[4:2] == 3'd2 ? 3'd4 :
                                              a[4:2] == 3'd4 ? 3'd1 : 3'd0));
  e_next_bad: assert property (col.next() != RED);
  // The number of bits that hold the values below the argument.
  l_log:     assert property ($clog2(a) ==
      (a <= 8'd1 ? 0 : a <= 8'd2 ? 1 : a <= 8'd4 ? 2 : a <= 8'd8 ? 3 : a <= 8'd16 ? 4 :
       a <= 8'd32 ? 5 : a <= 8'd64 ? 6 : a <= 8'd128 ? 7 : 8));
  l_log_bad: assert property ($clog2(a) != 7);
  x_log:     assert property ($clog2(a / b) < 9);
  // The function goes on after the block that a `disable` names.
  function automatic logic [3:0] lowest(logic [7:0] v);
    logic [3:0] at = 4'd8;
    begin : scan
      for (int i = 0; i < 8; i++) begin
        if (v[i]) begin
          at = i[3:0];
          disable scan;
        end
      end
      at = 4'd9;
    end
    return at;
  endfunction
  function automatic logic [3:0] skips(logic [1:0] v);
    logic [3:0] sum = '0;
    begin : outer
      begin : inner
        if (v[0]) disable inner;
        if (v[1]) disable outer;
        sum = sum + 4'd1;
      end
      sum = sum + 4'd2;
    end
    return sum + 4'd4;
  endfunction
  function automatic logic [3:0] other(logic [3:0] v);
    begin : first
      other = v;
    end
    begin : second
      disable first;
    end
  endfunction
  d_lowest:  assert property (lowest(a) ==
      (a[0] ? 4'd0 : a[1] ? 4'd1 : a[2] ? 4'd2 : a[3] ? 4'd3 : a[4] ? 4'd4 : a[5] ? 4'd5 :
       a[6] ? 4'd6 : a[7] ? 4'd7 : 4'd9));
  d_skips:   assert property (skips(a[1:0]) == (a[0] ? 4'd6 : a[1] ? 4'd4 : 4'd7));
  d_skips_bad: assert property (skips(a[1:0]) != 4'd4);
  x_other:   assert property (other(a[3:0]) == a[3:0]);
  // A stream over an unpacked array. An unpacked union is not followed.
  logic [3:0] parts [0:1];
  assign parts[0] = a[3:0];
  assign parts[1] = b[3:0];
  typedef union tagged { logic [3:0] Low; logic [3:0] High; } loose_t;
  function automatic logic [3:0] loose(logic [3:0] v);
    loose_t made;
    made = tagged High (v);
    if (made matches tagged High .part) return part;
    return 4'd0;
  endfunction
  s_unpacked: assert property (byte_t'({<<4{parts}}) == {b[3:0], a[3:0]});
  s_with:     assert property (nibble_t'({>>{parts with [0:0]}}) == a[3:0]);
  x_loose:    assert property (loose(a[3:0]) == a[3:0]);
endmodule
)sv";

TEST_F(PropertyCheckTests, StreamsEnumStepsLogarithmAndDisable) {
  const auto outcomes = check(kStreamsEnumStepsAndDisable, SecResetSpec{});
  EXPECT_EQ(23u, outcomes.size());
  expectByName(outcomes,
               {{"x_log", "`$clog2` of a value that can be unknown"},
                {"x_loose", "an unpacked union"},
                {"x_other", "a `disable` of anything but a named block of the function that "
                            "the statement is in"}});
}

// `inside` compares its value with each item of the set apart (IEEE
// 1800-2017, 11.4.13). Where that can differ from one comparison at the type
// of the whole set, the form is not translated. An operator is read where
// its own pair has the size and the sign of the set. `$` as a bound is the
// lowest or the highest value of the type of the value.
const char* kInsideSetsOfMixedKinds = R"sv(
module top(input logic clk, input logic signed [3:0] s, input logic signed [3:0] t,
           input logic [3:0] a, input logic [3:0] b, input logic [7:0] w,
           output logic q);
  always_ff @(posedge clk) q <= a[0];
  default clocking cb @(posedge clk); endclocking
  // A signed value with a signed and an unsigned item.
  x_mixed:       assert property ((s == -1 && t == -1) |-> (s inside {t, a}));
  x_mixed_range: assert property ((s == -1 && t == -1) |-> (s inside {[t:t], a}));
  // An operator whose own pair is narrower than the set, or signed in a set
  // that is not.
  x_sized:       assert property (((a + b) inside {4'd3, w}) || w != {4'd0, a + b});
  x_sized_item:  assert property ((a inside {b + 4'd1, w}) || w != 8'd1);
  x_sized_cond:  assert property ((a inside {(a[0] ? a : b), w}) || w != 8'd255);
  x_sized_sign:  assert property (((s + t) inside {4'sd1, a}) || a != 4'd1);
  // An operator whose own pair has the size of the set: the sum has 8 bits
  // next to w, and 4 bits next to values of 4 bits.
  p_pair:        assert property (((a + b) inside {w, 8'd0}) ==
                                  ({4'd0, a} + {4'd0, b} == w || {a, b} == 8'd0));
  p_pair_item:   assert property ((w inside {a + b, 8'd0}) ==
                                  (w == {4'd0, a} + {4'd0, b} || w == 8'd0));
  p_pair_cond:   assert property ((w inside {(a[0] ? a : b), 8'd0}) ==
                                  (w == {4'd0, (a[0] ? a : b)} || w == 8'd0));
  p_pair_narrow: assert property ((a == 4'd0 && b == 4'd15) |-> (a inside {b + 4'd1, 4'd2}));
  p_pair_bounds: assert property ((a inside {[b - 4'd1 : b + 4'd1]}) ==
                                  (a >= b - 4'd1 && a <= b + 4'd1));
  f_pair_bad:    assert property ((a == 4'd15 && b == 4'd1) |-> ((a + b) inside {w, 8'd0}));
  // An open range.
  p_open_high:   assert property ((a inside {[4'd3:$]}) == (a >= 4'd3));
  p_open_low:    assert property ((a inside {[$:4'd5]}) == (a <= 4'd5));
  p_open_signed: assert property ((s inside {[$:-4'sd1]}) == (s < 4'sd0));
  f_open_bad:    assert property (a inside {[4'd3:$]});
  // One pair of values, signed values only, and plain values are read.
  p_alone:       assert property ((s == -1 && t == -1) |-> (s inside {t}));
  p_range:       assert property ((s == -1 && t == -1) |-> (s inside {[t:t]}));
  p_signed:      assert property ((s == -1 && t == -1) |-> (s inside {t, 4'sd3}));
  p_unsigned:    assert property ((a inside {b, 4'd3}) == (a == b || a == 4'd3));
  p_one_sized:   assert property (((a + b) inside {w}) == ({4'd0, a} + {4'd0, b} == w));
  p_one_item:    assert property ((w inside {a + b}) == (w == {4'd0, a} + {4'd0, b}));
  p_plain:       assert property ((w inside {a, b, 8'd0}) ==
                                  (w == {4'd0, a} || w == {4'd0, b} || w == 8'd0));
endmodule
)sv";

TEST_F(PropertyCheckTests, InsideWithOperatorsOrMixedSigns) {
  const auto outcomes = check(kInsideSetsOfMixedKinds, SecResetSpec{});
  EXPECT_EQ(23u, outcomes.size());
  const char* mixed = "`inside` with a signed value and both signed and unsigned values in "
                      "its set";
  const char* sized = "`inside` with an operator whose size depends on the other values of "
                      "the set";
  expectByName(outcomes, {{"x_mixed", mixed},
                          {"x_mixed_range", mixed},
                          {"x_sized", sized},
                          {"x_sized_item", sized},
                          {"x_sized_cond", sized},
                          {"x_sized_sign", sized}});
}

// A clause of `&&&` is evaluated only when the clauses before it hold (IEEE
// 1800-2017, 12.6.2): an immediate assertion of a function that a later
// clause calls is reached only then. With a, b holds.
const char* kClausesInOrder = R"sv(
module top(input logic clk, input logic rst, input logic a, input logic b,
           output logic q, output logic en, output logic d);
  function automatic logic later(input logic c);
    f_later: assert (c);
    return c;
  endfunction
  function automatic logic both(input logic c);
    f_both: assert (c);
    return c;
  endfunction
  function automatic logic third(input logic c);
    f_third: assert (c);
    return c;
  endfunction
  function automatic logic first(input logic c);
    f_first_bad: assert (c);
    return c;
  endfunction
  always_ff @(posedge clk) begin
    if (a &&& later(b)) q <= 1'b1;
    if (a && both(b)) en <= 1'b1;
    if (a &&& b &&& third(b)) d <= 1'b0;
    // The first clause is evaluated whatever a is.
    if (first(b) &&& a) d <= 1'b1;
  end
  m_given: assume property (@(posedge clk) a |-> b);
endmodule
)sv";

TEST_F(PropertyCheckTests, ClausesOfAConditionAreEvaluatedInOrder) {
  const auto outcomes = check(kClausesInOrder, resetBy("rst", true, 1));
  EXPECT_EQ(5u, outcomes.size());
  expectByName(outcomes, {});
}

// A block on an edge with a condition runs only at the edges where the
// condition holds (IEEE 1800-2017, 9.4.2.3): what it assigns keeps its value
// at the other edges.
const char* kBlockOnAnEdgeWithACondition = R"sv(
module top(input logic clk, input logic rst, input logic en, input logic a,
           input logic b, input logic c);
  logic q, d;
  always_ff @(posedge clk iff en) begin
    if (c) q <= 1'b0; else q <= a;
    d <= b;
  end
  default clocking ticks @(posedge clk);
  endclocking
  default disable iff (rst);
  p_keeps: assert property (!en |=> $stable(q) && $stable(d));
  p_takes: assert property (en && !c |=> q == $past(a));
  p_at_its_ticks: assert property (@(posedge clk iff en) b |=> d);
  f_every_edge_bad: assert property (b |=> d);
endmodule
)sv";

TEST_F(PropertyCheckTests, BlockOnAnEdgeWithACondition) {
  const auto outcomes = check(kBlockOnAnEdgeWithACondition, resetBy("rst", true, 1));
  EXPECT_EQ(4u, outcomes.size());
  expectByName(outcomes, {});
}

// A block with a clock and a second edge in its event control. A concurrent
// assertion in the `else` of the test of that edge is never reached when the
// edge wakes the block. One that the block also reaches then begins at the
// next tick of the clock (IEEE 1800-2017, 16.14.6): it is checked at every
// tick when the block reaches it at every tick, and the edge is one more
// event of the block otherwise. It is not translated with a value kept from
// the run of the block, or on another clock. A `const'` cast in an assertion
// of a block is the value at the tick where the attempt begins.
const char* kBlockWithASecondEdge = R"sv(
module top(input logic clk, input logic rst, input logic a, input logic d,
           output logic q, output logic en);
  always @(posedge clk or posedge rst) begin
    if (rst) q <= 1'b0;
    else begin
      q <= d;
      p_else: assert property (d |=> q);
    end
    if (a) p_both: assert property (a |-> a);
    p_every:     assert property (d |=> d || !d);
    f_every_bad: assert property (d);
    c_every:     cover property (d ##1 !d);
    p_own_clock: assert property (@(posedge clk) d |-> d);
    x_kept:      assert property (const'(d) |-> d);
    x_other:     assert property (@(negedge clk) d |-> d);
  end
  always @(posedge clk or negedge a) begin
    if (!a) en <= 1'b0;
    else begin
      en <= d;
      p_else_low: assert property (d |-> a);
    end
  end
  always @(posedge clk) begin
    p_const: assert property (const'(d) == d);
    p_plain: assert property (d |-> d);
  end
endmodule
)sv";

TEST_F(PropertyCheckTests, ConcurrentAssertionInABlockWithASecondEdge) {
  const auto outcomes = check(kBlockWithASecondEdge, resetBy("rst", true, 1));
  EXPECT_EQ(11u, outcomes.size());
  const char* woken = "a concurrent assertion that its block also reaches when another "
                      "edge than its clock wakes it";
  expectByName(outcomes, {{"x_kept", woken}, {"x_other", woken}},
               {{"c_every", kCovered}});
}

// An assertion in the branch of an asynchronous reset. The block reaches it
// at a tick with the reset on and when the edge of the reset wakes it; the
// attempt of the edge begins at the next tick (IEEE 1800-2017, 16.14.6). With
// one clock the reset has one value in a cycle, so that tick finds it on and
// the block reaches the assertion again: `p_on` and `p_value` hold. Another
// condition around the assertion is read at the edge, between two ticks:
// the edge is then an event of its own, and the reset can rise in the step of
// a tick, which samples it low (`f_cond_bad`), or with a condition that is
// gone at the next tick (`f_before_bad`).
const char* kAssertionsInTheResetBranch = R"sv(
module top(input logic clk, clk2, rst, low, d, en,
           output logic q, r, s, t, u, v);
  always_ff @(posedge clk or posedge rst) begin
    if (rst) begin
      q <= 1'b0;
      p_on:       assert property (rst);
      p_value:    assert property (!q);
      p_own:      assert property (@(posedge clk) rst);
      f_free_bad: assert property (d);
      c_on:       cover property (rst && d);
    end else begin
      q <= d;
      f_off_bad:  assert property (rst);
    end
  end
  always_ff @(posedge clk or negedge low) begin
    if (!low) begin
      r <= 1'b0;
      p_low:      assert property (!low && !r);
      f_low_bad:  assert property (d);
    end else r <= d;
  end
  // An event on both edges leaves either value.
  always @(posedge clk or edge rst) begin
    if (rst) p_up: assert property (rst);
    else f_down_bad: assert property (rst);
  end
  always_ff @(posedge clk or posedge rst) begin
    if (rst) begin
      s <= 1'b0;
      if (en) f_cond_bad: assert property (rst);
    end else s <= d;
  end
  always_ff @(posedge clk or posedge rst) begin
    if (en) f_before_bad: assert property (en);
    if (rst) t <= 1'b0; else t <= d;
  end
  always_ff @(posedge clk or posedge rst) begin
    if (rst) begin u <= 1'b0; f_other_bad: assert property (@(posedge clk2) rst); end
    else u <= d;
  end
  always_ff @(posedge clk or posedge rst) begin
    if (rst) begin v <= 1'b0; x_cast: assert property (const'(d) || !d); end
    else v <= d;
  end
endmodule
)sv";

TEST_F(PropertyCheckTests, ConcurrentAssertionsInTheResetBranch) {
  const auto outcomes = check(kAssertionsInTheResetBranch, SecResetSpec{});
  EXPECT_EQ(14u, outcomes.size());
  expectByName(outcomes,
               {{"x_cast", "a `const'` cast or an automatic variable in a concurrent "
                           "assertion that its block also reaches when another edge "
                           "than its clock wakes it"}},
               {{"c_on", kCovered}});
  // The reset rises in the step of the first tick.
  EXPECT_EQ(0u, outcomes.at("f_cond_bad").bound);
  // The edge is before the first tick, where the condition is gone.
  EXPECT_EQ(1u, outcomes.at("f_before_bad").bound);
}

// A block on a list of signals and on an edge. The edge is its clock (IEEE
// 1800-2017, 16.14.6) and wakes it at every tick; a change of a signal of
// the list between two ticks puts one more attempt on the queue for the next
// tick, where one begins in any case. Under a condition, with a kept value
// or on another clock that attempt is not the one of the tick.
const char* kBlockOnAListAndAnEdge = R"sv(
module top(input logic clk, clk2, a, en);
  logic q = 1'b0;
  always_ff @(posedge clk) q <= a;
  always @(a or posedge clk) begin
    p_next:     assert property (a |=> q);
    f_next_bad: assert property (a |=> !q);
    p_own:      assert property (@(posedge clk) a |=> q);
    c_hit:      cover property (a && !q);
  end
  always @(a or posedge clk) if (en) x_cond: assert property (a);
  always @(a or posedge clk) x_other: assert property (@(posedge clk2) a);
  always @(a or posedge clk) x_cast: assert property (const'(a) || !a);
endmodule
)sv";

TEST_F(PropertyCheckTests, ConcurrentAssertionsInABlockOnAListAndAnEdge) {
  const auto outcomes = check(kBlockOnAListAndAnEdge, SecResetSpec{});
  EXPECT_EQ(7u, outcomes.size());
  const char* mixed = "a block that runs on a list of signals without an edge and on an edge";
  expectByName(outcomes, {{"x_cond", mixed}, {"x_other", mixed}, {"x_cast", mixed}},
               {{"c_hit", kCovered}});
}

// A checker instance in a block without a clock: its assertions are as if
// they stood at the instance (IEEE 1800-2017, 17.3), and are tried when a
// run of the block reaches it. `t` is 0 in the even steps; its change to 1
// runs the block, which then reaches the instance, so the attempts begin at
// the even ticks, where the sampled `t` is 0. The other statements of the
// block read every argument of `u`, `i` and `n`. `b` is only sampled, and
// `was` is not written in the block at all: whether a change of them runs
// the block is not said.
const char* kCheckerInstancesInBlocksWithoutAClock = R"sv(
checker seen_low(logic x, y, event c);
  low:      assert property (@c !x);
  high_bad: assert property (@c x);
  hit:      cover property (@c !x && y);
endchecker
checker with_state(logic x, event c);
  logic was = 1'b0;
  always_ff @c was <= was | x;
  state: assert property (@c was || !was);
endchecker
checker around(logic x, event c);
  seen_low inner(x, !x, c);
endchecker
module top(input logic clk, a, b, output logic q, r, s, w);
  logic t = 1'b0;
  always_ff @(posedge clk) t <= !t;
  always_comb begin
    q = a & t;
    if (t) begin seen_low u(t, a, posedge clk); end
    if (t) direct: assert property (@(posedge clk) !t);
    if (t) direct_bad: assert property (@(posedge clk) t);
  end
  always @* begin
    r = a & t;
    if (t) begin seen_low i(t, a, posedge clk); end
  end
  always_comb begin
    if (t) begin around n(t, posedge clk); end
  end
  always_comb begin
    s = t;
    if (t) begin seen_low g(t, b, posedge clk); end
  end
  always_comb begin
    w = t;
    if (t) begin with_state h(t, posedge clk); end
  end
endmodule
)sv";

TEST_F(PropertyCheckTests, CheckerInstancesInBlocksWithoutAClock) {
  const auto outcomes = check(kCheckerInstancesInBlocksWithoutAClock, SecResetSpec{});
  EXPECT_EQ(15u, outcomes.size());
  const char* sampled = "block that names `b` only as a sampled value";
  expectByName(outcomes,
               {{"top_g_low", sampled},
                {"top_g_high_bad", sampled},
                {"top_g_hit", sampled},
                {"top_h_state", "in a checker instance whose assertions name `was` "
                                "otherwise than through an argument"}},
               {{"top_u_hit", kCovered},
                {"top_i_hit", kCovered},
                {"top_n_inner_hit", kCovered}});
  EXPECT_EQ(0u, outcomes.at("top_u_high_bad").bound);
  EXPECT_EQ(0u, outcomes.at("direct_bad").bound);
}

// A value goes through three registers, with a mark beside it.
const char* kLocalVariablesInAPipeline = R"sv(
module top(input logic clk, input logic rst, input logic go, input logic [3:0] d,
           input logic [3:0] e, output logic [3:0] out, output logic ov);
  logic [3:0] s1, s2;
  logic v1, v2;
  always_ff @(posedge clk) begin
    s1 <= d; s2 <= s1; out <= s2;
    if (rst) begin v1 <= 1'b0; v2 <= 1'b0; ov <= 1'b0; end
    else begin v1 <= go; v2 <= v1; ov <= v2; end
  end

  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);

  // Read a fixed number of ticks after the assignment.
  property p_fixed;      logic [3:0] x; (go, x = d) |-> ##3 (ov && out == x); endproperty
  property p_fixed_bad;  logic [3:0] x; (go, x = d) |-> ##2 (out == x); endproperty
  property p_sum;        logic [3:0] x; (go, x = d + 4'd1) |-> ##3 (out + 4'd1 == x); endproperty
  property p_two;        logic [3:0] x, y; (go, x = d) ##1 (1'b1, y = d) |-> ##2 (out == x) ##1 (out == y); endproperty
  property p_next;       logic [3:0] x; (go, x = d) |-> nexttime [3] (out == x); endproperty
  property p_not;        logic [3:0] x; not ((go, x = d) ##3 (out != x)); endproperty
  property p_after;      logic [3:0] x; go |-> ((1'b1, x = d) #-# ##3 (out == x)); endproperty
  property p_if;         logic [3:0] x; (go, x = d) |-> if (x == 4'd0) ##3 (out == 4'd0) else ##3 (out != 4'd0); endproperty
  property p_case;       logic [3:0] x; (go, x = d) |-> case (x) 4'd1: ##3 (out == 4'd1); default: ##3 (out != 4'd1); endcase; endproperty
  // Assigned again: a step, a compound assignment, a part, the variable itself.
  property p_step;       logic [3:0] x; (go, x = d) ##1 (1'b1, x++) |-> ##2 (out + 4'd1 == x); endproperty
  property p_masked;     logic [3:0] x; (go, x = d) ##1 (1'b1, x &= 4'b0011) |-> ##2 ((out & 4'b0011) == x); endproperty
  property p_bit;        logic [3:0] x; (go, x = d) ##1 (1'b1, x[0] = 1'b0) |-> ##2 ((out & 4'b1110) == x); endproperty
  property p_pair;       logic [3:0] x; (go, x = d) |=> (1'b1, x = x + d) |-> ##3 (out + $past(out) == x); endproperty
  // A window or a repetition with bounds on the way: once for each length.
  property p_window;     logic [3:0] x; (go, x = d) |-> ##[3:4] (out == x); endproperty
  property p_window_bad; logic [3:0] x; (go, x = d) |-> ##[1:2] (out == x); endproperty
  property p_wait;       logic [3:0] x; (go, x = d) ##[3:4] 1'b1 |-> (out == x) || ($past(out) == x); endproperty
  property p_wait_bad;   logic [3:0] x; (go, x = d) ##[3:4] 1'b1 |-> (out == x); endproperty
  property p_turns;      logic [3:0] x; (1'b1, x = d)[*1:3] |-> ##1 ($past(d) == x); endproperty
  property p_turns_bad;  logic [3:0] x; (1'b1, x = d)[*2] |-> ##1 (d == x); endproperty
  property p_held;       logic [3:0] x; (go, x = d) ##1 (x == $past(d))[*2] |-> ##2 (out == x); endproperty
  property p_none;       logic [3:0] x; (go, x = d) ##1 (out != x)[*0:2] ##1 1'b1 |-> ##[0:2] (out == x); endproperty
  property p_range;      logic [3:0] x; (go, x = d) |-> eventually [2:3] (out == x); endproperty
  property p_range_bad;  logic [3:0] x; (go, x = d) |-> always [3:4] (out == x); endproperty
  property p_first;      logic [3:0] x; first_match((go, x = d) ##1 1'b1) |-> ##2 (out == x); endproperty
  // Two sides, each with its own variables.
  property p_both;
    logic [3:0] x, y;
    ((go, x = d) ##1 1'b1) intersect (1'b1 ##1 (1'b1, y = d)) |-> ##2 (out == x) ##1 (out == y);
  endproperty
  property p_later;
    logic [3:0] x, y;
    ((go, x = d) ##1 1'b1) and (1'b1 ##2 (1'b1, y = d)) |-> ##1 (out == x) ##2 (out == y);
  endproperty
  property p_either;
    logic [3:0] x;
    (((go, x = d) ##1 1'b1) or (go ##1 (1'b1, x = d))) |-> (##2 (out == x)) or (##3 (out == x));
  endproperty
  property p_either_bad;
    logic [3:0] x;
    (((go, x = d) ##1 1'b1) or (go ##1 (1'b1, x = d))) |-> ##2 (out == x);
  endproperty
  property p_inside;
    logic [3:0] x;
    (1'b1 ##1 (1'b1, x = d)) within (go ##3 1'b1) |-> (x == $past(d, 2)) || (x == $past(d)) || (x == d);
  endproperty
  property p_while;      logic [3:0] x; (go, x = d) ##1 ((e == x) throughout (1'b1 ##2 1'b1)) |-> (out == e); endproperty
  // A start value, and arguments.
  property p_start;      logic [3:0] x = d; go |-> ##3 (out == x); endproperty
  property p_given(local input logic [3:0] x); go |-> ##3 (out == x); endproperty
  sequence s_hands(local output logic [3:0] y); (go, y = d); endsequence
  property p_handed;     logic [3:0] x; s_hands(x) |-> ##3 (out == x); endproperty
  sequence s_more(local inout logic [3:0] y); (1'b1, y++); endsequence
  property p_more;       logic [3:0] x; (go, x = d) ##1 s_more(x) |-> ##2 (out + 4'd1 == x); endproperty
  sequence s_same(logic [3:0] v); ##3 (out == v); endsequence
  property p_passed;     logic [3:0] x; (go, x = d) |-> s_same(x); endproperty
  sequence s_kept;       logic [3:0] x; (go, x = d) ##3 (out == x); endsequence
  property p_told;       logic [3:0] x; (go, x = d) |-> ##1 (e == x); endproperty
  // Not in reach where it is read (IEEE 1800-2017, 16.10): assigned on one
  // side of an `or`, or on both sides of an `intersect`.
  property p_one_side;   logic [3:0] x; ((go, x = d) or (go && e[0])) |-> ##3 (out == x); endproperty
  property p_two_sides;
    logic [3:0] x;
    ((go, x = d) ##1 1'b1) intersect (1'b1 ##1 (1'b1, x = d)) |-> ##2 (out == x);
  endproperty

  l_fixed:      assert property (p_fixed);
  l_fixed_bad:  assert property (p_fixed_bad);
  l_sum:        assert property (p_sum);
  l_two:        assert property (p_two);
  l_next:       assert property (p_next);
  l_not:        assert property (p_not);
  l_after:      assert property (p_after);
  l_if:         assert property (p_if);
  l_case:       assert property (p_case);
  l_step:       assert property (p_step);
  l_masked:     assert property (p_masked);
  l_bit:        assert property (p_bit);
  l_pair:       assert property (p_pair);
  l_window:     assert property (p_window);
  l_window_bad: assert property (p_window_bad);
  l_wait:       assert property (p_wait);
  l_wait_bad:   assert property (p_wait_bad);
  l_turns:      assert property (p_turns);
  l_turns_bad:  assert property (p_turns_bad);
  l_held:       assert property (p_held);
  l_none:       assert property (p_none);
  l_range:      assert property (p_range);
  l_range_bad:  assert property (p_range_bad);
  l_first:      assert property (p_first);
  l_both:       assert property (p_both);
  l_later:      assert property (p_later);
  l_either:     assert property (p_either);
  l_either_bad: assert property (p_either_bad);
  l_inside:     assert property (p_inside);
  l_while:      assert property (p_while);
  l_start:      assert property (p_start);
  l_given:      assert property (p_given(d));
  l_handed:     assert property (p_handed);
  l_more:       assert property (p_more);
  l_passed:     assert property (p_passed);
  l_kept:       assert property (go |-> s_kept);
  m_told:       assume property (p_told);
  l_told:       assert property (go |=> e == $past(d));
  c_seen:       cover property (s_kept ##0 (out == 4'd5));
  n_one_side:   assert property (p_one_side);
  n_two_sides:  assert property (p_two_sides);
endmodule
)sv";

TEST_F(PropertyCheckTests, LocalVariablesReadAtAFixedDistance) {
  const auto outcomes = check(kLocalVariablesInAPipeline, resetBy("rst", true, 1));
  EXPECT_EQ(41u, outcomes.size());
  expectByName(outcomes,
               {{"n_one_side", "local variable `x` read where no assignment reaches it"},
                {"n_two_sides", "local variable `x` read where no assignment reaches it"}},
               {{"c_seen", kCovered}});
}

// A job is taken with a label and ends after at most three more cycles.
const char* kLocalVariablesOfAJob = R"sv(
module top(input logic clk, input logic rst, input logic start, input logic fin,
           input logic [1:0] tag, input logic [15:0] wide,
           output logic busy, output logic [1:0] id, output logic done);
  logic [1:0] n;
  logic got;
  logic [1:0] first;
  logic [15:0] kept;
  wire take = !busy && start;
  assign done = busy && (fin || n == 2'd3);
  always_ff @(posedge clk) begin
    if (rst) begin busy <= 1'b0; n <= 2'd0; got <= 1'b0; end
    else begin
      if (take) begin busy <= 1'b1; id <= tag; kept <= wide; n <= 2'd0; end
      else if (done) busy <= 1'b0;
      else if (busy) n <= n + 2'd1;
      if (take && !got) begin got <= 1'b1; first <= tag; end
    end
  end

  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);

  // Read when the job ends, any number of ticks after the assignment: one
  // copy of the property for each label.
  property p_goto;       logic [1:0] x; (take, x = tag) |=> done[->1] ##0 (id == x); endproperty
  property p_goto_bad;   logic [1:0] x; (take, x = tag) |=> done[->1] ##0 (id != x); endproperty
  property p_until;      logic [1:0] x; (take, x = tag) |=> (id == x) until_with done; endproperty
  property p_until_bad;  logic [1:0] x; (take, x = tag) |=> (id == x + 2'd1) until_with done; endproperty
  property p_always;     logic [1:0] x; (take && !got, x = tag) |=> always (first == x); endproperty
  property p_always_bad; logic [1:0] x; (take, x = tag) |=> always (first == x); endproperty
  property p_live;       logic [1:0] x; (take, x = tag) |=> s_eventually (done && id == x); endproperty
  property p_live_bad;   logic [1:0] x; (take, x = tag) |=> s_eventually (done && id != x); endproperty
  property p_strong;     logic [1:0] x; (take, x = tag) |=> strong(##[0:$] (done && id == x)); endproperty
  property p_through;    logic [1:0] x; (take, x = tag) |=> (id == x) throughout done[->1]; endproperty
  property p_open;       logic [1:0] x; (take, x = tag) ##1 done[->1] |-> (id == x); endproperty
  property p_open_bad;   logic [1:0] x; (take, x = tag) ##[1:$] done |-> (id == x); endproperty
  property p_begin;      logic [1:0] x = tag; take |=> done[->1] ##0 (id == x); endproperty
  property p_begin_bad;  logic [1:0] x = tag; take |=> done[->1] ##0 (id == ~x); endproperty
  property p_moved;      logic [1:0] x; (take, x = tag) ##1 (1'b1, x++) |-> done[->1] ##0 (id + 2'd1 == x); endproperty
  sequence s_job;        logic [1:0] x; (take, x = tag) ##1 done[->1] ##0 (id == x); endsequence
  sequence s_other;      logic [1:0] x; (take, x = tag) ##1 done[->1] ##0 (id == x && x == 2'd2); endsequence
  sequence s_never;      logic [1:0] x; (take, x = tag) ##1 done[->1] ##0 (id != x); endsequence
  // The copies are bounded, a repetition without a bound cannot be written
  // once for each number of turns, and the first match is chosen among all
  // the values.
  property p_wide;       logic [15:0] y; (take, y = wide) |=> done[->1] ##0 (kept == y); endproperty
  property p_unbound;    logic [1:0] x; (start, x = tag)[*1:$] ##1 done |-> (id == x); endproperty
  property p_chosen;     logic [1:0] x; first_match((take, x = tag) ##[1:$] done) |-> (id == x); endproperty
  property p_many;
    logic [6:0] x, y;
    (take, x = wide[6:0], y = wide[13:7]) |=> done[->1] ##0 (kept[6:0] == x && kept[13:7] == y);
  endproperty
  property p_far;        logic [1:0] x; (take, x = tag) |-> ##2049 1'b1 ##2048 (id == x); endproperty

  v_goto:       assert property (p_goto);
  v_goto_bad:   assert property (p_goto_bad);
  v_until:      assert property (p_until);
  v_until_bad:  assert property (p_until_bad);
  v_always:     assert property (p_always);
  v_always_bad: assert property (p_always_bad);
  v_live:       assert property (p_live);
  v_live_bad:   assert property (p_live_bad);
  v_strong:     assert property (p_strong);
  v_through:    assert property (p_through);
  v_open:       assert property (p_open);
  v_open_bad:   assert property (p_open_bad);
  v_begin:      assert property (p_begin);
  v_begin_bad:  assert property (p_begin_bad);
  v_moved:      assert property (p_moved);
  v_named:      assert property (take |-> s_job);
  c_other:      cover property (s_other);
  c_never:      cover property (s_never);
  n_wide:       assert property (p_wide);
  k_unbound_bad: assert property (p_unbound);
  k_chosen:     assert property (p_chosen);
  n_many:       assert property (p_many);
  n_far:        assert property (p_far);
endmodule
)sv";

TEST_F(PropertyCheckTests, LocalVariablesReadAtAnyDistance) {
  const auto outcomes = check(kLocalVariablesOfAJob, resetBy("rst", true, 1));
  EXPECT_EQ(23u, outcomes.size());
  expectByName(outcomes,
               {{"n_many", "local variables that take more than 4096 copies of the property"},
                {"n_far", "a local variable read more than 4096 ticks after its assignment"},
                {"n_wide", "local variable `y` of 16 bits read at a distance from its "
                           "assignment that is not fixed: one copy of the property for each "
                           "of its values is more than 4096 copies"}},
               {{"c_other", kCovered}, {"c_never", kUnreachable}});
}

const char* kLocalVariableOnTwoClocks = R"sv(
// held keeps the first value that comes with go.
module top(input logic clk, input logic clk2, input logic rst, input logic go,
           input logic [1:0] d, output logic [1:0] q, output logic got,
           output logic [1:0] held);
  always_ff @(posedge clk) begin
    q <= d;
    if (rst) got <= 1'b0;
    else if (go && !got) begin got <= 1'b1; held <= d; end
  end
  // Assigned under one clock and read under the other: by its value.
  property p_first;     logic [1:0] x; @(posedge clk) (go && !got, x = d) |=> @(posedge clk2) (held == x); endproperty
  property p_first_bad; logic [1:0] x; @(posedge clk) (go && !got, x = d) |=> @(posedge clk2) (held != x); endproperty
  property p_any_bad;   logic [1:0] x; @(posedge clk) (go, x = d) |=> @(posedge clk2) (held == x); endproperty
  property p_same;      logic [1:0] x; @(posedge clk) (go, x = d) |=> (q == x); endproperty
  k_first:     assert property (disable iff (rst) p_first);
  k_first_bad: assert property (disable iff (rst) p_first_bad);
  k_any_bad:   assert property (disable iff (rst) p_any_bad);
  k_same:      assert property (disable iff (rst) p_same);

  // A sequence on two clocks that is a property by itself: once held is
  // taken it stays, so the value of one tick is the one of the next.
  property p_back;      logic [1:0] y; @(posedge clk) got |=> @(posedge clk2) (1'b1, y = held) ##1 @(posedge clk) (held == y); endproperty
  property p_back_bad;  logic [1:0] y; @(posedge clk) got |=> @(posedge clk2) (1'b1, y = held) ##1 @(posedge clk) (held != y); endproperty
  property p_over;      logic [1:0] y; @(posedge clk2) got |-> (1'b1, y = held) ##1 @(posedge clk) (held == y); endproperty
  property p_over_bad;  logic [1:0] y; @(posedge clk2) got |-> (1'b1, y = held) ##1 @(posedge clk) (held != y); endproperty
  // Alone. Before held is taken, both clocks can tick in the step that
  // takes it.
  sequence s_alone;     logic [2:0] y; @(posedge clk2) (1'b1, y = {got, held}) ##1 @(posedge clk) (!y[2] || held == y[1:0]); endsequence
  sequence s_alone_bad; logic [1:0] y; @(posedge clk2) (1'b1, y = held) ##1 @(posedge clk) (held == y); endsequence
  // The value handed on over three parts, and a window before the change.
  property p_three;      logic [1:0] x, y; @(posedge clk) got |=> @(posedge clk2) (1'b1, x = held) ##1 @(posedge clk) (1'b1, y = x) ##1 @(posedge clk2) (held == y); endproperty
  property p_three_bad;  logic [1:0] x, y; @(posedge clk) got |=> @(posedge clk2) (1'b1, x = held) ##1 @(posedge clk) (1'b1, y = x) ##1 @(posedge clk2) (held != y); endproperty
  property p_window;     logic [1:0] y; @(posedge clk) got |=> (1'b1, y = held) ##[1:2] 1'b1 ##1 @(posedge clk2) (held == y); endproperty
  property p_window_bad; logic [1:0] y; @(posedge clk) got |=> (1'b1, y = held) ##[1:2] 1'b1 ##1 @(posedge clk2) (held != y); endproperty
  // Strong and negated.
  property p_strong;     logic [1:0] y; @(posedge clk2) got |-> strong((1'b1, y = held) ##1 @(posedge clk) (held == y)); endproperty
  property p_strong_bad; logic [1:0] y; @(posedge clk2) got |-> strong((1'b1, y = held) ##1 @(posedge clk) (held != y)); endproperty
  property p_not;        logic [1:0] y; @(posedge clk2) got |-> not ((1'b1, y = held) ##1 @(posedge clk) (held != y)); endproperty
  property p_not_bad;    logic [1:0] y; @(posedge clk2) got |-> not ((1'b1, y = held) ##1 @(posedge clk) (held == y)); endproperty
  // `and` and `or` of two of them join two properties.
  property p_both;       logic [1:0] y, z; @(posedge clk) got |=> (@(posedge clk2) (1'b1, y = held) ##1 @(posedge clk) (held == y)) and (@(posedge clk2) (1'b1, z = held) ##1 @(posedge clk) (held == z)); endproperty
  property p_both_bad;   logic [1:0] y, z; @(posedge clk) got |=> (@(posedge clk2) (1'b1, y = held) ##1 @(posedge clk) (held == y)) and (@(posedge clk2) (1'b1, z = held) ##1 @(posedge clk) (held != z)); endproperty
  property p_either;     logic [1:0] y, z; @(posedge clk) got |=> (@(posedge clk2) (1'b1, y = held) ##1 @(posedge clk) (held != y)) or (@(posedge clk2) (1'b1, z = held) ##1 @(posedge clk) (held == z)); endproperty
  property p_either_bad; logic [1:0] y, z; @(posedge clk) got |=> (@(posedge clk2) (1'b1, y = held) ##1 @(posedge clk) (held != y)) or (@(posedge clk2) (1'b1, z = held) ##1 @(posedge clk) (held != z)); endproperty
  // Covered.
  sequence s_cross;      logic [1:0] x; @(posedge clk) (go && !got, x = d) ##1 @(posedge clk2) (held == x); endsequence
  sequence s_never;      logic [1:0] y; @(posedge clk2) (got, y = held) ##1 @(posedge clk) (held != y); endsequence
  // An `or` of sequences on different clocks inside a sequence is not legal.
  property p_inside;     logic [1:0] y; @(posedge clk) got ##1 ((@(posedge clk2) (1'b1, y = held)) or (@(posedge clk) (1'b1, y = held))) |=> @(posedge clk) (held == y); endproperty
  k_back:       assert property (disable iff (rst) p_back);
  k_back_bad:   assert property (disable iff (rst) p_back_bad);
  k_over:       assert property (disable iff (rst) p_over);
  k_over_bad:   assert property (disable iff (rst) p_over_bad);
  k_alone:      assert property (disable iff (rst) s_alone);
  k_alone_bad:  assert property (disable iff (rst) s_alone_bad);
  k_three:      assert property (disable iff (rst) p_three);
  k_three_bad:  assert property (disable iff (rst) p_three_bad);
  k_window:     assert property (disable iff (rst) p_window);
  k_window_bad: assert property (disable iff (rst) p_window_bad);
  k_strong:     assert property (disable iff (rst) p_strong);
  k_strong_bad: assert property (disable iff (rst) p_strong_bad);
  k_not:        assert property (disable iff (rst) p_not);
  k_not_bad:    assert property (disable iff (rst) p_not_bad);
  k_both:       assert property (disable iff (rst) p_both);
  k_both_bad:   assert property (disable iff (rst) p_both_bad);
  k_either:     assert property (disable iff (rst) p_either);
  k_either_bad: assert property (disable iff (rst) p_either_bad);
  c_cross:      cover property (disable iff (rst) s_cross);
  u_never:      cover property (disable iff (rst) s_never);
  x_inside:     assert property (disable iff (rst) p_inside);
endmodule
)sv";

TEST_F(PropertyCheckTests, LocalVariableOnTwoClocks) {
  const auto outcomes = check(kLocalVariableOnTwoClocks, resetBy("rst", true, 1));
  EXPECT_EQ(25u, outcomes.size());
  expectByName(outcomes,
               {{"x_inside", "`or` of sequences with a part on another clock, with a local "
                             "variable that tells its matches apart"}},
               {{"c_cross", kCovered}, {"u_never", kUnreachable}});
}

const char* kFirstMatchAroundALocalVariable = R"sv(
// A job is taken with a label and ends after at most three more cycles.
module top(input logic clk, input logic rst, input logic start, input logic fin,
           input logic [1:0] tag,
           output logic busy, output logic [1:0] id, output logic done);
  logic [1:0] n;
  wire take = !busy && start;
  assign done = busy && (fin || n == 2'd3);
  always_ff @(posedge clk) begin
    if (rst) begin busy <= 1'b0; n <= 2'd0; end
    else begin
      if (take) begin busy <= 1'b1; id <= tag; n <= 2'd0; end
      else if (done) busy <= 1'b0;
      else if (busy) n <= n + 2'd1;
    end
  end
  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);

  // With the first match the label is the one of the job that ends.
  property p_chosen;     logic [1:0] x; first_match((take, x = tag) ##[1:$] done) |-> (id == x); endproperty
  property p_chosen_bad; logic [1:0] x; first_match((take, x = tag) ##[1:$] done) |-> (id != x); endproperty
  // Without it, a later job ends too.
  property p_all;        logic [1:0] x; ((take, x = tag) ##[1:$] done) |-> (id == x); endproperty
  // The same without a local variable: the label is kept by the design.
  property p_twin;       first_match(take ##[1:$] done) |-> busy; endproperty
  // The first match is the shortest one whatever the value: the value read
  // after it is the one of that match.
  property p_len;        logic [1:0] x; first_match((take, x = tag) ##1 (1'b1)[*0:$] ##1 done) |=> !busy; endproperty
  property p_two;        logic [1:0] x; first_match(((take, x = tag) or (take && tag == 2'd0, x = 2'd3)) ##[1:$] done) |-> (id == x || (id == 2'd0 && x == 2'd3)); endproperty
  property p_two_bad;    logic [1:0] x; first_match(((take, x = tag) or (take && tag == 2'd0, x = 2'd3)) ##[1:$] done) |-> (id == x); endproperty
  sequence s_first;      logic [1:0] x; first_match((take, x = tag) ##[1:$] done) ##0 (id == x && x == 2'd2); endsequence
  sequence s_first_never; logic [1:0] x; first_match((take, x = tag) ##[1:$] done) ##0 (id != x); endsequence
  // The value is read inside the first match too.
  property p_inside;     logic [1:0] x; first_match((take, x = tag) ##[1:$] (done && id == x)) |=> !busy; endproperty
  property p_inside_other; logic [1:0] x; first_match((take, x = tag) ##[1:$] (done && id != x)) |=> !busy; endproperty
  k_chosen:     assert property (p_chosen);
  f_chosen_bad: assert property (p_chosen_bad);
  f_all_bad:        assert property (p_all);
  k_twin:       assert property (p_twin);
  k_len:        assert property (p_len);
  k_two:        assert property (p_two);
  f_two_bad:    assert property (p_two_bad);
  c_first:      cover property (s_first);
  u_first:      cover property (s_first_never);
  k_inside:     assert property (p_inside);
  k_inside_other: assert property (p_inside_other);
endmodule
)sv";

TEST_F(PropertyCheckTests, FirstMatchAroundALocalVariable) {
  const auto outcomes = check(kFirstMatchAroundALocalVariable, resetBy("rst", true, 1));
  EXPECT_EQ(11u, outcomes.size());
  expectByName(outcomes, {}, {{"c_first", kCovered}, {"u_first", kUnreachable}});
}

const char* kLocalVariableInAnOpenRepetition = R"sv(
// A run of `a` is counted, the last word given with `v` is kept, and a
// countdown is loaded and stepped.
module top(input logic clk, input logic rst, input logic a, input logic v,
           input logic [1:0] d, input logic [15:0] wide, input logic ld,
           input logic run, input logic [1:0] d2,
           output logic [2:0] cnt, output logic [1:0] last,
           output logic [15:0] lastw, output logic [1:0] dc, output logic [1:0] sum);
  always_ff @(posedge clk) begin
    if (rst) begin cnt <= 3'd0; sum <= 2'd0; end
    else begin
      cnt <= a ? cnt + 3'd1 : 3'd0;
      sum <= v ? sum + d : 2'd0;
    end
    if (v) begin last <= d; lastw <= wide; end
    if (ld) dc <= d2;
    else if (run) dc <= dc - 2'd1;
  end
  default clocking cb @(posedge clk); endclocking
  default disable iff (rst);

  // A counter that each round steps.
  property p_run;      logic [2:0] x; ($rose(a), x = 3'd1) ##1 (a, x++)[*0:$] ##1 !a |-> (cnt == x); endproperty
  property p_run_bad;  logic [2:0] x; ($rose(a), x = 3'd1) ##1 (a, x++)[*0:$] ##1 !a |-> (cnt == x + 3'd1); endproperty
  property p_fused;    logic [2:0] x; ($rose(a), x = 3'd0) ##0 (a, x++)[*1:$] ##1 !a |-> (cnt == x); endproperty
  property p_least;    logic [2:0] x; ($rose(a), x = 3'd1) ##1 (a, x++)[*2:$] ##1 !a |-> (cnt == x); endproperty
  sequence s_three;    logic [2:0] x; ($rose(a), x = 3'd1) ##1 (a, x++)[*2:$] ##1 (!a && x == 3'd3); endsequence
  sequence s_ten;      logic [2:0] x; ($rose(a), x = 3'd1) ##1 (a, x++)[*2:$] ##1 (!a && x == 3'd2); endsequence
  sequence s_never;    logic [2:0] x; ($rose(a), x = 3'd1) ##1 (a, x++)[*0:$] ##1 (!a && cnt != x); endsequence
  // The last value given is the one that is left.
  property p_last;     logic [1:0] x; (v, x = d)[*1:$] ##1 !v |-> (last == x); endproperty
  property p_last_bad; logic [1:0] x; (v, x = d)[*1:$] ##1 !v |-> (last != x); endproperty
  property p_held;     logic [1:0] x; (v, x = d)[*1:$] ##1 (!v)[*1:$] |-> (last == x); endproperty
  property p_wide;     logic [15:0] y; (v, y = wide)[*1:$] |=> (lastw == y); endproperty
  property p_wide_bad; logic [15:0] y; (v, y = wide)[*2:$] |=> (lastw != y); endproperty
  // A countdown from a value of the design.
  property p_down;     logic [1:0] x; (ld, x = d2) ##1 (run && !ld, x--)[*0:$] ##1 (!run && !ld) |-> (dc == x); endproperty
  property p_down_bad; logic [1:0] x; (ld, x = d2) ##1 (run && !ld, x--)[*1:$] ##1 (!run && !ld) |-> (dc == x + 2'd1); endproperty
  // A round that ends with several values for the values it began with.
  property p_sum;      logic [1:0] x; (!v, x = 2'd0) ##1 (v, x = x + d)[*1:$] ##1 !v |-> (sum == x); endproperty
  property p_either;   logic [2:0] x; ($rose(a), x = 3'd1) ##1 ((a, x++) or (v, x--))[*1:$] ##1 !a |-> (cnt == x); endproperty
  k_run:      assert property (p_run);
  f_run_bad:  assert property (p_run_bad);
  k_fused:    assert property (p_fused);
  k_least:    assert property (p_least);
  c_three:    cover property (s_three);
  c_ten:      cover property (s_ten);
  u_never:    cover property (s_never);
  k_last:     assert property (p_last);
  f_last_bad: assert property (p_last_bad);
  k_held:     assert property (p_held);
  k_wide:     assert property (p_wide);
  f_wide_bad: assert property (p_wide_bad);
  k_down:     assert property (p_down);
  f_down_bad: assert property (p_down_bad);
  n_sum:      assert property (p_sum);
  n_either:   assert property (p_either);
endmodule
)sv";

TEST_F(PropertyCheckTests, LocalVariableAssignedInAnOpenRepetition) {
  const auto outcomes = check(kLocalVariableInAnOpenRepetition, resetBy("rst", true, 1));
  EXPECT_EQ(16u, outcomes.size());
  const char* several = "a local variable assigned inside a repetition that has no upper "
                        "bound, in a round that can end with several values for the values "
                        "it began with";
  expectByName(outcomes, {{"n_sum", several}, {"n_either", several}},
               {{"c_three", kCovered}, {"c_ten", kCovered}, {"u_never", kUnreachable}});
}

// A step number, the value of `v` at step 1, kept from step 2 on, and the
// value of `v` one step earlier.
const char* kLocalVariableUnderPropertyOperators = R"sv(
module top(input logic clk, input logic [1:0] v);
  logic [3:0] t = 4'd0;
  logic [1:0] kept;
  logic [1:0] earlier;
  always_ff @(posedge clk) begin
    t <= t + 4'd1;
    if (t == 4'd1) kept <= v;
    earlier <= v;
  end
  default clocking cb @(posedge clk); endclocking

  // The right side is read at a distance that is not fixed, so each property
  // is written once for each value of `x`. At steps 3 and 4 the kept value
  // is the one that `x` took at step 1.
  property p_alone;     logic [1:0] x; t == 4'd1 |-> ((1'b1, x = v) #=# ((t != 4'd4)[*1:$] ##1 !(x ^ kept))); endproperty
  property p_alone_bad; logic [1:0] x; t == 4'd1 |-> ((1'b1, x = v) #=# ((t != 4'd4)[*1:$] ##1 |(x ^ kept))); endproperty
  property p_both;      logic [1:0] x; t == 4'd1 |-> (((t < 4'd2) and (1'b1, x = v)) #=# ((t != 4'd4)[*1:$] ##1 !(x ^ kept))); endproperty
  property p_both_bad;  logic [1:0] x; t == 4'd1 |-> (((t > 4'd2) and (1'b1, x = v)) #=# ((t != 4'd4)[*1:$] ##1 !(x ^ kept))); endproperty
  // `or`: with a Boolean, and with a property that holds or fails at step 1.
  property p_or;        logic [1:0] x; t == 4'd1 |-> (((1'b1, x = v) #=# ((t != 4'd4)[*1:$] ##1 !(x ^ kept))) or (t == 4'd9)); endproperty
  property p_left;      logic [1:0] x; t == 4'd1 |-> (((1'b1, x = v) #=# ((t != 4'd4)[*1:$] ##1 !(x ^ kept))) or (t == 4'd1 |=> t == 4'd9)); endproperty
  property p_right;     logic [1:0] x; t == 4'd1 |-> (((1'b1, x = v) #=# ((t != 4'd4)[*1:$] ##1 |(x ^ kept))) or (t == 4'd1 |=> t == 4'd2)); endproperty
  property p_none_bad;  logic [1:0] x; t == 4'd1 |-> (((1'b1, x = v) #=# ((t != 4'd4)[*1:$] ##1 |(x ^ kept))) or (t == 4'd1 |=> t == 4'd9)); endproperty
  // `not` and `iff`.
  property p_not;       logic [1:0] x; t == 4'd1 |-> (not ((1'b1, x = v) #=# ((t != 4'd4)[*1:$] ##1 |(x ^ kept)))); endproperty
  property p_not_bad;   logic [1:0] x; t == 4'd1 |-> (not ((1'b1, x = v) #=# ((t != 4'd4)[*1:$] ##1 !(x ^ kept)))); endproperty
  property p_iff;       logic [1:0] x; t == 4'd1 |-> (((1'b1, x = v) #=# ((t != 4'd4)[*1:$] ##1 !(x ^ kept))) iff (t == 4'd1)); endproperty
  property p_iff_bad;   logic [1:0] x; t == 4'd1 |-> (((1'b1, x = v) #=# ((t != 4'd4)[*1:$] ##1 !(x ^ kept))) iff (t == 4'd2)); endproperty
  property p_neither;   logic [1:0] x; t == 4'd1 |-> (((1'b1, x = v) |=> ((t != 4'd4)[*1:$] ##1 |(x ^ kept))) iff (t == 4'd2)); endproperty
  // `until` with a sequence on the right. With no round of the repetition
  // the left side reads, one step later, the value of `v` one step earlier.
  // With a `v` that stays as it is the other one never matches.
  property p_until;     logic [1:0] x; t == 4'd1 |-> (((1'b1, x = v) |=> ((t != 4'd6)[*0:$] ##1 !(x ^ earlier))) until ((t == 4'd3) ##1 (t == 4'd4))); endproperty
  property p_until_bad; logic [1:0] x; t == 4'd1 |-> (((1'b1, x = v) |=> ((t != 4'd6)[*0:$] ##1 |(x ^ earlier))) until ((t == 4'd3) ##1 (t == 4'd4))); endproperty

  w_alone:     assert property (p_alone);
  w_alone_bad: assert property (p_alone_bad);
  w_both:      assert property (p_both);
  w_both_bad:  assert property (p_both_bad);
  w_or:        assert property (p_or);
  w_left:      assert property (p_left);
  w_right:     assert property (p_right);
  w_none_bad:  assert property (p_none_bad);
  w_not:       assert property (p_not);
  w_not_bad:   assert property (p_not_bad);
  w_iff:       assert property (p_iff);
  w_iff_bad:   assert property (p_iff_bad);
  w_neither:   assert property (p_neither);
  w_until:     assert property (p_until);
  w_until_bad: assert property (p_until_bad);
endmodule
)sv";

// A property with a local variable that is read at a distance that is not
// fixed, under the property operators (IEEE 1800-2017, 16.12.3 to 16.12.9
// and 16.12.12): each copy for a value is a property of its own.
TEST_F(PropertyCheckTests, LocalVariableUnderPropertyOperators) {
  const auto outcomes = check(kLocalVariableUnderPropertyOperators, SecResetSpec{});
  EXPECT_EQ(15u, outcomes.size());
  expectByName(outcomes, {});
}

const char* kEndPointsWithALocalVariable = R"sv(
// A job is taken with a label and ends after at most three more cycles.
module top(input logic clk, input logic clk2, input logic rst, input logic start,
           input logic fin, input logic [1:0] tag, input logic v,
           input logic [15:0] wide, input logic go, input logic [1:0] d,
           output logic busy, output logic [1:0] id, output logic done,
           output logic [15:0] lastw, output logic got, output logic [1:0] held);
  logic [1:0] n;
  wire take = !busy && start;
  assign done = busy && (fin || n == 2'd3);
  always_ff @(posedge clk) begin
    if (rst) begin busy <= 1'b0; n <= 2'd0; got <= 1'b0; end
    else begin
      if (take) begin busy <= 1'b1; id <= tag; n <= 2'd0; end
      else if (done) busy <= 1'b0;
      else if (busy) n <= n + 2'd1;
      if (go && !got) begin got <= 1'b1; held <= d; end
    end
    if (v) lastw <= wide;
  end

  // A sequence with a local variable of its own, whose end is read.
  sequence s_job;  logic [1:0] x; @(posedge clk) (take && !rst, x = tag) ##1 done[->1] ##0 (id == x); endsequence
  sequence s_bad;  logic [1:0] x; @(posedge clk) (take && !rst, x = tag) ##1 done[->1] ##0 (id != x); endsequence
  k_end:      assert property (@(posedge clk) disable iff (rst) done |-> s_job.triggered);
  f_end_bad:  assert property (@(posedge clk) disable iff (rst) done |-> s_bad.triggered);
  k_never:    assert property (@(posedge clk) disable iff (rst) !s_bad.triggered);
  u_bad:      cover property (@(posedge clk) disable iff (rst) s_bad.triggered);
  c_job:      cover property (@(posedge clk) disable iff (rst) s_job.triggered);

  // A variable given to the sequence leaves its end point with a value.
  sequence s_take(lv); @(posedge clk) (take && !rst, lv = tag) ##1 done[->1]; endsequence
  sequence s_two(lv);  @(posedge clk) ((take && !rst, lv = tag) or (take && !rst, lv = ~tag)) ##1 done[->1]; endsequence
  sequence s_word(lv); @(posedge clk) (v, lv = wide) ##1 !v; endsequence
  property p_out;      logic [1:0] w; @(posedge clk) s_take(w).triggered |-> (id == w); endproperty
  property p_out_bad;  logic [1:0] w; @(posedge clk) s_take(w).triggered |-> (id != w); endproperty
  property p_later;    logic [1:0] w; @(posedge clk) s_take(w).triggered ##1 (!take)[*0:$] ##1 take |-> (id == w); endproperty
  property p_later_bad; logic [1:0] w; @(posedge clk) s_take(w).triggered ##1 (!take)[*0:$] ##1 take |=> (id == w); endproperty
  property p_two;      logic [1:0] w; @(posedge clk) s_two(w).triggered |-> (id == w || id == ~w); endproperty
  property p_two_bad;  logic [1:0] w; @(posedge clk) s_two(w).triggered |-> (id == w); endproperty
  property p_word;     logic [15:0] y; @(posedge clk) s_word(y).triggered |-> (lastw == y); endproperty
  property p_word_bad; logic [15:0] y; @(posedge clk) s_word(y).triggered |-> (lastw != y); endproperty
  // Not the whole Boolean: nothing leaves, any value will do.
  property p_part;     logic [1:0] w; @(posedge clk) done |-> (1'b1 && s_take(w).triggered); endproperty
  property p_part_bad; logic [1:0] w; @(posedge clk) done |-> !s_take(w).triggered; endproperty
  k_out:       assert property (disable iff (rst) p_out);
  f_out_bad:   assert property (disable iff (rst) p_out_bad);
  k_later:     assert property (disable iff (rst) p_later);
  f_later_bad: assert property (disable iff (rst) p_later_bad);
  k_two:       assert property (disable iff (rst) p_two);
  f_two_bad:   assert property (disable iff (rst) p_two_bad);
  k_word:      assert property (disable iff (rst) p_word);
  f_word_bad:  assert property (disable iff (rst) p_word_bad);
  k_part:      assert property (disable iff (rst) p_part);
  f_part_bad:  assert property (disable iff (rst) p_part_bad);

  // The end of a sequence on another clock.
  sequence s_cap(lv); @(posedge clk) (go && !got && !rst, lv = d); endsequence
  property p_met;      logic [1:0] w; @(posedge clk2) s_cap(w).matched |-> (held == w); endproperty
  property p_met_bad;  logic [1:0] w; @(posedge clk2) s_cap(w).matched |-> (held != w); endproperty
  k_met:       assert property (disable iff (rst) p_met);
  f_met_bad:   assert property (disable iff (rst) p_met_bad);
endmodule
)sv";

TEST_F(PropertyCheckTests, EndPointOfASequenceWithALocalVariable) {
  const auto outcomes = check(kEndPointsWithALocalVariable, resetBy("rst", true, 1));
  EXPECT_EQ(17u, outcomes.size());
  expectByName(outcomes, {}, {{"u_bad", kUnreachable}, {"c_job", kCovered}});
}

const char* kLocalVariablesInRecursiveProperties = R"sv(
// A free-running counter, a job of three cycles with a label, and a
// register pair that adds up.
module top(input logic clk, input logic rst, input logic start, input logic [1:0] tag,
           output logic [1:0] cnt, output logic [3:0] c4, output logic busy,
           output logic [1:0] id, output logic [7:0] fa, output logic first);
  logic [1:0] left;
  logic [7:0] fb;
  wire take = start && !busy && !rst;
  assign busy = left != 2'd0;
  always_ff @(posedge clk) begin
    if (rst) begin
      cnt <= 2'd0; c4 <= 4'd0; left <= 2'd0; fa <= 8'd0; fb <= 8'd1; first <= 1'b1;
    end else begin
      cnt <= cnt + 2'd1; c4 <= c4 + 4'd1; first <= 1'b0;
      fa <= fb; fb <= fa + fb;
      if (take) begin left <= 2'd3; id <= tag; end
      else if (busy) left <= left - 2'd1;
    end
  end

  // A local variable formal argument that steps with the design.
  property p_step(local input logic [1:0] x);
    (cnt == x) and nexttime p_step(x + 2'd1);
  endproperty
  property p_from;     logic [1:0] v; (1'b1, v = cnt) |-> p_step(v); endproperty
  property p_from_bad; logic [1:0] v; (1'b1, v = cnt) |-> p_step(v + 2'd1); endproperty
  k_step:     assert property (@(posedge clk) disable iff (rst) p_from);
  f_step_bad: assert property (@(posedge clk) disable iff (rst) p_from_bad);

  // A count that ends the recursion.
  property p_down(local input int n);
    (n > 0) |-> (busy and nexttime p_down(n - 1));
  endproperty
  k_down:     assert property (@(posedge clk) disable iff (rst) take |=> p_down(3));
  f_down_bad: assert property (@(posedge clk) disable iff (rst) take |=> p_down(4));
  property p_left(local input int n);
    if (n > 0) (busy and nexttime p_left(n - 1)) else !busy;
  endproperty
  k_left:     assert property (@(posedge clk) disable iff (rst) take |=> p_left(3));
  f_left_bad: assert property (@(posedge clk) disable iff (rst) take |=> p_left(2));

  // Two values that add up.
  property p_sum(local input int a, b, n, int sig);
    (n > 0) |-> ((sig == a) and (1'b1 |=> p_sum(b, a + b, n - 1, sig)));
  endproperty
  k_sum:     assert property (@(posedge clk) disable iff (rst) first |=> p_sum(1, 1, 12, fa));
  f_sum_bad: assert property (@(posedge clk) disable iff (rst) first |=> p_sum(1, 1, 14, fa));

  // A local variable of the property around, handed on as it is.
  property p_keep(f);
    (id == f) and (busy |=> p_keep(f));
  endproperty
  property p_job;     logic [1:0] v; (take, v = tag) |=> p_keep(v); endproperty
  k_keep:     assert property (@(posedge clk) disable iff (rst) p_job);
  property p_job_bad; logic [1:0] v; (take, v = tag) |=> p_keep(~v); endproperty
  f_keep_bad: assert property (@(posedge clk) disable iff (rst) p_job_bad);

  // A local variable of the recursive property itself: a new one each time.
  property p_each;     logic [1:0] w; (take, w = tag) |=> ((id == w) and nexttime p_each); endproperty
  property p_each_bad; logic [1:0] w; (take, w = tag) |=> ((id != w) and nexttime p_each_bad); endproperty
  k_each:     assert property (@(posedge clk) disable iff (rst) p_each);
  f_each_bad: assert property (@(posedge clk) disable iff (rst) p_each_bad);

  // Two properties that call one another.
  property p_a(local input logic [1:0] x); (cnt == x) and nexttime p_b(x + 2'd1); endproperty
  property p_b(local input logic [1:0] y); (cnt == y) and nexttime p_a(y + 2'd1); endproperty
  property p_ab;     logic [1:0] v; (1'b1, v = cnt) |-> p_a(v); endproperty
  k_mutual:   assert property (@(posedge clk) disable iff (rst) p_ab);
  property p_c(local input logic [1:0] x); (cnt == x) and nexttime p_d(x + 2'd1); endproperty
  property p_d(local input logic [1:0] y); (cnt == y) and nexttime p_c(y); endproperty
  property p_cd;     logic [1:0] v; (1'b1, v = cnt) |-> p_c(v); endproperty
  f_mutual_bad: assert property (@(posedge clk) disable iff (rst) p_cd);

  // 16 values come back, 256 do not.
  property p_wrap(local input logic [3:0] x); (c4 == x) and nexttime p_wrap(x + 4'd1); endproperty
  k_wrap:      assert property (@(posedge clk) disable iff (rst) first |=> p_wrap(4'd1));
  f_wrap_bad:  assert property (@(posedge clk) disable iff (rst) first |=> p_wrap(4'd2));
  property p_far(local input logic [7:0] x); (c4 == x[3:0]) and nexttime p_far(x + 8'd1); endproperty
  n_far:      assert property (@(posedge clk) disable iff (rst) first |=> p_far(8'd1));
  // A count taken from the design: one copy for each of its values.
  property p_len(local input logic [1:0] n);
    (n > 0) |-> (busy and nexttime p_len(n - 2'd1));
  endproperty
  property p_int(local input int n);
    (n > 0) |-> (busy and nexttime p_int(n - 1));
  endproperty
  k_len:      assert property (@(posedge clk) disable iff (rst) take |=> p_len(left));
  k_len_bad:  assert property (@(posedge clk) disable iff (rst) take |=> nexttime p_len(left + 2'd1));
  n_int:      assert property (@(posedge clk) disable iff (rst) take |=> p_int(left));
  // Other arguments that change places.
  property p_rot(a, b, local input logic x); (a || b || x) and nexttime p_rot(b, a, x); endproperty
  n_rot:      assert property (@(posedge clk) disable iff (rst) p_rot(busy, !busy, 1'b0));
  // With a value that decides it: the local variable argument is kept.
  property p_rot_from(logic x);
    @(posedge clk) disable iff (rst) p_rot(busy, first, x);
  endproperty
  k_rot:      assert property (p_rot_from(1'b1));
  k_rot_bad:  assert property (p_rot_from(1'b0));
endmodule
)sv";

TEST_F(PropertyCheckTests, LocalVariablesInRecursiveProperties) {
  const auto outcomes = check(kLocalVariablesInRecursiveProperties, resetBy("rst", true, 1));
  EXPECT_EQ(23u, outcomes.size());
  expectByName(outcomes,
               {{"n_int", "local variable `n` of 32 bits read at a distance from its "
                          "assignment that is not fixed"},
                {"n_far", "a recursive property whose local variables do not come back to "
                          "values they had within 128 instances"}});
}

const char* kRecursiveCallForms = R"sv(
// A counter that runs freely from 0.
module top(input logic clk);
  logic [3:0] t = 4'd0;
  always_ff @(posedge clk) t <= t + 4'd1;
  default clocking cb @(posedge clk); endclocking

  // The call in parentheses: from step 2 the condition is due in steps 2, 3
  // and 4, and no longer in step 5.
  property p_down(c, local input logic [1:0] n);
    (n != 2'd0) |-> (c and (1'b1 |=> (p_down(c, n - 2'd1))));
  endproperty
  w_par:     assert property ((t == 4'd2) |-> p_down(t != 4'd5, 2'd3));
  w_par_bad: assert property ((t == 4'd2) |-> p_down(t != 4'd4, 2'd3));
  property p_next(c, local input logic [1:0] n);
    (n != 2'd0) |-> (c and nexttime (p_next(c, n - 2'd1)));
  endproperty
  w_next:     assert property ((t == 4'd2) |-> p_next(t != 4'd5, 2'd3));
  w_next_bad: assert property ((t == 4'd2) |-> p_next(t != 4'd4, 2'd3));

  // Arguments given by name, in another order than the declaration's.
  property p_walk(c, local input logic [1:0] n);
    (n != 2'd0) |-> (c and (1'b1 |=> p_walk(.n(n - 2'd1), .c(c))));
  endproperty
  w_name:     assert property ((t == 4'd2) |-> p_walk(t != 4'd5, 2'd3));
  w_name_bad: assert property ((t == 4'd2) |-> p_walk(t != 4'd4, 2'd3));
  // The two change places: `x` is due in steps 2 and 4, `y` in steps 3 and 5.
  property p_turn(x, y);
    x and (1'b1 |=> ((t == 4'd6) or p_turn(.y(x), .x(y))));
  endproperty
  w_turn:     assert property ((t == 4'd2) |-> p_turn(!t[0], t < 4'd6));
  w_turn_bad: assert property ((t == 4'd2) |-> p_turn(!t[0], t < 4'd5));

  // Two instances of itself, each with a value of its own. From 3 in step s
  // the values are 2 and 1 in step s + 1, then 1 in step s + 2. Begun in
  // step 5 only the first instance fails, with 2 in step 6. Begun in step 4
  // only the second one does, with 1 in step 5.
  property p_seek(local input logic [1:0] n);
    (n != 2'd0) |-> ((t[1:0] != n) and (1'b1 |=> (p_seek(n - 2'd1) and p_seek(n >> 1))));
  endproperty
  w_seek:       assert property ((t == 4'd6) |-> p_seek(2'd3));
  w_first_bad:  assert property ((t == 4'd5) |-> p_seek(2'd3));
  w_second_bad: assert property ((t == 4'd4) |-> p_seek(2'd3));
  // The same with a start value that the design gives: 3 in both.
  w_read:       assert property ((t == 4'd6) |-> p_seek(t[2:1]));
  w_read_bad:   assert property ((t == 4'd5) |-> p_seek(t[2:1] + 2'd1));

  // One of two instances, by a condition: 2 in step 3, then 0 in step 4.
  property p_pick(c, local input logic [1:0] n);
    (n != 2'd0) |-> (c and (1'b1 |=> (if (t[0]) p_pick(c, n - 2'd1) else p_pick(c, 2'd0))));
  endproperty
  w_pick:     assert property ((t == 4'd2) |-> p_pick(t != 4'd4, 2'd3));
  w_pick_bad: assert property ((t == 4'd2) |-> p_pick(t != 4'd3, 2'd3));

  // One instance after a sequence with matches of two lengths, with a start
  // value that the design gives: 2 in step 2, then 1 in steps 3 and 4.
  property p_run(c, local input logic [1:0] n);
    (n != 2'd0) |-> (c and (1'b1[*1:2] |=> p_run(c, n - 2'd1)));
  endproperty
  w_run:     assert property ((t == 4'd2) |-> p_run(t != 4'd5, t[1:0]));
  w_run_bad: assert property ((t == 4'd2) |-> p_run(t != 4'd4, t[1:0]));

  // A value of the property around, read after a wait without a bound, with
  // one of two instances. From step 2 the value is compared in steps 3 and
  // 5, with 1 and with 2. From step 6 it is compared in step 7 only: the
  // first instance ends it in step 8, and the second one would compare it
  // with 0 in step 9.
  property p_wait(local input logic [1:0] want, local input logic [1:0] n);
    (n != 2'd0) |-> ((t[0])[->1] |-> ((t[2:1] != want) and
        (1'b1 |=> (if (t[3]) p_wait(want, 2'd0) else p_wait(want, n - 2'd1)))));
  endproperty
  property p_from(logic [1:0] add, logic [3:0] s);
    logic [1:0] v;
    (t == s, v = t[1:0] + add) |=> p_wait(v, 2'd2);
  endproperty
  w_wait:     assert property (p_from(2'd1, 4'd2));
  w_wait_bad: assert property (p_from(2'd0, 4'd2));
  w_stop:     assert property (p_from(2'd2, 4'd6));
endmodule
)sv";

// The instances of a recursive property in its own body (IEEE 1800-2017,
// 16.12.17): in parentheses, with arguments given by name (16.8), and several
// of them with a local variable argument.
TEST_F(PropertyCheckTests, RecursiveCallForms) {
  const auto outcomes = check(kRecursiveCallForms, SecResetSpec{});
  EXPECT_EQ(20u, outcomes.size());
  expectByName(outcomes, {});
}

const char* kRecursiveLocalsWithOtherArguments = R"sv(
// A step counter t, a counter r of three steps, and zr: what t[1] was one
// step before where t[0] was 1 there, else 0.
module top(input logic clk);
  logic [3:0] t = 4'd0;
  always_ff @(posedge clk) t <= t + 4'd1;
  logic [1:0] r = 2'd0;
  always_ff @(posedge clk) r <= r == 2'd2 ? 2'd0 : r + 2'd1;
  logic zr = 1'b0;
  always_ff @(posedge clk) zr <= t[0] ? t[1] : 1'b0;
  wire [1:0] u = 2'd1;
  wire [1:0] w = 2'd2;
  wire o = t[0];
  wire e = !t[0];
  wire h = t[1];
  wire g = t != 4'd2;
  wire q1 = t[1:0] == 2'd1;
  wire p6 = t != 4'd6;
  wire z5 = r == 2'd2 && t != 4'd5;
  wire zb = t == 4'd4 ? !zr : zr;
  default clocking cb @(posedge clk); endclocking

  // x at step s, y at s + 1, x at s + 2: n checks.
  property p_swap(x, y, local input logic [1:0] n);
    (n != 0) |-> (x and (1 |=> p_swap(y, x, n - 1)));
  endproperty
  s_two:        assert property ((t == 4'd0) |-> p_swap(e, o, 2));
  s_three:      assert property (e |-> p_swap(e, o, 3));
  s_first_bad:  assert property ((t == 4'd0) |-> p_swap(o, e, 2));
  s_second_bad: assert property ((t == 4'd0) |-> p_swap(e, t != 4'd1, 3));
  s_third_bad:  assert property ((t == 4'd0) |-> p_swap(g, o, 3));
  // The same with the local variable argument first.
  property p_lead(local input logic [1:0] n, untyped x, y);
    (n != 0) |-> (x and (1 |=> p_lead(n - 1, y, x)));
  endproperty
  l_three:      assert property ((t == 4'd0) |-> p_lead(3, e, o));
  l_third_bad:  assert property ((t == 4'd0) |-> p_lead(3, g, o));
  // Without an end: of each four steps, x at the first and the third, y at
  // the second, nothing at the fourth.
  property p_ring(x, y, local input logic [1:0] n);
    (x || n == 3) and nexttime p_ring(y, x, n + 2'd1);
  endproperty
  r_ring:       assert property ((t[1:0] == 2'd0) |-> p_ring(e, q1, 2'd0));
  r_x_bad:      assert property ((t == 4'd0) |-> p_ring(p6, q1, 2'd0));
  r_y_bad:      assert property ((t == 4'd0) |-> p_ring(e, q1 && t != 4'd5, 2'd0));
  // A variable that the body declares. h at s + 1 is not o at s for s = 2 and
  // 3 of each four: from step 2, x at 2, y at 3, z at 4.
  property p_keep(x, y, z);
    logic v;
    (1, v = o) |-> (x and (1 |=> (!(h ^ v) or p_keep(y, z, x))));
  endproperty
  k_keep:       assert property ((t == 4'd2) |-> p_keep(t == 4'd2, t == 4'd3, t == 4'd4));
  k_keep_bad:   assert property ((t == 4'd2) |-> p_keep(t == 4'd2, t == 4'd3, t == 4'd5));
  // Its value is never the one of the step after: x, y, z in turn for ever.
  property p_round(x, y, z);
    logic [1:0] v;
    (1, v = t[1:0]) |-> (x and (1 |=> ((t[1:0] ^ v) == 2'd0 or p_round(y, z, x))));
  endproperty
  n_round:      assert property ((r == 2'd0) |-> p_round(r == 2'd0, r == 2'd1, r == 2'd2));
  n_round_bad:  assert property ((t == 4'd0) |-> p_round(r == 2'd0, r == 2'd1, z5));
  // A variable that begins as an argument: z is what x, then y, then x was
  // one step before.
  property p_from(x, y, z);
    logic v = x;
    1'b1 |=> (!(z ^ v) and p_from(y, x, z));
  endproperty
  f_from:       assert property ((t == 4'd0) |-> p_from(o, h, zr));
  f_from_bad:   assert property ((t == 4'd0) |-> p_from(o, h, zb));
  // Two instances, one of them with the arguments in the other order: for
  // n = 3, x at s to s + 2 and y at s + 1 and s + 2.
  property p_both(x, y, local input logic [1:0] n);
    (n != 0) |-> (x and (1 |=> (p_both(y, x, n - 2'd1) and p_both(x, y, n - 2'd1))));
  endproperty
  b_both:       assert property ((t == 4'd0) |-> p_both(t != 4'd5, t >= 4'd1, 2'd3));
  b_early_bad:  assert property ((t == 4'd0) |-> p_both(t != 4'd5, t >= 4'd2, 2'd3));
  b_late_bad:   assert property ((t == 4'd0) |-> p_both(t != 4'd9, t != 4'd2, 2'd3));
  // Two properties that name each other: x at s, y at s + 1 and s + 2.
  property p_ping(x, y, local input logic [1:0] n);
    (n != 0) |-> (x and (1 |=> p_pong(y, x, n - 2'd1)));
  endproperty
  property p_pong(x, y, local input logic [1:0] n);
    (n != 0) |-> (x and (1 |=> p_ping(x, y, n - 2'd1)));
  endproperty
  j_ping:       assert property ((t == 4'd0) |-> p_ping(t == 4'd0, t == 4'd1 || t == 4'd2, 2'd3));
  j_ping_bad:   assert property ((t == 4'd0) |-> p_ping(t == 4'd0, t == 4'd1, 2'd3));
  // An argument that reads a variable of the property around: y at steps 1
  // and 3.
  property p_alt(x, y);
    x and ((t >= 4'd3) or nexttime p_alt(y, x));
  endproperty
  property p_set(y, logic [1:0] k);
    logic [1:0] v;
    (t == 4'd0, v = t[1:0] + 2'd1) |-> p_alt((v ^ k) == 2'd0, y);
  endproperty
  v_set:        assert property (p_set(o, 2'd1));
  v_late_bad:   assert property (p_set(t == 4'd1, 2'd1));
  v_first_bad:  assert property (p_set(o, 2'd2));
  // A local variable that is given on as another argument: y where x is 1,
  // at s and at s + 2.
  property p_give(untyped x, y, local input logic [1:0] n);
    (n != 2'd3) |-> ((x != 2'd1 || y) and (1'b1 |=> p_give(n, y, n + 2'd1)));
  endproperty
  g_give:       assert property ((t == 4'd0) |-> p_give(u, e, 2'd0));
  g_give_bad:   assert property ((t == 4'd0) |-> p_give(u, t == 4'd0, 2'd0));
  // A value computed from an argument that stays. For a step of 1: y at
  // s + 1 and x at s + 2. For a step of 2: y at every odd step.
  property p_stay(untyped k, x, y, local input logic [1:0] n);
    (n != 2'd3) |-> ((x || n == 2'd0) and (1'b1 |=> p_stay(k, y, x, n + k)));
  endproperty
  y_one:        assert property ((t == 4'd0) |-> p_stay(u, t == 4'd2, t == 4'd1, 2'd0));
  y_one_bad:    assert property ((t == 4'd0) |-> p_stay(u, t == 4'd1, t == 4'd1, 2'd0));
  y_two:        assert property ((t == 4'd0) |-> p_stay(w, t == 4'd9, o, 2'd0));
  y_two_bad:    assert property ((t == 4'd0) |-> p_stay(w, t == 4'd9, o && t != 4'd5, 2'd0));
  // Not followed: a value computed from an argument that changes places.
  property p_moved(logic [1:0] k, untyped x, y, local input logic [1:0] n);
    (t != 4'd2 || n == k) and ((t >= 4'd2) or nexttime p_moved(k, y, y, n + x));
  endproperty
  x_moved:      assert property ((t == 4'd0) |-> p_moved(2'd3, u, w, 2'd0));
endmodule
)sv";

// A recursive property with local variables whose other arguments change
// places (IEEE 1800-2017, 16.12.17): a local variable argument, which begins
// with the value of its actual argument where the instance stands (16.8.2),
// and a variable that the body declares, which is new in each instance
// (16.10).
TEST_F(PropertyCheckTests, RecursiveLocalsWithOtherArguments) {
  const auto outcomes = check(kRecursiveLocalsWithOtherArguments, SecResetSpec{});
  EXPECT_EQ(31u, outcomes.size());
  expectByName(outcomes,
               {{"x_moved", "whose value names a formal argument that does not stand for "
                            "the same in every instance"}});
}

const char* kCoverWithALocalVariable = R"sv(
// A job takes a label of several widths and gives it back when it ends.
module top(input logic clk, input logic rst, input logic start, input logic fin, input logic [1:0] t2, input logic [2:0] t3, input logic [3:0] t4, input logic [4:0] t5, input logic [5:0] t6, input logic [7:0] t8, input logic [9:0] t10, output logic busy, output logic done);
  wire take = start && !busy && !rst;
  assign done = busy && fin;
  always_ff @(posedge clk) begin
    if (rst) busy <= 1'b0;
    else if (take) busy <= 1'b1;
    else if (done) busy <= 1'b0;
  end
  logic [3:0] id4;
  always_ff @(posedge clk) if (take) id4 <= t4;
  sequence s_ok4;  logic [3:0] x; (take, x = t4) ##1 (!done)[*0:$] ##1 done && (id4 == x); endsequence
  sequence s_no4;  logic [3:0] x; (take, x = t4) ##1 (!done)[*0:$] ##1 done && (id4 != x); endsequence
  c_ok4: cover property (@(posedge clk) disable iff (rst) s_ok4);
  u_no4: cover property (@(posedge clk) disable iff (rst) s_no4);
  property p_as4; logic [3:0] x4; (take, x4 = t4) ##1 (!done)[*0:$] ##1 done |-> (id4 == x4); endproperty
  k_as4: assert property (@(posedge clk) disable iff (rst) p_as4);
endmodule
)sv";

// One copy for each of the 16 values, which decide on the four bits.
TEST_F(PropertyCheckTests, CoverWithALocalVariableReadAtAnyDistance) {
  const auto outcomes = check(kCoverWithALocalVariable, resetBy("rst", true, 1));
  EXPECT_EQ(3u, outcomes.size());
  expectByName(outcomes, {}, {{"c_ok4", kCovered}, {"u_no4", kUnreachable}});
}

const char* kInferredValueFunctions = R"sv(
// `$inferred_clock` and `$inferred_disable` as the default values of
// arguments: each stands for the clock, or for the default disable
// condition, in force where the property or the sequence is instantiated.
module top(input logic clk, input logic ck2, input logic rst, input logic clr,
           input logic off, input logic [3:0] d);
  logic [3:0] q, q2;
  logic t1;
  always_ff @(posedge clk) q <= clr ? '0 : d;
  always_ff @(posedge ck2) q2 <= d;
  always_ff @(posedge clk) t1 <= ~t1;
  default clocking cb @(posedge clk); endclocking
  default disable iff (clr);
  property follows(s, e, ck = $inferred_clock, r = $inferred_disable);
    @ck disable iff (r) s |=> e;
  endproperty
  property plain(s, e, r = $inferred_disable);
    disable iff (r) s |=> e;
  endproperty
  sequence seen(s, ck = $inferred_clock);
    @ck s;
  endsequence
  property own(ck = $inferred_clock);
    @(posedge ck2) 1 |=> @ck (t1 ##1 !t1 or !t1 ##1 t1);
  endproperty
  // The default clocking and the default disable condition.
  k_item: assert property (follows(d == 4'd3, q == 4'd3));
  k_item_bad: assert property (follows(d == 4'd3, q == 4'd4));
  // Arguments that are given are used as they are.
  k_named: assert property (follows(d == 4'd3, q == 4'd3, posedge clk, clr));
  k_dis: assert property (plain(d == 4'd3, q == 4'd3));
  k_nodis_bad: assert property (follows(d == 4'd3, q == 4'd3, posedge clk, off));
  // The clock of the block.
  always @(posedge clk) begin
    k_block: assert property (follows(d == 4'd3, q == 4'd3));
  end
  // The clock written around an instance that is not the whole property.
  k_flow: assert property (@(posedge ck2) seen(d == 4'd3) |=> q2 == 4'd3);
  k_flow_bad: assert property (@(posedge ck2) seen(d == 4'd3) |=> q2 == 4'd4);
  // The clock where the property is instantiated, not the one that is in
  // force where its body reads the argument.
  k_own: assert property (own());
  k_own_bad: assert property (@(posedge ck2) own());
endmodule
)sv";

const char* kInferredWithoutADefaultClocking = R"sv(
module top(input logic clk, input logic rst, input logic [3:0] d);
  logic [3:0] q;
  always_ff @(posedge clk) q <= d;
  property follows(s, e, ck = $inferred_clock, r = $inferred_disable);
    @ck disable iff (r) s |=> e;
  endproperty
  always @(posedge clk) begin
    n_block: assert property (follows(d == 4'd3, q == 4'd3));
  end
  n_named: assert property (follows(d == 4'd3, q == 4'd3, posedge clk));
  x_none: assert property (follows(d == 4'd3, q == 4'd3));
endmodule
)sv";

const char* kInferredInACheckerArgument = R"sv(
// As the default value of an argument of a checker, an inferred value
// function is read where the checker is instantiated.
checker late(logic x, logic y, event clock = $inferred_clock,
             logic off = $inferred_disable);
  k_follow: assert property (@clock disable iff (off) x |=> y);
  k_bad: assert property (@clock x |=> y);
  k_back_bad: assert property (@clock disable iff (off) y |=> x);
endchecker
checker own(logic x, logic y, event clock = $inferred_clock);
  // Not the default clocking of the checker itself.
  default clocking @(negedge x); endclocking
  o_follow: assert property (@clock x |=> y);
endchecker
module top(input logic clk, input logic rst, input logic clr, input logic a,
           output logic q);
  default clocking ticks @(posedge clk); endclocking
  default disable iff (clr);
  logic was;
  always_ff @(posedge clk) q <= clr ? 1'b0 : a;
  always_ff @(posedge clk) was <= clr;
  late u_late(a, q);
  own u_own(a, q || was);
endmodule
)sv";

// IEEE 1800-2017, 16.14.7 and 17.4.
TEST_F(PropertyCheckTests, InferredClockAndDisableFunctions) {
  const auto outcomes = check(kInferredValueFunctions, resetBy("rst", true, 1));
  EXPECT_EQ(10u, outcomes.size());
  expectByName(outcomes, {});
  const auto alone = check(kInferredWithoutADefaultClocking, resetBy("rst", true, 1));
  EXPECT_EQ(3u, alone.size());
  expectByName(alone,
               {{"x_none", "`$inferred_clock` where no clocking event is in force"}});
  const auto checkers = check(kInferredInACheckerArgument, resetBy("rst", true, 1));
  EXPECT_EQ(4u, checkers.size());
  expectByName(checkers, {});
}

const char* kInitialBlockAssertions = R"sv(
// A concurrent assertion of an initial block has one attempt, which begins
// at the first tick of its clock.
module top(input logic clk, input logic rst, input logic go);
  logic r = 1'b0;
  logic [1:0] n = 2'd0;
  logic r_go;
  always_ff @(posedge clk) r <= 1'b1;
  always_ff @(posedge clk) n <= n + 2'd1;
  always_ff @(posedge clk) r_go <= go;
  default clocking cb @(posedge clk); endclocking
  initial begin
    i_once: assert property (!r);
    i_next: assert property (!r ##1 r);
    i_late_bad: assert property (##1 !r);
    // A condition around it is read on the start state.
    if (go) i_cond: assert property (go);
    if (go) i_cond_bad: assert property (!go);
    i_cov: cover property (!r ##1 r);
    i_never: cover property (r);
    i_third: assert property (##3 n == 2'd3);
    i_third_bad: assert property (##2 n == 2'd3);
  end
  initial i_always: assert property (always (r |=> r));
  initial i_always_bad: assert property (always !r);
  // A `const'` cast keeps the value of the first step.
  initial i_kept: assert property (const'(go) == go);
  initial i_kept_next: assert property (##1 r_go == const'(go));
  initial i_kept_bad: assert property (##2 r_go == const'(go));
  initial x_gate: assert property (@(posedge clk iff go) const'(go) |-> go);
  // Outside an initial block the same property is tried at every tick.
  o_every_bad: assert property (!r);
endmodule
)sv";

const char* kInitialBlockOnASecondClock = R"sv(
module top(input logic clk, input logic ck2, input logic rst, input logic go);
  logic r = 1'b0;
  logic s = 1'b0;
  always_ff @(posedge clk) r <= 1'b1;
  always_ff @(posedge ck2) s <= 1'b1;
  initial begin
    t_first: assert property (@(posedge ck2) !s);
    t_next: assert property (@(posedge ck2) !s ##1 s);
    t_late_bad: assert property (@(posedge ck2) ##1 !s);
    // The other clock may have ticked before the first tick of this one.
    t_other_bad: assert property (@(posedge ck2) !r);
    if (!r) t_cond: assert property (@(posedge ck2) !s);
    if (r) t_cond_never: cover property (@(posedge ck2) 1);
    t_cov: cover property (@(posedge ck2) !s ##1 s);
  end
  t_every_bad: assert property (@(posedge ck2) !s);
endmodule
)sv";

// IEEE 1800-2017, 16.12.11 and 16.14.6.
TEST_F(PropertyCheckTests, ConcurrentAssertionsOfInitialBlocks) {
  const auto outcomes = check(kInitialBlockAssertions, SecResetSpec{});
  EXPECT_EQ(16u, outcomes.size());
  expectByName(outcomes,
               {{"x_gate", "a `const'` cast in an initial block, on a clock that does not "
                           "tick in every step"}},
               {{"i_cov", kCovered}, {"i_never", kUnreachable}});
  const auto second = check(kInitialBlockOnASecondClock, SecResetSpec{});
  EXPECT_EQ(8u, second.size());
  expectByName(second, {}, {{"t_cond_never", kUnreachable}, {"t_cov", kCovered}});
  // A reset window begins with the start state: the one attempt begins at
  // its first tick, as without a window (9.2.1 and 16.14.6).
  const auto window = check(kInitialBlockAssertions, resetBy("rst", true, 1));
  EXPECT_EQ(outcomes.size(), window.size());
  for (const auto& [name, outcome] : outcomes) {
    EXPECT_STREQ(propertyStatusName(outcome.status),
                 propertyStatusName(window.at(name).status))
        << name << ": " << window.at(name).detail;
  }
  // The second tick is the first cycle after the one reset cycle.
  EXPECT_EQ(1u, outcomes.at("i_late_bad").bound);
  EXPECT_EQ(0u, window.at("i_late_bad").bound);
  const auto secondWindow = check(kInitialBlockOnASecondClock, resetBy("rst", true, 1));
  EXPECT_EQ(second.size(), secondWindow.size());
  for (const auto& [name, outcome] : second) {
    // In the reset window the clocks of the design tick together: no clock
    // ticks before the first tick of another one.
    EXPECT_STREQ(name == "t_other_bad" ? "proved" : propertyStatusName(outcome.status),
                 propertyStatusName(secondWindow.at(name).status))
        << name << ": " << secondWindow.at(name).detail;
  }
}

const char* kInitialBlocksAndAReset = R"sv(
// A statement of an initial procedure runs once, on the start state (IEEE
// 1800-2017, 9.2.1). With a reset window that is its first step: the reset
// is active, a register with an asynchronous reset shows its reset value, one
// with an initial value shows it, and any other one has any value.
module top(input logic clk, input logic rst_n, input logic d);
  logic r = 1'b1;
  logic s, t, u;
  always_ff @(posedge clk) r <= d;
  always_ff @(negedge rst_n or posedge clk) if (!rst_n) s <= 1'b0; else s <= d;
  always_ff @(posedge clk) if (!rst_n) t <= 1'b0; else t <= d;
  initial w_init: assert (r);
  initial w_init_bad: assert (!r);
  initial w_reset: assert (!rst_n);
  initial w_async: assert (!s);
  // A synchronous reset acts at the first clock edge only.
  initial w_sync_bad: assert (!t);
  // Nothing drives `u`.
  initial w_free_bad: assert (u);
  initial begin #1ps; w_late: assert (r); end
  initial w_never: cover (!r);
  default clocking cb @(posedge clk); endclocking
  // One attempt, at the first tick: the two reset cycles.
  initial w_once: assert property (!rst_n ##1 !rst_n && !t);
  initial w_once_bad: assert property (r ##1 r);
  initial w_third: assert property (##2 rst_n);
  initial w_seen: cover property (!rst_n ##1 !r);
  // Outside an initial block nothing is checked in the reset cycles.
  o_every: assert property (rst_n);
endmodule
)sv";

TEST_F(PropertyCheckTests, InitialBlocksInARunWithAReset) {
  const auto outcomes = check(kInitialBlocksAndAReset, resetBy("rst_n", false, 2));
  EXPECT_EQ(13u, outcomes.size());
  expectByName(outcomes, {}, {{"w_never", kUnreachable}, {"w_seen", kCovered}});
  // A failure inside the window is counted from the start state.
  EXPECT_EQ(0u, outcomes.at("w_init_bad").bound);
  EXPECT_EQ(0u, outcomes.at("w_sync_bad").bound);
  EXPECT_EQ(0u, outcomes.at("w_free_bad").bound);
  EXPECT_EQ(1u, outcomes.at("w_once_bad").bound);
  for (const char* name : {"w_init_bad", "w_sync_bad", "w_free_bad", "w_once_bad"}) {
    EXPECT_NE(std::string::npos,
              outcomes.at(name).detail.find("the cycle reported is a reset cycle"))
        << name << ": " << outcomes.at(name).detail;
    EXPECT_NE(std::string::npos, outcomes.at(name).detail.find("reset cycle 0:"))
        << name << ": " << outcomes.at(name).detail;
  }
}

const char* kPathsIntoInstances = R"sv(
// A path in the code of a module to a signal of an instance below it names
// that signal (IEEE 1800-2017, 23.6): the module reads it, or drives it.
module leaf(input logic clk, input logic a, output logic y);
  logic e, k, loose;
  logic [1:0] v;
  assign e = a;
  assign y = k & a;
  default clocking at_edge @(posedge clk); endclocking
  s_k: assert property (k);
  s_v: assert property (v == {a, !a});
  s_loose_bad: assert property (loose);
endmodule
module mid(input logic clk, input logic a, output logic y);
  leaf l(.clk, .a, .y);
endmodule
module top(input logic clk, input logic rst, input logic a,
           output logic y, output logic z, output logic x);
  logic e, w;
  mid m(.clk, .a, .y);
  leaf n(.clk, .a, .y(z));
  leaf o(.clk, .a, .y(x));
  // The `e` of this module is another signal than the one of the leaf.
  assign e = !a;
  assign w = m.l.e;
  assign m.l.k = 1'b1;
  assign m.l.v = {a, e};
  assign n.k = 1'b1;
  assign n.v = {a, !a};
  default clocking at_edge @(posedge clk); endclocking
  p_read: assert property (!(w ^ a));
  p_read_bad: assert property (w ^ a);
  p_y: assert property (!(y ^ a));
  p_z: assert property (!(z ^ a));
  // Nothing drives `k` and `v` of the third instance: they have any value.
  p_x: assert property (x |-> a);
  p_x_bad: assert property (!(x ^ a));
endmodule
)sv";

TEST_F(PropertyCheckTests, PathsIntoInstancesInTheCodeOfAModule) {
  const auto outcomes = check(kPathsIntoInstances, resetBy("rst", true, 1));
  expectStatuses(outcomes, {{"m/l/s_k", kProved},
                            {"m/l/s_v", kProved},
                            {"m/l/s_loose_bad", kFailed},
                            {"n/s_k", kProved},
                            {"n/s_v", kProved},
                            {"n/s_loose_bad", kFailed},
                            {"o/s_k", kFailed},
                            {"o/s_v", kFailed},
                            {"o/s_loose_bad", kFailed},
                            {"p_read", kProved},
                            {"p_read_bad", kFailed},
                            {"p_y", kProved},
                            {"p_z", kProved},
                            {"p_x", kProved},
                            {"p_x_bad", kFailed}});
}

const char* kSharedOutputs = R"sv(
// The connection of an output port that is a variable is a continuous
// assignment from the port to the signal outside (IEEE 1800-2017, 23.3.3 and
// 23.3.3.2): a property inside the instance reads the variable, also where
// another instance drives the same signal outside. A port that is a net may
// be merged with the net outside (23.3.3.7), and is: it has two drivers here.
module unit #(parameter bit INV = 0)
    (input logic clk, input logic a, output logic y, output wire n);
  logic q;
  always_ff @(posedge clk) q <= INV ? !a : a;
  assign y = q;
  assign n = q;
  default clocking at_edge @(posedge clk); endclocking
  s_own: assert property (!(y ^ q));
  s_step: assert property (a |=> y == !INV);
  s_step_bad: assert property (a |=> y == INV);
  x_net: assert property (!(n ^ q));
endmodule
module top(input logic clk, input logic rst, input logic a, output logic y, output wire n);
  unit #(0) u0(.clk, .a, .y, .n);
  unit #(1) u1(.clk, .a, .y, .n);
  default clocking at_edge @(posedge clk); endclocking
  // The signal outside has two drivers: only this property is refused.
  x_out: assert property (a |=> y);
endmodule
)sv";

TEST_F(PropertyCheckTests, VariableOutputPortsOnASharedSignal) {
  const auto outcomes = check(kSharedOutputs, resetBy("rst", true, 1));
  EXPECT_EQ(9u, outcomes.size());
  expectByName(outcomes, {{"u0/x_net", "multiple drivers"},
                          {"u1/x_net", "multiple drivers"},
                          {"x_out", "multiple drivers"}});
}

const char* kDelayedAssignments = R"sv(
// A nonblocking assignment with a delay in a block that is followed to its
// assertions: its right side is read before the delay and the block goes on
// (IEEE 1800-2017, 9.4.5 and 10.4.2), so nothing that the block reads
// changes. A blocking one stops the block for a time that no step of the
// model is.
module top(input logic clk, input logic [3:0] a);
  logic [3:0] q, r;
  always_ff @(posedge clk) begin
    automatic logic [3:0] n;
    n = a + 1;
    q <= #1 n;
    d_now: assert (n == a + 4'd1);
    d_old_bad: assert (q == n);
    n = n + 1;
    d_later: assert (n == a + 4'd2);
  end
  always @(posedge clk) begin
    automatic logic [3:0] n;
    n = a;
    r = #1 n;
    x_blocking: assert (r == n);
  end
  d_next: assert property (@(posedge clk) 1'b1 |=> q == $past(a) + 4'd1);
endmodule
)sv";

TEST_F(PropertyCheckTests, NonblockingAssignmentWithADelayInAFollowedBlock) {
  const auto outcomes = check(kDelayedAssignments, {});
  EXPECT_EQ(5u, outcomes.size());
  expectByName(outcomes, {{"x_blocking", "cannot be followed"}});
}

const char* kConstCasts = R"sv(
// A `const'` cast in a concurrent assertion of a block is the value of its
// operand at the tick where the attempt begins, for the whole attempt.
module top(input logic clk, input logic rst, input logic go, input logic [3:0] d);
  logic [3:0] q, q2, held;
  always_ff @(posedge clk) begin
    q <= d;
    q2 <= q;
    if (go) held <= d;
  end
  default clocking cb @(posedge clk); endclocking
  always @(posedge clk) begin
    if (go) c_one: assert property (##1 q == const'(d));
    if (go) c_two: assert property (##2 q2 == const'(d));
    if (go) c_one_bad: assert property (##1 q == d);
    if (go) c_two_bad: assert property (##2 q == const'(d));
    // Read at a distance from the start that is not fixed.
    if (go) c_until: assert property (nexttime ((held == const'(d)) until go));
    if (go) c_always_bad: assert property (nexttime always (held == const'(d)));
    if (go) c_window: assert property (##[1:2] q2 == const'(d));
    if (go) c_both: assert property (##1 q == const'(d) ##1 q2 == const'(d));
    // In a condition around the assertion it is the value that the block reads.
    if (const'(go)) c_cond: assert property (##1 q == const'(d));
    if (go) x_past: assert property (##1 $past(const'(d)) == q);
    if (go) c_cov: cover property (##1 q == const'(d) && q == 4'd9);
    for (int i = 0; i < 4; i++)
      if (d[i]) c_bit: assert property (##1 q[const'(i)]);
    x_dis: assert property (disable iff (const'(go)) 1'b1);
  end
  // Outside procedural code it is the value at the time it is read, not the
  // sampled one: only a constant is the same.
  x_outside: assert property (go |-> const'(d) == d);
  s_param: assert property (const'(4'd3) == 4'd3);
endmodule
)sv";

// IEEE 1800-2017, 16.14.6.1 and 16.5.1.
TEST_F(PropertyCheckTests, ConstCastsInConcurrentAssertions) {
  const auto outcomes = check(kConstCasts, resetBy("rst", true, 1));
  EXPECT_EQ(18u, outcomes.size());
  expectByName(
      outcomes,
      {{"x_past", "a `const'` cast inside a sampled value function"},
       {"x_dis", "a `const'` cast where the value that it has at the start of the attempt "
                 "is not followed"},
       {"x_outside", "a `const'` cast outside procedural code on a value that is not a "
                     "constant"}},
      {{"c_cov", kCovered}});
}

const char* kFollowedBlocks = R"sv(
// Concurrent assertions that their block reaches through a loop with a
// signal as its bound, or under a condition on a variable that the block
// assigns with a blocking assignment.
module top(input logic clk, input logic rst, input logic rst_n, input logic [2:0] n,
           input logic [7:0] a, input logic [7:0] b, input logic [3:0] x,
           input logic [3:0] y);
  logic [7:0] q;
  logic en, en2, en3, t, t1, t2, seen;
  logic [4999:0] t3;
  logic [1:0] u;
  logic [3:0] w, sum_q, and_q, and_r, acc;
  integer k;
  default clocking cb @(posedge clk); endclocking
  always @(posedge clk) begin
    q <= a;
    seen <= x[2];
    sum_q <= x + y;
    and_q <= x & y;
  end
  // One attempt for each turn that the loop reaches at the tick.
  always @(posedge clk) begin
    for (int i = 0; i < n; i++) begin
      l_next: assert property (##1 q[i] == $past(a[i]));
      l_reach_bad: assert property (a[i] == 1'b0);
      m_low: assume property (b[i] == 1'b0);
    end
  end
  p_low: assert property (n == 3'd3 |-> b[2:0] == 3'd0);
  p_low_bad: assert property (n == 3'd3 |-> b[3] == 1'b0);
  always @(posedge clk) begin
    for (int i = 0; i < n; i++) begin
      for (int j = 0; j < 2; j++) begin
        l_two: assert property (##1 q[i] == $past(a[i]) && (j < 2));
        l_two_bad: assert property (a[i + j] == 1'b0);
      end
    end
  end
  always @(posedge clk) begin
    for (int i = 0; i < n; i++) begin
      l_cov: cover property (a[i]);
    end
    for (int i = 4; i < n[1:0]; i++) begin
      l_never: assert property (1'b0);
      l_never_cov: cover property (1'b1);
    end
    for (int i = 0; i < 4; i++) begin
      i = i + 1;
      l_writes: assert property (a[0] |-> a[0]);
    end
  end
  // The condition takes what the assignments before it give.
  always @(posedge clk) begin
    en = x[0] & y[0];
    if (en) c_en: assert property (x[0]);
    if (en) c_en_bad: assert property (x[1]);
    if (!en) c_not: assert property (!x[0] || !y[0]);
  end
  // Before the assignment the variable has what the tick before left in it.
  always @(posedge clk) begin
    if (t) c_old: assert property (seen);
    if (t) c_old_bad: assert property (x[2]);
    t = x[2];
    if (t) c_new: assert property (x[2]);
    if (t) c_new_bad: assert property (seen);
  end
  always @(posedge clk) begin
    u = x[1:0];
    if (x[3]) u = u + 2'd1;
    case (u)
      2'd0: c_case: assert property (x[3] ? x[1:0] == 2'd3 : x[1:0] == 2'd0);
      default: c_def_bad: assert property (x[1:0] != 2'd0);
    endcase
  end
  // A `const'` cast reads the variable as the block has left it; without
  // the cast the property reads it as sampled at the tick.
  always @(posedge clk) begin
    w = x + y;
    c_const: assert property (##1 sum_q == const'(w));
    c_sampled_bad: assert property (##1 sum_q == w);
    w = 4'd0;
    c_const0: assert property (##1 const'(w) == 4'd0);
  end
  // An automatic variable is kept with the attempt.
  always @(posedge clk) begin
    automatic logic [3:0] v = x & y;
    and_r <= v;
    c_auto: assert property (##1 and_q == v);
    c_auto_bad: assert property (##1 and_q == ~v);
    c_cov: cover property (v == 4'hf ##1 and_q == 4'hf);
    x_past: assert property (##1 $past(v) == and_q);
  end
  // The reset edge of the block does not reach the assertion.
  always @(posedge clk or negedge rst_n) begin
    if (!rst_n) acc <= 4'd0;
    else begin
      en2 = x[3];
      if (en2) c_edge: assert property (x[3]);
      acc <= x;
    end
  end
  // In a loop on constants, each turn has its own assertion.
  always @(posedge clk) begin
    for (int i = 0; i < 4; i++) begin
      en3 = x[i] & y[i];
      if (en3) c_turn: assert property (x[i]);
      if (en3) c_turn_bad: assert property (y[(i + 1) % 4]);
    end
  end
  // An assignment to several variables, and one that is not followed.
  always @(posedge clk) begin
    {t1, t2} = x[1:0];
    if (t1) s_several: assert property (x[1]);
  end
  always @(posedge clk) begin
    t3 = {5000{x[0]}};
    if (t3[0]) x_follow: assert property (x[0]);
  end
endmodule
)sv";

// IEEE 1800-2017, 16.14.6.1.
TEST_F(PropertyCheckTests, ConcurrentAssertionsReachedThroughTheStatementsOfTheirBlock) {
  const auto outcomes = check(kFollowedBlocks, resetBy("rst", true, 1));
  EXPECT_EQ(38u, outcomes.size());
  expectByName(
      outcomes,
      {{"x_past", "an automatic variable of a block inside a sampled value function"},
       {"x_follow", "a concurrent assertion in a block that cannot be followed to it"}},
      {{"l_cov", kCovered},
       {"l_never_cov", kUnreachable},
       {"c_cov", kCovered},
       // The turns of the last loop.
       {"c_turn_bad_0", kFailed},
       {"c_turn_bad_1", kFailed},
       {"c_turn_bad_2", kFailed},
       {"c_turn_bad_3", kFailed}});
}

// A value of an unpacked type of a fixed size is its bits, in the order of a
// bit-stream cast (IEEE 1800-2017, 6.24.3).
const char* kUnpackedValues = R"sv(
interface lanes_if(input logic clk);
  logic [3:0] lane [0:1];
  modport seen(input lane);
endinterface
module table_rows(input logic clk, input logic we, input logic [1:0] at, input logic [3:0] d,
                  output logic [3:0] y);
  logic [3:0] rows [0:3];
  always_ff @(posedge clk) if (we) rows[at] <= d;
  assign y = rows[at];
endmodule
module beside(input logic clk, input logic we, input logic [3:0] rows [0:3]);
  default clocking cb @(posedge clk); endclocking
  a_port:     assert property (!we |=> $stable(rows));
  a_port_bad: assert property ($stable(rows));
endmodule
module reader(lanes_if.seen p, input logic clk, input logic [3:0] a, input logic i);
  default clocking cb @(posedge clk); endclocking
  a_lane:     assert property (p.lane[0] == a);
  a_lanes:    assert property (##1 $past(p.lane[1]) == $past(p.lane)[1]);
  a_lane_bad: assert property (p.lane[i] == a);
endmodule
bind table_rows beside u_beside(.clk(clk), .we(we), .rows(rows));
module top(input logic clk, input logic we, input logic [1:0] at, input logic [3:0] a,
           input logic [3:0] b, input logic [3:0] given [0:1],
           output logic [3:0] y, output logic [3:0] handed [1:0]);
  typedef logic [3:0] row_t [0:2];
  typedef logic [3:0] grid_t [0:1][2:0];
  typedef struct { logic [3:0] left; logic ok; } pair_t;
  typedef struct packed { logic [2:0] hi; logic lo; } flags_t;
  typedef logic [11:0] w12_t;
  typedef logic [7:0] w8_t;
  row_t r;
  grid_t g;
  pair_t pairs [0:1];
  logic signed [3:0] s [0:1];
  logic [3:0] rows [0:3];
  flags_t flags [0:3];
  assign r = '{a, b, a ^ b};
  assign g[0] = '{a, b, 4'd3};
  assign g[1] = '{b, a, 4'd9};
  assign pairs[0] = '{a, 1'b1};
  assign pairs[1] = '{b, 1'b0};
  assign s[0] = a;
  assign s[1] = b;
  assign handed = given;
  always_ff @(posedge clk) if (we) rows[at] <= a;
  always_ff @(posedge clk) if (we) flags[at] <= a;
  table_rows u_rows(.clk(clk), .we(we), .at(at), .d(a), .y(y));
  lanes_if u_lanes(clk);
  assign u_lanes.lane[0] = a;
  assign u_lanes.lane[1] = b;
  reader u_reader(.p(u_lanes), .clk(clk), .a(a), .i(at[0]));
  default clocking cb @(posedge clk); endclocking
  // Comparison, choice, membership: 11.2.2, 11.4.5, 11.4.11 and 11.4.13.
  a_built:      assert property (r == row_t'{a, b, a ^ b});
  a_built_bad:  assert property (r == row_t'{b, a, a ^ b});
  a_nested:     assert property (g == grid_t'{'{a, b, 4'd3}, '{b, a, 4'd9}});
  a_struct:     assert property (pairs[0] == pair_t'{a, 1'b1});
  a_ports:      assert property (handed == given && handed[1] == given[0]);
  a_choice:     assert property ((we ? pairs[0] : pairs[1]) == pairs[!we]);
  a_member:     assert property (pairs[at[0]].left == (at[0] ? b : a));
  a_inside:     assert property (a inside {r, 4'd2});
  a_inside_bad: assert property (4'd2 inside {r});
  // Selects: 7.4.5 and 7.4.6.
  a_slice:      assert property (r[1:2] == r[1 +: 2] && w8_t'(r[0:1]) == {a, b});
  a_any:        assert property (g[at[0]][2] == (at[0] ? b : a));
  a_moved:      assert property (we |=> rows[$past(at)] == $past(a));
  a_moved_bad:  assert property (we |=> rows[at] == $past(a));
  a_field:      assert property (we |=> flags[$past(at)].hi == $past(a[3:1]));
  // Sampled values: 16.9.3.
  a_kept:       assert property (!we |=> $stable(rows));
  a_kept_bad:   assert property (we |=> $changed(rows));
  a_past:       assert property (##1 $past(r)[0] == $past(a));
  a_below:      assert property (we |=> u_rows.rows[$past(at)] == $past(a));
  // Counts, streams and casts: 20.9, 11.4.14 and 6.24.3.
  a_count:      assert property ($countones(r) == $countones({a, b, a ^ b}));
  a_stream:     assert property (w12_t'({>>{r}}) == {a, b, a ^ b});
  a_blocks:     assert property (w12_t'({<<4{r}}) == {a ^ b, b, a});
  a_range:      assert property (w8_t'({>>{r with [1 +: 2]}}) == {b, a ^ b});
  a_cast:       assert property (row_t'({a, b, a ^ b}) == r && w12_t'(r) == {a, b, a ^ b});
  // Reductions of an array: 7.12.3 and 7.12.4.
  a_sum:        assert property (r.sum() == 4'(a + b + (a ^ b)));
  a_sum_wide:   assert property (r.sum() with (8'(item)) == 8'(a) + b + (a ^ b));
  a_sum_signed: assert property (s.sum() with (8'(item)) == 8'($signed(a)) + 8'($signed(b)));
  a_sum_grid:   assert property (g.sum() with (8'(item[2])) == a + b);
  a_sum_bad:    assert property (r.sum() with (8'(item)) == 8'(4'(a + b + (a ^ b))));
  a_product:    assert property (r.product() with (8'(item)) == 8'(a) * b * (a ^ b));
  a_and:        assert property (r.and() == (a & b & (a ^ b)) && r.or() == (a | b));
  a_xor:        assert property (r.xor() == 4'd0);
  a_index:      assert property (r.sum(e) with (e.index == 1 ? 8'(e) : 8'd0) == b);
endmodule
)sv";

TEST_F(PropertyCheckTests, ValuesOfUnpackedTypes) {
  const auto outcomes = check(kUnpackedValues, SecResetSpec{});
  EXPECT_EQ(37u, outcomes.size());
  expectByName(outcomes, {});
}

const char* kUnpackedValuesInFunctions = R"sv(
package heat;
  typedef enum logic [1:0] {Off = 0, Warm = 1, Hot = 2} heat_t;
  typedef struct { logic [2:0] level = 3'd5; bit [1:0] mark; } part_t;
endpackage
module top(input logic clk, input logic [3:0] a, input logic [3:0] b, input logic [1:0] i,
           output logic q);
  import heat::*;
  typedef logic [3:0] row_t [0:2];
  typedef bit [3:0] bits_t [0:2];
  typedef logic [3:0] grid_t [0:1][2:0];
  heat_t h;
  row_t r;
  assign h = heat_t'(i);
  assign r = '{a, b, a ^ b};
  always_ff @(posedge clk) q <= a[0];
  default clocking cb @(posedge clk); endclocking
  function automatic row_t put(row_t v, logic [1:0] at, logic [3:0] x);
    v[at] = x;
    return v;
  endfunction
  function automatic row_t part(row_t v, logic [3:0] x);
    v[1:2] = '{x, 4'd1};
    return v;
  endfunction
  function automatic row_t turn(row_t v);
    v.reverse();
    return v;
  endfunction
  // Several targets: a concatenation, a pattern and a stream.
  function automatic logic [4:0] split(logic [3:0] p, logic [3:0] n);
    logic c;
    logic [3:0] t;
    {c, t} = p + n;
    return {t, c};
  endfunction
  function automatic logic signed [7:0] pattern(row_t v);
    logic signed [7:0] m;
    logic [1:0] n;
    logic [3:0] o;
    '{m, n, o} = v;
    return m + n;
  endfunction
  function automatic row_t unpacked(logic [11:0] v);
    row_t f;
    {<<4{f}} = v;
    return f;
  endfunction
  // The shorter block is on the right (IEEE 1800-2017, 11.4.14.3).
  function automatic logic [7:0] uneven(logic [7:0] v);
    logic [2:0] c;
    logic [4:0] d;
    {<<3{c, d}} = v;
    return {c, d};
  endfunction
  function automatic grid_t filled(logic [3:0] v);
    grid_t f;
    foreach (f[m, n]) f[m][n] = v + 4'(m * 3 + n);
    return f;
  endfunction
  function automatic bits_t two_state(row_t v);
    bits_t t;
    foreach (v[k]) t[k] = v[k];
    return t;
  endfunction
  // A structure starts from the values of its members (7.2.2).
  function automatic logic [3:0] fresh();
    part_t z;
    return {z.level, z.mark[0]};
  endfunction
  function automatic string label(heat_t v);
    string t;
    t = "none";
    if (v == Hot) t = "very hot";
    return t;
  endfunction
  // A byte that is 0 is no character of a string (6.16).
  function automatic string text(logic [15:0] v);
    return string'(v);
  endfunction
  a_put:        assert property (put(r, 2'd1, 4'd7) == row_t'{a, 4'd7, a ^ b});
  a_put_any:    assert property (i < 3 |-> put(r, i, 4'd7)[i] == 4'd7);
  a_put_out:    assert property (put(r, 2'd3, 4'd7) == r);
  a_put_bad:    assert property (put(r, i, 4'd7) == r);
  a_part:       assert property (part(r, b) == row_t'{a, b, 4'd1});
  a_turn:       assert property (turn(r) == row_t'{a ^ b, b, a});
  a_split:      assert property (split(a, b) == {4'(a + b), 5'(a + b) > 5'd15});
  a_pattern:    assert property (pattern(r) == 8'(a) + b[1:0]);
  a_stream:     assert property (unpacked({a, b, a ^ b}) == row_t'{a ^ b, b, a});
  a_uneven:     assert property (uneven({a, b}) == {b[1:0], a[0], b[3:2], a[3:1]});
  a_filled:     assert property (filled(a)[1][2] == a + 4'd5);
  a_two_state:  assert property (two_state(r) == bits_t'({a, b, a ^ b}));
  a_fresh:      assert property (fresh() == 4'b1010);
  a_label:      assert property (label(h) == (h == Hot ? "very hot" : "none"));
  a_label_bad:  assert property (label(h) == "none");
  a_length:     assert property (label(h).len() == (i == 2 ? 8 : 4));
  a_name:       assert property (h == Warm |-> h.name() == "Warm");
  a_name_none:  assert property (i == 2'd3 |-> h.name() == "");
  a_name_bad:   assert property (h.name() != "Hot");
  a_text:       assert property (text({8'h41, i[0] ? 8'h42 : 8'h0}) == (i[0] ? "AB" : "A"));
  a_text_zero:  assert property (text({i[0] ? 8'h41 : 8'h0, 8'h42}).len() == 1 + i[0]);
endmodule
)sv";

TEST_F(PropertyCheckTests, UnpackedValuesAndStringsInFunctions) {
  const auto outcomes = check(kUnpackedValuesInFunctions, SecResetSpec{});
  EXPECT_EQ(21u, outcomes.size());
  expectByName(outcomes, {});
}

// What a read outside an array gives (IEEE 1800-2017, 7.4.6 and Table 7-1),
// and unknown bits in unpacked values.
const char* kUnpackedValuesWithUnknownBits = R"sv(
module top(input logic clk, input logic [1:0] i, input logic [2:0] k, input logic [3:0] a,
           output logic q);
  typedef logic [3:0] row_t [0:2];
  typedef bit [3:0] bits_t [2:0];
  typedef logic [3:0] duo_t [0:1];
  typedef struct { logic [1:0] l = 2'd2; bit [1:0] m; logic [3:0] w [0:1]; } mix_t;
  row_t r;
  bits_t b;
  mix_t m [0:2];
  assign r = '{a, 4'd2, 4'd3};
  assign b = '{a, 4'd5, 4'd6};
  always_comb
    for (int n = 0; n < 3; n++) begin
      m[n].l = 2'(n);
      m[n].m = a[1:0];
      m[n].w[0] = a;
      m[n].w[1] = 4'(n);
    end
  always_ff @(posedge clk) q <= a[0];
  default clocking cb @(posedge clk); endclocking
  function automatic row_t pick(logic [1:0] n);
    case (n)
      0: return '{4'd1, 4'd2, 4'd3};
      1: return '{4'd1, 4'bx01z, 4'd3};
      default: return '{4'd1, 4'd2, 4'd9};
    endcase
  endfunction
  function automatic mix_t mixed(logic n);
    return n ? '{2'd1, 2'd3, '{4'd1, 4'd2}} : '{2'd1, 2'd1, '{4'd1, 4'd2}};
  endfunction
  function automatic logic vague(logic n);
    return n ? 1'bx : 1'bz;
  endfunction
  a_out:        assert property (i == 3 |-> r[i] === 4'bxxxx);
  a_out_bad:    assert property (r[i] == r[i]);
  a_out_bits:   assert property (i == 3 |-> b[i] === 4'd0);
  a_out_member: assert property (i == 3 |-> m[i].l === 2'd2 && m[i].m === 2'd0);
  a_out_deep:   assert property (i == 3 |-> m[i].w[k[0]] === 4'bxxxx);
  a_out_struct: assert property (i == 3 |-> m[i] === mix_t'{2'd2, 2'd0, '{4'bx, 4'bx}});
  a_in:         assert property (i < 3 |-> m[i].w[1] == i);
  a_slice:      assert property (i == 2 |-> r[i +: 2] === duo_t'{4'd3, 4'bx});
  a_index_x:    assert property (r[1'bx] === 4'bx && b[1'bz] === 4'd0);
  a_equal_x:    assert property ((pick(0) == pick(1)) === 1'bx);
  a_differ:     assert property ((pick(1) == pick(2)) === 1'b0);
  a_constant:   assert property (duo_t'{4'd1, 4'd2} != duo_t'{4'd1, 4'd3});
  a_choice:     assert property ((vague(i[0]) ? pick(0) : pick(2)) === row_t'{4'd1, 4'd2, 4'bx});
  a_choice_eq:  assert property ((vague(i[0]) ? mixed(0) : mixed(0)) === mixed(0));
  a_choice_def: assert property ((vague(i[0]) ? mixed(0) : mixed(1)) ===
                                 mix_t'{2'd2, 2'd0, '{4'bx, 4'bx}});
  a_reduced:    assert property (pick(1).sum() === 4'bx && $isunknown(pick(1)));
  a_inside:     assert property ((4'd3 inside {pick(1)}) === 1'b1);
  a_two_state:  assert property (bits_t'(pick(1)) === bits_t'{4'd1, 4'd2, 4'd3});
endmodule
)sv";

TEST_F(PropertyCheckTests, UnpackedValuesOutsideTheirRangeAndWithUnknownBits) {
  const auto outcomes = check(kUnpackedValuesWithUnknownBits, SecResetSpec{});
  EXPECT_EQ(18u, outcomes.size());
  expectByName(outcomes, {});
}

const char* kUnpackedValuesInProperties = R"sv(
module top(input logic clk, input logic clk2, input logic [3:0] a, input logic [3:0] b,
           input logic s, output logic q);
  typedef logic [3:0] two_t [0:1];
  typedef struct { logic [3:0] left; two_t right; } rec_t;
  two_t in;
  two_t late;
  rec_t rec;
  assign in = '{a, b};
  assign rec = '{a, in};
  always_ff @(posedge clk) begin
    late <= in;
    q <= s;
  end
  default clocking cb @(posedge clk); endclocking
  // Local variables (IEEE 1800-2017, 16.10).
  property carried;
    two_t v;
    (s, v = in) |=> late == v;
  endproperty
  property carried_wrong;
    two_t v;
    (s, v = in) |=> in == v;
  endproperty
  property element;
    two_t v;
    (s, v = '{a, 4'd0}) ##1 (1'b1, v[1] = b) |-> v == two_t'{$past(a), b};
  endproperty
  property member;
    rec_t v;
    (s, v = rec) |=> v.right[0] == v.left;
  endproperty
  sequence held(two_t p, local output two_t o);
    (1'b1, o = p);
  endsequence
  property handed;
    two_t v;
    held(in, v) |=> v == late;
  endproperty
  property clocks;
    two_t v;
    @(posedge clk) (s, v = in) |=> @(posedge clk2) v == v;
  endproperty
  // Formal arguments (16.8), also of a recursive property (16.12.17).
  property typed(two_t p, two_t n);
    p == n;
  endproperty
  property untyped_ones(one, other);
    one == other;
  endproperty
  property turning(two_t p, two_t n);
    p == n and nexttime turning(n, p);
  endproperty
  a_carried:     assert property (carried);
  a_carried_bad: assert property (carried_wrong);
  a_element:     assert property (element);
  a_member:      assert property (member);
  a_handed:      assert property (handed);
  a_clocks:      assert property (clocks);
  a_typed:       assert property (typed(in, two_t'{a, b}));
  a_typed_bad:   assert property (typed(in, late));
  a_untyped:     assert property (untyped_ones(in, two_t'{a, b}));
  a_turning:     assert property (turning(in, in));
  // A variable of a block (16.14.6.1).
  always @(posedge clk) begin
    two_t t;
    t = in;
    t[1] = a;
    if (t == two_t'{a, a}) a_block: assert property (const'(t) == two_t'{a, a});
    a_block_bad: assert property (const'(t) == in);
  end
endmodule
)sv";

TEST_F(PropertyCheckTests, UnpackedValuesInLocalVariablesAndArguments) {
  const auto outcomes = check(kUnpackedValuesInProperties, SecResetSpec{});
  EXPECT_EQ(12u, outcomes.size());
  expectByName(outcomes, {});
}

// Registers of the design whose clock is an expression (IEEE 1800-2017, 9.4.2
// and 10.3.2). The signal named `clk` drives none of them.
const char* kDesignClocksWrittenAsExpressions = R"sv(
module top(input logic clk, rst, d, input logic [3:0] v, output logic q);
  logic picked, turned, low, second, cleared;
  logic [1:0] m [4];
  assign q = picked ^ turned ^ low ^ second ^ cleared ^ m[0][0];
  always_ff @(posedge v[2]) picked <= d;
  always_ff @(posedge !v[1]) turned <= d;
  always_ff @(posedge !v[1]) second <= turned;
  always_ff @(posedge v) low <= d;
  always_ff @(negedge v[3] or posedge rst) if (rst) cleared <= 0; else cleared <= d;
  always_ff @(posedge v[2]) if (d) m[v[1:0]] <= v[1:0];
  picked_ok:      assert property (@(posedge v[2]) ##1 picked == $past(d));
  picked_clk_bad: assert property (@(posedge clk) ##1 picked == $past(d));
  turned_ok:      assert property (@(negedge v[1]) ##1 turned == $past(d));
  second_ok:      assert property (@(negedge v[1]) ##2 second == $past(d, 2));
  second_bad:     assert property (@(negedge v[1]) ##1 second == $past(d));
  low_ok:         assert property (@(posedge v[0]) ##1 low == $past(d));
  low_bad:        assert property (@(posedge v[1]) ##1 low == $past(d));
  cleared_ok:     assert property (@(negedge v[3]) disable iff (rst) ##1 cleared == $past(d));
  word_ok:        assert property (@(posedge v[2]) d |=> m[$past(v[1:0])] == $past(v[1:0]));
  word_bad:       assert property (@(posedge v[2]) d |=> m[$past(v[1:0])] == v[1:0]);
endmodule
)sv";

TEST_F(PropertyCheckTests, DesignClocksWrittenAsExpressions) {
  const auto outcomes = check(kDesignClocksWrittenAsExpressions, SecResetSpec{});
  EXPECT_EQ(10u, outcomes.size());
  expectByName(outcomes, {});
}

// Loops of the design that end on a signal (IEEE 1800-2017, 12.7.1 and 12.8),
// and an `if` with several clauses (12.6.2).
const char* kDesignLoopsThatEndOnASignal = R"sv(
module top(input logic clk, rst, input logic [3:0] v, output logic q);
  default clocking cb @(posedge clk); endclocking
  logic [2:0] lowest, zeros, below;
  logic [3:0] marks;
  logic [1:0] m [4];
  logic both;
  assign q = ^{lowest, zeros, below, marks, m[0], both};
  always_comb begin
    lowest = 4;
    for (int i = 0; i < 4; i++) if (v[i]) begin lowest = i; break; end
  end
  always_comb begin
    zeros = 0;
    for (int i = 0; i < 4; i++) begin
      if (v[i]) continue;
      zeros = zeros + 1;
    end
  end
  always_comb begin
    below = 0;
    for (int i = 0; i < v[1:0]; i++) below = below + 1;
  end
  always_ff @(posedge clk)
    if (rst) marks <= 0;
    else for (int i = 0; i < 4; i++) if (!marks[i]) begin marks[i] <= 1; break; end
  always_ff @(posedge clk) for (int i = 0; i < v[1:0]; i++) m[i] <= v[3:2];
  always_comb if (v[0] &&& v[1] matches 1'b1) both = 1; else both = 0;
  lowest_ok:  assert property (lowest == 4 ? v == 0 : v[lowest[1:0]] && v % (1 << lowest) == 0);
  lowest_bad: assert property (lowest != 3);
  zeros_ok:   assert property (zeros == 4 - $countones(v));
  zeros_bad:  assert property (zeros != 0);
  below_ok:   assert property (below == v[1:0]);
  below_bad:  assert property (below == 0);
  marks_ok:   assert property (marks inside {0, 1, 3, 7, 15});
  marks_next: assert property (marks == 1 |=> marks == 3);
  marks_bad:  assert property (marks != 3);
  word_ok:    assert property (v[1:0] > 1 |=> m[1] == $past(v[3:2]));
  word_kept:  assert property (v[1:0] < 2 |=> $stable(m[1]));
  word_bad:   assert property (v[1:0] > 0 |=> m[1] == $past(v[3:2]));
  both_ok:    assert property (both == (v[1:0] == 3));
  always @(posedge clk) for (int i = 0; i < 2; i++) begin
    if (v[i]) break;
    left_ok: assert property (!v[i]);
  end
  always @(posedge clk) for (int i = 0; i < 2; i++) begin
    if (v[i]) continue;
    skipped_ok: assert property (!v[i]);
  end
endmodule
)sv";

TEST_F(PropertyCheckTests, DesignLoopsThatEndOnASignal) {
  const auto outcomes = check(kDesignLoopsThatEndOnASignal, resetBy("rst", true, 1));
  EXPECT_EQ(17u, outcomes.size());
  expectByName(outcomes, {});
}

// Every property has the verdict that the end of its name tells, in front of
// the values of a loop: `_bad` fails, `_hit` is covered and `_never` is not
// reached. One in `refused` is unsupported for that reason, one that begins
// with `m_` is assumed, and any other is proved.
void expectBySuffix(const std::map<std::string, Outcome>& outcomes,
                    const std::map<std::string, std::string>& refused = {}) {
  std::map<std::string, PropertyStatus> others;
  for (const auto& [name, outcome] : outcomes) {
    std::string stem = name;
    while (stem.size() > 2 && std::isdigit(static_cast<unsigned char>(stem.back())) != 0 &&
           stem.find_last_of('_') != std::string::npos &&
           stem.find_first_not_of("0123456789", stem.find_last_of('_') + 1) ==
               std::string::npos) {
      stem.erase(stem.find_last_of('_'));
    }
    if (stem.ends_with("_bad")) {
      others[name] = PropertyStatus::Failed;
    } else if (stem.ends_with("_hit")) {
      others[name] = PropertyStatus::Covered;
    } else if (stem.ends_with("_never")) {
      others[name] = PropertyStatus::Unreachable;
    }
  }
  expectByName(outcomes, refused, others);
}

const char* kValuesInsideABlock = R"sv(
// An immediate assertion reads what its block has given a variable by then.
module top(input logic clk, clk2, a, b, c, input logic [2:0] s, input logic [3:0] v, w,
           output logic q);
  logic a1, a2, e1, up1 = 0, up2 = 0, held = 0;
  logic [3:0] v1;
  always_ff @(posedge clk) begin
    q <= a; a1 <= a; a2 <= a1; v1 <= v; up1 <= 1; up2 <= up1;
    if (b) begin e1 <= a; held <= 1; end
  end

  logic t;
  logic [3:0] x;
  always_ff @(posedge clk) begin
    t = a;       first: assert (t == a);
    t = b;       second: assert (t == b);
                 second_bad: assert (t == a);
    if (c) t = !t;
                 merged: assert (t == (b ^ c));
    if (t)       under: assert (b != c);
    if (t)       under_bad: assert (b);
    x = v + 1;
    x[0] = 1'b0; part: assert (x == ((v + 4'd1) & 4'he));
                 seen_hit: cover (t && !b);
                 seen_never: cover (t && b && c);
                 path: assert (top.t == t);
  end
  // The value before the first assignment is the one of the register.
  logic r;
  always_ff @(posedge clk) begin
    if (up1) register: assert (r == a1);
    r = a;       given: assert (r == a);
  end
  logic n;
  always_ff @(posedge clk) begin
    n <= a;      later: assert (n == $sampled(n));
                 later_bad: assert (n == a);
  end
  always_ff @(posedge clk) begin
    automatic logic [3:0] k = v;
    automatic int zero;
                 start: assert (k == v && zero == 0);
    k = k + 1;   added: assert (k == v + 4'd1);
                 added_bad: assert (k != 0);
  end
  // Without a clock.
  logic z, z2;
  always_comb begin
    z = a;       comb: assert (z == a);
    z = z & b;   comb2: assert (z == (a & b));
                 comb_bad: assert (z == a);
  end
  always_comb begin
    if (a) z2 = b;
    x_unset: assert (z2 == b);
    z2 = c;
  end

  // A function or a task of the block writes the variable, or holds the
  // assertion.
  logic g;
  function automatic void put(input logic d);
    if (d) g = b;
    else begin g = c; if (b) return; g = !c; end
    put_ok: assert (g == (d ? b : !c));
  endfunction
  function automatic logic seen(); return g; endfunction
  always_ff @(posedge clk) begin
    g = 0;
    if (s[0]) put(a);
    call: assert (g == (s[0] ? (a ? b : b ? c : !c) : 1'b0));
    call_bad: assert (seen() == b);
    g = s[1];
    call2: assert (seen() == s[1]);
  end

  // Sampled value functions: at the ticks of the clock of the block.
  logic t2, tq;
  always_ff @(posedge clk) begin
    if (up1) begin
      past: assert ($past(a) == a1);
      past_bad: assert ($past(a) == a);
      rose: assert ($rose(a) == (a && !a1));
      fell: assert ($fell(a) == (!a && a1));
      stable: assert ($stable(v) == (v == v1) && $changed(v) == (v != v1));
      past_at: assert ($past(a, 1, , @(posedge clk)) == a1);
      x_past_at: assert ($past(a, 1, , @(posedge clk2)) == a1);
      rose_hit: cover ($rose(a));
    end
    if (up2) past2: assert ($past(a, 2) == a2);
    if (held) gated: assert ($past(a, 1, b) == e1);
    if (up1 && $rose(a)) under_rose: assert (a && !a1);
  end
  always_ff @(posedge clk) begin
    t2 = a;
    if (up1) sampled: assert ($sampled(t2) == tq);
    sampled_bad: assert ($sampled(t2) == a);
    if (up2) past_of: assert ($past(t2) == a2);
    tq <= a;
  end
  logic an, upn = 0;
  always_ff @(negedge clk) begin an <= a; upn <= 1; end
  always_ff @(negedge clk) if (upn) falling: assert ($past(a) == an);
  always_comb x_comb: assert ($sampled(a) == a);
  x_final: assert #0 ($sampled(a) == a);
  function logic old(input logic d); return $past(d); endfunction
  always_ff @(posedge clk) x_old: assert (old(a) == a);

  // In the action block of another immediate assertion.
  always_ff @(posedge clk) begin
    outer_bad: assert (a) inner_pass: assert (a);
    else begin inner: assert (!a); inner_bad: assert (c); end
  end
  always_comb outer2_bad: assert (a) else inner2: assert (!a);
  outer3_bad: assert property (@(posedge clk) a) else x_inner: assert (b);
endmodule
)sv";

TEST_F(PropertyCheckTests, ImmediateAssertionsReadTheValuesInsideTheirBlock) {
  const auto outcomes = check(kValuesInsideABlock, SecResetSpec{});
  EXPECT_EQ(51u, outcomes.size());
  const std::string function = "a sampled value function in ";
  const std::string noClock = function + "an immediate assertion of a block without a clock";
  expectBySuffix(
      outcomes,
      {{"x_unset", "variable `z2` read before it is set"},
       {"x_past_at", function + "an immediate assertion, on another clock than the one of "
                                "its block"},
       {"x_comb", noClock},
       {"x_final", noClock},
       {"x_old", function + "a function that an immediate assertion calls"},
       {"x_inner", "an immediate assertion inside the action block of another assertion"}});
}

const char* kClocksOfABlock = R"sv(
module top(input logic clk, clk2, rst, a, b, c, input logic [1:0] v, output logic q);
  logic up = 0, dn = 0, qn;
  always_ff @(posedge clk) begin q <= a; up <= 1; end
  always_ff @(negedge clk) begin qn <= a; dn <= 1; end

  // The block runs at one clock and the assertion waits for a tick of
  // another: q has what a had when the block ran.
  always_ff @(posedge clk) if (a) begin
    wait_edge: assert property (@(negedge clk) q);
    wait_edge_bad: assert property (@(negedge clk) !q);
    wait_edge2_bad: assert property (@(negedge clk) a);
    wait_edge_hit: cover property (@(negedge clk) q);
    wait_edge_never: cover property (@(negedge clk) !q);
    goes_on: assert property (@(negedge clk) a |=> qn);
    goes_on_bad: assert property (@(negedge clk) a |=> !qn);
    off: assert property (@(negedge clk) disable iff (!q) q);
    live_bad: assert property (@(negedge clk) s_eventually (b));
    two: assert property (@(posedge clk2) 1'b1);
    two_bad: assert property (@(posedge clk2) c);
    two_hit: cover property (@(posedge clk2) c);
  end
  always_ff @(posedge clk) if (a && !b) gate_bad: assert property (@(posedge clk iff b) !c);
  always_ff @(posedge clk) if (0) never: assert property (@(posedge clk2) c);
  always_ff @(posedge clk) if (0) c_never: cover property (@(posedge clk2) c);
  always_ff @(posedge clk) for (int i = 0; i < 2; i++)
    if (v[i]) turn_bad: assert property (@(posedge clk2) c);
  always_ff @(posedge clk) begin
    automatic logic k = a;
    x_kept: assert property (@(posedge clk2) k);
    x_cast: assert property (@(posedge clk2) const'(a) == a);
  end

  // Blocks on more than one edge.
  always @(posedge clk or negedge clk) begin
    both: assert (a || !a);
    both_bad: assert (a);
  end
  always @(edge clk) begin
    if (clk) rise_hit: cover (a);
    if (!clk) fall_hit: cover (a);
    if (clk && !clk) edge_never: cover (a);
    if (!clk && up && dn) past_fall: assert ($past(a) == q);
    if (clk && up && dn) past_rise: assert ($past(a) == qn);
    if (up && dn) past_any_bad: assert ($past(a) == q);
  end
  always @(edge clk) if (a) begin
    at_edge: assert property (a);
    at_edge_bad: assert property (b);
  end
  always @(clk) begin
    level: assert (a || !a);
    level_bad: assert (b);
    if (clk) level_hit: cover (b);
  end
  always @(posedge clk) begin
    after_edge: assert (clk && !$sampled(clk));
    after_edge_bad: assert (!clk);
  end
  always @(posedge clk or negedge clk) begin
    if (a) x_no_clock: assert property (a);
    if (clk && a) own_clock: assert property (@(posedge clk) a);
    if (!clk && a) own_clock_bad: assert property (@(posedge clk) a);
  end
  always @(posedge clk or posedge clk2) begin
    either: assert (a || !a);
    either_bad: assert (a);
    x_either: assert ($past(a) == a);
  end
  always @(posedge clk or negedge rst) if (clk && rst) x_both: assert (a);
endmodule
)sv";

TEST_F(PropertyCheckTests, AssertionsOnAnotherClockAndBlocksOnSeveralEdges) {
  const auto outcomes = check(kClocksOfABlock, SecResetSpec{});
  EXPECT_EQ(41u, outcomes.size());
  const std::string kept = "a `const'` cast or an automatic variable in a concurrent "
                           "assertion whose clock is not the clock of its block";
  expectBySuffix(
      outcomes,
      {{"x_kept", kept},
       {"x_cast", kept},
       {"x_no_clock", "the property has no clocking event"},
       {"x_either", "a sampled value function in an immediate assertion of a block whose "
                    "clock cannot be told from its event control"},
       {"x_both", "a block on the edges of two signals that it reads both"}});
}

const char* kBlocksOnListsOfSignals = R"sv(
module top(input logic clk, a, b, output logic q);
  always_ff @(posedge clk) q <= a;
  always @(a or b) begin
    automatic logic k = a ^ b;
    list: assert (k == (a != b));
    k = !k;
    list_bad: assert (k);
    list_hit: cover (a && b);
  end
  // `one` keeps its start value: the block runs in the first step only.
  logic one = 1, z = 0;
  always_ff @(posedge clk) begin one <= one | a; z <= 1; end
  always @(one) kept: assert (one);
  always @(z) first_bad: assert (z);
  always @(a) x_left_out: assert (a == b);
  always @(posedge clk or a) x_mixed: assert (a);
  always @(a or b) property_bad: assert property (@(posedge clk) a);
endmodule
)sv";

TEST_F(PropertyCheckTests, ImmediateAssertionsInBlocksOnListsOfSignals) {
  const auto outcomes = check(kBlocksOnListsOfSignals, SecResetSpec{});
  EXPECT_EQ(8u, outcomes.size());
  expectBySuffix(
      outcomes,
      {{"x_left_out", "a block whose list of signals leaves out `b`, which the block reads"},
       {"x_mixed", "a block that runs on a list of signals without an edge and on an edge"}});
}

const char* kAssertionsInLoops = R"sv(
module top(input logic clk, a, b, input logic [2:0] s, input logic [3:0] v, w,
           output logic q);
  always_ff @(posedge clk) q <= a;
  // Turns given by constants: an assertion for each.
  always_ff @(posedge clk) for (int i = 0; i < 2; i++) begin
    each_bad: assert (v[i]);
    each_hit: cover (v[i]);
    for (int j = 0; j < 2; j++) pair: assert (i * 2 + j < 4);
  end
  always_comb for (int i = 0; i < 2; i++) comb: assert (v[i] || !v[i]);
  always_ff @(posedge clk) foreach (v[i]) begin
    element: assert ((v[i] & w[i]) <= v[i]);
    element_bad: assert property (v[i] |=> $past(!v[i]));
  end
  // Turns given by a signal: one assertion, for every turn that is reached.
  always_ff @(posedge clk) for (int i = 0; i < s; i++) begin
    bound: assert (i < s && i < 7);
    bound_bad: assert (i < 6);
    bound_hit: cover (i == 6);
    bound_never: cover (i == 7);
    begun: assert property (i < 7);
    begun_bad: assert property (v[i[1:0]]);
    begun_hit: cover property (v[i[1:0]] ##1 a);
    begun_never: cover property (i == 7 ##1 a);
    live_hit: cover property (s_eventually (v[i[1:0]]));
  end
  logic [2:0] n;
  always_ff @(posedge clk) begin
    n = 0;
    for (int i = 0; i < 4; i++) begin
      if (v[i]) n++;
      count: assert (n <= i + 1);
      count_bad: assert (n <= i);
    end
    total: assert (n == v[0] + v[1] + v[2] + v[3]);
  end
  always_ff @(posedge clk) for (int i = 0; i < 4; i++) begin
    if (v[i]) break;
    if (i < 2) continue;
    passed: assert (i >= 2 && v[1:0] == 0);
  end
  integer x;
  always_ff @(posedge clk) for (x = 0; x < 2; x = x + 1) begin
    counter: assert (x < 2);
    counter_bad: assert (v[x]);
    x_counter: assert property (v[x]);
    cast_bad: assert property (v[const'(x)]);
  end
  // The other loops.
  always_ff @(posedge clk) begin
    automatic int i = 0;
    while (i < 4 && !v[i]) begin
      whiles: assert (!v[i]);
      begun_while: assert property (!v[i]);
      i++;
    end
    lowest: assert (i == 4 || v[i[1:0]]);
    lowest_bad: assert (i != 2);
  end
  always_ff @(posedge clk) begin
    automatic int k = 0;
    repeat (s) begin
      repeats: assert (k < s);
      k++;
      repeats_bad: assert (k < 7);
    end
    repeated: assert (k == s);
  end
  always_ff @(posedge clk) begin
    automatic int k = 0;
    do begin
      dos: assert (k <= s);
      k++;
    end while (k < s);
    dos_bad: assert (k == s);
  end
  always_ff @(posedge clk) begin
    automatic int k = 0;
    forever begin
      if (k == s) break;
      forever_hit: cover (k == 6);
      forever_never: cover (k == 7);
      k++;
    end
    forever_ok: assert (k == s);
  end
  always_ff @(posedge clk) begin
    automatic int k = 0;
    while (a) begin
      x_endless: assert (k >= 0);
      k++;
    end
  end
endmodule
)sv";

TEST_F(PropertyCheckTests, AssertionsAndCoversInLoops) {
  const auto outcomes = check(kAssertionsInLoops, SecResetSpec{});
  EXPECT_EQ(57u, outcomes.size());
  expectBySuffix(
      outcomes,
      {{"x_counter", "a concurrent assertion inside a loop that reads `x`, which counts the "
                     "turns and is not declared in the header of the loop"},
       {"x_endless", "a loop that is not known to end after 4096 turns"}});
}

// Blocks on two edges that write their reset in another way than an `if` around
// the block (IEEE 1800-2017, 9.4.2.1).
const char* kDesignBlocksOnTwoEdges = R"sv(
module top(input logic clk, rn, en, d, output logic q);
  default clocking cb @(posedge clk); endclocking
  logic plain, choice, last, item, part;
  assign q = plain ^ choice ^ last ^ item ^ part;
  always_ff @(posedge clk or negedge rn) if (!rn) plain <= 0; else plain <= d;
  always_ff @(posedge clk or negedge rn) choice <= rn ? d : 1'b0;
  always_ff @(posedge clk or negedge rn) begin last <= d; if (!rn) last <= 0; end
  always_ff @(negedge rn or posedge clk) case (rn) 0: item <= 0; default: item <= d; endcase
  always_ff @(posedge clk or negedge rn) if (!rn || en) part <= 0; else part <= d;
  same:      assert property (##1 plain == choice && plain == last && plain == item);
  part_ok:   assert property (##1 part == (plain && !$past(en)));
  loaded:    assert property (disable iff (!rn) ##1 choice == $past(d));
  cleared:   assert property (!rn |=> !choice);
  part_bad:  assert property (##1 part == plain);
  late_bad:  assert property (disable iff (!rn) ##1 choice == d);
endmodule
)sv";

TEST_F(PropertyCheckTests, DesignBlocksOnTwoEdges) {
  const auto outcomes = check(kDesignBlocksOnTwoEdges, SecResetSpec{});
  EXPECT_EQ(6u, outcomes.size());
  expectByName(outcomes, {});
}

// Each block that calls functions is next to one with their statements
// written out. The two give the same values.
const char* kDesignCallsThatWriteAVariable = R"sv(
module top(input logic clk, rn, a, b, input logic [1:0] n, input logic [3:0] v,
           output logic [3:0] q);
  logic [3:0] c1, c2, r1, r2, s1, s2, t1, t2;
  function automatic void mark(input logic [1:0] i, input logic x);
    c1[i] = x;
  endfunction
  always_comb begin
    c1 = v;
    if (a) mark(n, b);
    mark(2'd3 - n, c1[0]);
  end
  always_comb begin
    c2 = v;
    if (a) c2[n] = b;
    c2[2'd3 - n] = c2[0];
  end
  function automatic void clear();
    r1 <= 4'd5;
    s1 <= 4'd0;
  endfunction
  function automatic void step(input logic [3:0] x);
    logic [3:0] sum;
    sum = r1 + x;
    r1 <= sum;
    if (!b) return;
    s1 <= sum ^ s1;
  endfunction
  always_ff @(posedge clk or negedge rn)
    if (!rn) clear();
    else if (a) step(v);
  always_ff @(posedge clk or negedge rn)
    if (!rn) begin
      r2 <= 4'd5;
      s2 <= 4'd0;
    end else if (a) begin
      r2 <= r2 + v;
      if (b) s2 <= (r2 + v) ^ s2;
    end
  logic [3:0] m1 [0:3], m2 [0:3];
  function automatic void store(input logic [1:0] i, input logic [3:0] x);
    m1[i + 2'd1] <= x ^ 4'd3;
  endfunction
  always_ff @(posedge clk) if (!rn) m1 <= '{default: 0}; else if (a) store(n, v);
  always_ff @(posedge clk) if (!rn) m2 <= '{default: 0}; else if (a) m2[n + 2'd1] <= v ^ 4'd3;
  function void hold(input logic x);
    t1 = {t1[2:0], x};
  endfunction
  always_ff @(posedge clk) begin
    automatic logic [3:0] old = t1;
    if (!rn) t1 = 4'd0;
    else hold(b);
    s_ok: assert (t1 == (rn ? {old[2:0], b} : 4'd0));
  end
  always_ff @(posedge clk) t2 <= rn ? {t2[2:0], b} : 4'd0;
  assign q = c1;
  c_ok:     assert property (@(posedge clk) c1 == c2);
  r_ok:     assert property (@(posedge clk) !rn |=> r1 == r2 && s1 == s2);
  k_ok:     assert property (@(posedge clk) r1 == r2 && s1 == s2 |=> r1 == r2 && s1 == s2);
  w_ok:     assert property (@(posedge clk) !rn |=> m1 == m2);
  n_ok:     assert property (@(posedge clk) m1 == m2 |=> m1 == m2);
  t_ok:     assert property (@(posedge clk) !rn |=> t1 == t2);
  c_bad:    assert property (@(posedge clk) c1 == v);
  r_bad:    assert property (@(posedge clk) !rn |=> r1 == 4'd0);
  w_bad:    assert property (@(posedge clk) !rn ##1 rn && a |=> m1 == $past(m1));
endmodule
)sv";

// A write inside an expression is not built: the run stops, with the line.
const char* kDesignCallThatWritesInAnExpression = R"sv(
module top(input logic clk, input logic a, output logic q, output logic h);
  function automatic logic also(input logic d); h = d; return d; endfunction
  always_ff @(posedge clk) q <= also(a);
  h_ok: assert property (@(posedge clk) h == h);
endmodule
)sv";

TEST_F(PropertyCheckTests, DesignCallsThatWriteAVariable) {
  const auto outcomes = check(kDesignCallsThatWriteAVariable, SecResetSpec{});
  EXPECT_EQ(10u, outcomes.size());
  expectByName(outcomes, {});
  try {
    check(kDesignCallThatWritesInAnExpression, SecResetSpec{});
    FAIL() << "the call was read without its write";
  } catch (const std::exception& error) {
    EXPECT_NE(std::string::npos,
              std::string(error.what()).find("4:33: Unsupported call of 'also'"))
        << error.what();
  }
}

// Each memory is next to one whose reads and writes use the inputs alone. The
// two hold the same words.
const char* kDesignMemoryAccessValues = R"sv(
module top(input logic clk, a, b, input logic [1:0] n, input logic [3:0] v,
           output logic [3:0] q);
  logic [3:0] i1 [0:3], i2 [0:3], e1 [0:3], e2 [0:3], c1 [0:3], c2 [0:3], cn [0:3];
  logic [3:0] g1 [0:3], g2 [0:3], o1 [0:3], o2 [0:3], r, f;
  logic [1:0] i, g, k, old; logic e, last;
  always_ff @(posedge clk) begin i = n + 2'd1; i1[i] <= v; end
  always_ff @(posedge clk) i2[n + 2'd1] <= v;
  always_ff @(posedge clk) begin
    e = a;
    if (b) e = !e;
    if (e) e1[n] <= v;
    e = 0;
  end
  always_ff @(posedge clk) if (a ^ b) e2[n] <= v;
  always_comb begin
    cn = c1;
    k = n;
    for (int j = 0; j < 2; j++) begin
      if (v[j]) cn[k] = v;
      k = k + 2'd1;
    end
  end
  always_ff @(posedge clk) c1 <= cn;
  always_ff @(posedge clk) begin
    if (v[0]) c2[n] <= v;
    if (v[1]) c2[n + 2'd1] <= v;
  end
  function automatic logic [1:0] at(input logic x); return x ? g : n; endfunction
  always_ff @(posedge clk) begin g = n + 2'd2; g1[at(a)] <= v; end
  always_ff @(posedge clk) g2[a ? n + 2'd2 : n] <= v;
  always_ff @(posedge clk) old <= n;
  always_ff @(posedge clk) begin o1[old] <= v; last = b; end
  always_ff @(posedge clk) o2[old] <= v;
  always_comb for (int j = 0; j < 4; j++) r[j] = i2[n + 2'(j)][0];
  function automatic logic [3:0] word(input logic [1:0] x); return i2[x]; endfunction
  assign f = word(n) ^ word(n + 2'd1);
  assign q = r;
  i_ok:   assert property (@(posedge clk) i1 == i2 |=> i1 == i2);
  e_ok:   assert property (@(posedge clk) e1 == e2 |=> e1 == e2);
  c_ok:   assert property (@(posedge clk) c1 == c2 |=> c1 == c2);
  g_ok:   assert property (@(posedge clk) g1 == g2 |=> g1 == g2);
  o_ok:   assert property (@(posedge clk) o1 == o2 |=> o1 == o2);
  r_ok:   assert property (@(posedge clk) n == 0 |->
            r == {i2[3][0], i2[2][0], i2[1][0], i2[0][0]});
  f_ok:   assert property (@(posedge clk) n == 2 |-> f == (i2[2] ^ i2[3]));
  i_bad:  assert property (@(posedge clk) i1[i] == v);
  r_bad:  assert property (@(posedge clk) r == {4{i2[n][0]}});
  f_bad:  assert property (@(posedge clk) f == 4'd0);
endmodule
)sv";

TEST_F(PropertyCheckTests, DesignMemoryAccessValues) {
  const auto outcomes = check(kDesignMemoryAccessValues, SecResetSpec{});
  EXPECT_EQ(10u, outcomes.size());
  expectByName(outcomes, {});
}

const char* kUnpackedValuesRefused = R"sv(
module top(input logic clk, input logic [3:0] a, input logic i, output logic q);
  typedef logic [3:0] row_t [0:2];
  typedef union { logic [3:0] n; logic [3:0] m; } either_t;
  row_t r;
  logic [16:0] wide [0:4095];
  assign r = '{a, 4'd2, 4'd3};
  always_ff @(posedge clk) begin
    q <= a[0];
    wide[a] <= 17'(a);
  end
  default clocking cb @(posedge clk); endclocking
  function automatic row_t sorted(row_t v);
    v.sort();
    return v;
  endfunction
  function automatic row_t shuffled(row_t v);
    v.shuffle();
    return v;
  endfunction
  function automatic logic [3:0] grown(logic [3:0] v);
    logic [3:0] d [];
    d = new[2];
    d[0] = v;
    return d[0];
  endfunction
  function automatic logic [3:0] either(logic [3:0] v);
    either_t u;
    u.n = v;
    return u.n;
  endfunction
  function automatic string cut(logic v);
    string t;
    t = v ? "ab" : "cd";
    return t.substr(0, 0);
  endfunction
  function automatic string joined(logic v);
    string t;
    t = v ? "ab" : "cd";
    return {t, "e"};
  endfunction
  x_sort:    assert property (sorted(r) == r);
  x_shuffle: assert property (shuffled(r) == r);
  x_grown:   assert property (grown(a) == a);
  x_union:   assert property (either(a) == a);
  x_real:    assert property (a * 1.5 >= 0.0);
  x_min:     assert property (r.min() == r.min());
  x_wide:    assert property (i |=> $stable(wide));
  x_cut:     assert property (cut(i) == "a");
  x_joined:  assert property (joined(i) == "abe");
endmodule
)sv";

TEST_F(PropertyCheckTests, FormsOfUnpackedValuesThatAreRefused) {
  const auto outcomes = check(kUnpackedValuesRefused, SecResetSpec{});
  EXPECT_EQ(9u, outcomes.size());
  const std::string sized = "a dynamic array, a queue or an associative array";
  expectByName(outcomes, {{"x_sort", "the method `sort`"},
                          {"x_shuffle", "the method `shuffle`"},
                          {"x_grown", sized},
                          {"x_union", "an unpacked union"},
                          {"x_real", "a real value that is not a constant"},
                          {"x_min", sized},
                          {"x_wide", "an unpacked value of more than 65536 bits"},
                          {"x_cut", "`substr`"},
                          {"x_joined", "a concatenation of strings"}});
}

// Registers that read a clock as data: their own one, just after its edge,
// and another one, which can have either value.
const char* kRegistersThatReadAClock = R"sv(
module top(input logic a_clk, input logic b_clk, input logic d, input logic x);
  logic own_not, own, fall_not, fall, other, other_not, r, late;
  always_ff @(posedge a_clk) begin
    own <= a_clk;
    own_not <= ~a_clk;
    other <= b_clk;
    other_not <= ~b_clk;
    late <= fall_not & d;
  end
  always_ff @(negedge a_clk) begin
    fall <= a_clk;
    fall_not <= ~a_clk;
  end
  always_ff @(posedge b_clk) r <= d;
  r_own:       assert property (@(posedge a_clk) ##1 own && !own_not);
  r_fall:      assert property (@(negedge a_clk) ##1 !fall && fall_not);
  r_late:      assert property (@(posedge a_clk) ##1 1 ##1 1 |-> late == $past(d) || !$past(fall_not));
  r_other1:    assert property (@(posedge a_clk) ##1 other);          // false
  r_other0:    assert property (@(posedge a_clk) ##1 !other);         // false
  r_other_not: assert property (@(posedge a_clk) ##1 other_not);      // false
  r_two:       assert property (@(posedge a_clk) ##1 other == !other_not);
endmodule
)sv";

TEST_F(PropertyCheckTests, RegistersThatReadAClock) {
  expectProvedExcept(check(kRegistersThatReadAClock, SecResetSpec{}), {},
                     {"r_other1", "r_other0", "r_other_not"});
  // The same with names that no clock usually has.
  std::string renamed = kRegistersThatReadAClock;
  for (const auto& [name, other] : {std::pair<std::string, std::string>{"a_clk", "ca"},
                                    {"b_clk", "cb"}}) {
    for (size_t at = renamed.find(name); at != std::string::npos;
         at = renamed.find(name, at)) {
      renamed.replace(at, name.size(), other);
    }
  }
  expectProvedExcept(check(renamed.c_str(), SecResetSpec{}), {},
                     {"r_other1", "r_other0", "r_other_not"});
}

// A divided clock whose registers read the clock that it is made of.
const char* kDividedClockThatReadsItsSource = R"sv(
module top(input logic ca);
  logic div = 1'b0, u, w;
  always_ff @(posedge ca) div <= ~div;
  always_ff @(posedge div) begin
    u <= ~ca;
    w <= ca;
  end
  o_div:     assert property (@(posedge ca) $rose(div) |-> ##1 w && !u);
  o_div_bad: assert property (@(posedge ca) $rose(div) |-> ##1 !w);
endmodule
)sv";

// An asynchronous clear that reads the clock, and memory writes that do.
const char* kClockReadThroughOtherLogic = R"sv(
module top(input logic ca, input logic x, input logic d, input logic we,
           input logic [1:0] a);
  logic q;
  logic m [4];
  logic n [4];
  wire low = ~ca & x;
  always_ff @(posedge ca or posedge low) if (low) q <= 1'b0; else q <= d;
  always_ff @(posedge ca) if (we) m[a] <= d & ~ca;
  always_ff @(posedge ca) if (we & ca) n[a] <= d;
  o_clr:     assert property (@(posedge ca) x ##1 x |-> !q);
  o_clr_bad: assert property (@(posedge ca) ##1 q == $past(d));
  o_mem0:    assert property (@(posedge ca) we |-> ##1 !m[$past(a)]);
  o_mem1:    assert property (@(posedge ca) we |-> ##1 n[$past(a)] == $past(d));
  o_mem_bad: assert property (@(posedge ca) we |-> ##1 !n[$past(a)]);
endmodule
)sv";

TEST_F(PropertyCheckTests, ClockReadThroughOtherLogic) {
  expectProvedExcept(check(kDividedClockThatReadsItsSource, SecResetSpec{}), {},
                     {"o_div_bad"});
  expectProvedExcept(check(kClockReadThroughOtherLogic, SecResetSpec{}), {},
                     {"o_clr_bad", "o_mem_bad"});
}

// A property samples its clock just before the edge, as any other signal.
const char* kPropertiesThatReadTheirClock = R"sv(
module top(input logic clk, input logic d, input logic r);
  logic q;
  wire nclk = ~clk;
  wire mix = clk & d;
  always_ff @(posedge clk) q <= d;
  s_rise:      assert property (@(posedge clk) !clk && nclk && !mix);
  s_rise_bad:  assert property (@(posedge clk) clk);
  s_past:      assert property (@(posedge clk) ##1 !$past(clk) && !$rose(clk) && !$sampled(clk));
  s_mux:       assert property (@(posedge clk) ##1 (clk ? q : d) == d);
  s_left:      assert property (@(posedge clk) clk |-> 1'b0);
  s_left_bad:  assert property (@(posedge clk) !clk |-> d);
  s_never:     cover property (@(posedge clk) clk);
  s_hit:       cover property (@(posedge clk) !clk && q);
  s_fall:      assert property (@(negedge clk) clk && !nclk && mix == d);
  s_fall_bad:  assert property (@(negedge clk) !clk);
  // Between two edges the clock has both values.
  b_off:       assert property (@(posedge clk) disable iff (clk) 1'b1 |-> ##1 1'b0);
  b_off0:      assert property (@(posedge clk) disable iff (!clk) 1'b1 |-> ##1 1'b0);
  b_off_bad:   assert property (@(posedge clk) disable iff (clk && r) r |-> ##1 1'b0);
  b_accept:    assert property (@(posedge clk) accept_on (clk) 1'b1 |-> ##1 1'b0);
  b_reject:    assert property (@(posedge clk) reject_on (clk) ##1 1'b1);       // false
  b_sync:      assert property (@(posedge clk) sync_accept_on (clk) 1'b1 |-> ##1 1'b0);  // false
  b_sync_ok:   assert property (@(posedge clk) sync_reject_on (clk) 1'b1);
  // The condition of an event that reads the signal of the event.
  x_iff:       assert property (@(posedge clk iff clk) d);
  x_iff_not:   assert property (@(posedge clk iff nclk) d);
  // A cast has the value from when the block runs.
  always_ff @(posedge clk) begin
    k_cast:     assert property (const'(clk) == 1'b1);
    k_cast_bad: assert property (const'(clk) == 1'b0);
    k_plain:    assert property (clk == 1'b0);
  end
  always_ff @(negedge clk) k_fall: assert property (const'(clk) == 1'b0 && clk);
endmodule
)sv";

TEST_F(PropertyCheckTests, PropertiesThatReadTheirClock) {
  auto outcomes = check(kPropertiesThatReadTheirClock, SecResetSpec{});
  EXPECT_EQ(kUnreachable, outcomes.at("s_never").status);
  EXPECT_EQ(kCovered, outcomes.at("s_hit").status);
  outcomes.erase("s_never");
  outcomes.erase("s_hit");
  const char* own = "an `iff` condition of a clocking event that reads the signal of the event";
  expectProvedExcept(outcomes, {{"x_iff", own}, {"x_iff_not", own}},
                     {"s_rise_bad", "s_left_bad", "s_fall_bad", "b_off_bad", "b_reject",
                      "b_sync", "k_cast_bad"});
}

// The same next to a latch. The disable condition is 1 at the start of each
// attempt of x_off (IEEE 1800-2017, 16.12).
const char* kClockReadNextToALatch = R"sv(
module top(input logic clk, input logic d);
  logic l, q;
  always_latch if (!clk) l = d;
  always_ff @(posedge clk) q <= l;
  l_rise:  assert property (@(posedge clk) !clk);
  l_open:  assert property (@(posedge clk) l == d);
  x_off:   assert property (@(posedge clk) disable iff (clk) 1'b1 |-> ##1 1'b0);
endmodule
)sv";

TEST_F(PropertyCheckTests, ClockReadNextToALatch) {
  expectProvedExcept(check(kClockReadNextToALatch, SecResetSpec{}), {});
}

// Attempts begin on the clock of the first part of the property.
const char* kLeadingClocks = R"sv(
module top(input logic a, input logic b, input logic c, input logic x, input logic y);
  logic [1:0] n = 2'd0;
  logic seen_a = 1'b0;
  always_ff @(posedge b) n <= n == 2'd3 ? 2'd3 : n + 2'd1;
  always_ff @(posedge a) seen_a <= 1'b1;
  logic r;
  always_ff @(posedge c) r <= x;
  // At each tick of b, also before the first tick of a.
  l_not_bad:   assert property (@(posedge a) not (@(posedge b) !seen_a && n == 2'd2));
  l_not:       assert property (@(posedge a) not (@(posedge b) x && !x));
  l_iff:       assert property (@(posedge a) (@(posedge b) x) iff (@(posedge b) x));
  l_iff_bad:   assert property (@(posedge a) (@(posedge b) x) iff (@(posedge b) y));
  l_or_bad:    assert property (@(posedge a) (@(posedge b) x) or (@(posedge b) y));
  l_accept:    assert property (@(posedge a) accept_on (x) (@(posedge b) x || !x));
  l_reject:    assert property (@(posedge a) reject_on (x) (@(posedge b) y));          // false
  l_strong:    assert property (@(posedge a) strong(@(posedge b) x || !x));
  l_right_bad: assert property (@(posedge a) (@(posedge b) x) |-> y);
  l_hit:       cover property (@(posedge a) (@(posedge b) !seen_a && n == 2'd3));
  l_hit_not:   cover property (@(posedge a) not (@(posedge b) x));
  x_two:       assert property (@(posedge a) (@(posedge b) x) and (@(posedge c) y));
  // From an initial block: at the first tick of b.
  initial begin
    i_first:     assert property (@(posedge a) not (@(posedge b) n != 2'd0));
    i_first_bad: assert property (@(posedge a) not (@(posedge b) n == 2'd0));
  end
  // From a block: at the first tick of b from each tick of the block.
  always_ff @(posedge a) begin
    b_same_bad: assert property (not (@(posedge b) n == 2'd2));
    b_same:     assert property (not (@(posedge b) !seen_a && !n[0] && n[0]));
  end
  always_ff @(posedge c) begin
    b_other_bad: assert property (@(posedge a) not (@(posedge b) !seen_a && n == 2'd2));
  end
endmodule
)sv";

TEST_F(PropertyCheckTests, AttemptsBeginOnTheLeadingClock) {
  auto outcomes = check(kLeadingClocks, SecResetSpec{});
  EXPECT_EQ(kCovered, outcomes.at("l_hit").status);
  EXPECT_EQ(kCovered, outcomes.at("l_hit_not").status);
  outcomes.erase("l_hit");
  outcomes.erase("l_hit_not");
  expectProvedExcept(outcomes,
                     {{"x_two", "the standard asks that a property begins on one clock only "
                                "(IEEE 1800-2017, 16.16)"}},
                     {"l_not_bad", "l_iff_bad", "l_or_bad", "l_reject", "l_right_bad",
                      "i_first_bad", "b_same_bad", "b_other_bad"});
}

// Past values with a clocking event of their own in the condition of a
// clock and in a disable condition.
const char* kPastValuesInConditions = R"sv(
module top(input logic clk, input logic clk2, input logic d, input logic e);
  logic q;
  logic s = 1'b0;
  always_ff @(posedge clk) begin
    q <= d;
    s <= 1'b1;
  end
  c_past:      assert property (@(posedge clk iff s && $past(d, 1, , @(posedge clk))) q);
  c_past_bad:  assert property (@(posedge clk iff s && $past(d, 1, , @(posedge clk))) d);
  c_rose:      assert property (@(posedge clk iff $rose(q, @(posedge clk))) q);
  c_rose_bad:  assert property (@(posedge clk iff $rose(q, @(posedge clk))) !q);
  c_off:       assert property (@(posedge clk iff e)
                                disable iff (!s || !$past(d, 1, , @(posedge clk))) q);
  c_off_bad:   assert property (@(posedge clk iff e)
                                disable iff (!s || $past(d, 1, , @(posedge clk))) q);
  // Counted on clk, read on clk2.
  t_past:      assert property (@(posedge clk2 iff s && $past(d, 1, , @(posedge clk))) q);
  t_past_bad:  assert property (@(posedge clk2 iff s && $past(d, 1, , @(posedge clk))) d);
  t_off:       assert property (@(posedge clk2)
                                disable iff (!s || !$past(d, 1, , @(posedge clk))) q);
  // The clock itself, sampled just before its edge.
  c_clock:     assert property (@(posedge clk iff s && $past(clk, 1, , @(posedge clk))) 1'b0);
  // The value of the last tick of the property.
  x_past:      assert property (@(posedge clk iff $past(d)) q);
  x_off:       assert property (@(posedge clk iff e) disable iff ($past(d)) q);
endmodule
)sv";

TEST_F(PropertyCheckTests, PastValuesInClockAndDisableConditions) {
  const char* own = "a past value without a clocking event of its own";
  expectProvedExcept(check(kPastValuesInConditions, SecResetSpec{}),
                     {{"x_past", own}, {"x_off", own}},
                     {"c_past_bad", "c_rose_bad", "c_off_bad", "t_past_bad"});
}

// What a clocking block sampled at its last event, on other clocks.
const char* kClockingBlockOnAnotherClock = R"sv(
module top(input logic a, input logic b, input logic d, input logic e);
  logic last;
  logic s = 1'b0;
  always_ff @(posedge a) begin
    last <= d;
    s <= 1'b1;
  end
  logic r;
  always_ff @(posedge b) r <= d;
  clocking ca @(posedge a); input d; endclocking
  clocking ce @(posedge a iff e); input d; endclocking
  clocking cz @(posedge a); input #0 d; endclocking
  v_fall:     assert property (@(negedge a) s |-> ca.d == last);
  v_fall_bad: assert property (@(negedge a) s |-> ca.d == d);
  v_first:    assert property (@(negedge a) ca.d == last);                       // false
  v_either:   assert property (@(posedge b) s |-> ca.d == last || ca.d == d);
  v_old_bad:  assert property (@(posedge b) s |-> ca.d == last);
  // An event in the same step counts.
  v_now:      assert property (@(posedge a) e |-> ce.d == d);
  v_kept:     assert property (@(posedge a) e ##1 !e |-> ce.d == $past(d));
  v_kept_bad: assert property (@(posedge a) !e |-> ce.d == d);
  v_past:     assert property (@(negedge a) s ##1 1'b1 |-> $past(ca.d) == $past(last));
  v_abort:    assert property (@(posedge b) accept_on (ca.d) !ca.d);
  x_off:      assert property (@(posedge b) disable iff (ca.d) d);
  x_iff:      assert property (@(posedge b iff ca.d) d);
  x_skew:     assert property (@(posedge b) cz.d);
  always_ff @(posedge b) x_block: assert (ca.d);
endmodule
)sv";

TEST_F(PropertyCheckTests, ClockingBlockSignalsOnAnotherClock) {
  const char* place = "in an immediate assertion, the condition of a clocking event, a "
                      "`const'` cast, or a disable condition that is not on the clock "
                      "of the block";
  expectProvedExcept(check(kClockingBlockOnAnotherClock, SecResetSpec{}),
                     {{"x_off", place},
                      {"x_iff", place},
                      {"x_block", place},
                      {"x_skew", "which the standard does not allow in an assertion"}},
                     {"v_fall_bad", "v_first", "v_old_bad", "v_kept_bad"});
}

// An assumption on the next tick of a global clock that is slower than the
// model: what it does to the other properties.
const char* kAssumptionOnASlowerGlobalClock = R"sv(
module top(input logic clk, input logic clk2, input logic d, input logic e);
  logic q, r;
  always_ff @(posedge clk) q <= d;
  always_ff @(posedge clk2) r <= e;
  global clocking gc @(posedge clk); endclocking
  m_turn:      assume property (@($global_clock) $future_gclk(d) == !d);
  m_e:         assume property (@(posedge clk2) e);
  n_same:      assert property (@($global_clock) $future_gclk(d) == !d);
  n_next:      assert property (@($global_clock) $future_gclk(q) == d);
  n_next_bad:  assert property (@($global_clock) $future_gclk(d));
  n_turn:      assert property (@(posedge clk) ##1 1'b1 |-> d != q);
  n_step:      assert property (@(posedge clk) d |=> !d);
  n_step_bad:  assert property (@(posedge clk) d |=> d);
  n_never:     cover property (@(posedge clk) d ##1 d);
  n_hit:       cover property (@(posedge clk) d ##1 !d ##1 d);
  n_e:         assert property (@(posedge clk2) e);
  n_r_bad:     assert property (@(posedge clk2) !r);
  n_live:      assert property (@(posedge clk) always s_eventually d);
  n_live_bad:  assert property (@(posedge clk) s_eventually r && !r);
endmodule
)sv";

TEST_F(PropertyCheckTests, AssumptionOnTheNextTickOfASlowerGlobalClock) {
  auto outcomes = check(kAssumptionOnASlowerGlobalClock, SecResetSpec{});
  EXPECT_EQ(kAssumed, outcomes.at("m_turn").status);
  EXPECT_EQ(kAssumed, outcomes.at("m_e").status);
  EXPECT_EQ(kUnreachable, outcomes.at("n_never").status);
  EXPECT_EQ(kCovered, outcomes.at("n_hit").status);
  EXPECT_NE(std::string::npos,
            outcomes.at("n_hit").detail.find("where it is known that the assumption holds"))
      << outcomes.at("n_hit").detail;
  for (const char* name : {"m_turn", "m_e", "n_never", "n_hit"}) {
    outcomes.erase(name);
  }
  expectProvedExcept(outcomes, {},
                     {"n_next_bad", "n_step_bad", "n_r_bad", "n_live_bad"});
}

// An input that changes only as clk falls: with a global clock on every edge.
const char* kInputHeldByAnAssumption = R"sv(
module top(input logic clk, input logic clk2, input logic d);
  logic q, r;
  logic s = 1'b0;
  always_ff @(posedge clk) begin
    q <= d;
    s <= 1'b1;
  end
  always_ff @(posedge clk2) r <= q;
  global clocking gc @(clk or clk2); endclocking
  m_held:     assume property (@($global_clock) $changing_gclk(d) |-> $falling_gclk(clk));
  h_high:     assert property (@($global_clock) s && clk |-> q == d);
  h_low_bad:  assert property (@($global_clock) s && !clk |-> q == d);
  h_clk2:     assert property (@(posedge clk2) s && clk |-> q == d);
endmodule
)sv";

TEST_F(PropertyCheckTests, InputHeldByAnAssumptionOnTheGlobalClock) {
  auto outcomes = check(kInputHeldByAnAssumption, SecResetSpec{});
  EXPECT_EQ(kAssumed, outcomes.at("m_held").status);
  outcomes.erase("m_held");
  expectProvedExcept(outcomes, {}, {"h_low_bad"});
}

// Liveness on the ticks of a slower global clock, without and with a
// liveness assumption that is read together with the claims.
const char* kLivenessOnASlowerGlobalClock = R"sv(
module top(input logic clk, input logic clk2, input logic d, input logic e);
  logic q, r;
  logic t = 1'b0;
  always_ff @(posedge clk) begin
    q <= d;
    t <= !t;
  end
  always_ff @(posedge clk2) r <= e;
  global clocking gc @(posedge clk); endclocking
  s_next:      assert property (@($global_clock) d |-> s_eventually $future_gclk(q));
  s_next_bad:  assert property (@($global_clock) s_eventually $future_gclk(d));
  s_rise:      assert property (@($global_clock) s_eventually $rising_gclk(t));
  s_rise_bad:  assert property (@($global_clock) s_eventually $rising_gclk(q));
  s_stay:      assert property (@($global_clock) s_eventually always $changing_gclk(t));
  s_stay_bad:  assert property (@($global_clock) s_eventually always $steady_gclk(t));
  s_wait:      assert property (@($global_clock) !t s_until $rising_gclk(t) or t);
  s_hit:       cover property (@($global_clock) s_eventually always $steady_gclk(d));
  s_never:     cover property (@($global_clock) always $steady_gclk(t));
endmodule
)sv";

const char* kLivenessWithAnAssumption = R"sv(
module top(input logic clk, input logic clk2, input logic d, input logic e);
  logic q, r;
  logic t = 1'b0;
  always_ff @(posedge clk) begin
    q <= d;
    t <= !t;
  end
  always_ff @(posedge clk2) r <= e;
  global clocking gc @(posedge clk); endclocking
  m_live: assume property (@(posedge clk) t |-> s_eventually (d ##1 d));
  w_ok:   assert property (@($global_clock) s_eventually $future_gclk(q));
  w_bad:  assert property (@($global_clock) s_eventually !$future_gclk(q));
endmodule
)sv";

TEST_F(PropertyCheckTests, LivenessOnASlowerGlobalClock) {
  auto outcomes = check(kLivenessOnASlowerGlobalClock, SecResetSpec{});
  EXPECT_EQ(kCovered, outcomes.at("s_hit").status);
  EXPECT_EQ(kUnreachable, outcomes.at("s_never").status);
  outcomes.erase("s_hit");
  outcomes.erase("s_never");
  expectProvedExcept(outcomes, {}, {"s_next_bad", "s_rise_bad", "s_stay_bad"});

  outcomes = check(kLivenessWithAnAssumption, SecResetSpec{});
  EXPECT_EQ(kAssumed, outcomes.at("m_live").status);
  outcomes.erase("m_live");
  expectProvedExcept(outcomes, {}, {"w_bad"});
}

// What stays refused: a liveness assumption on those ticks, and a second
// global clock.
const char* kLivenessAssumptionOnASlowerGlobalClock = R"sv(
module top(input logic clk, input logic clk2, input logic d);
  logic q, r;
  always_ff @(posedge clk) q <= d;
  always_ff @(posedge clk2) r <= d;
  global clocking gc @(posedge clk); endclocking
  m_live: assume property (@($global_clock) s_eventually $rising_gclk(d));
  n_two:  assert property (@(posedge clk2) q);
endmodule
)sv";

const char* kTwoGlobalClocksWithAssumptions = R"sv(
module below(input logic c, input logic d);
  logic q;
  always_ff @(posedge c) q <= d;
  global clocking gc @(posedge c); endclocking
  m_low: assume property (@($global_clock) $steady_gclk(d));
endmodule
module top(input logic clk, input logic clk2, input logic d, input logic e);
  logic q;
  always_ff @(posedge clk) q <= d;
  global clocking gc @(posedge clk); endclocking
  m_top: assume property (@($global_clock) $steady_gclk(e));
  below u(.c(clk2), .d(d));
endmodule
)sv";

TEST_F(PropertyCheckTests, AssumptionsRefusedOnASlowerGlobalClock) {
  auto outcomes = check(kLivenessAssumptionOnASlowerGlobalClock, SecResetSpec{});
  EXPECT_EQ(kUnsupported, outcomes.at("m_live").status);
  EXPECT_NE(std::string::npos,
            outcomes.at("m_live").detail.find("a liveness assumption on a value of the next "
                                              "tick of a global clock"))
      << outcomes.at("m_live").detail;
  EXPECT_EQ(kFailed, outcomes.at("n_two").status);
  EXPECT_NE(std::string::npos,
            outcomes.at("n_two").detail.find("1 unsupported assumption(s) were not applied"))
      << outcomes.at("n_two").detail;

  outcomes = check(kTwoGlobalClocksWithAssumptions, SecResetSpec{});
  const auto& low = outcomes.at("u/m_low");
  const auto& high = outcomes.at("m_top");
  const auto& refused = low.status == kUnsupported ? low : high;
  EXPECT_EQ(kAssumed, (low.status == kUnsupported ? high : low).status);
  EXPECT_EQ(kUnsupported, refused.status);
  EXPECT_NE(std::string::npos, refused.detail.find("a second global clock"))
      << refused.detail;
}

// Arrays of checker instances: what each instance gets of a connection.
const char* kCheckerArrays = R"sv(
checker stage(event clock, logic x, logic [1:0] w, output logic y, output logic last);
  always_ff @clock y <= x;
  always_latch if (w[1]) last <= w[0];
  a_next:     assert property (@clock ##1 y == $past(x));
  a_low_bad:  assert property (@clock !x);
  a_open:     assert property (@clock w[1] |-> last == w[0]);
  a_shut_bad: assert property (@clock !w[1] |-> last == w[0]);
endchecker
module top(input logic clk, input logic [1:0] x, input logic [1:0] w, input logic [1:0] m [2]);
  logic [1:0] y, z;
  logic [0:1] up, last;
  stage u [1:0] (posedge clk, x, w, y, z);
  stage v [0:1] (posedge clk, x, m, up, last);
  o_same:     assert property (@(posedge clk) ##1 y == $past(x));
  o_up:       assert property (@(posedge clk) ##1 {up[0], up[1]} == $past(x));
  o_up_bad:   assert property (@(posedge clk) ##1 {up[1], up[0]} == $past(x));
  o_one:      assert property (@(posedge clk) w[1] |-> z == {2{w[0]}});
  o_each:     assert property (@(posedge clk) m[1][1] && m[0][1] |-> last == {m[0][0], m[1][0]});
endmodule
)sv";

TEST_F(PropertyCheckTests, ArraysOfCheckerInstances) {
  const auto outcomes = check(kCheckerArrays, SecResetSpec{});
  std::set<std::string> failed{"o_up_bad"};
  for (const char* instance : {"top_u_0_", "top_u_1_", "top_v_0_", "top_v_1_"}) {
    failed.insert(std::string(instance) + "a_low_bad");
    failed.insert(std::string(instance) + "a_shut_bad");
  }
  EXPECT_EQ(21u, outcomes.size());
  expectProvedExcept(outcomes, {}, failed);
}

// A condition on the clock edge beside an asynchronous reset.
const char* kConditionBesideAReset = R"sv(
module top(input logic clk, input logic rst, input logic en, input logic x);
  logic q;
  always_ff @(posedge clk iff en or posedge rst)
    if (rst) q <= 1'b0;
    else q <= x;
  r_load:     assert property (@(posedge clk) !rst && en ##1 !rst |-> q == $past(x));
  r_keep:     assert property (@(posedge clk) !rst && !en ##1 !rst |-> q == $past(q));
  r_clear:    assert property (@(posedge clk) rst |=> !q);
  r_always_bad: assert property (@(posedge clk) !rst ##1 !rst |-> q == $past(x));
endmodule
)sv";

TEST_F(PropertyCheckTests, ConditionOnTheClockBesideAReset) {
  expectProvedExcept(check(kConditionBesideAReset, SecResetSpec{}), {}, {"r_always_bad"});
}

// The design reads a clocking block: its signals, and in blocks that wait for
// it the registers after its event.
const char* kClockingBlockReadByTheDesign = R"sv(
checker copy(event clock, logic [1:0] x, output logic [1:0] y);
  always_ff @clock y <= x;
endchecker
module top(input logic clk, input logic rst, input logic en, input logic [1:0] x);
  clocking cb @(posedge clk); input x, rst; endclocking
  clocking ce @(posedge clk iff en); input x; endclocking
  logic [1:0] held, kept, q, after, plain, twice, sum, some, mixed, other, late, seen;
  assign held = cb.x;
  assign kept = ce.x;
  always_ff @(posedge clk) q <= x;
  always @(cb) after <= q;
  always_ff @(posedge clk) plain <= q;
  // Its own registers and those of another such block are read before.
  always @(cb) twice <= after;
  always @(cb)
    if (cb.rst) sum <= 2'd0;
    else sum <= sum + (q ^ cb.x) + 2'd1;
  always @(ce) some <= q;
  always @(cb) begin
    mixed = q + 2'd1;
    if (cb.x[0]) mixed = ~mixed;
  end
  // The other edge of the clock comes in another time step.
  logic up, low;
  assign low = !cb.x[0];
  always_ff @(posedge clk) up <= 1'b1;
  always_ff @(negedge clk) other <= cb.x;
  always @(negedge clk) if (up === 1'b1) d_now: assert (low == !q[0]);
  d_now_off:   assert property (@(negedge clk) disable iff (low) up === 1'b1 |-> q[0]);
  // A checker reads sampled values, and what it computes changes after the
  // blocks that wait for the clocking block have run.
  copy c(cb, q, late);
  always @(cb) seen <= late;
  d_held:      assert property (@(posedge clk) ##1 held == $past(x));
  d_kept:      assert property (@(posedge clk) en ##1 !en ##1 1'b1 |-> kept == $past(x, 2));
  d_kept_bad:  assert property (@(posedge clk) ##1 kept == $past(x));
  d_after:     assert property (@(posedge clk) ##1 after == $past(x));
  d_after_bad: assert property (@(posedge clk) ##1 after == $past(q));
  d_plain:     assert property (@(posedge clk) ##1 plain == $past(q));
  d_twice:     assert property (@(posedge clk) ##1 twice == $past(after));
  d_sum:       assert property (@(posedge clk) !rst |=> sum == 2'($past(sum) + 2'd1));
  d_clear:     assert property (@(posedge clk) rst |=> sum == 2'd0);
  d_some:      assert property (@(posedge clk) en |=> some == $past(x));
  d_some_kept: assert property (@(posedge clk) !en |=> some == $past(some));
  d_mixed:     assert property (@(posedge clk) ##1
                 mixed == ($past(x[0]) ? ~2'($past(x) + 2'd1) : 2'($past(x) + 2'd1)));
  d_other:     assert property (@(posedge clk) ##1 other == $past(x));
  d_late:      assert property (@(posedge clk) ##1 late == $past(q));
  d_late_bad:  assert property (@(posedge clk) ##1 late == $past(x));
  d_seen:      assert property (@(posedge clk) ##1 seen == $past(late));
  d_seen_bad:  assert property (@(posedge clk) ##1 seen == $past(q));
endmodule
)sv";

TEST_F(PropertyCheckTests, ClockingBlocksReadByTheDesign) {
  expectProvedExcept(check(kClockingBlockReadByTheDesign, SecResetSpec{}), {},
                     {"d_kept_bad", "d_after_bad", "d_late_bad", "d_seen_bad"});
}

// A register whose asynchronous reset is a register of the same clock edge
// changes twice there: a block that waits for the clocking block reads the
// last value. The second clock shows the reset at once.
const char* kResetAtTheClockingEvent = R"sv(
module top(input logic clk, input logic other, input logic x, input logic d);
  clocking cb @(posedge clk); endclocking
  logic clear, q, o, z;
  always_ff @(posedge other) z <= x;
  always_ff @(posedge clk) clear <= x;
  always_ff @(posedge clk or posedge clear)
    if (clear) q <= 1'b0;
    else q <= d;
  always @(cb) o <= q;
  t_same: assert property (@(posedge clk) ##2 o == q);
  t_zero: assert property (@(posedge clk) ##2 clear |-> !o);
endmodule
)sv";

TEST_F(PropertyCheckTests, ClockingEventWithAResetMadeAtTheSameEdge) {
  expectProvedExcept(check(kResetAtTheClockingEvent, SecResetSpec{}), {}, {});
}

// Assertions in a block that waits for a clocking block.
const char* kAssertionsInAClockingBlockProcess = R"sv(
module top(input logic clk, input logic slow, input logic en, input logic x);
  clocking cb @(posedge clk); input x; endclocking
  clocking ce @(posedge clk iff en); endclocking
  default clocking @(posedge slow); endclocking
  logic q, r;
  always_ff @(posedge clk) q <= x;
  always @(cb) begin
    r <= q;
    p_same: assert property (##1 r == $past(x));
    p_bad:  assert property (##1 r == $past(q));
    x_now:  assert (q == cb.x);
  end
  always @(cb) if (q) x_under: assert property (q);
  always @(cb iff en) x_iff: assert property (##1 r == $past(x));
  always @(ce) p_tick: assert property (en);
  // The block also reads the clock: its event is that of the clocking block.
  always @(cb) begin
    $display("%b", clk);
    p_clock: assert property (##1 q == $past(x));
  end
endmodule
)sv";

TEST_F(PropertyCheckTests, AssertionsInABlockThatWaitsForAClockingBlock) {
  expectProvedExcept(check(kAssertionsInAClockingBlockProcess, SecResetSpec{}),
                     {{"x_now", "clocking block"}, {"x_under", "clocking block"},
                      {"x_iff", "clocking block"}},
                     {"p_bad"});
}

// Latches of a checker: a branch that keeps the value, both phases of the
// clock with and without a condition, and data that changes later in a clock
// period than the enable.
const char* kLatchesOfAChecker = R"sv(
checker store(logic clk, a, b, f, logic [3:0] d, e, output logic [3:0] p, q, r, h, l, s);
  always_latch if (a) p = 4'd0; else if (b) p = d;
  always_latch if (b) q = a ? d : q;
  always_latch if (clk && b) r = d;
  always_latch if (!clk) if (f) h = d;
  always_latch if (clk == 1'b1) l = e;
  always_latch if (a) s = e;
endchecker
module top(input logic clk, x, y, z, input logic [3:0] i, j);
  logic a = 0, b = 0, f = 0;
  logic [3:0] d = 0, e = 0, p, q, r, h, l, s;
  always_ff @(posedge clk) begin a <= x; b <= y; d <= i; end
  always_ff @(negedge clk) begin f <= z; e <= j; end
  store u (clk, a, b, f, d, e, p, q, r, h, l, s);
  l_chain:   assert property (@(posedge clk) ##2 p == (a ? 4'd0 : b ? d : $past(p)));
  l_choice:  assert property (@(posedge clk) ##2 q == (a && b ? d : $past(q)));
  l_high:    assert property (@(posedge clk) ##2 r == (b ? d : $past(r)));
  l_low:     assert property (@(posedge clk) ##2 h == (f ? d : $past(h)));
  l_phase:   assert property (@(posedge clk) ##2 l == $past(e));
  l_later:   assert property (@(posedge clk) ##2 s == (a ? e : $past(s)));
  l_kept_bad: assert property (@(posedge clk) ##2 !a && b |-> p == $past(p));
endmodule
)sv";

TEST_F(PropertyCheckTests, LatchesOfAChecker) {
  expectProvedExcept(check(kLatchesOfAChecker, SecResetSpec{}), {}, {"l_kept_bad"});
}

// Paths that give one name when their separators are replaced, and the memory
// of a checker that is used more than once.
const char* kNamesOfScopes = R"sv(
checker store(logic clk, we, logic [1:0] wa, ra, logic [3:0] d, output logic [3:0] o);
  logic [3:0] words [0:3];
  always_ff @(posedge clk) if (we) words[wa] <= d;
  assign o = words[ra];
endchecker
checker copy(event clock, logic x, output bit y);
  bit q;
  always_ff @clock q <= x;
  assign y = q;
endchecker
module leaf(input logic clk, input logic [1:0] x, input logic y);
  for (genvar i = 0; i < 2; i++) begin : u
    logic r;
    always_ff @(posedge clk) r <= x[i];
  end
  if (1) begin : u_1
    logic r;
    always_ff @(posedge clk) r <= y;
  end
endmodule
module top(input logic clk, y, top_c_q, input logic [1:0] we, x, ra, input logic [3:0] wa,
           input logic [7:0] d);
  logic [7:0] o;
  bit z;
  store s [1:0] (clk, we, wa, ra, d, o);
  copy c (posedge clk, y, z);
  leaf a (clk, x, y);
  n_low:      assert property (@(posedge clk)
                we[0] && wa[1:0] == 2'd2 ##1 ra == 2'd2 |-> o[3:0] == $past(d[3:0]));
  n_high:     assert property (@(posedge clk)
                we[1] && wa[3:2] == 2'd2 ##1 ra == 2'd2 |-> o[7:4] == $past(d[7:4]));
  n_one_bad:  assert property (@(posedge clk) ##2 o[7:4] == o[3:0]);
  n_loop:     assert property (@(posedge clk) ##1 a.u[1].r == $past(x[1]));
  n_block:    assert property (@(posedge clk) ##1 a.u_1.r == $past(y));
  n_port:     assert property (@(posedge clk) ##1 z == $past(y));
  n_port_bad: assert property (@(posedge clk) ##1 z == top_c_q);
endmodule
)sv";

TEST_F(PropertyCheckTests, NamesOfScopesAndMemoriesOfCheckers) {
  expectProvedExcept(check(kNamesOfScopes, SecResetSpec{}), {}, {"n_one_bad", "n_port_bad"});
}

// Each element of an array of checkers has its own generate conditions, also
// with a parameter that a defparam sets and with an array that a bind adds.
const char* kArraysOfCheckersWithConditions = R"sv(
checker pick(logic clk, n, x);
  default disable iff (n && !x);
  if (n) begin : g c_one: assert property (@(posedge clk) x); end
  else begin : h c_other_bad: assert property (@(posedge clk) x); end
endchecker
module leaf #(parameter bit N = 0) (input logic clk, x);
  pick u [1:0] (clk, {1'b1, N}, x);
endmodule
module watch(input logic clk, x);
  pick m [1:0] (clk, 2'b10, x);
endmodule
module top(input logic clk, x);
  leaf l (clk, x);
  defparam l.N = 1;
  leaf k (clk, x);
  bind top watch b (clk, x);
endmodule
)sv";

TEST_F(PropertyCheckTests, ArraysOfCheckersWithConditions) {
  const auto outcomes = check(kArraysOfCheckersWithConditions, SecResetSpec{});
  ASSERT_EQ(6u, outcomes.size());
  size_t failed = 0;
  for (const auto& [name, outcome] : outcomes) {
    const bool other = name.find("c_other_bad") != std::string::npos;
    failed += other;
    EXPECT_EQ(other ? kFailed : kProved, outcome.status) << name << ": " << outcome.detail;
  }
  EXPECT_EQ(2u, failed);
}

// The clocking block of another module: its event is followed, and its
// signals are read by their path (IEEE 1800-2017, 14.7 and 23.6). On the clock
// of the property a signal has the sample of the last event of the block, the
// one of the step included. A clocking block of the module itself can sample a
// path into the instance (14.5).
const char* kClockingBlocksOfOtherModules = R"sv(
module below(input logic clk, d);
  logic q = 0;
  clocking cb @(posedge clk); input d; endclocking
  always_ff @(posedge clk) q <= ~q;
  w_global_bad: assert property (@($global_clock) ##1 q != $past(q));
endmodule
module top(input logic clk, d);
  global clocking gc @(posedge clk); endclocking
  logic slow = 0, r;
  always_ff @(posedge clk) slow <= ~slow;
  always_ff @(posedge clk) r <= d;
  below u (.clk(slow), .d(d));
  clocking path @(posedge clk); input s = u.q; endclocking
  w_event:     assert property (@(u.cb) ##1 u.q != $past(u.q));
  w_event_bad: assert property (@(posedge clk) ##1 u.q != $past(u.q));
  w_signal_bad: assert property (@(posedge clk) !(u.cb.d ^ d));
  w_own:       assert property (@(u.cb) !(u.cb.d ^ d));
  w_rises:     assert property (@(posedge clk) !slow |-> !(u.cb.d ^ d));
  w_keeps:     assert property (@(posedge clk) ##1 slow |-> !(u.cb.d ^ $past(d)));
  w_path:      assert property (@(posedge clk) path.s == u.q);
endmodule
)sv";

TEST_F(PropertyCheckTests, ClockingBlocksOfOtherModules) {
  const auto outcomes = check(kClockingBlocksOfOtherModules, SecResetSpec{});
  EXPECT_EQ(8u, outcomes.size());
  expectProvedExcept(outcomes, {}, {"u/w_global_bad", "w_event_bad", "w_signal_bad"});
}

// Where an assertion reads the signal of a clocking block as it is now, and
// where the value sampled before the edge.
const char* kClockingBlockSignalsNow = R"sv(
module top(input logic clk, x);
  clocking cb @(posedge clk); input x; endclocking
  always @(posedge clk) begin
    s_now:     assert (cb.x == x);
    s_sampled: assert ($sampled(cb.x) == $sampled(x));
    s_kept:    assert property (const'(cb.x) == x);
    s_same:    assert property (cb.x == x);
    s_cover:   cover (cb.x != x);
    if (cb.x) s_under: assert (x);
  end
  s_iff:     assert property (@(posedge clk iff cb.x) x);
  s_disable: assert property (@(posedge clk) disable iff (cb.x) !x);
  s_accept:  assert property (@(posedge clk) accept_on (cb.x) !x);
endmodule
)sv";

TEST_F(PropertyCheckTests, ClockingBlockSignalsReadNow) {
  const std::string reason = "of a clocking block in an immediate assertion";
  expectProvedExcept(check(kClockingBlockSignalsNow, SecResetSpec{}),
                     {{"s_now", reason}, {"s_kept", reason}, {"s_cover", reason},
                      {"s_under", reason}, {"s_iff", reason}},
                     {});
}

// A disable condition of a property on the clock of a clocking block reads
// the sample that the block took at the tick, from the tick where the attempt
// starts to the one where it ends (IEEE 1800-2017, 14.13 and 16.12).
const char* kClockingBlockSignalThatDisables = R"sv(
module top(input logic clk, a, d);
  clocking cb @(posedge clk); input d; endclocking
  default clocking cb;
  d_now:     assert property (disable iff (cb.d) !d);
  d_sampled: assert property (disable iff ($sampled(cb.d)) !d);
  d_before:  assert property (disable iff (cb.d) !$past(d));
  d_end:     assert property (disable iff (cb.d) 1'b1 |=> !d);
  d_start:   assert property (disable iff (cb.d) 1'b1 |=> !$past(d));
  d_other:   assert property (disable iff (cb.d) a);
  d_two:     assert property (disable iff (cb.d) a |=> a);
  d_cover:   cover property (disable iff (cb.d) a ##1 a);
  d_never:   cover property (disable iff (cb.d) d);
endmodule
)sv";

// The same beside a register on a second clock, and the conditions that are
// not on the clock of the block.
const char* kClockingBlockSignalThatDisablesBesideAClock = R"sv(
module top(input logic clk, clk2, a, d, output logic r);
  clocking cb @(posedge clk); input d; endclocking
  default clocking cb;
  always_ff @(posedge clk2) r <= a;
  d_now:    assert property (disable iff (cb.d) !d);
  d_before: assert property (disable iff (cb.d) !$past(d));
  d_end:    assert property (disable iff (cb.d) 1'b1 |=> !d);
  d_other:  assert property (disable iff (cb.d) a);
  p_second: assert property (@(posedge clk2) r || !r);
  x_second: assert property (@(posedge clk2) disable iff (cb.d) a || !a);
  x_gated:  assert property (@(posedge clk iff a) disable iff (cb.d) !d);
endmodule
)sv";

TEST_F(PropertyCheckTests, ClockingBlockSignalInADisableCondition) {
  expectStatuses(check(kClockingBlockSignalThatDisables, SecResetSpec{}),
                 {{"d_now", kProved},
                  {"d_sampled", kProved},
                  // The sample of the tick before does not disable.
                  {"d_before", kFailed},
                  // The samples of the last and of the first tick do.
                  {"d_end", kProved},
                  {"d_start", kProved},
                  {"d_other", kFailed},
                  {"d_two", kFailed},
                  {"d_cover", kCovered},
                  {"d_never", kUnreachable}});

  const std::string reason = "a disable condition that is not on the clock of the block";
  expectProvedExcept(
      check(kClockingBlockSignalThatDisablesBesideAClock, SecResetSpec{}),
      {{"x_second", reason}, {"x_gated", reason}}, {"d_before", "d_other"});
}

// A clocking block read from another module by its path (IEEE 1800-2017, 14.7
// and 23.6): by a property, by logic, by a register on the other edge of the
// clock and by a block that waits for it. `path` samples a signal of the
// instance (14.5), and logic reads it.
const char* kClockingBlockReadByItsPath = R"sv(
module holder(input logic clk, a, input logic [1:0] w);
  logic kept;
  always_ff @(posedge clk) kept <= a;
  clocking cb @(posedge clk); input a; input pair = {w[0], a}; endclocking
endmodule
module top(input logic clk, a, b, input logic [1:0] w,
           output logic q, r, y, s, t, output logic [1:0] p);
  holder u(clk, a, w);
  clocking path @(posedge clk); input z = u.kept; endclocking
  logic one;
  assign q = u.cb.a;
  assign p = u.cb.pair;
  assign t = path.z;
  always_ff @(negedge clk) r <= q;
  always_ff @(posedge clk) one <= b;
  always @(u.cb) y <= one;
  always @(u.cb) s <= u.cb.a;
  default clocking at_clk @(posedge clk); endclocking
  r_property:   assert property (!(u.cb.a ^ a));
  r_pair:       assert property ((u.cb.pair ^ {w[0], a}) == '0);
  r_other:      assert property (
      @(negedge clk) ##1 !(u.cb.a ^ $past(a, 1, 1'b1, @(posedge clk))));
  r_logic:      assert property (##1 !(q ^ $past(a)));
  r_logic_bad:  assert property (!(q ^ a));
  r_bits:       assert property (##1 (p ^ {$past(w[0]), $past(a)}) == '0);
  r_edge:       assert property (##1 !(r ^ $past(a)));
  r_edge_bad:   assert property (##2 !(r ^ $past(a, 2)));
  r_path:       assert property (##2 !(t ^ $past(a, 2)));
  r_path_bad:   assert property (##1 !(t ^ $past(a)));
  r_wait:       assert property (##1 !(y ^ $past(b)));
  r_wait_bad:   assert property (##2 !(y ^ $past(one)));
  r_sample:     assert property (##1 !(s ^ $past(a)));
  r_sample_bad: assert property (##2 !(s ^ $past(a, 2)));
endmodule
)sv";

// The clocking block of an interface, read through a port of that interface
// (14.9 and 25.5), and one of the module above, read by a property.
const char* kClockingBlockBehindAPort = R"sv(
interface lines(input logic clk);
  logic req;
  clocking cb @(posedge clk); input req; endclocking
  modport tb(clocking cb, input clk);
endinterface
module user(lines.tb b, output logic z, y);
  assign z = b.cb.req;
  always @(b.cb) y <= b.cb.req;
  i_inside: assert property (@(posedge b.clk) ##1 !(z ^ $past(b.cb.req)));
  i_above:  assert property (@(posedge b.clk) !(top.above.a ^ top.a));
endmodule
module top(input logic clk, a, output logic z, y);
  lines u(clk);
  assign u.req = a;
  user d(u, z, y);
  clocking above @(posedge clk); input a; endclocking
  default clocking at_clk @(posedge clk); endclocking
  i_logic:    assert property (##1 !(z ^ $past(a)));
  i_wait:     assert property (##1 !(y ^ $past(a)));
  i_wait_bad: assert property (##2 !(y ^ $past(a, 2)));
  i_same:     assert property (##1 !(y ^ z));
endmodule
)sv";

// A register on the edge of the clocking block reads the old or the new
// sample (14.13), also from another module.
const char* kClockingBlockReadByPathAtItsEdge = R"sv(
module holder(input logic clk, a);
  clocking cb @(posedge clk); input a; endclocking
endmodule
module top(input logic clk, a, output logic q);
  holder u(clk, a);
  always_ff @(posedge clk) q <= u.cb.a;
  e_any: assert property (@(posedge clk) 1);
endmodule
)sv";

TEST_F(PropertyCheckTests, ClockingBlocksReadByTheirPath) {
  auto outcomes = check(kClockingBlockReadByItsPath, SecResetSpec{});
  EXPECT_EQ(14u, outcomes.size());
  expectByName(outcomes, {});

  outcomes = check(kClockingBlockBehindAPort, SecResetSpec{});
  EXPECT_EQ(6u, outcomes.size());
  expectByName(outcomes, {});

  try {
    check(kClockingBlockReadByPathAtItsEdge, SecResetSpec{});
    FAIL() << "a register on the edge of the clocking block read its signal";
  } catch (const std::exception& error) {
    EXPECT_NE(std::string::npos, std::string(error.what())
                                     .find("a register that is not on the other edge"))
        << error.what();
  }
}

// A clocking block on a clock that logic makes. The gate rises at a rising
// edge of `clk` where `en` is 1 before or after it: the logic follows the
// clock, and then the register (IEEE 1800-2017, 4.4.2.2 and 4.4.2.4). The
// signal of the block is read by logic and by a block that waits for the
// clocking block, which also reads a register of `clk` after that edge
// (14.13).
const char* kClockingBlockOnAGatedClock = R"sv(
module top(input logic clk, x, a, output logic q, y, s);
  logic en, r, one;
  always_ff @(posedge clk) en <= x;
  wire g = clk & en;
  always_ff @(posedge clk) r <= a;
  always_ff @(posedge g) one <= a;
  clocking cb @(posedge g); input a; endclocking
  assign q = cb.a;
  always @(cb) y <= r;
  always @(cb) s <= cb.a;
  default clocking at_clk @(posedge clk); endclocking
  g_logic:      assert property ((en || x) |=> !(q ^ $past(a)));
  g_keeps:      assert property ((!en && !x) |=> $stable(q));
  g_logic_bad:  assert property (##1 !(q ^ $past(a)));
  g_wait:       assert property ((en || x) |=> !(y ^ $past(a)));
  g_wait_keeps: assert property ((!en && !x) |=> $stable(y));
  g_wait_bad:   assert property ((en || x) |=> !(y ^ $past(r)));
  g_sample:     assert property ((en || x) |=> !(s ^ $past(a)));
  g_same:       assert property ((en || x) |=> !(s ^ one));
  g_own:        assert property (@(posedge g) !(cb.a ^ a));
endmodule
)sv";

// With both edges of such a clock in one time step, a register on its other
// edge reads the old or the new sample too.
const char* kClockingBlockOnAGatedClockReadAtAnEdge = R"sv(
module top(input logic clk, en, a, output logic q);
  wire g = clk & en;
  clocking cb @(posedge g); input a; endclocking
  always_ff @(negedge g) q <= cb.a;
  e_any: assert property (@(posedge clk) 1);
endmodule
)sv";

TEST_F(PropertyCheckTests, ClockingBlockOnAClockThatLogicMakes) {
  const auto outcomes = check(kClockingBlockOnAGatedClock, SecResetSpec{});
  EXPECT_EQ(9u, outcomes.size());
  expectByName(outcomes, {});

  try {
    check(kClockingBlockOnAGatedClockReadAtAnEdge, SecResetSpec{});
    FAIL() << "a register on an edge of the gated clock read the signal";
  } catch (const std::exception& error) {
    EXPECT_NE(std::string::npos, std::string(error.what())
                                     .find("logic makes the clock of the clocking block"))
        << error.what();
  }
}

// A past value of a clocking block signal at ticks of another clock is the one
// that the block held there.
const char* kPastOfAClockingBlockSignal = R"sv(
module top(input logic clk, en, x);
  clocking cb @(posedge clk); input x; endclocking
  logic r;
  always_ff @(posedge clk) r <= x;
  h_other:     assert property (@(posedge clk) ##2
                 $past(cb.x, 1, , @(negedge clk)) == $past(r, 1, , @(negedge clk)));
  h_other_bad: assert property (@(posedge clk) ##2
                 $past(cb.x, 1, , @(negedge clk)) == $past(x, 1, , @(negedge clk)));
  h_own:       assert property (@(posedge clk) ##2 $past(cb.x) == $past(x));
  h_gated:     assert property (@(cb) ##2
                 $past(cb.x, 1, , @(posedge clk iff en)) == $past(x, 1, , @(posedge clk iff en)));
  h_stable:    assert property (@(posedge clk) ##2
                 $stable(cb.x, @(negedge clk)) == (x == $past(r, 1, , @(negedge clk))));
endmodule
)sv";

TEST_F(PropertyCheckTests, PastValuesOfAClockingBlockSignal) {
  expectProvedExcept(check(kPastOfAClockingBlockSignal, SecResetSpec{}), {}, {"h_other_bad"});
}

// An immediate assertion of a block with a condition on its clock edge: the
// edge of the reset reaches it without the condition.
const char* kImmediateAssertionsAtAReset = R"sv(
module top(input logic clk, rst, en, d, x, output logic q, p);
  always_ff @(posedge clk iff en or posedge rst)
    if (rst) begin q <= 0; e_reset: assert (x); end
    else begin q <= d; e_enabled: assert (en); e_data_bad: assert (d); end
  always_ff @(posedge clk iff en or posedge rst) begin
    if (rst) p <= 0; else p <= d;
    e_after: assert (en);
    if (!rst) e_not: assert (en);
  end
  always @(posedge clk or posedge rst iff en) e_other: assert (clk);
  // Checked at each edge, with the condition of that edge.
  always @(posedge clk or posedge rst iff en) e_each_bad: assert (x);
endmodule
)sv";

TEST_F(PropertyCheckTests, ImmediateAssertionsAtAReset) {
  const std::string reason = "also reaches at another edge";
  expectProvedExcept(check(kImmediateAssertionsAtAReset, SecResetSpec{}),
                     {{"e_reset", reason}, {"e_after", reason}, {"e_other", reason}},
                     {"e_data_bad", "e_each_bad"});
}

// A cast to one bit in a condition keeps the low bit (IEEE 1800-2017, 6.24.1).
const char* kCastsInConditions = R"sv(
module top(input logic clk, s, a, b, input logic [2:0] v, w);
  logic y, l, q, t, m;
  assign m = s ? v[0] : w[0];
  always_comb if (1'(s ? v : w)) y = a; else y = b;
  always_latch if (1'(s ? v : w)) l = a;
  always_ff @(posedge clk) if (1'(v + w)) q <= a; else q <= b;
  always_ff @(posedge clk iff 1'(s ? v : w)) t <= a;
  k_logic:    assert property (@(posedge clk) y == (m ? a : b));
  k_latch:    assert property (@(posedge clk) ##1 l == (m ? a : $past(l)));
  k_register: assert property (@(posedge clk) ##1 q == $past(v[0] ^ w[0] ? a : b));
  k_event:    assert property (@(posedge clk) ##1 t == ($past(m) ? $past(a) : $past(t)));
  k_any_bad:  assert property (@(posedge clk) (s ? |v : |w) |-> y == a);
endmodule
)sv";

TEST_F(PropertyCheckTests, CastsInConditions) {
  expectProvedExcept(check(kCastsInConditions, SecResetSpec{}), {}, {"k_any_bad"});
}

// An asynchronous reset is an event of its own (IEEE 1800-2017, 9.4.2): while it
// is active the register has its reset value, and what reads the register sees
// it.
const char* kResetAtOnce = R"sv(
module top(input logic clk, rst, rn, en, x, input logic [2:0] d, output wire w);
  logic q, r, s;
  logic [2:0] v;
  always_ff @(posedge clk or posedge rst) if (rst) q <= 0; else if (en) q <= x;
  always_ff @(posedge clk or negedge rn) if (!rn) v <= 3'b101; else if (en) v <= d;
  // What reads them: logic, a register, a condition.
  assign w = q ^ x;
  always_ff @(posedge clk) r <= q;
  always_ff @(posedge clk) if (q) s <= 1; else s <= 0;
  n_reset:     assert property (@(posedge clk) rst |-> !q && w == x);
  n_set:       assert property (@(posedge clk) !rn |-> v == 3'b101);
  n_read:      assert property (@(posedge clk) rst |=> !r && !s);
  n_load:      assert property (@(posedge clk) !rst && en ##1 !rst |-> q == $past(x));
  n_vector:    assert property (@(posedge clk) rn && en ##1 rn |-> v == $past(d));
  n_hold:      assert property (@(posedge clk) rn && !en ##1 rn |-> $stable(v));
  n_hold_bad:  assert property (@(posedge clk) rn && !en ##1 1 |-> $stable(v));
  n_load_bad:  assert property (@(posedge clk) rn && en ##1 1 |-> v == $past(d));
  n_first_bad: assert property (@(posedge clk) $rose(rn) |-> v != 3'b101);
  n_disabled:  assert property (@(posedge clk) disable iff (rst) !rst && en |=> q == $past(x));
  n_late_never: cover property (@(posedge clk) rst && q);
  n_fell_hit:  cover property (@(posedge clk) q ##1 !q && rst);
endmodule
)sv";

// A clear that is active for a moment within a time step has acted.
const char* kResetOfAMoment = R"sv(
module top(input logic clk, rst, in, x, y);
  logic r, q;
  wire c = r & in;
  always_ff @(posedge clk or posedge rst) if (rst) r <= 0; else r <= y;
  always_ff @(posedge clk or posedge c) if (c) q <= 0; else q <= x;
  // in and rst rise together while r is 1: the clear of q is active until r has
  // its reset value, and q stays 0.
  t_clear:  assert property (@(posedge clk) ##1 c |-> !q);
  t_moment: assert property (@(posedge clk) !rst && x && y && !in && !r ##1 rst && in |-> !q);
  t_moment_bad: assert property (@(posedge clk) !rst && x && !y && !in && !r ##1 rst && in |-> !q);
endmodule
)sv";

TEST_F(PropertyCheckTests, AsynchronousResetActsAtOnce) {
  expectBySuffix(check(kResetAtOnce, SecResetSpec{}));
  expectBySuffix(check(kResetOfAMoment, SecResetSpec{}));
}

// Clears that registers make: they act in the time step of the clock edge that
// changes the register.
const char* kResetSynchroniser = R"sv(
module top(input logic clk, rst, in, x, y);
  logic r1, r2, q, r, p;
  always_ff @(posedge clk or posedge rst) if (rst) {r2, r1} <= 2'b00; else {r2, r1} <= {r1, 1'b1};
  always_ff @(posedge clk or negedge r2) if (!r2) q <= 0; else q <= x;
  s_active:     assert property (@(posedge clk) ##1 !r2 |-> !q);
  s_input:      assert property (@(posedge clk) rst |-> !q);
  s_leaves:     assert property (@(posedge clk) ##1 $rose(r2) |-> !q);
  s_after:      assert property (@(posedge clk) ##1 $fell(rst) |-> !r2 && !q ##1 !r2 && !q ##1 !q);
  s_leaves_bad: assert property (@(posedge clk) $rose(r2) |=> !q);
  s_first_bad:  assert property (@(posedge clk) !r2 |-> !q);
  // Right after a clock edge the clear has the new register and the old input.
  always_ff @(posedge clk) r <= y;
  wire c = r & in;
  always_ff @(posedge clk or posedge c) if (c) p <= 0; else p <= x;
  s_logic:      assert property (@(posedge clk) ##1 c |-> !p);
  s_old_input:  assert property (@(posedge clk) ##1 r && $past(in) |-> !p);
  s_logic_bad:  assert property (@(posedge clk) ##1 r |-> !p);
  s_moment_bad: assert property (@(posedge clk) x ##1 !c |-> p);
  s_free:       assert property (@(posedge clk) x && !c ##1 !r |-> p);
endmodule
)sv";

const char* kClearsOnBothEdges = R"sv(
module top(input logic clk, rst, x, y);
  logic a, q, n, s, t;
  always_ff @(posedge clk) a <= x;
  always_ff @(posedge clk or posedge a) if (a) q <= 0; else q <= y;
  always_ff @(negedge clk) n <= q;
  always_ff @(negedge clk or posedge a) if (a) s <= 1; else s <= y;
  always_ff @(posedge clk) t <= n;
  a_ok:  assert property (@(posedge clk) 1 ##1 a |-> !q);
  b_ok:  assert property (@(posedge clk) x ##1 1 |-> !n && !q);
  d_ok:  assert property (@(posedge clk) !x && y && !a ##1 1 |-> q && n);
  e_ok:  assert property (@(posedge clk) x ##1 1 |-> s);
  f_ok:  assert property (@(posedge clk) !x && !a ##1 1 |-> s == $past(y));
  g_ok:  assert property (@(posedge clk) x ##2 1 |-> !t);
  h_bad: assert property (@(posedge clk) 1 ##1 1 |-> n == $past(y));
  i_bad: assert property (@(posedge clk) 1 ##1 1 |-> !q);
  j_ok:  assert property (@(negedge clk) 1 ##1 a |-> !q);
  k_ok:  assert property (@(negedge clk) a |-> !q && s);
  l_bad: assert property (@(negedge clk) !a |-> !q);
endmodule
)sv";

const char* kClearsOfClears = R"sv(
module top(input logic clk, rst, x, y, z);
  logic a, b, c, d, e;
  always_ff @(posedge clk or posedge rst) if (rst) a <= 1; else a <= x;
  always_ff @(posedge clk or posedge a) if (a) b <= 1; else b <= y;
  always_ff @(posedge clk or posedge b) if (b) c <= 1; else c <= z;
  always_ff @(posedge clk or negedge c) if (!c) d <= 0; else d <= y;
  wire one = b & ~c;
  always_ff @(posedge clk or posedge one) if (one) e <= 0; else e <= z;
  a_ok:  assert property (@(posedge clk) rst |-> a && b && c);
  b_ok:  assert property (@(posedge clk) 1 ##1 a |-> b && c);
  c_ok:  assert property (@(posedge clk) 1 ##1 b |-> c);
  d_ok:  assert property (@(posedge clk) 1 ##1 !c |-> !d);
  e_bad: assert property (@(posedge clk) 1 ##1 c |-> d);
  // b rises while c is still 0, which clears e.
  f_ok:  assert property (@(posedge clk) 1 ##1 !rst && !a && !b && !c && x ##1 1 |-> e == 0 || $past(z));
  g_bad: assert property (@(posedge clk) 1 ##1 $rose(b) && !$past(c) |-> e);
endmodule
)sv";

const char* kClearsOfRegistersAndInputs = R"sv(
module top(input logic clk, x, y, z);
  logic a, q, r;
  wire both = a & y;
  always_ff @(posedge clk) a <= x;
  always_ff @(posedge clk or posedge both) if (both) q <= 0; else q <= z;
  always_ff @(negedge clk or posedge both) if (both) r <= 0; else r <= z;
  // after the edge a is new and y still old
  a_ok:  assert property (@(posedge clk) x && y ##1 1 |-> !q);
  b_ok:  assert property (@(posedge clk) x ##1 y |-> !q && !r);
  c_ok:  assert property (@(posedge clk) !x && z && !(a && y) ##1 1 |-> q && r);
  d_ok:  assert property (@(posedge clk) x && z && !y && !(a && y) ##1 !y |-> q && r);
  e_bad: assert property (@(posedge clk) x && z && !y ##1 1 |-> q);
  f_bad: assert property (@(posedge clk) x && y && z ##1 !y |-> q);
  g_ok:  assert property (@(posedge clk) x && y ##1 1 |-> !r);
  h_ok:  assert property (@(negedge clk) a && y |-> !q && !r);
endmodule
)sv";

const char* kClearsOfMemoryWords = R"sv(
module top(input logic clk, we, input logic [1:0] a, b, input logic d, y);
  logic m [4]; logic [1:0] n; logic q, r;
  always_ff @(posedge clk) if (we) m[a] <= d;
  always_ff @(posedge clk) n <= n + 1;
  wire hit = m[b];
  wire same = n == a;
  always_ff @(posedge clk or posedge hit) if (hit) q <= 0; else q <= y;
  always_ff @(posedge clk or posedge same) if (same) r <= 0; else r <= y;
  a_ok:  assert property (@(posedge clk) 1 ##1 m[b] |-> !q);
  b_ok:  assert property (@(posedge clk) 1 ##1 n == a |-> !r);
  // right after the edge the old address is still there
  c_ok:  assert property (@(posedge clk) we && d && a == b ##1 1 |-> !q);
  d_ok:  assert property (@(posedge clk) n + 2'd1 == a ##1 1 |-> !r);
  e_bad: assert property (@(posedge clk) y && n != a ##1 n != a |-> r);
  f_ok:  assert property (@(posedge clk) y && n != a && n + 2'd1 != a ##1 n != a |-> r);
endmodule
)sv";

const char* kClearsOfTheFallingEdge = R"sv(
module top(input logic clk, rst, x, y);
  logic a, q, r;
  always_ff @(negedge clk or posedge rst) if (rst) a <= 0; else a <= x;
  always_ff @(negedge clk or posedge a) if (a) q <= 0; else q <= y;
  always_ff @(negedge clk) r <= q;
  a_ok:  assert property (@(posedge clk) rst |-> !a);
  b_ok:  assert property (@(posedge clk) 1 ##1 a |-> !q);
  c_ok:  assert property (@(negedge clk) rst |-> !a);
  d_ok:  assert property (@(negedge clk) 1 ##1 a |-> !q);
  e_ok:  assert property (@(negedge clk) !rst && x ##1 !rst |-> a && !q);
  f_ok:  assert property (@(negedge clk) !rst && x ##1 1 |-> !q);
  g_bad: assert property (@(negedge clk) !x && y ##1 1 |-> q && a);
  h_ok:  assert property (@(negedge clk) rst && y ##1 1 |-> q);
endmodule
)sv";

TEST_F(PropertyCheckTests, ClearsThatRegistersMake) {
  expectBySuffix(check(kResetSynchroniser, SecResetSpec{}));
  expectBySuffix(check(kClearsOnBothEdges, SecResetSpec{}));
  expectBySuffix(check(kClearsOfClears, SecResetSpec{}));
  expectBySuffix(check(kClearsOfRegistersAndInputs, SecResetSpec{}));
  expectBySuffix(check(kClearsOfMemoryWords, SecResetSpec{}));
  expectBySuffix(check(kClearsOfTheFallingEdge, SecResetSpec{}));
}

// A clear that reads its own register ends itself.
const char* kClearsOfTheirOwn = R"sv(
module top(input logic clk, en);
  logic [3:0] n = 0, m = 0, k = 0;
  logic p = 0, t = 0;
  // Counters that clear themselves, before anything else reads them.
  wire full = n == 4'd6;
  always_ff @(posedge clk or posedge full) if (full) n <= 0; else n <= n + 4'(en);
  wire ten = k[3] & k[1];
  always_ff @(posedge clk or posedge ten) if (ten) k <= 0; else k <= k + 1;
  always_ff @(negedge clk) m <= n;
  // A pulse that lasts no time.
  always_ff @(posedge clk or posedge p) if (p) p <= 0; else p <= en;
  always_ff @(posedge p) t <= ~t;
  o_below:     assert property (@(posedge clk) n < 6 && k < 10 && !p);
  o_wraps:     assert property (@(posedge clk) n == 5 && en |=> n == 0);
  o_counts:    assert property (@(posedge clk) k != 9 |=> k == $past(k) + 1);
  o_falling:   assert property (@(posedge clk) ##1 m == n);
  o_half:      assert property (@(negedge clk) n < 6 && !p);
  o_pulse:     assert property (@(posedge clk) ##1 t == $past(t ^ en));
  o_last_hit:  cover property (@(posedge clk) n == 5);
  o_full_never: cover property (@(posedge clk) n == 6);
  o_last_bad:  assert property (@(posedge clk) n < 5);
endmodule
)sv";

const char* kClearsInACircle = R"sv(
module top(input logic clk, x, y);
  logic p, q, r;
  always_ff @(posedge clk or posedge q) if (q) p <= 1'b0; else p <= x;
  always_ff @(posedge clk or posedge p) if (p) q <= 1'b0; else q <= y;
  always_ff @(posedge clk or posedge x) if (x) r <= 1'b0; else r <= y;
  c_circle:   assert property (@(posedge clk) !(p && q));
  c_other:    assert property (@(posedge clk) x |-> !r);
  c_free_bad: assert property (@(posedge clk) !r);
endmodule
)sv";

// A register that starts at its reset value, and a clear that reads it.
const char* kClearAtTheResetValue = R"sv(
module top(input logic clk, rst);
  logic [1:0] n;
  wire c = rst | (n == 2'd3);
  always_ff @(posedge clk or posedge c) if (c) n <= 0; else n <= n + 1;
  n_ok:   assert property (@(posedge clk) n != 3);
  n_hit:  cover property (@(posedge clk) n == 2 ##1 n == 0);
  n_bad:  assert property (@(posedge clk) n != 2);
endmodule
)sv";

const char* kClearThroughALatch = R"sv(
module top(input logic clk, x, y);
  logic r0 = 1'b1, r1, r2 = 1'b0;
  wire c0 = r1 | x;
  always_ff @(posedge clk or posedge c0) if (c0) r0 <= 1'b0; else r0 <= y;
  always_ff @(posedge clk) r2 <= y;
  always_latch if (!clk) r1 = ~x & ~r2;              // follows the new x
  x_ok:  assert property (@(posedge clk) x |-> !r0);
  c_ok:  assert property (@(posedge clk) !r2 |-> !r0);
  c_bad: assert property (@(posedge clk) !r0);
endmodule
)sv";

// Clears that read one another's registers in a circle are not followed.
TEST_F(PropertyCheckTests, ClearsThatReadTheirOwnRegister) {
  expectBySuffix(check(kClearsOfTheirOwn, SecResetSpec{}));
  expectBySuffix(check(kClearAtTheResetValue, resetBy("rst", true, 2)));
  expectBySuffix(check(kClearThroughALatch, SecResetSpec{}));
  expectBySuffix(check(kClearsInACircle, SecResetSpec{}),
                 {{"c_circle", "asynchronous clears that read one another's registers"}});
}

// A clear made of the clock and a register is active in one half of the period.
const char* kClearsInHalfAPeriod = R"sv(
module top(input logic clk, x, y);
  logic a, q, r, s;
  wire h = clk & a, l = ~clk & a;
  always_ff @(posedge clk) a <= x;
  always_ff @(posedge clk or posedge h) if (h) q <= 0; else q <= y;
  always_ff @(posedge clk or posedge l) if (l) r <= 0; else r <= y;
  always_ff @(negedge clk or posedge h) if (h) s <= 0; else s <= y;
  a_ok:  assert property (@(posedge clk) x ##1 1 |-> !q);
  b_ok:  assert property (@(posedge clk) x ##1 x ##1 1 |-> !q);
  c_ok:  assert property (@(posedge clk) x ##1 !x ##1 1 |-> !q);
  d_ok:  assert property (@(posedge clk) !x ##1 !x && y ##1 1 |-> q);
  e_ok:  assert property (@(posedge clk) x ##1 1 |-> !r);
  f_ok:  assert property (@(posedge clk) !x && y && !a ##1 1 |-> r);
  // h ends at the edge that clocks s: a race (4.7), read as still active
  g_bad: assert property (@(posedge clk) 1 ##1 1 |-> s == $past(y));
  h_bad: assert property (@(posedge clk) x ##1 !x && y ##1 1 |-> q);
  i_bad: assert property (@(posedge clk) x ##1 !x && y ##1 1 |-> r);
endmodule
)sv";

TEST_F(PropertyCheckTests, ClearsThatReadTheClock) {
  expectBySuffix(check(kClearsInHalfAPeriod, SecResetSpec{}));
}

// At the start an input that makes a clear active is an edge, and the start value
// of a register is none (IEEE 1800-2017, 6.8 and 10.5).
const char* kClearsAtTheStart = R"sv(
module top(input logic clk, rst, x, y);
  logic por = 1'b1, a = 1'b0, b = 1'b1, c;
  logic q, r = 1'b1, s = 1'b0, t = 1'b1, u, v;
  wire mix = rst | c;
  always_ff @(posedge clk) begin por <= 1'b0; a <= x; b <= x; c <= x; end
  always_ff @(posedge clk or posedge por) if (por) q <= 0; else q <= y;       // free, then 0
  always_ff @(posedge clk or posedge a) if (a) r <= 0; else r <= y;           // 1 at the start
  always_ff @(posedge clk or posedge b) if (b) s <= 0; else s <= y;           // 0 either way
  always_ff @(posedge clk or posedge b) if (b) t <= 0; else t <= y;           // 1 at the start
  always_ff @(posedge clk or posedge mix) if (mix) u <= 0; else u <= y;
  always_ff @(posedge clk or posedge rst) if (rst) v <= 0; else v <= y;
  a_ok:  assert property (@(posedge clk) por ##1 1 |-> !q);
  b_bad: assert property (@(posedge clk) por |-> !q);
  c_ok:  assert property (@(posedge clk) por |-> r);
  d_ok:  assert property (@(posedge clk) por |-> !s);
  e_ok:  assert property (@(posedge clk) por |-> t);
  j_ok:  assert property (@(posedge clk) por ##1 1 |-> !t);
  f_ok:  assert property (@(posedge clk) rst |-> !u && !v);
  g_ok:  assert property (@(posedge clk) 1 ##1 c |-> !u);
  h_ok:  assert property (@(posedge clk) 1 ##1 a |-> !r);
  i_ok:  assert property (@(posedge clk) !por && $past(por) |-> !q);
endmodule
)sv";

TEST_F(PropertyCheckTests, ClearsAndStartValues) {
  expectBySuffix(check(kClearsAtTheStart, SecResetSpec{}));
}

// A clear that reads the clock is 1 for a part of the period: what looks at each
// time step sees it there (IEEE 1800-2017, 16.12 and 16.12.14), the clock ticks
// of the other edge do not.
const char* kClearInHalfAPeriod = R"sv(
module top(input logic clk, go);
  logic busy = 0;
  wire done = busy & ~clk;                       // 1 for a moment, once the clock has fallen
  always_ff @(posedge clk or posedge done) if (done) busy <= 1'b0; else busy <= go;
  always_comb now_bad: assert (!busy);
  always_comb now_hit: cover (busy);
  a_ok:  assert property (@(posedge clk) !busy);
  b_bad: assert property (@(negedge clk) !busy);
  c_bad: assert property (@(posedge clk) go |-> reject_on (busy) 1'b1 ##1 1'b1);
  d_ok:  assert property (@(posedge clk) go |-> accept_on (busy) 1'b1 ##1 1'b0);
  e_ok:  assert property (@(posedge clk) disable iff (busy) go |=> 1'b0);
  f_bad: assert property (@(posedge clk) go |-> sync_accept_on (busy) 1'b1 ##1 1'b0);
endmodule
)sv";

TEST_F(PropertyCheckTests, ClearSeenBetweenTheTicks) {
  expectBySuffix(check(kClearInHalfAPeriod, SecResetSpec{}));
}

// A latch without a start value is x: a clear that reads it has no edge in the
// first step (IEEE 1800-2017, 9.4.2, table 9-2).
const char* kClearOfALatchAtTheStart = R"sv(
module top(input logic clk, d);
  logic q = 1'b1, l, first = 1'b1;
  always_ff @(posedge clk) first <= 1'b0;
  always_latch if (d) l = 1'b0;
  always_ff @(posedge clk or negedge l) if (!l) q <= 1'b0; else q <= 1'b1;
  a_ok:  assert property (@(posedge clk) first && !d |-> q);
  b_bad: assert property (@(posedge clk) first |-> !q);
endmodule
)sv";

// A clear that is 1 from the declarations has no edge before the first clock
// edge (6.8 and 10.5).
const char* kPowerUpClear = R"sv(
module top(input logic clk);
  logic por = 1'b1, q = 1'b1;
  always_ff @(posedge clk) por <= 1'b0;
  always_ff @(posedge clk or posedge por) if (por) q <= 1'b0; else q <= 1'b1;
  a_ok:  assert property (@(posedge clk) por |-> q);
  b_bad: assert property (@(posedge clk) por |-> !q);
  c_ok:  assert property (@(posedge clk) $fell(por) |-> !q);
endmodule
)sv";

// A clear made by a register of the falling edge: both edges of the first
// period find the register as it started.
const char* kClearAtTheFallingEdge = R"sv(
module top(input logic clk, y);
  logic r, s;
  always_ff @(negedge clk) s <= y;
  always_ff @(negedge clk or posedge s) if (s) r <= 1'b0; else r <= y;
  a_hit: cover property (@(posedge clk) r && s);
  b_hit: cover property (@(negedge clk) r && s);
  c_ok:  assert property (@(posedge clk) 1 |=> !(r && s));
  d_bad: assert property (@(negedge clk) !(r && s));
endmodule
)sv";

TEST_F(PropertyCheckTests, ClearsWithoutAnEdgeAtTheStart) {
  expectBySuffix(check(kClearOfALatchAtTheStart, SecResetSpec{}));
  expectBySuffix(check(kPowerUpClear, SecResetSpec{}));
  expectBySuffix(check(kClearAtTheFallingEdge, SecResetSpec{}));
}

// The latch of the second gate is open while the first gate is closed, and
// holds while that one passes the clock (IEEE 1800-2017, 9.2.2.3).
const char* kClockGatesInSeries = R"sv(
module top(input logic clk, ea, eb, d);
  logic la, lb, q;
  always_latch if (!clk) la = ea;
  wire ga = clk & la;
  always_latch if (!ga) lb = eb;
  wire gb = ga & lb;
  always_ff @(posedge gb) q <= d;
  a_ok:  assert property (@(posedge clk) ea && eb |=> q == $past(d));
  b_ok:  assert property (@(posedge clk) !(ea && eb) |=> $stable(q));
  c_bad: assert property (@(posedge clk) ea |=> q == $past(d));
endmodule
)sv";

// A latch with a clear keeps its value in the branch that assigns nothing: it
// does not read itself while it is open.
const char* kLatchWithAClear = R"sv(
module top(input logic clk, ck2, rn, en, d);
  logic l, q, r;
  always_latch if (!rn) l = 1'b0; else if (en) l = d;
  always_ff @(posedge ck2) q <= l;
  always_ff @(posedge clk) r <= d;
  a_ok:  assert property (@(posedge clk) !rn |-> !l);
  b_ok:  assert property (@(posedge clk) rn && en |-> l == d);
  c_bad: assert property (@(posedge clk) rn |-> !(l ^ d));
endmodule
)sv";

TEST_F(PropertyCheckTests, ClockGatesInSeriesAndALatchWithAClear) {
  expectBySuffix(check(kClockGatesInSeries, SecResetSpec{}));
  expectBySuffix(check(kLatchWithAClear, SecResetSpec{}));
}

// An immediate assertion that reads a memory of the falling edge and a register
// of the rising edge sees both halves of the period.
const char* kMemoryAndRegisterOnTwoEdges = R"sv(
module top(input logic clk, a);
  logic r = 0, go = 0;
  logic m [2];
  wire n = ~clk;
  wire z = m[0];
  always_ff @(posedge n) m[a] <= r;
  always_ff @(posedge clk) begin r <= ~r; go <= 1'b1; end
  m_low: assume property (@(posedge clk) !a);
  always_comb if (go) differ_bad: assert (z != r);
  always_comb if (go) same_bad: assert (z == r);
endmodule
)sv";

// The address of a read comes through a latch that is open while the clock is
// high: the register of the falling edge reads the word of this period.
const char* kMemoryReadThroughALatch = R"sv(
module top(input logic clk, w, a, b, d);
  logic m [2], r, ah;
  always_latch if (clk) ah = b;
  always_ff @(posedge clk) if (w) m[a] <= d;
  always_ff @(negedge clk) r <= m[ah];
  a_ok:  assert property (@(posedge clk) 1 |=> r == m[$past(b)]);
  b_bad: assert property (@(posedge clk) ##1 1 |=> r == m[$past(b, 2)]);
endmodule
)sv";

// The same for the data of a write on the falling edge.
const char* kMemoryWrittenThroughALatch = R"sv(
module top(input logic clk, w, a, d);
  logic m [2];
  logic r, l;
  wire n = ~clk;
  always_ff @(posedge clk) r <= d;
  always_latch if (clk) l = r;
  always_ff @(posedge n) if (w) m[a] <= l;
  a_ok:  assert property (@(posedge clk) w && !a |=> m[0] == $past(d));
  b_bad: assert property (@(posedge clk) ##1 w && !a |=> m[0] == $past(d, 2));
endmodule
)sv";

TEST_F(PropertyCheckTests, MemoriesNextToLatchesOnTheOtherEdge) {
  expectBySuffix(check(kMemoryAndRegisterOnTwoEdges, SecResetSpec{}));
  expectBySuffix(check(kMemoryReadThroughALatch, SecResetSpec{}));
  expectBySuffix(check(kMemoryWrittenThroughALatch, SecResetSpec{}));
}

// The registers of a checker change after those of the design (IEEE 1800-2017,
// 17.7.3): a register on a clock that the design makes reads them from before.
// A clear without an edge leaves a register of a checker as it started, and an
// event control tells the value of what it reads (17.5).
const char* kCheckerRegistersAndTheDesign = R"sv(
checker follow(logic clk, a, output logic o = 0);
  always_ff @(posedge clk) o <= a;
endchecker
checker cleared(logic clk, r, d, output logic c);
  always_ff @(posedge clk or posedge r) if (r) c <= 1'b0; else c <= d;
endchecker
checker gated(logic c, d, output logic q = 0);
  always_ff @(posedge c) q <= d;
endchecker
module top(input logic clk, x, y, en);
  logic half = 0, t = 0, n;
  always_ff @(posedge clk) half <= !half;
  follow u(clk, x, n);
  always_ff @(posedge half) t <= n;               // reads the checker before it changes
  a_ok:  assert property (@(posedge clk) ##1 $rose(half) |-> t == $past(n));
  b_bad: assert property (@(posedge clk) ##1 $rose(half) |-> t == n);

  logic r = 1'b1, m, c, s = 1'b1;
  always_ff @(posedge clk) begin s <= 1'b0; r <= y; end
  always_ff @(posedge clk or posedge r) if (r) m <= 1'b0; else m <= x;
  cleared v(clk, r, x, c);                         // no edge of r before the first clock edge
  c_hit: cover property (@(posedge clk) s && m);
  d_hit: cover property (@(posedge clk) s && c);
  e_bad: assert property (@(posedge clk) s |-> !c);

  logic e, k, p = 0, held = 0;
  always_latch if (!clk) e = en;
  always_ff @(posedge clk) held <= x;
  gated w(clk & e, held & clk, k);                 // clk is 1 where the event has come
  wire g = clk & e;
  always_ff @(posedge g) p <= held;
  f_ok:  assert property (@(posedge clk) k == p);
  g_bad: assert property (@(posedge clk) k == 0);
endmodule
)sv";

TEST_F(PropertyCheckTests, CheckerRegistersAfterTheDesign) {
  expectBySuffix(check(kCheckerRegistersAndTheDesign, SecResetSpec{}));
}

const char* kClearsOnTwoClocks = R"sv(
module top(input logic ca, cb, rst, x, y);
  logic a, q, r, s;
  logic [2:0] n = 0;
  always_ff @(posedge ca or posedge rst) if (rst) a <= 1; else a <= x;
  always_ff @(posedge ca or posedge a) if (a) q <= 0; else q <= y;
  always_ff @(posedge cb or posedge a) if (a) r <= 0; else r <= y;
  always_ff @(posedge cb) s <= y;
  wire full = n == 3'd5;
  always_ff @(posedge cb or posedge full) if (full) n <= 0; else n <= n + 1;
  a_ok:  assert property (@(posedge ca) rst |-> a && !q && !r);
  b_ok:  assert property (@(posedge ca) 1 ##1 a |-> !q && !r);
  c_ok:  assert property (@(posedge cb) n < 5);
  d_ok:  assert property (@(posedge cb) n == 4 |=> n == 0);
  e_bad: assert property (@(posedge cb) n < 4);
  f_bad: assert property (@(posedge cb) 1 ##1 1 |-> r == $past(y));
endmodule
)sv";

const char* kClearOfARegisterAndAnInput = R"sv(
module top(input logic ca, cb, x, y);
  logic s = 1, r = 0, q = 0;
  wire c = s ^ x;                                          // low clears
  always_ff @(posedge ca) s <= y;
  always_ff @(posedge cb or negedge c) if (!c) r <= 1; else r <= 0;
  always_ff @(posedge cb) q <= r;
  a_ok:  assert property (@(posedge ca) s == x |-> r);
  c_hit: cover property (@(posedge ca) s != x && !r);
  // With y == x at the edge, s == x for a moment, whatever x does then.
  logic v = 0;
  always_ff @(posedge cb or negedge c) if (!c) v <= 1; else v <= v;
  d_ok:  assert property (@(posedge ca) y == x |=> v);
  d_bad: assert property (@(posedge ca) y != x |=> v);
endmodule
)sv";

TEST_F(PropertyCheckTests, ClearsWithSeveralClocks) {
  expectBySuffix(check(kClearsOnTwoClocks, SecResetSpec{}));
  expectBySuffix(check(kClearOfARegisterAndAnInput, SecResetSpec{}));
}

const char* kClearsInOtherPlaces = R"sv(
module cell1(input logic c, r, d, output logic q);
  always_ff @(posedge c or negedge r) if (!r) q <= 1'b0; else q <= d;
endmodule
checker watch(logic c, r, d, output logic o);
  logic k;
  always_ff @(posedge c or posedge r) if (r) k <= 1'b0; else k <= d;
  assign o = k;
  w_ok: assert property (@(posedge c) r |-> !k);
endchecker
module top(input logic clk, rst, en, x, y);
  logic q, i, o, e;
  clocking cb @(posedge clk); input rst, q; endclocking
  cell1 u(.c(clk), .r(~rst), .d(x), .q(q));
  cell1 v(.c(clk), .r(q), .d(y), .q(i));
  watch w(clk, rst, x, o);
  always_ff @(posedge clk iff en or posedge rst) if (rst) e <= 0; else e <= x;
  a_ok:  assert property (@(posedge clk) rst |-> !u.q && !e);
  b_ok:  assert property (@(cb) cb.rst |-> !cb.q);
  c_ok:  assert property (@(posedge clk) rst ##0 1 |-> !i);
  d_ok:  assert property (@(posedge clk) !rst && en ##1 !rst |-> e == $past(x));
  e_ok:  assert property (@(posedge clk) !rst && !en ##1 !rst |-> e == $past(e));
  f_bad: assert property (@(posedge clk) !rst && !en ##1 1 |-> e == $past(e));
  g_ok:  assert property (@(posedge clk) 1 ##1 !q |-> !i);
endmodule
)sv";

const char* kClearsAndLiveness = R"sv(
module top(input logic clk, rst, go, output logic [1:0] n, output logic busy);
  always_ff @(posedge clk or posedge rst)
    if (rst) begin n <= 0; busy <= 0; end
    else if (go) begin n <= 3; busy <= 1; end
    else if (n != 0) begin n <= n - 1; busy <= n != 1; end
    else busy <= 0;
  m_go:  assume property (@(posedge clk) busy |-> !go);
  a_ok:  assert property (@(posedge clk) go |-> s_eventually !busy);
  b_ok:  assert property (@(posedge clk) rst |-> !busy && n == 0);
  c_hit: cover property (@(posedge clk) busy && n == 3 ##1 rst && !busy ##1 !rst);
  d_never: cover property (@(posedge clk) rst && busy);
  e_bad: assert property (@(posedge clk) busy && n == 3 |-> ##1 busy);
  f_ok:  assert property (@(posedge clk) 1 ##1 busy && n > 1 && !rst ##1 !rst |-> busy);
  g_bad: assert property (@(posedge clk) s_eventually busy);
endmodule
)sv";

const char* kClearsAndImmediateAssertions = R"sv(
module top(input logic clk, rst, x);
  logic q, w; logic [1:0] n;
  always_ff @(posedge clk or posedge rst) if (rst) q <= 1'b0; else q <= x;
  always_ff @(posedge clk or posedge rst) if (rst) n <= 0; else n <= n + 1;
  always_comb begin w = q; if (rst) a_ok: assert (!q); if (rst) b_ok: assert (n == 0); end
  always_ff @(posedge clk) begin if (rst) c_ok: assert (!q); else d_bad: assert (!q); end
  e_ok: assert final (!(rst && q));
endmodule
)sv";

const char* kMemoryWithAClear = R"sv(
module top(input logic clk, input logic rst, input logic we, input logic [1:0] a, input logic [1:0] b, input logic [1:0] d);
  logic [1:0] m [4];
  logic [1:0] r;
  integer i;
  always_ff @(posedge clk or posedge rst)
    if (rst) for (i = 0; i < 4; i = i + 1) m[i] <= 2'd0;
    else if (we) m[a] <= d;
  always_ff @(posedge clk) r <= m[b];
  a_ok:  assert property (@(posedge clk) rst |-> m[b] == 2'd0);
  b_ok:  assert property (@(posedge clk) rst |=> r == 2'd0);
  c_ok:  assert property (@(posedge clk) we && !rst ##1 !rst |-> m[$past(a)] == $past(d));
  c_bad: assert property (@(posedge clk) we && !rst ##1 1'b1 |-> m[$past(a)] == $past(d));
  d_bad: assert property (@(posedge clk) ##1 m[b] == 2'd0);
endmodule
)sv";

TEST_F(PropertyCheckTests, ClearsOfModulesCheckersAndMemories) {
  expectBySuffix(check(kClearsInOtherPlaces, SecResetSpec{}));
  expectBySuffix(check(kClearsAndLiveness, SecResetSpec{}));
  expectBySuffix(check(kClearsAndImmediateAssertions, SecResetSpec{}));
  expectBySuffix(check(kMemoryWithAClear, SecResetSpec{}));
}

const char* kLatchesAndClears = R"sv(
module top(input logic clk, rst, en, x, y);
  logic a, q, r, l, h, g, w;
  always_ff @(posedge clk or posedge rst) if (rst) q <= 0; else q <= x;
  always_latch if (!clk) l = q;                 // open while the clock is low
  always_latch if (clk) h = q;                  // open while the clock is high
  always_ff @(posedge clk) r <= l;
  always_ff @(posedge clk) a <= x;
  always_ff @(posedge clk or posedge a) if (a) w <= 0; else w <= y;    // a clear made by a register
  always_ff @(posedge clk) g <= h;
  a_ok:  assert property (@(posedge clk) rst |-> !q && !l);
  b_ok:  assert property (@(posedge clk) rst ##1 1 |-> !r);
  c_ok:  assert property (@(posedge clk) 1 ##1 a |-> !w);
  d_ok:  assert property (@(posedge clk) !rst && x ##1 1 |-> h);          // captured in the high phase
  e_bad: assert property (@(posedge clk) !rst && x ##1 1 |-> l);
  f_ok:  assert property (@(posedge clk) rst ##1 1 |-> !h);
  g_bad: assert property (@(posedge clk) 1 ##1 rst |-> !h);
  h_ok:  assert property (@(posedge clk) !rst && x ##2 1 |-> g);
endmodule
)sv";

const char* kLatchesThatClear = R"sv(
module top(input logic clk, x, y, z);
  logic a, w, h, s, l, q, t;
  always_ff @(posedge clk) a <= x;
  always_ff @(posedge clk or posedge a) if (a) w <= 0; else w <= y;
  always_latch if (clk) h = w;
  always_ff @(posedge clk) s <= h;
  always_latch if (!clk) l = z;
  always_ff @(posedge clk or posedge l) if (l) q <= 0; else q <= y;
  always_ff @(posedge clk) t <= q;
  a_ok:  assert property (@(posedge clk) x ##1 1 |-> !h && !w);
  b_ok:  assert property (@(posedge clk) !x && !a && y ##1 1 |-> h && w);
  c_ok:  assert property (@(posedge clk) x ##2 1 |-> !s);
  d_ok:  assert property (@(posedge clk) z |-> !q);
  e_bad:  assert property (@(posedge clk) t == t && $past(t) == 0);
  f_bad: assert property (@(posedge clk) 1 ##1 1 |-> h == $past(y));
endmodule
)sv";

const char* kLatchOpenAfterTheEdge = R"sv(
module top(input logic clk, x, y);
  logic a, m, q, n;
  always_ff @(posedge clk) a <= x;
  always_latch if (clk) m = a;             // follows a right after the edge
  always_ff @(posedge clk or posedge m) if (m) q <= 0; else q <= 1;
  always_latch if (!clk) n = x;            // open while the clock is low
  a_ok:  assert property (@(posedge clk) x ##1 1 |-> !q);
  b_ok:  assert property (@(posedge clk) !x ##1 !x ##1 1 |-> q);
  c_bad: assert property (@(posedge clk) x ##1 !x ##1 1 |-> !m && q);
endmodule
)sv";

// A latch follows while it is open, in the time step too.
// The start value of r opens the latches, and the input y clears r at once.
const char* kLatchOpenAtTheStart = R"sv(
module top(input logic clk, y, d);
  logic r = 1, l, m;
  always_ff @(posedge clk or posedge y) r <= 0;
  always_latch if (r) l = 0;
  always_latch if (r) m = d;
  a_ok:  assert property (@(posedge clk) !l);
  b_bad: assert property (@(posedge clk) !m);
endmodule
)sv";

TEST_F(PropertyCheckTests, LatchesNextToClears) {
  expectBySuffix(check(kLatchOpenAtTheStart, SecResetSpec{}));
  expectBySuffix(check(kLatchesAndClears, SecResetSpec{}));
  expectBySuffix(check(kLatchesThatClear, SecResetSpec{}));
  expectBySuffix(check(kLatchOpenAfterTheEdge, SecResetSpec{}));
}

// A clock gate with its latch on each of two clocks (Paykin, Huffman, Zimmerman and
// Beerel, arXiv 2004.10655, III.B: a latch follows while it is open and holds
// otherwise).
const char* kGatesOnTwoClocks = R"sv(
module gate(input logic c, en, output logic g);
  logic l;
  always_latch if (!c) l = en;
  assign g = c & l;
endmodule
module block_on(input logic ck, d, output logic q);
  always_ff @(posedge ck) q <= d;
  in_ok:  assert property (@(posedge ck) d |=> q);
  in_bad: assert property (@(posedge ck) d |=> !q);
endmodule
module top(input logic c1, c2, e1, e2, d1, d2);
  logic g1, g2, q1 = 0, q2;
  gate a(c1, e1, g1);
  gate b(c2, e2, g2);
  always_ff @(posedge g1) q1 <= d1;
  block_on u(g2, d2, q2);
  hold_ok:  assert property (@(posedge c1) !e1 |=> $stable(q1));
  load_ok:  assert property (@(posedge c2) e2 && d2 |=> q2);
  still_bad: assert property (@(posedge c1) $stable(q1));
  gate_bad: assert property (@(posedge c2) d2 |=> q2);
endmodule
)sv";

// Registers of two clocks that read one another, next to a latch: an input may change
// while clk is high.
const char* kLatchNextToTwoClocks = R"sv(
module top(input logic clk, ckb, x, y);
  logic r0 = 1'b1, r2 = 1'b0, r3;
  always_ff @(posedge ckb) r0 <= ~r2;
  always_ff @(posedge clk) r2 <= ~r0 | ~x | ~y;
  always_latch if (clk && x) r3 = ~y;
  a_hit: cover property (@(negedge clk) !r2 && x && !y);
  b_hit: cover property (@(negedge clk) $fell(y) && x && r3);
  c_bad: assert property (@(negedge clk) !r2 && x |-> y);
  d_ok:  assert property (@(negedge clk) x |-> r3 == !y);
endmodule
)sv";

// Latches that read one another in a ring, of which one is open at a time.
const char* kRingsOfLatches = R"sv(
module top(input logic clk, a, rst);
  logic m, s, x, y, t = 0;
  always_latch if (!clk) m = rst ? 1'b0 : ~s;
  always_latch if (clk) s = m;                                // a toggle
  always_ff @(posedge clk) t <= !t;
  always_latch if (!clk && t) x = rst ? 1'b0 : y ^ a;
  always_latch if (!clk && !t) y = rst ? 1'b0 : x;
  t_ok:   assert property (@(posedge clk) !rst ##1 !rst |-> ##1 s == !$past(s));
  z_ok:   assert property (@(posedge clk) rst |=> !s);
  x_ok:   assert property (@(posedge clk) t |-> x == (rst ? 1'b0 : y ^ a));
  y_ok:   assert property (@(posedge clk) !t && !rst |-> x == y);
  h_ok:   assert property (@(posedge clk) ##1 !t |-> $stable(x));
  t_bad:  assert property (@(posedge clk) $stable(s));
  y_bad:  assert property (@(posedge clk) x == y);
endmodule
)sv";

// Words made of latches with one gated clock each.
const char* kWordsOfLatches = R"sv(
module top(input logic clk, we, a, d);
  logic [1:0] m; logic wq, aq, dq;
  always_ff @(posedge clk) begin wq <= we; aq <= a; dq <= d; end
  for (genvar i = 0; i < 2; i++) begin : w
    logic g;
    always_latch if (!clk) g = wq && aq == i;
    always_latch if (clk & g) m[i] = dq;
  end
  w_ok:  assert property (@(posedge clk) ##1 we && a ##2 1'b1 |-> m[1] == $past(d));
  w_bad: assert property (@(posedge clk) ##1 we && a ##2 1'b1 |-> m[1] == $past(d, 2));
  k_ok:  assert property (@(posedge clk) ##1 !we ##1 1'b1 |=> $stable(m));
  m_bad: assert property (@(posedge clk) $stable(m));
endmodule
)sv";

// Properties with one clock and latches in series: an input changes once in a clock
// period, after the falling edge.
const char* kLatchesInSeries = R"sv(
module top(input logic clk, en, d);
  logic m, s, h;
  always_latch if (!clk && en) m = d;
  always_latch if (clk) s = m;
  always_latch if (clk) h = d;
  a_ok:  assert property (@(posedge clk) en |=> s == $past(d));
  b_ok:  assert property (@(posedge clk) ##1 !en |=> $stable(s));
  c_ok:  assert property (@(posedge clk) 1'b1 |=> h == $past(d));
  n_ok:  assert property (@(negedge clk) h == d && s == m);
  l_ok:  assert property (@(posedge clk) en && d |-> s_eventually m);
  c_bad: assert property (@(posedge clk) h == d);
  d_bad: assert property (@(posedge clk) s == m);
endmodule
)sv";

// The assumption reads latches in series; the other properties do not.
const char* kAssumptionOnLatchesInSeries = R"sv(
module top(input logic clk, en, d, x);
  logic m, s; logic [1:0] n = 0;
  always_latch if (!clk && en) m = d;
  always_latch if (clk) s = m;
  always_ff @(posedge clk) n <= s ? 0 : n + 1;
  held:  assume property (@(posedge clk) ##1 !en |-> s);
  low:   assume property (@(posedge clk) !x);
  a_ok:  assert property (@(posedge clk) ##1 !en |=> n == 0);
  x_ok:  assert property (@(posedge clk) !x);
  b_bad: assert property (@(posedge clk) n != 3);
endmodule
)sv";

// Events and conditions between the ticks of the clock, next to a latch.
const char* kEventsNextToALatch = R"sv(
module top(input logic clk, d, en);
  logic l, m, r = 0, q = 0, n = 0;
  always_ff @(posedge clk) begin r <= d; q <= !q; end
  always_latch if (!clk) l = en;
  always_latch if (!clk && en) m = r;
  always_ff @(posedge m) n <= !n;                            // a latch as a clock
  g_ok:   assert property (@(posedge (clk & l)) l && en);
  q_ok:   assert property (@(posedge q) 1'b1 ##1 $past(q, 1) == q);
  o_ok:   assert property (@(posedge clk) disable iff (clk) r || !r);
  h_ok:   assert property (@(posedge clk) en |-> !(m ^ r));
  n_ok:   assert property (@(posedge clk) ##1 !$rose(m) |-> $stable(n));
  t_ok:   assert property (@(posedge clk) ##1 $rose(m) |-> !$stable(n));
  h_bad:  assert property (@(posedge clk) m == r);
  l_bad:  assert property (@(posedge clk) l);
  always_comb c_ok: assert final (clk || !en || m == r);
endmodule
)sv";

// A gate that its own register closes, and one with an enable from its own registers.
const char* kGatesOfTheirOwn = R"sv(
module top(input logic clk, ckb, d, rst, go, stop);
  logic r = 0, n = 0, p = 0, q = 0, l; logic [1:0] k = 0;
  wire c = clk & ~r;
  always_ff @(posedge c) r <= d;
  always_ff @(negedge c) n <= ~n;
  wire e = ckb & ~p;
  always_ff @(posedge e or posedge rst) if (rst) p <= 1'b0; else p <= d;
  always_ff @(posedge clk) q <= p;
  always_latch if (!clk) l = go | (k != 0);
  wire g = clk & l;
  always_ff @(posedge g) k <= stop ? 2'd0 : k + 2'd1;
  o_ok:  assert property (@(posedge clk) r |=> r);
  t_ok:  assert property (@(posedge clk) !r |=> n != $past(n));
  h_ok:  assert property (@(posedge clk) r |=> $stable(n));
  c_ok:  assert property (@(posedge clk) rst |-> !p);
  k_ok:  assert property (@(posedge clk) !go && k == 0 |=> k == 0);
  u_ok:  assert property (@(posedge clk) (go || k != 0) && !stop |=> k == $past(k) + 2'd1);
  r_bad: assert property (@(posedge clk) !r);
  p_bad: assert property (@(posedge clk) !p);
  k_bad: assert property (@(posedge ckb) k != 2'd3);
endmodule
)sv";

// A ripple counter that its last value clears: its clocks and its clear read one
// another's registers.
const char* kRippleCounterThatClearsItself = R"sv(
module top(input logic clk, output logic [1:0] q);
  logic a = 0, b = 0;
  wire c = a & b;
  always_ff @(negedge clk or posedge c) if (c) a <= 1'b0; else a <= ~a;
  always_ff @(negedge a or posedge c) if (c) b <= 1'b0; else b <= ~b;
  assign q = {b, a};
  q_last: assert property (@(posedge clk) q != 2'd3);
endmodule
)sv";

TEST_F(PropertyCheckTests, LatchesOnSeveralClocks) {
  expectBySuffix(check(kGatesOnTwoClocks, SecResetSpec{}));
  expectBySuffix(check(kLatchNextToTwoClocks, SecResetSpec{}));
  expectBySuffix(check(kGatesOfTheirOwn, SecResetSpec{}));
  expectBySuffix(check(kRippleCounterThatClearsItself, SecResetSpec{}),
                 {{"q_last", "read one another"}});
}

TEST_F(PropertyCheckTests, LatchesReadInEachPhase) {
  expectBySuffix(check(kRingsOfLatches, SecResetSpec{}));
  expectBySuffix(check(kWordsOfLatches, SecResetSpec{}));
  expectBySuffix(check(kLatchesInSeries, SecResetSpec{}));
  expectBySuffix(check(kEventsNextToALatch, SecResetSpec{}));
  auto outcomes = check(kAssumptionOnLatchesInSeries, SecResetSpec{});
  for (const char* name : {"held", "low"}) {
    EXPECT_EQ(kAssumed, outcomes.at(name).status) << outcomes.at(name).detail;
    outcomes.erase(name);
  }
  expectBySuffix(outcomes);
}

// A register on a clock that a register makes has its edge after the registers of
// the first clock have changed (IEEE 1800-2017, 4.4 and 4.5), and reads their new
// values.
const char* kDividedClock = R"sv(
module top(input logic clk, x);
  logic div = 0, a = 0, b = 0, c = 0, e = 0;
  always_ff @(posedge clk) begin a <= x; div <= ~div; end
  always_ff @(posedge div) b <= a;                          // sees the new a
  always_ff @(posedge div) c <= b;                          // the old b
  always_ff @(negedge div) e <= a;
  a_ok:  assert property (@(posedge clk) $rose(div) |-> b == a);
  b_bad: assert property (@(posedge clk) $rose(div) |-> b == $past(a));
  c_ok:  assert property (@(posedge clk) 1 ##1 $rose(div) |-> c == $past(b));
  d_ok:  assert property (@(posedge clk) $fell(div) |-> e == a);
  e_ok:  assert property (@(posedge clk) div |-> !(b ^ a));
endmodule
)sv";

const char* kRippleCounter = R"sv(
module top(input logic clk, output logic [2:0] n);
  initial n = 0;
  always_ff @(posedge clk) n[0] <= ~n[0];
  always_ff @(negedge n[0]) n[1] <= ~n[1];
  always_ff @(negedge n[1]) n[2] <= ~n[2];
  a_ok:  assert property (@(posedge clk) 1 ##1 1 |-> n == $past(n) + 3'd1);
  b_hit: cover property (@(posedge clk) n == 7 ##1 n == 0);
  c_bad: assert property (@(posedge clk) n != 6);
endmodule
)sv";

const char* kClearsAndDividedClocks = R"sv(
module top(input logic clk, rst, x);
  logic d2 = 0, d4 = 0, q = 0, p = 0;
  logic [1:0] n = 0;
  wire full = n == 2'd3;
  always_ff @(posedge clk or posedge rst) if (rst) d2 <= 0; else d2 <= ~d2;
  always_ff @(posedge d2 or posedge rst) if (rst) d4 <= 0; else d4 <= ~d4;
  always_ff @(posedge d2 or posedge full) if (full) n <= 0; else n <= n + 1;
  always_ff @(posedge clk or posedge d4) if (d4) q <= 0; else q <= x;
  always_ff @(posedge d4) p <= q;
  a_ok:  assert property (@(posedge clk) rst |-> !d2 && !d4);
  b_ok:  assert property (@(posedge clk) n < 3);
  c_ok:  assert property (@(posedge clk) d4 |-> !q);
  d_bad: assert property (@(posedge clk) !p);
  e_hit: cover property (@(posedge clk) n == 2);
endmodule
)sv";

// An input that makes the edge of a clock has its new value there, and the other
// inputs what they were before (IEEE 1800-2017, 4.6 and 9.4.2).
const char* kInputsThatMakeAClock = R"sv(
module top(input logic clk, x, y);
  logic en = 1'b0, held = 1'b1, q = 1'b0, both = 1'b0, never = 1'b0, late = 1'b0;
  always_ff @(posedge clk) en <= !en;
  // `other` rises when one of `en` and `x` has become 1.
  wire other = en ^ x;
  always_ff @(posedge other) held <= en | x;
  wire gate = en & x;
  always_ff @(posedge gate) begin q <= x; both <= x & en; late <= x & y; end
  always_ff @(posedge gate iff !x) never <= 1'b1;
  held_ok:   assert property (@(posedge clk) held);
  low_never: cover property (@(posedge clk) !held);
  q_hit:     cover property (@(posedge clk) q);
  both_ok:   assert property (@(posedge clk) both == q);
  never_ok:  assert property (@(posedge clk) !never);
  late_bad:  assert property (@(posedge clk) q |-> late);
  late_hit:  cover property (@(posedge clk) late);
endmodule
)sv";

const char* kInputsThatMakeAClockBesideAnother = R"sv(
module top(input logic clk, clk2, x);
  logic en = 1'b0, held = 1'b1, q = 1'b0, half = 1'b0;
  always_ff @(posedge clk2) half <= !half;
  always_ff @(posedge clk) en <= !en;
  wire other = en ^ x;
  always_ff @(posedge other) begin held <= en | x; q <= x; end
  held_ok:   assert property (@(posedge clk) held);
  low_never: cover property (@(posedge clk) !held);
  q_hit:     cover property (@(posedge clk) q);
  q_bad:     assert property (@(posedge clk2) q || half);
endmodule
)sv";

// The edge that x makes on a comes after x has cleared b too (IEEE 1800-2017, 4.4).
const char* kEdgeOfAClear = R"sv(
module top(input logic clk, x);
  logic a = 0, b = 0, n = 0, s;
  wire y = x & s;
  always_ff @(posedge clk) s <= s;                      // the same in the whole run
  always_ff @(posedge clk or posedge x) if (x) a <= 0; else a <= 1;
  always_ff @(posedge clk or posedge y) if (y) b <= 0; else b <= 1;
  always_ff @(negedge a) if (b) n <= !n;                // finds b as y has left it
  h_ok:  assert property (@(posedge clk) s |-> !n);
  t_ok:  assert property (@(posedge clk) 1 ##1 !s && $fell(a) |-> $changed(n));
  b_bad: assert property (@(posedge clk) 1 ##1 $fell(a) |-> $changed(n));
endmodule
)sv";

TEST_F(PropertyCheckTests, RegistersOnClocksThatTheDesignMakes) {
  expectBySuffix(check(kEdgeOfAClear, SecResetSpec{}));
  expectBySuffix(check(kDividedClock, SecResetSpec{}));
  expectBySuffix(check(kRippleCounter, SecResetSpec{}));
  expectBySuffix(check(kClearsAndDividedClocks, SecResetSpec{}));
  expectBySuffix(check(kInputsThatMakeAClock, SecResetSpec{}));
  expectBySuffix(check(kInputsThatMakeAClockBesideAnother, SecResetSpec{}));
}

// A gate that opens after the edge, while the clock passes, makes a further edge.
const char* kGateOfARegister = R"sv(
module top(input logic clk, e, d);
  logic en = 0, r = 0, s = 0;
  logic [1:0] n = 0;
  wire g = clk & en;
  always_ff @(posedge clk) begin en <= e; s <= d; end
  always_ff @(posedge g) begin r <= s; n <= n + 1; end
  a_ok:  assert property (@(posedge clk) $rose(en) |-> r == s);       // the glitch loads the new s
  b_ok:  assert property (@(posedge clk) en && !$rose(en) |-> r == $past(s));
  c_ok:  assert property (@(posedge clk) 1 ##1 $rose(en) |-> n == $past(n) + 2'd1);
  d_ok:  assert property (@(posedge clk) 1 ##1 en |-> n == $past(n) + 2'd1);
  e_ok:  assert property (@(posedge clk) 1 ##1 !en && !$past(en) |-> $stable(n));
  f_ok:  assert property (@(posedge clk) 1 ##1 !en && $past(en) |-> n == $past(n) + 2'd1);
endmodule
)sv";

const char* kGateOfALatch = R"sv(
module top(input logic clk, e, d);
  logic en, r = 0, s = 0, en0 = 0;
  logic [1:0] n = 0;
  wire g = clk & en;
  always_latch if (!clk) en = en0;
  always_ff @(posedge clk) begin en0 <= e; s <= d; end
  always_ff @(posedge g) begin r <= s; n <= n + 1; end
  a_ok:  assert property (@(posedge clk) 1 ##1 $past(en0) |-> r == $past(s) && n == $past(n) + 2'd1);
  b_ok:  assert property (@(posedge clk) 1 ##1 !$past(en0) |-> $stable(r) && $stable(n));
endmodule
)sv";

const char* kGateOfAnInput = R"sv(
module top(input logic ca, g, d);
  logic r = 0, s = 0;
  wire k = ca & g;
  always_ff @(posedge k) r <= d;
  always_ff @(posedge ca) s <= r;
  b_hit: cover property (@(posedge ca) r ##1 !r);
  c_hit: cover property (@(posedge ca) r && !s);
endmodule
)sv";

const char* kGateAndTwoClocks = R"sv(
module top(input logic clk, ckb, e, d);
  logic en = 0, r = 0, s = 0, w = 0;
  wire g = clk & en;
  always_ff @(posedge clk) begin en <= e; s <= d; end
  always_ff @(posedge g) r <= s;
  always_ff @(posedge ckb) w <= r;
  a_ok:  assert property (@(posedge clk) $rose(en) |-> r == s);
  b_ok:  assert property (@(posedge clk) en && !$rose(en) |-> r == $past(s));
endmodule
)sv";

const char* kGatesOfLatches = R"sv(
module top(input logic clk, e, d);
  logic l, m, en = 0;
  logic [2:0] c0 = 0, c1 = 0, c2 = 0, c3 = 0;
  always_latch if (!clk) l = e;
  always_latch if (clk) m = en;
  always_ff @(posedge clk) en <= e;
  wire g0 = clk & l, g1 = clk & m, g2 = clk | en, g3 = clk | ~e;
  always_ff @(posedge g0) c0 <= c0 + 1;
  always_ff @(posedge g1) c1 <= c1 + 1;
  always_ff @(posedge g2) c2 <= c2 + 1;
  always_ff @(posedge g3) c3 <= c3 + 1;
  a_ok:  assert property (@(posedge clk) 1 ##1 $past(e) |-> c0 == $past(c0) + 3'd1);
  b_ok:  assert property (@(posedge clk) 1 ##1 !$past(e) |-> c0 == $past(c0));
  c_late: assert property (@(posedge clk) 1 ##1 $rose(en) |-> c1 == $past(c1) + 3'd1);
  d_late: assert property (@(posedge clk) 1 ##1 1 ##1 !en |-> c1 == $past(c1));
endmodule
)sv";

const char* kGatesThatPassTheLowPhase = R"sv(
module top(input logic clk, e, d);
  logic dn = 0, dp = 0;
  logic [2:0] c0 = 0, c1 = 0, c2 = 0;
  logic r = 0;
  always_ff @(negedge clk) dn <= e;
  always_ff @(posedge clk) dp <= e;
  wire g0 = clk | dn, g1 = clk | dp, g2 = clk | e;
  always_ff @(posedge g0) c0 <= c0 + 1;
  always_ff @(posedge g1) c1 <= c1 + 1;
  always_ff @(posedge g2) begin c2 <= c2 + 1; r <= d; end
  // dn rises after the falling edge: one more edge of g0 in that low phase
  a_ok:  assert property (@(posedge clk) 1 ##1 $rose(dn) |-> c0 == $past(c0) + 3'd2);
  b_ok:  assert property (@(posedge clk) 1 ##1 !$rose(dn) && !$past(dn) |-> c0 == $past(c0) + 3'd1);
  c_ok:  assert property (@(posedge clk) 1 ##1 $past(dn) && dn |-> c0 == $past(c0));
  d_ok:  assert property (@(posedge clk) 1 ##1 $past(dn) && !dn |-> c0 == $past(c0));
  // dp changes at the rising edge only: the falling edge of the clock lets g1 fall
  e_ok:  assert property (@(posedge clk) 1 ##1 !$past(dp) |-> c1 == $past(c1) + 3'd1);
  f_ok:  assert property (@(posedge clk) 1 ##1 $past(dp) |-> c1 == $past(c1));
  // e changes while the clock is low
  g_ok:  assert property (@(posedge clk) 1 ##1 $rose(e) |-> c2 == $past(c2) + 3'd2);
  h_ok:  assert property (@(posedge clk) 1 ##1 e && $past(e) |-> c2 == $past(c2));
  i_ok:  assert property (@(posedge clk) 1 ##1 !e && !$past(e) |-> c2 == $past(c2) + 3'd1 && r == $past(d));
  j_ok:  assert property (@(posedge clk) 1 ##1 $fell(e) |-> c2 == $past(c2) && $stable(r));
endmodule
)sv";

// A register behind a latch that is open while the clock passes is not followed.
TEST_F(PropertyCheckTests, ClocksWithAGateThatOpensLate) {
  expectBySuffix(check(kGateOfARegister, SecResetSpec{}));
  expectBySuffix(check(kGateOfALatch, SecResetSpec{}));
  expectBySuffix(check(kGateOfAnInput, SecResetSpec{}));
  expectBySuffix(check(kGateAndTwoClocks, SecResetSpec{}));
  expectBySuffix(check(kGatesOfLatches, SecResetSpec{}),
                 {{"c_late", "gated by a latch that is open"}, {"d_late", "gated by a latch that is open"}});
  expectBySuffix(check(kGatesThatPassTheLowPhase, SecResetSpec{}));
}

// A register reads the word that the other edge of the clock has just written.
const char* kMemoriesOnBothEdges = R"sv(
module top(input logic clk, input logic we, input logic [1:0] a, input logic [1:0] d);
  logic [1:0] q, r, s;
  logic [1:0] m [4];
  logic [1:0] n [4];
  logic wq; logic [1:0] aq;
  always_ff @(posedge clk) begin q <= d; wq <= we; aq <= a; end
  // falling edge write of the value that the rising edge has just loaded
  always_ff @(negedge clk) if (wq) m[aq] <= q;
  always_ff @(posedge clk) r <= m[aq];
  // rising edge write, falling edge read
  always_ff @(posedge clk) if (we) n[a] <= d;
  always_ff @(negedge clk) s <= n[aq];
  a_ok:  assert property (@(posedge clk) we ##1 1'b1 |-> m[$past(a)] == $past(d));
  b_ok:  assert property (@(posedge clk) we ##2 1'b1 |-> r == $past(d,2));
  b_bad: assert property (@(posedge clk) we ##1 1'b1 |-> r == $past(d));
  c_ok:  assert property (@(posedge clk) we ##1 1'b1 |-> s == $past(d));
  c_bad: assert property (@(posedge clk) we ##2 1'b1 |-> s == $past(d,2));
  d_ok:  assert property (@(negedge clk) we |-> n[a] == d);
  e_bad: assert property (@(negedge clk) we |-> m[a] == d);
endmodule
)sv";

TEST_F(PropertyCheckTests, MemoriesOnTheOtherEdge) {
  expectBySuffix(check(kMemoriesOnBothEdges, SecResetSpec{}));
}

// Words written on the clock of each write port (IEEE 1800-2017, 9.4.2).
const char* kWordsOnTwoClocks = R"sv(
module top(input logic c1, c2, wa, wb, a, b, d, e);
  logic m [2]; logic p, q; logic n = 0;
  always @(posedge c1) begin if (wa) m[a] <= d; p <= m[a]; end
  always @(posedge c2) begin if (wb) m[b] <= e; q <= m[b]; end
  always @(posedge c2) if (wb) n <= 1;                       // c2 has written
  h_ok:  assert property (@(posedge c1) disable iff (wb) ##1 !wa ##1 1'b1 |-> $stable(m[0]));
  d_ok:  assert property (@(posedge c1) wa && a ##1 !n |-> m[1] == $past(d));
  p_ok:  assert property (@(posedge c1) 1'b1 |=> p == $past(m[a]));
  s_bad: assert property (@(posedge c1) !wa |=> $stable(m[0]));
  d_bad: assert property (@(posedge c1) wa && a |=> m[1] == $past(d));
endmodule
)sv";

const char* kWordsOnAClockAndARegister = R"sv(
module top(input logic clk, rst, wa, wb, a, b, d, e);
  logic m [2]; logic w [2]; logic h = 0;
  always_ff @(posedge clk) h <= !h;
  always @(posedge clk) if (wa) m[a] <= d;
  always @(posedge h) if (wb) m[b] <= e;                     // h rises after clk
  wire g = clk & h;                                          // opens late when h rises
  always @(posedge g or posedge rst)
    if (rst) begin w[0] <= 0; w[1] <= 0; end else if (wa) w[a] <= d;
  w_ok:  assert property (@(posedge clk) h && wa && a |=> m[1] == $past(d));
  l_ok:  assert property (@(posedge clk) !h && wb && b |=> m[1] == $past(e));
  s_ok:  assert property (@(posedge clk) h && !wa |=> $stable(m[1]));
  g_ok:  assert property (@(posedge clk) disable iff (rst) ##1 wa && a |=> w[1] == $past(d));
  r_ok:  assert property (@(posedge clk) rst |-> !w[0] && !w[1]);
  s_bad: assert property (@(posedge clk) !wa |=> $stable(m[1]));
  w_bad: assert property (@(posedge clk) wa && a |=> m[1] == $past(d));
endmodule
)sv";

const char* kWordsBehindAGate = R"sv(
module top(input logic c1, c2, rst, en, we, input logic [1:0] a, input logic d);
  logic m [4]; logic k [4]; logic t = 0, l;
  always_latch if (!c1) l = en;
  wire g = c1 & l;
  always_ff @(posedge g or posedge rst)
    if (rst) begin for (int i = 0; i < 4; i++) m[i] <= 1'b0; end else if (we) m[a] <= d;
  always_ff @(posedge g)
    if (rst) begin for (int i = 0; i < 4; i++) k[i] <= 1'b0; end else if (we) k[a] <= d;
  always_ff @(posedge c2) t <= !t;
  r_ok:  assert property (@(posedge c2) rst |-> !m[2]);
  w_ok:  assert property (@(posedge c1) disable iff (rst) en && we && a == 1 |=> m[1] == $past(d));
  h_ok:  assert property (@(posedge c1) disable iff (rst) !en |=> $stable(m[1]));
  k_ok:  assert property (@(posedge c1) !en |=> $stable(k[0]));
  z_ok:  assert property (@(posedge c1) en && rst |=> !k[0]);
  w_bad: assert property (@(posedge c1) disable iff (rst) we && a == 1 |=> m[1] == $past(d));
  z_bad: assert property (@(posedge c1) rst |=> !k[0]);
endmodule
)sv";

// Both edges of one clock write the words.
const char* kWordsOnBothEdges = R"sv(
module top(input logic clk, wa, wb, a, b, d, e);
  logic m [2];
  always @(posedge clk) if (wa) m[a] <= d;
  always @(negedge clk) if (wb) m[b] <= e;
  a_ok:  assert property (@(posedge clk) wb && b |=> m[1] == $past(e));
  b_ok:  assert property (@(posedge clk) wa && a && !wb |=> m[1] == $past(d));
  e_ok:  assert property (@(negedge clk) wa && a |-> m[1] == d);
  h_ok:  assert property (@(negedge clk) ##1 !wa |-> $stable(m[0]) || $past(wb));
  w_bad: assert property (@(posedge clk) ##1 wb && b |-> m[1] == e);
  h_bad: assert property (@(negedge clk) wb && !b |-> m[0] == e);
endmodule
)sv";

// Two ports on one edge, the second behind a clock gate.
const char* kWordsWithAGatedPort = R"sv(
module top(input logic clk, en, wa, wb, a, b, d, e);
  logic m [2]; logic l;
  always_latch if (!clk) l = en;
  wire g = clk & l;
  always @(posedge clk) if (wa) m[a] <= d;
  always @(posedge g) if (wb) m[b] <= e;
  a_ok:  assert property (@(posedge clk) !en && !wa |=> $stable(m[0]));
  b_ok:  assert property (@(posedge clk) en && wb && b |=> m[1] == $past(e));
  c_bad: assert property (@(posedge clk) wb && b |=> m[1] == $past(e));
endmodule
)sv";

// A write port that is switched off for good has no part in the memory.
const char* kWordsWithAPortSwitchedOff = R"sv(
module two_ports(input logic ca, wa, input logic [1:0] aa, input logic [2:0] da,
                 input logic cb, wb, input logic [1:0] ab, input logic [2:0] db,
                 input logic [1:0] ra, output logic [2:0] q);
  logic [2:0] words [0:3];
  always_ff @(posedge ca) if (wa) words[aa] <= da;
  always_ff @(negedge cb) if (wb) words[ab] <= db;
  assign q = words[ra];
endmodule
module top(input logic clk, clk2, we, input logic [1:0] a, input logic [2:0] d);
  logic [2:0] q, was; logic [1:0] at; logic wrote;
  two_ports u(.ca(clk), .wa(we), .aa(a), .da(d), .cb(clk), .wb(1'b0), .ab(a), .db(d), .ra(at), .q(q));
  always_ff @(posedge clk) begin was <= d; wrote <= we; at <= a; end
  p1_ok: assert property (@(posedge clk) 1 |=> (wrote |-> q == was));
  p2_bad: assert property (@(posedge clk) 1 |=> (q == was));
  p3_ok: assert property (@(posedge clk) 1 |=> (!we && $stable(at) |=> $stable(at) |-> $stable(q)) );
endmodule
)sv";

TEST_F(PropertyCheckTests, MemoriesOnSeveralClocks) {
  expectBySuffix(check(kWordsWithAPortSwitchedOff, SecResetSpec{}));
  expectBySuffix(check(kWordsOnTwoClocks, SecResetSpec{}));
  expectBySuffix(check(kWordsOnAClockAndARegister, SecResetSpec{}));
  expectBySuffix(check(kWordsBehindAGate, SecResetSpec{}));
  expectBySuffix(check(kWordsOnBothEdges, SecResetSpec{}));
  expectBySuffix(check(kWordsWithAGatedPort, SecResetSpec{}));
}

// A block without a clock is checked on the values of every step, also when the step is
// a change of one of several clocks, or half a period of the one clock.
const char* kBlocksWithoutAClockOnTwoClocks = R"sv(
module top(input logic c1, c2, d);
  logic a = 0, b = 0;
  always_ff @(posedge c1) a <= d;
  always_ff @(posedge c2) b <= a;
  always_comb begin
    x_ok:  assert (a || !a);
    y_bad: assert (a == b);
  end
  always @(a or b) z_bad: assert (a == b);
endmodule
)sv";

const char* kBlocksWithoutAClockOnBothEdges = R"sv(
module top(input logic clk, d);
  logic a = 0, b = 0;
  always_ff @(posedge clk) a <= d;
  always_ff @(negedge clk) b <= a;
  always_comb begin
    x_ok:  assert #0 (clk || a == b);            // the falling edge has copied a
    y_bad: assert (a == b);
  end
  always_comb z_bad: assert final (!(a && !b));
endmodule
)sv";

const char* kBlocksWithoutAClockNextToALatch = R"sv(
module top(input logic c1, c2, en, d);
  logic a = 0, l;
  always_ff @(posedge c1) a <= d;
  always_latch if (!c2 && en) l = a;
  always_comb begin
    x_ok:  assert (c2 || !en || l == a);
    y_bad: assert (a == l);
  end
endmodule
)sv";

// With one clock an input changes once per period, after the falling edge, for a block
// without a clock as well.
const char* kBlocksWithoutAClockInOnePeriod = R"sv(
module top(input logic clk, a, b);
  logic q, l, f = 0;
  always_ff @(posedge clk) begin q <= a; f <= 1; end
  always_latch if (!clk) l = b;
  always_comb begin
    hold_ok:  assert (!f || !clk || q == a);
    low_bad:  assert (!f || clk || q == a);
    latch_ok: assert (!f || !clk || l == b);
    open_ok:  assert (clk || l == b);
  end
endmodule
)sv";

TEST_F(PropertyCheckTests, BlocksWithoutAClockOnSeveralClocks) {
  expectBySuffix(check(kBlocksWithoutAClockOnTwoClocks, SecResetSpec{}));
  expectBySuffix(check(kBlocksWithoutAClockOnBothEdges, SecResetSpec{}));
  expectBySuffix(check(kBlocksWithoutAClockNextToALatch, SecResetSpec{}));
  expectBySuffix(check(kBlocksWithoutAClockInOnePeriod, SecResetSpec{}));
}

// A clock that reaches the design through a gate only, or opens a latch, is a clock of
// the design like that of a register: it runs in the reset cycles, and in the loop of a
// counterexample. A clock that only properties read does neither.
const char* kMemoryBehindAGateBesideAnotherClock = R"sv(
module top(input logic clk, ckb, rst, en, d);
  logic l;
  always_latch if (!clk) l = en | rst;
  wire g = clk & l;
  logic m [2];
  always @(posedge g)
    if (rst) begin m[0] <= 0; m[1] <= 0; end
    else m[d] <= m[!d];
  logic q;
  always_ff @(posedge ckb) if (rst) q <= 0; else q <= q | m[0];
  w_ok: assert property (@(posedge clk) !m[0] && !m[1]);
  q_ok: assert property (@(posedge ckb) !q);
endmodule
)sv";

const char* kLatchOnAClockWithoutARegister = R"sv(
module top(input logic clk, ckb, rst, d);
  logic l, q;
  always_latch if (clk) l = rst ? 1'b0 : q;
  always_ff @(posedge ckb) if (rst) q <= 0; else q <= q & d;
  l_ok: assert property (@(posedge clk) !l);
  n_ok: assert property (@(negedge clk) !l);
endmodule
)sv";

const char* kGateOfTwoInputs = R"sv(
module top(input logic clk, rst, en, d);
  wire g = clk & (en | rst);
  logic q;
  always_ff @(posedge g) if (rst) q <= 0; else q <= q & d;
  q_ok: assert property (@(posedge clk) !q);
endmodule
)sv";

const char* kClocksThatMayStop = R"sv(
module top(input logic strobe, clk, ckb, rst, d);
  logic run, r;
  always_ff @(negedge ckb) if (rst) run <= 1;
  wire g = clk & run;
  logic m [2];
  always @(posedge g) if (rst) m[0] <= 0; else m[0] <= !m[0];
  always_ff @(posedge ckb) if (rst) r <= 0; else r <= d;
  live_ok:  assert property (@(posedge clk) s_eventually m[0]);
  live_bad: assert property (@(posedge strobe) s_nexttime 1);
  r_bad:    assert property (@(posedge strobe) !r);
endmodule
)sv";

// Two clocks that have their edges at one time: the registers of both read the values from
// before it (IEEE 1800-2017, 4.4 and 9.4.2), so a and b can swap. Whether ckb is read as
// data, inverted, or goes through a gate changes nothing.
const char* kEdgesAtOneTime = R"sv(
module top(input logic clk, ckb, en, h, clr, output logic s, t);
  logic a = 0, b = 1, c = 0, d = 1, e = 0, f = 1, g = 0, r, run = 1;
  always_ff @(posedge clk) begin a <= b; c <= d; e <= f; g <= r; s <= ckb; t <= en; run <= h; end
  always_ff @(negedge ckb) b <= a;
  wire k = ckb & run;
  always_ff @(posedge k) d <= c;
  wire m = ckb & en;
  always_ff @(posedge m) f <= e;
  always_ff @(negedge ckb or posedge clr) if (clr) r <= 1; else r <= g;
  a_bad: assert property (@(posedge clk) !(a && !b));
  c_bad: assert property (@(posedge clk) !(c && !d));
  e_bad: assert property (@(posedge clk) !(e && !f));
  g_hit: cover property (@(posedge clk) !g && r && !clr ##1 g && !r);
endmodule
)sv";

const char* kMemoryEdgesAtOneTime = R"sv(
module top(input logic clk, ckb, i, output logic s);
  logic a = 0;
  logic m [2];
  initial begin m[0] = 1; m[1] = 1; end
  always_ff @(posedge clk) begin a <= m[i]; s <= ckb; end
  always @(negedge ckb) m[i] <= a;
  a_hit: cover property (@(posedge clk) a && !m[0] && m[1]);
  a_bad: assert property (@(posedge clk) (m[0] || m[1]) && a |-> m[0]);
endmodule
)sv";

// In a gate without a known clock each input may be the clock: its edge can come at the time
// of another one, in the first step and in the reset cycles too, and it may stay away.
const char* kGateWithoutAKnownClock = R"sv(
module top(input logic clk, ckb, en, output logic s);
  logic a = 0, b = 1, c = 0;
  always_ff @(posedge clk) begin a <= b; s <= ckb ^ en; end
  wire g = ckb & en;
  always_ff @(posedge g) begin b <= a; c <= 1; end
  a_bad: assert property (@(posedge clk) !(a && !b));
  c_bad: assert property (@(posedge clk) s_eventually c);
endmodule
)sv";

const char* kGateThatIsOpenFromTheStart = R"sv(
module top(input logic clk, ckb, rst, x, y);
  logic a = 1, b;
  wire g = clk | ~a;
  always_ff @(posedge g) if (rst) b <= 0;
  wire k = ckb | x;
  always_ff @(posedge k) a <= 0;
  a_hit: cover property (@(posedge clk) a);
  a_bad: assert property (@(posedge clk) a);
endmodule
)sv";

// An enable beside a clock changes after it, as every input does: what a property samples
// of it is what the edge has seen.
const char* kEnableBesideAClock = R"sv(
module top(input logic clk, ckb, en, eb, d, output logic s);
  logic a = 0, b = 0;
  always_ff @(posedge clk) s <= d;
  wire g = clk & en;
  always_ff @(posedge g) a <= 1;
  wire h = ckb & eb;
  always_ff @(posedge h) b <= 1;
  a_ok: assert property (@(posedge clk) ##1 $past(en) |-> a);
  b_ok: assert property (@(posedge ckb) ##1 $past(eb) |-> b);
endmodule
)sv";

TEST_F(PropertyCheckTests, EdgesOfTwoClocksAtOneTime) {
  expectBySuffix(check(kEdgesAtOneTime, SecResetSpec{}));
  expectBySuffix(check(kMemoryEdgesAtOneTime, SecResetSpec{}));
  expectBySuffix(check(kGateWithoutAKnownClock, SecResetSpec{}));
  expectBySuffix(check(kGateThatIsOpenFromTheStart, resetBy("rst", true, 1)));
  expectBySuffix(check(kEnableBesideAClock, SecResetSpec{}));
}

TEST_F(PropertyCheckTests, ClocksWithoutARegisterRunInTheResetCycles) {
  const auto reset = resetBy("rst", true, 2);
  expectBySuffix(check(kMemoryBehindAGateBesideAnotherClock, reset));
  expectBySuffix(check(kLatchOnAClockWithoutARegister, reset));
  expectBySuffix(check(kGateOfTwoInputs, reset));
  expectBySuffix(check(kClocksThatMayStop, reset));
}

// A property on both edges of the one clock reads an input at each of them, with a value
// of its own (IEEE 1800-2017, 16.5.1), with and without a liveness part. So does every
// property next to an assumption on both edges, or in a design with a second clock.
const char* kBothEdgesOfTheClock = R"sv(
module top(input logic clk, a, b);
  logic q = 0;
  always_ff @(posedge clk) q <= b;
  a_bad: assert property (@(posedge clk) a |-> (@(negedge clk) a));
  b_bad: assert property (@(posedge clk) a |-> (@(negedge clk) (a or (s_eventually 1'b0))));
  c_bad: assert property (@(posedge clk) a |-> (@(negedge clk) (s_eventually [0:3] a)));
  d_bad: assert property (@(posedge clk) a |-> (@(negedge clk) (s_eventually a)));
  e_bad: assert property (@(posedge clk) a |-> (@(negedge clk) (1 s_until a)));
  f_ok:  assert property (@(posedge clk) b |-> (@(negedge clk) q));
  g_ok:  assert property (@(posedge clk) b |-> (@(negedge clk) (s_eventually q)));
  h_bad: assert property (@(negedge clk) a |=> (@(posedge clk) a));
  i_bad: assert property (@(posedge clk) 1 |-> (@(negedge clk) a));
  j_bad: assert property (@(posedge clk) 1 |-> (@(negedge clk) (s_eventually a)));
endmodule
)sv";

const char* kBothEdgesNextToAnotherClock = R"sv(
module top(input logic clk, k, a, b);
  logic q = 0, z = 0;
  always_ff @(posedge clk) q <= b;
  always_ff @(posedge k) z <= b;
  a_bad: assert property (@(posedge clk) a |-> (@(negedge clk) a));
  b_bad: assert property (@(posedge clk) a |-> (@(negedge clk) (a or (s_eventually 1'b0))));
endmodule
)sv";

const char* kAssumptionOnBothEdges = R"sv(
module top(input logic clk, a, b, c);
  logic q = 0;
  always_ff @(posedge clk) q <= a;
  held: assume property (@(posedge clk) b);
  both: assume property (@(posedge clk) 1 |-> (@(negedge clk) (b || c)));
  a_bad: assert property (@(negedge clk) b);
  b_bad: assert property (@(posedge clk) 1 |-> (@(negedge clk) b));
  c_bad: assert property (@(posedge clk) 1 |-> (@(negedge clk) (b or (s_eventually 1'b0))));
  d_ok:  assert property (@(posedge clk) a |-> (@(negedge clk) q));
  e_bad: assert property (@(posedge clk) 1 |-> (@(negedge clk) c));
endmodule
)sv";

TEST_F(PropertyCheckTests, PropertiesOnBothEdgesOfTheClock) {
  expectBySuffix(check(kBothEdgesOfTheClock, SecResetSpec{}));
  expectBySuffix(check(kBothEdgesNextToAnotherClock, SecResetSpec{}));
  auto outcomes = check(kAssumptionOnBothEdges, SecResetSpec{});
  for (const char* name : {"held", "both"}) {
    EXPECT_EQ(kAssumed, outcomes.at(name).status) << outcomes.at(name).detail;
    outcomes.erase(name);
  }
  expectBySuffix(outcomes);
}

// A block that waits for a clocking block runs after the registers of the design
// (IEEE 1800-2017, 14.13): it reads their new values, and the sampled ones through
// the clocking block.
const char* kBlocksAfterTheEvent = R"sv(
module top(input logic clk, input logic x, input logic [1:0] a, input logic [3:0] d);
  logic q = 0, w = 0, v = 0, l, u = 0, s = 0;
  logic [3:0] m [4];
  logic [3:0] r = 0;
  always_ff @(posedge clk) begin q <= x; m[a] <= d; end
  always_latch if (clk) l = q;                     // open right after the edge
  clocking cb @(posedge clk); input q, x; endclocking
  always @(cb) begin
    w <= q;                                        // the new q
    v <= x;                                        // the input keeps its value during the time step
    u <= cb.q;                                     // the sampled, old q
    r <= m[a];                                     // the word that the edge has written
    s <= l;                                        // the open latch follows the new q
  end
  w_ok:  assert property (@(posedge clk) ##1 w == q);
  w_bad: assert property (@(posedge clk) ##1 w == $past(q));
  v_ok:  assert property (@(posedge clk) ##1 v == $past(x));
  u_ok:  assert property (@(posedge clk) ##1 u == $past(q));
  u_bad: assert property (@(posedge clk) ##1 u == q);
  r_ok:  assert property (@(posedge clk) ##1 r == $past(d));
  s_ok:  assert property (@(posedge clk) ##1 s == q);
endmodule
)sv";

const char* kBlocksAfterADividedClock = R"sv(
module top(input logic clk, input logic x, en);
  logic div = 0, q = 0, w = 0, u = 0, c = 0, z = 0;
  always_ff @(posedge clk) begin div <= ~div; q <= x; c <= en; end
  clocking cb @(posedge div); input q; endclocking
  clocking ce @(posedge div iff c); input q; endclocking
  always @(cb) begin w <= q; u <= cb.q; end
  always @(ce) z <= ~z;                            // c as it is when div rises: the new one
  w_ok:  assert property (@(posedge clk) $rose(div) |-> w == q);
  u_ok:  assert property (@(posedge clk) $rose(div) |-> u == $past(q));
  u_bad: assert property (@(posedge clk) $rose(div) |-> u == q);
  h_ok:  assert property (@(posedge clk) ##1 !$rose(div) |-> $stable(w) && $stable(u) && $stable(z));
  z_ok:  assert property (@(posedge clk) $rose(div) |-> (z != $past(z)) == c);
  z_bad: assert property (@(posedge clk) $rose(div) |-> (z != $past(z)) == $past(c));
endmodule
)sv";

const char* kBlocksAndTwoClocks = R"sv(
module top(input logic ca, cb, input logic x, y);
  logic p = 0, q = 0, w = 0, t = 0;
  always_ff @(posedge ca) p <= x;
  always_ff @(posedge cb) q <= y;
  clocking k @(posedge ca); input p, q; endclocking
  always @(k) begin w <= q; t <= k.q; end
  // Where both clocks rise together w has the new q and t the old one.
  w_hit: cover property (@(posedge ca) w != t);
  t_hit: cover property (@(posedge ca) w == t && w);
endmodule
)sv";

const char* kClockingBlocksOnBothEdges = R"sv(
module top(input logic clk, x, output logic r, s, t);
 logic div = 0; logic q, p;
 clocking cb @(posedge clk); endclocking
 clocking cd @(posedge div); input x, q; endclocking
 clocking cn @(negedge div); input x; endclocking
 always_ff @(posedge clk) begin div <= ~div; q <= x; end
 always @(cd) p <= cd.q;
 always @(cn) r <= cn.x;
 assign s = cd.q;
 always_ff @(negedge div) t <= cd.x;
 a_ok: assert property (@(posedge clk) ##2 $rose(div) |-> p == $past(x,2) && s == p);
 b_ok: assert property (@(posedge clk) ##2 $fell(div) |-> r == $past(x));
 c_ok: assert property (@(posedge clk) ##3 $fell(div) |-> t == $past(x,2));
 d_ok: assert property (@(posedge clk) ##3 $rose(div) |-> t == $past(x,3));
 e_bad: assert property (@(posedge clk) ##3 $rose(div) |-> p == $past(x));
endmodule
)sv";

TEST_F(PropertyCheckTests, BlocksThatWaitForAClockingBlock) {
  expectBySuffix(check(kBlocksAfterTheEvent, SecResetSpec{}));
  expectBySuffix(check(kBlocksAfterADividedClock, SecResetSpec{}));
  expectBySuffix(check(kBlocksAndTwoClocks, SecResetSpec{}));
  expectBySuffix(check(kClockingBlocksOnBothEdges, SecResetSpec{}));
}

// A checker changes last, and its registers load sampled values (IEEE 1800-2017,
// 17.5 and 17.7.3). Its clear is read as it is when the block runs.
const char* kCheckerOnADividedClock = R"sv(
checker watch(logic c, d, r, output logic o, output logic [1:0] n);
  logic k = 0;
  logic [1:0] m = 0;
  always_ff @(posedge c) k <= d;
  always_ff @(posedge c or posedge r) if (r) m <= 0; else m <= m + 1;
  assign o = k; assign n = m;
endchecker
module top(input logic clk, input logic x, y);
  logic div = 0, q = 0, o, r = 0; logic [1:0] n;
  always_ff @(posedge clk) begin div <= ~div; q <= x; r <= y; end
  watch w(div, q, r, o, n);
  k_ok:  assert property (@(posedge clk) $rose(div) |-> o == $past(q));
  k_bad: assert property (@(posedge clk) $rose(div) |-> o == q);
  h_ok:  assert property (@(posedge clk) ##1 !$rose(div) |-> $stable(o));
  r_ok:  assert property (@(posedge clk) r |-> n == 0);
  // the clear is read as it is when the block runs, after r has changed
  s_ok:  assert property (@(posedge clk) $rose(div) && $fell(r) |-> n == 1);
  t_ok:  assert property (@(posedge clk) $rose(div) && !r && !$past(r) |-> n == $past(n) + 2'd1);
endmodule
)sv";

const char* kCheckerLatchOfARegister = R"sv(
checker ck(logic clk, en, a, output logic q);
  always_latch if (clk && en) q = a;
endchecker
module top(input logic clk, input logic x, e);
  logic q; logic d = 0, en = 0, g = 0, h = 0;
  always_ff @(posedge clk) begin en <= e; g <= x; h <= d; end
  always_ff @(negedge clk) d <= g;
  ck u (clk, en, d, q);
  // d changes at the falling edge: h has what the latch follows.
  a1_ok: assert property (@(posedge clk) ##2 en |-> q == h);
  // The latch is closed when the clock rises and en falls in one time step.
  a2_ok: assert property (@(posedge clk) ##2 en ##1 !en |-> q == $past(h));
  a3_bad: assert property (@(posedge clk) ##2 en ##1 !en |-> q == $past(d));
endmodule
)sv";

TEST_F(PropertyCheckTests, CheckersAfterTheDesign) {
  expectBySuffix(check(kCheckerOnADividedClock, SecResetSpec{}));
  expectBySuffix(check(kCheckerLatchOfARegister, SecResetSpec{}));
}

// An input that gates a clock is free in each step and no clock: the trace has
// it.
const char* kInputThatGatesAClock = R"sv(
module top(input logic clk, x);
  logic r = 0;
  wire k = clk & x;
  always_ff @(posedge k) r <= ~r;
  i_gate_hit: cover property (@(posedge clk) r && !x);
endmodule
)sv";

TEST_F(PropertyCheckTests, InputThatGatesAClockIsInTheTrace) {
  const auto outcomes = check(kInputThatGatesAClock, SecResetSpec{});
  expectBySuffix(outcomes);
  EXPECT_NE(std::string::npos, outcomes.at("i_gate_hit").detail.find("x[0]=1"));
}

// A block of a checker reads sampled values, but the variables of its event control
// as they are when it runs (IEEE 1800-2017, 17.5). Another name of the clock is
// sampled.
const char* kCheckersThatReadTheirClock = R"sv(
checker ck(logic clk, output bit q = 0);
  always_ff @(posedge clk) q <= clk;
endchecker
checker cn(logic clk, output bit q = 1);
  always_ff @(negedge clk) q <= clk;
endchecker
checker ce(event c, logic v, output bit q = 0);
  always_ff @c q <= v;
endchecker
checker ci(logic clk, d, output bit q = 0);
  always_ff @(posedge clk) if (clk) q <= d; else q <= 1;
endchecker
module top(input logic clk, input logic d);
  bit q, n, e, a, i;
  wire k = clk;
  ck u (clk, q);
  cn w (clk, n);
  ce v (posedge clk, clk, e);
  ce x (posedge clk, k, a);
  ci y (clk, d, i);
  q_ok: assert property (@(posedge clk) ##1 q == 1);
  n_ok: assert property (@(posedge clk) ##2 n == 0);
  e_ok: assert property (@(posedge clk) ##1 e == 1);
  // another signal than the clock: sampled
  k_ok: assert property (@(posedge clk) a == 0);
  k_bad: assert property (@(posedge clk) ##1 a == 1);
  i_ok: assert property (@(posedge clk) ##1 i == $past(d));
endmodule
)sv";

const char* kCheckerThatReadsADividedClock = R"sv(
checker ck(logic c, d, output bit q = 0, p = 0);
  always_ff @(posedge c) begin q <= c; p <= d; end
endchecker
module top(input logic clk, input logic d);
  logic div = 0, y = 0; bit q, p;
  always_ff @(posedge clk) begin div <= ~div; y <= d; end
  ck u (div, y, q, p);
  q_ok: assert property (@(posedge clk) $rose(div) |-> q == 1);
  p_ok: assert property (@(posedge clk) ##1 $rose(div) |-> p == $past(y));
  p_bad: assert property (@(posedge clk) ##1 $rose(div) |-> p == y);
endmodule
)sv";

const char* kCheckerThatReadsItsClear = R"sv(
checker ck(logic clk, rst, d, output bit q = 0, p = 0);
  always_ff @(posedge clk or negedge rst)
    if (!rst) begin q <= 0; p <= 0; end
    else begin q <= rst; p <= rst & d; end
endchecker
module top(input logic clk, input logic arst, input logic d);
  logic r = 0; bit q, p;
  always_ff @(posedge clk) r <= arst;
  ck u (clk, r, d, q, p);
  // Where r rises with the clock the block reads r as 1, and d sampled.
  q_ok: assert property (@(posedge clk) ##1 r |-> q == 1);
  p_ok: assert property (@(posedge clk) ##1 r |-> p == $past(d));
  z_ok: assert property (@(posedge clk) ##1 !r |-> q == 0 && p == 0);
endmodule
)sv";

TEST_F(PropertyCheckTests, CheckersReadTheirEventControlAsItIs) {
  expectBySuffix(check(kCheckersThatReadTheirClock, SecResetSpec{}));
  expectBySuffix(check(kCheckerThatReadsADividedClock, SecResetSpec{}));
  expectBySuffix(check(kCheckerThatReadsItsClear, SecResetSpec{}));
}

// The condition of an event is read as the event comes (IEEE 1800-2017, 9.4.2.3):
// its clock has the new level.
const char* kConditionsOnTheClock = R"sv(
module top(input logic clk, x, output logic o, p, n);
  clocking on @(posedge clk iff clk); input x; endclocking
  clocking off @(posedge clk iff !clk); input x; endclocking
  clocking low @(negedge clk iff !clk); input x; endclocking
  assign o = on.x;
  assign p = off.x;
  assign n = low.x;
  a_on:    assert property (@(posedge clk) ##1 o == $past(x));
  b_off:   assert property (@(posedge clk) ##1 $stable(p));
  c_low:   assert property (@(posedge clk) ##1 n == $past(x));
  d_bad:   assert property (@(posedge clk) ##1 $stable(o));
endmodule
)sv";

TEST_F(PropertyCheckTests, ConditionOfAClockingEventReadsTheClock) {
  expectBySuffix(check(kConditionsOnTheClock, SecResetSpec{}));
}

// A clocking event written again with the same edge, signal and condition is
// the clock in force: what it clocks is a sequence of one clock (IEEE
// 1800-2017, 16.13.1). The same signal under another condition is another
// clock.
const char* kClockWrittenAgain = R"sv(
module top(input logic clk, input logic en);
  logic [1:0] n;
  always_ff @(posedge clk) if (en) n <= n + 2'd1;
  sequence s_at(v); @(posedge clk iff en) n == v; endsequence
  sequence s_off; @(posedge clk iff !en) 1'b1; endsequence
  p_delay:     assert property (@(posedge clk iff en) s_at(2'd1) |-> ##2 s_at(2'd3));
  p_both:      assert property (@(posedge clk iff en)
                                (s_at(2'd1) and s_at(2'd1)) |=> s_at(2'd2));
  f_delay_bad: assert property (@(posedge clk iff en) s_at(2'd1) |-> ##2 s_at(2'd2));
  c_either:    cover property (@(posedge clk iff en) s_at(2'd3) or s_at(2'd0) ##2 s_at(2'd2));
  x_other:     assert property (@(posedge clk iff en) s_at(2'd1) |-> ##2 s_off);
endmodule
)sv";

TEST_F(PropertyCheckTests, ClockingEventWrittenAgainIsTheSameClock) {
  const auto outcomes = check(kClockWrittenAgain, SecResetSpec{});
  EXPECT_EQ(5u, outcomes.size());
  expectByName(outcomes,
               {{"x_other", "the standard lets only ##0 and ##1 join sequences of "
                            "different clocks"}},
               {{"c_either", kCovered}});
}

// A named property without a clock in front of it, at its statement or by
// default takes the clock of the sequence that leads it (IEEE 1800-2017,
// 16.16, rule f, and 16.16.1).
const char* kClockOfTheLeadingSequence = R"sv(
module top(input logic clk, input logic a, output logic q, output logic r);
  always_ff @(posedge clk) begin
    q <= a;
    r <= q;
  end
  sequence s_then; @(posedge clk) a ##1 q; endsequence
  sequence s_never; @(posedge clk) a ##1 !q; endsequence
  property p_never; not s_never; endproperty
  property p_follows; s_then |=> r; endproperty
  property p_wrong; s_then |=> !r; endproperty
  property p_none; a |-> a; endproperty
  p_led_not: assert property (p_never);
  p_led:     assert property (p_follows);
  f_led_bad: assert property (p_wrong);
  x_none:    assert property (p_none);
endmodule
)sv";

TEST_F(PropertyCheckTests, NamedPropertyTakesTheClockOfItsLeadingSequence) {
  const auto outcomes = check(kClockOfTheLeadingSequence, SecResetSpec{});
  EXPECT_EQ(4u, outcomes.size());
  expectByName(outcomes, {{"x_none", "the property has no clocking event"}});
}

// The connection of a checker output is a continuous assignment (IEEE
// 1800-2017, 17.3): a signal of another width takes the low bits, or is
// filled with zeros, or with the sign bit of a signed port (10.7).
const char* kCheckerOutputOfAnotherWidth = R"sv(
checker pair(event c, logic x, output logic [1:0] q, output logic signed [1:0] s);
  always_ff @c q <= {x, !x};
  always_ff @c s <= {x, !x};
endchecker
module top(input logic clk, a);
  logic [3:0] wide, swide;
  logic one, sone;
  pair u(posedge clk, a, wide, swide);
  pair v(posedge clk, a, one, sone);
  default clocking at_clk @(posedge clk); endclocking
  p_fill:     assert property (##1 wide == {2'b0, $past(a), !$past(a)});
  f_fill_bad: assert property (##1 wide[3:2] == {2{$past(a)}});
  p_sign:     assert property (##1 swide == {{3{$past(a)}}, !$past(a)});
  f_sign_bad: assert property (##1 swide[3:2] == 2'b0);
  p_low:      assert property (##1 one == !$past(a));
  f_low_bad:  assert property (##1 one == $past(a));
  p_slow:     assert property (##1 sone == !$past(a));
endmodule
)sv";

TEST_F(PropertyCheckTests, CheckerOutputOfAnotherWidth) {
  const auto outcomes = check(kCheckerOutputOfAnotherWidth, SecResetSpec{});
  EXPECT_EQ(7u, outcomes.size());
  expectByName(outcomes, {}, {});
}

// A property that is not a named one has the clock that every part that
// begins it is written with in the statement (IEEE 1800-2017, 16.16, rule e,
// and 16.16.1). A named sequence in front of it does not give it one: the
// clock of a declaration leads only a statement that is an instance of it
// (16.16, rule f, and the last example there). Two different clocks in
// front give no one leading clock.
const char* kOneWrittenLeadingClock = R"sv(
module top(input logic c1, c2, a, b, d);
  clocking at_c2 @(posedge c2);
    sequence s; a ##1 b; endsequence
  endclocking
  property p_led; at_c2.s |-> b; endproperty
  property p_led_wrong; at_c2.s |-> d; endproperty
  p_same:      assert property ((@(posedge c2) a |=> a || !a) and (@(posedge c2) b |-> b));
  f_same_bad:  assert property ((@(posedge c2) a |=> d) and (@(posedge c2) b |-> b));
  f_other_bad: assert property ((@(posedge c2) a |-> d) or (@(posedge c2) d));
  f_not_bad:   assert property (not (@(posedge c2) a));
  p_block:     assert property (p_led);
  f_block_bad: assert property (p_led_wrong);
  c_block:     cover property (at_c2.s);
  x_block:     assert property (at_c2.s |-> b);
  x_two:       assert property ((@(posedge c1) a |=> 1) and (@(posedge c2) b |=> 1));
  x_none:      assert property (a |=> b);
endmodule
)sv";

TEST_F(PropertyCheckTests, UnnamedPropertyTakesItsOneWrittenLeadingClock) {
  const auto outcomes = check(kOneWrittenLeadingClock, SecResetSpec{});
  EXPECT_EQ(10u, outcomes.size());
  expectByName(outcomes,
               {{"x_block", "the property has no clocking event"},
                {"x_two", "the property has no clocking event"},
                {"x_none", "the property has no clocking event"}},
               {{"c_block", kCovered}});
}

// A function whose `case` or `if` has a branch for every value of what it
// tests has no path that ends without a value (IEEE 1800-2017, 13.4.1).
const char* kFunctionThatCoversEveryValue = R"sv(
module top(input logic clk, input logic [1:0] a);
  function logic odd(logic [1:0] x);
    case (x)
      2'd0: return 1'b0;
      2'd1: return 1'b1;
      2'd2: return 1'b0;
      2'd3: return 1'b1;
    endcase
  endfunction
  function logic low(logic x);
    if (x) low = 1'b0;
    else if (!x) low = 1'b1;
  endfunction
  function logic some(logic [1:0] x);
    case (x)
      2'd0: return 1'b0;
      2'd1: return 1'b1;
      2'd2: return 1'b0;
    endcase
  endfunction
  default clocking cb @(posedge clk); endclocking
  p_case:     assert property (odd(a) == a[0]);
  p_if:       assert property (low(a[0]) == !a[0]);
  f_case_bad: assert property (odd(a));
  x_open:     assert property (some(a) == a[0]);
endmodule
)sv";

TEST_F(PropertyCheckTests, FunctionWithABranchForEveryValue) {
  const auto outcomes = check(kFunctionThatCoversEveryValue, SecResetSpec{});
  EXPECT_EQ(4u, outcomes.size());
  expectByName(outcomes, {{"x_open", "function `some` can end without a value"}});
}

TEST_F(PropertyCheckTests, UndrivenSignalsBehindLogicHaveTheirDeclaredValue) {
  const auto outcomes = check(kUndrivenBehindLogic, SecResetSpec{});
  EXPECT_EQ(16u, outcomes.size());
  expectByName(outcomes, {},
               {{"c_loose", kCovered}, {"c_stub", kCovered}, {"c_idle", kCovered}});
}

// `$inferred_clock` and `$inferred_disable` as the default values of the
// arguments of a checker are read where the checker is instantiated: the
// default clocking and the default disable condition in force there, or the
// clock of the procedure that holds the instance (IEEE 1800-2017, 17.4). A
// checker inside it gets them through its own arguments (17.3). The blocks
// of the checker read them as its assertions do.
const char* kCheckerTakesItsContext = R"sv(
checker inner(logic a, event ck);
  p_in: assert property (@ck a);
endchecker
checker outer(logic a, event ck = $inferred_clock);
  inner i(a, ck);
  p_out: assert property (@ck a);
endchecker
checker own(logic a, event ck = $inferred_clock, logic off = $inferred_disable);
  default clocking @ck; endclocking
  default disable iff off;
  logic seen = 1'b0;
  logic held;
  always_ff @ck begin
    seen <= 1'b1;
    q_in: assert property (a);
  end
  always_comb held = off ? 1'b0 : a;
  p_clock:    assert property (a);
  p_reg:      assert property (1'b1 |=> seen);
  p_held:     assert property (held);
  f_held_bad: assert property (disable iff (1'b0) held);
  f_seen_bad: assert property (disable iff (1'b0) !seen);
endchecker
module top(input logic clk, input logic rst, input logic a, input logic b);
  default clocking cb @(posedge clk); endclocking
  default disable iff rst;
  logic g;
  m_a: assume property (disable iff (1'b0) a);
  outer u(a);
  own v(a);
  always_ff @(posedge clk) begin
    g <= b;
    outer w(a);
    own x(a);
  end
endmodule
)sv";

TEST_F(PropertyCheckTests, CheckerTakesTheClockAndTheDisableOfItsContext) {
  const auto outcomes = check(kCheckerTakesItsContext, SecResetSpec{});
  EXPECT_EQ(17u, outcomes.size());
  expectByName(outcomes, {});
}

// The functions that count bits (IEEE 1800-2017, 20.9) and, in a block on
// one clock edge, the sampled value functions (16.9.3) are read in the code
// of the design as in a property. A register on the clock of the block holds
// each earlier sample, and starts with the default sampled value (16.5.1).
const char* kBitCountsAndChangesInTheDesign = R"sv(
module top(input logic clk, input logic [3:0] v, input logic a);
  logic one, most, none;
  logic [2:0] zeros, either;
  logic rose_q = 1'b0;
  logic first_q;
  logic started = 1'b0;
  logic [3:0] earlier;
  logic [1:0] moved = 2'd0;
  assign one = $onehot(v);
  assign none = $isunknown(v);
  always_comb most = $onehot0(v);
  always_ff @(posedge clk) begin
    zeros <= $countbits(v, '0);
    either <= $countbits(v, '0, '1);
    started <= 1'b1;
    if ($rose(a)) rose_q <= 1'b1;
    first_q <= $rose(a);
    earlier <= $past(v);
    if (started && $changed(v) && moved != 2'd3) moved <= moved + 2'd1;
  end
  default clocking cb @(posedge clk); endclocking
  p_one:      assert property (!(one ^ ($countones(v) == 1)));
  p_most:     assert property (!(most ^ ($countones(v) <= 1)));
  p_none:     assert property (!none);
  p_zeros:    assert property (1'b1 |=> zeros == 3'd4 - $past($countones(v)));
  p_either:   assert property (1'b1 |=> either == 3'd4);
  p_rose:     assert property ($rose(a) |=> rose_q);
  // At the first tick the value before is x: a 1 is a rise.
  p_first:    assert property (!started |=> !(first_q ^ $past(a)));
  p_earlier:  assert property (##2 (earlier ^ $past(v, 2)) == '0);
  p_moved:    assert property (started && $changed(v) && moved != 2'd3
                               |=> moved == $past(moved) + 2'd1);
  f_one_bad:  assert property (one);
  f_rose_bad: assert property (1'b1 |=> rose_q);
endmodule
)sv";

TEST_F(PropertyCheckTests, BitCountsAndSampledValueFunctionsInTheDesign) {
  const auto outcomes = check(kBitCountsAndChangesInTheDesign, SecResetSpec{});
  EXPECT_EQ(11u, outcomes.size());
  expectByName(outcomes, {});
}

// A task without a statement that waits returns in the time step of its call
// (IEEE 1800-2017, 13.3): its statements run where it is called. A parameter
// or a name of an enumeration read through a path (23.6) is the constant of
// that instance (6.20 and 6.19).
const char* kTaskCallAndConstantThroughAPath = R"sv(
module below #(parameter int LIMIT = 5) (input logic clk, input logic go);
  typedef enum logic [1:0] {REST, WORK} phase_t;
  localparam logic [3:0] STEP = LIMIT + 1;
  phase_t phase = REST;
  always_ff @(posedge clk) phase <= go ? WORK : REST;
endmodule
module top(input logic clk, input logic go, input logic [3:0] d);
  logic [3:0] kept;
  task automatic keep(input logic [3:0] value);
    kept <= value;
  endtask
  task automatic look(input logic [3:0] value);
    t_low: assert (value < 5'd16);
    t_zero_bad: assert (value != 4'd0);
  endtask
  below u(clk, go);
  below #(.LIMIT(9)) w(clk, go);
  always_ff @(posedge clk) begin
    keep(d);
    if (go) look(d);
  end
  default clocking cb @(posedge clk); endclocking
  p_kept:     assert property (1'b1 |=> (kept ^ $past(d)) == '0);
  p_param:    assert property (u.LIMIT == 5 && w.LIMIT == 9);
  p_local:    assert property (u.STEP == 4'd6 && w.STEP == 4'd10);
  p_enum:     assert property (go |=> u.phase == u.WORK);
  f_enum_bad: assert property (u.phase == u.REST);
  f_kept_bad: assert property (1'b1 |=> (kept ^ d) == '0);
endmodule
)sv";

TEST_F(PropertyCheckTests, TaskCallInABlockAndConstantThroughAPath) {
  const auto outcomes = check(kTaskCallAndConstantThroughAPath, SecResetSpec{});
  EXPECT_EQ(8u, outcomes.size());
  expectByName(outcomes, {});
}

// The signals of an interface are nets of the module that holds the instance
// (IEEE 1800-2017, 25.3): the logic of the interface, the module, and the
// modules that take the interface as a port all read and drive the same nets.
// A port with a modport has the directions of the modport (25.5), and one
// without has every signal of the interface. A modport can name a clocking
// block (14.9): the module then reads the signals that the block samples.
const char* kInterfaceSignalsAreNetsOfTheHolder = R"sv(
interface link(input logic clk, input logic on);
  logic ask, give, seen;
  logic [2:0] load;
  assign give = ask & on;
  always_ff @(posedge clk) seen <= give;
  modport taker(input load, input clk, output ask);
  clocking at_edge @(posedge clk); input ask, give; endclocking
  modport watcher(clocking at_edge);
  i_give:     assert property (@(posedge clk) give |-> ask);
  i_give_bad: assert property (@(posedge clk) ask |-> give);
endinterface
module asker(link.taker port, input logic go);
  always_ff @(posedge port.clk) port.ask <= go & (port.load != 3'd0);
endmodule
module loader(link port, input logic [2:0] value);
  always_ff @(posedge port.clk) port.load <= value;
  l_seen:     assert property (@(posedge port.clk) port.give |=> port.seen);
  l_seen_bad: assert property (@(posedge port.clk) port.ask |=> port.seen);
endmodule
module watch(link.watcher port);
  w_give:     assert property (@(port.at_edge) port.at_edge.give |-> port.at_edge.ask);
  w_give_bad: assert property (@(port.at_edge) port.at_edge.ask |-> port.at_edge.give);
endmodule
module top(input logic clk, input logic on, input logic go,
           input logic [2:0] value, input logic [2:0] other);
  link one(clk, on), two(clk, on);
  asker a(one, go);
  loader l(one, value);
  watch w(one);
  assign two.ask = go;
  always_ff @(posedge clk) two.load <= other;
  default clocking cb @(posedge clk); endclocking
  p_load:     assert property (1'b1 |=> (one.load ^ $past(value)) == '0);
  p_ask:      assert property (1'b1 |=> !(one.ask ^ $past(go & (one.load != 3'd0))));
  p_give:     assert property (!(one.give ^ (one.ask & on)));
  p_two:      assert property (!(two.give ^ (go & on)));
  p_two_seen: assert property (go & on |=> two.seen);
  p_two_load: assert property (1'b1 |=> (two.load ^ $past(other)) == '0);
  f_same_bad: assert property (!(one.give ^ two.give));
  f_load_bad: assert property ((one.load ^ two.load) == '0);
endmodule
)sv";

TEST_F(PropertyCheckTests, InterfaceSignalsAreNetsOfTheModuleThatHoldsTheInstance) {
  const auto outcomes = check(kInterfaceSignalsAreNetsOfTheHolder, SecResetSpec{});
  // The two assertions of the interface are checked in each instance.
  EXPECT_EQ(16u, outcomes.size());
  expectByName(outcomes, {});
}

// A property reads a signal or a sequence of an instance below by its path
// (IEEE 1800-2017, 23.6), also when the module of the instance has ports and
// declarations alone.
const char* kPathIntoAModuleWithPortsAlone = R"sv(
module below #(parameter int K = 3) (input logic clk, input logic [3:0] t);
  sequence two_steps; t == K ##1 t == K + 1; endsequence
endmodule
module top(input logic clk);
  logic [3:0] t = 4'd0;
  always_ff @(posedge clk) t <= t + 4'd1;
  default clocking cb @(posedge clk); endclocking
  below u(clk, t);
  below #(.K(6)) w(clk, t);
  p_three:   assert property (u.two_steps |-> t == 4'd4);
  p_six:     assert property (w.two_steps |-> t == 4'd7);
  p_port:    assert property (u.t == 4'd3 |=> t == 4'd4);
  f_six_bad: assert property (w.two_steps |-> t == 4'd5);
endmodule
)sv";

TEST_F(PropertyCheckTests, PathIntoAModuleWithPortsAlone) {
  const auto outcomes = check(kPathIntoAModuleWithPortsAlone, SecResetSpec{});
  EXPECT_EQ(4u, outcomes.size());
  expectByName(outcomes, {});
}

// In `always begin @(e) s1; s2; end` the statements run at each event `e`
// (IEEE 1800-2017, 9.2.2.1 and 9.4.2): assertions there are read as in
// `always @(e) begin s1; s2; end`. A block that has a statement in front of
// its wait is not read this way.
const char* kEventControlAsFirstStatement = R"sv(
module top(input logic clk, a, b);
  logic q = 1'b0;
  always_ff @(posedge clk) q <= a;
  always begin
    @(posedge clk);
    p_now: assert (q || !q);
    f_now_bad: assert (q || a);
    p_then: assert property (1'b1 |=> !(q ^ $past(a)));
    f_then_bad: assert property (q);
  end
  always begin
    @(posedge clk) p_one: assert (q || !q);
  end
  always begin
    u_front: assert (q || !q);
    @(posedge clk);
  end
endmodule
)sv";

TEST_F(PropertyCheckTests, EventControlAsFirstStatement) {
  const auto outcomes = check(kEventControlAsFirstStatement, SecResetSpec{});
  EXPECT_EQ(6u, outcomes.size());
  expectByName(outcomes,
               {{"u_front", "in an always block without an event control"}});
}

// A block without a clock runs when one of its signals changes, and once at
// the start. Each run that reaches a concurrent assertion begins one attempt
// at the tick of the time step, or at the next tick of the clock of the
// assertion (IEEE 1800-2017, 16.14.6): the attempt reads the sampled values
// of that tick, and a const cast the values that the block ran on, which are
// those after the edge (16.14.6.1).
const char* kConcurrentAssertionsInBlocksOnAChange = R"sv(
module top(input logic clk, a, b, en);
  default clocking at_clk @(posedge clk); endclocking
  logic started = 1'b0;
  logic qa = 1'b0;
  always_ff @(posedge clk) begin
    started <= 1'b1;
    qa <= a;
  end
  wire inv = !a;
  // An attempt begins at the tick where `a` gets another value.
  always @(a) begin
    p_list: assert property (started |=> (qa ^ a));
    f_list_bad: assert property (1'b1 |=> (qa ^ a));
  end
  always @(a or b) begin
    f_every_bad: assert property (!(a ^ b));
    c_list: cover property (started && !(a ^ b));
  end
  // The implicit list holds every name of the statement (9.4.2.2).
  always @* begin
    p_star: assert property (started |=> $changed(a));
    f_star_bad: assert property (started |=> !$changed(a));
  end
  // The block runs when `en` or `started` changes and reaches the assertions
  // when both are 1: from the second tick on, where `en` rises.
  always_comb begin
    if (en && started) begin
      p_rise: assert property (started |-> !en);
      p_cast: assert property (const'(en));
      f_rise_bad: assert property (!en);
      f_cast_bad: assert property (!const'(en));
      c_rise: cover property (started && !en);
    end
  end
  // The run on the value of `a` that the edge gives is taken off the queue by
  // the run on the value of `inv` that follows from it (16.14.6.2).
  always_comb begin
    p_both: assert property (const'(inv) ^ const'(a));
    f_both_bad: assert property (!(const'(inv) ^ const'(a)));
  end
  always_comb begin
    u_sampled: assert property (b);
  end
  always @(a) begin
    u_left_out: assert property (const'(b));
  end
endmodule
)sv";

// With a clock that does not tick in every step, the attempt of a run waits
// for the next tick of it.
const char* kBlockOnAChangeUnderAnotherClock = R"sv(
module top(input logic clk, clk2, a);
  logic qa = 1'b0;
  logic moved = 1'b0;
  logic started = 1'b0;
  always_ff @(posedge clk) begin
    qa <= a;
    moved <= moved || (a ^ qa);
  end
  always_ff @(posedge clk2) started <= 1'b1;
  always @(qa) begin
    p_wait: assert property (@(posedge clk2) started |-> (moved || (a ^ qa)));
    f_wait_bad: assert property (@(posedge clk2) started |-> moved);
    c_wait: cover property (@(posedge clk2) started && moved);
    u_cast: assert property (@(posedge clk2) const'(qa) || started);
  end
endmodule
)sv";

TEST_F(PropertyCheckTests, ConcurrentAssertionsInBlocksOnAChange) {
  const auto outcomes =
      check(kConcurrentAssertionsInBlocksOnAChange, SecResetSpec{});
  EXPECT_EQ(15u, outcomes.size());
  expectByName(outcomes,
               {{"u_sampled", "block that names `b` only as a sampled value"},
                {"u_left_out", "leaves out `b`, which the block reads"}},
               {{"c_list", kCovered}, {"c_rise", kCovered}});
  // The first run is at the start, the first change at the first edge.
  EXPECT_EQ(1u, outcomes.at("f_list_bad").bound);
  EXPECT_EQ(2u, outcomes.at("f_star_bad").bound);

  const auto waiting = check(kBlockOnAChangeUnderAnotherClock, SecResetSpec{});
  EXPECT_EQ(4u, waiting.size());
  expectByName(waiting,
               {{"u_cast", "a `const'` cast in a block without a clock, on a "
                           "clock that does not tick in every step"}},
               {{"c_wait", kCovered}});
}

// An assignment in parentheses and a step of a variable are read as values
// in a function and in an immediate assertion of a block: the variable is
// written, and the value is the one written, or the one from before for a
// step written behind the variable (IEEE 1800-2017, 11.3.6 and 11.4.2). An
// expression that names the variable a second time is refused: the standard
// leaves the order open.
const char* kWritesReadAsValues = R"sv(
module top(input logic clk, input logic [7:0] a, input logic [3:0] n);
  default clocking at_clk @(posedge clk); endclocking
  function automatic int set_and_add(input int k);
    int x;
    return (x = k) + 1;
  endfunction
  function automatic int set_in_test(input int k);
    int x;
    if ((x = k + 1) > 2) return x; else return 0;
  endfunction
  function automatic logic [7:0] narrow(input logic [7:0] k);
    logic [3:0] low;
    return (low = k[3:0]) + 8'd0;
  endfunction
  function automatic int after(input int k);
    int c;
    c = k;
    return c++ + 1;
  endfunction
  function automatic int down(input int k);
    int c;
    c = k;
    return --c;
  endfunction
  function automatic int counted(input logic [3:0] k);
    int c;
    c = 0;
    while (k-- > 0 && c < 20) c++;
    return c;
  endfunction
  // The right side of `&&` and `||` writes only when it is evaluated.
  function automatic int guarded(input logic go, input int k);
    int x;
    x = 0;
    if (go && ((x = k) != 0)) return x + 1;
    return x;
  endfunction
  function automatic int either(input logic go, input int k);
    int x;
    x = 0;
    if (go || ((x = k) != 0)) return x;
    return x;
  endfunction
  function automatic int twice(input int k);
    int c;
    c = k;
    return c++ + c;
  endfunction
  function automatic int ahead(input int k);
    int c;
    c = k;
    return ++c + c - c;
  endfunction
  p_set: assert property (set_and_add(a) == a + 1);
  p_test: assert property (set_in_test(a) == (a + 1 > 2 ? a + 1 : 0));
  p_narrow: assert property (narrow(a) == {4'd0, a[3:0]});
  p_after: assert property (after(a) == a + 1);
  f_after_bad: assert property (after(a) == a + 2);
  p_down: assert property (down(a) == a - 1);
  p_counted: assert property (counted(n) == n);
  p_guarded: assert property (guarded(n[0], a) == (n[0] && a != 0 ? a + 1 : 0));
  f_guarded_bad: assert property (guarded(n[0], a) == (a != 0 ? a + 1 : 0));
  p_either: assert property (either(n[0], a) == (n[0] ? 0 : a));
  u_twice: assert property (twice(a) == 0);
  u_ahead: assert property (ahead(a) == 0);
  logic [3:0] q = '0;
  always_ff @(posedge clk) q <= n;
  always @(posedge clk) begin
    automatic logic [3:0] i = q;
    p_step: assert (i++ == q);
    p_stepped: assert (i == q + 4'd1);
    f_stepped_bad: assert (i == q);
  end
endmodule
)sv";

TEST_F(PropertyCheckTests, WritesReadAsValues) {
  const auto outcomes = check(kWritesReadAsValues, SecResetSpec{});
  EXPECT_EQ(15u, outcomes.size());
  const char* reason = "inside an expression that also names it or calls a function";
  expectByName(outcomes, {{"u_twice", reason}, {"u_ahead", reason}});
}

// `$cast` on a variable of an enumerated type writes it when the value is
// one of the names of the type and leaves it otherwise, and says which, as
// a function (IEEE 1800-2017, 6.24.2).
const char* kDynamicCastToAnEnumeratedVariable = R"sv(
module top(input logic clk, input logic [1:0] a, input logic [3:0] w);
  default clocking at_clk @(posedge clk); endclocking
  typedef enum logic [1:0] {IDLE = 0, LOAD = 1, DONE = 2} step_t;
  function automatic logic kept(logic [1:0] x);
    step_t e;
    e = IDLE;
    $cast(e, x);
    return e == x;
  endfunction
  function automatic logic legal(logic [1:0] x);
    step_t e;
    return $cast(e, x);
  endfunction
  function automatic logic [1:0] or_three(logic [3:0] x);
    step_t e;
    e = DONE;
    if (!$cast(e, x)) return 2'd3;
    return e;
  endfunction
  function automatic logic [1:0] when_asked(logic go, logic [1:0] x);
    step_t e;
    e = IDLE;
    if (go && $cast(e, x)) return e;
    return e;
  endfunction
  function automatic logic not_enum(logic [1:0] x);
    logic [1:0] v;
    return $cast(v, x);
  endfunction
  p_kept: assert property (a != 2'd3 |-> kept(a));
  f_kept_bad: assert property (kept(a));
  p_legal: assert property (legal(a) == (a != 2'd3));
  p_wide: assert property (or_three(w) == (w < 4'd3 ? w[1:0] : 2'd3));
  f_wide_bad: assert property (or_three(w) == w[1:0]);
  p_asked: assert property (when_asked(w[2], a) == (w[2] && a != 2'd3 ? a : 2'd0));
  u_plain: assert property (not_enum(a));
endmodule
)sv";

TEST_F(PropertyCheckTests, DynamicCastToAnEnumeratedVariable) {
  const auto outcomes = check(kDynamicCastToAnEnumeratedVariable, SecResetSpec{});
  EXPECT_EQ(7u, outcomes.size());
  expectByName(outcomes,
               {{"u_plain", "`$cast` on something else than a variable of an "
                            "enumerated type"}});
}

// An `output` or `inout` argument is a variable of the function whose value
// goes to the variable of the call when the function returns: the one of the
// path that returned. An `inout` one begins with the value of that variable
// (IEEE 1800-2017, 13.5). A call that an operator skips writes nothing
// (11.3.5).
const char* kOutputArgumentsOfFunctions = R"sv(
module top(input logic clk, input logic [7:0] a, input logic c);
  default clocking at_clk @(posedge clk); endclocking
  function automatic void split(input logic [7:0] x, output logic [3:0] h,
                                output logic [3:0] l);
    h = x[7:4];
    l = x[3:0];
  endfunction
  function automatic void bump(inout logic [7:0] t);
    t = t + 8'd1;
  endfunction
  function automatic logic early(input logic [7:0] x, output logic [3:0] h);
    h = 4'd0;
    if (x[0]) begin
      h = 4'd1;
      return 1'b1;
    end
    h = 4'd2;
    return 1'b0;
  endfunction
  function automatic void by_ref(ref logic [7:0] t);
    t = t + 8'd1;
  endfunction
  function automatic logic [7:0] joined(input logic [7:0] x);
    logic [3:0] h, l;
    split(x, h, l);
    return {h, l};
  endfunction
  function automatic logic [7:0] bumped(input logic [7:0] x);
    logic [7:0] t;
    t = x;
    bump(t);
    bump(t);
    return t;
  endfunction
  function automatic logic [3:0] how(input logic [7:0] x);
    logic [3:0] h;
    logic r;
    r = early(x, h);
    return h + {3'd0, r};
  endfunction
  function automatic logic [3:0] narrow(input logic [7:0] x);
    logic [1:0] h;
    logic [3:0] l;
    split(x, h, l);
    return {2'd0, h};
  endfunction
  function automatic logic [3:0] skipped(input logic go, input logic [7:0] x);
    logic [3:0] h;
    h = 4'd9;
    if (go && early(x, h)) return h;
    return h;
  endfunction
  function automatic logic [3:0] twice(input logic [7:0] x);
    logic [3:0] h;
    split(x, h, h);
    return h;
  endfunction
  function automatic logic [3:0] beside(input logic [7:0] x);
    logic [3:0] h;
    h = 4'd3;
    return {3'd0, early(x, h)} + h;
  endfunction
  function automatic logic [7:0] referred(input logic [7:0] x);
    logic [7:0] t;
    t = x;
    by_ref(t);
    return t;
  endfunction
  p_split: assert property (joined(a) == a);
  f_split_bad: assert property (joined(a) == 8'd0);
  p_bump: assert property (bumped(a) == a + 8'd2);
  p_early: assert property (how(a) == 4'd2);
  f_early_bad: assert property (how(a) == 4'd3);
  p_narrow: assert property (narrow(a) == {2'd0, a[5:4]});
  p_skipped: assert property (skipped(c, a) == (!c ? 4'd9 : a[0] ? 4'd1 : 4'd2));
  f_skipped_bad: assert property (skipped(c, a) == (a[0] ? 4'd1 : 4'd2));
  u_twice: assert property (twice(a) == a[3:0]);
  u_beside: assert property (beside(a) == 4'd0);
  u_ref: assert property (referred(a) == a);
  // In blocks: an immediate assertion is a procedural statement.
  logic [3:0] high, low;
  always_comb begin
    split(a, high, low);
    p_comb: assert ({high, low} == a);
    high = '0;
  end
  p_after: assert property (high == 4'd0 && low == a[3:0]);
  always @(posedge clk) begin
    automatic logic [3:0] t;
    p_clocked: assert (early(a, t) == a[0]);
    p_handed: assert (t == (a[0] ? 4'd1 : 4'd2));
  end
endmodule
)sv";

TEST_F(PropertyCheckTests, OutputArgumentsOfFunctions) {
  const auto outcomes = check(kOutputArgumentsOfFunctions, SecResetSpec{});
  EXPECT_EQ(15u, outcomes.size());
  expectByName(
      outcomes,
      {{"u_twice", "with the same variable for two of them"},
       {"u_beside", "inside an expression that also names it or calls a function"},
       {"u_ref", "`by_ref` with an argument that is not an input"}});
}

// A `disable` of an assertion of a clocked block takes what the run of the
// block has put on its queue for that assertion off it: the attempt of a
// concurrent assertion, the report of a deferred one. A `disable` of the
// outermost block takes all of them off, one of a block inside it none (IEEE
// 1800-2017, 16.14.6.4 and 16.4.4).
const char* kDisableOfAnAssertionOfItsBlock = R"sv(
module top(input logic clk, input logic a, b, c, d);
  default clocking at_clk @(posedge clk); endclocking
  always @(posedge clk) begin : whole
    p_off: assert property (a);
    f_stays_bad: assert property (a);
    c_off: cover property (!a);
    c_stays: cover property (!a);
    if (b || !a) begin
      disable p_off;
      disable c_off;
    end
  end
  always @(posedge clk) begin : all
    p_all: assert property (a);
    p_late: assert #0 (a);
    f_now_bad: assert (a);
    if (!a) disable all;
    f_after_bad: assert property (!a);
  end
  always @(posedge clk) begin
    begin : inner
      f_inner_bad: assert property (a);
      if (!a) disable inner;
    end
  end
  always @(posedge clk) begin
    if (c) p_under: assert property (!d);
    if (d) disable p_under;
  end
endmodule
)sv";

TEST_F(PropertyCheckTests, DisableOfAnAssertionOfItsBlock) {
  const auto outcomes = check(kDisableOfAnAssertionOfItsBlock, SecResetSpec{});
  EXPECT_EQ(10u, outcomes.size());
  expectByName(outcomes, {},
               {{"c_off", kUnreachable}, {"c_stays", kCovered}});
}

// An immediate assertion in a loop of an initial block is checked once for
// each turn, on the start state, with the variable of the header as the
// constant of that turn.
const char* kLoopOfAnInitialBlock = R"sv(
module top(input logic clk, input logic [3:0] v);
  logic [3:0] start = 4'b0101;
  logic [3:0] q = 4'b0101;
  always_ff @(posedge clk) q <= v;
  initial for (int i = 0; i < 4; i++) begin
    p_turn: assert (start[i] == !i[0]);
    f_turn_bad: assert (start[i] == i[0]);
    p_reg: assert (q[i] == start[i]);
  end
endmodule
)sv";

TEST_F(PropertyCheckTests, LoopOfAnInitialBlock) {
  const auto outcomes = check(kLoopOfAnInitialBlock, SecResetSpec{});
  EXPECT_EQ(12u, outcomes.size());
  expectBySuffix(outcomes);
}

// A loop goes on while its condition is not zero (IEEE 1800-2017, 12.7.1 and
// 12.4), so the variable alone or a negation is a condition as a comparison
// is. A check of an initial block whose condition is a constant 0 fails.
const char* kConditionsOfInitialLoops = R"sv(
module top #(parameter int P = 2)(input logic clk, we, input logic [3:0] d);
  default clocking at_clk @(posedge clk); endclocking
  logic [3:0] m [0:3];
  logic [3:0] start = 4'b0110;
  logic first = 1'b1;
  always_ff @(posedge clk) begin
    first <= 1'b0;
    if (we) m[d[1:0]] <= d;
  end
  initial begin
    for (int i = 3; i; i--) m[i] = 4'd5;
    for (int j = 0; !(j == 1); j++) m[j] = 4'd9;
  end
  p_down: assert property (first |-> m[3] == 4'd5 && m[1] == 4'd5 && m[0] == 4'd9);
  f_down_bad: assert property (first |-> m[0] == 4'd5);
  initial for (int i = 3; i; i--) p_turn: assert (start[i] == (i != 3));
  initial f_const_bad: assert (P == 3);
endmodule
)sv";

TEST_F(PropertyCheckTests, ConditionsOfInitialLoops) {
  const auto outcomes = check(kConditionsOfInitialLoops, SecResetSpec{});
  EXPECT_EQ(6u, outcomes.size());
  expectBySuffix(outcomes);
}

// A constant of a package is read as the value of its declaration (IEEE
// 1800-2017, 6.20.6), where a variable of a package has no net. An immediate
// assertion that no call of its function gets to is never run (16.3): it is
// proved vacuously, and a cover there is not reached.
const char* kPackageConstantsAndUnreachedStatements = R"sv(
package limits;
  const logic [3:0] top_value = 4'd9;
  logic [3:0] moving;
endpackage
module top(input logic clk, a, input logic [3:0] n);
  default clocking at_clk @(posedge clk); endclocking
  function automatic logic never(input logic x);
    if (1'b0) p_dead: assert (x);
    return x;
  endfunction
  function automatic logic chosen(input logic x, input logic k);
    if (k) p_off: assert (x);
    return x;
  endfunction
  function automatic logic behind(input logic x);
    return x;
    p_behind: assert (x);
    c_behind: cover (x);
  endfunction
  logic q, r, s;
  always_ff @(posedge clk) begin
    q <= never(a);
    r <= chosen(a, 1'b0);
    s <= behind(a);
  end
  p_const: assert property (limits::top_value == 4'd9);
  f_const_bad: assert property (n < limits::top_value);
  u_moving: assert property (limits::moving == 4'd0);
endmodule
)sv";

TEST_F(PropertyCheckTests, PackageConstantsAndUnreachedStatements) {
  const auto outcomes =
      check(kPackageConstantsAndUnreachedStatements, SecResetSpec{});
  EXPECT_EQ(7u, outcomes.size());
  expectByName(outcomes, {{"u_moving", "is not bound by the frontend"}},
               {{"c_behind", kUnreachable}});
  for (const char* name : {"p_dead", "p_off", "p_behind"}) {
    EXPECT_EQ(std::optional<bool>(true), outcomes.at(name).vacuous) << name;
  }
}

// A queue or a dynamic array that is a constant gives its elements to the
// set of `inside` (IEEE 1800-2017, 11.4.13).
const char* kConstantQueueAsASetOfInside = R"sv(
module top(input logic clk, input logic [3:0] a);
  localparam int LIST[$] = '{3, 4, 5};
  localparam int MORE[] = '{7, 9};
  default clocking at_clk @(posedge clk); endclocking
  p_list: assert property (a inside {LIST} |-> a >= 4'd3 && a <= 4'd5);
  p_more: assert property (a inside {MORE, 4'd1} |-> a[0]);
  p_both: assert property (a == 4'd9 |-> a inside {LIST, MORE});
  f_list_bad: assert property (a inside {LIST} |-> a != 4'd4);
  f_none_bad: assert property (a == 4'd6 |-> a inside {LIST, MORE});
endmodule
)sv";

TEST_F(PropertyCheckTests, ConstantQueueAsASetOfInside) {
  const auto outcomes = check(kConstantQueueAsASetOfInside, SecResetSpec{});
  EXPECT_EQ(5u, outcomes.size());
  expectByName(outcomes, {});
}

// `$global_clock` as the event of a block is the event of the global
// clocking declaration in force (IEEE 1800-2017, 14.14), also with an `iff`
// condition and in a checker.
const char* kGlobalClockAsTheEventOfABlock = R"sv(
checker count_up(logic flag);
  bit [1:0] n = '0;
  always_ff @$global_clock n <= n + 1'b1;
  p_zero: assert property (@$global_clock n == 2'd0 |-> flag);
endchecker
module top(input logic clk, a, en, output logic q, r);
  global clocking gc @(posedge clk); endclocking
  logic [1:0] k = '0;
  always_ff @(posedge clk) k <= k + 1'b1;
  count_up u(k == 2'd0);
  always @($global_clock) q <= a;
  always @($global_clock iff en) r <= a;
  always @($global_clock) begin
    p_in: assert property (1'b1 |=> !(q ^ $past(a)));
    f_in_bad: assert property (a);
  end
  p_q: assert property (@(posedge clk) 1'b1 |=> !(q ^ $past(a)));
  p_r: assert property (@(posedge clk) en |=> !(r ^ $past(a)));
  f_r_bad: assert property (@(posedge clk) 1'b1 |=> !(r ^ $past(a)));
endmodule
)sv";

TEST_F(PropertyCheckTests, GlobalClockAsTheEventOfABlock) {
  const auto outcomes = check(kGlobalClockAsTheEventOfABlock, SecResetSpec{});
  EXPECT_EQ(6u, outcomes.size());
  expectByName(outcomes, {});
}

// The entries of a memory are counted from its lowest declared index, and
// an index outside the declared range selects none: a write with it does
// nothing (IEEE 1800-2017, 7.4.6).
const char* kMemoryIndexOutsideTheDeclaredRange = R"sv(
module from_one(input logic clk, we, input logic [2:0] wa, ra,
                input logic [3:0] d);
  logic [3:0] store [1:5];
  logic [3:0] q;
  logic [3:0] top = '0, bottom = '0;
  logic had_top = 1'b0, had_bottom = 1'b0;
  always_ff @(posedge clk) begin
    if (we && wa >= 3'd1 && wa <= 3'd5) store[wa] <= d;
    q <= store[ra];
    if (we && wa == 3'd5) begin top <= d; had_top <= 1'b1; end
    if (we && wa == 3'd1) begin bottom <= d; had_bottom <= 1'b1; end
  end
  default clocking at_clk @(posedge clk); endclocking
  p_top:    assert property (had_top && ra == 3'd5 |=> (q ^ $past(top)) == '0);
  p_bottom: assert property (had_bottom && ra == 3'd1 |=> (q ^ $past(bottom)) == '0);
  p_top_now: assert property (had_top |-> (store[5] ^ top) == '0);
  f_other_bad: assert property (had_top && ra == 3'd4 |=> (q ^ $past(top)) == '0);
endmodule
module wide_index(input logic clk, we, input logic [3:0] wa, ra,
                  input logic [3:0] d);
  logic [3:0] store [0:4];
  logic [3:0] q;
  logic [3:0] one = '0;
  logic had_one = 1'b0;
  always_ff @(posedge clk) begin
    if (we) store[wa] <= d;
    q <= store[ra];
    if (we && wa == 4'd1) begin one <= d; had_one <= 1'b1; end
  end
  default clocking at_clk @(posedge clk); endclocking
  p_one:     assert property (had_one && ra == 4'd1 |=> (q ^ $past(one)) == '0);
  p_one_now: assert property (had_one |-> (store[1] ^ one) == '0);
  f_nine_bad: assert property (had_one && ra == 4'd9 |=> (q ^ $past(one)) == '0);
endmodule
module top(input logic clk, we, input logic [3:0] wa, ra, input logic [3:0] d);
  from_one u1(clk, we, wa[2:0], ra[2:0], d);
  wide_index u2(clk, we, wa, ra, d);
endmodule
)sv";

TEST_F(PropertyCheckTests, MemoryIndexOutsideTheDeclaredRange) {
  const auto outcomes =
      check(kMemoryIndexOutsideTheDeclaredRange, SecResetSpec{});
  EXPECT_EQ(7u, outcomes.size());
  expectByName(outcomes, {});
}

// `$bits` and the array query functions give what the type says (IEEE
// 1800-2017, 20.6.2 and 20.7), also for a name of another module and for a
// dimension that a signal picks. A subroutine of the design that only
// writes messages can come with a match (16.11): it is not run.
const char* kQueryFunctionsAndPrintOnlyCalls = R"sv(
module below(input logic clk, input logic [5:0] d, output logic [5:0] x);
  logic [3:0][2:1] grid [1:5];
  always_ff @(posedge clk) begin
    x <= d;
    grid[1][0] <= d[1:0];
  end
endmodule
module top(input logic clk, input logic [5:0] a, input logic [1:0] pick,
           input logic go, done);
  logic [5:0] y;
  logic [3:0][2:1] grid [1:5];
  int count;
  below u(clk, a, y);
  function automatic void show(logic v);
    $display("%b", v);
  endfunction
  task tell(input logic v);
    $display("%b", v);
  endtask
  function automatic void keep(logic v);
    count = count + v;
  endfunction
  default clocking at_clk @(posedge clk); endclocking
  p_bits:   assert property ($bits(u.x) == 6 && $bits(grid) == 40);
  p_bounds: assert property ($left(u.x) == 5 && $right(u.x) == 0 &&
                             $high(u.x) == 5 && $low(u.x) == 0 &&
                             $increment(u.x) == 1 && $size(u.x) == 6);
  p_up:     assert property ($left(grid) == 1 && $right(grid) == 5 &&
                             $low(grid) == 1 && $high(grid) == 5 &&
                             $increment(grid) == -1);
  p_dims:   assert property ($dimensions(u.grid) == 3 &&
                             $unpacked_dimensions(u.grid) == 1 &&
                             $dimensions(u.x) == 1 && $dimensions(count) == 1);
  p_second: assert property ($size(grid, 2) == 4 && $low(grid, 3) == 1);
  p_picked: assert property (pick == 2'd1 |-> $size(grid, pick) == 5);
  f_picked_bad: assert property (pick == 2'd2 |-> $size(grid, pick) == 5);
  f_file_bad: assert property ((go, $fdisplay(1, "seen")) |=> done);
  f_watch_bad: assert property ((go, $monitor("%b", done)) |=> done);
  f_dump_bad: assert property ((go, $dumpoff) |=> done);
  f_show_bad: assert property ((go, show(done)) |=> done);
  f_tell_bad: assert property ((go, tell(done)) |=> done);
  u_keep:     assert property ((go, keep(done)) |=> done);
endmodule
)sv";

TEST_F(PropertyCheckTests, QueryFunctionsAndPrintOnlyCalls) {
  const auto outcomes =
      check(kQueryFunctionsAndPrintOnlyCalls, SecResetSpec{});
  EXPECT_EQ(13u, outcomes.size());
  expectByName(outcomes,
               {{"u_keep", "other than a system task that only writes a message"}});
}

// The name of the type of a signal (IEEE 1800-2017, 20.6.1) does not depend on
// a value: a path into an instance gives the text that a name gives.
const char* kTypeNameOfAPath = R"sv(
package pk;
  typedef struct packed { logic [3:0] hi; logic lo; } pair_t;
endpackage
module sub(input logic clk, input logic [5:0] x, input pk::pair_t p);
  typedef enum logic [1:0] {A, B, C} e_t;
  e_t st;
  int total;
  always_ff @(posedge clk) begin st <= A; total <= 0; end
endmodule
module top(input logic clk, input logic [5:0] a, input pk::pair_t b);
  sub u0(clk, a, b);
  default clocking at_clk @(posedge clk); endclocking
  t_name:   assert property ($typename(a) == "logic[5:0]");
  t_path:   assert property ($typename(u0.x) == "logic[5:0]");
  t_other:  assert property ($typename(u0.x) == "logic[4:0]");
  t_same:   assert property ($typename(u0.x) == $typename(a));
  t_pair:   assert property ($typename(u0.p) == $typename(b));
  t_int:    assert property ($typename(u0.total) == "int");
  t_differ: assert property ($typename(u0.total) == $typename(u0.x));
  t_enum:   assert property ($typename(u0.st) != $typename(u0.x));
  t_part:   assert property ($typename(u0.x[2:1]) == $typename(a[2:1]));
endmodule
)sv";

TEST_F(PropertyCheckTests, TypeNameOfAPathIntoAnInstance) {
  const auto outcomes = check(kTypeNameOfAPath, SecResetSpec{});
  EXPECT_EQ(9u, outcomes.size());
  expectProvedExcept(outcomes, {}, {"t_other", "t_differ"});
}

// The end point of a sequence that a clocking block declares is followed on
// the event of the block, which is read as though it were written in front
// of the sequence (IEEE 1800-2017, 16.16, rule b): in a disable condition,
// and in the body where that event is the one in force (16.13.5).
const char* kEndPointOfAClockingBlockSequence = R"sv(
module top(input logic c1, c2, a, b, c);
  clocking at_c2 @(posedge c2);
    sequence s; a ##1 b; endsequence
  endclocking
  p_same:     assert property (@(posedge c2) at_c2.s.triggered |-> b);
  f_same_bad: assert property (@(posedge c2) at_c2.s.triggered |-> c);
  p_off:      assert property (@(posedge c2) disable iff (at_c2.s.triggered) !b || b);
  c_off:      cover property (@(posedge c2) disable iff (at_c2.s.triggered) a ##1 b ##1 c);
  c_on:       cover property (@(posedge c2) disable iff (at_c2.s.triggered) a ##1 !b ##1 c);
  x_other:    assert property (@(posedge c1) at_c2.s.triggered |-> b);
endmodule
)sv";

TEST_F(PropertyCheckTests, EndPointOfAClockingBlockSequence) {
  const auto outcomes = check(kEndPointOfAClockingBlockSequence, SecResetSpec{});
  EXPECT_EQ(6u, outcomes.size());
  expectByName(outcomes,
               {{"x_other", "whose clocking event is not the one in force"}},
               {{"c_off", kUnreachable}, {"c_on", kCovered}});
}

// A method of a covergroup that gives no value back, called on a match, tells
// a simulation what to count and is passed over (IEEE 1800-2017, 19.8 and
// 19.8.1). The covergroup itself is not part of the model.
const char* kCovergroupMethodsOnAMatch = R"sv(
module top(input logic clk, a, b, input logic [1:0] w);
  default clocking at_clk @(posedge clk); endclocking
  logic q;
  always_ff @(posedge clk) q <= a;
  covergroup hits with function sample(logic x, logic [1:0] y);
    coverpoint x;
    coverpoint y;
  endgroup
  hits seen = new;
  covergroup plain @(posedge clk);
    coverpoint b;
  endgroup
  plain other = new;
  property p_kept;
    logic [1:0] v;
    (a, v = w) ##1 (1'b1, seen.sample(q, v)) |-> q;
  endproperty
  p_counted:     assert property ((a, seen.sample(b, w)) |=> q);
  f_counted_bad: assert property ((a, seen.sample(b, w)) |=> !q);
  p_local:       assert property (p_kept);
  c_stop:        cover property ((a, other.stop()) ##1 q);
  p_plain:       assert property ((a, other.sample()) |=> q);
endmodule
)sv";

TEST_F(PropertyCheckTests, CovergroupMethodsOnAMatch) {
  const auto outcomes = check(kCovergroupMethodsOnAMatch, SecResetSpec{});
  EXPECT_EQ(5u, outcomes.size());
  expectByName(outcomes, {}, {{"c_stop", kCovered}});
}

// A property or a sequence that a clocking block declares has the clocking
// event of the block (IEEE 1800-2017, 16.16, rule b), with no other clock
// written and no default clocking.
const char* kDeclarationsOfAClockingBlock = R"sv(
module top(input logic clk, clk2, input logic a, b);
  logic was = 1'b0;
  always_ff @(posedge clk) was <= a;
  clocking at_clk @(posedge clk);
    property follows; a |=> was; endproperty
    sequence two; a ##1 was; endsequence
    property never_both; not (a && b); endproperty
  endclocking
  p_follows:  assert property (at_clk.follows);
  p_inside:   assert property (@(posedge clk) a |=> at_clk.two.triggered);
  c_two:      cover property (at_clk.two);
  f_never_bad: assert property (at_clk.never_both);
  u_other:    assert property (@(posedge clk2) b |-> at_clk.never_both);
endmodule
)sv";

TEST_F(PropertyCheckTests, DeclarationsOfAClockingBlock) {
  const auto outcomes = check(kDeclarationsOfAClockingBlock, SecResetSpec{});
  EXPECT_EQ(5u, outcomes.size());
  expectByName(outcomes,
               {{"u_other", "under another clock than the one of the block"}},
               {{"c_two", PropertyStatus::Covered}});
}

// A variable keeps the start value of its declaration until something
// assigns it (IEEE 1800-2017, 6.8 and 10.5): bit by bit, where a register or
// logic writes the other bits.
const char* kStartValueOfAPartlyAssignedVariable = R"sv(
module top(input logic clk, input logic a, input logic [1:0] v);
  logic [2:0] k = 3'b101;
  always_ff @(posedge clk) k[0] <= a;
  logic [1:0] m = 2'b10;
  always_comb m[0] = v[0];
  logic [3:0] n = 4'b0110;
  always_ff @(posedge clk) n[1:0] <= v;
  assign n[3] = a;
  logic started = 1'b0;
  always_ff @(posedge clk) started <= 1'b1;
  p_kept:   assert property (@(posedge clk) k[2:1] == 2'b10);
  p_first:  assert property (@(posedge clk) !started |-> k[0]);
  p_loads:  assert property (@(posedge clk) 1 |=> !(k[0] ^ $past(a)));
  p_logic:  assert property (@(posedge clk) (m ^ {1'b1, v[0]}) == '0);
  p_mixed:  assert property (@(posedge clk) n[2] && !(n[3] ^ a));
  p_start:  assert property (@(posedge clk) !started |-> n[1:0] == 2'b10);
  f_kept_bad:  assert property (@(posedge clk) k[1]);
  f_first_bad: assert property (@(posedge clk) k[0]);
endmodule
)sv";

TEST_F(PropertyCheckTests, StartValueOfAPartlyAssignedVariable) {
  const auto outcomes =
      check(kStartValueOfAPartlyAssignedVariable, SecResetSpec{});
  EXPECT_EQ(8u, outcomes.size());
  expectByName(outcomes, {});
}

// The sampled value functions in the code of the design (IEEE 1800-2017,
// 16.9.3): with the default clocking outside a clocked block, with the gate
// of `$past`, and with a clock of their own.
const char* kSampledValueFunctionsInLogicAndWithAClock = R"sv(
module top(input logic clk, input logic clk2, input logic b, input logic en,
           input logic [1:0] v);
  default clocking cb @(posedge clk); endclocking
  logic rose_now, was;
  logic [1:0] old;
  assign rose_now = b & $rose(b);
  always_comb was = $past(b);
  assign old = $past(v, 2);
  logic b1 = 1'b0;
  logic [1:0] v1 = '0, v2 = '0;
  logic [1:0] ticks = '0;
  always_ff @(posedge clk) begin
    b1 <= b;
    v1 <= v;
    v2 <= v1;
    if (ticks != 2'd3) ticks <= ticks + 2'd1;
  end
  p_rose:     assert property (ticks != '0 |-> !(rose_now ^ (b & !b1)));
  p_was:      assert property (ticks != '0 |-> !(was ^ b1));
  p_old:      assert property (ticks[1] |-> (old ^ v2) == '0);
  f_rose_bad: assert property (ticks != '0 |-> !rose_now);

  logic [1:0] kept, by_hand, g1 = '0, g2 = '0;
  logic [1:0] gated = '0;
  always_ff @(posedge clk) begin
    kept <= $past(v, 2, en);
    if (en) begin
      g1 <= v;
      g2 <= g1;
      if (gated != 2'd3) gated <= gated + 2'd1;
    end
    by_hand <= g2;
  end
  p_gate:     assert property (gated[1] |=> (kept ^ by_hand) == '0);
  f_gate_bad: assert property (gated[1] |=> kept == '0);

  logic other, by_other, prior, met = 1'b0, later = 1'b0;
  always_ff @(posedge clk) other <= $rose(b, @(posedge clk2));
  always_ff @(posedge clk2) begin
    prior <= b;
    met <= 1'b1;
  end
  always_ff @(posedge clk) begin
    by_other <= b & !prior;
    later <= met;
  end
  p_other:     assert property (later |-> !(other ^ by_other));
  f_other_bad: assert property (later |-> !other);
endmodule
)sv";

TEST_F(PropertyCheckTests, SampledValueFunctionsInLogicAndWithAClock) {
  const auto outcomes =
      check(kSampledValueFunctionsInLogicAndWithAClock, SecResetSpec{});
  EXPECT_EQ(8u, outcomes.size());
  expectByName(outcomes, {});
}

// A memory begins with what the initial assignments give its words. A word
// that none of them fills begins with the default value of its type: 0 for
// two-state bits, any value in a proof for the others (IEEE 1800-2017, 6.8).
const char* kStartContentsOfAMemory = R"sv(
module top(input logic clk, we, input logic [1:0] wa, ra, input logic [3:0] d);
  default clocking at_clk @(posedge clk); endclocking
  logic [3:0] whole [0:3];
  logic [3:0] part [0:3];
  bit [3:0] two [0:3];
  initial begin
    whole[0] = 4'd1;
    whole[1] = 4'd2;
    whole[2] = 4'd0;
    whole[3] = 4'd9;
  end
  initial begin
    part[0] = 4'd1;
    part[1] = 4'd2;
  end
  initial two[2] = 4'd7;
  logic first = 1'b1;
  always_ff @(posedge clk) begin
    first <= 1'b0;
    if (we) begin
      whole[wa] <= d;
      part[wa] <= d;
      two[wa] <= d;
    end
  end
  p_whole: assert property (first && ra < 2'd2 |-> whole[ra] == {2'd0, ra} + 4'd1);
  p_zero: assert property (first |-> whole[2] == 4'd0);
  f_nine_bad: assert property (first |-> whole[3] == 4'd0);
  c_nine: cover property (first && whole[3] == 4'd9);
  c_ten: cover property (first && whole[3] == 4'd10);
  p_part: assert property (first && ra < 2'd2 |-> part[ra] == {2'd0, ra} + 4'd1);
  f_open_bad: assert property (first |-> part[2] == 4'd0);
  c_open: cover property (first && part[3] == 4'd9);
  p_two: assert property (first |-> two[2] == 4'd7 && two[0] == 4'd0 && two[3] == 4'd0);
  f_two_bad: assert property (first |-> two[2] == 4'd0);
  c_written: cover property (!first && whole[2] == 4'd5);
endmodule
)sv";

TEST_F(PropertyCheckTests, StartContentsOfAMemory) {
  const auto outcomes = check(kStartContentsOfAMemory, SecResetSpec{});
  EXPECT_EQ(11u, outcomes.size());
  expectByName(outcomes, {},
               {{"c_nine", kCovered},
                {"c_ten", kUnreachable},
                {"c_open", kCovered},
                {"c_written", kCovered}});
}

// A past function of the global clock in the code of the design is the plain
// one on the event of the global clocking (IEEE 1800-2017, 16.9.4).
const char* kPastFunctionsOfTheGlobalClockInTheDesign = R"sv(
module top(input logic clk, input logic b, input logic [1:0] v);
  global clocking gc @(posedge clk); endclocking
  default clocking at_clk @(posedge clk); endclocking
  logic rose, moved;
  logic [1:0] old;
  always_ff @(posedge clk) rose <= $rose_gclk(b);
  assign old = $past_gclk(v);
  always_comb moved = $changed_gclk(b);
  logic b1 = 1'b0, b2 = 1'b0;
  logic [1:0] v1 = '0;
  logic [1:0] ticks = '0;
  always_ff @(posedge clk) begin
    b1 <= b;
    b2 <= b1;
    v1 <= v;
    if (ticks != 2'd3) ticks <= ticks + 2'd1;
  end
  p_rose:     assert property (ticks[1] |-> !(rose ^ (b1 & !b2)));
  f_rose_bad: assert property (ticks[1] |-> !rose);
  p_old:      assert property (ticks != '0 |-> (old ^ v1) == '0);
  p_moved:    assert property (ticks != '0 |-> !(moved ^ (b ^ b1)));
  f_old_bad:  assert property (ticks != '0 |-> old == '0);
endmodule
)sv";

// A part of a variable with a start value begins with its own bits of that
// value: an expression has the default sampled value that those of its
// operands give (IEEE 1800-2017, 16.5.1).
const char* kPartOfAVariableAsASampledArgument = R"sv(
module top(input logic clk);
  default clocking at_clk @(posedge clk); endclocking
  logic [2:0] t = 3'd5;
  logic r = 1'b0;
  logic [1:0] w = 2'd0;
  logic first = 1'b1;
  always_ff @(posedge clk) begin
    t <= t + 3'd1;
    r <= $rose(t[0]);
    w <= $past(t[2:1]);
    first <= 1'b0;
  end
  // At the first edge t[0] is 1 and so is its value before: no rise.
  p_first: assert property (first |=> !r);
  p_start: assert property (first |=> w == 2'd2);
  f_start_bad: assert property (first |=> w == 2'd0);
  p_later: assert property (!first && !t[0] |=> ##1 r);
endmodule
)sv";

TEST_F(PropertyCheckTests, PastFunctionsOfTheGlobalClockInTheDesign) {
  const auto outcomes =
      check(kPastFunctionsOfTheGlobalClockInTheDesign, SecResetSpec{});
  EXPECT_EQ(5u, outcomes.size());
  expectByName(outcomes, {});
  const auto parts = check(kPartOfAVariableAsASampledArgument, SecResetSpec{});
  EXPECT_EQ(4u, parts.size());
  expectByName(parts, {});
}

// A variable that only initial procedures assign keeps the value that they
// leave; its bits of two states that they leave out are 0 (IEEE 1800-2017,
// 6.8).
const char* kVariableAssignedByInitialProceduresOnly = R"sv(
module top(input logic clk);
  int n;
  initial n = 3;
  bit [3:0] part;
  initial part[1:0] = 2'd1;
  logic [7:0] twice;
  initial begin
    twice = 8'd2;
    twice[0] = 1'b1;
  end
  default clocking cb @(posedge clk); endclocking
  p_whole:  assert property (n == 3);
  p_part:   assert property (part == 4'd1);
  p_twice:  assert property (twice == 8'd3);
  f_n_bad:  assert property (n != 3);
endmodule
)sv";

TEST_F(PropertyCheckTests, VariableAssignedByInitialProceduresOnly) {
  const auto outcomes = check(kVariableAssignedByInitialProceduresOnly, SecResetSpec{});
  EXPECT_EQ(4u, outcomes.size());
  expectByName(outcomes, {});
}

// A latch block with a `case`, and one that holds assertions (IEEE 1800-2017,
// 9.2.2.3 and 16.3): the latch is open where a branch assigns it.
const char* kLatchBlockWithACaseAndAssertions = R"sv(
module top(input logic clk, input logic a, input logic b, input logic [1:0] s);
  logic q, r;
  always_latch
    case (s)
      2'd0: q = a;
      2'd1: q = b;
      default: ;
    endcase
  always_latch begin
    if (s[1]) begin
      r = a;
      p_in_latch:     assert (s[1]);
      f_in_latch_bad: assert (a);
    end
  end
  default clocking cb @(posedge clk); endclocking
  p_first:    assert property (s == 2'd0 |-> !(q ^ a));
  p_second:   assert property (s == 2'd1 |-> !(q ^ b));
  p_other:    assert property (s[1] |-> !(r ^ a));
  f_kept_bad: assert property (s == 2'd2 |-> !(q ^ a));
endmodule
)sv";

TEST_F(PropertyCheckTests, LatchBlockWithACaseAndAssertions) {
  const auto outcomes = check(kLatchBlockWithACaseAndAssertions, SecResetSpec{});
  EXPECT_EQ(6u, outcomes.size());
  expectByName(outcomes, {});
}

// What a clocking block samples can be a signal of an instance below, named
// by its path, or a part of one (IEEE 1800-2017, 14.5).
const char* kClockingInputIsAPathIntoAnInstance = R"sv(
module below(input logic clk, input logic a, output logic y);
  logic [1:0] st = '0;
  always_ff @(posedge clk) st <= {st[0], a};
  assign y = st[1];
endmodule
module top(input logic clk, input logic a);
  logic y;
  below u(clk, a, y);
  clocking cb @(posedge clk);
    input whole = u.st;
    input part = u.st[0];
  endclocking
  p_whole:     assert property (@(cb) !(cb.whole[1] ^ y));
  p_part:      assert property (@(cb) !(cb.part ^ cb.whole[0]));
  p_step:      assert property (@(cb) cb.part |=> y);
  f_other_bad: assert property (@(cb) !(cb.part ^ a));
endmodule
)sv";

TEST_F(PropertyCheckTests, ClockingInputIsAPathIntoAnInstance) {
  const auto outcomes = check(kClockingInputIsAPathIntoAnInstance, SecResetSpec{});
  EXPECT_EQ(4u, outcomes.size());
  expectByName(outcomes, {});
}

// A block of a checker reads the current value of what its event control
// uses (IEEE 1800-2017, 17.5, the printed example): with a clock and one more
// edge, the signal of that edge has the level of the moment the block runs.
const char* kCheckerBlockReadsItsSecondEvent = R"sv(
checker follow(logic copy, logic went, logic rst, event tick, event drop);
  bit kept;
  always_ff @(tick or drop) begin : both
    kept <= rst;
    p_block: assert property (went |-> !(kept ^ copy));
  end
  p_same:     assert property (@(tick) went |-> !(kept ^ copy));
  p_low:      assert property (@(tick) !(went && !rst && kept));
  f_high_bad: assert property (@(tick) went |-> kept);
  f_low_bad:  assert property (@(tick) went |-> !kept);
endchecker
module top(input logic clk, input logic rst);
  logic q, went = 1'b0;
  always_ff @(posedge clk or negedge rst) q <= rst;
  always_ff @(posedge clk or negedge rst) went <= 1'b1;
  follow c(q, went, rst, posedge clk, negedge rst);
endmodule
)sv";

TEST_F(PropertyCheckTests, CheckerBlockReadsTheSignalOfItsSecondEvent) {
  const auto outcomes = check(kCheckerBlockReadsItsSecondEvent, SecResetSpec{});
  EXPECT_EQ(5u, outcomes.size());
  expectByName(outcomes, {});
}

// A block with a clock and the edges of a reset and of a set runs at each of
// the three edges and at no other moment (IEEE 1800-2017, 9.4.2). When the
// reset ends while the set is active, no edge comes: the register keeps the
// value of the reset until the clock or the set has its next edge.
const char* kRegisterWithASetAndAReset = R"sv(
module top(input logic clk, input logic rst, input logic set_n, input logic a,
           input logic clr, input logic load);
  logic q;
  logic [2:0] n;
  logic r;
  logic set;
  assign set = !set_n;
  always_ff @(posedge clk or negedge set_n or posedge rst)
    if (rst) q <= 1'b0; else if (!set_n) q <= 1'b1; else q <= a;
  always_ff @(posedge clk or posedge clr or posedge load)
    if (clr) begin n <= 3'd0; r <= 1'b0; end
    else if (load) n <= 3'd5;
    else begin n <= n + 3'd1; r <= a; end
  logic seen = 1'b0;
  always_ff @(posedge clk) seen <= 1'b1;
  default clocking cb @(posedge clk); endclocking
  p_reset:    assert property (rst |-> !q);
  p_set:      assert property (seen && $rose(set) && !rst |-> q);
  p_kept:     assert property (seen && $fell(rst) && set && $past(set) |-> !q);
  p_later:    assert property (seen && $fell(rst) && set && $past(set) |=> q || rst);
  p_clock:    assert property (seen && !rst && !set && $past(!rst && !set) |-> !(q ^ $past(a)));
  f_level_bad: assert property (set && !rst |-> q);
  f_fell_bad: assert property (seen && $fell(set) && !rst |-> !q);
  p_clear:    assert property (clr |-> n == 3'd0 && !r);
  p_load:     assert property (seen && $rose(load) && !clr |-> n == 3'd5);
  p_count:    assert property (seen && !clr && !load && $past(!clr && !load)
                               |-> n == $past(n) + 3'd1);
  p_wait:     assert property (seen && $fell(clr) && load && $past(load) |-> n == 3'd0);
  p_other:    assert property (seen && !clr && load && $past(!clr && load) |-> $stable(r));
  f_load_bad: assert property (load && !clr |-> n == 3'd5);
  f_other_bad: assert property (seen && !clr && $past(!clr) |-> !(r ^ $past(a)));
endmodule
)sv";

TEST_F(PropertyCheckTests, RegisterWithASetAndAReset) {
  const auto outcomes = check(kRegisterWithASetAndAReset, SecResetSpec{});
  EXPECT_EQ(14u, outcomes.size());
  expectByName(outcomes, {});
}

// A local variable of a named sequence can have a start value in its
// declaration, or be an argument (IEEE 1800-2017, 16.10 and 16.8.2). The
// value is the one at the start of the sequence, also when the sequence reads
// it after an open distance.
const char* kStartValueOfALocalVariableOfASequence = R"sv(
module top(input logic clk, input logic go, input logic back,
           input logic [1:0] tag, input logic [1:0] back_tag);
  default clocking cb @(posedge clk); endclocking
  sequence answered(local input logic [1:0] k);
    ##[1:$] (back && (back_tag ^ k) == '0);
  endsequence
  sequence whole;
    logic [1:0] k = tag;
    go ##[1:$] (back && (back_tag ^ k) == '0);
  endsequence
  sequence stepped;
    logic [1:0] k;
    (go, k = tag) ##[1:$] (back && (back_tag ^ k) == '0);
  endsequence
  c_argument: cover property (go ##0 answered(tag));
  c_whole:    cover property (1 ##1 whole);
  c_stepped:  cover property (1 ##1 stepped);
  f_whole_bad:    assert property (whole |-> !back);
  f_strong_bad:   assert property (go |-> strong(answered(tag)));
  f_never_bad:    assert property (go |-> not answered(tag));
  f_stepped_bad:  assert property (stepped |-> !back);
endmodule
)sv";

TEST_F(PropertyCheckTests, StartValueOfALocalVariableOfANamedSequence) {
  const auto outcomes = check(kStartValueOfALocalVariableOfASequence, SecResetSpec{});
  EXPECT_EQ(7u, outcomes.size());
  expectByName(outcomes, {},
               {{"c_argument", kCovered}, {"c_whole", kCovered}, {"c_stepped", kCovered}});
}

// A procedure of a checker runs after the sequences of the time step were
// evaluated, so its register takes the end point of a sequence, `triggered`,
// at the tick that it waits for (IEEE 1800-2017, 17.7.3, with 16.13.6 and
// 17.7.1). `same` is the same value built from registers alone. A sequence
// without a clock of its own has the one of the procedure (16.9.3), and the
// design reads what the checker gives through its output (17.3).
const char* kCheckerProcedureReadsAnEndPoint = R"sv(
checker follow(logic x, y, event tick, output logic seen = 1'b0);
  logic took = 1'b0, kept = 1'b0, prior = 1'b0, same = 1'b0;
  default clocking at_tick @tick; endclocking
  sequence pair; @tick x ##1 y; endsequence
  sequence apart; x ##2 y; endsequence
  always_ff @tick begin
    took <= pair.triggered;
    prior <= x;
    same <= prior && y;
    seen <= pair.triggered;
    if (apart.triggered) kept <= 1'b1;
  end
  p_same:      assert property (!(took ^ same));
  p_took:      assert property (x ##1 y |=> took);
  p_from:      assert property (##2 took |-> $past(y) && $past(x, 2));
  p_none:      assert property (##1 !$past(y) |-> !took);
  p_kept:      assert property (kept |=> kept);
  p_apart:     assert property (x ##2 y |=> kept);
  f_took_bad:  assert property (##1 !took);
  f_kept_bad:  assert property (!kept);
  c_again:     cover property (took ##1 !took ##1 took);
  c_twice:     cover property (!$past(y) ##0 took);
endchecker
module top(input logic clk, input logic x, y);
  logic w, q = 1'b0;
  follow u(x, y, posedge clk, w);
  always_ff @(posedge clk) q <= w;
  default clocking at_clk @(posedge clk); endclocking
  p_late:     assert property (q |-> $past(y, 2) && $past(x, 3));
  f_late_bad: assert property (!q);
endmodule
)sv";

TEST_F(PropertyCheckTests, CheckerProcedureReadsTheEndPointOfASequence) {
  for (const auto engine : {SecEngine::Pdr, SecEngine::KInduction}) {
    const auto outcomes = check(kCheckerProcedureReadsAnEndPoint, SecResetSpec{}, engine);
    EXPECT_EQ(12u, outcomes.size());
    expectByName(outcomes, {}, {{"top_u_c_again", kCovered}, {"top_u_c_twice", kUnreachable}});
  }
  // The signal that stands for the end point is defined: no free input.
  PropertyCheckStrategy strategy(load(kCheckerProcedureReadsAnEndPoint),
                                 makeSvaPropertyTranslator(), Config::SolverType::KISSAT,
                                 SecEngine::Pdr, SecResetSpec{});
  const auto result = strategy.run(32);
  EXPECT_TRUE(result.error.empty()) << result.error;
  EXPECT_TRUE(result.freeSignals.empty());
}

// The same on the falling edge of the clock, in a design whose register
// loads on the rising edge.
const char* kCheckerProcedureOnTheFallingEdgeReadsAnEndPoint = R"sv(
checker falls(logic tick, x, y, output logic seen);
  logic took = 1'b0, prior = 1'b0, same = 1'b0;
  sequence pair; @(negedge tick) x ##1 y; endsequence
  always_ff @(negedge tick) begin
    took <= pair.triggered;
    prior <= x;
    same <= prior && y;
  end
  assign seen = took;
  p_same:     assert property (@(negedge tick) !(took ^ same));
  p_rise:     assert property (@(posedge tick) !(took ^ same));
  p_took:     assert property (@(negedge tick) x ##1 y |=> took);
  f_took_bad: assert property (@(negedge tick) ##1 !took);
endchecker
module top(input logic clk, input logic x, y);
  logic q = 1'b0;
  always_ff @(posedge clk) q <= x;
  logic w;
  falls u(clk, q, y, w);
  p_late: assert property (@(posedge clk) w |-> $past(y) && $past(x, 2));
  f_late_bad: assert property (@(posedge clk) w |-> $past(x, 3));
endmodule
)sv";

TEST_F(PropertyCheckTests, CheckerProcedureOnTheFallingEdgeReadsAnEndPoint) {
  const auto outcomes =
      check(kCheckerProcedureOnTheFallingEdgeReadsAnEndPoint, SecResetSpec{});
  EXPECT_EQ(6u, outcomes.size());
  expectByName(outcomes, {});
}

// An assumption on a value of the next tick of the global clock makes the
// run read every property one step late. The end point that the checker
// reads is a part of the model and is not read late.
const char* kCheckerEndPointBesideALateAssumption = R"sv(
checker follow(logic tick, x, y);
  logic took = 1'b0, prior = 1'b0, same = 1'b0;
  sequence pair; @(posedge tick) x ##1 y; endsequence
  always_ff @(posedge tick) begin
    took <= pair.triggered;
    prior <= x;
    same <= prior && y;
  end
  p_same:     assert property (@(posedge tick) !(took ^ same));
  p_took:     assert property (@(posedge tick) x ##1 y |=> took);
  f_took_bad: assert property (@(posedge tick) ##1 !took);
endchecker
module top(input logic clk, input logic x, y);
  global clocking at_clk @(posedge clk); endclocking
  follow u(clk, x, y);
  m_next: assume property (@(posedge clk) x |-> $future_gclk(y));
  p_next: assert property (@(posedge clk) x |=> y);
  f_free_bad: assert property (@(posedge clk) !y);
endmodule
)sv";

TEST_F(PropertyCheckTests, CheckerEndPointBesideAnAssumptionReadLate) {
  const auto outcomes = check(kCheckerEndPointBesideALateAssumption, SecResetSpec{});
  EXPECT_EQ(6u, outcomes.size());
  expectByName(outcomes, {});
}

// An immediate assertion in a procedure of a checker on one edge of a clock
// reads the end point too (17.7.3). One in a procedure of a module runs
// before the end points of the time step are set (16.13.6), and stays
// refused, as does a procedure of a checker with a condition on its edge.
const char* kImmediateAssertionOfACheckerReadsAnEndPoint = R"sv(
checker both(logic tick, x, y);
  sequence pair; @(posedge tick) x ##1 y; endsequence
  always_ff @(posedge tick) begin
    p_then: assert (!pair.triggered || y);
    if (pair.triggered) p_inside: assert (y);
    if (pair.triggered) f_first_bad: assert (x);
  end
endchecker
module top(input logic clk, input logic x, y);
  both u(clk, x, y);
endmodule
)sv";

const char* kImmediateEndPointReadsRefused = R"sv(
checker both(logic tick, x, y, en);
  sequence pair; @(posedge tick) x ##1 y; endsequence
  always_ff @(posedge tick iff en) begin
    x_iff: assert (!pair.triggered || y);
  end
endchecker
module top(input logic clk, input logic x, y, en);
  sequence pair; @(posedge clk) x ##1 y; endsequence
  both u(clk, x, y, en);
  always_ff @(posedge clk) begin
    x_module: assert (!pair.triggered || y);
  end
endmodule
)sv";

TEST_F(PropertyCheckTests, ImmediateAssertionOfACheckerReadsAnEndPoint) {
  auto outcomes = check(kImmediateAssertionOfACheckerReadsAnEndPoint, SecResetSpec{});
  EXPECT_EQ(3u, outcomes.size());
  expectByName(outcomes, {});
  outcomes = check(kImmediateEndPointReadsRefused, SecResetSpec{});
  EXPECT_EQ(2u, outcomes.size());
  expectByName(outcomes,
               {{"top_u_x_iff", "when it waits for one edge of one clock alone"},
                {"x_module", "the end points of a time step are set after its blocks have run"}});
}

// The end point is a value of a tick of the clock of the model. Where the
// model has two clocks, or the sequence reads a value of the next tick of
// the global clock, the signal stays a free input: the row says so, and a
// failing trace says that it may not be valid.
const char* kCheckerEndPointWithTwoClocks = R"sv(
checker follow(logic tick, x, y);
  logic took = 1'b0;
  sequence pair; @(posedge tick) x ##1 y; endsequence
  always_ff @(posedge tick) took <= pair.triggered;
  f_took_bad: assert property (@(posedge tick) ##1 !took);
endchecker
module top(input logic clk, other, input logic x, y);
  logic q = 1'b0, r = 1'b0;
  always_ff @(posedge clk) q <= x;
  always_ff @(posedge other) r <= y;
  follow u(clk, q, r);
endmodule
)sv";

const char* kCheckerEndPointOnANextValue = R"sv(
checker follow(logic tick, x, y);
  logic took = 1'b0;
  sequence pair; @(posedge tick) x ##1 $future_gclk(y); endsequence
  always_ff @(posedge tick) took <= pair.triggered;
  f_took_bad: assert property (@(posedge tick) ##1 !took);
endchecker
module top(input logic clk, input logic x, y);
  global clocking at_clk @(posedge clk); endclocking
  follow u(clk, x, y);
endmodule
)sv";

const char* kCheckerEndPointBesideASecondClock = R"sv(
checker follow(logic tick, x, y, output logic took = 1'b0);
  sequence pair; @(posedge tick) x ##1 y; endsequence
  always_ff @(posedge tick) took <= pair.triggered;
endchecker
module top(input logic clk, clk2, input logic x, y);
  logic t;
  follow u(clk, x, y, t);
  logic prior = 1'b0, same = 1'b0;
  always_ff @(posedge clk) begin prior <= x; same <= prior && y; end
  p_same: assert property (@(posedge clk) !(t ^ same));
  f_other_bad: assert property (@(posedge clk2) !(t ^ same));
  c_other: cover property (@(posedge clk2) t && !same);
endmodule
)sv";

TEST_F(PropertyCheckTests, EndPointReadsOfACheckerThatStayFree) {
  auto outcomes = check(kCheckerEndPointWithTwoClocks, SecResetSpec{});
  EXPECT_EQ(2u, outcomes.size());
  expectByName(outcomes, {{"top_u_pair_triggered", "in a model of several clocks"}});
  EXPECT_NE(std::string::npos, outcomes.at("top_u_f_took_bad")
                                   .detail.find("1 unsupported assumption(s) were not applied"))
      << outcomes.at("top_u_f_took_bad").detail;
  outcomes = check(kCheckerEndPointOnANextValue, SecResetSpec{});
  EXPECT_EQ(2u, outcomes.size());
  expectByName(outcomes,
               {{"top_u_pair_triggered", "in a property that is read one step late"}});
  // A property on a second clock is checked in the model of several clocks,
  // where the end point is a free input. One on the first clock keeps the
  // result that it has with the end point defined.
  outcomes = check(kCheckerEndPointBesideASecondClock, SecResetSpec{});
  EXPECT_EQ(4u, outcomes.size());
  expectByName(outcomes, {{"top_u_pair_triggered", "in a model of several clocks"}},
               {{"c_other", kCovered}});
  for (const char* name : {"f_other_bad", "c_other"}) {
    EXPECT_NE(std::string::npos,
              outcomes.at(name).detail.find("1 unsupported assumption(s) were not applied"))
        << outcomes.at(name).detail;
  }
}

// The action blocks of an assertion statement of a checker that assign
// constants to variables of the checker (IEEE 1800-2017, 16.14.1 and
// 17.7.1; 17.3 prints such a checker): the variable has the constant of the
// pass statements after a tick where the Boolean holds, the one of the fail
// statements after a tick where it does not, and keeps its value where the
// statements that run do not assign it. A two-state variable of a checker
// starts at 0 (6.8), one with an initial value at that value (17.2).
const char* kActionBlocksOfACheckerAssertion = R"sv(
checker single(logic [3:0] sig, event tick, output bit failure);
  f_one_bad: assert property (@tick $onehot0(sig)) failure = 1'b0; else failure = 1'b1;
endchecker
checker sticky(logic x, logic tick, output bit seen, output logic [2:0] code = 3'd5);
  default clocking at_tick @(posedge tick); endclocking
  f_x_bad: assert property (x) else begin seen <= 1'b1; $error("x is low"); end
  f_y_bad: assert property (!x) code = 3'd2; else code <= 3'd6;
endchecker
checker plain(logic x, event tick, output bit copy);
  always_ff @tick copy <= x;
endchecker
module top(input logic clk, input logic [3:0] v, input logic x);
  logic bad, scan = 1'b0, first = 1'b1, s, o;
  logic [2:0] c;
  single m(v, posedge clk, bad);
  sticky u(x, clk, s, c);
  plain p(x, posedge clk, o);
  always_ff @(posedge clk) begin scan <= bad; first <= 1'b0; end
  default clocking at_clk @(posedge clk); endclocking
  p_first:    assert property (first |-> !bad && !s && !o && c == 3'd5);
  p_next:     assert property (##1 !(bad ^ !$past($onehot0(v))));
  p_scan:     assert property (##2 !(scan ^ !$past($onehot0(v), 2)));
  p_keep:     assert property (s |=> s);
  p_set:      assert property (!x |=> s);
  p_code:     assert property (##1 c == ($past(x) ? 3'd6 : 3'd2));
  f_low_bad:  assert property (!bad);
  f_code_bad: assert property (c == 3'd5);
  c_back:     cover property (s ##1 !s);
  c_both:     cover property (bad ##1 !bad ##1 bad);
endmodule
)sv";

const char* kActionBlocksOnTheFallingEdge = R"sv(
checker watch(logic x, logic tick);
  bit low;
  f_x_bad:   assert property (@(negedge tick) x) low = 1'b0; else low = 1'b1;
  p_low:     assert property (@(negedge tick) ##1 !(low ^ !$past(x)));
  p_start:   assert property (@(negedge tick) low |-> $past(1'b1));
  f_low_bad: assert property (@(negedge tick) !low);
endchecker
module top(input logic clk, input logic x);
  watch u(x, clk);
endmodule
)sv";

// With a disable condition the action blocks are not run: the run says
// which variable keeps the value that the rest of the design gives it.
const char* kActionBlocksNotRun = R"sv(
checker held(logic x, rst, logic tick);
  bit low;
  f_x_bad: assert property (@(posedge tick) disable iff (rst) x) else low = 1'b1;
  f_low_bad: assert property (@(posedge tick) !low);
endchecker
module top(input logic clk, input logic x, rst);
  held u(x, rst, clk);
endmodule
)sv";

TEST_F(PropertyCheckTests, ActionBlocksOfACheckerAssertionAreRegisters) {
  for (const auto engine : {SecEngine::Pdr, SecEngine::KInduction}) {
    auto outcomes = check(kActionBlocksOfACheckerAssertion, SecResetSpec{}, engine);
    EXPECT_EQ(13u, outcomes.size());
    expectByName(outcomes, {}, {{"c_back", kUnreachable}, {"c_both", kCovered}});
    outcomes = check(kActionBlocksOnTheFallingEdge, SecResetSpec{}, engine);
    EXPECT_EQ(4u, outcomes.size());
    expectByName(outcomes, {});
  }
  const auto written = [&](const char* text) {
    PropertyCheckStrategy strategy(load(text), makeSvaPropertyTranslator(),
                                   Config::SolverType::KISSAT, SecEngine::Pdr, SecResetSpec{});
    std::set<std::string> names;
    for (const auto& property : strategy.run(32).properties) {
      names.insert(property.actionWrites.begin(), property.actionWrites.end());
    }
    return names;
  };
  EXPECT_TRUE(written(kActionBlocksOfACheckerAssertion).empty());
  EXPECT_EQ(std::set<std::string>{"low"}, written(kActionBlocksNotRun));
  // An assertion control task can stop the pass or the fail statements (IEEE
  // 1800-2017, 20.12): with one in the design, the action blocks are not run.
  std::string controlled = kActionBlocksOnTheFallingEdge;
  const std::string instance = "  watch u(x, clk);";
  ASSERT_NE(std::string::npos, controlled.find(instance));
  controlled.insert(controlled.find(instance),
                    "  always_ff @(posedge clk) if (x) $assertfailoff;\n");
  EXPECT_EQ(std::set<std::string>{"low"}, written(controlled.c_str()));
}

// An operand that a constant leaves out is not evaluated, so a function
// called there is not run (IEEE 1800-2017, 11.3.5, 11.4.7 and 11.4.11): an
// immediate assertion of the function is never reached from that statement.
// Where the statement calls the function elsewhere too, on the left side of
// the assignment or in the condition of an assertion of another function,
// nothing is said.
const char* kCallsThatAConstantLeavesOut = R"sv(
module top(input logic clk, a, b);
  parameter bit ON = 1'b0;
  logic q, r, s, t, e, u;
  logic [3:0] m;
  function automatic logic deep(input logic x); p_deep: assert (x); return x; endfunction
  function automatic logic outer(input logic x); return deep(x); endfunction
  function automatic logic seen(input logic x); c_seen: cover (x); return x; endfunction
  function automatic logic both(input logic x); w_both_bad: assert (x); return x; endfunction
  function automatic logic cond(input logic x); p_cond: assert (x); return x; endfunction
  function automatic logic [1:0] left(input logic [1:0] x);
    x_left: assert (x != 2'd3);
    return x;
  endfunction
  function automatic logic hidden(input logic x); x_hidden: assert (x); return x; endfunction
  function automatic logic through(input logic x);
    f_through_bad: assert (hidden(x));
    return x;
  endfunction
  always_ff @(posedge clk) begin
    u <= (ON && hidden(a)) | through(b);
    q <= ON && outer(a);
    r <= ON ? seen(a) : 1'b0;
    s <= (!ON || seen(b)) && a;
    t <= (ON && both(a)) | both(b);
    if (ON && cond(a)) e <= 1'b0;
    m[left({a, b})] <= ON && (left({b, a}) == 2'd1);
  end
endmodule
)sv";

TEST_F(PropertyCheckTests, CallsThatAConstantLeavesOut) {
  const auto outcomes = check(kCallsThatAConstantLeavesOut, SecResetSpec{});
  EXPECT_EQ(8u, outcomes.size());
  expectByName(outcomes,
               {{"x_left", "that no call of the statement around it reaches"},
                {"x_hidden", "that no call of the statement around it reaches"}},
               {{"c_seen", kUnreachable}, {"c_seen_1", kUnreachable}});
  for (const char* name : {"p_deep", "p_cond"}) {
    EXPECT_EQ(std::optional<bool>(true), outcomes.at(name).vacuous) << name;
  }
}

// The variable of a `for` loop can be declared before the loop (IEEE
// 1800-2017, 12.7.1). In an unnamed block no other process reaches it
// (6.21), so each turn is an assertion of its own with the value of the
// turn. A variable of a named block or of the module is not followed.
const char* kLoopVariableDeclaredBeforeTheLoop = R"sv(
module top(input logic clk, input logic [3:0] v);
  logic [3:0] w = 4'b0101;
  int shared;
  initial begin
    int i;
    for (i = 0; i < 4; i++) p_each: assert (w[i] == !i[0]);
    for (i = 3; i >= 2; i--) f_high: assert (w[i]);
  end
  always_comb begin
    int j;
    for (j = 1; j < 3; j += 1) f_free_bad: assert (v[j]);
    for (j = 0; j < 2; j++) p_any: assert (v[j] || !v[j]);
  end
  initial begin : named
    int i;
    for (i = 0; i < 2; i++) x_named: assert (v[i] || !v[i]);
  end
  initial for (shared = 0; shared < 2; shared++) x_shared: assert (v[shared] || !v[shared]);
endmodule
)sv";

TEST_F(PropertyCheckTests, LoopVariableDeclaredBeforeTheLoop) {
  const auto outcomes = check(kLoopVariableDeclaredBeforeTheLoop, SecResetSpec{});
  EXPECT_EQ(12u, outcomes.size());
  for (const auto& [name, outcome] : outcomes) {
    const bool refused = name.compare(0, 2, "x_") == 0;
    const bool fails = name == "f_high_3" || name.compare(0, 10, "f_free_bad") == 0;
    EXPECT_STREQ(refused ? "unsupported" : fails ? "failed" : "proved",
                 propertyStatusName(outcome.status))
        << name << ": " << outcome.detail;
    if (refused) {
      EXPECT_NE(std::string::npos, outcome.detail.find("which its block assigns after it"))
          << name << ": " << outcome.detail;
    }
  }
  for (const char* name : {"p_each_0", "p_each_3", "f_high_2", "f_high_3", "f_free_bad_1",
                           "f_free_bad_2", "p_any_0", "p_any_1", "x_named", "x_shared"}) {
    EXPECT_EQ(1u, outcomes.count(name)) << name;
  }
}

// A system task that writes a message on a match of a sequence is not run,
// also with an argument that calls a function of the design, when the
// function only computes a value, and so is the task that empties the
// buffers of the files (IEEE 1800-2017, 16.11 and 21.3.6). A function that
// writes a signal of the design or stops the run is not such an argument.
const char* kMessageArgumentsThatCallFunctions = R"sv(
module top(input logic clk, a, b);
  default clocking at_clk @(posedge clk); endclocking
  logic hit;
  logic seen = 1'b0;
  always_ff @(posedge clk) seen <= a;
  function automatic logic [1:0] twice(logic x);
    logic [1:0] r;
    r = {x, 1'b0};
    if (x) r = r + 2'd1;
    return r;
  endfunction
  function automatic logic deep(logic x);
    logic [1:0] t;
    t = twice(x);
    return t[0];
  endfunction
  function logic mark(logic x); hit = x; return x; endfunction
  function automatic logic stop(logic x); if (x) $finish; return x; endfunction
  p_twice: assert property ((a, $display("%d", twice(b))) |=> seen);
  f_deep_bad: assert property ((a, $display("%d", deep(b)), $fflush) |=> b);
  x_mark: assert property ((a, $display("%d", mark(b))) |=> seen);
  x_stop: assert property ((a, $display("%d", stop(b))) |=> seen);
endmodule
)sv";

TEST_F(PropertyCheckTests, MessageArgumentsThatCallFunctions) {
  const auto outcomes = check(kMessageArgumentsThatCallFunctions, SecResetSpec{});
  EXPECT_EQ(4u, outcomes.size());
  expectByName(outcomes,
               {{"x_mark", "other than a system task that only writes a message"},
                {"x_stop", "other than a system task that only writes a message"}});
}
