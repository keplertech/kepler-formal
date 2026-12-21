// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include <gtest/gtest.h>

#include <unistd.h>

#include <algorithm>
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
  l_vary:  assert property (a |-> s_eventually (q ##[1:2] q)); // a sequence of varying length
  m_until: assume property (a |-> q s_until !a);           // liveness assumption with a monitor
  l_q:     assert property (a |=> s_eventually q);         // true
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
  c_impl_range:  cover property (start ##[1:2] run |-> run);            // unsupported: a left side of two lengths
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
  // Not translated.
  x_div_var:    assert property ((a / b) <= a);                             // unsupported: b may be 0
  x_mul_wide:   assert property (({w, w, w, w, w, w, w, w, w} * 72'd3) != 72'd1); // unsupported: 72 bits
  x_pow_var:    assert property ((4'd2 ** sh) != 4'd3);                     // unsupported: the exponent varies
  x_pow_neg:    assert property ((a ** -1) != 4'd2);                        // unsupported: a negative exponent
  x_pow_wide:   assert property (({w, w, w, w, w, w, w, w, w} ** 2) != 72'd3); // unsupported: 72 bits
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
  // A read outside the vector is unknown: two reads of it may differ.
  y_var_part_bad:  assert property (a[sh +: 2] == a[sh +: 2]); // sh = 3 leaves the vector
  y_neg_base_bad:  assert property (a[s +: 1] == a[s +: 1]);   // a signed base may be negative
  y_base_wrap_bad: assert property (a[sh - 1 +: 1] == a[sh - 1 +: 1]); // sh = 0 wraps to a huge base
  // Not translated.
  n_far:       assert property ($past(a, 5000) == a);
  n_function:  assert property (($countbits(a, 1'b0) + $countones(a)) == 4);
  n_unknown:   assert property (a != 4'b1x00);
  n_wide:      assert property (!(|big));
  n_index:     assert property (a[5] || !a[5]);
  n_part:      assert property (a[6:5] == a[6:5]);
  n_pattern:   assert property ((a matches 4'd3 ? en : q) || !q || !en);
  n_form:      assert property (nibble_t'{a[3], a[2], a[1], a[0]} == a);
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
  u_local:      assert property (with_local(fire));
  u_seq_local:  assert property (fire |-> kept);
  u_recursive:  assert property (again(p));
  u_or:         assert property ((fire |=> p) or (fire |=> !p));
  u_intersect:  assert property ((fire ##2 p) intersect (fire ##1 p ##1 p) |-> p); // true now: the operator is supported
  u_throughout: assert property (fire |=> p throughout (p ##1 p));     // true now
  u_within:     assert property (fire |=> (p ##1 p) within (p ##1 p)); // true now
  u_iff:        assert property ((fire |=> p) iff (fire |=> p));
  u_implies:    assert property ((fire |=> p) implies (fire |=> p));
  u_follow:     assert property (fire #-# p);
  u_follow_n:   assert property (fire #=# p);
  u_first:      assert property (first_match(fire ##[1:2] p) |-> p);   // true now
  u_accept:     assert property (accept_on (rst) fire |=> p);          // true now: the abort operators are supported
  u_reject:     assert property (sync_reject_on (rst) fire |=> p);     // true now
  u_reject_live: assert property (reject_on (rst) fire |=> s_eventually !p);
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
  ab_reject_live:      assert property (reject_on (b) s_eventually q);                                 // unsupported
  ab_reject_open_bad:  assert property (a |-> reject_on (b) (##[1:$] q));                              // false: a b may come with the a
  ab_reject_seq:       assert property (a |-> reject_on (b) eventually [1:3] (a ##1 q));               // unsupported

  // Repetition without an upper bound, from the first step on. n is the
  // number of earlier steps with a.
  rp_goto:             assert property ((first ##0 a[->2:$]) |-> (n >= 2'd1));  // true
  rp_goto_bad:         assert property ((first ##0 a[->2:$]) |-> (n == 2'd1));  // false: the third a matches too
  rp_goto_exact:       assert property ((first ##0 a[->2]) |-> (n == 2'd1));    // true: the second a only
  rp_goto_a:           assert property ((first ##0 a[->2:$]) |-> a);            // true: a match ends on an a
  rp_nonconsec:        assert property ((first ##0 a[=2:$]) |-> (n >= 2'd1));   // true
  rp_nonconsec_bad:    assert property ((first ##0 a[=2:$]) |-> a);             // false: the match lasts after the second a
  rp_not:              assert property (not (first ##1 a[->1:$]));              // unsupported

  // until with a property or a sequence on its left: it is due in every
  // step before the right side holds, here while t is 2 to 5.
  un_prop:             assert property ((t == 3'd2) |-> ((nexttime (t != 3'd7)) until (t == 3'd6)));      // true
  un_prop_with_bad:    assert property ((t == 3'd2) |-> ((nexttime (t != 3'd7)) until_with (t == 3'd6))); // false: due when t is 6 too
  un_prop_bad:         assert property ((t == 3'd2) |-> ((nexttime (t != 3'd6)) until (t == 3'd6)));      // false
  un_seq:              assert property ((t == 3'd2) |-> ((1'b1 ##1 (t != 3'd7)) until (t == 3'd6)));      // true
  un_strong:           assert property ((t == 3'd2) |-> ((nexttime (t != 3'd7)) s_until (t == 3'd6)));    // true
  un_strong_bad:       assert property ((t == 3'd2) |-> ((nexttime 1'b1) s_until (a && b)));              // false: a && b need not come
  un_right:            assert property (a until (b ##1 q));                                               // unsupported

  // From some step on, for good.
  ps_done:             assert property (s_eventually always done);                  // true
  ps_after:            assert property ((t == 3'd1) |-> s_eventually always done);  // true
  ps_from:             assert property (s_eventually [2:$] always done);            // true
  ps_bad:              assert property (s_eventually always (t != 3'd0));           // false: t comes back to 0 for ever
  ps_q_bad:            assert property (s_eventually always q);                     // false: a may keep toggling
  ps_accept:           assert property (accept_on (t == 3'd4) s_eventually always (t == 3'd0)); // true
  ps_range:            assert property (s_eventually [1:3] always done);            // unsupported
  ps_assumed:          assume property (s_eventually always (a || !a));             // unsupported

  // The end point of a named sequence: 1 in the step where a match ends.
  tr_end:              assert property (s_pair.triggered |-> $past(a));     // true
  tr_end_bad:          assert property (s_pair.triggered |-> a);            // false
  tr_cover:            cover property (s_pair.triggered ##1 s_pair.triggered); // covered
  tr_clocked:          assert property (s_clocked.triggered |-> $past(a));  // true: the clock of the property, written again
  tr_falling:          assert property (s_falling.triggered |-> $past(a));  // true: it never ends at a rising edge
  tr_events:           assert property (s_events.triggered |-> $past(a));   // true: the declared reset never rises after the reset window
  tr_both:             assert property (s_both.triggered |-> b);            // true: a match of both ends on a b
  tr_var:              assert property (s_var.triggered |-> b);             // unsupported
  tr_disable:          assert property (disable iff (s_pair.triggered) a |-> a); // unsupported
  tr_assumed:          assume property (s_pair.triggered |-> s_eventually (a || !a)); // unsupported

  // A cover of an implication counts the attempts where both sides match.
  cv_impl:             cover property (a |-> q);                 // covered
  cv_next:             cover property (a |=> q);                 // covered
  cv_never:            cover property (a |=> !q);                // unreachable: q follows a
  cv_seq:              cover property (a ##1 a |-> q ##1 q);     // covered
  cv_range:            cover property ((a ##[1:2] b) |-> q);     // unsupported
  cv_prop:             cover property (a |-> (nexttime q));      // unsupported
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

  // The strong form of such a right side is not followed, in an `or` either,
  // and a long one needs few monitor bits.
  u_strong_open: assert property (launch |-> strong(##[1:$] run ##1 !run));
  u_or_strong:   assert property (launch |-> strong(##[1:$] (t == 3'd5)) or strong(##[1:$] (t == 3'd6)));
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
  f_live:       assert property (@(negedge clk) s_eventually q);    // liveness on this edge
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
    x_blocking: assert (tmp != a);
  end
  logic [3:0] up;
  always_ff @(posedge clk) begin
    up = a;
    up++;
    x_increment: assert (up != a);
  end
  logic [3:0] far;
  logic [3:0] kept;
  always_ff @(posedge clk) begin
    top.far = a;                                      // the same variable, named with its path
    kept <= far;
    x_path: assert (far == a);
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
      x_loop: assert (!(m[i] && !a[i]));
    end
    casez (a)
      4'b1???: x_casez: assert (a[3]);
      default: ;
    endcase
    x_outer: assert (m <= a) else begin               // true
      x_action: assert (1'b0);
    end
    if (a matches 4'd3) x_pattern: assert (a == 4'd3);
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
    x_past: assert (q == $past(a) || 1'b1);
  end
  // Blocks without one clock edge to run on.
  always @(a or q) begin
    x_list: assert (a == a);
  end
  always @(clk) begin
    x_level: assert (a == a);
  end
  always @(edge clk) begin
    x_edge: assert (a == a);
  end
  always @(posedge clk or posedge en) begin
    x_two: assert (a == a);
  end
  always begin
    @(posedge clk);
    x_bare: assert (a == a);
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
// w comes out of a module without contents.
module hollow(input logic a, output logic y);
endmodule
module top(input logic clk, input logic a, output logic q);
  logic w;
  hollow u_h(.a(a), .y(w));
  always_ff @(posedge clk) q <= a;
  a_copy: assert property (@(posedge clk) a |=> q);   // true
  a_open: assert property (@(posedge clk) w || !w);   // reads the hollow module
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
  // A left side with several matches for one start would need every one of
  // them to be followed, and the right side has to be a sequence.
  EXPECT_NE(std::string::npos,
            unsupportedReason("(implies (concat (0 0 (leaf 0)) (1 2 (leaf 0))) (leaf 1))", 2, true)
                .find("left side of fixed length"));
  EXPECT_NE(std::string::npos,
            unsupportedReason("(implies (leaf 0) (nexttime (leaf 1)))", 2, true)
                .find("sequence on the right"));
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

  EXPECT_NE(std::string::npos,
            unsupportedReason("(s_eventually (concat (0 0 (leaf 0)) (1 2 (leaf 1))))", 2)
                .find("Boolean operand"));
  EXPECT_NE(std::string::npos,
            unsupportedReason("(s_eventually (leaf 0))", 1, true).find("sequences only"));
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

  // Matches of more than one length would have to be told apart.
  for (const char* operand :
       {"(concat (0 0 (leaf 0)) (1 2 (leaf 1)))", "(repeat consecutive 1 2 (leaf 0))",
        "(repeat goto 1 1 (leaf 0))", "(concat x)"}) {
    EXPECT_NE(std::string::npos,
              unsupportedReason(std::string("(s_eventually ") + operand + ")", 2)
                  .find("fixed length"))
        << operand;
  }
  // The limit on a delay holds inside the operand too.
  EXPECT_NE(std::string::npos,
            unsupportedReason("(eventually 1 2 (concat (0 0 (leaf 0)) (5000 5000 (leaf 1))))", 2)
                .find("a delay longer than"));
  EXPECT_NE(std::string::npos,
            unsupportedReason("(eventually 1 2 (repeat consecutive 5000 5000 (leaf 0)))", 1)
                .find("a repetition count above"));
  EXPECT_NE(std::string::npos,
            unsupportedReason("(eventually 1 4000 (repeat consecutive 200 200 (leaf 0)))", 1)
                .find("a delay longer than"));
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

  const char* step = "(implies_next (leaf 0) (leaf 1))";
  const auto reason = [&](const std::string& op, const std::string& right) {
    return unsupportedReason("(" + op + " " + step + " " + right + ")", 2);
  };
  EXPECT_NE(std::string::npos, reason("or", step).find("disjunction of properties"));
  EXPECT_NE(std::string::npos, reason("property_implies", "(leaf 0)").find("Boolean left side"));
  EXPECT_NE(std::string::npos, reason("iff", "(leaf 0)").find("Boolean operands only"));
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
  // Plain `not` of a product that may wait for ever is left to its strong form.
  EXPECT_NE(std::string::npos,
            unsupportedReason("(not (intersect (concat (0 0 (leaf 0)) (1 $ (leaf 1))) "
                              "(repeat consecutive 1 $ (leaf 2))))",
                              3)
                .find("is supported as `not strong(...)`"));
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
  // A sequence on the left of until is supported; one on its right is not.
  EXPECT_EQ("", unsupportedReason("(implies (leaf 0) (s_until (concat (1 1 (leaf 1))) (leaf 0)))", 2));
  EXPECT_NE(std::string::npos,
            unsupportedReason("(implies (leaf 0) (s_until (leaf 0) (concat (1 1 (leaf 1)))))", 2)
                .find("Boolean right side"));
  // A choice of matches on the right is followed with or without an upper
  // bound on the length of the matches. The strong form needs the bound.
  EXPECT_EQ("", unsupportedReason(
                    "(implies (leaf 0) (concat (1 2 (leaf 1)) (1 1 (leaf 0))))", 2));
  EXPECT_EQ("", unsupportedReason(
                    "(implies (leaf 0) (concat (1 $ (leaf 1)) (1 1 (leaf 0))))", 2));
  EXPECT_NE(std::string::npos,
            unsupportedReason(
                "(implies (leaf 0) (strong (concat (1 $ (leaf 1)) (1 1 (leaf 0)))))", 2)
                .find("upper bound on their length"));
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
  // `or` of a strong and a weak sequence, where strength makes a difference:
  // a strong side that may wait for ever.
  const std::string strongStep = "(strong (concat (0 0 (leaf 0)) (1 1 (leaf 1))))";
  EXPECT_EQ("", unsupportedReason(
                    "(or " + strongStep + " (concat (0 0 (leaf 1)) (1 1 (leaf 0))))", 3));
  EXPECT_EQ("", unsupportedReason(
                    "(or " + strongStep + " (concat (0 0 (leaf 1)) (1 $ (leaf 0))))", 3));
  EXPECT_NE(std::string::npos,
            unsupportedReason("(or (strong (concat (0 0 (leaf 1)) (1 $ (leaf 0)))) "
                              "(concat (0 0 (leaf 0)) (1 1 (leaf 1))))",
                              3)
                .find("`or` of a strong and a weak sequence is supported when"));
  // The same through a nested `or`.
  EXPECT_NE(std::string::npos,
            unsupportedReason("(or (or (strong (concat (0 0 (leaf 1)) (1 $ (leaf 0)))) "
                              "(strong (concat (0 0 (leaf 1)) (1 $ (leaf 2))))) "
                              "(concat (0 0 (leaf 0)) (1 1 (leaf 1))))",
                              3)
                .find("`or` of a strong and a weak sequence is supported when"));
  EXPECT_NE(std::string::npos,
            unsupportedReason("(clock_iff (leaf 2) (or " + strongStep + " (concat (1 1 (leaf 0)))))",
                              3)
                .find("on a clock that does not stop"));
  // A repetition that may be empty is matched on the left.
  EXPECT_EQ("", unsupportedReason("(implies (repeat consecutive 0 2 (leaf 0)) (leaf 1))", 2));
  EXPECT_NE(std::string::npos,
            unsupportedReason("(not (implies_next (leaf 0) (leaf 1)))", 2).find("negation"));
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
      {"(not (repeat goto 1 $ (leaf 0)))", "without an upper bound"},
      {"(not (concat (0 0 (leaf 0)) (1 1 (repeat nonconsecutive 1 $ (leaf 1)))))",
       "without an upper bound"},
      {"(implies (repeat sideways 1 1 (leaf 0)) (leaf 1))", ": repeat kind"},
      {"(implies (throughout (concat (1 1 (leaf 0))) (leaf 1)) (leaf 0))", ": throughout"},
      {"(implies (leaf 0) (repeat consecutive 5000 5000 (leaf 1)))", "this repetition count"},
      {"(implies (repeat goto 1 1 (concat (1 1 (leaf 0)))) (leaf 1))", ": repeat kind"},
      // A strong choice of matches on the right needs matches of bounded
      // length.
      {"(implies (leaf 0) (strong (repeat goto 1 1 (leaf 1))))", "upper bound on their length"},
      {"(implies (leaf 0) (strong (repeat consecutive 1 $ (concat (0 0 (leaf 1)) (1 1 (leaf 0))))))",
       "upper bound on their length"},
      {"(implies (leaf 0) (strong (or (repeat goto 1 1 (leaf 1)) (concat (1 1 (leaf 0))))))",
       "upper bound on their length"},
      // A strong `or` of such sequences either.
      {"(implies (leaf 0) (or (strong (repeat goto 1 1 (leaf 1))) (strong (concat (1 1 (leaf 0))))))",
       "upper bound on their length"},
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
       "more than 16384 monitor bits"},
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
      {"(eventually 1 2 (concat (1 2 (leaf 0))))", "eventually is supported on a Boolean"},
      {"(implies (leaf 0) (concat (1 5000 (leaf 1))))", "delay longer"},
      // Abort operators.
      {"(accept_on (leaf 0))", ": accept_on"},
      {"(accept_on (concat (1 1 (leaf 0))) (leaf 1))", ": abort condition"},
      {"(reject_on (leaf 0) (s_eventually (leaf 1)))", "liveness part"},
      {"(reject_on (leaf 0) (implies (leaf 1) (s_until (leaf 1) (leaf 0))))", "liveness part"},
      {"(reject_on (leaf 0) (eventually 1 2 (concat (0 0 (leaf 1)) (1 1 (leaf 1)))))",
       "under `reject_on`"},
      // until, and s_eventually on always.
      {"(until (leaf 0) (concat (1 1 (leaf 1))))", "Boolean right side"},
      {"(s_eventually 1 3 (always (leaf 0)))", "bounded range"},
      {"(s_eventually (always (concat (1 1 (leaf 0)))))", "`always` of a Boolean"},
      {"(eventually 1 3 (always (leaf 0)))", "eventually is supported on a Boolean"},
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
  // The same for a left side with first_match inside intersect: on that
  // letter it ends too early to match.
  EXPECT_EQ("000000",
            violations("(implies (leaf 0) (reject_on (leaf 2) (implies (intersect (first_match "
                       "(concat (1 $ (leaf 1)))) (or (concat (1 1 (leaf 3))) (concat (1 1 (repeat "
                       "goto 2 2 (leaf 1)))))) (leaf 3))))",
                       {"100000", "000000", "001000", "000000"}));
  EXPECT_EQ("000", violations("(implies (leaf 2) (reject_on (leaf 4) (implies (intersect (concat "
                              "(0 0 (leaf 0)) (2 $ (leaf 0))) (first_match (repeat goto 1 $ "
                              "(leaf 1)))) (leaf 3))))",
                              {"100", "000", "100", "111", "010"}));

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
  x_whole: assert property (@(posedge clk) word == word);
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
  function automatic logic [3:0] to_signal(logic [3:0] x);
    logic [3:0] total = '0;
    for (logic [3:0] i = '0; i < x; i++) total += 4'd1;
    return total;
  endfunction
  function automatic logic [3:0] unset(logic [3:0] x);
    logic [3:0] work;
    if (x[0]) work = x;
    return work;
  endfunction
  function automatic logic [3:0] no_value(logic [3:0] x);
    if (x[0]) return x;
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
  function automatic logic [3:0] by_signal(logic [3:0] x, logic [1:0] at);
    logic [3:0] work = x;
    work[at] = 1'b1;
    return work;
  endfunction
  function automatic logic [3:0] wild(logic [3:0] x);
    casez (x)
      4'b1???: return 4'd1;
      default: return 4'd0;
    endcase
  endfunction
  function automatic logic [3:0] waits(logic [3:0] x);
    logic [3:0] work = x;
    while (work[0]) work = work >> 1;
    return work;
  endfunction
  function automatic logic [3:0] listed(logic [3:0] x);
    logic [3:0] parts [2];
    parts[0] = x;
    return parts[0];
  endfunction
  // The refusal comes from inside a branch and an assignment.
  function automatic logic [3:0] branch(logic [3:0] x);
    logic [3:0] work = x;
    if (x[0]) work = store[x[1:0]];
    return work;
  endfunction
  function automatic logic [3:0] two_conditions(logic [3:0] x);
    if (x[0] &&& x[1]) return 4'd0;
    return x;
  endfunction
  function automatic logic [3:0] whole(logic [3:0] x);
    other = store;
    return x;
  endfunction
  function automatic void note(logic [3:0] x);
  endfunction
  function automatic logic [3:0] calls(logic [3:0] x);
    note(x);
    return x;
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
  function automatic logic [3:0] leaks(logic [3:0] x);
    scratch = x;
    return x;
  endfunction
  function automatic logic [3:0] by_reference(const ref logic [3:0] x);
    return x;
  endfunction
  assign same = a;
  for (genvar g = 0; g < 4; g++) begin : fill
    assign store[g] = a;
  end
  good: assert property (@(posedge clk) (same ^ a) == 4'd0);
  x_loop: assert property (@(posedge clk) to_signal(a) == a);
  x_unset: assert property (@(posedge clk) unset(a) == a);
  x_value: assert property (@(posedge clk) no_value(a) == a);
  x_again: assert property (@(posedge clk) again(a) == a);
  x_indexed: assert property (@(posedge clk) indexed(b[1:0]) == a);
  x_static: assert property (@(posedge clk) seen(a) == a);
  x_place: assert property (@(posedge clk) by_signal(a, b[1:0]) != 4'd0);
  x_wild: assert property (@(posedge clk) wild(a) <= 4'd1);
  x_while: assert property (@(posedge clk) waits(a) == a);
  x_listed: assert property (@(posedge clk) listed(a) == a);
  x_branch: assert property (@(posedge clk) branch(a) == a);
  x_two: assert property (@(posedge clk) two_conditions(a) <= a);
  x_whole: assert property (@(posedge clk) whole(a) == a);
  x_calls: assert property (@(posedge clk) calls(a) == a);
  x_part: assert property (@(posedge clk) part_by_signal(a, b[1:0]) != 4'd0);
  x_past_end: assert property (@(posedge clk) past_end(a) != 4'd0);
  x_leaks: assert property (@(posedge clk) leaks(a) == a);
  x_reference: assert property (@(posedge clk) by_reference(held) == held);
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
  // End points of a sequence on another clock.
  p_matched_ok:  assert property (@(posedge clk_b) disable iff (rst) s_go.matched |-> ##2 b_q);
  p_matched_bad: assert property (@(posedge clk_b) disable iff (rst) s_go.matched |-> ##1 b_q);
  p_trig_ok:     assert property (@(posedge clk_b) disable iff (rst) s_go.triggered |-> ##2 b_q);
  // Operands on two clocks.
  p_and_ok:      assert property (@(posedge clk_a) disable iff (rst) a_q |-> (a_q and @(posedge clk_b) ##1 b_q));
  p_nexttime_ok: assert property (@(posedge clk_a) disable iff (rst) a_q |-> nexttime (@(posedge clk_b) ##1 b_q));
  // Of two clocks in a row the second counts.
  p_twice_ok: assert property (@(posedge clk_a) disable iff (rst) @(posedge clk_b) b_q2 == $past(b_q));
  c_cross:    cover property (@(posedge clk_a) go ##1 @(posedge clk_b) b_q);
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
const char* kClocksOfOtherForms = R"sv(
module top(input logic clk, input logic rst, input logic en, input logic d,
           input logic [1:0] v, output logic half, output logic q, output logic h);
  always_ff @(posedge clk) half <= rst ? 1'b0 : ~half;
  always_ff @(posedge clk) q <= rst ? 1'b0 : d;
  always_ff @(posedge half) h <= q;
  e_half_ok:   assert property (@(posedge half) 1'b1 |=> h == $past(q));
  e_half_bad:  assert property (@(posedge half) 1'b1 |=> h == q);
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
                  {"c_impl_range", kUnsupported},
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
  EXPECT_EQ(kUnsupported, free.at("m_release").status);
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
  expectStatuses(outcomes, {{"m_next", kUnsupported},
                            {"m_from", kUnsupported},
                            {"l_seq", kFailed},
                            {"l_vary", kUnsupported},
                            {"m_until", kUnsupported},
                            {"l_q", kProved}});
  // An assumed obligation that needs a monitor register is refused.
  for (const char* name : {"m_next", "m_from", "m_until"}) {
    EXPECT_NE(std::string::npos, outcomes.at(name).detail.find("liveness assumption"))
        << name;
  }
  // A sequence of one length is an operand; its failure is a loop without it.
  EXPECT_NE(std::string::npos, outcomes.at("l_seq").detail.find("Loop: cycle "));
  EXPECT_NE(std::string::npos, outcomes.at("l_vary").detail.find("fixed length"));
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
                            {"x_div_var", kUnsupported},
                            {"x_mul_wide", kUnsupported},
                            {"x_pow", kProved},
                            {"x_pow3", kProved},
                            {"x_pow_signed", kProved},
                            {"x_pow_bad", kFailed},
                            {"x_pow_var", kUnsupported},
                            {"x_pow_neg", kUnsupported},
                            {"x_pow_wide", kUnsupported},
                            {"x_index_wide_bad", kFailed}});
  const std::map<std::string, std::string> reasons = {
      {"x_div_var", "not a nonzero constant"},
      {"x_mul_wide", "wider than 64 bits"},
      {"x_pow_var", "power operator"},
      {"x_pow_neg", "power operator"},
      {"x_pow_wide", "a power wider than 64 bits"}};
  for (const auto& [name, reason] : reasons) {
    EXPECT_NE(std::string::npos, outcomes.at(name).detail.find(reason))
        << name << ": " << outcomes.at(name).detail;
  }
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
  EXPECT_EQ(32u, outcomes.size());
  expectProvedExcept(outcomes, {{"n_far", "number of ticks"},
                                {"n_function", "$countbits"},
                                {"n_unknown", "unknown bits"},
                                {"n_wide", "unsupported width"},
                                {"n_index", "index outside its vector"},
                                {"n_part", "part select outside its vector"},
                                {"n_pattern", "pattern"},
                                {"n_form", "expression form"},
                                {"n_bare_call", "without an argument"}},
                     {"y_gated_bad", "y_var_part_bad", "y_neg_base_bad",
                      "y_base_wrap_bad", "y_past_clock_bad", "y_own_clock_bad"});
}

TEST_F(PropertyCheckTests, ReadsOutsideAVector) {
  const auto outcomes = check(R"sv(
module top(input logic tick, input logic [2:0] j, input logic [31:0] k,
           input logic [3:0] a, input bit [3:0] b, input logic [0:3] u);
  default clocking cb @(posedge tick); endclocking
  o_range:         assume property (k < 4);
  o_kept:          assert property (a[k] == a[k[1:0]]);   // the assumption keeps k inside
  o_two_state:     assert property (j >= 4 |-> !b[j]);    // a bit vector reads 0 outside
  o_four_state_bad: assert property (j >= 4 |-> !a[j]);   // a logic vector reads anything
  o_part_edge:     assert property (j == 3 |-> (a[j +: 2] & 2'b01) == {1'b0, a[3]});
  o_part_up:       assert property (j == 1 |-> u[j +: 2] == u[1:2]);
  o_part_up_edge:  assert property (j == 3 |-> (u[j +: 2] & 2'b10) == {u[3], 1'b0});
  o_part_up_bad:   assert property (j == 3 |-> u[j +: 2] == {u[3], 1'b0});
endmodule
)sv",
                              SecResetSpec{});
  expectStatuses(outcomes, {{"o_range", kAssumed},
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
  expectProvedExcept(outcomes, {{"u_local", "local variables"},
                                {"u_seq_local", "local variables"},
                                {"u_recursive", "recursive property"},
                                {"u_or", "disjunction of properties"},
                                {"u_iff", "Boolean operands only"},
                                {"u_implies", "Boolean left side only"},
                                {"u_follow", "`followed_by`"},
                                {"u_follow_n", "`followed_by_next`"},
                                {"u_reject_live", "liveness part"}},
                     {"t_case_bad", "t_nonconsec_bad", "t_any_edge_bad", "t_or_events_bad",
                      "t_wide_clock_bad", "t_gated_bad", "t_iff_strong_bad"});
}

TEST_F(PropertyCheckTests, AbortsOpenRepetitionsUntilAndEndPoints) {
  const auto outcomes = check(kMoreForms, resetBy("rst", true, 1));
  const std::map<std::string, std::string> refused = {
      {"ab_reject_live", "`reject_on` on a property with a liveness part"},
      {"ab_reject_seq", "eventually on a sequence under `reject_on`"},
      {"rp_not", "`not` of a goto or nonconsecutive repetition without an upper bound"},
      {"un_right", "until is supported with a Boolean right side only"},
      {"ps_range", "`s_eventually` with a bounded range on `always`"},
      {"ps_assumed", "liveness assumption"},
      {"tr_var", "local variables"},
      {"tr_disable", "`triggered` outside the body of the property"},
      {"tr_assumed", "liveness assumption"},
      {"cv_range", "cover of an implication is supported with a left side of fixed length"},
      {"cv_prop", "cover of an implication is supported with a left side of fixed length"}};
  const std::map<std::string, PropertyStatus> covers = {{"tr_cover", kCovered},
                                                        {"cv_impl", kCovered},
                                                        {"cv_next", kCovered},
                                                        {"cv_never", kUnreachable},
                                                        {"cv_seq", kCovered}};
  EXPECT_EQ(52u, outcomes.size());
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
}

// The sequence operators that are followed by the length of a match: on both
// sides of an implication, under `not` and in a cover.
TEST_F(PropertyCheckTests, SequenceOperatorsOnBothSides) {
  const auto outcomes = check(kSequenceOperators, resetBy("rst", true, 1));
  const std::map<std::string, std::string> refused = {
      {"u_strong_open", "a consequent with a choice of matches is supported when its matches "
                        "have an upper bound on their length"},
      {"u_or_strong", "a consequent with a choice of matches is supported when its matches "
                      "have an upper bound on their length"},
      {"u_long", "is supported when at most 1024 monitor bits follow it"}};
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
      {"ck_past_gate", "a past value in the iff condition of a clocking event"},
      {"ck_past_off", "a past value in the iff condition of a clocking event"}};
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
                            {"p_trig_ok", kProved},     {"p_and_ok", kProved},
                            {"p_nexttime_ok", kProved}, {"p_twice_ok", kProved},
                            {"c_cross", kCovered}});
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
            outcomes.at("f_other_clock").detail.find("not on the global clock"));
  // The failure is in the cycle where q rises, read one step later.
  EXPECT_EQ(1u, outcomes.at("f_falling_bad").bound);
  expectStatuses(check(kFutureAssumption, resetBy("rst", true, 1)),
                 {{"m_steady", kAssumed}, {"a_ok", kProved}, {"a_bad", kFailed},
                  {"c_change", kUnreachable}});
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
                            {"f_live", kUnsupported}});
  EXPECT_NE(std::string::npos,
            outcomes.at("f_live").detail.find("liveness part is not supported on the falling"));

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

  // A latch is read by clock phase, which the values of a step do not keep.
  const char* const latches = "falling clock edge is not supported in a design with latches";
  expectProvedExcept(check(kLatchBesideARegister, SecResetSpec{}),
                     {{"l_fall", latches}, {"l_none", "a block without a clock is not supported"}});
  expectProvedExcept(check(kLatchAlone, SecResetSpec{}), {{"o_fall", latches}});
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
                            {"v_part", kProved}});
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
  // Proved, and the left side matches.
  for (const char* name : {"v_live", "v_wait_live", "v_gate_live"}) {
    EXPECT_EQ(std::optional<bool>(false), outcomes.at(name).vacuous) << name;
  }
  // Nothing to tell: not an implication, not proved, or not an assertion.
  for (const char* name : {"v_plain", "v_part", "v_bad", "m_near", "m_never"}) {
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
  const char* const reads = "an immediate assertion that reads `";
  expectProvedExcept(
      check(kImmediateRefused, resetBy("rst", true, 1)),
      {{"x_blocking", std::string(reads) + "tmp`, which its block assigns with a blocking "
                                           "assignment"},
       {"x_increment", std::string(reads) + "up`, which its block assigns with a blocking "
                                            "assignment"},
       {"x_path", std::string(reads) + "far`, which its block assigns with a blocking "
                                       "assignment"},
       {"x_before", std::string(reads) + "w`, which its block assigns after it"},
       {"x_nonblocking", std::string(reads) + "n`, which its block assigns with a "
                                              "nonblocking assignment"},
       {"x_loop", "an immediate assertion inside a loop"},
       {"x_casez", "an immediate assertion inside `casez`, `casex` or `case inside`"},
       {"x_action", "an immediate assertion inside the action block of another assertion"},
       {"x_pattern", "an immediate assertion under a condition with a pattern"},
       {"x_fork", "an immediate assertion inside a fork"},
       {"x_side", "an increment or decrement operator"},
       {"x_past", "a sampled value function in an immediate assertion"},
       {"x_list", "a block that runs on a list of signals without an edge"},
       {"x_level", "a block that runs on a list of signals without an edge"},
       {"x_edge", "a block that runs on both edges of a signal"},
       {"x_two", "a block whose clock cannot be told from its event control"},
       {"x_bare", "an always block without an event control"},
       {"x_delay", "a block whose event control is not a list of signals"}});
}

TEST_F(PropertyCheckTests, SignalsReadByPathAndElementsOfUnpackedValues) {
  expectProvedExcept(check(kPaths, resetBy("rst", true, 1)),
                     {{"x_whole", "an operand that is not a packed value"}},
                     {"bad_block", "bad_deep", "bad_element", "bad_member", "bad_same_name"});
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
      {{"x_loop", "a loop whose end depends on a signal"},
       {"x_unset", "function variable `work` read before it is set"},
       {"x_value", "function `no_value` can end without a value"},
       {"x_again", "a call to `again`"},
       {"x_indexed", "an element select on a value that is not packed"},
       {"x_static", "a static function variable with a start value"},
       {"x_place", "a write to an element that a signal chooses"},
       {"x_wild", "a case statement with wildcards in a function"},
       {"x_while", "a function statement that is not supported yet"},
       {"x_listed", "a function variable that is not a packed value"},
       {"x_branch", "an element select on a value that is not packed"},
       {"x_two", "a conditional statement with a pattern"},
       {"x_whole", "a function statement that is not supported yet"},
       {"x_calls", "a function statement that is not supported yet"},
       {"x_part", "a write to a part that a signal chooses"},
       {"x_past_end", "a part select outside its vector"},
       {"x_leaks", "a function that writes outside its own variables"},
       {"x_reference", "`by_reference` with an argument that is not an input"}});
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
