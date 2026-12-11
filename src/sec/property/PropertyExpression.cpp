// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "property/PropertyExpression.h"

#include "property/BoolExprOps.h"

#include <algorithm>
#include <cctype>
#include <optional>
#include <stdexcept>

namespace KEPLER_FORMAL::SEC {

namespace {

using namespace PropertyLogic;

const std::string kEmptyOp;

struct Range {
  size_t low = 0;
  size_t high = 0;
  bool unbounded = false;

  bool exact() const { return !unbounded && low == high; }
};

std::optional<size_t> parseCount(const PropertyTerm& term) {
  if (!term.isAtom || term.atom.empty()) {
    return std::nullopt;
  }
  size_t value = 0;
  for (const char character : term.atom) {
    if (!std::isdigit(static_cast<unsigned char>(character))) {
      return std::nullopt;
    }
    value = value * 10 + static_cast<size_t>(character - '0');
    if (value > 1'000'000) {
      return std::nullopt;
    }
  }
  return value;
}

// Reads the `low high` pair that precedes an operand; high may be `$`.
std::optional<Range> parseRange(const PropertyTerm& low, const PropertyTerm& high) {
  Range range;
  const auto lowValue = parseCount(low);
  if (!lowValue) {
    return std::nullopt;
  }
  range.low = *lowValue;
  if (high.isAtom && high.atom == "$") {
    range.unbounded = true;
    return range;
  }
  const auto highValue = parseCount(high);
  if (!highValue || *highValue < range.low) {
    return std::nullopt;
  }
  range.high = *highValue;
  return range;
}

// A monitor chain has one bit per delay step, so keep one property from
// silently allocating an unreasonable amount of state.
constexpr size_t kMaxDelay = 4096;

[[noreturn]] void malformed(const std::string& what) {
  throw std::invalid_argument("malformed property expression: " + what);
}

class Parser {
 public:
  explicit Parser(const std::string& text) : text_(text) {}

  PropertyTerm parseAll() {
    PropertyTerm term = parseTerm();
    skipSpace();
    if (position_ != text_.size()) {
      malformed("trailing text after the expression");
    }
    return term;
  }

 private:
  void skipSpace() {
    while (position_ < text_.size() &&
           std::isspace(static_cast<unsigned char>(text_[position_]))) {
      ++position_;
    }
  }

  PropertyTerm parseTerm() {
    skipSpace();
    if (position_ >= text_.size()) {
      malformed("unexpected end of text");
    }
    PropertyTerm term;
    if (text_[position_] == '(') {
      ++position_;
      for (;;) {
        skipSpace();
        if (position_ >= text_.size()) {
          malformed("missing closing parenthesis");
        }
        if (text_[position_] == ')') {
          ++position_;
          break;
        }
        term.items.push_back(parseTerm());
      }
      if (term.items.empty()) {
        malformed("empty list");
      }
      return term;
    }
    if (text_[position_] == ')') {
      malformed("unexpected closing parenthesis");
    }
    term.isAtom = true;
    while (position_ < text_.size() && text_[position_] != '(' &&
           text_[position_] != ')' &&
           !std::isspace(static_cast<unsigned char>(text_[position_]))) {
      term.atom += text_[position_++];
    }
    return term;
  }

  const std::string& text_;
  size_t position_ = 0;
};

bool isOp(const PropertyTerm& term, const char* name, size_t itemCount) {
  return !term.isAtom && term.items.size() == itemCount && term.op() == name;
}

// Whether the term holds a goto or nonconsecutive repetition without an
// upper bound.
bool hasOpenCount(const PropertyTerm& term) {
  if (isOp(term, "repeat", 5) && term.items[1].isAtom &&
      term.items[1].atom != "consecutive" && term.items[3].isAtom &&
      term.items[3].atom == "$") {
    return true;
  }
  return std::any_of(term.items.begin(), term.items.end(), hasOpenCount);
}

}  // namespace

const std::string& PropertyTerm::op() const {
  if (isAtom || items.empty() || !items.front().isAtom) {
    return kEmptyOp;
  }
  return items.front().atom;
}

PropertyTerm parsePropertyTerm(const std::string& text) {
  return Parser(text).parseAll();
}

PropertyCompiler::PropertyCompiler(std::vector<BoolExpr*> leaves,
                                   VarAllocator allocateVar)
    : leaves_(std::move(leaves)), allocateVar_(std::move(allocateVar)) {}

BoolExpr* PropertyCompiler::leaf(const PropertyTerm& term) const {
  const auto index = term.items.size() == 2 ? parseCount(term.items[1])
                                            : std::nullopt;
  if (!index || *index >= leaves_.size()) {
    malformed("leaf index out of range");
  }
  return leaves_[*index];
}

// A Boolean term has a value in the current step and needs no monitor state.
bool PropertyCompiler::isBoolean(const PropertyTerm& term) const {
  if (term.isAtom) {
    return false;
  }
  const auto& op = term.op();
  if (op == "leaf") {
    return true;
  }
  if (op == "not" || op == "weak" || op == "strong") {
    return term.items.size() == 2 && isBoolean(term.items[1]);
  }
  if (op == "and" || op == "or" || op == "implies" || op == "property_implies" ||
      op == "iff") {
    return term.items.size() == 3 && isBoolean(term.items[1]) &&
           isBoolean(term.items[2]);
  }
  if (op == "if") {
    if (term.items.size() != 3 && term.items.size() != 4) {
      return false;
    }
    for (size_t i = 1; i < term.items.size(); ++i) {
      if (!isBoolean(term.items[i])) {
        return false;
      }
    }
    return true;
  }
  if (op == "concat") {
    // A single element without delay is the element itself.
    if (term.items.size() != 2 || term.items[1].isAtom ||
        term.items[1].items.size() != 3) {
      return false;
    }
    const auto range = parseRange(term.items[1].items[0], term.items[1].items[1]);
    return range && range->exact() && range->low == 0 &&
           isBoolean(term.items[1].items[2]);
  }
  return false;
}

BoolExpr* PropertyCompiler::boolean(const PropertyTerm& term) const {
  const auto& op = term.op();
  if (op == "leaf") {
    return leaf(term);
  }
  if (op == "not") {
    return notExpr(boolean(term.items[1]));
  }
  if (op == "weak" || op == "strong") {
    return boolean(term.items[1]);
  }
  if (op == "and") {
    return andExpr(boolean(term.items[1]), boolean(term.items[2]));
  }
  if (op == "or") {
    return orExpr(boolean(term.items[1]), boolean(term.items[2]));
  }
  if (op == "implies" || op == "property_implies") {
    return orExpr(notExpr(boolean(term.items[1])), boolean(term.items[2]));
  }
  if (op == "iff") {
    return notExpr(BoolExpr::Xor(boolean(term.items[1]), boolean(term.items[2])));
  }
  if (op == "if") {
    BoolExpr* condition = boolean(term.items[1]);
    BoolExpr* result = orExpr(notExpr(condition), boolean(term.items[2]));
    if (term.items.size() == 4) {
      result = andExpr(result, orExpr(condition, boolean(term.items[3])));
    }
    return result;
  }
  // concat with one zero-delay element, as accepted by isBoolean.
  return boolean(term.items[1].items[2]);
}

// What a match needs in each of its steps, from the first to the last, for a
// sequence whose matches all have one length.
std::optional<std::vector<BoolExpr*>> PropertyCompiler::fixedSteps(
    const PropertyTerm& sequence) const {
  if (isBoolean(sequence)) {
    return std::vector<BoolExpr*>{boolean(sequence)};
  }
  if (isOp(sequence, "repeat", 5) && sequence.items[1].isAtom &&
      sequence.items[1].atom == "consecutive" && isBoolean(sequence.items[4])) {
    const auto range = parseRange(sequence.items[2], sequence.items[3]);
    if (range && range->exact() && range->low != 0) {
      if (range->low > kMaxDelay) {
        throw Unsupported{"a repetition count above " +
                          std::to_string(kMaxDelay) + " is not supported"};
      }
      return std::vector<BoolExpr*>(range->low, boolean(sequence.items[4]));
    }
    return std::nullopt;
  }
  if (sequence.op() != "concat") {
    return std::nullopt;
  }
  // An element begins its delay after the last step of the one before it.
  std::vector<BoolExpr*> steps{constTrue()};
  for (size_t i = 1; i < sequence.items.size(); ++i) {
    const auto& element = sequence.items[i];
    if (element.isAtom || element.items.size() != 3) {
      return std::nullopt;
    }
    const auto range = parseRange(element.items[0], element.items[1]);
    const auto inner = fixedSteps(element.items[2]);
    if (!range || !range->exact() || !inner) {
      return std::nullopt;
    }
    if (range->low > kMaxDelay) {
      throw Unsupported{"a delay longer than " + std::to_string(kMaxDelay) +
                        " cycles is not supported"};
    }
    const size_t first = steps.size() - 1 + range->low;
    steps.resize(first + inner->size(), constTrue());
    for (size_t step = 0; step < inner->size(); ++step) {
      steps[first + step] = andExpr(steps[first + step], (*inner)[step]);
    }
  }
  return steps;
}

// A monitor bit as an attempt reads it: the attempt lives through a step only
// when the guard holds in it.
BoolExpr* PropertyCompiler::state(size_t var) const {
  return andExpr(BoolExpr::Var(var), guard_);
}

// The value `signal` had one step earlier. Monitor bits start at zero, so
// nothing is seen before the first step.
BoolExpr* PropertyCompiler::delayOne(BoolExpr* signal) {
  if (signal == constFalse()) {
    return constFalse();
  }
  const size_t var = allocateVar_();
  monitor_.push_back({var, signal});
  return state(var);
}

BoolExpr* PropertyCompiler::delayExact(BoolExpr* signal, size_t steps) {
  if (steps > kMaxDelay) {
    throw Unsupported{"a delay longer than " + std::to_string(kMaxDelay) +
                      " cycles is not supported"};
  }
  for (size_t step = 0; step < steps; ++step) {
    signal = delayOne(signal);
  }
  return signal;
}

// 1 when `signal` was 1 between `low` and `high` steps ago (inclusive), or at
// least `low` steps ago when the window is unbounded.
BoolExpr* PropertyCompiler::delayWindow(BoolExpr* signal,
                                        size_t low,
                                        size_t high,
                                        bool unbounded) {
  BoolExpr* current = delayExact(signal, low);
  if (unbounded) {
    // seen: `current` was 1 in an earlier step.
    const size_t var = allocateVar_();
    BoolExpr* seen = state(var);
    BoolExpr* result = orExpr(current, seen);
    monitor_.push_back({var, result});
    return result;
  }
  if (high - low > kMaxDelay) {
    throw Unsupported{"a delay window wider than " + std::to_string(kMaxDelay) +
                      " cycles is not supported"};
  }
  BoolExpr* result = current;
  for (size_t step = low; step < high; ++step) {
    current = delayOne(current);
    result = orExpr(result, current);
  }
  return result;
}

// 1 in a step where an attempt of `sequence`, begun in a step where `start`
// was 1, matches. Attempts begun in different steps share the monitor bits:
// only the existence of a match matters to the caller.
BoolExpr* PropertyCompiler::matchSequence(const PropertyTerm& sequence,
                                          BoolExpr* start) {
  if (isBoolean(sequence)) {
    return andExpr(start, boolean(sequence));
  }
  const auto& op = sequence.op();
  if (op == "weak" || op == "strong") {
    if (sequence.items.size() != 2) {
      malformed(op);
    }
    return matchSequence(sequence.items[1], start);
  }
  if (op == "concat") {
    BoolExpr* current = start;
    for (size_t i = 1; i < sequence.items.size(); ++i) {
      const auto& element = sequence.items[i];
      if (element.isAtom || element.items.size() != 3) {
        malformed("concat element");
      }
      const auto range = parseRange(element.items[0], element.items[1]);
      if (!range) {
        malformed("concat delay");
      }
      current = delayWindow(current, range->low, range->high, range->unbounded);
      current = matchSequence(element.items[2], current);
    }
    return current;
  }
  if (op == "or") {
    if (sequence.items.size() != 3) {
      malformed("or");
    }
    return orExpr(matchSequence(sequence.items[1], start),
                  matchSequence(sequence.items[2], start));
  }
  if (op == "repeat") {
    if (sequence.items.size() != 5 || !sequence.items[1].isAtom) {
      malformed("repeat");
    }
    const auto range = parseRange(sequence.items[2], sequence.items[3]);
    if (!range) {
      malformed("repeat range");
    }
    const auto& kind = sequence.items[1].atom;
    const auto& operand = sequence.items[4];
    if (!isBoolean(operand)) {
      throw Unsupported{"repetition of a sequence that is not a Boolean "
                        "expression is not supported yet"};
    }
    if (range->low == 0) {
      throw Unsupported{"a repetition that admits an empty match is not "
                        "supported yet"};
    }
    if (range->low > kMaxDelay || (!range->unbounded && range->high > kMaxDelay)) {
      throw Unsupported{"a repetition count above " + std::to_string(kMaxDelay) +
                        " is not supported"};
    }
    BoolExpr* value = boolean(operand);
    if (kind == "consecutive") {
      // stage k: the operand held in k consecutive steps since the start.
      BoolExpr* stage = andExpr(start, value);
      BoolExpr* result = range->low == 1 ? stage : constFalse();
      const size_t last = range->unbounded ? range->low : range->high;
      for (size_t count = 2; count <= last; ++count) {
        stage = andExpr(delayOne(stage), value);
        if (count >= range->low) {
          result = orExpr(result, stage);
        }
      }
      if (range->unbounded) {
        // Once `low` repetitions matched, each further step extends the match.
        const size_t var = allocateVar_();
        BoolExpr* extended = orExpr(stage, andExpr(state(var), value));
        monitor_.push_back({var, extended});
        return extended;
      }
      return result;
    }
    if (kind == "goto" || kind == "nonconsecutive") {
      // Each stage waits for the next step where the operand holds. Without
      // an upper bound one more stage follows the count: it is never left,
      // so every further occurrence matches too.
      const size_t stages = range->unbounded ? range->low + 1 : range->high;
      BoolExpr* stageStart = start;
      BoolExpr* result = constFalse();
      for (size_t count = 1; count <= stages; ++count) {
        const bool open = range->unbounded && count == stages;
        const size_t var = allocateVar_();
        BoolExpr* waiting = orExpr(stageStart, state(var));
        monitor_.push_back(
            {var, open ? waiting : andExpr(waiting, notExpr(value))});
        BoolExpr* matched = andExpr(waiting, value);
        if (count >= range->low) {
          result = orExpr(result, matched);
        }
        if (count != stages) {
          stageStart = delayOne(matched);
        }
      }
      if (kind == "goto") {
        return result;
      }
      // A nonconsecutive match also lasts through the steps after the last
      // occurrence, for as long as the operand stays false.
      const size_t var = allocateVar_();
      BoolExpr* extended = orExpr(result, andExpr(state(var), notExpr(value)));
      monitor_.push_back({var, extended});
      return extended;
    }
    malformed("repeat kind");
  }
  if (op == "throughout") {
    if (sequence.items.size() != 3 || !isBoolean(sequence.items[1])) {
      malformed(op);
    }
    // The left side must hold in every step of the match: an attempt is
    // dropped in the first step where it does not.
    BoolExpr* outer = guard_;
    guard_ = andExpr(outer, boolean(sequence.items[1]));
    BoolExpr* match = matchSequence(sequence.items[2], andExpr(start, guard_));
    guard_ = outer;
    return match;
  }
  if (op == "intersect" || op == "within" || op == "first_match" ||
      op == "and") {
    throw Unsupported{"the sequence operator `" + op + "` is not supported yet"};
  }
  throw Unsupported{"`" + (op.empty() ? std::string("?") : op) +
                    "` is not supported as a sequence"};
}

// 1 in the first step that rules out every match that begins from `low` to
// `high` steps after `start`, for a sequence whose matches need `steps`. With
// one step, a Boolean, that is the last step of the window when the Boolean
// was false in every step of it. A disable must not hide a failure, so the
// report cannot wait for the step where the last match would end.
BoolExpr* PropertyCompiler::failWindow(BoolExpr* start,
                                       size_t low,
                                       size_t high,
                                       const std::vector<BoolExpr*>& steps) {
  const size_t length = steps.size() - 1;
  if (high + length > kMaxDelay) {
    throw Unsupported{"a delay longer than " + std::to_string(kMaxDelay) +
                      " cycles is not supported"};
  }
  // alive[age]: the match that began `age` steps ago is still possible after
  // this step. Every step begins one, and all attempts share these bits.
  std::vector<BoolExpr*> alive{steps[0]};
  for (size_t age = 1; age <= length; ++age) {
    alive.push_back(andExpr(delayOne(alive.back()), steps[age]));
  }
  BoolExpr* fail = constFalse();
  // owed: the attempt that began `offset` steps ago has seen no match, and
  // one is still possible.
  BoolExpr* owed = start;
  for (size_t offset = 0;; ++offset) {
    if (offset >= high) {
      // No further match of that attempt begins. With none of them under way
      // in this step, the attempt has failed.
      BoolExpr* possible = constFalse();
      for (size_t age = offset - high; age <= length && age + low <= offset;
           ++age) {
        possible = orExpr(possible, alive[age]);
      }
      fail = orExpr(fail, andExpr(owed, notExpr(possible)));
      if (offset == high + length) {
        return fail;
      }
      owed = andExpr(owed, possible);
    }
    if (offset >= low + length) {
      // A match that ends in this step settles the attempt.
      owed = andExpr(owed, notExpr(alive[length]));
    }
    owed = delayOne(owed);
  }
}

// 1 in a step where an attempt of the sequence, begun in a step where `start`
// was 1, can no longer match. Supported when no alternative has to be
// tracked: exact delays, and one final delay window. A trace of the model
// never ends, so a strong sequence asks more than a weak one only where it
// may wait for ever: that part is left as an obligation.
BoolExpr* PropertyCompiler::failSequence(const PropertyTerm& sequence,
                                         BoolExpr* start,
                                         bool strong) {
  if (isBoolean(sequence)) {
    return andExpr(start, notExpr(boolean(sequence)));
  }
  const auto& op = sequence.op();
  if (op == "weak" || op == "strong") {
    if (sequence.items.size() != 2) {
      malformed(op);
    }
    return failSequence(sequence.items[1], start, op == "strong");
  }
  if (strong) {
    requireFreeClock("a strong sequence");
  }

  BoolExpr* fail = constFalse();
  BoolExpr* current = start;
  // Consumes `count` consecutive steps in which `value` must hold.
  const auto requireSteps = [&](BoolExpr* value, size_t count) {
    for (size_t step = 0; step < count; ++step) {
      if (step != 0) {
        current = delayOne(current);
      }
      fail = orExpr(fail, andExpr(current, notExpr(value)));
      current = andExpr(current, value);
    }
  };
  const auto requireElement = [&](const PropertyTerm& element) {
    if (isBoolean(element)) {
      requireSteps(boolean(element), 1);
      return;
    }
    if (element.op() == "repeat" && element.items.size() == 5 &&
        element.items[1].isAtom && element.items[1].atom == "consecutive" &&
        isBoolean(element.items[4])) {
      const auto range = parseRange(element.items[2], element.items[3]);
      if (!range) {
        malformed("repeat range");
      }
      if (range->low == 0 || range->low > kMaxDelay) {
        throw Unsupported{"this repetition count is not supported in a "
                          "consequent"};
      }
      if (!range->exact()) {
        throw Unsupported{"a repetition range in a consequent needs alternative "
                          "tracking, which is not supported yet"};
      }
      requireSteps(boolean(element.items[4]), range->low);
      return;
    }
    throw Unsupported{"this sequence form is not supported in a consequent yet"};
  };

  if (op == "repeat") {
    requireElement(sequence);
    return fail;
  }
  if (op != "concat") {
    throw Unsupported{"`" + (op.empty() ? std::string("?") : op) +
                      "` is not supported in a consequent yet"};
  }
  for (size_t i = 1; i < sequence.items.size(); ++i) {
    const auto& element = sequence.items[i];
    if (element.isAtom || element.items.size() != 3) {
      malformed("concat element");
    }
    const auto range = parseRange(element.items[0], element.items[1]);
    if (!range) {
      malformed("concat delay");
    }
    const bool last = i + 1 == sequence.items.size();
    if (range->exact()) {
      current = delayExact(current, range->low);
      requireElement(element.items[2]);
      continue;
    }
    if (!last || !isBoolean(element.items[2])) {
      throw Unsupported{"a delay range inside a consequent needs alternative "
                        "tracking, which is not supported yet"};
    }
    BoolExpr* value = boolean(element.items[2]);
    if (range->unbounded) {
      // A sequence that may wait forever cannot be violated here.
      if (strong) {
        obligations_.push_back({delayExact(current, range->low), value});
      } else if (rejecting_) {
        throw Unsupported{"a delay without an upper bound under `reject_on` is "
                          "not supported yet"};
      }
      return fail;
    }
    // The attempt fails when its last allowed step passes and the operand was
    // false in every step of the window.
    return orExpr(fail,
                  failWindow(current, range->low, range->high, {value}));
  }
  return fail;
}

// 1 in a step where an attempt of `property`, begun in a step where `start`
// was 1, is found violated.
BoolExpr* PropertyCompiler::failProperty(const PropertyTerm& property,
                                         BoolExpr* start) {
  if (isBoolean(property)) {
    return andExpr(start, notExpr(boolean(property)));
  }
  const auto& op = property.op();
  const auto operandCount = property.items.size() - 1;
  const auto requireOperands = [&](size_t expected) {
    if (property.isAtom || operandCount != expected) {
      malformed(op);
    }
  };
  const auto requireBooleans = [&](const char* what) {
    for (size_t i = 1; i < property.items.size(); ++i) {
      if (!isBoolean(property.items[i])) {
        throw Unsupported{std::string(what) +
                          " is supported on Boolean operands only"};
      }
    }
  };

  if (op == "implies") {
    requireOperands(2);
    return failProperty(property.items[2],
                        matchSequence(property.items[1], start));
  }
  if (op == "implies_next") {
    requireOperands(2);
    return failProperty(property.items[2],
                        delayOne(matchSequence(property.items[1], start)));
  }
  if (op == "and") {
    requireOperands(2);
    return orExpr(failProperty(property.items[1], start),
                  failProperty(property.items[2], start));
  }
  if (op == "not") {
    requireOperands(1);
    // `not` of a sequence: the sequence must never match.
    const auto& operandOp = property.items[1].op();
    if (operandOp == "concat" || operandOp == "repeat") {
      // A sequence that is under way when its clock stops holds weakly, and
      // no match shows that.
      requireFreeClock("`not` of a sequence");
      if (hasOpenCount(property.items[1])) {
        throw Unsupported{"`not` of a goto or nonconsecutive repetition without "
                          "an upper bound is not supported yet"};
      }
      return matchSequence(property.items[1], start);
    }
    throw Unsupported{"negation of a property that is not a sequence is not "
                      "supported"};
  }
  if (op == "if") {
    if (property.items.size() != 3 && property.items.size() != 4) {
      malformed(op);
    }
    if (!isBoolean(property.items[1])) {
      malformed("if condition");
    }
    BoolExpr* condition = boolean(property.items[1]);
    BoolExpr* fail =
        failProperty(property.items[2], andExpr(start, condition));
    if (property.items.size() == 4) {
      fail = orExpr(fail, failProperty(property.items[3],
                                       andExpr(start, notExpr(condition))));
    }
    return fail;
  }
  // A clock without a gate never stops, so the strong form asks no more.
  if (op == "nexttime" || op == "s_nexttime") {
    if (op == "s_nexttime") {
      requireFreeClock("`s_nexttime`");
    }
    if (operandCount == 1) {
      return failProperty(property.items[1], delayOne(start));
    }
    requireOperands(3);
    const auto range = parseRange(property.items[1], property.items[2]);
    if (!range || !range->exact()) {
      throw Unsupported{"nexttime with a range is not supported"};
    }
    return failProperty(property.items[3], delayExact(start, range->low));
  }
  if (op == "always" || op == "s_always") {
    if (op == "s_always") {
      requireFreeClock("`s_always`");
    }
    if (operandCount != 1) {
      // Every step of the range starts an attempt of the operand.
      requireOperands(3);
      const auto range = parseRange(property.items[1], property.items[2]);
      if (!range) {
        malformed("always range");
      }
      return failProperty(property.items[3],
                          delayWindow(start, range->low, range->high,
                                      range->unbounded));
    }
    // The operand must hold from the start on: keep the attempt alive.
    const size_t var = allocateVar_();
    BoolExpr* active = orExpr(start, state(var));
    monitor_.push_back({var, active});
    return failProperty(property.items[1], active);
  }
  if (op == "until" || op == "until_with" || op == "s_until" ||
      op == "s_until_with") {
    requireOperands(2);
    const auto& left = property.items[1];
    if (!isBoolean(property.items[2])) {
      throw Unsupported{"until is supported with a Boolean right side only"};
    }
    BoolExpr* release = boolean(property.items[2]);
    const bool with = op == "until_with" || op == "s_until_with";
    const size_t var = allocateVar_();
    BoolExpr* active = orExpr(start, state(var));
    // The left side is due in every step before the right side holds, and in
    // that step too for the `_with` forms.
    BoolExpr* fail =
        failProperty(left, with ? active : andExpr(active, notExpr(release)));
    // Keep waiting while the right side has not come. A Boolean left side
    // that fails ends the attempt at once.
    BoolExpr* waiting = andExpr(active, notExpr(release));
    if (isBoolean(left)) {
      waiting = andExpr(waiting, boolean(left));
    }
    monitor_.push_back({var, waiting});
    if (op == "s_until" || op == "s_until_with") {
      // The strong forms also require the right side to come.
      obligations_.push_back({start, release});
    }
    return fail;
  }
  if (op == "or") {
    requireOperands(2);
    // With a Boolean on one side nothing has to be remembered: the other side
    // is due exactly when the Boolean is false.
    for (const size_t side : {size_t{1}, size_t{2}}) {
      if (isBoolean(property.items[side])) {
        return failProperty(
            property.items[3 - side],
            andExpr(start, notExpr(boolean(property.items[side]))));
      }
    }
    throw Unsupported{"a disjunction of properties is supported with a Boolean "
                      "operand only"};
  }
  if (op == "property_implies") {
    requireOperands(2);
    if (!isBoolean(property.items[1])) {
      throw Unsupported{"`implies` is supported with a Boolean left side only"};
    }
    return failProperty(property.items[2],
                        andExpr(start, boolean(property.items[1])));
  }
  if (op == "iff") {
    requireBooleans("`iff`");
  }
  if (op == "s_eventually" || op == "eventually") {
    const bool ranged = operandCount == 3;
    if (!ranged) {
      requireOperands(1);
    }
    const auto& operand = property.items.back();
    // `s_eventually always b`: from some step on b holds for good.
    const bool stays = op == "s_eventually" && isOp(operand, "always", 2) &&
                       isBoolean(operand.items[1]);
    const auto steps = stays ? std::nullopt : fixedSteps(operand);
    if (!stays && !steps) {
      throw Unsupported{
          op + (op == "s_eventually"
                    ? " is supported on a Boolean operand, a sequence of fixed "
                      "length or `always` of a Boolean only"
                    : " is supported on a Boolean operand or a sequence of "
                      "fixed length only")};
    }
    // Without a range the operand may come in any step from the start on.
    // The weak form always has a bounded range.
    const auto range = ranged
                           ? parseRange(property.items[1], property.items[2])
                           : std::optional<Range>(Range{0, 0, true});
    if (!range || (op == "eventually" && range->unbounded)) {
      malformed(op + " range");
    }
    if (stays && !range->unbounded) {
      throw Unsupported{"`s_eventually` with a bounded range on `always` is "
                        "not supported yet"};
    }
    // Steps from the first to the last step of a match.
    const size_t length = stays ? 0 : steps->size() - 1;
    // The strong form also asks for every tick it waits for.
    if (op == "s_eventually" &&
        (stays || !range->unbounded || range->low + length != 0)) {
      requireFreeClock("this form of `s_eventually`");
    }
    if (rejecting_ && length != 0) {
      throw Unsupported{op + " on a sequence under `reject_on` is not "
                             "supported yet"};
    }
    if (stays) {
      // No step meets it; what meets it is that the operand stays.
      obligations_.push_back({delayExact(start, range->low), constFalse(),
                              boolean(operand.items[1])});
      return constFalse();
    }
    if (!range->unbounded) {
      // This is the delay window of a consequent, `##[low:high] b`, with the
      // operand in the place of b.
      return failWindow(start, range->low, range->high, *steps);
    }
    // No finite trace violates it: the caller gets an obligation instead,
    // which begins `low` steps after the start. A match is seen in the step
    // where it ends, so the obligation is that many steps late.
    BoolExpr* value = matchSequence(operand, constTrue());
    BoolExpr* trigger = delayExact(start, range->low + length);
    obligations_.push_back({trigger, value});
    return constFalse();
  }
  if (op == "accept_on" || op == "sync_accept_on" || op == "reject_on" ||
      op == "sync_reject_on") {
    requireOperands(2);
    if (!isBoolean(property.items[1])) {
      malformed("abort condition");
    }
    BoolExpr* condition = boolean(property.items[1]);
    if (op == "sync_accept_on" || op == "sync_reject_on") {
      // Seen at the ticks of the property clock only.
      condition = andExpr(condition, tick_);
    } else {
      // Seen in every step, which the monitor of a gated clock does not do.
      requireFreeClock("`" + op + "`");
    }
    const bool reject = op == "reject_on" || op == "sync_reject_on";
    // In a step where the condition holds every attempt of the operand that
    // is under way ends: nothing started earlier is followed further, and
    // nothing starts or is reported in that step.
    BoolExpr* outer = guard_;
    const bool wasRejecting = rejecting_;
    const size_t firstBit = monitor_.size();
    const size_t firstObligation = obligations_.size();
    guard_ = andExpr(outer, notExpr(condition));
    rejecting_ = rejecting_ || reject;
    BoolExpr* fail = andExpr(
        failProperty(property.items[2], andExpr(start, notExpr(condition))),
        notExpr(condition));
    guard_ = outer;
    rejecting_ = wasRejecting;
    if (!reject) {
      // An accepted attempt owes nothing more.
      for (size_t i = firstObligation; i < obligations_.size(); ++i) {
        obligations_[i].target = orExpr(obligations_[i].target, condition);
      }
      return fail;
    }
    if (obligations_.size() != firstObligation) {
      throw Unsupported{"`" + op + "` on a property with a liveness part is "
                                   "not supported yet"};
    }
    // A rejected attempt fails when it is under way: begun in this step, or
    // with a monitor bit still set.
    BoolExpr* underWay = start;
    for (size_t i = firstBit; i < monitor_.size(); ++i) {
      underWay = orExpr(underWay, BoolExpr::Var(monitor_[i].var));
    }
    return orExpr(fail, andExpr(andExpr(condition, underWay), outer));
  }
  if (op == "concat" || op == "repeat" || op == "weak" || op == "strong") {
    return failSequence(property, start);
  }
  throw Unsupported{"the property operator `" +
                    (op.empty() ? std::string("?") : op) +
                    "` is not supported yet"};
}

// Clears what the last compilation left and reads the gate of the property
// clock, when the property has one: (clock_iff gate property).
const PropertyTerm& PropertyCompiler::begin(const PropertyTerm& property) {
  monitor_.clear();
  obligations_.clear();
  rejecting_ = false;
  const bool gated =
      isOp(property, "clock_iff", 3) && isBoolean(property.items[1]);
  tick_ = gated ? boolean(property.items[1]) : constTrue();
  guard_ = tick_;
  return gated ? property.items[2] : property;
}

// A strong operator also asks for every tick it waits for. A clock without a
// gate never stops, so that asks nothing; with a gate it is not checked yet.
void PropertyCompiler::requireFreeClock(const std::string& what) const {
  if (tick_ != constTrue()) {
    throw Unsupported{what + " is not supported under a clock with an iff "
                             "condition yet"};
  }
}

CompiledProperty PropertyCompiler::finish(BoolExpr* signal) {
  if (tick_ != constTrue()) {
    // Outside a tick nothing moves: nothing is reported, a monitor bit keeps
    // its value and a target does not count.
    signal = andExpr(signal, tick_);
    for (auto& bit : monitor_) {
      bit.next = orExpr(andExpr(tick_, bit.next),
                        andExpr(notExpr(tick_), BoolExpr::Var(bit.var)));
    }
    for (auto& obligation : obligations_) {
      obligation.target = andExpr(obligation.target, tick_);
    }
  }
  CompiledProperty result;
  result.signal = signal;
  result.monitor = std::move(monitor_);
  monitor_.clear();
  result.obligations = std::move(obligations_);
  obligations_.clear();
  return result;
}

CompiledProperty PropertyCompiler::compileViolation(const PropertyTerm& property) {
  try {
    const PropertyTerm& body = begin(property);
    return finish(failProperty(body, tick_));
  } catch (const Unsupported& unsupported) {
    CompiledProperty result;
    result.unsupportedReason = unsupported.reason;
    return result;
  } catch (const std::invalid_argument& error) {
    CompiledProperty result;
    result.unsupportedReason = error.what();
    return result;
  }
}

CompiledProperty PropertyCompiler::compileCover(const PropertyTerm& property) {
  try {
    const PropertyTerm& body = begin(property);
    // A cover counts matches of a sequence. An implication also holds when
    // its left side never matches, which a cover must not report as a hit.
    const std::function<bool(const PropertyTerm&)> isSequence =
        [&](const PropertyTerm& term) {
          const auto& op = term.op();
          if (op == "leaf" || op == "concat" || op == "repeat") {
            return true;
          }
          if (op == "weak" || op == "strong") {
            return term.items.size() == 2 && isSequence(term.items[1]);
          }
          if (op == "throughout") {
            return term.items.size() == 3 && isSequence(term.items[2]);
          }
          if (op == "and" || op == "or") {
            return term.items.size() == 3 && isSequence(term.items[1]) &&
                   isSequence(term.items[2]);
          }
          // Sequence operators that the matcher refuses by name.
          return op == "intersect" || op == "within" || op == "first_match";
        };
    if (body.op() == "implies" || body.op() == "implies_next") {
      // What counts is a success that is not vacuous: the left side matches
      // and the right side then matches. With one match per start at most on
      // the left, that is the two in a row.
      if (body.items.size() != 3 || !fixedSteps(body.items[1]) ||
          !isSequence(body.items[2])) {
        throw Unsupported{"cover of an implication is supported with a left "
                          "side of fixed length and a sequence on the right "
                          "only"};
      }
      BoolExpr* matched = matchSequence(body.items[1], tick_);
      return finish(matchSequence(
          body.items[2],
          body.op() == "implies_next" ? delayOne(matched) : matched));
    }
    if (!isSequence(body)) {
      throw Unsupported{"cover is supported on sequences only, not on `" +
                        body.op() + "`"};
    }
    return finish(matchSequence(body, tick_));
  } catch (const Unsupported& unsupported) {
    CompiledProperty result;
    result.unsupportedReason = unsupported.reason;
    return result;
  } catch (const std::invalid_argument& error) {
    CompiledProperty result;
    result.unsupportedReason = error.what();
    return result;
  }
}

}  // namespace KEPLER_FORMAL::SEC
