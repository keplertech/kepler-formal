// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "property/PropertyExpression.h"

#include "property/BoolExprOps.h"

#include <algorithm>
#include <cctype>
#include <limits>
#include <optional>
#include <set>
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

// A sequence that is followed by length gets one group of signals for each
// length its matches may have, so its matches are kept shorter.
constexpr size_t kMaxUnrolled = 128;

// The monitor bits that carry those signals from step to step, for one
// property: operators inside one another multiply them.
constexpr size_t kMaxHistory = 16384;

// A sequence on the right of an implication whose matches have no upper
// bound on their length is followed through the sets of places that its
// matches can be at. One such sequence gets this many places and this many
// sets at most, and one set this many Booleans that decide the next one.
constexpr size_t kMaxPlaces = 4096;
constexpr size_t kMaxSets = 1024;
constexpr size_t kMaxDeciding = 10;
const char* const kOpenConsequent =
    "a consequent whose matches have no upper bound on their length ";

// For a count that has no upper bound.
constexpr size_t kNoBound = std::numeric_limits<size_t>::max();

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

// Whether `first_match` is inside an operand of `intersect` or `within`. On
// the letter that satisfies every Boolean a match of `first_match` ends in
// its first step (IEEE 1800-2017, Annex F), and there that can leave no
// match of the operator although a trace could still give one: a weak
// sequence then fails, and its strong form need not.
bool hasFirstMatchInProduct(const PropertyTerm& term, bool inProduct = false) {
  if (term.isAtom) {
    return false;
  }
  const auto& op = term.op();
  if (inProduct && op == "first_match") {
    return true;
  }
  const bool product = inProduct || op == "intersect" || op == "within";
  return std::any_of(term.items.begin(), term.items.end(),
                     [&](const PropertyTerm& item) {
                       return hasFirstMatchInProduct(item, product);
                     });
}

// (clock ticks part) or (clock_gated ticks part): a part of a property on
// another clock than the part around it.
bool isClockNode(const PropertyTerm& term) {
  return isOp(term, "clock", 3) || isOp(term, "clock_gated", 3);
}

bool containsClock(const PropertyTerm& term) {
  return isClockNode(term) ||
         std::any_of(term.items.begin(), term.items.end(), containsClock);
}

// A repetition of a part on another clock repeats the part on that clock
// (IEEE 1800-2017, Annex F, rewrite rules for clocks: a clock applies to every
// operand of a repetition).
PropertyTerm repeatUnderClock(const PropertyTerm& repetition) {
  PropertyTerm node = repetition.items[4];
  PropertyTerm inner = repetition;
  inner.items[4] = node.items[2];
  node.items[2] = std::move(inner);
  return node;
}

PropertyTerm atom(const std::string& text) {
  PropertyTerm term;
  term.isAtom = true;
  term.atom = text;
  return term;
}

const char* const kOnlyConcatAcrossClocks =
    "only ##0 and ##1 join sequences of different clocks (IEEE 1800-2017, "
    "16.13.1)";

// Whether the term is written with sequence operators only.
bool isSequence(const PropertyTerm& term) {
  const auto& op = term.op();
  if (op == "leaf" || op == "concat" || op == "repeat") {
    return true;
  }
  if (op == "weak" || op == "strong" || op == "first_match") {
    return term.items.size() == 2 && isSequence(term.items[1]);
  }
  if (isClockNode(term)) {
    return isSequence(term.items[2]);
  }
  if (op == "throughout") {
    return term.items.size() == 3 && isSequence(term.items[2]);
  }
  if (op == "and" || op == "or" || op == "intersect" || op == "within") {
    return term.items.size() == 3 && isSequence(term.items[1]) &&
           isSequence(term.items[2]);
  }
  return false;
}

using Table = std::map<size_t, std::vector<BoolExpr*>>;

// `or` of two sequences by length: a match of either.
void addMatches(Table& into, const Table& from) {
  for (const auto& [length, steps] : from) {
    const auto [entry, added] = into.try_emplace(length, steps);
    for (size_t i = 0; !added && i < length; ++i) {
      entry->second[i] = orExpr(entry->second[i], steps[i]);
    }
  }
}

// `intersect` of two sequences by length: a match of both, on the same steps.
void keepShared(Table& into, const Table& other) {
  for (auto entry = into.begin(); entry != into.end();) {
    const auto match = other.find(entry->first);
    if (match == other.end()) {
      entry = into.erase(entry);
      continue;
    }
    for (size_t i = 0; i < entry->first; ++i) {
      entry->second[i] = andExpr(entry->second[i], match->second[i]);
    }
    ++entry;
  }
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

// delayOne and delayExact for a signal that marks attempts: while a strong
// operator waits for ticks, the bits that carry them are noted.
// A noted bit is read as it is between ticks too.
BoolExpr* PropertyCompiler::carryOne(BoolExpr* signal) {
  if (waiting_ == nullptr || signal == constFalse()) {
    return delayOne(signal);
  }
  const size_t var = allocateVar_();
  monitor_.push_back({var, signal});
  waiting_->push_back(BoolExpr::Var(var));
  return state(var);
}

BoolExpr* PropertyCompiler::carryExact(BoolExpr* signal, size_t steps) {
  if (steps > kMaxDelay) {
    throw Unsupported{"a delay longer than " + std::to_string(kMaxDelay) +
                      " cycles is not supported"};
  }
  for (size_t step = 0; step < steps; ++step) {
    signal = carryOne(signal);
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

// Whether the sequence has the empty match: a match of no step.
bool PropertyCompiler::admitsEmpty(const PropertyTerm& sequence) const {
  if (sequence.isAtom || isBoolean(sequence)) {
    return false;
  }
  const auto& op = sequence.op();
  const auto& items = sequence.items;
  if (op == "weak" || op == "strong" || op == "first_match") {
    return items.size() == 2 && admitsEmpty(items[1]);
  }
  if (isClockNode(sequence)) {
    return admitsEmpty(items[2]);
  }
  if (op == "throughout") {
    return items.size() == 3 && admitsEmpty(items[2]);
  }
  if (op == "or" || op == "and" || op == "intersect" || op == "within") {
    if (items.size() != 3) {
      return false;
    }
    const bool left = admitsEmpty(items[1]);
    const bool right = admitsEmpty(items[2]);
    return op == "or" ? left || right : left && right;
  }
  if (op == "repeat" && items.size() == 5 && items[1].isAtom) {
    const auto range = parseRange(items[2], items[3]);
    return range && (range->low == 0 || (items[1].atom == "consecutive" &&
                                         admitsEmpty(items[4])));
  }
  if (op != "concat" || items.size() == 1) {
    return false;
  }
  // Every element is empty, with no delay in front and `##1` in between.
  for (size_t i = 1; i < items.size(); ++i) {
    const auto& element = items[i];
    if (element.isAtom || element.items.size() != 3) {
      return false;
    }
    const auto range = parseRange(element.items[0], element.items[1]);
    if (!range || !admitsEmpty(element.items[2]) ||
        range->low > (i == 1 ? 0u : 1u) ||
        (i != 1 && !range->unbounded && range->high == 0)) {
      return false;
    }
  }
  return true;
}

// Steps of the longest match, for a sequence whose matches are of bounded
// length. An upper bound, and a value above kMaxUnrolled stands for any
// larger one. With `first` above 1 the sequence is a concatenation, counted
// from the step that ended its elements before `first`.
std::optional<size_t> PropertyCompiler::longestMatch(
    const PropertyTerm& sequence, size_t first) const {
  if (isBoolean(sequence)) {
    return 1;
  }
  const auto& op = sequence.op();
  const auto& items = sequence.items;
  if ((op == "weak" || op == "strong" || op == "first_match") &&
      items.size() == 2) {
    return longestMatch(items[1]);
  }
  if ((op == "throughout" || op == "within") && items.size() == 3) {
    return longestMatch(items[2]);
  }
  if ((op == "or" || op == "and" || op == "intersect") && items.size() == 3) {
    const auto left = longestMatch(items[1]);
    const auto right = longestMatch(items[2]);
    if (op == "intersect") {
      // A match of both sides is as long as a match of either.
      return left && right ? std::min(*left, *right) : left ? left : right;
    }
    return left && right ? std::optional<size_t>(std::max(*left, *right))
                         : std::nullopt;
  }
  if (op == "repeat" && items.size() == 5 && items[1].isAtom &&
      items[1].atom == "consecutive") {
    const auto range = parseRange(items[2], items[3]);
    const auto operand = longestMatch(items[4]);
    if (!range || range->unbounded || !operand) {
      return std::nullopt;
    }
    return std::min(range->high * *operand, kMaxUnrolled + 1);
  }
  if (op != "concat") {
    return std::nullopt;
  }
  size_t total = first == 1 ? 0 : 1;
  for (size_t i = first; i < items.size(); ++i) {
    const auto& element = items[i];
    if (element.isAtom || element.items.size() != 3) {
      return std::nullopt;
    }
    const auto range = parseRange(element.items[0], element.items[1]);
    const auto operand = longestMatch(element.items[2]);
    if (!range || range->unbounded || !operand) {
      return std::nullopt;
    }
    // `##d` leaves d - 1 steps between two elements, and d in front.
    const size_t gap = i == 1 || range->high == 0 ? range->high : range->high - 1;
    total = std::min(total + gap + *operand, kMaxUnrolled + 1);
  }
  return total;
}

// The longest match of a sequence that is about to be followed by length.
size_t PropertyCompiler::unrolledLength(const PropertyTerm& sequence,
                                        size_t first,
                                        const std::string& what) const {
  if (rejecting_) {
    // The signals of a length table are not the state of one attempt.
    throw Unsupported{what + " under `reject_on` is not supported yet"};
  }
  const auto longest = longestMatch(sequence, first);
  if (!longest) {
    throw Unsupported{what + " is supported when its matches have an upper "
                             "bound on their length"};
  }
  if (*longest > kMaxUnrolled) {
    throw Unsupported{what + " is supported for matches of at most " +
                      std::to_string(kMaxUnrolled) + " cycles"};
  }
  return *longest;
}

// The value `signal` had one step earlier, as delayOne gives it, but in one
// monitor bit however often it is asked: the signal is a fact about the last
// steps, the same for every attempt.
BoolExpr* PropertyCompiler::earlier(BoolExpr* signal) {
  // A constant 1 says that a step was there, which an attempt that counts
  // its steps knows.
  if (signal == constFalse() ||
      (signal == constTrue() && guard_ == constTrue())) {
    return signal;
  }
  const auto [entry, added] =
      history_.try_emplace(std::make_pair(signal, clock_), 0);
  if (added) {
    if (history_.size() > kMaxHistory) {
      throw Unsupported{"a property that needs more than " +
                        std::to_string(kMaxHistory) +
                        " monitor bits to follow sequences by the length of "
                        "their matches is not supported"};
    }
    entry->second = allocateVar_();
    monitor_.push_back({entry->second, signal});
  }
  return state(entry->second);
}

// left ##[low:high] right, for matches of `limit` steps at most. `##1` puts
// the right match after the left one, `##d` leaves d - 1 steps in between,
// and `##0` makes the last step of the left match the first of the right
// one, so that neither is empty.
PropertyCompiler::LengthTable PropertyCompiler::joined(const LengthTable& left,
                                                       size_t low,
                                                       size_t high,
                                                       const LengthTable& right,
                                                       size_t limit) {
  LengthTable result;
  for (const auto& [leftLength, leftSteps] : left) {
    // after[c - 1]: the left match, then c - leftLength steps of waiting.
    std::vector<BoolExpr*> after = leftSteps;
    for (size_t delay = low; delay <= high && leftLength + delay <= limit + 1;
         ++delay) {
      for (const auto& [rightLength, rightSteps] : right) {
        if (delay == 0 && (leftLength == 0 || rightLength == 0)) {
          continue;
        }
        const size_t length = leftLength + rightLength + delay - 1;
        if (length > limit) {
          break;
        }
        auto& steps = result[length];
        steps.resize(length, constFalse());
        for (size_t count = 1; count <= length; ++count) {
          while (after.size() < count) {
            after.push_back(after.empty() ? guard_ : earlier(after.back()));
          }
          BoolExpr* value = after[count - 1];
          if (count >= leftLength + delay) {
            value = andExpr(value, rightSteps[count - leftLength - delay]);
          }
          steps[count - 1] = orExpr(steps[count - 1], value);
        }
      }
    }
  }
  return result;
}

// operand[*low:high], for matches of `limit` steps at most.
PropertyCompiler::LengthTable PropertyCompiler::repeated(
    const LengthTable& operand, size_t low, size_t high, size_t limit) {
  // In a match of `limit` steps at most, all the repetitions but `limit` of
  // them are empty, so more of them add no match.
  if (operand.count(0) != 0) {
    low = std::min(low, limit);
  }
  high = std::min(high, std::max(low, limit));
  LengthTable result;
  LengthTable power{{0, {}}};
  for (size_t count = 0;; ++count) {
    if (count >= low) {
      addMatches(result, power);
    }
    if (count == high || power.empty()) {
      return result;
    }
    power = joined(power, 1, 1, operand, limit);
  }
}

// The elements of a concatenation from `first` on. In front of them stands
// the delay of the first element, as that many free steps, or the step that
// ended the elements before `first`.
PropertyCompiler::LengthTable PropertyCompiler::unrollConcat(
    const PropertyTerm& sequence, size_t first, size_t limit) {
  LengthTable result;
  if (first != 1) {
    result[1] = {guard_};
  }
  for (size_t i = first; i < sequence.items.size(); ++i) {
    const auto& element = sequence.items[i];
    if (element.isAtom || element.items.size() != 3) {
      malformed("concat element");
    }
    const auto range = parseRange(element.items[0], element.items[1]);
    if (!range) {
      malformed("concat delay");
    }
    const size_t high = range->unbounded ? kNoBound : range->high;
    const LengthTable operand = unroll(element.items[2], limit);
    result = i == 1 ? joined(repeated({{1, {guard_}}}, range->low, high, limit),
                             1, 1, operand, limit)
                    : joined(result, range->low, high, operand, limit);
  }
  return result;
}

// The length table of a sequence, for matches of `limit` steps at most. Each
// operator is what the standard defines it to be on the words that match.
PropertyCompiler::LengthTable PropertyCompiler::unroll(
    const PropertyTerm& sequence, size_t limit) {
  if (isBoolean(sequence)) {
    LengthTable result;
    if (limit != 0) {
      result[1] = {andExpr(boolean(sequence), guard_)};
    }
    return result;
  }
  const auto& op = sequence.op();
  const auto& items = sequence.items;
  if ((op == "weak" || op == "strong") && items.size() == 2) {
    return unroll(items[1], limit);
  }
  if (op == "concat") {
    return unrollConcat(sequence, 1, limit);
  }
  // 1[*0:$]: any number of free steps.
  const auto freeSteps = [&](size_t most) {
    return repeated({{1, {guard_}}}, 0, kNoBound, most);
  };
  if (op == "repeat") {
    if (items.size() != 5 || !items[1].isAtom) {
      malformed("repeat");
    }
    const auto range = parseRange(items[2], items[3]);
    if (!range) {
      malformed("repeat range");
    }
    if (range->low > kMaxDelay ||
        (!range->unbounded && range->high > kMaxDelay)) {
      throw Unsupported{"a repetition count above " + std::to_string(kMaxDelay) +
                        " is not supported"};
    }
    const size_t high = range->unbounded ? kNoBound : range->high;
    const auto& kind = items[1].atom;
    if (kind == "consecutive") {
      return repeated(unroll(items[4], limit), range->low, high, limit);
    }
    if ((kind != "goto" && kind != "nonconsecutive") || !isBoolean(items[4])) {
      malformed("repeat kind");
    }
    // b[->n] is (!b[*0:$] ##1 b)[*n], and b[=n] is b[->n] ##1 !b[*0:$].
    BoolExpr* value = boolean(items[4]);
    const LengthTable waits = repeated(
        {{1, {andExpr(notExpr(value), guard_)}}}, 0, kNoBound, limit);
    const LengthTable times = repeated(
        joined(waits, 1, 1, {{1, {andExpr(value, guard_)}}}, limit), range->low,
        high, limit);
    return kind == "goto" ? times : joined(times, 1, 1, waits, limit);
  }
  if (op == "throughout") {
    if (items.size() != 3 || !isBoolean(items[1])) {
      malformed(op);
    }
    BoolExpr* outer = guard_;
    BoolExpr* outerConditions = conditions_;
    guard_ = andExpr(outer, boolean(items[1]));
    conditions_ = andExpr(outerConditions, boolean(items[1]));
    LengthTable result = unroll(items[2], limit);
    guard_ = outer;
    conditions_ = outerConditions;
    return result;
  }
  if (op == "first_match" && items.size() == 2) {
    const LengthTable all = unroll(items[1], limit);
    if (all.count(0) != 0) {
      // The empty match comes before every other one.
      return {{0, {}}};
    }
    LengthTable result;
    // matched: the sequence matched on the steps so far, or on fewer.
    BoolExpr* matched = constFalse();
    const size_t longest = all.empty() ? 0 : all.rbegin()->first;
    for (size_t count = 1; count <= longest; ++count) {
      BoolExpr* before = earlier(matched);
      const auto exact = all.find(count);
      matched = exact == all.end() ? before
                                   : orExpr(before, exact->second.back());
      for (auto entry = all.lower_bound(count); entry != all.end(); ++entry) {
        auto& steps = result[entry->first];
        steps.resize(entry->first);
        steps[count - 1] =
            andExpr(entry->second[count - 1],
                    notExpr(entry->first == count ? before : matched));
      }
    }
    return result;
  }
  if (items.size() == 3 && op == "or") {
    LengthTable result = unroll(items[1], limit);
    addMatches(result, unroll(items[2], limit));
    return result;
  }
  if (items.size() == 3 && op == "intersect") {
    // The length of a match is one that both sides have.
    limit = std::min({limit, longestMatch(items[1]).value_or(limit),
                      longestMatch(items[2]).value_or(limit)});
    LengthTable result = unroll(items[1], limit);
    keepShared(result, unroll(items[2], limit));
    return result;
  }
  if (items.size() == 3 && op == "and") {
    // Both sides match from the same step, and the match ends with the later
    // of the two: (left ##1 1[*0:$]) intersect right, or the same with the
    // sides exchanged.
    const LengthTable left = unroll(items[1], limit);
    const LengthTable right = unroll(items[2], limit);
    LengthTable result = joined(left, 1, 1, freeSteps(limit), limit);
    keepShared(result, right);
    LengthTable other = joined(right, 1, 1, freeSteps(limit), limit);
    keepShared(other, left);
    addMatches(result, other);
    return result;
  }
  if (items.size() == 3 && op == "within") {
    // (1[*0:$] ##1 left ##1 1[*0:$]) intersect right.
    const LengthTable outer = unroll(items[2], limit);
    const size_t longest = outer.empty() ? 0 : outer.rbegin()->first;
    LengthTable result =
        joined(joined(freeSteps(longest), 1, 1, unroll(items[1], longest),
                      longest),
               1, 1, freeSteps(longest), longest);
    keepShared(result, outer);
    return result;
  }
  throw Unsupported{"`" + (op.empty() ? std::string("?") : op) +
                    "` is not supported as a sequence"};
}

// 1 in a step where an attempt of the sequence, begun in a step where
// `start` was 1, matches: the attempt that began c - 1 steps ago reads the
// table at c.
BoolExpr* PropertyCompiler::matchBounded(const PropertyTerm& sequence,
                                         BoolExpr* start) {
  const auto& op = sequence.op();
  if (sequence.items.size() != (op == "first_match" ? 2u : 3u)) {
    malformed(op);
  }
  const size_t limit =
      unrolledLength(sequence, 1, "the sequence operator `" + op + "`");
  BoolExpr* match = constFalse();
  BoolExpr* begun = start;
  size_t count = 1;
  for (const auto& [length, steps] : unroll(sequence, limit)) {
    if (length == 0) {
      continue;
    }
    for (; count < length; ++count) {
      begun = delayOne(begun);
    }
    match = orExpr(match, andExpr(begun, steps.back()));
  }
  return match;
}

// 1 in the first step where no match of the table is left for an attempt
// begun in a step where `start` was 1: every alternative of the attempt is
// followed. With no match at all, that is the step where it begins.
BoolExpr* PropertyCompiler::failBounded(const LengthTable& table,
                                        BoolExpr* start) {
  const size_t longest = table.empty() ? 0 : table.rbegin()->first;
  BoolExpr* fail = constFalse();
  // owed: the attempt has seen `count` steps and no match, and one was still
  // possible after the step before.
  BoolExpr* owed = start;
  for (size_t count = 1;; ++count) {
    BoolExpr* possible = constFalse();
    for (auto entry = table.lower_bound(count); entry != table.end(); ++entry) {
      possible = orExpr(possible, entry->second[count - 1]);
    }
    fail = orExpr(fail, andExpr(owed, notExpr(possible)));
    if (count >= longest) {
      return fail;
    }
    // A match that ends in this step settles the attempt.
    const auto match = table.find(count);
    if (match != table.end()) {
      possible = andExpr(possible, notExpr(match->second.back()));
    }
    owed = carryOne(andExpr(owed, possible));
  }
}

// A match of the sequence is a path between two states. An edge with a step
// reads one step of the trace, and that step must give every one of its
// Booleans the value the edge asks. An edge without a step reads nothing.
struct PropertyCompiler::Automaton {
  // A Boolean of the sequence, and whether its negation is asked.
  using Ask = std::pair<const PropertyTerm*, bool>;
  struct Step {
    size_t from = 0;
    size_t to = 0;
    std::vector<Ask> asks;
    // Whether a step of the trace takes the edge, and whether the letter that
    // satisfies every Boolean does (IEEE 1800-2017, Annex F). Both do, but at
    // `first_match`: on that letter a match ends in the first step that can
    // end one, so the letter has an edge of its own there.
    bool real = true;
    bool top = true;
  };
  // Whether a match that ends in a goal can still be completed from a state.
  // live: on the letter that satisfies every Boolean in every step from here
  // on, which is how a weak sequence, and the left side of an implication
  // under `reject_on`, read what is still to come (IEEE 1800-2017, Annex F).
  // useful: the same after some steps of the trace first.
  struct Completion {
    std::vector<bool> live;
    std::vector<bool> useful;
  };
  std::vector<Step> steps;
  // By state: the steps that leave it and those that enter it, and the
  // states that an edge without a step links it to, and from.
  std::vector<std::vector<size_t>> stepsFrom;
  std::vector<std::vector<size_t>> stepsInto;
  std::vector<std::vector<size_t>> skipsFrom;
  std::vector<std::vector<size_t>> skipsInto;

  [[noreturn]] static void tooLong() {
    throw Unsupported{"a sequence whose matches have no upper bound on their "
                      "length is supported up to " +
                      std::to_string(kMaxPlaces) + " states and " +
                      std::to_string(4 * kMaxPlaces) +
                      " edges of the automaton that reads it"};
  }
  size_t add() {
    if (stepsFrom.size() == kMaxPlaces) {
      tooLong();
    }
    for (auto* byState : {&stepsFrom, &stepsInto, &skipsFrom, &skipsInto}) {
      byState->emplace_back();
    }
    return stepsFrom.size() - 1;
  }
  void skip(size_t from, size_t to) {
    skipsFrom[from].push_back(to);
    skipsInto[to].push_back(from);
  }
  size_t step(size_t from, size_t to, std::vector<Ask> asks, bool real = true,
              bool top = true) {
    if (steps.size() == 4 * kMaxPlaces) {
      tooLong();
    }
    stepsFrom[from].push_back(steps.size());
    stepsInto[to].push_back(steps.size());
    steps.push_back({from, to, std::move(asks), real, top});
    return to;
  }
  // The states, with every state that they reach without a step, or with
  // `back` every state that reaches them so. In ascending order.
  std::vector<size_t> closure(std::vector<size_t> states, bool back = false) const {
    const auto& links = back ? skipsInto : skipsFrom;
    std::set<size_t> seen(states.begin(), states.end());
    while (!states.empty()) {
      const size_t state = states.back();
      states.pop_back();
      for (const size_t other : links[state]) {
        if (seen.insert(other).second) {
          states.push_back(other);
        }
      }
    }
    return {seen.begin(), seen.end()};
  }
  // By state: whether a path of edges, whatever they ask, leads from it to a
  // state that `result` marks: edges that a step of the trace takes, or with
  // `onTop` edges that the letter which satisfies every Boolean takes.
  std::vector<bool> reaching(std::vector<bool> result, bool onTop) const {
    std::vector<size_t> pending;
    for (size_t state = 0; state < result.size(); ++state) {
      if (result[state]) {
        pending.push_back(state);
      }
    }
    while (!pending.empty()) {
      const size_t state = pending.back();
      pending.pop_back();
      std::vector<size_t> before = skipsInto[state];
      for (const size_t index : stepsInto[state]) {
        if (onTop ? steps[index].top : steps[index].real) {
          before.push_back(steps[index].from);
        }
      }
      for (const size_t other : before) {
        if (!result[other]) {
          result[other] = true;
          pending.push_back(other);
        }
      }
    }
    return result;
  }
  Completion completing(size_t goal) const {
    std::vector<bool> marks(stepsFrom.size(), false);
    marks[goal] = true;
    std::vector<bool> live = reaching(std::move(marks), true);
    std::vector<bool> useful = reaching(live, false);
    return {std::move(live), std::move(useful)};
  }
};

// Adds the matches of the sequence to the automaton, from the state `from`
// on, and returns the state where they end. Every step of them must also
// satisfy `held`, the left sides of the enclosing `throughout`. Each operator
// is what the standard defines it to be on the words that match, as in
// `unroll`. With `first` above 1 the sequence is a concatenation, read from
// the step that ended its elements before `first`.
size_t PropertyCompiler::follow(Automaton& automaton,
                                const PropertyTerm& sequence,
                                size_t from,
                                const std::vector<const PropertyTerm*>& held,
                                size_t first) {
  // One step from `at`, to a new state: with the value of `asked`, or with
  // the other one when `negated`, or any step when nothing is asked.
  const auto step = [&](size_t at, const PropertyTerm* asked, bool negated) {
    std::vector<Automaton::Ask> asks;
    if (asked != nullptr) {
      asks.emplace_back(asked, negated);
    }
    for (const auto* condition : held) {
      asks.emplace_back(condition, false);
    }
    return automaton.step(at, automaton.add(), std::move(asks));
  };
  // operand[*low:high] from `at`, where `once` adds one match of the operand.
  const auto repeat = [&](size_t at, const Range& range, const auto& once) {
    if (range.low > kMaxDelay || (!range.unbounded && range.high > kMaxDelay)) {
      throw Unsupported{"a delay or a repetition count above " +
                        std::to_string(kMaxDelay) + " is not supported"};
    }
    for (size_t count = 0; count < range.low; ++count) {
      at = once(at);
    }
    const size_t end = automaton.add();
    automaton.skip(at, end);
    if (range.unbounded) {
      automaton.skip(once(end), end);
      return end;
    }
    for (size_t count = range.low; count < range.high; ++count) {
      at = once(at);
      automaton.skip(at, end);
    }
    return end;
  };
  const auto freeStep = [&](size_t at) { return step(at, nullptr, false); };

  if (isBoolean(sequence)) {
    return step(from, &sequence, false);
  }
  const auto& op = sequence.op();
  const auto& items = sequence.items;
  if ((op == "weak" || op == "strong") && items.size() == 2) {
    return follow(automaton, items[1], from, held);
  }
  if (op == "concat") {
    // A `##0` joins steps of this concatenation only.
    const size_t firstStep = automaton.steps.size();
    size_t end = first == 1 ? from : freeStep(from);
    for (size_t i = first; i < items.size(); ++i) {
      const auto& element = items[i];
      if (element.isAtom || element.items.size() != 3) {
        malformed("concat element");
      }
      const auto range = parseRange(element.items[0], element.items[1]);
      if (!range) {
        malformed("concat delay");
      }
      if (i == 1) {
        // In front of the first element `##d` is d free steps.
        end = follow(automaton, element.items[2], repeat(end, *range, freeStep),
                     held);
        continue;
      }
      const size_t operandStep = automaton.steps.size();
      const size_t begin = automaton.add();
      const size_t ended = follow(automaton, element.items[2], begin, held);
      if (range->unbounded || range->high != 0) {
        // `##d` leaves d - 1 free steps between the two.
        const Range gap{range->low == 0 ? 0 : range->low - 1,
                        range->unbounded ? 0 : range->high - 1,
                        range->unbounded};
        automaton.skip(repeat(end, gap, freeStep), begin);
      }
      if (range->low == 0) {
        // `##0`: the last step of a match of what is before is the first
        // step of a match of the element. An empty match has no such step.
        std::vector<Automaton::Step> joined;
        for (const size_t last : automaton.closure({end}, true)) {
          for (const size_t before : automaton.stepsInto[last]) {
            if (before < firstStep || before >= operandStep) {
              continue;
            }
            for (const size_t start : automaton.closure({begin})) {
              for (const size_t after : automaton.stepsFrom[start]) {
                Automaton::Step both = automaton.steps[before];
                both.to = automaton.steps[after].to;
                both.asks.insert(both.asks.end(),
                                 automaton.steps[after].asks.begin(),
                                 automaton.steps[after].asks.end());
                both.real = both.real && automaton.steps[after].real;
                both.top = both.top && automaton.steps[after].top;
                if (both.real || both.top) {
                  joined.push_back(std::move(both));
                }
              }
            }
          }
        }
        for (auto& both : joined) {
          automaton.step(both.from, both.to, std::move(both.asks), both.real,
                         both.top);
        }
      }
      end = ended;
    }
    return end;
  }
  if (op == "repeat") {
    if (items.size() != 5 || !items[1].isAtom) {
      malformed("repeat");
    }
    const auto range = parseRange(items[2], items[3]);
    if (!range) {
      malformed("repeat range");
    }
    const auto& kind = items[1].atom;
    const auto& operand = items[4];
    if (kind == "consecutive") {
      return repeat(from, *range, [&](size_t at) {
        return follow(automaton, operand, at, held);
      });
    }
    if ((kind != "goto" && kind != "nonconsecutive") || !isBoolean(operand)) {
      malformed("repeat kind");
    }
    // b[->n] is (!b[*0:$] ##1 b)[*n], and b[=n] is b[->n] ##1 !b[*0:$].
    const auto waits = [&](size_t at) {
      const size_t waiting = automaton.add();
      automaton.skip(at, waiting);
      automaton.skip(step(waiting, &operand, true), waiting);
      return waiting;
    };
    const size_t end = repeat(from, *range, [&](size_t at) {
      return step(waits(at), &operand, false);
    });
    return kind == "goto" ? end : waits(end);
  }
  if (op == "or" && items.size() == 3) {
    const size_t end = automaton.add();
    automaton.skip(follow(automaton, items[1], from, held), end);
    automaton.skip(follow(automaton, items[2], from, held), end);
    return end;
  }
  if (op == "throughout") {
    if (items.size() != 3 || !isBoolean(items[1])) {
      malformed(op);
    }
    std::vector<const PropertyTerm*> inner = held;
    inner.push_back(&items[1]);
    return follow(automaton, items[2], from, inner);
  }
  if ((op == "intersect" || op == "and" || op == "within") &&
      items.size() == 3) {
    return followBoth(automaton, sequence, from, held);
  }
  if (op == "first_match" && items.size() == 2) {
    return followFirst(automaton, items[1], from, held);
  }
  if (isSequence(sequence)) {
    throw Unsupported{"`" + op + "` in " + kOpenConsequent + "is not supported"};
  }
  throw Unsupported{"`" + (op.empty() ? std::string("?") : op) +
                    "` is not supported in a consequent yet"};
}

// `intersect`, `and` and `within`: two sequences that read the same steps.
// Each one gets an automaton of its own, and a state of their product is a
// pair of states, one of each: a step of the product is a step of both, with
// what both ask (the product construction of Rabin and Scott, 1959, which
// Boule and Zilic, ASP-DAC 2007, use for `intersect`). The pair ends a match
// when both sides end one in the same step. For `and` a side that has ended
// takes any steps until the other one ends, `(s1 ##1 1[*0:$]) intersect s2`
// or the same with the sides exchanged; for `within` the first sequence takes
// any steps in front of it and after it, `(1[*0:$] ##1 s1 ##1 1[*0:$])
// intersect s2` (IEEE 1800-2017, 16.9.5, 16.9.6 and 16.9.10). The pairs are
// made as they are reached from the pair of the two starts, and none from
// which a side cannot end a match.
size_t PropertyCompiler::followBoth(Automaton& automaton,
                                    const PropertyTerm& sequence,
                                    size_t from,
                                    const std::vector<const PropertyTerm*>& held) {
  const auto& op = sequence.op();
  // Any number of steps from `at`, each one any step that the left sides of
  // the enclosing `throughout` allow. Returns the state where they end.
  const auto anySteps = [&](Automaton& side, size_t at) {
    std::vector<Automaton::Ask> asks;
    for (const auto* condition : held) {
      asks.emplace_back(condition, false);
    }
    const size_t waiting = side.add();
    side.skip(at, waiting);
    side.skip(side.step(waiting, side.add(), std::move(asks)), waiting);
    return waiting;
  };
  // ends[i]: where a match of side i ends. done[i]: where side i is once it
  // has ended, which for `and` is also any step later.
  Automaton sides[2];
  size_t ends[2] = {0, 0};
  size_t done[2] = {0, 0};
  for (size_t i = 0; i < 2; ++i) {
    auto& side = sides[i];
    const size_t in = side.add();
    const auto& operand = sequence.items[i + 1];
    ends[i] = op == "within" && i == 0
                  ? anySteps(side, follow(side, operand, anySteps(side, in), held))
                  : follow(side, operand, in, held);
    done[i] = op == "and" ? anySteps(side, ends[i]) : ends[i];
  }
  const std::vector<bool> useful[2] = {sides[0].completing(done[0]).useful,
                                       sides[1].completing(done[1]).useful};
  const size_t end = automaton.add();
  std::map<std::pair<size_t, size_t>, size_t> pairs;
  std::vector<std::pair<size_t, size_t>> pending;
  const auto place = [&](size_t left, size_t right) {
    const auto [entry, added] = pairs.try_emplace({left, right}, 0);
    if (added) {
      entry->second = automaton.add();
      pending.emplace_back(left, right);
    }
    return entry->second;
  };
  automaton.skip(from, place(0, 0));
  while (!pending.empty()) {
    const auto [left, right] = pending.back();
    pending.pop_back();
    const size_t at = pairs.at({left, right});
    const std::vector<size_t> reached[2] = {sides[0].closure({left}),
                                            sides[1].closure({right})};
    const auto has = [&](size_t i, size_t state) {
      return std::binary_search(reached[i].begin(), reached[i].end(), state);
    };
    // One side ends a match in this step and the other one has by then.
    if ((has(0, ends[0]) && has(1, done[1])) ||
        (has(0, done[0]) && has(1, ends[1]))) {
      automaton.skip(at, end);
    }
    for (const size_t leftState : reached[0]) {
      for (const size_t leftStep : sides[0].stepsFrom[leftState]) {
        const auto& first = sides[0].steps[leftStep];
        if (!useful[0][first.to]) {
          continue;
        }
        for (const size_t rightState : reached[1]) {
          for (const size_t rightStep : sides[1].stepsFrom[rightState]) {
            const auto& second = sides[1].steps[rightStep];
            if (!useful[1][second.to]) {
              continue;
            }
            const bool real = first.real && second.real;
            const bool top = first.top && second.top;
            if (!real && !top) {
              continue;
            }
            std::vector<Automaton::Ask> asks = first.asks;
            asks.insert(asks.end(), second.asks.begin(), second.asks.end());
            automaton.step(at, place(first.to, second.to), std::move(asks), real,
                           top);
          }
        }
      }
    }
  }
  return end;
}

const PropertyTerm* PropertyCompiler::leafTerm(size_t index) {
  const auto [entry, added] = leafTerms_.try_emplace(index);
  if (added) {
    entry->second.items = {atom("leaf"), atom(std::to_string(index))};
  }
  return &entry->second;
}

// `first_match`: an entry follows the sets of places that the matches of its
// operand can be at, the subset construction of Rabin and Scott (1959) as in
// failUnbounded, and ends in the first step that ends a match, where its
// other places are dropped (IEEE 1800-2017, 16.9.8). A set is one state of
// the automaton. It has one step for each value of the leaves that decide
// where it leads, and one more for the letter that satisfies every Boolean
// (IEEE 1800-2017, Annex F): on it every step out of the set is taken, so a
// match ends there when one can, and that letter takes no other step.
// Entries in different steps are different paths of the automaton.
size_t PropertyCompiler::followFirst(Automaton& automaton,
                                     const PropertyTerm& operand,
                                     size_t from,
                                     const std::vector<const PropertyTerm*>& held) {
  Automaton inner;
  const size_t in = inner.add();
  const size_t out = follow(inner, operand, in, held);
  const auto done = inner.completing(out);
  // The states with what they reach without a step, those that `keep` marks.
  const auto reach = [&](std::vector<size_t> states,
                         const std::vector<bool>& keep) {
    states = inner.closure(std::move(states));
    states.erase(std::remove_if(states.begin(), states.end(),
                                [&](size_t state) { return !keep[state]; }),
                 states.end());
    return states;
  };
  // The leaves a Boolean reads.
  const auto addLeaves = [&](const auto& self, const PropertyTerm& term,
                             std::set<size_t>& into) -> void {
    if (term.op() == "leaf") {
      leaf(term);
      into.insert(*parseCount(term.items[1]));
      return;
    }
    for (const auto& item : term.items) {
      self(self, item, into);
    }
  };
  const size_t end = automaton.add();
  const std::vector<size_t> start = reach({in}, done.useful);
  if (std::binary_search(start.begin(), start.end(), out)) {
    // The empty match comes before every other one.
    automaton.skip(from, end);
    return end;
  }
  if (start.empty()) {
    return end;
  }
  std::map<std::vector<size_t>, size_t> setState;
  std::vector<std::vector<size_t>> sets;
  // The state of a set, or the end for a set that holds the end of a match.
  const auto place = [&](std::vector<size_t> set) {
    if (std::binary_search(set.begin(), set.end(), out)) {
      return end;
    }
    const auto [entry, added] = setState.try_emplace(set, 0);
    if (added) {
      if (sets.size() == kMaxSets) {
        throw Unsupported{"`first_match` followed through places is supported "
                          "up to " +
                          std::to_string(kMaxSets) + " sets of places"};
      }
      entry->second = automaton.add();
      sets.push_back(std::move(set));
    }
    return entry->second;
  };
  automaton.skip(from, place(start));
  for (size_t index = 0; index < sets.size(); ++index) {
    const std::vector<size_t> set = sets[index];
    const size_t at = setState.at(set);
    // The edges out of the set that a step of the trace takes, and those that
    // the letter which satisfies every Boolean takes.
    std::vector<size_t> leaving;
    std::vector<size_t> onTop;
    std::set<size_t> deciding;
    for (const size_t state : set) {
      for (const size_t taken : inner.stepsFrom[state]) {
        const auto& step = inner.steps[taken];
        if (step.top && done.live[step.to]) {
          onTop.push_back(taken);
        }
        if (!step.real || !done.useful[step.to]) {
          continue;
        }
        leaving.push_back(taken);
        for (const auto& ask : step.asks) {
          addLeaves(addLeaves, *ask.first, deciding);
        }
      }
    }
    if (deciding.size() > kMaxDeciding) {
      throw Unsupported{"`first_match` followed through places is supported "
                        "when at most " +
                        std::to_string(kMaxDeciding) +
                        " conditions decide one of its steps"};
    }
    // Where the steps `taken` lead, the states that `keep` marks.
    const auto into = [&](const std::vector<size_t>& taken,
                          const std::vector<bool>& keep) {
      std::vector<size_t> next;
      for (const size_t step : taken) {
        next.push_back(inner.steps[step].to);
      }
      return reach(std::move(next), keep);
    };
    // The edge of the letter that satisfies every Boolean: no step of the
    // trace takes it, and that letter takes no other one.
    if (const auto next = into(onTop, done.live); !next.empty()) {
      automaton.step(at, place(next), {}, false, true);
    }
    const std::vector<size_t> leafIndex(deciding.begin(), deciding.end());
    for (size_t letter = 0; letter < (size_t{1} << leafIndex.size()); ++letter) {
      // The step where the deciding leaves have the values of `letter`.
      BoolExpr* inStep = constTrue();
      std::vector<BoolExpr*> values(leaves_.size(), constFalse());
      std::vector<Automaton::Ask> asks;
      for (size_t i = 0; i < leafIndex.size(); ++i) {
        const bool value = (letter >> i) & 1;
        BoolExpr* signal = leaves_[leafIndex[i]];
        inStep = andExpr(inStep, value ? signal : notExpr(signal));
        values[leafIndex[i]] = value ? constTrue() : constFalse();
        asks.emplace_back(leafTerm(leafIndex[i]), !value);
      }
      if (inStep == constFalse()) {
        continue;
      }
      // With constants for leaves, a Boolean folds to its value in the step.
      std::vector<size_t> taken;
      leaves_.swap(values);
      for (const size_t step : leaving) {
        const auto& stepAsks = inner.steps[step].asks;
        if (std::all_of(stepAsks.begin(), stepAsks.end(), [&](const auto& ask) {
              return (boolean(*ask.first) == constTrue()) != ask.second;
            })) {
          taken.push_back(step);
        }
      }
      leaves_.swap(values);
      if (const auto next = into(taken, done.useful); !next.empty()) {
        automaton.step(at, place(next), std::move(asks), true, false);
      }
    }
  }
  return end;
}

// 1 in a step where an attempt of the sequence, begun in a step where `start`
// was 1, matches, for a sequence that is followed through places. The
// automaton of the sequence is read as it is (McNaughton and Yamada, 1960;
// Thompson, 1968): one monitor bit for each state that a step enters, set
// when some attempt is there and shared by every attempt there. Only whether
// some match ends counts here, so attempts need not be told apart. Under
// `reject_on` an attempt is under way when the letter that satisfies every
// Boolean, in every step from here on, completes a match (IEEE 1800-2017,
// Annex F): the bits of the other states are not counted there.
BoolExpr* PropertyCompiler::matchUnbounded(const PropertyTerm& sequence,
                                           BoolExpr* start) {
  Automaton automaton;
  const size_t in = automaton.add();
  const size_t out = follow(automaton, sequence, in, {});
  const auto& steps = automaton.steps;
  const auto done = automaton.completing(out);
  const size_t count = automaton.stepsFrom.size();
  // going[i]: a step of the trace leads from state i to one that a match can
  // be completed from. ahead[i]: the letter that satisfies every Boolean
  // does, and completes a match from there.
  std::vector<bool> going(count, false);
  std::vector<bool> ahead(count, false);
  for (const auto& step : steps) {
    going[step.from] = going[step.from] || (step.real && done.useful[step.to]);
    ahead[step.from] = ahead[step.from] || (step.top && done.live[step.to]);
  }
  // at[i]: an attempt is at state i in this step, before the step is read.
  std::vector<BoolExpr*> at(count, constFalse());
  for (const size_t place : automaton.closure({in})) {
    at[place] = orExpr(at[place], start);
  }
  // By state that a step enters: whether the step ends a match, and the bit
  // of the attempts there.
  std::vector<bool> ends(count, false);
  std::vector<bool> entered(count, false);
  std::vector<size_t> vars(count, kNoBound);
  for (const auto& step : steps) {
    const size_t target = step.to;
    if (!step.real || !done.useful[target] || entered[target]) {
      continue;
    }
    entered[target] = true;
    const std::vector<size_t> reached = automaton.closure({target});
    bool later = false;
    bool underWay = false;
    for (const size_t place : reached) {
      ends[target] = ends[target] || place == out;
      later = later || going[place];
      underWay = underWay || ahead[place];
    }
    if (!later && !(rejecting_ && underWay)) {
      continue;
    }
    vars[target] = allocateVar_();
    if (rejecting_ && !underWay) {
      notUnderWay_.insert(vars[target]);
    }
    BoolExpr* there = state(vars[target]);
    for (const size_t place : reached) {
      at[place] = orExpr(at[place], there);
    }
  }
  std::vector<BoolExpr*> next(count, constFalse());
  BoolExpr* match = constFalse();
  for (const auto& step : steps) {
    if (!step.real || !done.useful[step.to] || at[step.from] == constFalse()) {
      continue;
    }
    BoolExpr* taken = at[step.from];
    for (const auto& [asked, negated] : step.asks) {
      BoolExpr* value = boolean(*asked);
      taken = andExpr(taken, negated ? notExpr(value) : value);
    }
    next[step.to] = orExpr(next[step.to], taken);
    if (ends[step.to]) {
      match = orExpr(match, taken);
    }
  }
  for (size_t target = 0; target < count; ++target) {
    if (vars[target] != kNoBound) {
      monitor_.push_back({vars[target], next[target]});
    }
  }
  return match;
}

// 1 in the first step that leaves no match to an attempt of the sequence,
// begun in a step where `start` was 1. Null when the sequence has no match at
// all. For a sequence that is followed through places; `first` is as for
// unrollConcat. `matched`, when given, gets the steps where a match settles
// an attempt.
//
// A sequence is a regular expression over the Booleans of its steps, so an
// automaton reads it, one step of the trace per edge (McNaughton and Yamada,
// 1960; Thompson, 1968). The subset construction of Rabin and Scott (1959)
// makes it deterministic: an attempt is then at one place, the set of states
// that its matches can be in, and the first step that ends a match settles
// it: the failure automaton of Boule and Zilic, "Efficient Automata-Based
// Assertion-Checker Synthesis of SEREs for Hardware Emulation" (ASP-DAC
// 2007). A weak sequence is violated in the first step after which the
// letter that satisfies every Boolean, in every step from there on, completes
// no match (IEEE 1800-2017, Annex F): the attempt fails in the first step
// that leaves no such state in its set. A state that no match can be
// completed from, whatever the values to come, is left out. Each set is one
// monitor bit, shared by the attempts that are at it, which have the same
// future. The sets are made as they are reached; none is merged or reduced.
BoolExpr* PropertyCompiler::failUnbounded(const PropertyTerm& sequence,
                                          size_t first,
                                          BoolExpr* start,
                                          BoolExpr** matched) {
  Automaton automaton;
  const size_t in = automaton.add();
  const size_t out = follow(automaton, sequence, in, {}, first);
  const auto& steps = automaton.steps;
  const auto done = automaton.completing(out);
  // The states with what they reach without a step, the useful ones only.
  const auto reach = [&](std::vector<size_t> states) {
    states = automaton.closure(std::move(states));
    states.erase(std::remove_if(states.begin(), states.end(),
                                [&](size_t state) { return !done.useful[state]; }),
                 states.end());
    return states;
  };
  // The leaves a Boolean reads.
  const auto addLeaves = [&](const auto& self, const PropertyTerm& term,
                             std::set<size_t>& into) -> void {
    if (term.op() == "leaf") {
      leaf(term);
      into.insert(*parseCount(term.items[1]));
      return;
    }
    for (const auto& item : term.items) {
      self(self, item, into);
    }
  };

  // Where a step leads from a set: to another set, to a failure when no
  // state is left, or to a match, which ends the attempt.
  constexpr size_t kFailed = kNoBound;
  constexpr size_t kMatched = kNoBound - 1;
  std::vector<std::vector<size_t>> sets{reach({in})};
  if (sets[0].empty()) {
    return nullptr;
  }
  std::map<std::vector<size_t>, size_t> setIndex{{sets[0], 0}};
  std::vector<std::map<size_t, BoolExpr*>> moves;
  for (size_t index = 0; index < sets.size(); ++index) {
    std::vector<size_t> leaving;
    std::set<size_t> deciding;
    for (const size_t state : sets[index]) {
      for (const size_t taken : automaton.stepsFrom[state]) {
        if (!steps[taken].real || !done.useful[steps[taken].to]) {
          continue;
        }
        leaving.push_back(taken);
        for (const auto& [asked, negated] : steps[taken].asks) {
          addLeaves(addLeaves, *asked, deciding);
        }
      }
    }
    if (deciding.size() > kMaxDeciding) {
      throw Unsupported{kOpenConsequent +
                        std::string("is supported when at most ") +
                        std::to_string(kMaxDeciding) +
                        " conditions decide one of its steps"};
    }
    const std::vector<size_t> leafIndex(deciding.begin(), deciding.end());
    std::map<size_t, BoolExpr*> when;
    for (size_t letter = 0; letter < (size_t{1} << leafIndex.size()); ++letter) {
      // The step where the deciding leaves have the values of `letter`.
      BoolExpr* inStep = constTrue();
      std::vector<BoolExpr*> values(leaves_.size(), constFalse());
      for (size_t i = 0; i < leafIndex.size(); ++i) {
        const bool value = (letter >> i) & 1;
        BoolExpr* signal = leaves_[leafIndex[i]];
        inStep = andExpr(inStep, value ? signal : notExpr(signal));
        values[leafIndex[i]] = value ? constTrue() : constFalse();
      }
      if (inStep == constFalse()) {
        continue;
      }
      // With constants for leaves, a Boolean folds to its value in the step.
      std::vector<size_t> next;
      leaves_.swap(values);
      for (const size_t taken : leaving) {
        const auto& asks = steps[taken].asks;
        if (std::all_of(asks.begin(), asks.end(), [&](const auto& ask) {
              return (boolean(*ask.first) == constTrue()) != ask.second;
            })) {
          next.push_back(steps[taken].to);
        }
      }
      leaves_.swap(values);
      next = reach(std::move(next));
      size_t target = kFailed;
      if (std::binary_search(next.begin(), next.end(), out)) {
        target = kMatched;
      } else if (std::any_of(next.begin(), next.end(), [&](size_t state) {
                   return done.live[state];
                 })) {
        const auto [entry, added] = setIndex.try_emplace(next, sets.size());
        if (added) {
          if (sets.size() == kMaxSets) {
            throw Unsupported{kOpenConsequent +
                              std::string("is supported when at most ") +
                              std::to_string(kMaxSets) +
                              " monitor bits follow it"};
          }
          sets.push_back(next);
        }
        target = entry->second;
      }
      const auto [entry, added] = when.try_emplace(target, inStep);
      if (!added) {
        entry->second = orExpr(entry->second, inStep);
      }
    }
    moves.push_back(std::move(when));
  }

  // at[i]: an attempt is at set i in this step. The attempt that begins is
  // at the first set; the others are where the step before led them.
  std::vector<bool> entered(sets.size(), false);
  for (const auto& when : moves) {
    for (const auto& [target, condition] : when) {
      if (target < sets.size()) {
        entered[target] = true;
      }
    }
  }
  std::vector<size_t> vars(sets.size(), 0);
  std::vector<BoolExpr*> at(sets.size(), constFalse());
  for (size_t index = 0; index < sets.size(); ++index) {
    if (entered[index]) {
      vars[index] = allocateVar_();
      at[index] = state(vars[index]);
      if (waiting_ != nullptr) {
        // An attempt here waits for ticks, as with carryOne.
        waiting_->push_back(BoolExpr::Var(vars[index]));
      }
    }
  }
  at[0] = orExpr(start, at[0]);
  std::vector<BoolExpr*> next(sets.size(), constFalse());
  BoolExpr* fail = constFalse();
  for (size_t index = 0; index < sets.size(); ++index) {
    for (const auto& [target, condition] : moves[index]) {
      BoolExpr* taken = andExpr(at[index], condition);
      if (target == kFailed) {
        fail = orExpr(fail, taken);
      } else if (target != kMatched) {
        next[target] = orExpr(next[target], taken);
      } else if (matched != nullptr) {
        *matched = orExpr(*matched, taken);
      }
    }
  }
  for (size_t index = 0; index < sets.size(); ++index) {
    if (entered[index]) {
      monitor_.push_back({vars[index], next[index]});
    }
  }
  return fail;
}

// 1 in a step where an attempt of `sequence`, begun in a step where `start`
// was 1, matches. Attempts begun in different steps share the monitor bits:
// only the existence of a match matters to the caller.
BoolExpr* PropertyCompiler::matchSequence(const PropertyTerm& sequence,
                                          BoolExpr* start) {
  if (containsClock(sequence)) {
    return matchClocked(sequence, start);
  }
  start = here(start);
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
  // Under `reject_on` an attempt holds a bit while it is under way, and it is
  // under way only while a match can still come: the places say when.
  if (rejecting_) {
    return matchUnbounded(sequence, start);
  }
  if (op == "concat") {
    // ended: the elements so far matched, and this is their last step.
    // fresh: they match without a step, so the next one counts its delay from
    // the step where they began.
    BoolExpr* ended = constFalse();
    bool fresh = true;
    for (size_t i = 1; i < sequence.items.size(); ++i) {
      const auto& element = sequence.items[i];
      if (element.isAtom || element.items.size() != 3) {
        malformed("concat element");
      }
      const auto range = parseRange(element.items[0], element.items[1]);
      if (!range) {
        malformed("concat delay");
      }
      const bool skips = admitsEmpty(element.items[2]);
      BoolExpr* begin = constFalse();
      // skipped: the element matched without a step, so the match so far ends
      // in the step before the one where the element could begin.
      BoolExpr* skipped = constFalse();
      const auto from = [&](BoolExpr* token, size_t low, size_t high) {
        if (token == constFalse()) {
          return;
        }
        if (!skips) {
          begin = orExpr(begin,
                         delayWindow(token, low, high, range->unbounded));
          return;
        }
        BoolExpr* before = constFalse();
        if (range->unbounded || high != 0) {
          before = delayWindow(token, low == 0 ? 0 : low - 1,
                               range->unbounded ? 0 : high - 1,
                               range->unbounded);
          skipped = orExpr(skipped, before);
        }
        begin = orExpr(begin, orExpr(low == 0 ? token : constFalse(),
                                     delayOne(before)));
      };
      if (i != 1) {
        from(ended, range->low, range->high);
      }
      // After an empty match of the elements so far, `##d` is a delay of
      // d - 1 steps. In front of the first element it is one of d steps.
      bool stillFresh = false;
      if (fresh && i == 1) {
        from(start, range->low, range->high);
        stillFresh = skips && range->low == 0;
      } else if (fresh && (range->unbounded || range->high != 0)) {
        from(start, range->low == 0 ? 0 : range->low - 1, range->high - 1);
        stillFresh = skips && range->low <= 1;
      }
      ended = orExpr(matchSequence(element.items[2], begin), skipped);
      fresh = stillFresh;
    }
    return ended;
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
    if (range->low > kMaxDelay || (!range->unbounded && range->high > kMaxDelay)) {
      throw Unsupported{"a repetition count above " + std::to_string(kMaxDelay) +
                        " is not supported"};
    }
    // What is matched here has a step. The empty match, of no repetition or
    // of empty ones, is for the caller to count: see admitsEmpty.
    if (kind == "consecutive") {
      if (!range->unbounded && range->high == 0) {
        return constFalse();
      }
      const size_t low =
          std::max<size_t>(admitsEmpty(operand) ? 0 : range->low, 1);
      // stage k: k matches of the operand in a row since the start.
      BoolExpr* stage = matchSequence(operand, start);
      BoolExpr* result = low == 1 ? stage : constFalse();
      const size_t last = range->unbounded ? low : range->high;
      for (size_t count = 2; count <= last; ++count) {
        stage = matchSequence(operand, delayOne(stage));
        if (count >= low) {
          result = orExpr(result, stage);
        }
      }
      if (range->unbounded) {
        // Once `low` repetitions matched, each further one extends the match.
        const size_t var = allocateVar_();
        BoolExpr* extended = orExpr(stage, matchSequence(operand, state(var)));
        monitor_.push_back({var, extended});
        return extended;
      }
      return result;
    }
    if (!isBoolean(operand)) {
      malformed("repeat kind");
    }
    BoolExpr* value = boolean(operand);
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
      // occurrence, for as long as the operand stays false. With no
      // occurrence asked, those steps begin with the attempt.
      const size_t var = allocateVar_();
      BoolExpr* lasting = range->low == 0 ? orExpr(start, state(var)) : state(var);
      BoolExpr* extended = orExpr(result, andExpr(lasting, notExpr(value)));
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
    BoolExpr* outerConditions = conditions_;
    guard_ = andExpr(outer, boolean(sequence.items[1]));
    conditions_ = andExpr(outerConditions, boolean(sequence.items[1]));
    BoolExpr* match = matchSequence(sequence.items[2], andExpr(start, guard_));
    guard_ = outer;
    conditions_ = outerConditions;
    return match;
  }
  if (op == "intersect" || op == "within" || op == "first_match" ||
      op == "and") {
    if (sequence.items.size() != (op == "first_match" ? 2u : 3u)) {
      malformed(op);
    }
    // Through places when the length tables cannot follow it: without an
    // upper bound on the length of its matches or above the limit of the
    // tables.
    const auto longest = longestMatch(sequence);
    if (!longest || *longest > kMaxUnrolled) {
      return matchUnbounded(sequence, start);
    }
    return matchBounded(sequence, start);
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
    owed = carryOne(owed);
  }
}

// 1 in a step where an attempt of the sequence, begun in a step where `start`
// was 1, can no longer match. Exact delays and one final delay window are
// followed step by step. From the first element that gives the attempt
// alternatives, the sequence is followed by the length of its matches. A
// trace of the model never ends, so a strong sequence asks more than a weak
// one only where it may wait for ever: that part is left as an obligation.
BoolExpr* PropertyCompiler::failSequence(const PropertyTerm& sequence,
                                         BoolExpr* start,
                                         bool strong) {
  if (containsClock(sequence)) {
    return failClocked(sequence, start, strong, nullptr);
  }
  start = here(start);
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
  if (strong && mayStop() && waiting_ == nullptr) {
    // Strong under a clock that may stop: the weak monitor, whose bits
    // carry the attempts that have no match yet, and a tick while one does.
    std::vector<BoolExpr*> carried;
    auto* outer = beginWait(carried);
    BoolExpr* fail = failSequence(sequence, start, true);
    endWait(carried, outer);
    return fail;
  }

  BoolExpr* fail = constFalse();
  BoolExpr* current = start;
  // Consumes `count` consecutive steps in which `value` must hold.
  const auto requireSteps = [&](BoolExpr* value, size_t count) {
    for (size_t step = 0; step < count; ++step) {
      if (step != 0) {
        current = carryOne(current);
      }
      fail = orExpr(fail, andExpr(current, notExpr(value)));
      current = andExpr(current, value);
    }
  };
  // An element that asks one value in a fixed number of steps: the value and
  // the number. Any other element gives the attempt alternatives.
  const auto fixedCount = [&](const PropertyTerm& element)
      -> std::optional<std::pair<BoolExpr*, size_t>> {
    if (isBoolean(element)) {
      return std::pair{boolean(element), size_t{1}};
    }
    if (element.op() == "repeat" && element.items.size() == 5 &&
        element.items[1].isAtom && element.items[1].atom == "consecutive" &&
        isBoolean(element.items[4])) {
      const auto range = parseRange(element.items[2], element.items[3]);
      if (!range) {
        malformed("repeat range");
      }
      if (range->exact() && range->low > kMaxDelay) {
        throw Unsupported{"this repetition count is not supported in a "
                          "consequent"};
      }
      if (range->exact() && range->low != 0) {
        return std::pair{boolean(element.items[4]), range->low};
      }
    }
    return std::nullopt;
  };
  // The first step that leaves no match to an attempt that `token` marks: a
  // match of the whole sequence, or of the elements of a concatenation from
  // `first` on. By the length of the matches, or through an automaton when
  // that length has no upper bound. Null when there is no match at all.
  const auto choices = [&](size_t first, BoolExpr* token) -> BoolExpr* {
    // A weak sequence goes through places when the length tables cannot
    // follow it, under `reject_on`, where an attempt under way owns a bit,
    // and when the letter that satisfies every Boolean ends a `first_match`
    // inside it early, which only places read as the standard does.
    if (!strong) {
      const auto longest = longestMatch(sequence, first);
      if (!longest || *longest > kMaxUnrolled || rejecting_ ||
          hasFirstMatchInProduct(sequence)) {
        return failUnbounded(sequence, first, token);
      }
    }
    const size_t limit = unrolledLength(
        sequence, first, "a consequent with a choice of matches");
    const LengthTable table = first > 1 ? unrollConcat(sequence, first, limit)
                                        : unroll(sequence, limit);
    return table.empty() ? nullptr : failBounded(table, token);
  };

  if (op == "repeat") {
    if (const auto steps = fixedCount(sequence)) {
      requireSteps(steps->first, steps->second);
      return fail;
    }
  }
  if (op != "concat") {
    if (isSequence(sequence)) {
      // With no match at all, the attempt fails where it begins.
      BoolExpr* failed = choices(1, start);
      return failed != nullptr ? failed : start;
    }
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
    const auto steps = fixedCount(element.items[2]);
    if (range->exact() && steps) {
      current = carryExact(current, range->low);
      requireSteps(steps->first, steps->second);
      continue;
    }
    if (range->exact() || !last || !steps || steps->second != 1) {
      // From here on the attempt has alternatives. With no match among them
      // the sequence has none, and the attempt fails where it begins.
      BoolExpr* rest = choices(i, current);
      return rest != nullptr ? orExpr(fail, rest) : start;
    }
    BoolExpr* value = steps->first;
    if (range->unbounded) {
      // A sequence that may wait forever cannot be violated here.
      if (strong) {
        obligations_.push_back({carryExact(current, range->low), value});
      } else if (rejecting_) {
        // Under `reject_on` an attempt that waits owns a bit.
        BoolExpr* rest = choices(i, current);
        return rest != nullptr ? orExpr(fail, rest) : start;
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

// Parts on another clock. A signal that marks where attempts are is 1 in
// the steps where they are there; within a part it is 1 at the ticks of the
// clock of that part only. A part on another clock begins at the first tick
// of its clock at or after the step where it is reached, as a Boolean `b`
// under clock `c` reads as `!c[*0:$] ##1 c && b` (IEEE 1800-2017, Annex F,
// rewrite rules for clocks; Clarke, Kroening and Yorav, ICCD 2003, for the
// steps of a model of several clocks). Its monitor bits move at its ticks
// only, and what it reports is limited to them.

PropertyCompiler::ClockScope PropertyCompiler::enterClock(
    const PropertyTerm& node) {
  if (!isBoolean(node.items[1])) {
    malformed("clock ticks");
  }
  const ClockScope outer{clock_, guard_, clockEndless_};
  severalClocks_ = true;
  clock_ = boolean(node.items[1]);
  clockEndless_ = node.op() == "clock";
  guard_ = andExpr(conditions_, clock_);
  markBitClock(clock_);
  return outer;
}

void PropertyCompiler::leaveClock(const ClockScope& outer) {
  clock_ = outer.clock;
  guard_ = outer.guard;
  clockEndless_ = outer.endless;
  markBitClock(clock_);
}

// The monitor bits and obligations added from now on move at `clock`.
void PropertyCompiler::markBitClock(BoolExpr* clock) {
  const auto mark = [clock](std::vector<std::pair<size_t, BoolExpr*>>& marks,
                            size_t at) {
    if (!marks.empty() && marks.back().first == at) {
      marks.back().second = clock;
    } else if (marks.empty() || marks.back().second != clock) {
      marks.emplace_back(at, clock);
    }
  };
  mark(bitClocks_, monitor_.size());
  mark(obligationClocks_, obligations_.size());
}

// A monitor bit that moves in every step.
void PropertyCompiler::addFreeBit(size_t var, BoolExpr* next) {
  markBitClock(constTrue());
  monitor_.push_back({var, next});
  markBitClock(clock_);
}

// The ticks at which the attempts that `token` marks are.
BoolExpr* PropertyCompiler::clockOf(BoolExpr* token) const {
  const auto found = tokenClock_.find(token);
  return found != tokenClock_.end() ? found->second : clock_;
}

void PropertyCompiler::track(BoolExpr* token, BoolExpr* clock) {
  if (token != constFalse() && token != constTrue()) {
    tokenClock_.insert_or_assign(token, clock);
  }
}

// The attempts that `token` marks at the ticks `from`, moved to the first
// tick `to` at or after their step, or strictly after the step before for a
// signal of nextStep. One monitor bit, set while they wait, moves in every
// step: the attempts that reach the same step of `to` go on as one.
BoolExpr* PropertyCompiler::alignTo(BoolExpr* token, BoolExpr* from,
                                    BoolExpr* to) {
  if (token == constFalse() || from == to) {
    return token;
  }
  const auto key = std::make_tuple(token, to, conditions_);
  if (const auto found = aligned_.find(key); found != aligned_.end()) {
    return found->second;
  }
  BoolExpr* source = token;
  const auto before = nextOf_.find(token);
  if (before != nextOf_.end()) {
    source = before->second;
  }
  const size_t var = allocateVar_();
  BoolExpr* waiting = andExpr(BoolExpr::Var(var), conditions_);
  BoolExpr* result = nullptr;
  if (before != nextOf_.end()) {
    addFreeBit(var, orExpr(source, andExpr(waiting, notExpr(to))));
    result = andExpr(to, waiting);
  } else {
    BoolExpr* pending = orExpr(source, waiting);
    addFreeBit(var, andExpr(pending, notExpr(to)));
    result = andExpr(to, pending);
  }
  aligned_.emplace(key, result);
  return result;
}

BoolExpr* PropertyCompiler::here(BoolExpr* token) {
  return alignTo(token, clockOf(token), clock_);
}

// One step after the attempts that `token` marks, whatever the clocks: what
// `##1` and `|=>` lead to when the clock changes (IEEE 1800-2017, 16.13.1
// and 16.13.2).
BoolExpr* PropertyCompiler::nextStep(BoolExpr* token) {
  if (token == constFalse()) {
    return token;
  }
  const auto key = std::make_pair(token, conditions_);
  if (const auto found = nextSteps_.find(key); found != nextSteps_.end()) {
    return found->second;
  }
  const size_t var = allocateVar_();
  addFreeBit(var, token);
  BoolExpr* next = andExpr(BoolExpr::Var(var), conditions_);
  track(next, constTrue());
  nextOf_.insert_or_assign(next, token);
  nextSteps_.emplace(key, next);
  return next;
}

// The attempts that reach an element of a concatenation next to a change of
// clock. Only `##0` and `##1` join sequences of different clocks
// (IEEE 1800-2017, 16.13.1): `##1` leads to the first tick strictly after
// the end of the part before, `##0` to the first tick at or after it. In
// front of the first element, `##1` first takes a tick of the clock of the
// concatenation.
BoolExpr* PropertyCompiler::acrossClocks(BoolExpr* token,
                                         const PropertyTerm& element,
                                         bool leading) {
  const auto range = parseRange(element.items[0], element.items[1]);
  if (!range) {
    malformed("concat delay");
  }
  if (!range->exact() || range->low > 1) {
    throw Unsupported{kOnlyConcatAcrossClocks};
  }
  if (range->low == 0) {
    return token;
  }
  return nextStep(leading ? here(token) : token);
}

// The elements of a concatenation from `first` up to `end`, as one; with
// `fromHere` the delay in front of the first one is already taken.
PropertyTerm PropertyCompiler::partOf(const PropertyTerm& sequence,
                                      size_t first,
                                      size_t end,
                                      bool fromHere) const {
  PropertyTerm part;
  part.items.push_back(sequence.items[0]);
  part.items.insert(part.items.end(), sequence.items.begin() + first,
                    sequence.items.begin() + end);
  if (fromHere) {
    part.items[1].items[0] = atom("0");
    part.items[1].items[1] = atom("0");
  }
  return part;
}

// The concatenation `sequence` from its element `i` on: the elements up to
// the next change of clock, or the one element with a part on another clock.
// Returns the end of that part.
namespace {
size_t partEnd(const PropertyTerm& sequence, size_t i) {
  const auto& element = sequence.items[i];
  if (element.isAtom || element.items.size() != 3) {
    malformed("concat element");
  }
  if (containsClock(element.items[2])) {
    return i + 1;
  }
  size_t end = i + 1;
  while (end < sequence.items.size() && !containsClock(sequence.items[end])) {
    ++end;
  }
  return end;
}
}  // namespace

// A sequence with a part on another clock, matched as on the left of an
// implication.
BoolExpr* PropertyCompiler::matchClocked(const PropertyTerm& sequence,
                                         BoolExpr* start) {
  const auto& op = sequence.op();
  if (isClockNode(sequence)) {
    // Of two clocks in a row the second one counts (IEEE 1800-2017, Annex F,
    // rewrite rules for clocks).
    const PropertyTerm* node = &sequence;
    while (isClockNode(node->items[2])) {
      node = &node->items[2];
    }
    BoolExpr* from = clockOf(start);
    const ClockScope outer = enterClock(*node);
    BoolExpr* match = matchSequence(node->items[2], alignTo(start, from, clock_));
    BoolExpr* end = clockOf(match);
    leaveClock(outer);
    match = andExpr(match, end);
    track(match, end);
    return match;
  }
  if ((op == "weak" || op == "strong") && sequence.items.size() == 2) {
    return matchSequence(sequence.items[1], start);
  }
  if (isOp(sequence, "repeat", 5) && isClockNode(sequence.items[4])) {
    return matchSequence(repeatUnderClock(sequence), start);
  }
  if (op != "concat") {
    throw Unsupported{kOnlyConcatAcrossClocks};
  }
  BoolExpr* token = start;
  for (size_t i = 1; i < sequence.items.size();) {
    const size_t end = partEnd(sequence, i);
    const auto& element = sequence.items[i];
    const bool clocked = containsClock(element.items[2]);
    const PropertyTerm part =
        clocked ? element.items[2] : partOf(sequence, i, end, i != 1);
    if (admitsEmpty(part)) {
      throw Unsupported{"a part that can match empty next to a change of "
                        "clock is not supported"};
    }
    if (clocked || i != 1) {
      token = acrossClocks(token, element, i == 1);
    }
    token = matchSequence(part, token);
    i = end;
  }
  return token;
}

// A part on another clock, reached by the attempts that `start` marks. What
// it finds violated is reported at its own ticks. With `match`, it is a
// sequence with one way to match only, and *match gets where it ends.
BoolExpr* PropertyCompiler::failUnderClock(const PropertyTerm& node,
                                           BoolExpr* start,
                                           bool property,
                                           bool strong,
                                           BoolExpr** match) {
  const PropertyTerm* inner = &node;
  while (isClockNode(inner->items[2])) {
    inner = &inner->items[2];
  }
  BoolExpr* from = clockOf(start);
  const ClockScope outer = enterClock(*inner);
  BoolExpr* entry = alignTo(start, from, clock_);
  const PropertyTerm& body = inner->items[2];
  BoolExpr* bodyMatch = nullptr;
  BoolExpr* fail = property          ? failProperty(body, entry)
                   : match == nullptr ? failSequence(body, entry, strong)
                                      : failOneWay(body, entry, strong, &bodyMatch);
  BoolExpr* ticks = clock_;
  BoolExpr* end = bodyMatch != nullptr ? clockOf(bodyMatch) : nullptr;
  leaveClock(outer);
  if (fail != constFalse()) {
    elsewhere_.push_back(andExpr(fail, ticks));
  }
  if (match != nullptr) {
    *match = andExpr(bodyMatch, end);
    track(*match, end);
  }
  return constFalse();
}

// A sequence with one way to match only, on the right of an implication:
// its steps one after the other. *match gets the step where it ends.
BoolExpr* PropertyCompiler::failOneWay(const PropertyTerm& part,
                                       BoolExpr* start,
                                       bool strong,
                                       BoolExpr** match) {
  if (containsClock(part)) {
    return failClocked(part, start, strong, match);
  }
  BoolExpr* token = here(start);
  const auto steps = fixedSteps(part);
  if (!steps) {
    throw Unsupported{"a sequence with a choice of matches before a change of "
                      "clock is not supported yet"};
  }
  std::vector<BoolExpr*> carried;
  auto* outer = strong ? beginWait(carried) : waiting_;
  BoolExpr* fail = constFalse();
  for (size_t step = 0; step < steps->size(); ++step) {
    if (step != 0) {
      token = carryOne(token);
    }
    fail = orExpr(fail, andExpr(token, notExpr((*steps)[step])));
    token = andExpr(token, (*steps)[step]);
  }
  if (strong) {
    endWait(carried, outer);
  }
  *match = token;
  return fail;
}

// A sequence with a part on another clock, on the right of an implication.
// The parts before the last one have one way to match only.
BoolExpr* PropertyCompiler::failClocked(const PropertyTerm& sequence,
                                        BoolExpr* start,
                                        bool strong,
                                        BoolExpr** match) {
  const auto& op = sequence.op();
  if (isClockNode(sequence)) {
    return failUnderClock(sequence, start, false, strong, match);
  }
  if ((op == "weak" || op == "strong") && sequence.items.size() == 2) {
    return failClocked(sequence.items[1], start, op == "strong", match);
  }
  if (isOp(sequence, "repeat", 5) && isClockNode(sequence.items[4])) {
    return failClocked(repeatUnderClock(sequence), start, strong, match);
  }
  if (op != "concat") {
    throw Unsupported{kOnlyConcatAcrossClocks};
  }
  BoolExpr* fail = constFalse();
  BoolExpr* token = start;
  for (size_t i = 1; i < sequence.items.size();) {
    const size_t end = partEnd(sequence, i);
    const auto& element = sequence.items[i];
    const bool clocked = containsClock(element.items[2]);
    const PropertyTerm part =
        clocked ? element.items[2] : partOf(sequence, i, end, i != 1);
    if (admitsEmpty(part)) {
      throw Unsupported{"a part that can match empty next to a change of "
                        "clock is not supported"};
    }
    if (clocked || i != 1) {
      token = acrossClocks(token, element, i == 1);
    }
    if (end == sequence.items.size() && match == nullptr) {
      return orExpr(fail, failSequence(part, token, strong));
    }
    fail = orExpr(fail, failOneWay(part, token, strong, &token));
    i = end;
  }
  if (match != nullptr) {
    *match = token;
  }
  return fail;
}

// The failure of `not` of the operand: a sequence read as a property, or
// `or` of such.
BoolExpr* PropertyCompiler::failNot(const PropertyTerm& operand,
                                    BoolExpr* start) {
  const auto& op = operand.op();
  // Whether a strength is written in the term, through `or`.
  const auto written = [](const auto& self, const PropertyTerm& term) -> bool {
    if (isOp(term, "or", 3)) {
      return self(self, term.items[1]) || self(self, term.items[2]);
    }
    return term.op() == "strong" || term.op() == "weak";
  };
  if (isOp(operand, "or", 3) && isSequence(operand) &&
      written(written, operand)) {
    // `not (p1 or p2)` is `not p1 and not p2`: each one fails on its own.
    // Two sequences without a strength written are one sequence.
    return orExpr(failNot(operand.items[1], start),
                  failNot(operand.items[2], start));
  }
  if (isBoolean(operand)) {
    return andExpr(here(start), boolean(operand));
  }
  // `not strong(s)`: no match of s ends. A strong sequence also fails when
  // the ticks stop while it waits, and its negation then holds, so nothing
  // more is asked.
  if (op == "strong" && isSequence(operand)) {
    return matchSequence(operand.items[1], start);
  }
  if (!isSequence(operand)) {
    throw Unsupported{"negation of a property that is not a sequence is not "
                      "supported"};
  }
  // `not s`, where a bare s is weak as in an assertion, and `not weak(s)`:
  // s never matches.
  const PropertyTerm& sequence = op == "weak" ? operand.items[1] : operand;
  if (hasOpenCount(sequence)) {
    throw Unsupported{"`not` of a goto or nonconsecutive repetition without "
                      "an upper bound is not supported yet"};
  }
  const bool bounded = longestMatch(sequence).has_value();
  if (!bounded) {
    // A match can then stay possible for ever: the weak sequence holds and
    // its negation fails. Bare open delays and repetitions are checked
    // through their matches only, as documented; the forms below are not.
    if (op == "weak") {
      throw Unsupported{"`not weak(s)` of a sequence whose matches have no "
                        "upper bound on their length is not supported yet"};
    }
    const auto open = [&](const auto& self, const PropertyTerm& term) -> bool {
      const auto& part = term.op();
      if ((part == "intersect" || part == "and" || part == "within" ||
           part == "first_match") &&
          !longestMatch(term)) {
        return true;
      }
      return std::any_of(term.items.begin(), term.items.end(),
                         [&](const PropertyTerm& item) {
                           return !item.isAtom && self(self, item);
                         });
    };
    if (open(open, sequence)) {
      throw Unsupported{"`not` of `intersect`, `and`, `within` or "
                        "`first_match` whose matches have no upper bound on "
                        "their length is supported as `not strong(...)`"};
    }
  }
  // A sequence that is under way when its clock stops holds weakly, and its
  // negation fails: while the bits of its weak monitor carry an attempt
  // without a match, a tick must come.
  const bool stops = bounded && mayStop() && waiting_ == nullptr;
  std::vector<BoolExpr*> carried;
  if (hasFirstMatchInProduct(sequence)) {
    if (containsClock(sequence)) {
      throw Unsupported{"`not` of a sequence with `first_match` inside "
                        "`intersect` or `within` and a part on another clock "
                        "is not supported yet"};
    }
    // A match can then come after the attempt could no longer be completed
    // on the letter that satisfies every Boolean, which ends the weak
    // sequence (IEEE 1800-2017, Annex F): only a match of its weak monitor
    // is a failure.
    auto* outer = stops ? beginWait(carried) : waiting_;
    BoolExpr* matched = constFalse();
    failUnbounded(sequence, 1, here(start), &matched);
    if (stops) {
      endWait(carried, outer);
    }
    return matched;
  }
  if (stops) {
    auto* outer = beginWait(carried);
    failSequence(sequence, start, false);
    endWait(carried, outer);
  }
  return matchSequence(sequence, start);
}

// Whether a match of the sequence with a step comes on the letter that
// satisfies every Boolean, in every step from its start on. A sequence that
// its automaton cannot read is taken to match.
bool PropertyCompiler::matchesOnTop(const PropertyTerm& sequence) {
  if (containsClock(sequence)) {
    return true;
  }
  try {
    Automaton automaton;
    const size_t in = automaton.add();
    const size_t out = follow(automaton, sequence, in, {});
    const auto done = automaton.completing(out);
    for (const size_t place : automaton.closure({in})) {
      for (const size_t index : automaton.stepsFrom[place]) {
        const auto& step = automaton.steps[index];
        if (step.top && done.live[step.to]) {
          return true;
        }
      }
    }
    return false;
  } catch (const Unsupported&) {
    return true;
  }
}

// Whether an attempt of the property fails when a `reject_on` condition holds
// in its first step. It is then read on the letter that satisfies no Boolean
// from that step on, and the left side of an implication, and the sequence
// of a negation, on the letter that satisfies every Boolean (IEEE 1800-2017,
// Annex F). Forms not read here are taken to fail.
bool PropertyCompiler::failsOnBottom(const PropertyTerm& property) {
  const auto& op = property.op();
  const auto& items = property.items;
  if ((op == "implies" || op == "implies_next") && items.size() == 3) {
    // After an empty match of the left side of `|=>` the right side begins
    // in the same step.
    const bool matches = matchesOnTop(items[1]) ||
                         (op == "implies_next" && admitsEmpty(items[1]));
    return matches && failsOnBottom(items[2]);
  }
  if (op == "not" && items.size() == 2 && isSequence(items[1])) {
    const auto& operand = items[1];
    const bool written = (operand.op() == "strong" || operand.op() == "weak") &&
                         operand.items.size() == 2;
    return matchesOnTop(written ? operand.items[1] : operand);
  }
  if (op == "and" && items.size() == 3) {
    return failsOnBottom(items[1]) || failsOnBottom(items[2]);
  }
  return true;
}

// 1 in a step where an attempt of `property`, begun in a step where `start`
// was 1, is found violated.
BoolExpr* PropertyCompiler::failProperty(const PropertyTerm& property,
                                         BoolExpr* start) {
  if (isClockNode(property)) {
    return failUnderClock(property, start, true, false, nullptr);
  }
  if (isBoolean(property)) {
    return andExpr(here(start), notExpr(boolean(property)));
  }
  const auto& op = property.op();
  // These hand the attempt on as it comes: what they lead to waits for a
  // tick of its own clock. The others begin at a tick of the clock of this
  // part, and with a part on another clock inside they are followed only
  // from such a tick.
  if (op != "and" && op != "implies" && op != "implies_next" && op != "not" &&
      (op == "or" || !isSequence(property))) {
    if (clockOf(start) != clock_ && containsClock(property)) {
      throw Unsupported{"`" + op + "` with a part on another clock right "
                        "after a change of clock is not supported yet"};
    }
    start = here(start);
  }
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
    BoolExpr* match = matchSequence(property.items[1], start);
    // With a change of clock the right side begins at the first tick of its
    // own clock strictly after the match (IEEE 1800-2017, 16.13.2).
    const bool acrossClocks =
        clockOf(match) != clock_ || containsClock(property.items[2]);
    BoolExpr* matched = acrossClocks ? nextStep(match) : delayOne(match);
    // After an empty match of the left side, the next step is the one where
    // the attempt began.
    if (admitsEmpty(property.items[1])) {
      BoolExpr* either = orExpr(matched, start);
      if (acrossClocks || clockOf(start) != clock_) {
        tokenClock_.insert_or_assign(either, constTrue());
      }
      matched = either;
    }
    return failProperty(property.items[2], matched);
  }
  if (op == "and") {
    requireOperands(2);
    return orExpr(failProperty(property.items[1], start),
                  failProperty(property.items[2], start));
  }
  if (op == "not") {
    requireOperands(1);
    return failNot(property.items[1], start);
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
  // A clock without a gate never stops, so the strong forms ask no more.
  // Under one that may stop, the bits that carry their attempts to the last
  // tick they need ask for a tick while they hold one.
  if (op == "nexttime" || op == "s_nexttime") {
    std::vector<BoolExpr*> carried;
    auto* outer = op == "s_nexttime" ? beginWait(carried) : waiting_;
    BoolExpr* at = nullptr;
    if (operandCount == 1) {
      at = carryOne(start);
    } else {
      requireOperands(3);
      const auto range = parseRange(property.items[1], property.items[2]);
      if (!range || !range->exact()) {
        throw Unsupported{"nexttime with a range is not supported"};
      }
      at = carryExact(start, range->low);
    }
    if (op == "s_nexttime") {
      endWait(carried, outer);
    }
    return failProperty(property.items.back(), at);
  }
  if (op == "always" || op == "s_always") {
    if (operandCount != 1) {
      // Every step of the range starts an attempt of the operand.
      requireOperands(3);
      const auto range = parseRange(property.items[1], property.items[2]);
      if (!range) {
        malformed("always range");
      }
      if (op == "always" || !mayStop()) {
        return failProperty(property.items[3],
                            delayWindow(start, range->low, range->high,
                                        range->unbounded));
      }
      if (range->high - range->low > kMaxDelay) {
        throw Unsupported{"a delay window wider than " +
                          std::to_string(kMaxDelay) +
                          " cycles is not supported"};
      }
      // The window of `delayWindow`, with every bit noted.
      std::vector<BoolExpr*> carried;
      auto* outer = beginWait(carried);
      BoolExpr* current = carryExact(start, range->low);
      BoolExpr* at = current;
      for (size_t step = range->low; step < range->high; ++step) {
        current = carryOne(current);
        at = orExpr(at, current);
      }
      endWait(carried, outer);
      return failProperty(property.items[3], at);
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
    // `or` of sequences of one strength is that strength of a sequence, a
    // match of any one: strong(s1) or strong(s2) holds when one of them
    // matches, and weak(s1) or weak(s2) when one of them can always still be
    // completed, since a side that cannot be completed stays so. A sequence
    // written bare is weak in an assertion (IEEE 1800-2017, 16.12.2), and a
    // Boolean waits for nothing: it has either strength.
    if (isSequence(property.items[1]) && isSequence(property.items[2])) {
      std::vector<const PropertyTerm*> strongParts;
      bool weakPart = false;
      bool writtenWeak = false;
      const auto sort = [&](const auto& self, const PropertyTerm& term) -> void {
        if (isOp(term, "or", 3)) {
          self(self, term.items[1]);
          self(self, term.items[2]);
        } else if (term.op() == "strong") {
          strongParts.push_back(&term);
        } else if (!isBoolean(term)) {
          weakPart = true;
          writtenWeak = writtenWeak || term.op() == "weak";
        }
      };
      sort(sort, property);
      // With such a `first_match` a side that cannot be completed can be
      // again later, and a weak sequence can fail where its strong form holds.
      const bool firstMatch = hasFirstMatchInProduct(property);
      if (strongParts.empty() && !(writtenWeak && firstMatch)) {
        return failSequence(property, start);
      }
      if (!weakPart) {
        return failSequence(property, start, true);
      }
      if (firstMatch) {
        throw Unsupported{"`or` of sequences written `weak(...)` or `strong(...)` "
                          "with `first_match` inside `intersect` or `within` is "
                          "supported when all are strong"};
      }
      // Strength makes a difference only for a match that may wait for ever,
      // or for ticks that may stop.
      if (!mayStop() &&
          std::all_of(strongParts.begin(), strongParts.end(),
                      [&](const PropertyTerm* part) {
                        return longestMatch(*part).has_value();
                      })) {
        return failSequence(property, start);
      }
      throw Unsupported{"`or` of a strong and a weak sequence is supported when "
                        "the matches of the strong one have an upper bound on "
                        "their length, on a clock that does not stop"};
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
    if (rejecting_ && length != 0) {
      throw Unsupported{op + " on a sequence under `reject_on` is not "
                             "supported yet"};
    }
    // No finite trace violates the forms without a bound: the caller gets
    // an obligation instead. A match is seen in the step where it ends.
    BoolExpr* value = stays ? boolean(operand.items[1])
                    : range->unbounded ? matchSequence(operand, constTrue())
                                       : nullptr;
    // The strong form also asks for every tick it waits for.
    std::vector<BoolExpr*> carried;
    auto* outer = op == "s_eventually" ? beginWait(carried) : waiting_;
    BoolExpr* fail = constFalse();
    if (stays) {
      // No step meets it; what meets it is that the operand stays.
      BoolExpr* trigger = carryExact(start, range->low);
      obligations_.push_back({trigger, constFalse(), value});
      if (mayStop()) {
        // If the ticks stop, the operand must hold at the last one: a bit
        // notes that an attempt waits and the operand was 0 at the last
        // tick.
        const size_t var = allocateVar_();
        BoolExpr* waits = orExpr(trigger, state(var));
        monitor_.push_back({var, waits});
        carryOne(andExpr(waits, notExpr(value)));
      }
    } else if (!range->unbounded) {
      // This is the delay window of a consequent, `##[low:high] b`, with the
      // operand in the place of b.
      fail = failWindow(start, range->low, range->high, *steps);
    } else {
      // The obligation begins `low` steps after the start, and as many
      // steps later as a match lasts.
      obligations_.push_back({carryExact(start, range->low + length), value});
    }
    if (op == "s_eventually") {
      endWait(carried, outer);
    }
    return fail;
  }
  if (op == "accept_on" || op == "sync_accept_on" || op == "reject_on" ||
      op == "sync_reject_on") {
    requireOperands(2);
    if (!isBoolean(property.items[1])) {
      malformed("abort condition");
    }
    BoolExpr* condition = boolean(property.items[1]);
    const bool synchronous = op == "sync_accept_on" || op == "sync_reject_on";
    if (synchronous) {
      // Seen at the ticks of the clock of this part only.
      condition = andExpr(condition, clock_);
    }
    const bool reject = op == "reject_on" || op == "sync_reject_on";
    // In a step where the condition holds every attempt of the operand that
    // is under way ends: nothing started earlier is followed further, and
    // nothing starts or is reported in that step.
    BoolExpr* outer = guard_;
    BoolExpr* outerConditions = conditions_;
    BoolExpr* outerNotAborted = notAborted_;
    const bool wasRejecting = rejecting_;
    const size_t firstBit = monitor_.size();
    const size_t firstObligation = obligations_.size();
    const size_t firstElsewhere = elsewhere_.size();
    guard_ = andExpr(outer, notExpr(condition));
    conditions_ = andExpr(outerConditions, notExpr(condition));
    if (!synchronous) {
      notAborted_ = andExpr(outerNotAborted, notExpr(condition));
    }
    rejecting_ = rejecting_ || reject;
    BoolExpr* fail = andExpr(
        failProperty(property.items[2], andExpr(start, notExpr(condition))),
        notExpr(condition));
    guard_ = outer;
    conditions_ = outerConditions;
    notAborted_ = outerNotAborted;
    rejecting_ = wasRejecting;
    // Parts on another clock report on their own: the condition ends their
    // attempts too.
    for (size_t i = firstElsewhere; i < elsewhere_.size(); ++i) {
      elsewhere_[i] = andExpr(elsewhere_[i], notExpr(condition));
    }
    if (!synchronous && clock_ != constTrue()) {
      // Between two ticks the condition is seen too (IEEE 1800-2017,
      // 16.12.14): there it ends the attempts under way at once.
      aborts_.push_back({firstBit, monitor_.size(), firstObligation,
                         obligations_.size(), condition, reject});
    }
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
    BoolExpr* underWay =
        failsOnBottom(property.items[2]) ? start : constFalse();
    BoolExpr* held = constFalse();
    for (size_t i = firstBit; i < monitor_.size(); ++i) {
      if (notUnderWay_.count(monitor_[i].var) != 0) {
        continue;
      }
      underWay = orExpr(underWay, BoolExpr::Var(monitor_[i].var));
      held = orExpr(held, BoolExpr::Var(monitor_[i].var));
    }
    if (!synchronous && clock_ != constTrue()) {
      betweenTicks_ = orExpr(
          betweenTicks_,
          andExpr(andExpr(condition, held),
                  andExpr(outerNotAborted, notExpr(clock_))));
    }
    return orExpr(fail, andExpr(andExpr(condition, underWay), outer));
  }
  if (op == "concat" || op == "repeat" || op == "weak" || op == "strong" ||
      op == "intersect" || op == "within" || op == "first_match" ||
      op == "throughout") {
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
  history_.clear();
  obligations_.clear();
  rejecting_ = false;
  notUnderWay_.clear();
  aborts_.clear();
  betweenTicks_ = constFalse();
  notAborted_ = constTrue();
  // (clock_edge ticks property): the ticks of a clock that never stops, one
  // of several clocks of the design.
  endless_ = isOp(property, "clock_edge", 3) && isBoolean(property.items[1]);
  const bool gated = endless_ || (isOp(property, "clock_iff", 3) &&
                                  isBoolean(property.items[1]));
  tick_ = gated ? boolean(property.items[1]) : constTrue();
  const PropertyTerm* body = gated ? &property.items[2] : &property;
  // Of two clocks in a row the second one counts (IEEE 1800-2017, Annex F,
  // rewrite rules for clocks).
  while (gated && isClockNode(*body)) {
    tick_ = boolean(body->items[1]);
    endless_ = body->op() == "clock";
    body = &body->items[2];
  }
  guard_ = tick_;
  clock_ = tick_;
  clockEndless_ = endless_;
  conditions_ = constTrue();
  bitClocks_ = {{0, tick_}};
  obligationClocks_ = {{0, tick_}};
  tokenClock_.clear();
  nextOf_.clear();
  aligned_.clear();
  nextSteps_.clear();
  elsewhere_.clear();
  severalClocks_ = false;
  return *body;
}

// A strong operator also asks for every tick it waits for (IEEE 1800-2017,
// Annex F, rewrite rules for clocks; Eisner, Fisman, Havlicek, McIsaac and
// Van Campenhout, "The Definition of a Temporal Clock Operator", ICALP
// 2003). A clock that ticks in every step or never stops asks nothing.
bool PropertyCompiler::mayStop() const {
  return clock_ != constTrue() && !clockEndless_;
}

// Notes in `carried` the bits that carry the attempts of a strong operator
// as it waits for ticks, when its clock may stop. Returns what was noted
// before.
std::vector<BoolExpr*>* PropertyCompiler::beginWait(
    std::vector<BoolExpr*>& carried) {
  auto* outer = waiting_;
  waiting_ = mayStop() ? &carried : nullptr;
  return outer;
}

// While one of the noted bits holds an attempt, a tick must come: an
// obligation whose target is a tick.
void PropertyCompiler::endWait(const std::vector<BoolExpr*>& carried,
                               std::vector<BoolExpr*>* outer) {
  waiting_ = outer;
  BoolExpr* waits = constFalse();
  for (BoolExpr* bit : carried) {
    waits = orExpr(waits, bit);
  }
  if (waits != constFalse()) {
    obligations_.push_back({waits, constTrue()});
  }
}

CompiledProperty PropertyCompiler::finish(BoolExpr* signal) {
  if (tick_ != constTrue() || severalClocks_) {
    // Outside a tick nothing moves: nothing is reported, a monitor bit keeps
    // its value and a target does not count, but for an asynchronous abort.
    // Each part counts the ticks of its own clock.
    signal = orExpr(andExpr(signal, tick_), betweenTicks_);
    for (BoolExpr* part : elsewhere_) {
      signal = orExpr(signal, part);
    }
    std::vector<BoolExpr*> clear(monitor_.size(), constFalse());
    std::vector<BoolExpr*> accepted(obligations_.size(), constFalse());
    for (const auto& abort : aborts_) {
      for (size_t i = abort.firstBit; i < abort.endBit; ++i) {
        clear[i] = orExpr(clear[i], abort.condition);
      }
      for (size_t i = abort.firstObligation;
           !abort.reject && i < abort.endObligation; ++i) {
        accepted[i] = orExpr(accepted[i], abort.condition);
      }
    }
    size_t mark = 0;
    BoolExpr* clock = tick_;
    for (size_t i = 0; i < monitor_.size(); ++i) {
      for (; mark < bitClocks_.size() && bitClocks_[mark].first <= i; ++mark) {
        clock = bitClocks_[mark].second;
      }
      if (clock == constTrue()) {
        continue;
      }
      auto& bit = monitor_[i];
      bit.next = orExpr(
          andExpr(clock, bit.next),
          andExpr(notExpr(clock),
                  andExpr(BoolExpr::Var(bit.var), notExpr(clear[i]))));
    }
    mark = 0;
    clock = tick_;
    for (size_t i = 0; i < obligations_.size(); ++i) {
      for (; mark < obligationClocks_.size() &&
             obligationClocks_[mark].first <= i;
           ++mark) {
        clock = obligationClocks_[mark].second;
      }
      obligations_[i].target =
          orExpr(andExpr(obligations_[i].target, clock), accepted[i]);
      // A value that must stay is read at the ticks only.
      if (obligations_[i].stay != nullptr) {
        obligations_[i].stay = orExpr(obligations_[i].stay, notExpr(clock));
      }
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

// A match that ends on another clock than the one of the property is
// already limited to the ticks of its own clock.
CompiledProperty PropertyCompiler::finishCover(BoolExpr* match) {
  if (clockOf(match) != tick_) {
    elsewhere_.push_back(match);
    match = constFalse();
  }
  return finish(match);
}

CompiledProperty PropertyCompiler::compileCover(const PropertyTerm& property) {
  try {
    const PropertyTerm& body = begin(property);
    // A cover counts matches of a sequence. An implication also holds when
    // its left side never matches, which a cover must not report as a hit.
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
      if (body.op() == "implies_next") {
        matched = clockOf(matched) != clock_ || containsClock(body.items[2])
                      ? nextStep(matched)
                      : delayOne(matched);
      }
      return finishCover(matchSequence(body.items[2], matched));
    }
    if (!isSequence(body)) {
      throw Unsupported{"cover is supported on sequences only, not on `" +
                        body.op() + "`"};
    }
    return finishCover(matchSequence(body, tick_));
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
