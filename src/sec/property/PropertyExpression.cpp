// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "property/PropertyExpression.h"

#include "clocks/SecClockModel.h"
#include "property/BoolExprOps.h"

#include <algorithm>
#include <cctype>
#include <iterator>
#include <limits>
#include <optional>
#include <set>
#include <stdexcept>
#include <unordered_map>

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
      if (term.items.front().isAtom && term.items.front().atom == "ways") {
        term.items.front().atom = "or";
        term.ways = true;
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

// Whether an abort operator is around such a `first_match`. An abort
// decides by the steps before it, followed by letters that satisfy every
// Boolean (IEEE 1800-2017, F.5.3.1), which the monitors take as the best
// case for a match: with such a `first_match` they are not.
bool abortsFirstMatchInProduct(const PropertyTerm& term) {
  if (term.isAtom) {
    return false;
  }
  const auto& op = term.op();
  if ((op == "accept_on" || op == "reject_on" || op == "sync_accept_on" ||
       op == "sync_reject_on") &&
      term.items.size() == 3 && hasFirstMatchInProduct(term.items[2])) {
    return true;
  }
  return std::any_of(term.items.begin(), term.items.end(),
                     abortsFirstMatchInProduct);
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

// Whether an attempt of the property reaches `accept_on` or `reject_on` in
// the step where it begins. These watch their condition in every step from
// there on, at a tick or not (IEEE 1800-2017, 16.12.14).
bool beginsWithAbort(const PropertyTerm& term) {
  const auto& op = term.op();
  const auto& items = term.items;
  if ((op == "accept_on" || op == "reject_on") && items.size() == 3) {
    return true;
  }
  if (op == "not" && items.size() == 2) {
    return beginsWithAbort(items[1]);
  }
  if (((op == "sync_accept_on" || op == "sync_reject_on") &&
       items.size() == 3) ||
      isClockNode(term)) {
    return beginsWithAbort(items[2]);
  }
  if ((op == "and" || op == "or" || op == "iff" || op == "property_implies") &&
      items.size() == 3) {
    return beginsWithAbort(items[1]) || beginsWithAbort(items[2]);
  }
  return false;
}

// The term without its clock nodes: what is left counts ticks.
PropertyTerm withoutClocks(const PropertyTerm& term) {
  if (isClockNode(term)) {
    return withoutClocks(term.items[2]);
  }
  PropertyTerm result = term;
  for (auto& item : result.items) {
    item = withoutClocks(item);
  }
  return result;
}

// What a property made of Booleans gives when the tick it waits for never
// comes: a weak part holds then, a strong one fails (IEEE 1800-2017, Annex
// F).
bool holdsWithoutTick(const PropertyTerm& term) {
  const auto& op = term.op();
  const auto side = [&](size_t index) {
    return holdsWithoutTick(term.items[index]);
  };
  if (op == "strong") {
    return false;
  }
  if (op == "not") {
    return !side(1);
  }
  if (op == "and") {
    return side(1) && side(2);
  }
  if (op == "or") {
    return side(1) || side(2);
  }
  if (op == "implies" || op == "property_implies") {
    return !side(1) || side(2);
  }
  if (op == "iff") {
    return side(1) == side(2);
  }
  return true;
}

// Whether the term holds an instance of a recursive property.
bool containsRecursion(const PropertyTerm& term) {
  return isOp(term, "recursive", 3) || isOp(term, "call", 2) ||
         std::any_of(term.items.begin(), term.items.end(), containsRecursion);
}

// Whether a recursive property is written under a negation: `p implies q`
// is `not p or q`, and `p iff q` is made of two of those (IEEE 1800-2017,
// Annex F, derived forms). A property with recursive instances holds when
// every unrolling of it holds (Annex F.7), which under a negation is not the
// complement of what the instance says.
bool recursionUnderNegation(const PropertyTerm& term) {
  if ((isOp(term, "not", 2) || isOp(term, "iff", 3)) &&
      containsRecursion(term)) {
    return true;
  }
  if (isOp(term, "property_implies", 3) && containsRecursion(term.items[1])) {
    return true;
  }
  return std::any_of(term.items.begin(), term.items.end(),
                     recursionUnderNegation);
}

// Whether the term holds a name whose instance is not written in it.
bool namesOutside(const PropertyTerm& term, std::vector<std::string> inside) {
  if (isOp(term, "call", 2)) {
    return std::find(inside.begin(), inside.end(), term.items[1].atom) ==
           inside.end();
  }
  if (isOp(term, "recursive", 3)) {
    inside.push_back(term.items[1].atom);
  }
  return std::any_of(term.items.begin(), term.items.end(),
                     [&](const PropertyTerm& item) {
                       return namesOutside(item, inside);
                     });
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

const char* const kRecursiveNegated =
    "a recursive property under `not`, on the left side of `implies` or on a "
    "side of `iff` is under a negation, which the standard does not allow "
    "(IEEE 1800-2017, 16.12.17, restriction 1)";
const char* const kRecursiveAfterAWait =
    "a recursive property after a part that waits for one of its steps "
    "without a bound, such as `#-#` or `#=#` of a sequence whose matches have "
    "no upper bound on their length, or one that has `#-#` or `#=#` on a "
    "clock that may stop in its body before its name, is not supported";
const char* const kRecursiveUnderAbort =
    "a call of a recursive property under an abort operator that its instance "
    "is not under is not supported here";
const char* const kRecursiveVacuity =
    "what makes an attempt of a recursive property not vacuous is read "
    "through its own name, for which the standard gives no rule (IEEE "
    "1800-2017, 16.14.8)";
const char* const kRecursiveAtOnce =
    "a recursive property whose instance comes without a positive advance in "
    "time";
const char* const kRecursiveClocks =
    "a recursive property with a part on another clock is not supported";
const char* const kOwesAsAWhole =
    "a property that an attempt can violate by waiting for ever, with a "
    "strong operator without a bound or the negation of a weak one, is "
    "supported in fewer forms: ";

const char* const kOnlyConcatAcrossClocks =
    "the standard lets only ##0 and ##1 join sequences of different clocks "
    "(IEEE 1800-2017, 16.13.1)";
const char* const kNoEmptyAcrossClocks =
    "the standard does not allow a part that can match empty next to a change "
    "of clock (IEEE 1800-2017, 16.13.1)";
// An asynchronous abort is watched from the step where the attempt is handed
// over, before the first tick of its own clock too (IEEE 1800-2017, Annex F,
// the rewrite rules for clocks).
const char* const kAbortAfterClockChange =
    "`accept_on` or `reject_on` right after a change of clock is not "
    "supported in this place";

// Whether the term has a repetition or a `first_match` of a sequence whose
// parts are on more than one clock: only `##0` and `##1` take such a
// sequence (IEEE 1800-2017, 16.13.1).
bool repeatsAcrossClocks(const PropertyTerm& term) {
  const bool repeat = isOp(term, "repeat", 5);
  if (repeat || (term.op() == "first_match" && term.items.size() >= 2)) {
    const PropertyTerm* body = &term.items[repeat ? 4 : 1];
    while (isClockNode(*body)) {
      body = &body->items[2];
    }
    if (containsClock(*body)) {
      return true;
    }
  }
  return std::any_of(term.items.begin(), term.items.end(), repeatsAcrossClocks);
}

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

namespace {

// Whether two terms are written the same.
bool sameTerm(const PropertyTerm& one, const PropertyTerm& other) {
  return one.isAtom == other.isAtom && one.atom == other.atom &&
         std::equal(one.items.begin(), one.items.end(), other.items.begin(),
                    other.items.end(), sameTerm);
}

// The clocks of the parts that an attempt of `term` reads first: the term of
// each clock that is written in it, and `around` for the one that it
// inherits. With `waits`, the clocks that the attempt first waits for: a
// synchronous abort reads its condition on the clock around it, and its
// operand begins without a wait for that clock (IEEE 1800-2017, Annex F, the
// rewrite rules for clocks).
void firstClocks(const PropertyTerm& term, const PropertyTerm* around,
                 bool waits, std::vector<const PropertyTerm*>& clocks) {
  const auto& op = term.op();
  const auto& items = term.items;
  if (isClockNode(term)) {
    firstClocks(items[2], &term, waits, clocks);
  } else if (!containsClock(term)) {
    clocks.push_back(around);
  } else if ((op == "weak" || op == "strong" || op == "not" ||
              op == "first_match") &&
             items.size() == 2) {
    firstClocks(items[1], around, waits, clocks);
  } else if ((op == "and" || op == "or" || op == "iff" ||
              op == "property_implies") &&
             items.size() == 3) {
    firstClocks(items[1], around, waits, clocks);
    firstClocks(items[2], around, waits, clocks);
  } else if (op == "intersect" && items.size() == 3) {
    // The two sides begin in one step, and the rewrite rules for clocks go
    // into each side (IEEE 1800-2017, Annex F.5.1.1). Sides that begin on
    // different clocks are not legal (16.13.1): they are refused later, and
    // the clock around stands for them here.
    std::vector<const PropertyTerm*> sides;
    firstClocks(items[1], around, waits, sides);
    firstClocks(items[2], around, waits, sides);
    const bool one =
        std::all_of(sides.begin(), sides.end(), [&](const PropertyTerm* side) {
          return side == sides.front() ||
                 (side != nullptr && sides.front() != nullptr &&
                  side->op() == sides.front()->op() &&
                  sameTerm(side->items[1], sides.front()->items[1]));
        });
    if (one) {
      clocks.insert(clocks.end(), sides.begin(), sides.end());
    } else {
      clocks.push_back(around);
    }
  } else if ((op == "implies" || op == "implies_next" || op == "followed_by" ||
              op == "followed_by_next") &&
             items.size() == 3) {
    firstClocks(items[1], around, waits, clocks);
  } else if ((op == "accept_on" || op == "reject_on" ||
              (waits && (op == "sync_accept_on" || op == "sync_reject_on"))) &&
             items.size() == 3) {
    firstClocks(items[2], around, waits, clocks);
  } else if (isOp(term, "repeat", 5)) {
    firstClocks(items[4], around, waits, clocks);
  } else if (op == "concat" && items.size() > 1 && !items[1].isAtom &&
             items[1].items.size() == 3 && items[1].items[0].isAtom &&
             items[1].items[0].atom == "0" && items[1].items[1].isAtom &&
             items[1].items[1].atom == "0") {
    firstClocks(items[1].items[2], around, waits, clocks);
  } else {
    clocks.push_back(around);
  }
}

}  // namespace

const PropertyTerm* leadingClock(const PropertyTerm& property) {
  std::vector<const PropertyTerm*> clocks;
  firstClocks(property, nullptr, false, clocks);
  const auto ticks = [](const PropertyTerm& clock) {
    return isOp(clock.items[1], "leaf", 2) ? clock.items[1].items[1].atom
                                           : std::string();
  };
  for (const auto* clock : clocks) {
    if (clock == nullptr || ticks(*clock) != ticks(*clocks.front())) {
      return nullptr;
    }
  }
  return clocks.front();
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
    // The step waits for a tick of a clock that never stops, and leaves
    // everything where it is: no trace takes it for ever.
    bool wait = false;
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
  // One step from `from` to a new state, at the next tick of `clock`: the
  // steps before it, where the clock does not tick, are waited through, as a
  // Boolean `b` under clock `c` reads as `!c[*0:$] ##1 c && b` (IEEE
  // 1800-2017, Annex F, rewrite rules for clocks). Without a clock it is the
  // next step of the trace.
  size_t tick(size_t from, std::vector<Ask> asks, const PropertyTerm* clock,
              bool stops) {
    if (clock == nullptr) {
      return step(from, add(), std::move(asks));
    }
    const size_t waiting = add();
    skip(from, waiting);
    step(waiting, waiting, {{clock, true}});
    steps.back().wait = !stops;
    asks.emplace_back(clock, false);
    return step(waiting, add(), std::move(asks));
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
    stepWaited_ = stepWaited_ || (stepClock_ != nullptr && stepStops_);
    return automaton.tick(at, std::move(asks), stepClock_, stepStops_);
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
  if (everyStep_ && isClockNode(sequence)) {
    // A part on another clock: its steps are the ticks of that clock, and of
    // two clocks in a row the second one counts (IEEE 1800-2017, Annex F,
    // rewrite rules for clocks).
    if (!isBoolean(items[1])) {
      malformed("clock ticks");
    }
    const PropertyTerm* outer = stepClock_;
    const bool outerStops = stepStops_;
    stepClock_ = &items[1];
    stepStops_ = op == "clock_gated";
    const size_t end = follow(automaton, items[2], from, held);
    stepClock_ = outer;
    stepStops_ = outerStops;
    return end;
  }
  // Sequences of different clocks are joined by `##0` and `##1` only, and by
  // no other operator (IEEE 1800-2017, 16.13.1). `and` and `within` also
  // count steps of the clock around them, next to those of their operands.
  const auto requireOneClock = [&](const PropertyTerm& one,
                                   const PropertyTerm& other, bool andThis) {
    if (!everyStep_ || !containsClock(sequence)) {
      return;
    }
    BoolExpr* ticks = clockOfOperand(one, stepClock_);
    const bool same = ticks != nullptr && ticks == clockOfOperand(other, stepClock_);
    if (same && (!andThis || ticks == clockOfOperand(PropertyTerm{}, stepClock_))) {
      return;
    }
    if (!same || op == "throughout") {
      throw Unsupported{kOnlyConcatAcrossClocks};
    }
    throw Unsupported{"`" + op +
                      "` of two sequences on one clock that is not the clock "
                      "around them is not supported yet"};
  };
  if (op == "concat") {
    if (everyStep_ && containsClock(sequence)) {
      checkAcrossClocks(sequence);
    }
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
    if (!sequence.ways) {
      requireOneClock(items[1], items[2], false);
    }
    const size_t end = automaton.add();
    automaton.skip(follow(automaton, items[1], from, held), end);
    automaton.skip(follow(automaton, items[2], from, held), end);
    return end;
  }
  if (op == "throughout") {
    if (items.size() != 3 || !isBoolean(items[1])) {
      malformed(op);
    }
    requireOneClock(items[2], items[2], true);
    std::vector<const PropertyTerm*> inner = held;
    inner.push_back(&items[1]);
    return follow(automaton, items[2], from, inner);
  }
  if ((op == "intersect" || op == "and" || op == "within") &&
      items.size() == 3) {
    requireOneClock(items[1], items[2], op != "intersect");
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
// what both ask (the product construction of Rabin and Scott, "Finite Automata
// and Their Decision Problems", 1959, which Boule and Zilic, ASP-DAC 2007, use
// for `intersect`). The pair ends a match when both sides end one in the same
// step. For `and` a side that has ended takes any steps until the other one
// ends, `(s1 ##1 1[*0:$]) intersect s2` or the same with the sides exchanged;
// for `within` the first sequence takes any steps in front of it and after it,
// `(1[*0:$] ##1 s1 ##1 1[*0:$]) intersect s2` (IEEE 1800-2017, 16.9.5, 16.9.6
// and 16.9.10). The pairs are made as they are reached from the pair of the
// two starts, and none from which a side cannot end a match.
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
    side.skip(side.tick(waiting, std::move(asks), stepClock_, stepStops_),
              waiting);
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
            automaton.steps.back().wait = first.wait && second.wait;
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
// other places are dropped (IEEE 1800-2017, 16.9.8): a deterministic
// automaton whose accepting states have no edge out, as for the first-match
// operator in A. Martin, E. Renault and A. Duret-Lutz, "Translation of
// Semi-Extended Regular Expressions using Derivatives" (CIAA 2024, section
// 3.2). A set is one state of the automaton. It has one step for each value
// of the leaves that decide where it leads, and one more for the letter that
// satisfies every Boolean (IEEE 1800-2017, Annex F): on it every step out of
// the set is taken, so a match ends there when one can, and that letter
// takes no other step.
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
        const size_t to = place(next);
        automaton.step(at, to, std::move(asks), true, false);
        automaton.steps.back().wait =
            to == at && std::all_of(taken.begin(), taken.end(), [&](size_t step) {
              return inner.steps[step].wait;
            });
      }
    }
  }
  return end;
}

// 1 in a step where an attempt of the sequence, begun in a step where `start`
// was 1, matches, for a sequence that is followed through places. The
// automaton of the sequence is read as it is (McNaughton and Yamada, "Regular
// Expressions and State Graphs for Automata", 1960; Thompson, "Regular
// Expression Search Algorithm", 1968): one monitor bit for each state that a
// step enters, set when some attempt is there and shared by every attempt
// there. Only whether some match ends counts here, so attempts need not be
// told apart. Under `reject_on` an attempt is under way when the letter that
// satisfies every Boolean, in every step from here on, completes a match (IEEE
// 1800-2017, Annex F): the bits of the other states are not counted there.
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
// no match (IEEE 1800-2017, Annex F; the weak view of a trace that ends, in
// Eisner, Fisman, Havlicek, Lustig, McIsaac and Van Campenhout, "Reasoning
// with Temporal Logic on Truncated Paths", CAV 2003): the attempt fails in the
// first step that leaves no such state in its set. A state that no match can
// be completed from, whatever the values to come, is left out. Each set is one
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
  if (strong) {
    strongBegins(start);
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

// What the standard asks of a concatenation with a part on another clock
// (IEEE 1800-2017, 16.13.1): no part next to a change of clock matches empty,
// and only `##0` and `##1` stand there.
void PropertyCompiler::checkAcrossClocks(const PropertyTerm& sequence) const {
  for (size_t i = 1; i < sequence.items.size();) {
    const size_t end = partEnd(sequence, i);
    const auto& element = sequence.items[i];
    const bool clocked = containsClock(element.items[2]);
    if (admitsEmpty(clocked ? element.items[2]
                            : partOf(sequence, i, end, i != 1))) {
      throw Unsupported{kNoEmptyAcrossClocks};
    }
    const auto range = parseRange(element.items[0], element.items[1]);
    if (!range) {
      malformed("concat delay");
    }
    if ((clocked || i != 1) && (!range->exact() || range->low > 1)) {
      throw Unsupported{kOnlyConcatAcrossClocks};
    }
    i = end;
  }
}

// The ticks of the clock that an operand of a sequence operator counts its
// steps on, where `around` is the clock around the operator: every step
// without one. No value when its parts are on more than one clock.
BoolExpr* PropertyCompiler::clockOfOperand(const PropertyTerm& operand,
                                           const PropertyTerm* around) const {
  const PropertyTerm* body = &operand;
  // The ways of one sequence are on the same clocks: the first one tells.
  while (isClockNode(*body) || body->ways) {
    if (body->ways) {
      body = &body->items[1];
      continue;
    }
    around = &body->items[1];
    body = &body->items[2];
  }
  if (containsClock(*body)) {
    return nullptr;
  }
  if (around != nullptr && !isBoolean(*around)) {
    malformed("clock ticks");
  }
  return around != nullptr ? boolean(*around) : constTrue();
}

// `and` and `or` of parts on different clocks join two properties: only
// `##0` and `##1` join such sequences (IEEE 1800-2017, 16.13.1 and 16.13.2).
// On one clock they are the sequence operators, where `and` also counts
// ticks of the clock around it once a side has ended.
bool PropertyCompiler::joinsProperties(const PropertyTerm& term,
                                       const PropertyTerm* around) const {
  const auto& op = term.op();
  const auto& items = term.items;
  if ((op != "and" && op != "or") || items.size() != 3 ||
      !containsClock(term) || term.ways) {
    return false;
  }
  BoolExpr* ticks = clockOfOperand(items[1], around);
  return ticks == nullptr || ticks != clockOfOperand(items[2], around) ||
         (op == "and" && ticks != clockOfOperand(PropertyTerm{}, around) &&
          !admitsEmpty(items[1]) && !admitsEmpty(items[2]));
}

// A clocking event that is written on each operand of `or`, `intersect` or
// `first_match`, or on two neighbours that `##0` or `##1` joins, stands in
// front of the operator as well: the rewrite rules for clocks give the same
// sequence without clocks either way (IEEE 1800-2017, Annex F.5.1.1). The
// operands are then one sequence on one clock, which any operator takes and
// whose empty matches count for the whole of it (16.13.1). `and`, `within`,
// `throughout` and the other delays are made of steps of the clock around
// them too (Annex F.3.4.2), so they stay as they are written.
PropertyTerm PropertyCompiler::liftClocks(const PropertyTerm& term) const {
  if (term.isAtom || !containsClock(term)) {
    return term;
  }
  PropertyTerm result = term;
  for (auto& item : result.items) {
    item = liftClocks(item);
  }
  auto& items = result.items;
  const auto& op = result.op();
  const auto strength = [](const auto& self, const PropertyTerm& part) -> bool {
    return part.op() == "weak" || part.op() == "strong" ||
           std::any_of(part.items.begin(), part.items.end(),
                       [&](const PropertyTerm& item) { return self(self, item); });
  };
  // The clock of an operand that is a sequence under one clock. Of two
  // clocks in a row the second one counts.
  const auto clockOn = [&](const PropertyTerm& operand) -> const PropertyTerm* {
    const PropertyTerm* node = &operand;
    while (isClockNode(*node) && isClockNode(node->items[2])) {
      node = &node->items[2];
    }
    if (!isClockNode(*node) || !isBoolean(node->items[1]) ||
        containsClock(node->items[2]) || !isSequence(node->items[2]) ||
        strength(strength, node->items[2])) {
      return nullptr;
    }
    return node;
  };
  const auto same = [&](const PropertyTerm* one, const PropertyTerm* other) {
    return one != nullptr && other != nullptr && one->op() == other->op() &&
           boolean(one->items[1]) == boolean(other->items[1]);
  };
  const auto under = [](const PropertyTerm& clock, PropertyTerm body) {
    PropertyTerm node;
    node.items = {clock.items[0], clock.items[1], std::move(body)};
    return node;
  };
  if ((op == "or" || op == "intersect") && items.size() == 3 && !result.ways) {
    const PropertyTerm* one = clockOn(items[1]);
    const PropertyTerm* other = clockOn(items[2]);
    if (same(one, other)) {
      PropertyTerm joined;
      joined.items = {items[0], one->items[2], other->items[2]};
      return under(*one, std::move(joined));
    }
  }
  if (op == "first_match" && items.size() == 2) {
    if (const PropertyTerm* one = clockOn(items[1])) {
      PropertyTerm first;
      first.items = {items[0], one->items[2]};
      return under(*one, std::move(first));
    }
  }
  if (op == "concat") {
    std::vector<PropertyTerm> merged{items[0]};
    for (size_t i = 1; i < items.size(); ++i) {
      const auto& element = items[i];
      if (element.isAtom || element.items.size() != 3) {
        malformed("concat element");
      }
      const auto range = parseRange(element.items[0], element.items[1]);
      const PropertyTerm* before = nullptr;
      const PropertyTerm* here = nullptr;
      if (merged.size() > 1 && range && range->exact() && range->low <= 1) {
        before = clockOn(merged.back().items[2]);
        here = clockOn(element.items[2]);
      }
      if (!same(before, here)) {
        merged.push_back(element);
        continue;
      }
      PropertyTerm first;
      first.items = {atom("0"), atom("0"), before->items[2]};
      PropertyTerm second;
      second.items = {element.items[0], element.items[1], here->items[2]};
      PropertyTerm part;
      part.items = {items[0], std::move(first), std::move(second)};
      PropertyTerm joined = under(*before, std::move(part));
      merged.back().items[2] = std::move(joined);
    }
    if (merged.size() != items.size()) {
      const auto& only = merged[1];
      const auto range = parseRange(only.items[0], only.items[1]);
      if (merged.size() == 2 && range && range->exact() && range->low == 0) {
        return only.items[2];
      }
      items = std::move(merged);
    }
  }
  return result;
}

// Why a sequence operator other than `##0` and `##1` is not read over parts
// with clocks. Two operands on one clock are legal (IEEE 1800-2017,
// 16.13.1); `and`, `within` and `throughout` then also count ticks of the
// clock around them (Annex F.3.4.2.4).
void PropertyCompiler::refuseAcrossClocks(const PropertyTerm& sequence) const {
  const auto& op = sequence.op();
  if ((op == "and" || op == "within") && sequence.items.size() == 3) {
    BoolExpr* ticks = clockOfOperand(sequence.items[1], nullptr);
    if (ticks != nullptr && ticks != constTrue() && ticks != clock_ &&
        ticks == clockOfOperand(sequence.items[2], nullptr)) {
      throw Unsupported{"`" + op +
                        "` of two sequences on one clock that is not the clock "
                        "around them is not supported yet"};
    }
  }
  throw Unsupported{kOnlyConcatAcrossClocks};
}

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
    BoolExpr* match = matchSequence(node->items[2],
                                    enter(node->items[2], start, from, false));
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
  if (op == "or" && sequence.ways && sequence.items.size() == 3) {
    // A match of either way (IEEE 1800-2017, Annex F.5.2). The ways of one
    // sequence end at ticks of the same clock.
    BoolExpr* one = matchSequence(sequence.items[1], start);
    BoolExpr* other = matchSequence(sequence.items[2], start);
    BoolExpr* end = clockOf(one != constFalse() ? one : other);
    if (one != constFalse() && other != constFalse() && end != clockOf(other)) {
      throw Unsupported{kOnlyConcatAcrossClocks};
    }
    BoolExpr* match = orExpr(one, other);
    track(match, end);
    return match;
  }
  if (op != "concat") {
    refuseAcrossClocks(sequence);
  }
  BoolExpr* token = start;
  for (size_t i = 1; i < sequence.items.size();) {
    const size_t end = partEnd(sequence, i);
    const auto& element = sequence.items[i];
    const bool clocked = containsClock(element.items[2]);
    const PropertyTerm part =
        clocked ? element.items[2] : partOf(sequence, i, end, i != 1);
    if (admitsEmpty(part)) {
      throw Unsupported{kNoEmptyAcrossClocks};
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
  const PropertyTerm& body = inner->items[2];
  BoolExpr* entry = enter(body, start, from, property);
  if (entry != start) {
    entered_.insert(entry);
  }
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
  if (strong) {
    strongBegins(start);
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
    refuseAcrossClocks(sequence);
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
      throw Unsupported{kNoEmptyAcrossClocks};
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
    if (holdsWithoutTick(operand)) {
      strongBegins(start);
    }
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
  strongBegins(start);
  const PropertyTerm& sequence = op == "weak" ? operand.items[1] : operand;
  if (hasOpenCount(sequence)) {
    throw Unsupported{"`not` of a goto or nonconsecutive repetition without "
                      "an upper bound is not supported yet"};
  }
  const bool bounded = longestMatch(sequence).has_value();
  if (!bounded) {
    // A match can then stay possible for ever: the weak sequence holds and
    // its negation fails. These are read through the open parts of the
    // attempt, where that is followed.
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
    // It also fails when the sequence waits for ever, so it is not read
    // through the matches alone.
    throw Unsupported{"`not` of a sequence whose matches have no upper bound "
                      "on their length is not supported; `not strong(...)` "
                      "is"};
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

// The same as failProperty, by the operators that are read one by one.
BoolExpr* PropertyCompiler::failDirect(const PropertyTerm& property,
                                       BoolExpr* start) {
  if (isClockNode(property)) {
    return failUnderClock(property, start, true, false, nullptr);
  }
  if (isBoolean(property)) {
    if (!holdsWithoutTick(property)) {
      strongBegins(start);
    }
    return andExpr(here(start), notExpr(boolean(property)));
  }
  const auto& op = property.op();
  if (clockOf(start) != clock_ && beginsWithAbort(property)) {
    throw Unsupported{kAbortAfterClockChange};
  }
  if (op == "s_nexttime" || op == "s_always" || op == "s_eventually" ||
      op == "s_until" || op == "s_until_with") {
    strongBegins(start);
  }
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

  if (op == "recursive" || op == "call") {
    // An instance of a recursive property (IEEE 1800-2017, 16.12.17) holds
    // when every unrolling of it holds, with `true` for the innermost
    // instance (Annex F.7): the greatest solution of its equation, whose
    // automaton has the moves of the body and may go round for ever
    // (Preugschat and Wilke, "Backward deterministic and weak alternating
    // omega-automata", 2017, section 3.2; Parts::readLoops says where the
    // two readings are one). So the body is compiled once and begins again in
    // every step where an attempt reaches a call of the instance, as the
    // operand of `always` does in the step after each of its steps. An
    // attempt begun in a step asks the same whoever began it, so the
    // attempts share the monitor bits of the body. While the body is
    // compiled a variable stands for "an attempt reaches a call in this
    // step"; resolveRecursions puts those attempts in its place.
    requireOperands(op == "call" ? 1 : 2);
    const auto index = parseCount(property.items[1]);
    if (!index) {
      malformed(op);
    }
    if (rejecting_) {
      throw Unsupported{"a recursive property under `reject_on` is not "
                        "supported yet"};
    }
    const auto [entry, added] = recursions_.try_emplace(*index);
    Recursion& instance = entry->second;
    if (added) {
      instance.var = allocateVar_();
    }
    const Around around{guard_, conditions_, notAborted_};
    if (op == "call") {
      if (instance.defined && around != instance.around) {
        // The body is compiled for the aborts around the instance. Read
        // through the open parts, the name under another abort is an
        // instance of its own.
        throw Unsupported{kRecursiveUnderAbort};
      }
      instance.calls.emplace_back(start, around);
      return constFalse();
    }
    if (instance.defined) {
      malformed("recursive: an instance written twice");
    }
    instance.defined = true;
    instance.around = around;
    return failProperty(property.items[2],
                        orExpr(start, BoolExpr::Var(instance.var)));
  }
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
    // The right side then waits for that tick by its own strength: with a
    // clock on either side, `s |=> q` is `(s ##1 @(1) 1) |-> q` (Annex F,
    // derived forms).
    const bool acrossClocks =
        clockOf(match) != clock_ || containsClock(property);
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
    // `and` of two sequences is a sequence. A side that also matches on no
    // step at all asks nothing there: every match of the other side is a
    // match of the whole (IEEE 1800, Annex F).
    const auto written = [](const auto& self, const PropertyTerm& term) -> bool {
      if (isOp(term, "or", 3) || isOp(term, "and", 3)) {
        return self(self, term.items[1]) || self(self, term.items[2]);
      }
      return term.op() == "strong" || term.op() == "weak";
    };
    if (isSequence(property) && !written(written, property)) {
      const bool empty = admitsEmpty(property.items[1]);
      if (empty != admitsEmpty(property.items[2])) {
        return failProperty(property.items[empty ? 2 : 1], start);
      }
      if (empty) {
        PropertyTerm either = property;
        either.items[0].atom = "or";
        return failProperty(either, start);
      }
    }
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
    // `or` of two sequences written without a strength is the sequence
    // `s1 or s2`: a match of either one. With `weak(...)` or `strong(...)`
    // on a side it is an `or` of two properties.
    if (isSequence(property.items[1]) && isSequence(property.items[2])) {
      const auto written = [](const auto& self, const PropertyTerm& term) -> bool {
        return isOp(term, "or", 3)
                   ? self(self, term.items[1]) || self(self, term.items[2])
                   : term.op() == "strong" || term.op() == "weak";
      };
      if (!written(written, property)) {
        return failSequence(property, start);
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
    // In a step where the condition holds every attempt of the operand that is
    // under way ends: nothing started earlier is followed further, and nothing
    // starts or is reported in that step (IEEE 1800-2017, 16.12.14; the reset
    // operators of Armoni, Bustan, Kupferman and Vardi, "Resets vs. Aborts in
    // Linear Temporal Logic", TACAS 2003).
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
    if (synchronous ? containsClock(property.items[2])
                    : clock_ != constTrue()) {
      // Between two ticks the condition is seen too (IEEE 1800-2017,
      // 16.12.14): there it ends the attempts under way at once. A
      // synchronous one is seen at the ticks of the clock it is written
      // under (Annex F, the rewrite rules for clocks), which come between
      // the ticks of a part on another clock.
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

// A property that the operators above do not read is followed through the
// parts of an attempt that are still open. Every negation is first moved
// down to the Booleans and the sequences, each operator taking the place of
// its dual (Esparza, Kretinsky and Sickert, "One Theorem to Rule Them All: A
// Unified Translation of LTL into omega-Automata", 2018; IEEE 1800-2017, Annex
// F, for the operators of SystemVerilog): `always` and `s_eventually`, `|->`
// and `#-#`, the weak and the strong forms of `nexttime` and `until`,
// `accept_on` and `reject_on`. What is left reads one step of the trace at a
// time: an open part and a step give the parts that are open after it, joined
// by `and` and `or`, which is the automaton of the formula with one state for
// each subformula (Vardi, "An Automata-Theoretic Approach to Linear Temporal
// Logic", 1996; Bustan, Fisman and Havlicek, "Automata Construction for PSL",
// 2005). A sequence is one part, at the set of places its matches can be at,
// as in failUnbounded.
//
// What an attempt still asks is kept as an `and` of alternatives, each an
// `or` of open parts, with no alternative that another one implies. Reading
// a step turns each alternative into the alternatives after it, which makes
// the automaton deterministic (Chandra, Kozen and Stockmeyer, "Alternation",
// 1981; Brzozowski and Leiss, "On Equations for Regular Languages, Finite
// Automata, and Sequential Networks", 1980; Esparza and Kretinsky, "From LTL
// to Deterministic Automata: A Safraless Compositional Approach", 2014). The
// alternatives are the sets of states of the automaton of the violation, which
// is the dual one: its complement swaps `and` and `or` (Doyen and Raskin,
// "Antichains for the Automata-Based Approach to Model-Checking", 2009,
// section 2), and a set that holds another one is dropped (Sickert and
// Esparza, "An Efficient Normalisation Procedure for Linear Temporal Logic and
// Very Weak Alternating Automata", 2020, section 7.1). One monitor bit per
// alternative then serves every attempt: the attempts that ask the same thing
// share it. An alternative with no part left is a violation.
struct PropertyCompiler::Parts {
  // The form is not one that this way of following reads.
  struct NotRead {};
  // An attempt of the property can be violated by waiting for ever. With a
  // reason: no monitor that serves every attempt reads the property.
  struct Owes {
    std::string reason;
  };
  // The step read so far does not give the Boolean a value: this leaf is
  // needed too.
  struct Undecided {
    size_t leaf = 0;
  };
  enum class Kind {
    Boolean, Sequence, And, Or, If, Match, Loop, Range, Until, Abort, Instance
  };
  struct Node {
    Kind kind = Kind::Boolean;
    // The Boolean, or the condition of `if` and of an abort.
    const PropertyTerm* term = nullptr;
    // A Boolean or a sequence under a negation.
    bool negated = false;
    // Every match (`|->`) or some match (`#-#`), every step or some step of
    // `always`, `s_eventually` and the ranges, `accept_on` or `reject_on`.
    // For `if` without `else`: what holds when the condition does not.
    bool all = true;
    bool strong = false;
    bool with = false;
    // An abort that is seen in every step, not at the ticks only.
    bool anyStep = false;
    size_t low = 0;
    size_t high = 0;
    size_t left = kNoBound;
    size_t right = kNoBound;
    size_t machine = kNoBound;
    // The aborts around it, the outermost first.
    std::vector<size_t> scopes;
    // In a property with a part on another clock: the ticks that the node
    // counts, none for every step, and whether they may stop.
    const PropertyTerm* clock = nullptr;
    bool stops = false;
  };
  // An instance of a recursive property is a node whose `left` is its body,
  // and a name inside the body is that node again: the moves of a formula
  // with a fixed point are those of its body, and the moves of the variable
  // are those of the formula that binds it (Preugschat and Wilke, "Backward
  // deterministic and weak alternating omega-automata", 2017, section 3.2,
  // rules 38 and 39). `strong` tells an instance under a negation. One
  // instance is built for each way the builder reads what is around it.
  struct Site {
    size_t number = 0;
    bool negated = false;
    BoolExpr* ticks = nullptr;
    bool stops = false;
    BoolExpr* begun = nullptr;
    std::vector<size_t> scopes;
    bool operator<(const Site& other) const {
      return std::tie(number, negated, ticks, stops, begun, scopes) <
             std::tie(other.number, other.negated, other.ticks, other.stops,
                      other.begun, other.scopes);
    }
  };
  // On which loop through a name a node is: none, the loop of a property,
  // which an attempt may go round for ever, or the loop of a negation, which
  // it must leave.
  enum class Loop { None, Stays, Leaves };
  // A sequence, with the sets of places that an attempt of it has been at.
  struct Machine {
    Automaton automaton;
    size_t out = 0;
    Automaton::Completion done;
    // Its matches have no upper bound on their length.
    bool open = false;
    std::vector<std::vector<size_t>> sets;
    std::map<std::vector<size_t>, size_t> setIndex;
  };
  // An `or` of open parts, in ascending order, and an `and` of those. No
  // alternative is true; the one without a part is false.
  using Alternative = std::vector<size_t>;
  using Asked = std::vector<Alternative>;

  PropertyCompiler& compiler;
  std::vector<Node> nodes;
  std::vector<Machine> machines;
  std::map<Site, size_t> instances;
  std::map<size_t, const PropertyTerm*> bodies;
  std::vector<Loop> loops;
  // The instances that are being read in the step, and in a walk.
  std::vector<size_t> beginning;
  mutable std::vector<size_t> walked;
  // An open part: a node, and where it is. For a sequence the set of places,
  // for a range the step it is at.
  std::vector<std::pair<size_t, size_t>> parts;
  std::map<std::pair<size_t, size_t>, size_t> partIndex;
  // The leaves as the compiler was given them, and those that have a value
  // in the step being read.
  std::vector<BoolExpr*> signals;
  std::vector<bool> decided;
  // Some abort is seen between the ticks of the clock too.
  bool pauses = false;
  // The property has a part on another clock. Every step of the model is
  // then read, and each part waits for the ticks of its own clock by the
  // rewrite rules for clocks (IEEE 1800-2017, Annex F): a Boolean `b` under
  // clock `c` is
  // `!c[*0:$] ##1 c && b`, `always p` is `always (c implies p)`,
  // `s_eventually p` is `s_eventually (c and p)`, `p until q` is
  // `(c implies p) until (c and q)`, `nexttime p` waits for a tick and then
  // for the one after it, and a synchronous abort is seen at the ticks of
  // `c` only. A wait is weak or strong as its operator is.
  bool severalClocks = false;
  // The clock around the term being built, and whether it may stop.
  const PropertyTerm* clock = nullptr;
  bool stops = false;
  // The ticks at which the term being built begins, when every attempt of it
  // begins at a tick of one clock: it does not wait for that clock then.
  BoolExpr* begun = nullptr;
  // The ticks of the clocks of the property, by where they are written, and
  // those at which the attempt begins while its first step is read.
  std::map<const PropertyTerm*, BoolExpr*> clockTicks;
  BoolExpr* ticking = nullptr;
  // In the step being read some part did more than wait for a tick of a
  // clock that never stops.
  bool moved = false;

  explicit Parts(PropertyCompiler& owner)
      : compiler(owner),
        signals(owner.leaves_),
        decided(owner.leaves_.size(), false) {}
  ~Parts() { compiler.leaves_ = signals; }

  [[noreturn]] static void tooLarge() {
    throw Unsupported{"this property is supported when at most " +
                      std::to_string(kMaxSets) +
                      " monitor bits follow one of its attempts"};
  }
  static Asked constant(bool value) {
    return value ? Asked{} : Asked{Alternative{}};
  }
  static bool isFalse(const Asked& asked) {
    return asked.size() == 1 && asked[0].empty();
  }
  // Drops every alternative that another one implies. What is left is the
  // one way to write a function without negations, so two attempts that ask
  // the same thing ask it in the same form.
  static void reduce(Asked& asked) {
    std::sort(asked.begin(), asked.end(),
              [](const Alternative& a, const Alternative& b) {
                return a.size() != b.size() ? a.size() < b.size() : a < b;
              });
    Asked kept;
    for (auto& alternative : asked) {
      if (std::none_of(kept.begin(), kept.end(), [&](const Alternative& other) {
            return std::includes(alternative.begin(), alternative.end(),
                                 other.begin(), other.end());
          })) {
        kept.push_back(std::move(alternative));
      }
    }
    if (kept.size() > kMaxSets) {
      tooLarge();
    }
    asked = std::move(kept);
  }
  static Asked both(Asked a, const Asked& b) {
    a.insert(a.end(), b.begin(), b.end());
    reduce(a);
    return a;
  }
  static Asked either(const Asked& a, const Asked& b) {
    Asked result;
    for (const auto& one : a) {
      for (const auto& other : b) {
        if (result.size() == 64 * kMaxSets) {
          tooLarge();
        }
        result.emplace_back();
        std::set_union(one.begin(), one.end(), other.begin(), other.end(),
                       std::back_inserter(result.back()));
      }
    }
    reduce(result);
    return result;
  }
  Asked join(const Node& node, Asked a, const Asked& b) const {
    return node.all ? both(std::move(a), b) : either(a, b);
  }

  size_t add(Node node) {
    nodes.push_back(std::move(node));
    return nodes.size() - 1;
  }

  // The states, with every state that they reach without a step, those from
  // which a match can still be completed only.
  static std::vector<size_t> reach(const Machine& machine,
                                   std::vector<size_t> states) {
    states = machine.automaton.closure(std::move(states));
    states.erase(std::remove_if(states.begin(), states.end(),
                                [&](size_t state) {
                                  return !machine.done.useful[state];
                                }),
                 states.end());
    return states;
  }

  // With `oneMore` the matches of the sequence and one more step: where the
  // right side of `|=>` and of `#=#` begins. With `sameClock` the two sides
  // are on one clock, and that step is its next tick, `(r ##1 1) |-> p`.
  // With a clock on either side it is the next step of the trace, whatever
  // it is, `(s ##1 @(1) 1) |-> q` (IEEE 1800-2017, Annex F, derived forms).
  size_t addMachine(const PropertyTerm& sequence, bool oneMore,
                    bool sameClock = false) {
    machines.emplace_back();
    Machine& machine = machines.back();
    const size_t in = machine.automaton.add();
    compiler.everyStep_ = severalClocks;
    compiler.stepClock_ = clock;
    compiler.stepStops_ = stops;
    compiler.stepWaited_ = false;
    try {
      machine.out = compiler.follow(machine.automaton, sequence, in, {});
      if (oneMore && sameClock) {
        compiler.stepWaited_ = compiler.stepWaited_ || (clock != nullptr && stops);
        machine.out = machine.automaton.tick(machine.out, {}, clock, stops);
      } else if (oneMore) {
        const size_t end = machine.automaton.add();
        machine.out = machine.automaton.step(machine.out, end, {});
      }
    } catch (const Unsupported&) {
      if (severalClocks) {
        throw;
      }
      // What the direct way said of the sequence stands.
      throw NotRead{};
    }
    compiler.everyStep_ = false;
    compiler.stepClock_ = nullptr;
    machine.done = machine.automaton.completing(machine.out);
    // A wait for a clock that may stop has no bound either.
    machine.open =
        compiler.stepWaited_ ||
        !compiler.longestMatch(severalClocks ? withoutClocks(sequence) : sequence)
             .has_value();
    machine.sets.push_back(reach(machine, {in}));
    machine.setIndex.emplace(machine.sets[0], 0);
    return machines.size() - 1;
  }

  // Whether the term names a recursive property with a clock in its body.
  bool namesAClock(const PropertyTerm& term, std::vector<size_t> seen) const {
    if (isOp(term, "call", 2)) {
      const auto number = parseCount(term.items[1]);
      const auto body = number ? bodies.find(*number) : bodies.end();
      if (body == bodies.end() ||
          std::find(seen.begin(), seen.end(), *number) != seen.end()) {
        return false;
      }
      seen.push_back(*number);
      return containsClock(*body->second) || namesAClock(*body->second, seen);
    }
    return std::any_of(term.items.begin(), term.items.end(),
                       [&](const PropertyTerm& item) {
                         return namesAClock(item, seen);
                       });
  }

  // Whether a strength is written in the term, through `and` and `or`.
  static bool hasStrength(const PropertyTerm& term) {
    if (isOp(term, "or", 3) || isOp(term, "and", 3)) {
      return hasStrength(term.items[1]) || hasStrength(term.items[2]);
    }
    return term.op() == "strong" || term.op() == "weak";
  }
  // Whether a Boolean is written without `not`, `strong` and the operators
  // made of them. Those are read as the operators they are when a part is on
  // another clock: the negation of a weak wait for a tick is a strong one.
  static bool plain(const PropertyTerm& term) {
    const auto& op = term.op();
    if (op == "and" || op == "or") {
      return plain(term.items[1]) && plain(term.items[2]);
    }
    return op == "leaf" || op == "concat" ||
           (op == "weak" && plain(term.items[1]));
  }

  // The node that reads the property, or with `negate` its negation.
  size_t build(const PropertyTerm& term, bool negate,
               const std::vector<size_t>& scopes) {
    Node node;
    node.scopes = scopes;
    node.clock = clock;
    node.stops = stops;
    const auto& op = term.op();
    const auto& items = term.items;
    if (severalClocks && isClockNode(term)) {
      // What is under a clock counts its ticks, and of two clocks in a row
      // the second one counts.
      if (!compiler.isBoolean(items[1])) {
        malformed("clock ticks");
      }
      const PropertyTerm* outer = clock;
      const bool outerStops = stops;
      clock = &items[1];
      stops = op == "clock_gated";
      clockTicks.emplace(clock, compiler.boolean(*clock));
      const size_t inner = build(items[2], negate, scopes);
      clock = outer;
      stops = outerStops;
      return inner;
    }
    // What an operator begins at a tick of its clock begins there.
    const auto atTicks = [&](const auto& operands) {
      BoolExpr* outer = begun;
      begun = clock != nullptr ? clockTicks.at(clock) : begun;
      operands();
      begun = outer;
    };
    const bool waits =
        stops && !(clock != nullptr && begun == clockTicks.at(clock));
    if (compiler.isBoolean(term) && (!severalClocks || plain(term))) {
      node.term = &term;
      node.negated = negate;
      node.stops = waits;
      return add(std::move(node));
    }
    if (op == "not" && items.size() == 2) {
      return build(items[1], !negate, scopes);
    }
    if ((op == "recursive" && items.size() == 3) ||
        (op == "call" && items.size() == 2)) {
      const auto number = parseCount(items[1]);
      if (!number) {
        malformed(op);
      }
      if (op == "recursive") {
        bodies.insert_or_assign(*number, &items[2]);
      }
      const auto body = bodies.find(*number);
      if (body == bodies.end()) {
        // The instance is written around the term that is read here.
        throw NotRead{};
      }
      // Of two nested aborts the outermost one takes precedence (IEEE
      // 1800-2017, 16.12.14), so an abort that is written again under itself
      // never ends anything: the condition that it adds to the steps under
      // it is there already (Eisner and others, "Reasoning with Temporal
      // Logic on Truncated Paths", CAV 2003, section 4). The name under it
      // is the same instance.
      Site around{*number,
                  negate,
                  clock != nullptr ? clockTicks.at(clock) : nullptr,
                  stops,
                  begun,
                  {}};
      for (const size_t scope : scopes) {
        const Node& abort = nodes[scope];
        if (std::none_of(around.scopes.begin(), around.scopes.end(),
                         [&](size_t outer) {
                           const Node& other = nodes[outer];
                           return other.term == abort.term &&
                                  other.all == abort.all &&
                                  other.anyStep == abort.anyStep &&
                                  other.clock == abort.clock;
                         })) {
          around.scopes.push_back(scope);
        }
      }
      const auto [entry, added] = instances.try_emplace(around, nodes.size());
      if (!added) {
        return entry->second;
      }
      if (instances.size() > kMaxSets) {
        tooLarge();
      }
      node.kind = Kind::Instance;
      node.strong = negate;
      node.scopes = around.scopes;
      const size_t self = add(std::move(node));
      const size_t inner = build(*body->second, negate, around.scopes);
      nodes[self].left = inner;
      return self;
    }
    // Two sequences without a strength written are one sequence, and a
    // sequence written bare is weak in an assertion (IEEE 1800-2017,
    // 16.12.2).
    const bool written = (op == "weak" || op == "strong") && items.size() == 2;
    const bool sides = severalClocks && compiler.joinsProperties(term, clock);
    if (isSequence(term) && (written || !hasStrength(term)) && !sides) {
      node.kind = Kind::Sequence;
      node.strong = op == "strong";
      node.negated = negate;
      node.machine = addMachine(written ? items[1] : term, false);
      return add(std::move(node));
    }
    if ((op == "and" || op == "or") && items.size() == 3) {
      node.kind = (op == "and") != negate ? Kind::And : Kind::Or;
      node.left = build(items[1], negate, scopes);
      node.right = build(items[2], negate, scopes);
      return add(std::move(node));
    }
    // `s #-# p` is `not (s |-> not p)`: some match of s is followed by p.
    const bool implication = op == "implies" || op == "implies_next";
    // A Boolean is a sequence of one tick (IEEE 1800-2017, 16.7). One that
    // is written with `not`, as the copy of a left side for one value of a
    // local variable is, is read as any other.
    if ((implication || op == "followed_by" || op == "followed_by_next") &&
        items.size() == 3 &&
        (isSequence(items[1]) || compiler.isBoolean(items[1]))) {
      node.kind = Kind::Match;
      node.all = implication != negate;
      // The name of a recursive property stands for its body (IEEE
      // 1800-2017, Annex F.7), so a clock that is written there counts.
      node.machine = addMachine(
          items[1], op == "implies_next" || op == "followed_by_next",
          !containsClock(term) && !namesAClock(term, {}));
      BoolExpr* outer = begun;
      begun = nullptr;
      node.left = build(items[2], negate, scopes);
      begun = outer;
      return add(std::move(node));
    }
    if (op == "property_implies" && items.size() == 3) {
      // `p implies q` is `(not p) or q`.
      node.kind = negate ? Kind::And : Kind::Or;
      node.left = build(items[1], !negate, scopes);
      node.right = build(items[2], negate, scopes);
      return add(std::move(node));
    }
    if (op == "iff" && items.size() == 3) {
      // `p iff q` is `(p and q) or (not p and not q)`.
      Node same = node;
      same.kind = Kind::And;
      same.left = build(items[1], false, scopes);
      same.right = build(items[2], negate, scopes);
      Node other = node;
      other.kind = Kind::And;
      other.left = build(items[1], true, scopes);
      other.right = build(items[2], !negate, scopes);
      node.kind = Kind::Or;
      node.left = add(std::move(same));
      node.right = add(std::move(other));
      return add(std::move(node));
    }
    if (op == "if" && (items.size() == 3 || items.size() == 4)) {
      if (!compiler.isBoolean(items[1])) {
        malformed("if condition");
      }
      node.kind = Kind::If;
      node.term = &items[1];
      node.all = !negate;
      node.stops = waits;
      atTicks([&] {
        node.left = build(items[2], negate, scopes);
        if (items.size() == 4) {
          node.right = build(items[3], negate, scopes);
        }
      });
      return add(std::move(node));
    }
    if (op == "nexttime" || op == "s_nexttime") {
      size_t count = 1;
      if (items.size() == 4) {
        const auto range = parseRange(items[1], items[2]);
        if (!range || !range->exact()) {
          throw Unsupported{"nexttime with a range is not supported"};
        }
        count = range->low;
      } else if (items.size() != 2) {
        malformed(op);
      }
      node.kind = Kind::Range;
      node.low = node.high = count;
      node.strong = (op == "s_nexttime") != negate;
      atTicks([&] { node.left = build(items.back(), negate, scopes); });
      return checked(std::move(node));
    }
    const bool everyStep = op == "always" || op == "s_always";
    if (everyStep || op == "eventually" || op == "s_eventually") {
      const bool strong = op == "s_always" || op == "s_eventually";
      std::optional<Range> range;
      if (items.size() == 4) {
        range = parseRange(items[1], items[2]);
        if (!range || (range->unbounded &&
                       (op == "s_always" || op == "eventually"))) {
          malformed(op + " range");
        }
      } else if (items.size() != 2) {
        malformed(op);
      }
      size_t body = 0;
      atTicks([&] { body = build(items.back(), negate, scopes); });
      if (!range || range->unbounded) {
        Node loop = node;
        loop.kind = Kind::Loop;
        loop.all = everyStep != negate;
        loop.left = body;
        const size_t every = add(std::move(loop));
        if (!range || range->low == 0) {
          return every;
        }
        // `always [m:$] p` is `nexttime [m] always p`, and the strong form
        // likewise.
        node.kind = Kind::Range;
        node.low = node.high = range->low;
        node.strong = strong != negate;
        node.left = every;
        return checked(std::move(node));
      }
      node.kind = Kind::Range;
      node.low = range->low;
      node.high = range->high;
      node.all = everyStep != negate;
      node.strong = strong != negate;
      node.left = body;
      return checked(std::move(node));
    }
    const bool with = op == "until_with" || op == "s_until_with";
    if ((with || op == "until" || op == "s_until") && items.size() == 3) {
      // The negation of `p until q` is `(not q) s_until_with (not p)`, and so
      // on for the three other forms.
      const bool strong = op == "s_until" || op == "s_until_with";
      node.kind = Kind::Until;
      node.with = with != negate;
      node.strong = strong != negate;
      atTicks([&] {
        node.left = build(items[negate ? 2 : 1], negate, scopes);
        node.right = build(items[negate ? 1 : 2], negate, scopes);
      });
      return add(std::move(node));
    }
    const bool accept = op == "accept_on" || op == "sync_accept_on";
    if ((accept || op == "reject_on" || op == "sync_reject_on") &&
        items.size() == 3) {
      if (!compiler.isBoolean(items[1])) {
        malformed("abort condition");
      }
      node.kind = Kind::Abort;
      node.term = &items[1];
      node.all = accept != negate;
      node.anyStep = op.compare(0, 5, "sync_") != 0;
      pauses = pauses || (!severalClocks && node.anyStep &&
                          compiler.clock_ != constTrue());
      const size_t self = add(std::move(node));
      std::vector<size_t> inner = scopes;
      inner.push_back(self);
      const size_t body = build(items[2], negate, inner);
      nodes[self].left = body;
      return self;
    }
    throw NotRead{};
  }
  size_t checked(Node node) {
    if (node.high > kMaxDelay) {
      throw Unsupported{"a delay window wider than " +
                        std::to_string(kMaxDelay) +
                        " cycles is not supported"};
    }
    return add(std::move(node));
  }

  // Whether every wait of the property ends: when it holds, a step of the
  // trace shows it.
  bool settles(size_t index) const {
    const Node& node = nodes[index];
    // A weak wait for a tick of a clock that may stop need not end.
    switch (node.kind) {
      case Kind::Boolean:
        return !node.stops || node.negated;
      case Kind::Sequence:
        return node.strong != node.negated || !machines[node.machine].open;
      case Kind::And:
      case Kind::Or:
        return settles(node.left) && settles(node.right);
      case Kind::If:
        return settles(node.left) &&
               (node.right == kNoBound || settles(node.right)) &&
               (!node.stops || !node.all);
      case Kind::Match:
        return settles(node.left) &&
               !(node.all && machines[node.machine].open);
      case Kind::Loop:
        return !node.all && settles(node.left);
      case Kind::Range:
        return settles(node.left) && (!node.stops || node.strong);
      case Kind::Abort:
        return settles(node.left);
      case Kind::Until:
        return node.strong && settles(node.left) && settles(node.right);
      case Kind::Instance: {
        // A property that names itself can hold by going round for ever. Its
        // negation has to leave the loop, which a step shows.
        if (!node.strong) {
          return false;
        }
        if (std::find(walked.begin(), walked.end(), index) != walked.end()) {
          return true;
        }
        walked.push_back(index);
        const bool result = settles(node.left);
        walked.pop_back();
        return result;
      }
    }
    return false;
  }
  // A property that some step must begin, without a bound on when, is read
  // when every wait of it ends. One that may also hold by waiting for ever,
  // as `s_eventually always b` does, is in the class of properties that no
  // deterministic monitor with one set of states to visit again and again
  // reads (Landweber, "Decision Problems for omega-Automata", 1969; Manna
  // and Pnueli, "A Hierarchy of Temporal Properties", 1990).
  void check(size_t index) const {
    std::vector<bool> seen(nodes.size(), false);
    check(index, seen);
  }
  void check(size_t index, std::vector<bool>& seen) const {
    if (seen[index]) {
      return;
    }
    seen[index] = true;
    const Node& node = nodes[index];
    const bool someStep =
        (node.kind == Kind::Loop && !node.all) ||
        (node.kind == Kind::Until && node.strong) ||
        (node.kind == Kind::Match && !node.all && machines[node.machine].open);
    const size_t begun = node.kind == Kind::Until ? node.right : node.left;
    if (someStep && !settles(begun)) {
      throw Owes{
          std::string(
              "a property that can hold by waiting for ever, such as `always`, "
              "a weak `until` or a weak sequence without an upper bound on its "
              "matches, is not supported under `s_eventually`, on the right of "
              "a strong `until`, or after `#-#` of a sequence without such a "
              "bound; `s_eventually always` of a Boolean is") +
          (severalClocks ? ". A weak part that waits for a clock that may stop "
                           "is such a property too"
                         : "")};
    }
    for (const size_t child : {node.left, node.right}) {
      if (child != kNoBound) {
        check(child, seen);
      }
    }
  }

  // Whether a part that is still open when the trace ends holds: the weak
  // forms do, the strong ones do not (IEEE 1800-2017, Annex F). A Boolean
  // and an `if` are open only while they wait for a tick of their clock: a
  // weak wait, and under a negation a strong one (Annex F, rewrite rules for
  // clocks).
  bool holdsAtEnd(size_t index) const {
    const Node& node = nodes[index];
    switch (node.kind) {
      case Kind::Sequence:
        return node.strong == node.negated;
      case Kind::Match:
      case Kind::Loop:
      case Kind::If:
        return node.all;
      case Kind::Boolean:
        return !node.negated;
      default:
        return !node.strong;
    }
  }
  // Whether the part is a strong operator without a bound: it must close and
  // can stay open for ever.
  bool waits(size_t index) const {
    const Node& node = nodes[index];
    switch (node.kind) {
      case Kind::Sequence:
        return node.strong != node.negated && machines[node.machine].open;
      case Kind::Match:
        return !node.all && machines[node.machine].open;
      case Kind::Loop:
        return !node.all;
      case Kind::Until:
        return node.strong;
      // A wait for a tick of a clock that may stop has no bound either.
      case Kind::Boolean:
        return node.stops && node.negated;
      case Kind::If:
        return node.stops && !node.all;
      case Kind::Range:
        return node.stops && node.strong;
      // The negation of a property that names itself has to leave the loop.
      case Kind::Instance:
        return node.strong;
      default:
        return false;
    }
  }
  // Whether an attempt may be at the part for ever. A part on a loop through
  // a name is of the kind of that loop, whatever its operator: the states on
  // a cycle with a greatest fixed point are recurring, those on a cycle with
  // a least one are not (Preugschat and Wilke, section 3.2).
  bool mayStay(size_t index) const {
    if (index < loops.size() && loops[index] != Loop::None) {
      return loops[index] == Loop::Stays;
    }
    return holdsAtEnd(index);
  }

  // Reads which parts are on a loop through a name. The construction asks
  // for definitions without alternation: a part that waits without a bound
  // on such a loop is of the kind of the loop, one that may wait for ever
  // in a property and one that must end in a negation (Preugschat and Wilke,
  // section 3.2). Otherwise the property is refused.
  void readLoops() {
    loops.assign(nodes.size(), Loop::None);
    if (instances.empty()) {
      return;
    }
    std::vector<std::vector<size_t>> under(nodes.size());
    std::vector<std::vector<size_t>> over(nodes.size());
    for (size_t index = 0; index < nodes.size(); ++index) {
      for (const size_t child : {nodes[index].left, nodes[index].right}) {
        if (child != kNoBound) {
          under[index].push_back(child);
          over[child].push_back(index);
        }
      }
    }
    const auto reached = [&](size_t from,
                             const std::vector<std::vector<size_t>>& edges) {
      std::vector<bool> seen(nodes.size(), false);
      std::vector<size_t> open = edges[from];
      while (!open.empty()) {
        const size_t index = open.back();
        open.pop_back();
        if (!seen[index]) {
          seen[index] = true;
          open.insert(open.end(), edges[index].begin(), edges[index].end());
        }
      }
      return seen;
    };
    for (size_t index = 0; index < nodes.size(); ++index) {
      const Node& node = nodes[index];
      if (node.kind != Kind::Instance) {
        continue;
      }
      const std::vector<bool> below = reached(index, under);
      const std::vector<bool> above = reached(index, over);
      for (size_t other = 0; other < nodes.size(); ++other) {
        if (below[other] && above[other]) {
          loops[other] = node.strong ? Loop::Leaves : Loop::Stays;
        }
      }
    }
    for (size_t index = 0; index < nodes.size(); ++index) {
      const Node& node = nodes[index];
      const bool unbounded =
          node.kind == Kind::Loop || node.kind == Kind::Until ||
          (node.kind == Kind::Match && machines[node.machine].open) ||
          ((node.kind == Kind::If || node.kind == Kind::Range) && node.stops);
      if (unbounded && loops[index] != Loop::None &&
          holdsAtEnd(index) != (loops[index] == Loop::Stays)) {
        throw Unsupported{kRecursiveAfterAWait};
      }
    }
  }

  // Whether a match with a step more comes from the places on the letter
  // that satisfies every Boolean.
  static bool matchAhead(const Machine& machine,
                         const std::vector<size_t>& places) {
    for (const size_t place : places) {
      for (const size_t index : machine.automaton.stepsFrom[place]) {
        const auto& step = machine.automaton.steps[index];
        if (step.top && machine.done.live[step.to]) {
          return true;
        }
      }
    }
    return false;
  }
  // Whether the property, or its open part at `where`, holds when one
  // letter follows for ever: with `top` the one that satisfies every
  // Boolean, else the one that satisfies none (IEEE 1800-2017, Annex F).
  // Under a negation the two letters change places, and the left side of
  // an implication is read under one.
  bool onLetter(size_t index, bool top, size_t where = 0) const {
    const Node& node = nodes[index];
    const auto child = [&](size_t other) { return onLetter(other, top); };
    switch (node.kind) {
      case Kind::Boolean:
        return top;
      case Kind::Sequence: {
        const auto& machine = machines[node.machine];
        const bool matches = matchAhead(machine, machine.sets[where]);
        return node.negated ? top || !matches : top && matches;
      }
      case Kind::And:
        return child(node.left) && child(node.right);
      case Kind::Or:
        return child(node.left) || child(node.right);
      case Kind::If:
        if (node.all) {
          return top || (child(node.left) &&
                         (node.right == kNoBound || child(node.right)));
        }
        return top && (child(node.left) ||
                       (node.right != kNoBound && child(node.right)));
      case Kind::Match: {
        const auto& machine = machines[node.machine];
        const bool matches = matchAhead(machine, machine.sets[where]);
        if (node.all) {
          return top || !matches || child(node.left);
        }
        return top && matches && child(node.left);
      }
      case Kind::Loop:
      case Kind::Range:
      case Kind::Abort:
        return child(node.left);
      case Kind::Until:
        if (node.with) {
          return child(node.left) && (child(node.right) || !node.strong);
        }
        return child(node.right) || (!node.strong && child(node.left));
      case Kind::Instance: {
        // On one letter the name has one value: the greatest solution of
        // the body for a property, the least one for a negation.
        if (std::find(walked.begin(), walked.end(), index) != walked.end()) {
          return !node.strong;
        }
        walked.push_back(index);
        const bool result = child(node.left);
        walked.pop_back();
        return result;
      }
    }
    return false;
  }

  Asked open(size_t node, size_t where) {
    const auto [entry, added] =
        partIndex.try_emplace({node, where}, parts.size());
    if (added) {
      parts.emplace_back(node, where);
    }
    return {{entry->second}};
  }

  // The value of a Boolean in the step being read.
  bool value(const PropertyTerm& term) {
    if (ticking != nullptr) {
      const auto ticks = clockTicks.find(&term);
      if (ticks != clockTicks.end() && ticks->second == ticking) {
        return true;
      }
    }
    BoolExpr* folded = compiler.boolean(term);
    if (folded == constTrue() || folded == constFalse()) {
      return folded == constTrue();
    }
    const auto missing = [&](const auto& self,
                             const PropertyTerm& part) -> std::optional<size_t> {
      if (part.op() == "leaf") {
        const auto index = parseCount(part.items[1]);
        return index && !decided[*index] ? index : std::nullopt;
      }
      for (const auto& item : part.items) {
        if (const auto found = self(self, item)) {
          return found;
        }
      }
      return std::nullopt;
    };
    if (const auto leaf = missing(missing, term)) {
      throw Undecided{*leaf};
    }
    return folded->evaluate({});
  }

  // Whether the clock of the node ticks in the step being read: every step
  // for a node without one.
  bool ticks(const Node& node) {
    if (node.clock == nullptr || value(*node.clock)) {
      moved = true;
      return true;
    }
    moved = moved || node.stops;
    return false;
  }
  // Whether the abort ends what is under it in the step being read: a
  // synchronous one at the ticks of its clock only.
  bool aborted(const Node& abort) {
    return (abort.anyStep || abort.clock == nullptr || value(*abort.clock)) &&
           value(*abort.term);
  }

  // The places of a sequence after the step being read.
  std::vector<size_t> advance(const Machine& machine, size_t set) {
    std::vector<size_t> next;
    for (const size_t place : machine.sets[set]) {
      for (const size_t index : machine.automaton.stepsFrom[place]) {
        const auto& step = machine.automaton.steps[index];
        if (step.real && machine.done.useful[step.to] &&
            std::all_of(step.asks.begin(), step.asks.end(),
                        [&](const auto& ask) {
                          return value(*ask.first) != ask.second;
                        })) {
          next.push_back(step.to);
          moved = moved || !step.wait;
        }
      }
    }
    return reach(machine, std::move(next));
  }
  static size_t setOf(Machine& machine, const std::vector<size_t>& places) {
    const auto [entry, added] =
        machine.setIndex.try_emplace(places, machine.sets.size());
    if (added) {
      if (machine.sets.size() == kMaxSets) {
        tooLarge();
      }
      machine.sets.push_back(places);
    }
    return entry->second;
  }

  // What a sequence asks after the step being read. A strong sequence holds
  // at a match and fails when none can come any more; a weak one fails when
  // none can come on the letter that satisfies every Boolean. Under a
  // negation the two results change places.
  Asked stepSequence(size_t index, size_t set) {
    const Node& node = nodes[index];
    Machine& machine = machines[node.machine];
    const std::vector<size_t> next = advance(machine, set);
    if (std::binary_search(next.begin(), next.end(), machine.out)) {
      return constant(!node.negated);
    }
    if (node.strong ? next.empty() : !matchAhead(machine, next)) {
      return constant(node.negated);
    }
    return open(index, setOf(machine, next));
  }
  // The right side begins in every step that ends a match of the left side,
  // and the left side goes on while it can match again.
  Asked stepMatch(size_t index, size_t set) {
    const Node& node = nodes[index];
    Machine& machine = machines[node.machine];
    const std::vector<size_t> next = advance(machine, set);
    Asked result = constant(node.all);
    if (std::binary_search(next.begin(), next.end(), machine.out)) {
      result = begin(node.left);
      if (node.all ? isFalse(result) : result.empty()) {
        return result;
      }
    }
    const bool again = std::any_of(next.begin(), next.end(), [&](size_t place) {
      const auto& leaving = machine.automaton.stepsFrom[place];
      return std::any_of(leaving.begin(), leaving.end(), [&](size_t taken) {
        const auto& step = machine.automaton.steps[taken];
        return step.real && machine.done.useful[step.to];
      });
    });
    return again ? join(node, std::move(result),
                        open(index, setOf(machine, next)))
                 : result;
  }
  // `step` is the step of the range that is being read, counted from the
  // one where the range began.
  Asked stepRange(size_t index, size_t step) {
    const Node& node = nodes[index];
    if (!ticks(node)) {
      return open(index, step);
    }
    if (step < node.low) {
      return open(index, step + 1);
    }
    Asked result = begin(node.left);
    return step < node.high ? join(node, std::move(result),
                                   open(index, step + 1))
                            : result;
  }

  // What the property asks after the step being read, when an attempt of it
  // begins in that step.
  Asked begin(size_t index) {
    const Node& node = nodes[index];
    // Between the ticks of its clock a part waits as it is.
    if ((node.kind == Kind::Boolean || node.kind == Kind::If ||
         node.kind == Kind::Loop || node.kind == Kind::Until) &&
        !ticks(node)) {
      return open(index, 0);
    }
    switch (node.kind) {
      case Kind::Boolean:
        return constant(value(*node.term) != node.negated);
      case Kind::Sequence:
        return stepSequence(index, 0);
      case Kind::And: {
        Asked left = begin(node.left);
        return isFalse(left) ? left : both(std::move(left), begin(node.right));
      }
      case Kind::Or: {
        Asked left = begin(node.left);
        return left.empty() ? left : either(left, begin(node.right));
      }
      case Kind::If:
        if (value(*node.term)) {
          return begin(node.left);
        }
        return node.right != kNoBound ? begin(node.right) : constant(node.all);
      case Kind::Match:
        return stepMatch(index, 0);
      case Kind::Loop:
        // `always p`: p now, and `always p` from the next step on.
        // `s_eventually p`: p now, or `s_eventually p` from the next step on.
        return join(node, begin(node.left), open(index, 0));
      case Kind::Range:
        return stepRange(index, 0);
      case Kind::Until: {
        // `p until q`: q now, or p now and `p until q` from the next step on.
        // The `_with` forms: p now, and q now or the same from the next step.
        Asked left = begin(node.left);
        Asked right = begin(node.right);
        if (node.with) {
          return both(std::move(left), either(right, open(index, 0)));
        }
        return either(right, both(std::move(left), open(index, 0)));
      }
      case Kind::Abort:
        // In a step where the condition holds, the operand is read on the
        // letter that satisfies every Boolean from that step on for
        // `accept_on`, and on the one that satisfies none for `reject_on`
        // (IEEE 1800-2017, Annex F).
        if (aborted(node)) {
          return constant(onLetter(node.left, node.all));
        }
        return begin(node.left);
      case Kind::Instance: {
        // The body begins. A name comes after a step in time (IEEE
        // 1800-2017, 16.12.17, restriction 3), so the instance is not met
        // again while its first step is read.
        if (std::find(beginning.begin(), beginning.end(), index) !=
            beginning.end()) {
          throw Unsupported{kRecursiveAtOnce};
        }
        struct Reading {
          std::vector<size_t>& list;
          ~Reading() { list.pop_back(); }
        };
        beginning.push_back(index);
        const Reading reading{beginning};
        return begin(node.left);
      }
    }
    return constant(false);
  }
  // What an open part asks after the step being read. Of the aborts around
  // it, the outermost one whose condition holds ends it.
  Asked step(size_t part) {
    const auto [index, where] = parts[part];
    const Node& node = nodes[index];
    for (const size_t scope : node.scopes) {
      if (aborted(nodes[scope])) {
        return constant(onLetter(index, nodes[scope].all, where));
      }
    }
    switch (node.kind) {
      case Kind::Sequence:
        return stepSequence(index, where);
      case Kind::Match:
        return stepMatch(index, where);
      case Kind::Range:
        return stepRange(index, where);
      default:
        return begin(index);
    }
  }

  // What an open part asks after a step between two ticks. Nothing but an
  // asynchronous abort is seen there (IEEE 1800-2017, 16.12.14): it ends the
  // part as it does at a tick.
  Asked pause(size_t part) {
    const auto [index, where] = parts[part];
    for (const size_t scope : nodes[index].scopes) {
      if (nodes[scope].anyStep && value(*nodes[scope].term)) {
        return constant(onLetter(index, nodes[scope].all, where));
      }
    }
    return {{part}};
  }

  // Where every value of the leaves leads: `ask` is read with the leaves
  // decided so far, and a Boolean without a value splits the step on one
  // more leaf.
  // The second half of a key: the step is one that can be taken for ever.
  template <typename Ask>
  void decide(const Ask& ask, BoolExpr* inStep, size_t count,
              std::map<std::pair<Asked, bool>, BoolExpr*>& into) {
    if (inStep == constFalse()) {
      return;
    }
    std::optional<size_t> split;
    try {
      moved = false;
      Asked next = ask();
      const auto [entry, added] = into.try_emplace(
          std::make_pair(std::move(next), !severalClocks || moved), inStep);
      if (!added) {
        entry->second = orExpr(entry->second, inStep);
      }
    } catch (const Undecided& undecided) {
      split = undecided.leaf;
    }
    if (!split) {
      return;
    }
    if (count == kMaxDeciding) {
      throw Unsupported{"this property is supported when at most " +
                        std::to_string(kMaxDeciding) +
                        " conditions decide one of its steps"};
    }
    BoolExpr* signal = signals[*split];
    for (const bool chosen : {false, true}) {
      // A leaf that reads the same signal has the same value.
      for (size_t leaf = 0; leaf < signals.size(); ++leaf) {
        if (signals[leaf] == signal) {
          decided[leaf] = true;
          compiler.leaves_[leaf] = chosen ? constTrue() : constFalse();
        }
      }
      decide(ask, andExpr(inStep, chosen ? signal : notExpr(signal)),
             count + 1, into);
    }
    for (size_t leaf = 0; leaf < signals.size(); ++leaf) {
      if (signals[leaf] == signal) {
        decided[leaf] = false;
        compiler.leaves_[leaf] = signal;
      }
    }
  }
};

// 1 in a step where an attempt of `property`, begun in a step where `start`
// was 1, is found violated: it has an alternative with no part left.
//
// An attempt can also be violated without such a step: when a part that
// must close stays open for ever. An alternative holds at least one part
// that may stay open, or it owes, and a property with an alternative that
// owes is not supported here.
//
// A property with a part on another clock is followed so from the step where
// its attempts begin, one step of the model at a time: the bits move in
// every step, and a failure is reported in the step that shows it.
BoolExpr* PropertyCompiler::failByParts(const PropertyTerm& property,
                                        BoolExpr* start, bool atTicks) {
  const bool severalClocks = containsClock(property);
  // What waits, or has waited, for the first tick of a clock that may stop
  // is followed from the start of the whole property, where that wait is
  // counted. With `atTicks` the start is one attempt of the whole property.
  if (conditions_ != constTrue() || rejecting_ || waiting_ != nullptr ||
      guard_ != clock_ ||
      (severalClocks && ((start != tick_ && !atTicks) || clock_ != tick_)) ||
      (mayStop() &&
       (entered_.count(start) != 0 || clockOf(start) != clock_)) ||
      (clockOf(start) != clock_ && beginsWithAbort(property))) {
    throw Parts::NotRead{};
  }
  Parts all(*this);
  if (severalClocks) {
    all.severalClocks = true;
    all.clock = tickTerm_;
    all.stops = mayStop();
    all.begun = tick_;
    if (tickTerm_ != nullptr) {
      all.clockTicks.emplace(tickTerm_, tick_);
    }
  } else {
    start = here(start);
  }
  const size_t root = all.build(property, false, {});
  all.readLoops();
  all.check(root);
  // A property with no strong operator without a bound is a safety property
  // (Sistla, "Safety, Liveness and Fairness in Temporal Logic", 1994; restated
  // by Zhu, Tabajara, Li, Pu and Vardi, "A Symbolic Approach to Safety LTL
  // Synthesis", 2017, theorem 2): its attempts fail in a step or not at all.
  // With such an operator an attempt can also be violated by waiting for ever,
  // which the alternatives below do not tell: failOneAttempt follows such a
  // property.
  for (size_t node = 0; node < all.nodes.size(); ++node) {
    if (all.waits(node)) {
      throw Parts::Owes{};
    }
  }

  // Alternative 0 is the attempt that begins: it asks the property itself.
  using Alternative = Parts::Alternative;
  using Asked = Parts::Asked;
  constexpr size_t kFailed = kNoBound;
  std::vector<Alternative> alternatives{{}};
  std::map<Alternative, size_t> alternativeIndex;
  // By alternative: the step in which it is left, and where to. At a tick,
  // and between two ticks, where only an asynchronous abort moves it. With a
  // part on another clock: in a step of the model, and in one where every
  // part only waits for a tick of a clock that never stops.
  using Moves = std::vector<std::pair<BoolExpr*, std::vector<size_t>>>;
  std::vector<Moves> moves;
  std::vector<Moves> pauses;
  std::vector<Moves> waits;
  for (size_t index = 0; index < alternatives.size(); ++index) {
    // An attempt begins at a tick of the clock of the property.
    all.ticking = severalClocks && index == 0 ? tick_ : nullptr;
    const auto movesOf = [&](bool atTick, Moves* waiting) {
      std::map<std::pair<Asked, bool>, BoolExpr*> when;
      all.decide(
          [&]() {
            if (index == 0) {
              return all.begin(root);
            }
            Asked asked = Parts::constant(false);
            for (const size_t part : alternatives[index]) {
              asked = Parts::either(
                  asked, atTick ? all.step(part) : all.pause(part));
              if (asked.empty()) {
                break;
              }
            }
            return asked;
          },
          constTrue(), 0, when);
      Moves result;
      for (const auto& [key, inStep] : when) {
        std::vector<size_t> targets;
        for (const auto& alternative : key.first) {
          if (alternative.empty()) {
            targets = {kFailed};
            break;
          }
          const auto [entry, added] =
              alternativeIndex.try_emplace(alternative, alternatives.size());
          if (added) {
            if (alternatives.size() == kMaxSets) {
              Parts::tooLarge();
            }
            alternatives.push_back(alternative);
          }
          targets.push_back(entry->second);
        }
        (key.second ? result : *waiting)
            .emplace_back(inStep, std::move(targets));
      }
      return result;
    };
    waits.emplace_back();
    moves.push_back(movesOf(true, &waits.back()));
    pauses.push_back(all.pauses && index != 0 ? movesOf(false, nullptr)
                                              : Moves{});
  }

  const size_t count = alternatives.size();
  std::vector<bool> atEnd(count, false);
  for (size_t index = 1; index < count; ++index) {
    const auto& held = alternatives[index];
    atEnd[index] = std::any_of(held.begin(), held.end(), [&](size_t part) {
      return all.holdsAtEnd(all.parts[part].first);
    });
  }

  // at[i]: an attempt asks alternative i in this step.
  std::vector<size_t> vars(count, 0);
  std::vector<BoolExpr*> at(count, constFalse());
  BoolExpr* ends = constFalse();
  at[0] = start;
  for (size_t index = 1; index < count; ++index) {
    vars[index] = allocateVar_();
    at[index] = severalClocks ? BoolExpr::Var(vars[index]) : state(vars[index]);
    if (!atEnd[index] && !all.pauses && !severalClocks) {
      ends = orExpr(ends, BoolExpr::Var(vars[index]));
    }
  }
  std::vector<BoolExpr*> next(count, constFalse());
  BoolExpr* fail = constFalse();
  for (size_t index = 0; index < count; ++index) {
    for (const auto* steps : {&moves[index], &waits[index]}) {
      for (const auto& [inStep, targets] : *steps) {
        BoolExpr* taken = andExpr(at[index], inStep);
        for (const size_t target : targets) {
          if (target == kFailed) {
            fail = orExpr(fail, taken);
            continue;
          }
          next[target] = orExpr(next[target], taken);
        }
      }
    }
    // Between two ticks the bits are read as they are.
    for (const auto& [inStep, targets] : pauses[index]) {
      BoolExpr* between = andExpr(inStep, notExpr(clock_));
      BoolExpr* taken = andExpr(BoolExpr::Var(vars[index]), between);
      for (const size_t target : targets) {
        if (target == kFailed) {
          betweenTicks_ = orExpr(betweenTicks_, taken);
          continue;
        }
        next[target] = orExpr(next[target], taken);
      }
    }
  }
  // With an abort that is seen between the ticks, the bits move in every
  // step; they keep their value there when no abort holds.
  const auto addBit = [&](size_t var, BoolExpr* value) {
    if (all.pauses || severalClocks) {
      addFreeBit(var, value);
    } else {
      monitor_.push_back({var, value});
    }
  };
  for (size_t index = 1; index < count; ++index) {
    addBit(vars[index], next[index]);
  }
  if (mayStop() && ends != constFalse()) {
    // An alternative that does not hold when the trace ends asks for a tick.
    obligations_.push_back({ends, constTrue()});
  }
  for (size_t index = 1; mayStop() && all.pauses && index < count; ++index) {
    if (atEnd[index]) {
      continue;
    }
    // With aborts between the ticks, each one asks on its own: for a tick,
    // or for an abort that ends it.
    BoolExpr* ended = constFalse();
    for (const auto& [inStep, targets] : pauses[index]) {
      if (targets != std::vector<size_t>{index}) {
        ended = orExpr(ended, inStep);
      }
    }
    BoolExpr* asks = BoolExpr::Var(vars[index]);
    obligations_.push_back({asks, constTrue()});
    aborts_.push_back({monitor_.size(), monitor_.size(),
                       obligations_.size() - 1, obligations_.size(),
                       andExpr(asks, ended), false});
  }
  if (severalClocks) {
    severalClocks_ = true;
    if (fail != constFalse()) {
      elsewhere_.push_back(fail);
    }
    return constFalse();
  }
  return fail;
}

// A property that an attempt can violate by waiting for ever has no monitor
// of the kind above, where one set of bits serves every attempt. One attempt
// is followed instead, on traces without an end.
//
// The automaton is the one of the negated property, built by the same rules
// with the negation moved down: a state is a subformula with its negation,
// or a sequence at a set of places (Vardi, 1996, theorem 22; Bustan, Fisman
// and Havlicek, 2005, section 3). The attempt violates the property when
// that automaton accepts the trace from the step where the attempt begins.
// It is run one way. A variable that is free in every step picks the step
// where the attempt begins, and others pick, for each `or` of open parts,
// the part that is followed, as the variables of the tableau of the liveness
// check are free (Clarke, Grumberg and Hamaguchi, "Another Look at LTL Model
// Checking", 1994). Two sets of open parts are kept, with one bit per part
// (Miyano and Hayashi, "Alternating Finite Automata on omega-Words", 1984,
// theorem 5.1; Bustan, Fisman and Havlicek, proposition 2.1): the parts that
// the attempt is at, and those of them that must still be left, which are
// the parts of the negation that fail when they stay open for ever. When the
// second set is empty it is filled again from the first one. The automaton
// accepts when no part fails and the second set is empty again and again:
// an obligation, for the search of a trace without an end. No step reports
// anything.
//
// The automaton is used as it is built: no two parts are joined into one,
// and whether a part must be left is settled when it is built, by its
// operator alone, or for a part on a loop through the name of a recursive
// property by that property (Parts::mayStay).
//
// A property with a part on another clock, on a clock that may stop, or
// with an abort that is seen between the ticks, is followed from the step
// where its attempts begin, one step of the model at a time. Each part
// waits for the ticks of its own clock, by the rewrite rules for clocks
// that define the property (IEEE 1800-2017, Annex F.5.1): the automaton is
// the one of the property those rules give. A part that waits for a tick is
// open as any other part: a strong wait must be left, a weak one may stay
// open for ever.
BoolExpr* PropertyCompiler::failOneAttempt(const PropertyTerm& property,
                                           BoolExpr* start) {
  // Outside the operators that end or hold attempts from around them.
  bool everyStep = containsClock(property) || mayStop();
  if (clock_ != tick_ || guard_ != clock_ || conditions_ != constTrue() ||
      rejecting_ || waiting_ != nullptr || clockOf(start) != clock_) {
    throw Parts::NotRead{};
  }
  std::optional<Parts> read;
  size_t root = 0;
  for (;;) {
    // Every step is read from the start of the whole property.
    if (everyStep && start != tick_) {
      throw Parts::NotRead{};
    }
    read.emplace(*this);
    if (everyStep) {
      read->severalClocks = true;
      read->clock = tickTerm_;
      read->stops = mayStop();
      read->begun = tick_;
      if (tickTerm_ != nullptr) {
        read->clockTicks.emplace(tickTerm_, tick_);
      }
    }
    root = read->build(property, true, {});
    if (!read->pauses) {
      break;
    }
    everyStep = true;
  }
  read->readLoops();
  Parts& all = *read;
  // With `everyStep` a bit moves in every step of the model, and an attempt
  // is at a part in the steps where its bit is 1.
  const auto at = [&](size_t var) {
    return everyStep ? BoolExpr::Var(var) : state(var);
  };
  const auto addBit = [&](size_t var, BoolExpr* next) {
    if (everyStep) {
      addFreeBit(var, next);
    } else {
      monitor_.push_back({var, next});
    }
  };
  using Alternative = Parts::Alternative;
  using Asked = Parts::Asked;
  // By source, the attempt as it begins and then each open part: in which
  // step it asks what.
  std::vector<std::vector<std::pair<BoolExpr*, Asked>>> moves;
  for (size_t source = 0; source <= all.parts.size(); ++source) {
    if (all.parts.size() > kMaxSets) {
      Parts::tooLarge();
    }
    std::map<std::pair<Asked, bool>, BoolExpr*> when;
    // An attempt begins at a tick of the clock of the property.
    all.ticking = everyStep && source == 0 ? tick_ : nullptr;
    all.decide(
        [&]() { return source == 0 ? all.begin(root) : all.step(source - 1); },
        constTrue(), 0, when);
    moves.emplace_back();
    for (const auto& [key, inStep] : when) {
      moves.back().emplace_back(inStep, key.first);
    }
  }
  const size_t count = all.parts.size();
  const auto choice = [&]() {
    if (choices_.size() == kMaxSets) {
      Parts::tooLarge();
    }
    choices_.push_back(allocateVar_());
    return BoolExpr::Var(choices_.back());
  };
  // One attempt begins, in a step that the first variable picks.
  const size_t begunVar = allocateVar_();
  BoolExpr* begins =
      andExpr(start, andExpr(choice(), notExpr(BoolExpr::Var(begunVar))));
  std::vector<size_t> atVar(count, 0);
  std::vector<size_t> owedVar(count, kNoBound);
  BoolExpr* owing = constFalse();
  for (size_t part = 0; part < count; ++part) {
    atVar[part] = allocateVar_();
    if (!all.mayStay(all.parts[part].first)) {
      owedVar[part] = allocateVar_();
      owing = orExpr(owing, BoolExpr::Var(owedVar[part]));
    }
  }
  // Which part of an `or` of parts is followed: the first one whose variable
  // is 1, or the last one. Each source picks for itself.
  std::map<std::pair<size_t, Alternative>, std::vector<BoolExpr*>> followed;
  const auto follows = [&](size_t source, const Alternative& alternative)
      -> const std::vector<BoolExpr*>& {
    const auto [entry, added] = followed.try_emplace({source, alternative});
    if (added) {
      BoolExpr* noneBefore = constTrue();
      for (size_t i = 0; i + 1 < alternative.size(); ++i) {
        BoolExpr* picked = choice();
        entry->second.push_back(andExpr(noneBefore, picked));
        noneBefore = andExpr(noneBefore, notExpr(picked));
      }
      entry->second.push_back(noneBefore);
    }
    return entry->second;
  };
  std::vector<BoolExpr*> nextAt(count, constFalse());
  std::vector<BoolExpr*> nextOwed(count, constFalse());
  BoolExpr* fails = constFalse();
  for (size_t source = 0; source <= count; ++source) {
    BoolExpr* from = begins;
    // What the source leads to is owed when the source is, and when nothing
    // is owed: the second set is then filled again.
    BoolExpr* owed = constTrue();
    if (source != 0) {
      from = at(atVar[source - 1]);
      owed = notExpr(owing);
      if (owedVar[source - 1] != kNoBound) {
        owed = orExpr(owed, BoolExpr::Var(owedVar[source - 1]));
      }
    }
    for (const auto& [inStep, asked] : moves[source]) {
      BoolExpr* taken = andExpr(from, inStep);
      for (const auto& alternative : asked) {
        if (alternative.empty()) {
          fails = orExpr(fails, taken);
          continue;
        }
        const auto& picks = follows(source, alternative);
        for (size_t i = 0; i < alternative.size(); ++i) {
          const size_t part = alternative[i];
          BoolExpr* reached = andExpr(taken, picks[i]);
          nextAt[part] = orExpr(nextAt[part], reached);
          if (owedVar[part] != kNoBound) {
            nextOwed[part] = orExpr(nextOwed[part], andExpr(reached, owed));
          }
        }
      }
    }
  }
  addBit(begunVar, orExpr(BoolExpr::Var(begunVar), begins));
  for (size_t part = 0; part < count; ++part) {
    addBit(atVar[part], nextAt[part]);
    if (owedVar[part] != kNoBound) {
      addBit(owedVar[part], nextOwed[part]);
    }
  }
  // After the step where the attempt begins some part must fail, unless the
  // second set stays filled for good. With `everyStep` both are read in
  // every step of the model.
  if (everyStep) {
    severalClocks_ = true;
    markBitClock(constTrue());
  }
  obligations_.push_back(
      {begins, fails, owing == constFalse() ? nullptr : owing});
  if (everyStep) {
    markBitClock(clock_);
  }
  return constFalse();
}

// 1 in a step where an attempt of `property`, begun in a step where `start`
// was 1, is found violated. A form that the operators do not read one by
// one is followed through its open parts, and one that an attempt can
// violate by waiting for ever, for one attempt.
BoolExpr* PropertyCompiler::failProperty(const PropertyTerm& property,
                                         BoolExpr* start) {
  const PropertyCompiler before = *this;
  const std::vector<BoolExpr*> noted =
      waiting_ != nullptr ? *waiting_ : std::vector<BoolExpr*>{};
  try {
    if (containsRecursion(property) && containsClock(property)) {
      // Read through its open parts, where the instance and every part count
      // the ticks of their own clock.
      throw Unsupported{kRecursiveClocks};
    }
    return failDirect(property, start);
  } catch (const Unsupported& direct) {
    *this = before;
    if (waiting_ != nullptr) {
      *waiting_ = noted;
    }
    try {
      return failByParts(property, start);
    } catch (const Parts::NotRead&) {
      throw direct;
    } catch (const Parts::Owes& owes) {
      const auto restore = [&]() {
        *this = before;
        if (waiting_ != nullptr) {
          *waiting_ = noted;  // LCOV_EXCL_LINE
        }
      };
      restore();
      // A hit of a property that holds by lasting for ever is searched from
      // finishHit, for the property as a whole.
      if (!hit_) {
        try {
          return failOneAttempt(property, start);
        } catch (const Parts::NotRead&) {
          restore();
        }
      }
      if (!owes.reason.empty()) {
        throw Unsupported{owes.reason};
      }
      if (direct.reason.rfind(kOwesAsAWhole, 0) == 0) {
        throw direct;
      }
      throw Unsupported{kOwesAsAWhole + direct.reason};
    }
  }
}

// Clears what the last compilation left and reads the gate of the property
// clock, when the property has one: (clock_iff gate property).
const PropertyTerm& PropertyCompiler::begin(const PropertyTerm& property,
                                            bool joined) {
  monitor_.clear();
  history_.clear();
  obligations_.clear();
  choices_.clear();
  hit_ = false;
  rejecting_ = false;
  notUnderWay_.clear();
  aborts_.clear();
  betweenTicks_ = constFalse();
  notAborted_ = constTrue();
  recursions_.clear();
  // (clock_edge ticks property): the ticks of a clock that never stops, one
  // of several clocks of the design.
  endless_ = isOp(property, "clock_edge", 3) && isBoolean(property.items[1]);
  const bool gated = endless_ || (isOp(property, "clock_iff", 3) &&
                                  isBoolean(property.items[1]));
  tick_ = gated ? boolean(property.items[1]) : constTrue();
  tickTerm_ = gated ? &property.items[1] : nullptr;
  everyStep_ = false;
  stepClock_ = nullptr;
  stepStops_ = false;
  const PropertyTerm* body = gated ? &property.items[2] : &property;
  // Of two clocks in a row the second one counts (IEEE 1800-2017, Annex F,
  // rewrite rules for clocks).
  while (gated && isClockNode(*body)) {
    tick_ = boolean(body->items[1]);
    tickTerm_ = &body->items[1];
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
  entered_.clear();
  aligned_.clear();
  nextSteps_.clear();
  elsewhere_.clear();
  severalClocks_ = false;
  if (abortsFirstMatchInProduct(*body)) {
    throw Unsupported{"an abort operator around `first_match` inside "
                      "`intersect` or `within` is not supported"};
  }
  if (!joined && recursionUnderNegation(*body)) {
    throw Unsupported{kRecursiveNegated};
  }
  // A property with recursive instances holds when every unrolling of it
  // holds (IEEE 1800-2017, Annex F.7). That is what its instances say, each
  // one the greatest solution of its definition, where the operators around
  // a name keep the limit of a falling chain of sets: the greatest fixed
  // point of such an operator is the limit of its finite unrollings (Kura,
  // Unno and Tsukada, "Supermartingales for Unique Fixed Points: A Unified
  // Approach to Lower Bound Verification", arXiv 2504.04132, section 2.1,
  // the dual of Kleene's theorem). A step in time, `and` and `or` keep that
  // limit (Cirstea, "Linear-time logics - a coalgebraic perspective", 2024,
  // section 2.7). `always` and the weak `until` are recursive properties of
  // those three (IEEE 1800-2017, 16.12.17), `|->` asks for its right side
  // after every match of its left one (Annex F.5.3.1), and an abort adds a
  // condition to the steps under it (Eisner, Fisman, Havlicek, Lustig,
  // McIsaac and Van Campenhout, "Reasoning with Temporal Logic on Truncated
  // Paths", CAV 2003, section 4; 16.12.17 has aborts in a recursive
  // property). An operator that has to find one of its steps, without a
  // bound on when, does not keep it.
  const auto searches = [&](const auto& self, const PropertyTerm& term) -> bool {
    const auto& op = term.op();
    if ((op == "followed_by" || op == "followed_by_next") &&
        term.items.size() == 3 && isSequence(term.items[1]) &&
        containsRecursion(term.items[2]) &&
        !longestMatch(withoutClocks(term.items[1]))) {
      return true;
    }
    if ((op == "s_eventually" || op == "s_until" || op == "s_until_with") &&
        containsRecursion(term)) {
      return true;
    }
    return std::any_of(term.items.begin(), term.items.end(),
                       [&](const PropertyTerm& item) { return self(self, item); });
  };
  if (containsRecursion(*body) && searches(searches, *body)) {
    throw Unsupported{kRecursiveAfterAWait};
  }
  if (containsClock(*body)) {
    if (repeatsAcrossClocks(*body)) {
      throw Unsupported{kOnlyConcatAcrossClocks};
    }
    // An attempt begins at each tick of the one leading clock of the
    // property (IEEE 1800-2017, 16.16 and 16.16.1).
    std::set<BoolExpr*> leading;
    leadingClocks(*body, tick_, leading);
    if (leading.size() != 1) {
      throw Unsupported{"the standard asks that a property begins on one "
                        "clock only (IEEE 1800-2017, 16.16)"};
    }
    if (*leading.begin() != tick_) {
      throw Unsupported{"a property whose first part is on another clock "
                        "than the one written in front of it is not "
                        "supported yet"};
    }
  }
  return *body;
}

// The clocks of the parts that an attempt of `term` reads first, its
// semantic leading clocks (IEEE 1800-2017, 16.16.1), where `around` is the
// clock that the term inherits. With `waits`: see firstClocks.
void PropertyCompiler::leadingClocks(const PropertyTerm& term, BoolExpr* around,
                                     std::set<BoolExpr*>& clocks,
                                     bool waits) const {
  std::vector<const PropertyTerm*> nodes;
  firstClocks(term, nullptr, waits, nodes);
  for (const auto* node : nodes) {
    if (node != nullptr && !isBoolean(node->items[1])) {
      malformed("clock ticks");
    }
    clocks.insert(node == nullptr ? around : boolean(node->items[1]));
  }
}

// The step where what is under a clock begins, for an attempt handed over
// in `start` on the clock `from`: the first tick of the clock entered, for a
// body that begins on it. A body that begins on a clock of its own waits for
// that one only (IEEE 1800-2017, 16.16.1).
BoolExpr* PropertyCompiler::enter(const PropertyTerm& body, BoolExpr* start,
                                  BoolExpr* from, bool property) {
  if (from == clock_) {
    return start;
  }
  std::set<BoolExpr*> leading;
  leadingClocks(body, clock_, leading, true);
  if (leading.count(clock_) == 0) {
    track(start, from);
    return start;
  }
  if (leading.size() != 1) {
    throw Unsupported{"a part that begins on a clock of its own, beside one "
                      "that begins on the clock around them, right after a "
                      "change of clock is not supported yet"};
  }
  if (property && beginsWithAbort(body)) {
    throw Unsupported{kAbortAfterClockChange};
  }
  return alignTo(start, from, clock_);
}

// A strong operator also asks for every tick it waits for (IEEE 1800-2017,
// Annex F, rewrite rules for clocks). A clock that ticks in every step or
// never stops asks nothing. A clock
// of the design never stops: the clock of a system that runs without end is a
// sequence of ticks without end (Zhang, Mallet, Zhang and Liu, "Specification
// and Verification of Multi-Clock Systems Using a Temporal Logic with Clock
// Constraints", Formal Aspects of Computing, 2024, definition 2.1).
bool PropertyCompiler::mayStop() const {
  return clock_ != constTrue() && !clockEndless_;
}

// A strong part whose attempts come from the ticks of another clock waits
// for the first tick of its own, and fails when that tick never comes (IEEE
// 1800-2017, Annex F, rewrite rules for clocks). On a clock that may stop
// that wait is followed through the open parts of the whole property.
void PropertyCompiler::strongBegins(BoolExpr* start) const {
  if (mayStop() && (clockOf(start) != clock_ || entered_.count(start) != 0)) {
    throw Unsupported{"a strong part that waits for the first tick of a "
                      "clock that may stop is not supported in this place"};
  }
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

// Puts, in place of the variable that stands for the calls of each instance
// of a recursive property, the attempts that reach them. A call comes after
// a positive advance in time (IEEE 1800-2017, 16.12.17, restriction 3), so
// those attempts are read from monitor bits and from the values of the step,
// not from a call of the same step: putting them into one another ends.
BoolExpr* PropertyCompiler::resolveRecursions(BoolExpr* signal) {
  if (recursions_.empty()) {
    return signal;
  }
  std::unordered_map<size_t, BoolExpr*> reached;
  for (const auto& [index, instance] : recursions_) {
    if (!instance.defined) {
      malformed("call of an instance that is not written");
    }
    BoolExpr* calls = constFalse();
    for (const auto& [token, around] : instance.calls) {
      // An abort ends the attempts under it. The body was compiled for the
      // aborts around the place where the instance is written.
      if (around != instance.around) {
        throw Unsupported{kRecursiveUnderAbort};  // LCOV_EXCL_LINE
      }
      calls = orExpr(calls, token);
    }
    reached.emplace(instance.var, calls);
  }
  const auto open = [&](BoolExpr* value) {
    const auto support = value->getSupportVars();
    return std::any_of(support.begin(), support.end(), [&](size_t var) {
      return reached.find(var) != reached.end();
    });
  };
  for (size_t round = 0;; ++round) {
    bool anyOpen = false;
    std::unordered_map<BoolExpr*, BoolExpr*> memo;
    auto next = reached;
    for (auto& [var, value] : next) {
      value = substituteBoolExprVariableExpressions(value, reached, memo);
      anyOpen = anyOpen || open(value);
    }
    reached = std::move(next);
    if (!anyOpen) {
      break;
    }
    if (round == recursions_.size()) {
      throw Unsupported{"a recursive property whose instance comes without "
                        "a positive advance in time"};
    }
  }
  std::unordered_map<BoolExpr*, BoolExpr*> memo;
  const auto resolved = [&](BoolExpr* value) {
    return substituteBoolExprVariableExpressions(value, reached, memo);
  };
  for (auto& bit : monitor_) {
    bit.next = resolved(bit.next);
  }
  for (auto& obligation : obligations_) {
    obligation.trigger = resolved(obligation.trigger);
    obligation.target = resolved(obligation.target);
    obligation.stay = resolved(obligation.stay);
  }
  for (auto& abort : aborts_) {
    abort.condition = resolved(abort.condition);
  }
  for (auto& part : elsewhere_) {
    part = resolved(part);  // LCOV_EXCL_LINE
  }
  betweenTicks_ = resolved(betweenTicks_);
  return resolved(signal);
}

CompiledProperty PropertyCompiler::finish(BoolExpr* signal) {
  signal = resolveRecursions(signal);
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
  result.choices = std::move(choices_);
  choices_.clear();
  return result;
}

CompiledProperty PropertyCompiler::compileViolation(const PropertyTerm& property,
                                                    bool joined) {
  try {
    const PropertyTerm lifted = liftClocks(property);
    const PropertyTerm& body = begin(lifted, joined);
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

std::optional<PropertyTerm> PropertyCompiler::notVacuous(
    const PropertyTerm& property, const PropertyTerm* ticks, bool begun) const {
  // The rules of IEEE 1800, 16.14.8, for the operators below. A Boolean
  // written with an implication or an `if` follows them too.
  if (isSequence(property)) {
    return std::nullopt;
  }
  const auto& op = property.op();
  const auto& items = property.items;
  const auto list = [](const std::string& name, std::vector<PropertyTerm> operands) {
    PropertyTerm term;
    term.items.emplace_back();
    term.items.back().isAtom = true;
    term.items.back().atom = name;
    for (auto& operand : operands) {
      term.items.push_back(std::move(operand));
    }
    return term;
  };
  if (op == "call" && items.size() == 2) {
    // Read where its instance is.
    return property;
  }
  if (op == "recursive" && items.size() == 3) {
    // An attempt of an instance of a property is not vacuous when the
    // attempt of its body is not (IEEE 1800-2017, 16.14.8). For a name
    // inside its own body that rule has no base, so the instance is read
    // where the body is decided without the name.
    auto body = notVacuous(items[2], ticks, begun);
    if (body && namesOutside(*body, {})) {
      throw Unsupported{kRecursiveVacuity};
    }
    return body;
  }
  const bool abort = op == "accept_on" || op == "reject_on" ||
                     op == "sync_accept_on" || op == "sync_reject_on";
  if (!begun && op != "not" && op != "and" && op != "or" && op != "iff" &&
      op != "property_implies" && !abort && !isClockNode(property)) {
    // Every other operator reads a clock event (IEEE 1800-2017, 16.14.8):
    // the first event of a clock that may stop has to come.
    auto real = notVacuous(property, ticks, true);
    PropertyTerm comes = list("strong", {*ticks});
    if (!real) {
      return comes;
    }
    return list("and", {std::move(comes), std::move(*real)});
  }
  if (isClockNode(property)) {
    // A part with a clock of its own is read at the events of that clock
    // (IEEE 1800-2017, 16.13.2 and Annex F.5.1), so the rules count those.
    // Only a clock that may stop can leave the part without a first event.
    const PropertyTerm* own = op == "clock_gated" ? &items[1] : nullptr;
    auto part = notVacuous(items[2], own, own == nullptr);
    if (!part) {
      return std::nullopt;
    }
    return list(op, {items[1], std::move(*part)});
  }
  // The clock event that follows a match of the left side of `|=>` or
  // `#=#`, where the right side is read (IEEE 1800-2017, 16.14.8): an event
  // of the clock of the right side (16.13.2). No value: that clock never
  // stops.
  const auto eventAfter =
      [&](const PropertyTerm& side) -> std::optional<PropertyTerm> {
    const PropertyTerm* clock = nullptr;
    for (const PropertyTerm* part = &side;
         isClockNode(*part) || isOp(*part, "recursive", 3);
         part = &part->items[2]) {
      clock = isClockNode(*part) ? part : clock;
    }
    if (clock != nullptr) {
      if (clock->op() != "clock_gated") {
        return std::nullopt;
      }
      return list("clock_gated",
                  {clock->items[1], list("strong", {clock->items[1]})});
    }
    if (containsClock(side)) {
      // The right side is read from the event of its leading clock (IEEE
      // 1800-2017, 16.16.1). With more than one, the standard does not say
      // which event the rule means: the property is refused when one of
      // them may never come, and nothing is asked when each of them does.
      std::vector<const PropertyTerm*> leading;
      firstClocks(side, nullptr, false, leading);
      const PropertyTerm* first = leading.empty() ? nullptr : leading.front();
      bool one = true;
      bool mayStop = false;
      for (const PropertyTerm* other : leading) {
        mayStop = mayStop || (other == nullptr ? ticks != nullptr
                                               : other->op() == "clock_gated");
        one = one && (other == nullptr) == (first == nullptr) &&
              (other == nullptr ||
               (other->op() == first->op() && isBoolean(other->items[1]) &&
                isBoolean(first->items[1]) &&
                boolean(other->items[1]) == boolean(first->items[1])));
      }
      if (!one) {
        if (!mayStop) {
          return std::nullopt;
        }
        throw Unsupported{"what makes an attempt not vacuous includes the "
                          "clock event that follows a match of the left "
                          "side, and the right side begins on more than "
                          "one clock, where the standard does not say "
                          "which event that is (IEEE 1800-2017, 16.14.8)"};
      }
      if (first != nullptr) {
        if (first->op() != "clock_gated") {
          return std::nullopt;
        }
        return list("clock_gated",
                    {first->items[1], list("strong", {first->items[1]})});
      }
    }
    if (ticks == nullptr) {
      return std::nullopt;
    }
    return *ticks;
  };
  if (op == "not" && items.size() == 2) {
    return notVacuous(items[1], ticks, begun);
  }
  if ((op == "and" || op == "or" || op == "iff") && items.size() == 3) {
    // Not vacuous when either side is.
    auto left = notVacuous(items[1], ticks, begun);
    auto right = notVacuous(items[2], ticks, begun);
    if (!left || !right) {
      return std::nullopt;
    }
    return list("or", {std::move(*left), std::move(*right)});
  }
  if (op == "property_implies" && items.size() == 3) {
    // The left side holds, and neither side is vacuous.
    PropertyTerm both = items[1];
    for (const size_t side : {size_t{1}, size_t{2}}) {
      if (auto real = notVacuous(items[side], ticks, begun)) {
        both = list("and", {std::move(both), std::move(*real)});
      }
    }
    return both;
  }
  if (op == "if" && (items.size() == 3 || items.size() == 4)) {
    // The branch that is taken is not vacuous.
    auto taken = notVacuous(items[2], ticks, begun);
    PropertyTerm first =
        taken ? list("and", {items[1], std::move(*taken)}) : items[1];
    if (items.size() == 3) {
      return first;
    }
    auto other = notVacuous(items[3], ticks, begun);
    if (!taken && !other) {
      return std::nullopt;
    }
    PropertyTerm unless = list("not", {items[1]});
    PropertyTerm second =
        other ? list("and", {std::move(unless), std::move(*other)}) : unless;
    return list("or", {std::move(first), std::move(second)});
  }
  const bool next = op == "implies_next" || op == "followed_by_next";
  if ((next || op == "implies" || op == "followed_by") && items.size() == 3 &&
      isSequence(items[1])) {
    // Some match of the left side is followed by a right side that is not
    // vacuous.
    auto after = notVacuous(items[2], ticks, begun);
    if (!after && next && admitsEmpty(items[1])) {
      // The match of no step is one: the right side is read from the first
      // step on.
      return std::nullopt;
    }
    if (!after) {
      if (next) {
        if (auto event = eventAfter(items[2])) {
          return list("followed_by_next", {items[1], std::move(*event)});
        }
      }
      return list("strong", {items[1]});
    }
    return list(next ? "followed_by_next" : "followed_by",
                {items[1], std::move(*after)});
  }
  if ((op == "nexttime" || op == "s_nexttime") &&
      (items.size() == 2 || items.size() == 4)) {
    // The operand is not vacuous from the step that is read.
    auto operand = notVacuous(items.back(), ticks, begun);
    if (!operand) {
      if (ticks == nullptr ||
          (items.size() == 4 && parseCount(items[1]) == size_t{0})) {
        return std::nullopt;
      }
      // The event that is read has to come (16.14.8, the rules for
      // `nexttime` and `s_nexttime`): `ticks` holds in it.
      operand = *ticks;
    }
    if (items.size() == 2) {
      return list("s_nexttime", {std::move(*operand)});
    }
    return list("s_nexttime", {items[1], items[2], std::move(*operand)});
  }
  // The operand is not vacuous from some step that the operator reads, the
  // witness, and `before` holds from every step that it reads before that
  // one: `before s_until witness`, from the first step of the range.
  const auto fromSomeStep = [&](PropertyTerm before, PropertyTerm witness) {
    if (items.size() == 2) {
      return list("s_until", {std::move(before), std::move(witness)});
    }
    const auto low = parseCount(items[1]);
    const auto high = parseCount(items[2]);
    if (!low || (!high && !(items[2].isAtom && items[2].atom == "$"))) {
      malformed(op);
    }
    PropertyTerm steps = witness;
    if (!high) {
      steps = list("s_until", {std::move(before), std::move(witness)});
    } else {
      if (*high < *low || *high - *low > 64) {
        throw Unsupported{"`" + op + "` over more than 64 steps, with an "
                          "implication or an `if` inside, is not supported in "
                          "a cover"};
      }
      for (size_t step = *low; step < *high; ++step) {
        steps = list("or", {witness, list("and", {before, list("s_nexttime",
                                                            {std::move(steps)})})});
      }
    }
    return list("s_nexttime", {items[1], items[1], std::move(steps)});
  };
  const bool always = op == "always" || op == "s_always";
  if ((always || op == "eventually" || op == "s_eventually") &&
      (items.size() == 2 || items.size() == 4)) {
    // `always`: the operand holds before the witness. `s_eventually`: it
    // does not.
    auto operand = notVacuous(items.back(), ticks, begun);
    if (!operand) {
      if (ticks != nullptr && items.size() == 4 &&
          parseCount(items[1]) != size_t{0}) {
        // The first event of the range has to come (16.14.8 q, r, t and u).
        return list("s_nexttime", {items[1], items[1], *ticks});
      }
      return std::nullopt;
    }
    return fromSomeStep(always ? items.back() : list("not", {items.back()}),
                        std::move(*operand));
  }
  const bool with = op == "until_with" || op == "s_until_with";
  if ((with || op == "until" || op == "s_until") && items.size() == 3) {
    // Before the witness the left side holds and the right side does not.
    // The witness is a step of the left side, or of the right side for the
    // forms without `with`.
    auto left = notVacuous(items[1], ticks, begun);
    auto right = notVacuous(items[2], ticks, begun);
    if (!left || (!with && !right)) {
      return std::nullopt;
    }
    PropertyTerm before = list("and", {items[1], list("not", {items[2]})});
    PropertyTerm witness =
        with ? std::move(*left) : list("or", {std::move(*left), std::move(*right)});
    return list("s_until", {std::move(before), std::move(witness)});
  }
  const bool sync = op == "sync_accept_on" || op == "sync_reject_on";
  if (abort && items.size() == 3) {
    // The operand is not vacuous on the trace as it is, and the abort
    // condition does not hold in any step until the operand is decided, one
    // way or the other (IEEE 1800-2017, F.5.3.3).
    auto operand = notVacuous(items[2], ticks, begun);
    const std::string reject = sync ? "sync_reject_on" : "reject_on";
    PropertyTerm decided =
        list("or", {list(reject, {items[1], items[2]}),
                    list(reject, {items[1], list("not", {items[2]})})});
    if (!operand) {
      return decided;
    }
    return list("and", {std::move(*operand), std::move(decided)});
  }
  throw Unsupported{"cover of a property with `" + (op.empty() ? "?" : op) +
                    "` is not supported"};
}

// In a cover a sequence written without `weak` or `strong` is strong (IEEE
// 1800, 16.12.2): a match is seen, not only never ruled out. `and` and `or`
// of parts on different clocks join two properties (16.13.2), so each side
// is a sequence of its own there, and a clock in front of them applies to
// each side (Annex F.5.1.2).
PropertyTerm PropertyCompiler::strongInCover(const PropertyTerm& property,
                                             const PropertyTerm* around) const {
  if (property.isAtom || isBoolean(property)) {
    return property;
  }
  const auto& op = property.op();
  const auto& items = property.items;
  if (op == "weak" || op == "strong") {
    return property;
  }
  if (joinsProperties(property, around)) {
    PropertyTerm result = property;
    result.items[1] = strongInCover(items[1], around);
    result.items[2] = strongInCover(items[2], around);
    return result;
  }
  if (isClockNode(property) && joinsProperties(items[2], &items[1])) {
    PropertyTerm result = items[2];
    for (const size_t side : {size_t{1}, size_t{2}}) {
      PropertyTerm clocked;
      clocked.items = {items[0], items[1], items[2].items[side]};
      result.items[side] = strongInCover(clocked, around);
    }
    return result;
  }
  if (isSequence(property) && !Parts::hasStrength(property)) {
    PropertyTerm strong;
    strong.items.emplace_back();
    strong.items.back().isAtom = true;
    strong.items.back().atom = "strong";
    strong.items.push_back(property);
    return strong;
  }
  if (isClockNode(property)) {
    // The sequences of a property under a clock are strong as well.
    PropertyTerm result = property;
    result.items[2] = strongInCover(items[2], &items[1]);
    return result;
  }
  // The operands that are properties.
  size_t first = items.size();
  if (op == "not" || op == "and" || op == "or" || op == "iff" ||
      op == "property_implies" || op == "until" || op == "s_until" ||
      op == "until_with" || op == "s_until_with") {
    first = 1;
  } else if (op == "implies" || op == "implies_next" || op == "followed_by" ||
             op == "followed_by_next" || op == "if" || op == "accept_on" ||
             op == "reject_on" || op == "sync_accept_on" ||
             op == "sync_reject_on") {
    first = 2;
  } else if (op == "nexttime" || op == "s_nexttime" || op == "always" ||
             op == "s_always" || op == "eventually" || op == "s_eventually" ||
             op == "recursive") {
    first = items.size() - 1;
  }
  PropertyTerm result = property;
  for (size_t item = first; item < items.size(); ++item) {
    result.items[item] = strongInCover(items[item], around);
  }
  return result;
}

// A hit of the property is a failure of its negation: at the step where the
// negation is violated, or on a trace without an end that leaves what the
// negation owes unmet (the property then holds by lasting for ever).
CompiledProperty PropertyCompiler::finishHit(PropertyTerm property) {
  PropertyTerm negated;
  negated.items.emplace_back();
  negated.items.back().isAtom = true;
  negated.items.back().atom = "not";
  negated.items.push_back(std::move(property));
  hit_ = true;
  const PropertyCompiler before = *this;
  try {
    return finish(failProperty(negated, tick_));
  } catch (const Unsupported& unsupported) {
    // The property may hold by lasting for ever: one attempt of it is
    // followed.
    *this = before;
    try {
      return finish(holdOneAttempt(negated.items[1]));
    } catch (const Parts::Owes&) {
      // Not a safety property. Its negation is violated by waiting for ever,
      // and is followed as an assertion of that kind is.
      *this = before;
      try {
        return finish(failOneAttempt(negated, tick_));
      } catch (const Parts::NotRead&) {
        throw unsupported;
      }
    } catch (const Parts::NotRead&) {
      throw unsupported;
    } catch (const Unsupported&) {
      throw unsupported;
    }
  }
}

// A hit of a property that holds by lasting for ever, as `always b` does:
// some attempt of it is never violated, on a trace without an end.
//
// One attempt is followed. A variable that is free in every step picks the
// step where it begins, as the free input that picks one attempt in Long
// and Seawright, "Synthesizing SVA Local Variables for Formal Verification",
// DAC 2007, section 4.3. From there the attempt is followed the way every
// attempt of an assertion is, with the same deterministic monitors: no
// variable picks among the parts of an `or`. Each side of an `and` is read
// on its own. A side that a step shows to hold, as what makes the attempt
// not vacuous is, is seen in a step: the failure of its negation. Any other
// side must be a safety property (Sistla, "Safety, Liveness and Fairness in
// Temporal Logic", 1994; restated by Zhu, Tabajara, Li, Pu and Vardi, "A
// Symbolic Approach to Safety LTL Synthesis", 2017, theorem 2): it holds on
// the trace exactly when no step shows a violation. The hit is then the trace without an end on which the attempt
// begins, no step shows a violation, and every side of the first kind is
// seen: an obligation, for the loop search of Biere, Artho and Schuppan,
// "Liveness Checking as Safety Checking", 2002. A side that is neither
// throws Parts::Owes.
//
// On a clock that may stop a side with a strong wait for a tick is not a
// safety property: an attempt of it is violated when the tick never comes
// (IEEE 1800-2017, Annex F.5.1). What a side reports between two ticks, as
// an abort that is seen there does, counts in the step where it comes.
BoolExpr* PropertyCompiler::holdOneAttempt(const PropertyTerm& property) {
  if (clock_ != tick_ || guard_ != clock_ || conditions_ != constTrue() ||
      rejecting_ || waiting_ != nullptr) {
    throw Parts::NotRead{};
  }
  // What a side reports, in the step where it is reported: at a tick of the
  // clock of the property, between two ticks, or at a tick of another clock.
  const auto reported = [&](BoolExpr* signal) {
    signal = orExpr(andExpr(signal, tick_), betweenTicks_);
    for (BoolExpr* part : elsewhere_) {
      signal = orExpr(signal, part);
    }
    betweenTicks_ = constFalse();
    elsewhere_.clear();
    return signal;
  };
  std::vector<const PropertyTerm*> sides;
  const std::function<void(const PropertyTerm&)> split =
      [&](const PropertyTerm& term) {
        if (isOp(term, "and", 3) &&
            !(isSequence(term) && !Parts::hasStrength(term))) {
          split(term.items[1]);
          split(term.items[2]);
          return;
        }
        sides.push_back(&term);
      };
  split(property);

  const size_t begunVar = allocateVar_();
  choices_.push_back(allocateVar_());
  BoolExpr* begins =
      andExpr(tick_, andExpr(BoolExpr::Var(choices_.back()),
                             notExpr(BoolExpr::Var(begunVar))));
  BoolExpr* fails = constFalse();
  // 1 once every side of the first kind has been seen to hold.
  BoolExpr* seen = constTrue();
  for (const PropertyTerm* side : sides) {
    const PropertyCompiler before = *this;
    BoolExpr* holds = nullptr;
    try {
      PropertyTerm negated;
      negated.items.emplace_back();
      negated.items.back().isAtom = true;
      negated.items.back().atom = "not";
      negated.items.push_back(*side);
      holds = failProperty(negated, begins);
      if (obligations_.size() != before.obligations_.size()) {
        holds = nullptr;
      }
    } catch (const Unsupported&) {
    }
    if (holds != nullptr) {
      const size_t var = allocateVar_();
      BoolExpr* sofar = orExpr(BoolExpr::Var(var), reported(holds));
      addFreeBit(var, sofar);
      seen = andExpr(seen, sofar);
      continue;
    }
    *this = before;
    BoolExpr* failed = failByParts(*side, begins, true);
    if (obligations_.size() != before.obligations_.size()) {
      throw Parts::Owes{};
    }
    fails = orExpr(fails, reported(failed));
  }
  addFreeBit(begunVar, orExpr(BoolExpr::Var(begunVar), begins));
  // Read in every step of the model.
  markBitClock(constTrue());
  obligations_.push_back(
      {begins, fails, seen == constTrue() ? nullptr : notExpr(seen)});
  markBitClock(clock_);
  return constFalse();
}

CompiledProperty PropertyCompiler::compileNotVacuous(const PropertyTerm& property,
                                                     bool& leftSideOnly) {
  try {
    const PropertyTerm lifted = liftClocks(property);
    const PropertyTerm& body = begin(lifted);
    const bool implication =
        (body.op() == "implies" || body.op() == "implies_next") &&
        body.items.size() == 3;
    std::optional<PropertyTerm> real;
    bool unread = false;
    try {
      real = notVacuous(body, mayStop() ? tickTerm_ : nullptr);
    } catch (const Unsupported&) {
      // The inside of the right side is not read: what the left side asks.
      // After `|=>` on a clock that may stop that includes one more tick.
      if (!implication || (body.op() == "implies_next" && mayStop())) {
        throw;
      }
      unread = true;
    }
    leftSideOnly = implication && (unread || (real && real->op() == "strong"));
    if (leftSideOnly) {
      return finishCover(matchSequence(body.items[1], tick_));
    }
    if (!real) {
      throw Unsupported{"every attempt of the property is not vacuous"};
    }
    CompiledProperty met = finishHit(std::move(*real));
    if (met.supported() && !met.obligations.empty()) {
      // A step shows some of the ways only: no report, rather than a wrong
      // one.
      throw Unsupported{"what makes an attempt not vacuous can take a trace "
                        "without an end"};
    }
    return met;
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
  // (any p1 p2 ...), under the clock of the property if it has one: a hit of
  // any of them. Each is compiled on its own, with monitors of its own.
  const PropertyTerm* several =
      isOp(property, "clock_iff", 3) || isOp(property, "clock_edge", 3)
          ? &property.items[2]
          : &property;
  if (!several->items.empty() && several->op() == "any") {
    CompiledProperty hits;
    hits.signal = constFalse();
    for (size_t item = 1; item < several->items.size(); ++item) {
      PropertyTerm one = several->items[item];
      if (several != &property) {
        PropertyTerm clocked;
        clocked.items = {property.items[0], property.items[1], std::move(one)};
        one = std::move(clocked);
      }
      CompiledProperty hit = compileCover(one);
      if (!hit.supported()) {
        return hit;
      }
      hits.signal = orExpr(hits.signal, hit.signal);
      const auto append = [](auto& to, const auto& from) {
        to.insert(to.end(), from.begin(), from.end());
      };
      append(hits.monitor, hit.monitor);
      append(hits.obligations, hit.obligations);
      append(hits.choices, hit.choices);
    }
    return hits;
  }
  try {
    const PropertyTerm lifted = liftClocks(property);
    const PropertyTerm& body = begin(lifted);
    // A cover counts matches of a sequence. An implication also holds when
    // its left side never matches, which a cover must not report as a hit.
    const bool implication =
        body.op() == "implies" || body.op() == "implies_next";
    // A sequence that is seen to match: not one written weak, which a trace
    // without an end can also meet, and not two properties that `and` or
    // `or` joins.
    const auto matches = [&](const PropertyTerm& term) {
      return isSequence(term) &&
             strongInCover(term, tickTerm_).op() == "strong";
    };
    if (implication && body.items.size() == 3 && fixedSteps(body.items[1]) &&
        matches(body.items[2])) {
      // What counts is a success that is not vacuous: the left side matches
      // and the right side then matches. With one match per start at most on
      // the left, that is the two in a row.
      BoolExpr* matched = matchSequence(body.items[1], tick_);
      if (body.op() == "implies_next") {
        matched = clockOf(matched) != clock_ || containsClock(body.items[2])
                      ? nextStep(matched)
                      : delayOne(matched);
      }
      return finishCover(matchSequence(body.items[2], matched));
    }
    if (!implication && matches(body)) {
      return finishCover(matchSequence(body, tick_));
    }
    // Any other property: a hit is an attempt that holds, and not vacuously.
    PropertyTerm read = strongInCover(body, tickTerm_);
    auto real = notVacuous(read, mayStop() ? tickTerm_ : nullptr);
    if (!real) {
      return finishHit(std::move(read));
    }
    PropertyTerm both;
    both.items.emplace_back();
    both.items.back().isAtom = true;
    both.items.back().atom = "and";
    both.items.push_back(std::move(read));
    both.items.push_back(std::move(*real));
    return finishHit(std::move(both));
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
