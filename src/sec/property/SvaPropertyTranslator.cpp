// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "property/SvaPropertyTranslator.h"

#include <algorithm>
#include <cstdint>
#include <deque>
#include <filesystem>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <span>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <variant>
#include <vector>

#include "NLDB0.h"
#include "SNLDesign.h"
#include "SNLInstance.h"
#include "SNLRTLInfos.h"
#include "SNLSVConstructor.h"
#include "clocks/SecClockModel.h"
#include "property/BoolExprOps.h"
#include "property/PropertyExpression.h"

#include "slang/ast/ASTContext.h"
#include "slang/ast/ASTVisitor.h"
#include "slang/ast/Compilation.h"
#include "slang/ast/EvalContext.h"
#include "slang/ast/Expression.h"
#include "slang/ast/Patterns.h"
#include "slang/ast/Scope.h"
#include "slang/ast/Statement.h"
#include "slang/ast/TimingControl.h"
#include "slang/ast/expressions/AssertionExpr.h"
#include "slang/ast/expressions/AssignmentExpressions.h"
#include "slang/ast/expressions/CallExpression.h"
#include "slang/ast/expressions/ConversionExpression.h"
#include "slang/ast/expressions/LiteralExpressions.h"
#include "slang/ast/expressions/MiscExpressions.h"
#include "slang/ast/expressions/OperatorExpressions.h"
#include "slang/ast/expressions/SelectExpressions.h"
#include "slang/ast/statements/ConditionalStatements.h"
#include "slang/ast/statements/LoopStatements.h"
#include "slang/ast/statements/MiscStatements.h"
#include "slang/ast/symbols/BlockSymbols.h"
#include "slang/ast/symbols/CheckerSymbols.h"
#include "slang/ast/symbols/MemberSymbols.h"
#include "slang/ast/symbols/SubroutineSymbols.h"
#include "slang/ast/symbols/VariableSymbols.h"
#include "slang/ast/types/AllTypes.h"
#include "slang/ast/types/Type.h"
#include "slang/ast/types/TypePrinter.h"
#include "slang/numeric/ConstantValue.h"
#include "slang/numeric/SVInt.h"
#include "slang/syntax/AllSyntax.h"
#include "slang/text/SourceManager.h"

namespace KEPLER_FORMAL::SEC {

namespace {

using namespace PropertyLogic;
using slang::ast::AssertionExpr;
using slang::ast::AssertionExprKind;
using slang::ast::BinaryOperator;
using slang::ast::Expression;
using slang::ast::ExpressionKind;
using slang::ast::SymbolKind;
using slang::ast::UnaryOperator;

struct Unsupported {
  std::string reason;
};

// One bit of a packed value in the current step. A signal of the design is
// 0 or 1. A bit that a constant or an operator of the property makes unknown
// has `unknown` set in the steps where it is, and `value` then tells x, as 1,
// from z, as 0: the two parts of the code that the standard gives a
// four-state bit (IEEE 1800-2017, 38.15: 00 is 0, 10 is 1, 11 is x, 01 is
// z). A null `unknown` is a bit that is never unknown.
struct Bit {
  BoolExpr* value = nullptr;
  BoolExpr* unknown = nullptr;

  Bit() = default;
  Bit(BoolExpr* bit) : value(bit) {}
  Bit(BoolExpr* bit, BoolExpr* isUnknown)
      : value(bit), unknown(isUnknown == constFalse() ? nullptr : isUnknown) {}

  // The bit where only 0 and 1 are followed.
  operator BoolExpr*() const {
    if (unknown != nullptr) {
      throw Unsupported{"a value that can be unknown (x or z), in a place "
                        "where only 0 and 1 are followed"};
    }
    return value;
  }

  // Two bits are the same when both of their parts are, and a bit is a
  // given constant or signal only when it is never unknown.
  friend bool operator==(const Bit& a, const Bit& b) {
    return a.value == b.value && a.unknown == b.unknown;
  }
  friend bool operator==(const Bit& a, BoolExpr* b) {
    return a.unknown == nullptr && a.value == b;
  }
  friend bool operator<(const Bit& a, const Bit& b) {
    return std::tie(a.value, a.unknown) < std::tie(b.value, b.unknown);
  }
};

// A packed value in the current step, least significant bit first.
using Bits = std::vector<Bit>;

// A property that reads the ticks of another clock than its own, in a model
// whose steps are the cycles of one clock.
struct NeedsSeveralClocks {
  std::string reason = "a property with more than one clocking event";
};

// Bounds that keep one property from allocating an unreasonable amount of
// logic or history.
constexpr size_t kMaxWidth = 4096;
constexpr int64_t kMaxPastTicks = 4096;
// A multiplier or a divider grows with the square of its width: one operator
// may take this many one-bit adders. A multiplier has one for each bit of its
// width and each bit of its right operand that is not a constant 0. A divider
// has three for each bit of its quotient and each bit of its rest, which
// has one more bit than the operands: one to compare, one to subtract and
// one to choose.
constexpr size_t kMaxArithmeticCells = size_t{1} << 19;
// Bounds on a function called from a property: calls inside calls, and the
// turns of one loop.
constexpr size_t kMaxCallDepth = 16;
constexpr size_t kMaxLoopTurns = 4096;
// Bounds on an unpacked value, in bits, and on a string, in characters.
constexpr size_t kMaxUnpackedWidth = 65536;
constexpr size_t kMaxStringLength = 128;

// The number of bits that the value of a type is followed as. An unpacked
// array or structure is followed as its bit stream (IEEE 1800-2017, 6.24.3):
// the first element and the first member are the most significant ones. A
// read of an element is a select of the array and a write gives the same
// array but for that element, and a structure is the tuple of its members (L.
// Cordeiro, B. Fischer and J. Marques-Silva, "SMT-Based Bounded Model Checking
// for Embedded ANSI-C Software", arXiv 0907.2072, sections 3.3.3 and 3.3.4).
// A string has its first character in the most significant byte and zeros
// after its last one: it holds no character of the value 0 (6.16), so two
// strings are equal, or in lexicographic order, when these numbers are.
size_t widthOfType(const slang::ast::Type& type) {
  const auto& actual = type.getCanonicalType();
  if (actual.isIntegral()) {
    const size_t width = actual.getBitWidth();
    if (width == 0 || width > kMaxWidth) {
      throw Unsupported{"an operand of unsupported width"};
    }
    return width;
  }
  if (actual.isString()) {
    return 8 * kMaxStringLength;
  }
  size_t width = 0;
  if (actual.kind == SymbolKind::FixedSizeUnpackedArrayType) {
    width = size_t{actual.getFixedRange().width()} *
            widthOfType(*actual.getArrayElementType());
  } else if (actual.kind == SymbolKind::UnpackedStructType) {
    for (const auto* field : actual.as<slang::ast::UnpackedStructType>().fields) {
      width += widthOfType(field->getType());
    }
  } else {
    throw Unsupported{actual.isFloating() ? "a real value that is not a constant"
                      : actual.isUnpackedUnion()
                          ? "an unpacked union"
                      : actual.isArray()
                          ? "a dynamic array, a queue or an associative array"
                          : "an operand that is not a packed value"};
  }
  if (width == 0 || width > kMaxUnpackedWidth) {
    throw Unsupported{"an unpacked value of more than " +
                      std::to_string(kMaxUnpackedWidth) + " bits"};
  }
  return width;
}

// The same for an item of a case. A range of a `case ... inside` has no value
// of its own.
size_t widthOfItem(const Expression& item) {
  return item.type->isVoid() ? 0 : widthOfType(*item.type);
}

// Calls `each` with the type and the lowest bit of every part of a value that
// is neither an unpacked array nor an unpacked structure.
template <typename Each>
void forEachPart(const slang::ast::Type& type, size_t low, const Each& each) {
  const auto& actual = type.getCanonicalType();
  if (actual.kind == SymbolKind::FixedSizeUnpackedArrayType) {
    const auto& element = *actual.getArrayElementType();
    const size_t width = widthOfType(element);
    for (size_t i = 0; i < actual.getFixedRange().width(); ++i) {
      forEachPart(element, low + i * width, each);
    }
  } else if (actual.kind == SymbolKind::UnpackedStructType) {
    const auto& fields = actual.as<slang::ast::UnpackedStructType>().fields;
    for (auto field = fields.rbegin(); field != fields.rend(); ++field) {
      forEachPart((*field)->getType(), low, each);
      low += widthOfType((*field)->getType());
    }
  } else {
    each(actual, low);
  }
}

bool hasString(const slang::ast::Type& type) {
  bool found = false;
  forEachPart(type, 0, [&](const slang::ast::Type& part, size_t) {
    found = found || part.isString();
  });
  return found;
}

// Whether the elements of a value of this type can be selected.
bool isFixedArray(const slang::ast::Type& type) {
  return (type.isIntegral() || type.isUnpackedArray()) && type.hasFixedRange();
}

// The lowest bit of a member in a value of the structure that holds it.
size_t memberOffset(const slang::ast::FieldSymbol& member,
                    const slang::ast::Type& holder) {
  const auto& actual = holder.getCanonicalType();
  if (actual.isIntegral()) {
    return static_cast<size_t>(member.bitOffset);
  }
  widthOfType(actual);
  size_t offset = 0;
  for (const auto* field : actual.as<slang::ast::UnpackedStructType>().fields) {
    if (field->fieldIndex > member.fieldIndex) {
      offset += widthOfType(field->getType());
    }
  }
  return offset;
}

BoolExpr* orReduce(const Bits& bits) {
  BoolExpr* result = constFalse();
  for (BoolExpr* bit : bits) {
    result = orExpr(result, bit);
  }
  return result;
}

BoolExpr* andReduce(const Bits& bits) {
  BoolExpr* result = constTrue();
  for (BoolExpr* bit : bits) {
    result = andExpr(result, bit);
  }
  return result;
}

BoolExpr* xorReduce(const Bits& bits) {
  BoolExpr* result = constFalse();
  for (BoolExpr* bit : bits) {
    result = xorExpr(result, bit);
  }
  return result;
}

BoolExpr* muxBit(BoolExpr* select, BoolExpr* whenTrue, BoolExpr* whenFalse) {
  if (whenTrue == whenFalse) {
    return whenTrue;
  }
  return orExpr(andExpr(select, whenTrue), andExpr(notExpr(select), whenFalse));
}

// The steps where a bit is unknown, where it is 1 and where it is 0.
BoolExpr* isUnknown(const Bit& bit) {
  return bit.unknown != nullptr ? bit.unknown : constFalse();
}

BoolExpr* isOne(const Bit& bit) {
  return bit.unknown != nullptr ? andExpr(bit.value, notExpr(bit.unknown))
                                : bit.value;
}

BoolExpr* isZero(const Bit& bit) {
  return bit.unknown != nullptr
             ? andExpr(notExpr(bit.value), notExpr(bit.unknown))
             : notExpr(bit.value);
}

bool canBeUnknown(const Bits& bits) {
  return std::any_of(bits.begin(), bits.end(),
                     [](const Bit& bit) { return bit.unknown != nullptr; });
}

BoolExpr* anyUnknown(const Bits& bits) {
  BoolExpr* result = constFalse();
  for (const Bit& bit : bits) {
    result = orExpr(result, isUnknown(bit));
  }
  return result;
}

// The value where none of its bits is unknown: each bit as 0 or 1.
Bits valuesOf(Bits bits) {
  for (Bit& bit : bits) {
    bit.unknown = nullptr;
  }
  return bits;
}

// `known`, or x in the steps where `unknown` holds.
Bit orUnknown(BoolExpr* known, BoolExpr* unknown) {
  return unknown == constFalse() ? Bit(known)
                                 : Bit(orExpr(known, unknown), unknown);
}

// The value, or x on every bit in the steps where `unknown` holds.
Bits unknownWhere(Bits bits, BoolExpr* unknown) {
  if (unknown == constFalse()) {
    return bits;
  }
  for (Bit& bit : bits) {
    bit = Bit(orExpr(bit.value, unknown), orExpr(isUnknown(bit), unknown));
  }
  return bits;
}

// A value that is x on every bit.
Bits allUnknown(size_t width) {
  return Bits(width, Bit(constTrue(), constTrue()));
}

// What a variable of two-state bits holds once it is given the value: an
// unknown bit becomes 0 (IEEE 1800-2017, 6.11.2).
Bits asTwoState(Bits bits) {
  for (Bit& bit : bits) {
    if (bit.unknown != nullptr) {
      bit = Bit(isOne(bit));
    }
  }
  return bits;
}

Bit muxOf(BoolExpr* select, const Bit& whenTrue, const Bit& whenFalse) {
  if (whenTrue.unknown == nullptr && whenFalse.unknown == nullptr) {
    return muxBit(select, whenTrue.value, whenFalse.value);
  }
  return Bit(muxBit(select, whenTrue.value, whenFalse.value),
             muxBit(select, isUnknown(whenTrue), isUnknown(whenFalse)));
}

// The bitwise operators on one bit (IEEE 1800-2017, 11.4.8): a 0 decides an
// `&` and a 1 decides an `|` whatever the other bit is; an unknown bit that
// is not decided so gives x, and z counts as x.
Bit notOf(const Bit& bit) {
  return bit.unknown != nullptr ? orUnknown(notExpr(bit.value), bit.unknown)
                                : Bit(notExpr(bit.value));
}

Bit andOf(const Bit& a, const Bit& b) {
  if (a.unknown == nullptr && b.unknown == nullptr) {
    return andExpr(a.value, b.value);
  }
  BoolExpr* unknown = andExpr(orExpr(isUnknown(a), isUnknown(b)),
                              andExpr(notExpr(isZero(a)), notExpr(isZero(b))));
  return Bit(orExpr(unknown, andExpr(a.value, b.value)), unknown);
}

Bit orOf(const Bit& a, const Bit& b) {
  if (a.unknown == nullptr && b.unknown == nullptr) {
    return orExpr(a.value, b.value);
  }
  BoolExpr* one = orExpr(isOne(a), isOne(b));
  BoolExpr* unknown = andExpr(orExpr(isUnknown(a), isUnknown(b)), notExpr(one));
  return Bit(orExpr(unknown, one), unknown);
}

Bit xorOf(const Bit& a, const Bit& b) {
  if (a.unknown == nullptr && b.unknown == nullptr) {
    return xorExpr(a.value, b.value);
  }
  return orUnknown(xorExpr(a.value, b.value),
                   orExpr(isUnknown(a), isUnknown(b)));
}

// The truth of a value as a condition or as an operand of a logical operator
// (IEEE 1800-2017, 11.4.7): true with a bit that is 1, false with every bit
// 0, and ambiguous otherwise. `exact` tells that it is never ambiguous, and
// `no` is then the complement of `yes`.
struct Truth {
  BoolExpr* yes = constFalse();
  BoolExpr* no = constTrue();
  bool exact = true;

  BoolExpr* ambiguous() const {
    return exact ? constFalse() : andExpr(notExpr(yes), notExpr(no));
  }
  // True or ambiguous.
  BoolExpr* notFalse() const { return exact ? yes : notExpr(no); }
  // As one bit: x where it is ambiguous.
  Bit bit() const { return exact ? Bit(yes) : orUnknown(yes, ambiguous()); }
};

Truth exactly(BoolExpr* yes) {
  return {yes, notExpr(yes), true};
}

Truth truthOf(const Bits& bits) {
  if (!canBeUnknown(bits)) {
    return exactly(orReduce(bits));
  }
  Truth truth{constFalse(), constTrue(), false};
  for (const Bit& bit : bits) {
    truth.yes = orExpr(truth.yes, isOne(bit));
    truth.no = andExpr(truth.no, isZero(bit));
  }
  return truth;
}

// The logical operators on such truths (IEEE 1800-2017, 11.4.7).
Truth notOf(const Truth& a) {
  return {a.no, a.yes, a.exact};
}

Truth andOf(const Truth& a, const Truth& b) {
  return {andExpr(a.yes, b.yes), orExpr(a.no, b.no), a.exact && b.exact};
}

Truth orOf(const Truth& a, const Truth& b) {
  return {orExpr(a.yes, b.yes), andExpr(a.no, b.no), a.exact && b.exact};
}

// Truncates, or extends with the sign bit or with zeros. A sign bit that is
// x or z fills with x or with z (IEEE 1800-2017, 11.8.4).
Bits resize(Bits bits, size_t width, bool signExtend) {
  const Bit fill = signExtend && !bits.empty() ? bits.back() : Bit(constFalse());
  bits.resize(width, fill);
  return bits;
}

Bits addBits(const Bits& a, const Bits& b, BoolExpr* carry) {
  Bits sum(a.size());
  for (size_t i = 0; i < a.size(); ++i) {
    BoolExpr* partial = xorExpr(a[i], b[i]);
    sum[i] = xorExpr(partial, carry);
    carry = orExpr(andExpr(a[i], b[i]), andExpr(carry, partial));
  }
  return sum;
}

Bits invert(Bits bits) {
  for (auto& bit : bits) {
    bit = notOf(bit);
  }
  return bits;
}

BoolExpr* equalBits(const Bits& a, const Bits& b) {
  BoolExpr* result = constTrue();
  for (size_t i = 0; i < a.size(); ++i) {
    result = andExpr(result, notExpr(xorExpr(a[i], b[i])));
  }
  return result;
}

// a === b (IEEE 1800-2017, 11.4.5): bit by bit, with x and z as values of
// their own. It is never ambiguous.
BoolExpr* sameBits(const Bits& a, const Bits& b) {
  BoolExpr* result = constTrue();
  for (size_t i = 0; i < a.size(); ++i) {
    BoolExpr* same = notExpr(xorExpr(a[i].value, b[i].value));
    if (a[i].unknown != nullptr || b[i].unknown != nullptr) {
      same = andExpr(same, notExpr(xorExpr(isUnknown(a[i]), isUnknown(b[i]))));
    }
    result = andExpr(result, same);
  }
  return result;
}

// a == b (IEEE 1800-2017, 11.4.5): false with a pair of bits that are known
// and differ; without such a pair, ambiguous when a bit is unknown.
Truth equalOf(const Bits& a, const Bits& b) {
  if (!canBeUnknown(a) && !canBeUnknown(b)) {
    return exactly(equalBits(a, b));
  }
  BoolExpr* differ = constFalse();
  BoolExpr* unknown = constFalse();
  for (size_t i = 0; i < a.size(); ++i) {
    BoolExpr* either = orExpr(isUnknown(a[i]), isUnknown(b[i]));
    differ = orExpr(differ, andExpr(notExpr(either),
                                    xorExpr(a[i].value, b[i].value)));
    unknown = orExpr(unknown, either);
  }
  return {andExpr(notExpr(differ), notExpr(unknown)), differ, false};
}

// a ==? b (IEEE 1800-2017, 11.4.6): a bit of b that is x or z matches any
// bit of a. An unknown bit of a that meets no such bit makes the result
// ambiguous, unless a pair of known bits differs.
Truth wildcardEqualOf(const Bits& a, const Bits& b) {
  Truth truth{constTrue(), constFalse(), !canBeUnknown(a)};
  for (size_t i = 0; i < a.size(); ++i) {
    BoolExpr* wild = isUnknown(b[i]);
    BoolExpr* known = notExpr(isUnknown(a[i]));
    BoolExpr* same = notExpr(xorExpr(a[i].value, b[i].value));
    truth.yes = andExpr(truth.yes, orExpr(wild, andExpr(known, same)));
    truth.no = orExpr(truth.no,
                      andExpr(notExpr(wild), andExpr(known, notExpr(same))));
  }
  if (truth.exact) {
    truth.no = notExpr(truth.yes);
  }
  return truth;
}

// a < b. For signed operands the sign bits swap roles: a negative value is
// below a non-negative one.
BoolExpr* lessThan(const Bits& a, const Bits& b, bool isSigned) {
  BoolExpr* less = constFalse();
  for (size_t i = 0; i < a.size(); ++i) {
    BoolExpr* ai = a[i];
    BoolExpr* bi = b[i];
    if (isSigned && i + 1 == a.size()) {
      std::swap(ai, bi);
    }
    less = orExpr(andExpr(notExpr(ai), bi),
                  andExpr(notExpr(xorExpr(ai, bi)), less));
  }
  return less;
}

// Takes the one-bit adders of a part of an arithmetic operator out of what is
// left for that operator.
void spend(size_t cells, size_t& left) {
  if (cells > left) {
    throw Unsupported{"an arithmetic operator that needs more than " +
                      std::to_string(kMaxArithmeticCells) + " one-bit adders"};
  }
  left -= cells;
}

// The low bits of a * b, by shift and add: one row of adders for each bit of
// b that is not a constant 0 (D. A. Patterson and J. L. Hennessy, "Computer
// Organization and Design", section 3.3). They are the same for signed and
// for unsigned operands of that width.
Bits multiplyBits(const Bits& a, const Bits& b, size_t& cells) {
  spend(a.size() * (b.size() - std::count(b.begin(), b.end(), constFalse())),
        cells);
  Bits product(a.size(), constFalse());
  for (size_t i = 0; i < b.size(); ++i) {
    if (b[i] == constFalse()) {
      continue;
    }
    Bits addend(a.size(), constFalse());
    for (size_t j = 0; i + j < a.size(); ++j) {
      addend[i + j] = andExpr(a[j], b[i]);
    }
    product = addBits(product, addend, constFalse());
  }
  return product;
}

// -bits when `negative`, bits otherwise.
Bits negateIf(Bits bits, BoolExpr* negative) {
  for (auto& bit : bits) {
    bit = xorExpr(bit, negative);
  }
  return addBits(bits, Bits(bits.size(), constFalse()), negative);
}

// Quotient or remainder of a / b for a divisor that is not zero, by restoring
// division: one comparison and one subtraction for each bit of the quotient,
// from the top down (Patterson and Hennessy, section 3.4). The division
// truncates toward zero and the remainder takes the sign of the dividend, as
// SystemVerilog defines them (IEEE 1800-2017, 11.4.3).
Bits divideBits(Bits a, Bits b, bool isSigned, bool remainder, size_t& cells) {
  spend(3 * a.size() * (a.size() + 1), cells);
  BoolExpr* negativeA = isSigned ? a.back().value : constFalse();
  BoolExpr* negativeB = isSigned ? b.back().value : constFalse();
  a = negateIf(std::move(a), negativeA);
  b = negateIf(std::move(b), negativeB);
  const size_t width = a.size();
  // One more bit holds the rest while the next bit of the dividend comes in.
  const Bits divisor = resize(b, width + 1, false);
  Bits quotient(width, constFalse());
  Bits rest(width, constFalse());
  for (size_t step = width; step-- > 0;) {
    Bits shifted(width + 1);
    shifted[0] = a[step];
    std::copy(rest.begin(), rest.end(), shifted.begin() + 1);
    quotient[step] = notExpr(lessThan(shifted, divisor, false));
    const Bits reduced = addBits(shifted, invert(divisor), constTrue());
    for (size_t i = 0; i < width; ++i) {
      rest[i] = muxBit(quotient[step], reduced[i], shifted[i]);
    }
  }
  return remainder ? negateIf(std::move(rest), negativeA)
                   : negateIf(std::move(quotient), xorExpr(negativeA, negativeB));
}

Bits shiftBy(const Bits& value, size_t distance, bool left, const Bit& fill) {
  Bits shifted(value.size(), fill);
  for (size_t i = 0; i < value.size(); ++i) {
    if (left) {
      if (i >= distance) {
        shifted[i] = value[i - distance];
      }
    } else if (i + distance < value.size()) {
      shifted[i] = value[i + distance];
    }
  }
  return shifted;
}

// The clocking event of the clocking block that declares the property or
// the sequence of an instance, or null: such a declaration is read as though
// that event were written in front of it (IEEE 1800-2017, 16.16, rule b).
const slang::ast::TimingControl* clockOfDeclaringBlock(
    const slang::ast::AssertionInstanceExpression& instance) {
  const auto* scope = instance.symbol.getParentScope();
  return scope != nullptr && scope->asSymbol().kind == SymbolKind::ClockingBlock
             ? &scope->asSymbol().as<slang::ast::ClockingBlockSymbol>().getEvent()
             : nullptr;
}

class Transcriber;

// Compiles the Boolean and packed operands of one assertion into logic over
// the signals the frontend bound for it. Widths, signs and implicit
// conversions are the ones slang elaborated; nothing is re-derived here.
class ExpressionCompiler {
 public:
  ExpressionCompiler(const slang::ast::Scope& scope,
                     std::string bodyPrefix,
                     std::unordered_map<std::string, Bits> signals,
                     const naja::NL::SNLSVLiveASTLink& link,
                     const PropertyTranslationRequest& request)
      : astContext_(scope, slang::ast::LookupLocation::max),
        bodyPrefix_(std::move(bodyPrefix)),
        signals_(std::move(signals)),
        link_(link),
        previous_(request.previous),
        endpoint_(request.endpoint),
        tick_(request.tick),
        align_(request.align),
        future_(request.future),
        clockIsSignal_(request.clockIsSignal),
        followsClockLevel_(request.followsClockLevel),
        sequenceVars_(request.sequenceVars) {}

  // In a model of one clock, where each step ends with the edge of `level`
  // that the property is on. What a property samples at that edge is the value
  // from just before it (IEEE 1800-2017, 16.5.1): of the clock, 0 before a
  // rising edge and 1 before a falling one (9.4.2, Table 9-2), which is how
  // Annex F.3.1 defines the two edges. The model holds no level of its clock.
  void clockIs(BoolExpr* level, bool rising) {
    bool before = !rising;
    while (level->getOp() == KEPLER_FORMAL::Op::NOT) {
      level = level->getLeft();
      before = !before;
    }
    if (level->getOp() == KEPLER_FORMAL::Op::VAR && level->getId() >= 2) {
      clockBefore_.emplace(level->getId(), before ? constTrue() : constFalse());
    }
  }

  // Reads what is not sampled: the signal of a clocking event, or a value of
  // the block as it runs.
  template <typename Read>
  auto notSampled(const Read& read) {
    const bool outer = std::exchange(clockAsItIs_, true);
    auto value = read();
    clockAsItIs_ = outer;
    return value;
  }

  // Compiles a condition that is not only seen at the ticks of the property.
  // In the time between two of them the clock has both its values: the
  // condition is then read in a model where the clock is a signal (Melham,
  // UCAM-CL-TR-201, 1990, section 3.1.3).
  template <typename Read>
  auto betweenTicks(const Read& read) {
    const bool outer = std::exchange(betweenTicks_, true);
    auto value = read();
    betweenTicks_ = outer;
    return value;
  }

  // From here on the operands are those of the property itself, sampled at
  // the ticks of its clocking event: the steps where `gate` holds.
  void enterBody(const slang::ast::SignalEventControl* event, BoolExpr* gate) {
    met(gate);
    event_ = event;
    gate_ = gate;
    inBody_ = true;
  }

  // From here on the operands are those of an immediate assertion, which its
  // block evaluates as it runs (IEEE 1800-2017, 16.3). A sampled value
  // function in it takes its clock from the block (16.9.3 and 16.14.6): the
  // edge `event`, which ends the steps where `gate` holds. Without such a
  // clock `why` tells the reason.
  void enterBlock(const slang::ast::SignalEventControl* event, BoolExpr* gate,
                  std::string why) {
    immediate_ = true;
    event_ = event;
    gate_ = gate;
    noSamples_ = std::move(why);
  }

  // The value that the signal of an event has once the event has happened, as
  // a block that the event wakes reads it (IEEE 1800-2017, 9.4.2). A step of
  // the model holds the values from just before the edge that ends it. None
  // without a signal.
  void afterEdge(const slang::ast::Symbol* signal,
                 slang::ast::EdgeKind edge = slang::ast::EdgeKind::None) {
    afterEdge_ = signal;
    afterEdgeValue_ = edge == slang::ast::EdgeKind::PosEdge   ? constTrue()
                      : edge == slang::ast::EdgeKind::NegEdge ? constFalse()
                                                              : nullptr;
  }

  // Why `triggered` cannot be read where the compiler stands, outside the
  // body of a property.
  void outside(std::string why) { outside_ = std::move(why); }

  // A procedure of a checker runs after the sequences of the time step were
  // evaluated (IEEE 1800-2017, 17.7.3): its statements read of `triggered`
  // the end point of the tick that woke the procedure, on its clock.
  void endPointsInBlock() { blockEndPoints_ = true; }

  // Whether the assertion has an item on the match of a sequence: a value
  // of the next tick of the global clock is not read in such an assertion
  // (IEEE 1800-2017, 16.9.4).
  void withMatchItems(bool has) { matchItems_ = has; }

  // The `iff` condition of a clocking event, whose edge is `event` in a
  // model of one clock. Nothing in it takes the clock of the property, but
  // it can read `triggered` of a sequence that has a clocking event of its
  // own (IEEE 1800-2017, 16.13.6 with 16.9.3). The event then happens only
  // where a match of that sequence ends: the condition of an event is a
  // Boolean of the same time step (Annex F, F.3.1), and so is the end point
  // (F.6.1).
  BoolExpr* clockCondition(const Expression& condition,
                           const slang::ast::SignalEventControl* event,
                           const Bits& level) {
    const bool outer = std::exchange(conditioning_, true);
    const auto* const outerClock = std::exchange(disableClock_, event);
    std::unordered_set<size_t> read;
    auto* const outerReads = std::exchange(conditionReads_, &read);
    BoolExpr* value = truth(condition);
    conditionReads_ = outerReads;
    // 9.4.2.3 reads the condition when the signal has changed, and Annex F.3.1
    // in the letter before the change: the two differ for that signal. An end
    // point or a past value has clocks of its own, which are not read here.
    const auto inValue = value->getSupportVars();
    for (BoolExpr* bit : level) {
      const auto signals = bit->getSupportVars();
      if (std::any_of(signals.begin(), signals.end(), [&](const auto var) {
            return var >= 2 && read.count(var) != 0 && inValue.count(var) != 0 &&
                   sequenceVars_.count(var) == 0;
          })) {
        throw Unsupported{"an `iff` condition of a clocking event that reads "
                          "the signal of the event"};
      }
    }
    conditioning_ = outer;
    disableClock_ = outerClock;
    return value;
  }

  // Whether the expression reads the end point of a sequence.
  static bool readsEndPoint(const Expression& expr) {
    bool found = false;
    expr.visit(slang::ast::makeVisitor(
        [&](auto& self, const slang::ast::CallExpression& call) {
          const auto name = call.getSubroutineName();
          found = found ||
                  (call.isSystemCall() && (name == "triggered" || name == "matched"));
          self.visitDefault(call);
        }));
    return found;
  }

  // The signal of a clocking event. Annex F.3.1 reads an edge from the value
  // of the signal in the next time slot, and the end point of a sequence is
  // set inside its own time step (IEEE 1800-2017, 16.13.6): the two give the
  // edge of `triggered` different steps, so it is not read as a signal.
  Bits clockSignal(const Expression& signal) {
    if (readsEndPoint(signal)) {
      throw Unsupported{"`triggered` as the signal of a clocking event; the "
                        "`iff` condition of a clocking event can read it"};
    }
    Bits level = notSampled([&] { return compile(signal); });
    // A change to or from x or z is an edge too (IEEE 1800-2017, 9.4.2,
    // Table 9-2). The ticks of a clock are made here from 0 and 1 only.
    if (canBeUnknown(level)) {
      throw Unsupported{"a clocking event on a value that can be unknown"};
    }
    return level;
  }

  // The disable condition of a property whose clocking event is `event`. It
  // is not sampled at that clock, and nothing in it takes that clock, but it
  // can read `triggered` of a sequence that has a clocking event of its own
  // (IEEE 1800-2017, 16.12).
  BoolExpr* disableCondition(const Expression& condition,
                             const slang::ast::SignalEventControl* event) {
    disabling_ = true;
    disableClock_ = event;
    BoolExpr* value = betweenTicks([&] { return truth(condition); });
    disabling_ = false;
    return value;
  }

  bool readsHistory() const { return !previousByBit_.empty(); }
  // Whether the condition of a clocking event or a disable condition reads a
  // past value at the ticks of the property.
  bool countsOwnTicks() const { return countsOwnTicks_; }

  // A variable that is a constant for this property: the variable of a loop
  // around a concurrent assertion, which stands for one turn of the loop.
  void fix(const slang::ast::Symbol& variable, int64_t value) {
    const size_t width = variableWidth(variable.as<slang::ast::ValueSymbol>());
    fixed_[&variable] = fromConstant(
        slang::SVInt(static_cast<slang::bitwidth_t>(width),
                     static_cast<uint64_t>(value), true),
        width);
  }
  bool isFixed(const slang::ast::Symbol& variable) const {
    return fixed_.find(&variable) != fixed_.end();
  }
  void unfix(const slang::ast::Symbol& variable) { fixed_.erase(&variable); }

  static bool isAutomatic(const slang::ast::Symbol& symbol) {
    return slang::ast::VariableSymbol::isKind(symbol.kind) &&
           symbol.as<slang::ast::VariableSymbol>().lifetime ==
               slang::ast::VariableLifetime::Automatic;
  }

  // One time that a block reaches a statement as it runs: the condition to
  // be there, and the values that its variables have there.
  struct Arrival {
    BoolExpr* when = constTrue();
    std::unordered_map<const slang::ast::Symbol*, Bits> values;
  };

  // From here on the expressions are those of a concurrent assertion that a
  // block reaches as it runs, or of one that is written outside procedural
  // code.
  void enterProcedural() { procedural_ = true; }
  void enterStatic() { static_ = true; }

  // A `const'` cast in a concurrent assertion of a block has the value that
  // its operand has when the block puts the assertion on its queue, for the
  // whole attempt (IEEE 1800-2017, 16.14.6.1). The block does that at the
  // tick where the attempt begins, so the cast is a variable of the attempt
  // that begins with the value of the operand (16.10). Returns the variable
  // that stands for the cast, or null for a cast that is read as it is
  // written.
  const slang::ast::Symbol* kept(const slang::ast::ConversionExpression& cast) {
    if (!cast.isConstCast || !procedural_) {
      return nullptr;
    }
    auto found = kept_.find(&cast);
    if (found == kept_.end()) {
      auto& variable =
          keptVariables_.emplace_back("const' cast", cast.sourceRange.start());
      variable.setType(*cast.type);
      found = kept_.emplace(&cast, &variable).first;
    }
    return found->second;
  }
  // The value of its operand at that tick.
  Bits keptValue(const slang::ast::ConversionExpression& cast) {
    const bool outer = std::exchange(keeping_, true);
    Bits bits = compile(cast.operand());
    keeping_ = outer;
    return bits;
  }

  // The automatic variables of the block that the property reads with a
  // value that is not a constant. Each is kept with the attempt from the
  // tick where it begins, as the value of a const cast is (IEEE 1800-2017,
  // 16.14.6.1).
  void keep(std::unordered_set<const slang::ast::Symbol*> variables) {
    keptAutomatic_ = std::move(variables);
  }
  bool keeps(const slang::ast::Symbol& variable) const {
    return keptAutomatic_.find(&variable) != keptAutomatic_.end();
  }

  // The expressions that a statement of a block evaluates when it runs, for
  // the statements that can call a function: the right side of an
  // assignment, a call, the condition of an `if` or of an assertion, the
  // selector of a `case`.
  static std::vector<const Expression*> evaluatedBy(
      const slang::ast::Statement& statement) {
    using slang::ast::StatementKind;
    switch (statement.kind) {
      case StatementKind::ExpressionStatement: {
        const Expression* expr =
            &statement.as<slang::ast::ExpressionStatement>().expr;
        if (expr->kind == ExpressionKind::Assignment) {
          expr = &expr->as<slang::ast::AssignmentExpression>().right();
        }
        return {expr};
      }
      case StatementKind::Conditional: {
        std::vector<const Expression*> conditions;
        for (const auto& condition :
             statement.as<slang::ast::ConditionalStatement>().conditions) {
          conditions.push_back(condition.expr);
        }
        return conditions;
      }
      case StatementKind::Case:
        return {&statement.as<slang::ast::CaseStatement>().expr};
      case StatementKind::ImmediateAssertion:
        return {&statement.as<slang::ast::ImmediateAssertionStatement>().cond};
      case StatementKind::VariableDeclaration:
        if (const auto* initializer = statement
                                          .as<slang::ast::VariableDeclStatement>()
                                          .symbol.getInitializer()) {
          return {initializer};
        }
        return {};
      default:
        return {};
    }
  }

  // Runs what `caller`, a statement of a block, evaluates, to find how the
  // functions it calls reach `assertion`, a statement of one of them. For
  // each time a call gets there: the condition to get there, and the
  // condition of the assertion with the values of that call.
  bool ranItsFunction() const { return ranItsFunction_; }
  bool leftOutItsFunction() const { return leftOutItsFunction_; }
  // The calls in `expr` of the function of the assertion looked for, and of
  // the functions that call it.
  void callsOfItsFunction(const Expression& expr,
                          std::set<const slang::ast::CallExpression*>& calls) const {
    std::set<const slang::ast::SubroutineSymbol*> seen;
    const std::function<bool(const slang::ast::CallExpression&)> runsIt =
        [&](const slang::ast::CallExpression& call) {
          const auto* const* called =
              std::get_if<const slang::ast::SubroutineSymbol*>(&call.subroutine);
          if (called == nullptr || !seen.insert(*called).second) {
            return false;
          }
          bool found = false;
          (*called)->getBody().visit(slang::ast::makeVisitor(
              // Its condition and its action blocks can hold a call too.
              [&](auto& visitor, const slang::ast::ImmediateAssertionStatement& inner) {
                found = found || &inner == sought_;
                visitor.visitDefault(inner);
              },
              [&](auto& visitor, const slang::ast::CallExpression& inner) {
                found = found || runsIt(inner);
                visitor.visitDefault(inner);
              }));
          return found;
        };
    expr.visit(slang::ast::makeVisitor(
        [&](auto& visitor, const slang::ast::CallExpression& call) {
          seen.clear();
          if (runsIt(call)) {
            calls.insert(&call);
          }
          visitor.visitDefault(call);
        }));
  }
  std::vector<std::pair<BoolExpr*, BoolExpr*>> reaches(
      const slang::ast::Statement& caller,
      const slang::ast::ImmediateAssertionStatement& assertion) {
    sought_ = &assertion;
    hits_.clear();
    leftOut_.clear();
    leftOutItsFunction_ = false;
    // Whether a constant leaves out every call of the statement: the calls
    // of the conditions of an `if`, and of both sides of an assignment.
    const auto allLeftOut = [&](const std::vector<const Expression*>& evaluated) {
      std::set<const slang::ast::CallExpression*> all;
      for (const auto* expr : evaluated) {
        callsOfItsFunction(*expr, all);
      }
      return !all.empty() &&
             std::includes(leftOut_.begin(), leftOut_.end(), all.begin(), all.end());
    };
    if (caller.kind == slang::ast::StatementKind::Conditional) {
      predicate(caller.as<slang::ast::ConditionalStatement>().conditions);
      leftOutItsFunction_ = allLeftOut(evaluatedBy(caller));
      sought_ = nullptr;
      return std::move(hits_);
    }
    for (const auto* expr : evaluatedBy(caller)) {
      while (expr->kind == ExpressionKind::Conversion && expr->type->isVoid()) {
        // `void'(f(a))`: the call alone.
        expr = &expr->as<slang::ast::ConversionExpression>().operand();
      }
      if (expr->kind == ExpressionKind::Call &&
          !expr->as<slang::ast::CallExpression>().isSystemCall() &&
          expr->type->isVoid()) {
        callFunction(expr->as<slang::ast::CallExpression>(), std::nullopt);
      } else {
        compile(*expr);
      }
    }
    if (caller.kind == slang::ast::StatementKind::ExpressionStatement) {
      leftOutItsFunction_ =
          allLeftOut({&caller.as<slang::ast::ExpressionStatement>().expr});
    }
    sought_ = nullptr;
    return std::move(hits_);
  }

  // A reference to a formal argument, in a body that is written for other
  // actual arguments than the ones it was bound with: where it stands, the
  // actual argument it was bound as, and the one it is read as.
  struct Exchanged {
    slang::SourceRange at;
    const Expression* bound = nullptr;
    const Expression* given = nullptr;
  };
  // The references that are read as another argument, while such a body is
  // written.
  const std::vector<Exchanged>* exchanged = nullptr;

  Bits compile(const Expression& expr) {
    // The expression that a statement evaluates, around what is compiled.
    struct Whole {
      Whole(ExpressionCompiler& compiler, const Expression& expr)
          : compiler_(compiler), outer_(compiler.whole_) {
        if (compiler.depth_++ == 0) {
          compiler.whole_ = &expr;
        }
      }
      ~Whole() {
        --compiler_.depth_;
        compiler_.whole_ = outer_;
      }
      ExpressionCompiler& compiler_;
      const Expression* outer_;
    } whole(*this, expr);
    if (checked_.count(&expr) == 0) {
      noteArguments(expr);
    }
    const auto found = contexts_.find(&expr);
    const std::optional<Context> in =
        found == contexts_.end() ? std::nullopt : std::optional<Context>(found->second);
    // A simple operand is converted to the type of its context.
    const auto fitted = [&](Bits bits) {
      return in ? resize(std::move(bits), in->width, in->isSigned) : bits;
    };
    const bool through = in && in->through;
    if (exchanged != nullptr && !(through && expr.kind == ExpressionKind::Conversion)) {
      for (const auto& entry : *exchanged) {
        if (entry.at != expr.sourceRange) {
          continue;
        }
        const bool given = expr.isEquivalentTo(*entry.bound);
        if (through || (!given && expr.kind != ExpressionKind::Conversion)) {
          // The frontend gave the argument the type of the operator around
          // it, so it is no longer the expression that was given.
          throw Unsupported{"a recursive property whose instances exchange "
                            "arguments, where the operator around one of "
                            "them widens it"};
        }
        if (given) {
          // The argument given now stands for itself.
          const struct Itself {
            const std::vector<Exchanged>*& slot;
            const std::vector<Exchanged>* outer;
            ~Itself() { slot = outer; }
          } itself{exchanged, std::exchange(exchanged, nullptr)};
          return fitted(compile(*entry.given));
        }
        // A cast around the reference, to the type of the formal argument
        // or of the operator around it.
        return fitted(byItself(expr, true));
      }
    }
    if (!in) {
      return byItself(expr, false);
    }
    if (through) {
      if (expr.kind == ExpressionKind::Conversion) {
        // The cast of a simple operand to the type of its context.
        return resize(compile(expr.as<slang::ast::ConversionExpression>().operand()),
                      in->width, in->isSigned);
      }
      // The operator is applied at the width of its context.
      return compileNonConstant(expr, in->width);
    }
    if (const Reference* reference = readFrom(expr)) {
      return fitted(own(expr, *reference));
    }
    Bits bits = byItself(expr, false);
    return expr.kind == ExpressionKind::UnbasedUnsizedIntegerLiteral
               ? Bits(in->width, bits.front())
               : fitted(std::move(bits));
  }

  // What a reference to a formal argument stands for (IEEE 1800-2017): in a
  // named sequence or property, the actual argument cast to its own type for
  // an untyped formal argument and to the type of the formal argument for a
  // typed one (Annex F.4.1.1, steps 3 and 4); the same in a checker (Annex
  // F.4.2.1); in a `let`, the cast for a typed formal argument and the
  // actual argument as it is written for an untyped one (11.12). A cast
  // gives the value that a variable of its type has after the expression is
  // assigned to it (6.24.1), so the actual argument is evaluated in a context
  // as wide as the wider of the two (11.6.1, 11.8.3), and the cast is a
  // simple operand of the operator around the reference (11.8.2).
  //
  // The frontend puts a copy of the actual argument at each reference and
  // reads it as an operand written there: an operator around the reference
  // gives its type to the operators of the copy, and a cast to a wider type
  // of the formal argument does not reach them. The references of `node` are
  // noted here, each with what its value is read from.
  template <typename Node>
  void noteArguments(const Node& node) const {
    using Instance = slang::ast::AssertionInstanceExpression;
    using Port = slang::ast::AssertionPortSymbol;
    using Places = std::vector<std::pair<slang::SourceRange, const Port*>>;
    // Something with formal arguments around what is read: its declaration,
    // where its arguments are written, and those that are expressions.
    struct Owner {
      const slang::ast::Symbol* declared = nullptr;
      const slang::syntax::SyntaxNode* written = nullptr;
      std::vector<std::pair<std::string_view, const Expression*>> actuals;
    };
    std::vector<Owner> within;
    std::vector<const Expression*> around;
    // The places where the name of a formal argument is written in a
    // declaration.
    const auto placesOf = [&](const slang::ast::Symbol& symbol) -> const Places& {
      const auto [places, added] = named_.try_emplace(&symbol);
      const auto* declaration = symbol.getSyntax();
      std::span<const Port* const> ports;
      switch (symbol.kind) {
        case SymbolKind::Sequence:
          ports = symbol.as<slang::ast::SequenceSymbol>().ports;
          break;
        case SymbolKind::Property:
          ports = symbol.as<slang::ast::PropertySymbol>().ports;
          break;
        case SymbolKind::LetDecl:
          ports = symbol.as<slang::ast::LetDeclSymbol>().ports;
          break;
        case SymbolKind::Checker:
          ports = symbol.as<slang::ast::CheckerSymbol>().ports;
          break;
        default:
          break;  // LCOV_EXCL_LINE
      }
      if (!added || declaration == nullptr) {
        return places->second;
      }
      const auto collect = [&](const auto& self,
                               const slang::syntax::SyntaxNode& node) -> void {
        for (size_t i = 0; i < node.getChildCount(); ++i) {
          if (const auto* child = node.childNode(i)) {
            self(self, *child);
            continue;
          }
          const auto token = node.childToken(i);
          if (token.kind != slang::parsing::TokenKind::Identifier) {
            continue;
          }
          for (const auto* port : ports) {
            // A local variable formal argument is a variable of the body
            // (Annex F.4.1.1, step 6), and so is an output of a checker
            // (17.2): its name is no copy of the argument. Neither is an
            // untyped formal argument of a `let` a cast.
            const bool variable =
                symbol.kind == SymbolKind::Checker
                    ? port->direction == slang::ast::ArgumentDirection::Out
                    : port->isLocalVar();
            const bool untyped = port->declaredType.getType().getCanonicalType().kind ==
                                 SymbolKind::UntypedType;
            if (token.valueText() == port->name && !variable &&
                !(untyped && symbol.kind == SymbolKind::LetDecl)) {
              places->second.emplace_back(token.range(), port);
            }
          }
        }
      };
      collect(collect, *declaration);
      return places->second;
    };
    // The `let` declarations that can be named from a scope: those of the
    // scopes around it, of the packages, and of the scopes inside the module,
    // checker, package or compilation unit that it is in.
    const auto inside = [&](const auto& self, const slang::ast::Scope& scope,
                            bool below) -> void {
      for (const auto& member : scope.members()) {
        if (member.kind == SymbolKind::LetDecl) {
          const Places& places = placesOf(member);
          letPlaces_.insert(letPlaces_.end(), places.begin(), places.end());
        } else if (below && member.isScope() &&
                   !(member.kind == SymbolKind::GenerateBlock &&
                     member.as<slang::ast::GenerateBlockSymbol>().isUninstantiated)) {
          self(self, member.as<slang::ast::Scope>(), true);
        }
      }
    };
    const auto reach = [&](const slang::ast::Scope* scope) {
      for (; scope != nullptr && reached_.insert(scope).second;
           scope = scope->asSymbol().getParentScope()) {
        const auto kind = scope->asSymbol().kind;
        if (kind == SymbolKind::Root) {
          break;
        }
        inside(inside, *scope,
               kind == SymbolKind::InstanceBody || kind == SymbolKind::CheckerInstanceBody ||
                   kind == SymbolKind::Package || kind == SymbolKind::CompilationUnit);
      }
    };
    const auto read = [&](const Expression& expr, Reference reference) {
      if (reference.kind != Reference::Kind::Kept) {
        // The frontend computes a constant with the copy as it reads it.
        notConstant_.insert(around.begin(), around.end());
      }
      references_.emplace(&expr, reference);
    };
    const auto note = [&](const Expression& expr) {
      if (!expr.type->isIntegral() || copies_.count(&expr) != 0) {
        return;
      }
      if (expr.kind == ExpressionKind::Conversion) {
        const auto& conversion = expr.as<slang::ast::ConversionExpression>();
        if (conversion.operand().sourceRange != expr.sourceRange ||
            conversion.conversionKind != slang::ast::ConversionKind::Explicit ||
            !conversion.operand().type->isIntegral()) {
          return;
        }
        // The cast that the frontend puts around the copy for a typed formal
        // argument of another type: nothing around it reaches the copy.
        copies_.insert(&conversion.operand());
        if (expr.type->getBitWidth() > conversion.operand().type->getBitWidth()) {
          read(expr, Reference{Reference::Kind::Cast, &conversion.operand(), 0, false});
        }
        return;
      }
      // The frontend gives another type to the copy of an operator or of an
      // unsized single-bit literal only.
      const bool retyped = takesContext(expr) ||
                           expr.kind == ExpressionKind::UnbasedUnsizedIntegerLiteral;
      for (auto owner = within.rbegin(); owner != within.rend(); ++owner) {
        // What is written in the arguments of an instance is bound where the
        // instance is written, not inside it.
        if (owner->written != nullptr &&
            owner->written->sourceRange().contains(expr.sourceRange.start())) {
          continue;
        }
        const Port* formal = nullptr;
        for (const auto& [range, port] : placesOf(*owner->declared)) {
          if (range == expr.sourceRange) {
            formal = port;
          }
        }
        if (formal == nullptr) {
          continue;
        }
        const Expression* actual = nullptr;
        for (const auto& [name, bound] : owner->actuals) {
          if (name == formal->name) {
            actual = bound;
          }
        }
        if (actual == nullptr || !actual->type->isIntegral()) {
          return;
        }
        if (expr.type->isMatching(*actual->type)) {
          read(expr, Reference{});
        } else if (retyped && expr.kind == actual->kind) {
          read(expr, Reference{Reference::Kind::Actual, actual, 0, false});
        }
        return;
      }
      // A `let` leaves no instance behind: a copy is told by a place that its
      // syntax does not give.
      if (!takesContext(expr) || expr.syntax == nullptr ||
          (expr.syntax->kind != slang::syntax::SyntaxKind::IdentifierName &&
           expr.syntax->sourceRange().contains(expr.sourceRange.start()))) {
        return;
      }
      reach(astContext_.scope.get());
      for (const auto& owner : within) {
        reach(owner.declared->getParentScope());
      }
      if (!packagesReached_) {
        packagesReached_ = true;
        for (const auto* package : astContext_.getCompilation().getPackages()) {
          reach(package);
        }
      }
      for (const auto& [range, port] : letPlaces_) {
        if (range != expr.sourceRange) {
          continue;
        }
        // The argument has the type of the formal argument, or the frontend
        // had put a cast around the copy.
        const auto& type = port->declaredType.getType();
        if (!type.isIntegral()) {
          return;  // LCOV_EXCL_LINE
        }
        read(expr, expr.type->isMatching(type)
                       ? Reference{}
                       : Reference{Reference::Kind::Typed, nullptr, type.getBitWidth(),
                                   type.isSigned()});
        return;
      }
    };
    auto visitor = slang::ast::makeVisitor([&](auto& self, const auto& item) {
      using Item = std::decay_t<decltype(item)>;
      if constexpr (std::is_base_of_v<Expression, Item>) {
        checked_.insert(&item);
        note(item);
        around.push_back(&item);
        if (comparesUnpacked(item)) {
          notConstant_.insert(around.begin(), around.end());
        }
      }
      if constexpr (std::is_same_v<Item, Instance>) {
        Owner owner{&item.symbol, item.syntax, {}};
        for (const auto& [formal, actual] : item.arguments) {
          if (const auto* const* bound = std::get_if<const Expression*>(&actual)) {
            owner.actuals.emplace_back(formal->name, *bound);
          }
          std::visit(
              [&](const auto* argument) {
                if (argument != nullptr) {
                  argument->visit(self);
                }
              },
              actual);
        }
        within.push_back(std::move(owner));
        self.visitDefault(item);
        within.pop_back();
      } else {
        self.visitDefault(item);
      }
      if constexpr (std::is_base_of_v<Expression, Item>) {
        around.pop_back();
      }
    });
    // The checkers that the assertion is in, from the outermost one in.
    std::vector<const slang::ast::CheckerInstanceBodySymbol*> checkers;
    for (const slang::ast::Scope* scope = astContext_.scope.get(); scope != nullptr;) {
      const auto& symbol = scope->asSymbol();
      if (symbol.kind == SymbolKind::CheckerInstanceBody) {
        const auto& body = symbol.as<slang::ast::CheckerInstanceBodySymbol>();
        checkers.push_back(&body);
        scope = body.parentInstance != nullptr ? body.parentInstance->getParentScope()
                                               : nullptr;
      } else {
        scope = symbol.getParentScope();
      }
    }
    for (auto body = checkers.rbegin(); body != checkers.rend(); ++body) {
      Owner owner{&(*body)->checker, nullptr, {}};
      if ((*body)->parentInstance != nullptr) {
        for (const auto& connection : (*body)->parentInstance->getPortConnections()) {
          if (const auto* const* bound = std::get_if<const Expression*>(&connection.actual);
              bound != nullptr && *bound != nullptr) {
            owner.actuals.emplace_back(connection.formal.name, *bound);
            if (checked_.count(*bound) == 0) {
              (*bound)->visit(visitor);
            }
          }
        }
      }
      within.push_back(std::move(owner));
    }
    node.visit(visitor);
  }

  // Whether an expression compares two unpacked values, itself or in a
  // function that it calls. The evaluator of the frontend stops such a
  // comparison at the first element that decides it as if it were the last:
  // it is made here, on all the bits (IEEE 1800-2017, 11.4.5).
  bool comparesUnpacked(const Expression& expr) const {
    if (expr.kind == ExpressionKind::BinaryOp) {
      const auto& type = *expr.as<slang::ast::BinaryExpression>().left().type;
      return type.isUnpackedArray() || type.isUnpackedStruct();
    }
    if (expr.kind != ExpressionKind::Call ||
        expr.as<slang::ast::CallExpression>().isSystemCall()) {
      return false;
    }
    const auto* function =
        std::get<0>(expr.as<slang::ast::CallExpression>().subroutine);
    const auto [found, added] = comparing_.try_emplace(function, false);
    if (added) {
      bool compares = false;
      auto visitor = slang::ast::makeVisitor(
          [&](auto& self, const std::derived_from<Expression> auto& inner) {
            compares = compares || comparesUnpacked(inner);
            self.visitDefault(inner);
          });
      function->getBody().visit(visitor);
      comparing_[function] = compares;
    }
    return comparing_[function];
  }
  mutable std::unordered_map<const slang::ast::SubroutineSymbol*, bool> comparing_;

  // Whether an operator takes the type of its context, with the operands
  // that take it too (IEEE 1800-2017, 11.6.1, Table 11-21). Every other
  // expression is a simple operand there.
  static bool takesContext(const Expression& expr,
                           std::vector<const Expression*>* operands = nullptr) {
    const auto with = [&](std::initializer_list<const Expression*> taking) {
      if (operands != nullptr) {
        operands->assign(taking);
      }
      return true;
    };
    switch (expr.kind) {
      case ExpressionKind::BinaryOp: {
        const auto& binary = expr.as<slang::ast::BinaryExpression>();
        switch (binary.op) {
          case BinaryOperator::Add:
          case BinaryOperator::Subtract:
          case BinaryOperator::Multiply:
          case BinaryOperator::Divide:
          case BinaryOperator::Mod:
          case BinaryOperator::BinaryAnd:
          case BinaryOperator::BinaryOr:
          case BinaryOperator::BinaryXor:
          case BinaryOperator::BinaryXnor:
            return with({&binary.left(), &binary.right()});
          case BinaryOperator::LogicalShiftLeft:
          case BinaryOperator::LogicalShiftRight:
          case BinaryOperator::ArithmeticShiftLeft:
          case BinaryOperator::ArithmeticShiftRight:
          case BinaryOperator::Power:
            return with({&binary.left()});
          default:
            return false;
        }
      }
      case ExpressionKind::UnaryOp: {
        const auto& unary = expr.as<slang::ast::UnaryExpression>();
        return (unary.op == UnaryOperator::Plus || unary.op == UnaryOperator::Minus ||
                unary.op == UnaryOperator::BitwiseNot) &&
               with({&unary.operand()});
      }
      case ExpressionKind::ConditionalOp: {
        const auto& conditional = expr.as<slang::ast::ConditionalExpression>();
        return with({&conditional.left(), &conditional.right()});
      }
      case ExpressionKind::Conversion:
        // The cast of a simple operand to the type of its context.
        return expr.as<slang::ast::ConversionExpression>().conversionKind ==
                   slang::ast::ConversionKind::Propagated &&
               with({});
      default:
        return false;
    }
  }

 private:
  // A reference to a formal argument, by what its value is read from.
  struct Reference {
    enum class Kind {
      Kept,    // the copy, which the frontend left as the argument was bound
      Actual,  // the actual argument as it was bound by itself
      Cast,    // the copy inside the cast to a wider type of the formal argument
      Typed,   // the copy, read in the type of the formal argument again
    };
    Kind kind = Kind::Kept;
    const Expression* from = nullptr;
    // The type of the formal argument, for `Typed`.
    size_t width = 0;
    bool isSigned = false;
  };
  mutable std::unordered_map<const Expression*, Reference> references_;
  // The expressions that were looked at for references, the copies inside a
  // cast of the frontend, and the expressions around a reference whose value
  // is not the one of the copy.
  mutable std::unordered_set<const Expression*> checked_;
  mutable std::unordered_set<const Expression*> copies_;
  mutable std::unordered_set<const Expression*> notConstant_;
  // The places where the names of formal arguments are written, by
  // declaration, and those of the typed formal arguments of the `let`
  // declarations of the scopes that were reached.
  mutable std::unordered_map<
      const slang::ast::Symbol*,
      std::vector<std::pair<slang::SourceRange, const slang::ast::AssertionPortSymbol*>>>
      named_;
  mutable std::vector<std::pair<slang::SourceRange, const slang::ast::AssertionPortSymbol*>>
      letPlaces_;
  mutable std::unordered_set<const slang::ast::Scope*> reached_;
  mutable bool packagesReached_ = false;
  // An operand that is evaluated in another context than the one it was
  // bound in: the width and the sign of that context, and whether it is an
  // operator that is applied at that width.
  struct Context {
    size_t width = 0;
    bool isSigned = false;
    bool through = false;
  };
  std::unordered_map<const Expression*, Context> contexts_;

  // Gives a context of `width` bits to an expression and to its operands
  // that take the type of their context, for as long as it lives.
  class Sized {
   public:
    Sized(ExpressionCompiler& compiler, const Expression& expr, size_t width, bool isSigned,
          bool root)
        : compiler_(compiler) {
      mark(expr, width, isSigned, root);
    }
    ~Sized() {
      for (auto entry = before_.rbegin(); entry != before_.rend(); ++entry) {
        if (entry->second) {
          compiler_.contexts_[entry->first] = *entry->second;
        } else {
          compiler_.contexts_.erase(entry->first);
        }
      }
    }
    Sized(const Sized&) = delete;
    Sized& operator=(const Sized&) = delete;

   private:
    void mark(const Expression& expr, size_t width, bool isSigned, bool root) {
      if (expr.kind == ExpressionKind::MinTypMax) {
        return mark(expr.as<slang::ast::MinTypMaxExpression>().selected(), width,
                    isSigned, root);
      }
      if (!expr.type->isIntegral()) {
        return;  // LCOV_EXCL_LINE
      }
      // A reference to a formal argument is a cast: a simple operand.
      std::vector<const Expression*> operands;
      const bool through = (root || compiler_.references_.count(&expr) == 0) &&
                           takesContext(expr, &operands);
      const auto found = compiler_.contexts_.find(&expr);
      before_.emplace_back(&expr, found == compiler_.contexts_.end()
                                      ? std::nullopt
                                      : std::optional<Context>(found->second));
      compiler_.contexts_[&expr] = Context{width, isSigned, through};
      for (const Expression* operand : operands) {
        mark(*operand, width, isSigned, false);
      }
    }

    ExpressionCompiler& compiler_;
    std::vector<std::pair<const Expression*, std::optional<Context>>> before_;
  };

  const Reference* readFrom(const Expression& expr) const {
    const auto found = references_.find(&expr);
    return found == references_.end() || found->second.kind == Reference::Kind::Kept
               ? nullptr
               : &found->second;
  }

  // The value of a reference to a formal argument, in the type of the cast
  // that it stands for.
  Bits own(const Expression& expr, const Reference& reference) {
    switch (reference.kind) {
      case Reference::Kind::Actual:
        // type(af)'(af): the actual argument by itself.
        return compile(*reference.from);
      case Reference::Kind::Cast: {
        // t'(af) for a wider type t: the argument as it is assigned to a
        // variable of that type.
        const Sized sized(*this, *reference.from, expr.type->getBitWidth(),
                          reference.from->type->isSigned(), false);
        return compile(*reference.from);
      }
      default: {
        // t'(af) for the type t that the argument has: the copy, with its
        // operators at the width of that type again.
        const Sized sized(*this, expr, reference.width, reference.isSigned, true);
        return compile(expr);
      }
    }
  }

 public:
  // An expression as it stands, without another context. `exchangedHere`
  // tells that it is a cast around a reference that is read as another
  // argument.
  Bits byItself(const Expression& expr, bool exchangedHere) {
    if (expr.kind == ExpressionKind::MinTypMax) {
      return compile(expr.as<slang::ast::MinTypMaxExpression>().selected());
    }
    const size_t width = widthOfType(*expr.type);
    if (const auto given = standIns_.find(&expr); given != standIns_.end()) {
      return given->second;
    }
    if (const Reference* reference = exchangedHere ? nullptr : readFrom(expr)) {
      // The cast is a simple operand of the operator around the reference.
      return resize(own(expr, *reference), width, expr.type->isSigned());
    }
    // A `tagged` value is laid out here, where its bits that the standard
    // leaves undefined are seen, also when it is a constant.
    if (const auto value = expr.kind != ExpressionKind::TaggedUnion
                               ? evaluated(expr)
                               : slang::ConstantValue();
        value && (value.isInteger() || !expr.type->isIntegral())) {
      // A constant gives the value without the operands that it leaves out,
      // as the right side of `1'b0 && f(a)` and the side of `?:` that is not
      // chosen: they are not evaluated, so a function called there is not
      // run (IEEE 1800-2017, 11.3.5, 11.4.7 and 11.4.11).
      if (sought_ != nullptr) {
        callsOfItsFunction(expr, leftOut_);
      }
      return fromConstant(value, *expr.type);
    }
    Bits bits = compileNonConstant(expr, width);
    if (bits.size() != width) {
      throw Unsupported{"an operand whose width could not be resolved"};  // LCOV_EXCL_LINE
    }
    return bits;
  }

  // A Boolean operand is true when its value is known and not zero: one that
  // is x or z is false (IEEE 1800-2017, 16.6).
  BoolExpr* truth(const Expression& expr) { return truthOf(compile(expr)).yes; }

  // The system tasks that come with a match of a sequence of the property
  // and are not run.
  std::set<std::string> callsNotRun;

  // a == b as a case compares them, with both operands brought to `width`
  // bits, extended by their sign only when `isSigned`: a bit that is x or z
  // is equal to a bit that is the same (IEEE 1800-2017, 12.5).
  BoolExpr* equalAt(const Expression& a, const Expression& b, size_t width,
                    bool isSigned) {
    return sameBits(resize(compile(a), width, isSigned),
                    resize(compile(b), width, isSigned));
  }

  // Whether the value of an expression depends on no signal.
  bool isConstant(const Expression& expr) const { return constant(expr).has_value(); }

 private:
  // The value of an expression that does not depend on any signal: no value
  // for one that does.
  slang::ConstantValue evaluated(const Expression& expr) const {
    if (checked_.count(&expr) == 0) {
      noteArguments(expr);
    }
    if (notConstant_.count(&expr) != 0) {
      return {};
    }
    slang::ast::EvalContext context(astContext_);
    return expr.eval(context);
  }

  std::optional<slang::SVInt> constant(const Expression& expr) const {
    const auto value = evaluated(expr);
    if (!value.isInteger()) {
      return std::nullopt;
    }
    return value.integer();
  }

  std::optional<int64_t> constantInt(const Expression& expr) const {
    const auto value = constant(expr);
    if (!value || value->hasUnknown()) {
      return std::nullopt;
    }
    return value->as<int64_t>();
  }

  // The number `value` at `width` bits.
  Bits number(uint64_t value, size_t width) const {
    return fromConstant(
        slang::SVInt(static_cast<slang::bitwidth_t>(width), value, false), width);
  }

  // The bits of a streaming concatenation (IEEE 1800-2017, 11.4.14): its
  // items from left to right, as a concatenation has them, and for `<<` the
  // blocks of the slice size in the reverse order. The blocks are cut from
  // the right, so the one that can be shorter is the leftmost.
  Bits streamOf(const slang::ast::StreamingConcatenationExpression& stream) {
    Bits bits;
    for (const auto& item : stream.streams()) {
      // A `with` range is a slice of the array before it (11.4.14.4).
      const Expression& operand =
          item.withExpr != nullptr ? *item.withExpr : *item.operand;
      Bits part;
      if (operand.kind == ExpressionKind::Streaming) {
        part = streamOf(operand.as<slang::ast::StreamingConcatenationExpression>());
      } else {
        part = compile(operand);
        if (hasString(*operand.type)) {
          throw Unsupported{"a stream item that holds a string"};
        }
      }
      bits.insert(bits.begin(), part.begin(), part.end());
    }
    return inBlocks(bits, stream.getSliceSize(), stream.getSliceSize());
  }

  // The blocks of `slice` bits, cut from the right, in the reverse order. The
  // rightmost one has `first` bits.
  static Bits inBlocks(const Bits& bits, size_t slice, size_t first) {
    if (slice == 0) {
      return bits;
    }
    Bits reordered;
    for (size_t start = 0, end = first; start < bits.size(); start = end, end += slice) {
      reordered.insert(reordered.begin(), bits.begin() + start,
                       bits.begin() + std::min(end, bits.size()));
    }
    return reordered;
  }

  // `next` and `prev` of an enumeration (IEEE 1800-2017, 6.19.5.3 and
  // 6.19.5.4): the member that many places after or before the value, going
  // around at the ends. For a value that is no member it is the default
  // initial value of the type: x for a four-state one, else 0 (Table 6-7).
  Bits enumStep(const Expression& value, const Expression* count, bool forward,
                size_t width) {
    const auto& type = value.type->getCanonicalType().as<slang::ast::EnumType>();
    std::vector<Bits> members;
    for (const auto& member : type.values()) {
      members.push_back(fromConstant(member.getValue().integer(), width));
    }
    const size_t total = members.size();
    const Bits now = resize(compile(value), width, value.type->isSigned());
    // by[k]: the count leaves k when divided by the number of members. The
    // count is an argument of a two-state type, 1 when it is not given.
    std::vector<BoolExpr*> by(total, constFalse());
    if (count == nullptr) {
      by[1 % total] = constTrue();
    } else {
      const Bits steps = resize(asTwoState(compile(*count)), 32, false);
      size_t cells = kMaxArithmeticCells;
      const Bits rest = divideBits(steps, number(total, 32), false, true, cells);
      for (size_t k = 0; k < total; ++k) {
        by[k] = equalsConstant(rest, static_cast<int64_t>(k), false);
      }
    }
    // to[j]: the result is member j.
    std::vector<BoolExpr*> to(total, constFalse());
    for (size_t i = 0; i < total; ++i) {
      BoolExpr* is = sameBits(now, members[i]);
      for (size_t k = 0; k < total; ++k) {
        const size_t target = forward ? (i + k) % total : (i + total - k) % total;
        to[target] = orExpr(to[target], andExpr(is, by[k]));
      }
    }
    Bits result =
        value.type->isFourState() ? allUnknown(width) : Bits(width, constFalse());
    for (size_t j = 0; j < total; ++j) {
      for (size_t bit = 0; bit < width; ++bit) {
        result[bit] = muxOf(to[j], members[j][bit], result[bit]);
      }
    }
    return result;
  }

  // A constant, with its bits that are written x or z.
  Bits fromConstant(const slang::SVInt& value, size_t width) const {
    Bits bits;
    bits.reserve(width);
    const size_t valueWidth = value.getBitWidth();
    for (size_t i = 0; i < width && i < valueWidth; ++i) {
      const slang::logic_t bit = value[static_cast<int32_t>(i)];
      if (bit.isUnknown()) {
        bits.push_back(Bit(bit.value == slang::logic_t::z.value ? constFalse()
                                                                : constTrue(),
                           constTrue()));
      } else {
        bits.push_back(bit.value == 1 ? constTrue() : constFalse());
      }
    }
    return resize(std::move(bits), width, value.isSigned());
  }

  // The string that a packed value is converted to: its bytes from the left,
  // without the ones that are 0, which no string holds (IEEE 1800-2017, 6.16).
  static Bits textOf(Bits bits) {
    bits = asTwoState(std::move(bits));
    bits.resize((bits.size() + 7) / 8 * 8, constFalse());
    if (bits.size() > 8 * kMaxStringLength) {
      throw Unsupported{"a string of more than " + std::to_string(kMaxStringLength) +
                        " characters"};
    }
    Bits text(8 * kMaxStringLength, constFalse());
    for (size_t low = 0; low < bits.size(); low += 8) {
      // The character goes before those that are there.
      Bits longer(text.begin() + 8, text.end());
      longer.insert(longer.end(), bits.begin() + low, bits.begin() + low + 8);
      BoolExpr* there = orReduce(Bits(longer.end() - 8, longer.end()));
      for (size_t i = 0; i < text.size(); ++i) {
        text[i] = muxOf(there, longer[i], text[i]);
      }
    }
    return text;
  }

  Bits fromConstant(const slang::ConstantValue& value,
                    const slang::ast::Type& type) const {
    Bits bits(widthOfType(type), constFalse());
    fill(value, type.getCanonicalType(), 0, bits);
    return bits;
  }

  void fill(const slang::ConstantValue& value, const slang::ast::Type& type,
            size_t low, Bits& bits) const {
    if (type.isString()) {
      const std::string text = value.convertToStr().str();
      if (text.size() > kMaxStringLength) {
        throw Unsupported{"a string of more than " +
                          std::to_string(kMaxStringLength) + " characters"};
      }
      for (size_t i = 0; i < 8 * text.size(); ++i) {
        const size_t character = text.size() - 1 - i / 8;
        if (((static_cast<unsigned char>(text[character]) >> (i % 8)) & 1) != 0) {
          bits[low + 8 * (kMaxStringLength - text.size()) + i] = constTrue();
        }
      }
      return;
    }
    if (type.isIntegral()) {
      const Bits part = fromConstant(value.integer(), type.getBitWidth());
      std::copy(part.begin(), part.end(), bits.begin() + low);
      return;
    }
    // The evaluator has the leftmost element and the first member first.
    const auto elements = value.elements();
    const auto* fields = type.kind == SymbolKind::UnpackedStructType
                             ? &type.as<slang::ast::UnpackedStructType>().fields
                             : nullptr;
    for (size_t i = elements.size(); i-- > 0;) {
      const auto& part = fields != nullptr ? (*fields)[i]->getType()
                                           : *type.getArrayElementType();
      fill(elements[i], part.getCanonicalType(), low, bits);
      low += widthOfType(part);
    }
  }

  // The value that a variable of the type starts from, which is also the one
  // read from an array element that does not exist (IEEE 1800-2017, 6.8, 7.2.2
  // and Table 7-1): x or 0 in a packed part, as its type has four states or
  // two, the start value that a member of a structure is declared with, and
  // the empty string.
  Bits startOf(const slang::ast::Type& type) const {
    return fromConstant(type.getDefaultValue(), type);
  }

  // Whether `expr` is a constant with a bit that is x or z.
  bool hasUnknownBits(const Expression& expr) const {
    const auto value = constant(expr);
    return value && value->hasUnknown();
  }

  Bits compileNonConstant(const Expression& expr, size_t width) {
    // An element or a member of an unpacked value comes ready from the
    // frontend, which knows how the value is laid out.
    if (const auto* name = link_.getOperandBinding(expr)) {
      const auto bound = signals_.find(*name);
      if (bound == signals_.end() || bound->second.size() != width) {
        throw Unsupported{"operand `" + *name + "` is not bound by the frontend"};  // LCOV_EXCL_LINE
      }
      return whereItExists(expr, sampled(bound->second));
    }
    return compileParts(expr, width);
  }

  // The same from the parts of the expression.
  Bits compileParts(const Expression& expr, size_t width) {
    switch (expr.kind) {
      case ExpressionKind::NamedValue:
      case ExpressionKind::HierarchicalValue: {
        // A signal read through a clocking block is what the block sampled
        // at its event. For a property on that event it is the value the
        // property samples at the tick (IEEE 1800-2017, 14.13 and 16.5.1).
        // On another clock it is the value from the last event of the block,
        // the one of this step included (14.13): a register that the event
        // loads (J. Long, A. Seawright, "Synthesizing SVA Local Variables for
        // Formal Verification", DAC 2007).
        const auto& symbol = expr.as<slang::ast::ValueExpressionBase>().symbol;
        if (symbol.kind == SymbolKind::ClockVar) {
          const auto& sampled = symbol.as<slang::ast::ClockVarSymbol>();
          const auto& block = symbol.getParentScope()->asSymbol().as<
              slang::ast::ClockingBlockSymbol>();
          const auto skew = sampled.inputSkew.hasValue()
                                ? sampled.inputSkew
                                : block.getDefaultInputSkew();
          if (skew.edge != slang::ast::EdgeKind::None ||
              (skew.delay != nullptr &&
               skew.delay->kind != slang::ast::TimingControlKind::OneStepDelay)) {
            throw Unsupported{"signal `" + std::string(symbol.name) +
                              "` of a clocking block with another input skew "
                              "than #1step, which the standard does not allow "
                              "in an assertion (IEEE 1800-2017, 16.5.1)"};
          }
          // A disable condition has its current values from the evaluation of
          // the property at a tick on (16.12). The block has taken the sample
          // of that tick by then, and keeps it up to its next event (14.13):
          // on the clock of the property the condition reads that sample.
          const bool onClock =
              isPropertyClock(block.getEvent()) ||
              (disabling_ && disableClock_ != nullptr &&
               disableClock_->iffCondition == nullptr &&
               onEdgeOf(block.getEvent(), disableClock_));
          // A statement that runs at the event itself, without waiting for the
          // block, finds the old or the new sample: no order is given (14.13).
          if (keeping_ || (onClock ? immediate_ && !sampling_
                                   : !inBody_ || immediate_ || disabling_ ||
                                         conditioning_)) {
            throw Unsupported{"signal `" + std::string(symbol.name) +
                              "` of a clocking block in an immediate assertion, "
                              "the condition of a clocking event, a `const'` "
                              "cast, or a disable condition that is not on the "
                              "clock of the block"};
          }
          if (!onClock || elsewhere_ || (tick_ && betweenTicks_)) {
            bool endless = false;
            BoolExpr* const loads = ticksOf(block.getEvent(), endless);
            Bits bits = signal(expr, width);
            for (auto& bit : bits) {
              bit = both(bit, [&](BoolExpr* now) {
                return orExpr(andExpr(loads, now),
                              andExpr(notExpr(loads), previousAt(now, loads)));
              });
            }
            return bits;
          }
        }
        return signal(expr, width);
      }
      case ExpressionKind::Conversion: {
        const auto& conversion = expr.as<slang::ast::ConversionExpression>();
        const auto& operand = conversion.operand();
        if (operand.kind == ExpressionKind::Streaming) {
          // A stream is left-aligned in a value that is wider, with zeros
          // on its right (IEEE 1800-2017, 11.4.14).
          const Bits stream =
              streamOf(operand.as<slang::ast::StreamingConcatenationExpression>());
          if (stream.size() > width) {
            throw Unsupported{"a stream wider than its target"};  // LCOV_EXCL_LINE
          }
          Bits bits(width - stream.size(), constFalse());
          bits.insert(bits.end(), stream.begin(), stream.end());
          return heldBy(*expr.type, std::move(bits));
        }
        if (expr.type->isString() && operand.type->isIntegral()) {
          return textOf(compile(operand));
        }
        // Between other types than packed ones it is a bit-stream cast, which
        // keeps the bits (IEEE 1800-2017, 6.24.3), or no change at all.
        if ((!operand.type->isIntegral() || !expr.type->isIntegral()) &&
            !operand.type->isEquivalent(*expr.type) &&
            (widthOfType(*operand.type) != width || hasString(*operand.type) ||
             hasString(*expr.type))) {
          throw Unsupported{"a conversion of a string or of a value of another "
                            "size"};
        }
        if (const auto* variable = kept(conversion)) {
          for (auto call = calls_.rbegin(); call != calls_.rend(); ++call) {
            const auto value = (*call)->values.find(variable);
            if (value != (*call)->values.end()) {
              return resize(value->second, width, operand.type->isSigned());
            }
          }
          throw Unsupported{"a `const'` cast where the value that it has at "
                            "the start of the attempt is not followed"};
        }
        if (conversion.isConstCast && static_) {
          // Outside procedural code the cast has the value of its operand
          // when the assertion is evaluated, not the sampled one (IEEE
          // 1800-2017, 16.5.1): the value after the clock edge. A constant
          // has one value.
          const Bits bits = compile(operand);
          const auto varies = [](BoolExpr* part) {
            return part != nullptr && part != constTrue() && part != constFalse();
          };
          if (std::any_of(bits.begin(), bits.end(), [&](const Bit& bit) {
                return varies(bit.value) || varies(bit.unknown);
              })) {
            throw Unsupported{"a `const'` cast outside procedural code on a "
                              "value that is not a constant"};
          }
        }
        // A propagated conversion extends by the sign of the type it
        // propagates; every other conversion by the sign of its operand.
        const bool signExtend =
            conversion.conversionKind == slang::ast::ConversionKind::Propagated
                ? expr.type->isSigned()
                : operand.type->isSigned();
        Bits bits = resize(compile(operand), width, signExtend);
        // A cast to a type of two-state bits, like an assignment to a
        // variable of that type, gives 0 for an unknown bit (IEEE 1800-2017,
        // 6.11.2 and 6.24.1). The operand of an operator keeps it, whatever
        // its type is (11.3.4).
        return conversion.conversionKind != slang::ast::ConversionKind::Propagated
                   ? heldBy(*expr.type, std::move(bits))
                   : bits;
      }
      case ExpressionKind::UnaryOp: {
        const auto& unaryOp = expr.as<slang::ast::UnaryExpression>();
        if (slang::ast::OpInfo::isLValue(unaryOp.op)) {
          return writtenValue(
              expr, unaryOp.operand(),
              unaryOp.op == UnaryOperator::Postincrement ||
                  unaryOp.op == UnaryOperator::Postdecrement,
              width);
        }
        return unary(unaryOp, width);
      }
      case ExpressionKind::Assignment:
        return writtenValue(expr, expr.as<slang::ast::AssignmentExpression>().left(),
                            false, width);
      case ExpressionKind::BinaryOp:
        return binary(expr.as<slang::ast::BinaryExpression>(), width);
      case ExpressionKind::ConditionalOp: {
        const auto& conditional = expr.as<slang::ast::ConditionalExpression>();
        const Truth select = predicateOf(conditional.conditions);
        // Only the side that is selected is evaluated, and both are with a
        // condition that is ambiguous (IEEE 1800-2017, 11.4.11).
        const Bits whenTrue = [&] {
          Reach narrowed(*this, andExpr(reach_, select.notFalse()));
          Operand only(*this, select.notFalse());
          return compile(conditional.left());
        }();
        const Bits whenFalse = [&] {
          Reach narrowed(*this, andExpr(reach_, notExpr(select.yes)));
          Operand only(*this, notExpr(select.yes));
          return compile(conditional.right());
        }();
        Bits result(width);
        for (size_t i = 0; i < width; ++i) {
          result[i] = muxOf(select.yes, whenTrue[i], whenFalse[i]);
        }
        // With an ambiguous condition the two values are combined bit by bit:
        // a bit that is the same known bit in both is kept, every other bit
        // is x (IEEE 1800-2017, 11.4.11, Table 11-20).
        BoolExpr* ambiguous = select.ambiguous();
        if (!expr.type->isIntegral() && ambiguous != constFalse()) {
          // Two values of another type that are equal are kept too. Of two
          // arrays the elements that are equal are kept, and the others are
          // those of an array element that does not exist; so is a value of
          // any other type as a whole.
          const auto& part = expr.type->isUnpackedArray()
                                 ? *expr.type->getArrayElementType()
                                 : *expr.type;
          const Bits none = startOf(part);
          for (size_t low = 0; low < width; low += none.size()) {
            const auto of = [&](const Bits& bits) {
              return Bits(bits.begin() + low, bits.begin() + low + none.size());
            };
            BoolExpr* equal = equalOf(of(whenTrue), of(whenFalse)).yes;
            for (size_t i = 0; i < none.size(); ++i) {
              result[low + i] =
                  muxOf(ambiguous, muxOf(equal, whenTrue[low + i], none[i]),
                        result[low + i]);
            }
          }
          return result;
        }
        for (size_t i = 0; i < width && ambiguous != constFalse(); ++i) {
          BoolExpr* differs =
              orExpr(orExpr(isUnknown(whenTrue[i]), isUnknown(whenFalse[i])),
                     xorExpr(whenTrue[i].value, whenFalse[i].value));
          BoolExpr* unknown = andExpr(ambiguous, differs);
          result[i] = Bit(orExpr(result[i].value, unknown),
                          orExpr(isUnknown(result[i]), unknown));
        }
        return result;
      }
      case ExpressionKind::Inside: {
        const auto& inside = expr.as<slang::ast::InsideExpression>();
        return resize({isInside(inside.left(), inside.rangeList()).bit()}, width,
                      false);
      }
      case ExpressionKind::Dist: {
        // A property checker draws no values: the weights say nothing here
        // and `dist` is `inside` (IEEE 1800-2017, 16.14.2).
        const auto& dist = expr.as<slang::ast::DistExpression>();
        std::vector<const Expression*> values;
        for (const auto& item : dist.items()) {
          values.push_back(&item.value);
        }
        return resize({isInside(dist.left(), values).bit()}, width, false);
      }
      case ExpressionKind::SimpleAssignmentPattern:
      case ExpressionKind::StructuredAssignmentPattern:
      case ExpressionKind::ReplicatedAssignmentPattern: {
        // The members or elements of a value in their order, the first one in
        // the most significant place (IEEE 1800-2017, 10.9).
        int64_t count = 1;
        if (expr.kind == ExpressionKind::ReplicatedAssignmentPattern) {
          count = constantInt(
                      expr.as<slang::ast::ReplicatedAssignmentPatternExpression>()
                          .count())
                      .value_or(-1);
        }
        const auto elements =
            static_cast<const slang::ast::AssignmentPatternExpressionBase&>(expr)
                .elements();
        Bits once;
        for (auto it = elements.rbegin(); it != elements.rend(); ++it) {
          const Bits part = compile(**it);
          once.insert(once.end(), part.begin(), part.end());
        }
        Bits result;
        for (int64_t i = 0; i < count; ++i) {
          result.insert(result.end(), once.begin(), once.end());
        }
        if (result.size() != width) {
          throw Unsupported{"an assignment pattern of unresolved width"};  // LCOV_EXCL_LINE
        }
        return result;
      }
      case ExpressionKind::Concatenation: {
        // Operands are written most significant first, which are the first
        // elements in a concatenation that makes an unpacked array (IEEE
        // 1800-2017, 11.4.12 and 10.10).
        if (expr.type->isString()) {
          throw Unsupported{"a concatenation of strings"};
        }
        const auto operands =
            expr.as<slang::ast::ConcatenationExpression>().operands();
        Bits result;
        for (auto it = operands.rbegin(); it != operands.rend(); ++it) {
          if ((*it)->type->isVoid()) {
            continue;
          }
          const Bits part = compile(**it);
          result.insert(result.end(), part.begin(), part.end());
        }
        return result;
      }
      case ExpressionKind::Replication: {
        const auto& replication = expr.as<slang::ast::ReplicationExpression>();
        if (expr.type->isString()) {
          throw Unsupported{"a concatenation of strings"};
        }
        const auto count = constantInt(replication.count());
        if (!count || *count < 0) {
          throw Unsupported{"a replication with a variable count"};
        }
        const Bits part = compile(replication.concat());
        Bits result;
        for (int64_t i = 0; i < *count; ++i) {
          result.insert(result.end(), part.begin(), part.end());
        }
        return result;
      }
      case ExpressionKind::ElementSelect:
        return elementSelect(expr.as<slang::ast::ElementSelectExpression>(),
                             width);
      case ExpressionKind::RangeSelect:
        return rangeSelect(expr.as<slang::ast::RangeSelectExpression>(), width);
      case ExpressionKind::MemberAccess: {
        const auto& access = expr.as<slang::ast::MemberAccessExpression>();
        if (access.member.kind != SymbolKind::Field) {
          throw Unsupported{"a member access outside a structure"};
        }
        const Bits value = compile(access.value());
        const size_t offset =
            memberOffset(access.member.as<slang::ast::FieldSymbol>(), *access.value().type);
        if (offset + width > value.size()) {
          throw Unsupported{"a member access outside its structure"};  // LCOV_EXCL_LINE
        }
        // Reading a member of two-state bits is a conversion to them, also
        // when the structure is a four-state one for another member (IEEE
        // 1800-2017, 7.2.1 and 7.3.1).
        return heldBy(*expr.type,
                      Bits(value.begin() + offset, value.begin() + offset + width));
      }
      case ExpressionKind::TaggedUnion: {
        // A value of a packed tagged union: its tag in the highest bits and
        // its member in the lowest ones (IEEE 1800-2017, 7.3.2 and 11.9).
        // The bits between the two have no value that the standard defines.
        const auto& tagged = expr.as<slang::ast::TaggedUnionExpression>();
        const size_t tagBits = tagWidth(tagged.member, width);
        const auto& field = tagged.member.as<slang::ast::FieldSymbol>();
        const size_t memberWidth = field.getType().getBitWidth();
        if (tagBits + memberWidth != width) {
          throw Unsupported{"a `tagged` value of a member that does not fill the "
                            "union: the bits between its tag and its value are "
                            "not defined"};
        }
        Bits bits = tagged.valueExpr != nullptr
                        ? resize(compile(*tagged.valueExpr), memberWidth,
                                 tagged.valueExpr->type->isSigned())
                        : Bits();
        const Bits tag = number(field.fieldIndex, tagBits);
        bits.insert(bits.end(), tag.begin(), tag.end());
        return bits;
      }
      case ExpressionKind::Call:
        return call(expr.as<slang::ast::CallExpression>(), width);
      case ExpressionKind::LValueReference:
        // The left side of the compound assignment being run.
        if (target_ == nullptr) {
          throw Unsupported{"an expression form that is not supported yet"};  // LCOV_EXCL_LINE
        }
        return compile(*target_);
      default:
        throw Unsupported{"an expression form that is not supported yet"};
    }
  }

  // An assignment or a step of a variable that is read as a value, in a
  // function or in a block that is run statement by statement. The variable
  // is written as by a blocking assignment. The value is the one written, in
  // the type of the variable, and for `i++` and `i--` the one from before
  // (IEEE 1800-2017, 11.3.6 and 11.4.2). The standard leaves open when the
  // write happens among the other operations of the expression (11.4.2): an
  // expression that names the variable a second time, or that calls a
  // function beside the write, is refused.
  // The variable that a target of a write is, or is a part of, below its
  // selects. Null for another target.
  static const slang::ast::ValueSymbol* variableOf(const Expression& target) {
    const Expression* below = &target;
    for (;;) {
      if (below->kind == ExpressionKind::ElementSelect) {
        below = &below->as<slang::ast::ElementSelectExpression>().value();
      } else if (below->kind == ExpressionKind::RangeSelect) {
        below = &below->as<slang::ast::RangeSelectExpression>().value();
      } else if (below->kind == ExpressionKind::MemberAccess) {
        below = &below->as<slang::ast::MemberAccessExpression>().value();
      } else {
        break;
      }
    }
    return below->kind == ExpressionKind::NamedValue
               ? &below->as<slang::ast::NamedValueExpression>().symbol
               : nullptr;
  }

  // How often an expression names the variable, or any name when none is
  // given, plus the calls of user functions in it.
  static int64_t namesOrCalls(const Expression& in,
                              const slang::ast::ValueSymbol* variable) {
    int64_t named = 0;
    in.visit(slang::ast::makeVisitor(
        [&](auto&, const slang::ast::NamedValueExpression& value) {
          named += variable == nullptr || &value.symbol == variable ? 1 : 0;
        },
        [&](auto& self, const slang::ast::CallExpression& call) {
          named += call.isSystemCall() ? 0 : 1;
          self.visitDefault(call);
        }));
    return named;
  }

  Bits writtenValue(const Expression& expr, const Expression& target, bool before,
                    size_t width) {
    const auto* variable = variableOf(target);
    if (calls_.empty() || whole_ == nullptr || variable == nullptr) {
      throw Unsupported{expr.kind == ExpressionKind::Assignment
                            ? "an assignment that is read as a value, outside "
                              "a function or a block that is run statement by "
                              "statement, or to something else than one "
                              "variable"
                            : "an increment or decrement operator"};
    }
    const auto others = [&](const Expression& in) {
      return namesOrCalls(in, variable);
    };
    if (others(*whole_) - others(expr) + (target_ != nullptr ? others(*target_) : 0) != 0) {
      throw Unsupported{"a write of `" + std::string(variable->name) +
                        "` inside an expression that also names it or calls a "
                        "function: the standard leaves the order open (IEEE "
                        "1800-2017, 11.4.2)"};
    }
    const Bits old = before ? compile(target) : Bits();
    // The statement around is not what the write assigns to.
    const Expression* const outer = std::exchange(target_, nullptr);
    const Expression* const around = std::exchange(whole_, nullptr);
    const size_t depth = std::exchange(depth_, 0);
    try {
      effect(expr);
    } catch (...) {
      target_ = outer;
      whole_ = around;
      depth_ = depth;
      throw;
    }
    target_ = outer;
    whole_ = around;
    depth_ = depth;
    return resize(before ? old : compile(target), width, target.type->isSigned());
  }

  // The bits of a signal as the property samples them: see clockIs.
  Bits sampled(const Bits& bits) const {
    if (conditioning_ && conditionReads_ != nullptr) {
      for (const auto& bit : bits) {
        const auto read = bit.value->getSupportVars();
        conditionReads_->insert(read.begin(), read.end());
      }
    }
    if (betweenTicks_ && followsClockLevel_) {
      // A step shows such a register just before a clock edge only (IEEE
      // 1800-2017, 16.12 and 16.12.14: the condition counts in every time
      // step).
      for (const auto& bit : bits) {
        if (followsClockLevel_(bit.value)) {
          throw NeedsSeveralClocks{"a condition that is seen between the ticks "
                                   "of the clock, and reads a register that "
                                   "changes with the level of that clock"};
        }
      }
    }
    if (clockBefore_.empty() || clockAsItIs_ ||
        !(inBody_ || sampling_ || betweenTicks_)) {
      return bits;
    }
    const size_t clock = clockBefore_.begin()->first;
    Bits seen = bits;
    for (auto& bit : seen) {
      if (bit.value->getSupportVars().count(clock) == 0) {
        continue;
      }
      if (betweenTicks_) {
        throw NeedsSeveralClocks{"a condition that is seen between the ticks "
                                 "of the clock, and reads that clock"};
      }
      if (!clockIsSignal_ || !clockIsSignal_(clock, bit.value)) {
        bit.value = KEPLER_FORMAL::SEC::substituteBoolExprVariableExpressions(
            bit.value, clockBefore_);
      }
    }
    return seen;
  }

  Bits signal(const Expression& expr, size_t width) const {
    const auto& symbol = expr.as<slang::ast::ValueExpressionBase>().symbol;
    if (&symbol == afterEdge_ && !past_ && width == 1) {
      if (afterEdgeValue_ == nullptr) {
        throw Unsupported{"a `const'` cast that reads the clock of a block on "
                          "both edges of it"};
      }
      // Sampled just before the edge, it is the other value.
      return {Bit(sampling_ ? notExpr(afterEdgeValue_) : afterEdgeValue_)};
    }
    if (const auto fixed = fixed_.find(&symbol);
        fixed != fixed_.end() && fixed->second.size() == width) {
      return fixed->second;
    }
    // A name of a pattern, with the value that the match gave it.
    if (const auto named = patternValues_.find(&symbol);
        named != patternValues_.end() && named->second.size() == width) {
      return named->second;
    }
    // An argument or a variable of the function being run. Below it, a
    // variable of the block that is followed, as the block has left it.
    const Call* frames[] = {
        calls_.empty() ? nullptr : calls_.back(),
        followed_ && *followed_ + 1 < calls_.size() ? calls_[*followed_] : nullptr};
    const Call* const block = followed_ ? calls_[*followed_] : nullptr;
    for (const Call* frame : frames) {
      if (frame == nullptr) {
        continue;
      }
      if (sampling_ && frame == block && !isAutomatic(symbol)) {
        // What the block has assigned is not what its clock has sampled. The
        // sampled value of an automatic variable is its current one (IEEE
        // 1800-2017, 16.5.1).
        continue;
      }
      const auto& values = frame->values;
      if (const auto local = values.find(&symbol); local != values.end()) {
        Bits bits = local->second;
        for (auto& bit : bits) {
          if (bit.value == nullptr) {
            bit = unset(symbol);
          }
        }
        if (bits.size() != width ||
            std::any_of(bits.begin(), bits.end(),
                        [](const Bit& bit) { return bit.value == nullptr; })) {
          throw Unsupported{std::string(frame == block ? "" : "function ") +
                            "variable `" + std::string(symbol.name) +
                            "` read before it is set"};
        }
        return bits;
      }
    }
    // The frontend names a bound signal by its path below the module.
    std::string name = symbol.getHierarchicalPath();
    if (name.starts_with(bodyPrefix_)) {
      name.erase(0, bodyPrefix_.size());
    }
    if (name.empty()) {
      name = std::string(symbol.name);  // LCOV_EXCL_LINE
    }
    const auto found = signals_.find(name);
    if (found == signals_.end() || found->second.size() != width) {
      // A parameter or a name of an enumeration that is read through a path
      // (IEEE 1800-2017, 23.6) is the constant of that instance (6.20 and
      // 6.19).
      if (symbol.kind == SymbolKind::Parameter || symbol.kind == SymbolKind::EnumValue) {
        const slang::ConstantValue& value =
            symbol.kind == SymbolKind::Parameter
                ? symbol.as<slang::ast::ParameterSymbol>().getValue()
                : symbol.as<slang::ast::EnumValueSymbol>().getValue();
        if (value && widthOfType(*expr.type) == width) {
          return fromConstant(value, *expr.type);
        }
      }
      // A constant of a package or of the compilation unit, of which the
      // frontend builds no net: it is set in its declaration alone (IEEE
      // 1800-2017, 6.20.6).
      if (symbol.kind == SymbolKind::Variable && symbol.getParentScope() != nullptr &&
          (symbol.getParentScope()->asSymbol().kind == SymbolKind::Package ||
           symbol.getParentScope()->asSymbol().kind == SymbolKind::CompilationUnit)) {
        const auto& variable = symbol.as<slang::ast::VariableSymbol>();
        if (variable.flags.has(slang::ast::VariableFlags::Const) &&
            variable.getInitializer() != nullptr) {
          slang::ast::EvalContext context(variable);
          const slang::ConstantValue value = variable.getInitializer()->eval(context);
          if (value.isInteger() && widthOfType(*expr.type) == width) {
            return fromConstant(value, *expr.type);
          }
        }
      }
      throw Unsupported{"signal `" + name + "` is not bound by the frontend"};
    }
    Bits bits = sampled(found->second);
    if (!past_) {
      return bits;
    }
    for (auto& bit : bits) {
      bit = both(bit, past_);
    }
    return bits;
  }

  // Both parts of a bit, each through `read`.
  template <typename Read>
  static Bit both(const Bit& part, const Read& read) {
    return part.unknown != nullptr ? Bit(read(part.value), read(part.unknown))
                                   : Bit(read(part.value));
  }

  // The value that `argument` had where `back` gives the one that a bit had.
  // In an immediate assertion an automatic variable of the block keeps its
  // current value (IEEE 1800-2017, 16.5.1), so each signal below the argument
  // is read in the past, not the value of the argument. `elsewhere` tells that
  // the function has ticks outside the edges of the property clock.
  Bits pastOf(const Expression& argument,
              const std::function<BoolExpr*(BoolExpr*)>& back, bool elsewhere,
              bool lowestOnly = false) {
    if (!immediate_) {
      // Sampled in a condition too (IEEE 1800-2017, 16.9.3).
      const bool outerSampling = std::exchange(sampling_, true);
      const bool outerElsewhere = std::exchange(elsewhere_, elsewhere_ || elsewhere);
      Bits bits = compile(argument);
      sampling_ = outerSampling;
      elsewhere_ = outerElsewhere;
      for (auto& bit : bits) {
        bit = both(bit, back);
        if (lowestOnly) {
          break;
        }
      }
      return bits;
    }
    const auto outer = past_;
    past_ = [&back, outer](BoolExpr* bit) {
      bit = back(bit);
      return outer ? outer(bit) : bit;
    };
    try {
      Bits bits = compile(argument);
      past_ = outer;
      return bits;
    } catch (...) {
      past_ = outer;
      throw;
    }
  }

  // A sampled value function of an immediate assertion. The block evaluates
  // it at a tick of its clock, and it reads what that clock samples there and
  // at the ticks before (IEEE 1800-2017, 16.9.3), whatever the block has
  // assigned by then. The registers are those of $past in a property: one
  // shared history of each value (J. Long and A. Seawright, "Synthesizing SVA
  // Local Variables for Formal Verification", DAC 2007).
  Bits sampledInBlock(const slang::ast::CallExpression& expr,
                      const std::string& name, size_t width) {
    if (!noSamples_.empty()) {
      throw Unsupported{noSamples_};
    }
    if (calls_.size() > (followed_ ? *followed_ + 1 : 0)) {
      throw Unsupported{"a sampled value function in a function that an "
                        "immediate assertion calls"};
    }
    const auto arguments = expr.arguments();
    const slang::ast::TimingControl* own = nullptr;
    if (name.ends_with("_gclk")) {
      if (const auto* block = globalClocking()) {
        own = &block->getEvent();
      }
    } else if (const size_t at = name == "$past" ? 3 : 1;
               at < arguments.size() &&
               arguments[at]->kind == ExpressionKind::ClockingEvent) {
      own = &arguments[at]->as<slang::ast::ClockingEventExpression>().timingControl;
    }
    const struct Sampling {
      explicit Sampling(ExpressionCompiler& of)
          : compiler(of), outer(std::exchange(of.sampling_, true)) {}
      ~Sampling() { compiler.sampling_ = outer; }
      ExpressionCompiler& compiler;
      bool outer;
    } sampling(*this);
    if (own != nullptr && !isPropertyClock(*own)) {
      throw Unsupported{"a sampled value function in an immediate assertion, on "
                        "another clock than the one of its block"};
    }
    return systemCall(expr, name, width);
  }

  // The functions that read a sampled value (IEEE 1800-2017, 16.9.3 and
  // 16.9.4).
  static bool readsSamples(const std::string& name) {
    static const std::unordered_set<std::string> names{
        "$sampled",     "$past",         "$rose",         "$fell",
        "$stable",      "$changed",      "$past_gclk",    "$rose_gclk",
        "$fell_gclk",   "$stable_gclk",  "$changed_gclk", "$future_gclk",
        "$rising_gclk", "$falling_gclk", "$steady_gclk",  "$changing_gclk"};
    return names.count(name) != 0;
  }

  Bits unary(const slang::ast::UnaryExpression& expr, size_t width) {
    const Bits operand = compile(expr.operand());
    const auto bit = [&](const Bit& value) { return resize({value}, width, false); };
    // A reduction (IEEE 1800-2017, 11.4.9): a 0 decides `&` and a 1 decides
    // `|`; an unknown bit that is not decided so gives x.
    const auto andReduced = [&]() -> Bit {
      if (!canBeUnknown(operand)) {
        return andReduce(operand);
      }
      BoolExpr* zero = constFalse();
      for (const Bit& part : operand) {
        zero = orExpr(zero, isZero(part));
      }
      return orUnknown(notExpr(zero), andExpr(notExpr(zero), anyUnknown(operand)));
    };
    const auto xorReduced = [&]() -> Bit {
      return orUnknown(xorReduce(valuesOf(operand)), anyUnknown(operand));
    };
    switch (expr.op) {
      // An arithmetic operator gives x on every bit when a bit of its
      // operand is unknown (IEEE 1800-2017, 11.4.3).
      case UnaryOperator::Plus:
        return unknownWhere(operand, anyUnknown(operand));
      case UnaryOperator::Minus:
        return unknownWhere(addBits(invert(valuesOf(operand)),
                                    Bits(operand.size(), constFalse()),
                                    constTrue()),
                            anyUnknown(operand));
      case UnaryOperator::BitwiseNot:
        return invert(operand);
      case UnaryOperator::LogicalNot:
        return bit(notOf(truthOf(operand)).bit());
      case UnaryOperator::BitwiseAnd:
        return bit(andReduced());
      case UnaryOperator::BitwiseNand:
        return bit(notOf(andReduced()));
      case UnaryOperator::BitwiseOr:
        return bit(truthOf(operand).bit());
      case UnaryOperator::BitwiseNor:
        return bit(notOf(truthOf(operand)).bit());
      case UnaryOperator::BitwiseXor:
        return bit(xorReduced());
      case UnaryOperator::BitwiseXnor:
        return bit(notOf(xorReduced()));
      default:
        throw Unsupported{"an increment or decrement operator"};
    }
  }

  Bits binary(const slang::ast::BinaryExpression& expr, size_t width) {
    const auto bit = [&](const Bit& value) { return resize({value}, width, false); };
    switch (expr.op) {
      // The right side of `&&`, `||` and `->` is evaluated only when the
      // left side does not decide the result, which one that is ambiguous
      // does not. The result is then x, unless the right side decides it
      // (IEEE 1800-2017, 11.3.5 and 11.4.7).
      case BinaryOperator::LogicalAnd: {
        const Truth left = truthOf(compile(expr.left()));
        Reach narrowed(*this, andExpr(reach_, left.notFalse()));
        Operand only(*this, left.notFalse());
        return bit(andOf(left, truthOf(compile(expr.right()))).bit());
      }
      case BinaryOperator::LogicalOr: {
        const Truth left = truthOf(compile(expr.left()));
        Reach narrowed(*this, andExpr(reach_, notExpr(left.yes)));
        Operand only(*this, notExpr(left.yes));
        return bit(orOf(left, truthOf(compile(expr.right()))).bit());
      }
      case BinaryOperator::LogicalImplication: {
        const Truth left = truthOf(compile(expr.left()));
        Reach narrowed(*this, andExpr(reach_, left.notFalse()));
        Operand only(*this, left.notFalse());
        return bit(orOf(notOf(left), truthOf(compile(expr.right()))).bit());
      }
      case BinaryOperator::LogicalEquivalence: {
        const Truth left = truthOf(compile(expr.left()));
        const Truth right = truthOf(compile(expr.right()));
        if (left.exact && right.exact) {
          return bit(notExpr(xorExpr(left.yes, right.yes)));
        }
        // (a -> b) && (b -> a).
        return bit(andOf(orOf(notOf(left), right), orOf(notOf(right), left)).bit());
      }
      case BinaryOperator::LogicalShiftLeft:
      case BinaryOperator::ArithmeticShiftLeft:
        return shift(expr, true, constFalse());
      case BinaryOperator::LogicalShiftRight:
        return shift(expr, false, constFalse());
      case BinaryOperator::ArithmeticShiftRight: {
        const Bits value = compile(expr.left());
        return shift(expr, false,
                     expr.type->isSigned() ? value.back() : Bit(constFalse()));
      }
      case BinaryOperator::Power:
        return power(expr, width);
      case BinaryOperator::WildcardEquality:
      case BinaryOperator::WildcardInequality:
        // An unknown bit of a constant right side matches anything.
        if (const auto pattern = constant(expr.right());
            pattern && pattern->hasUnknown()) {
          const Bits value = compile(expr.left());
          if (!canBeUnknown(value)) {
            BoolExpr* matched = matchesPattern(value, *pattern);
            return bit(expr.op == BinaryOperator::WildcardEquality
                           ? matched
                           : notExpr(matched));
          }
        }
        break;
      default:
        break;
    }

    // Every remaining operator works on two operands of one common width,
    // signed only when both are.
    const bool isSigned =
        expr.left().type->isSigned() && expr.right().type->isSigned();
    Bits left = compile(expr.left());
    Bits right = compile(expr.right());
    const size_t common = std::max(left.size(), right.size());
    left = resize(std::move(left), common, isSigned);
    right = resize(std::move(right), common, isSigned);
    switch (expr.op) {
      case BinaryOperator::BinaryAnd:
      case BinaryOperator::BinaryOr:
      case BinaryOperator::BinaryXor:
      case BinaryOperator::BinaryXnor: {
        Bits result(common);
        for (size_t i = 0; i < common; ++i) {
          switch (expr.op) {
            case BinaryOperator::BinaryAnd:
              result[i] = andOf(left[i], right[i]);
              break;
            case BinaryOperator::BinaryOr:
              result[i] = orOf(left[i], right[i]);
              break;
            case BinaryOperator::BinaryXor:
              result[i] = xorOf(left[i], right[i]);
              break;
            default:
              result[i] = notOf(xorOf(left[i], right[i]));
              break;
          }
        }
        return resize(std::move(result), width, isSigned);
      }
      // An equality is ambiguous when an unknown bit leaves it open; `===`
      // compares x and z as values; on the right of `==?` they are wildcards
      // (IEEE 1800-2017, 11.4.5 and 11.4.6).
      case BinaryOperator::Equality:
        return bit(equalOf(left, right).bit());
      case BinaryOperator::Inequality:
        return bit(notOf(equalOf(left, right)).bit());
      case BinaryOperator::CaseEquality:
        return bit(sameBits(left, right));
      case BinaryOperator::CaseInequality:
        return bit(notExpr(sameBits(left, right)));
      case BinaryOperator::WildcardEquality:
        return bit(wildcardEqualOf(left, right).bit());
      case BinaryOperator::WildcardInequality:
        return bit(notOf(wildcardEqualOf(left, right)).bit());
      default:
        break;
    }

    // An arithmetic or a relational operator with an unknown bit in an
    // operand gives x: on every bit, or as its one bit (IEEE 1800-2017,
    // 11.4.3 and 11.4.4).
    BoolExpr* unknown = orExpr(anyUnknown(left), anyUnknown(right));
    left = valuesOf(std::move(left));
    right = valuesOf(std::move(right));
    switch (expr.op) {
      case BinaryOperator::Add:
        return unknownWhere(resize(addBits(left, right, constFalse()), width, isSigned),
                            unknown);
      case BinaryOperator::Subtract:
        return unknownWhere(
            resize(addBits(left, invert(right), constTrue()), width, isSigned),
            unknown);
      case BinaryOperator::LessThan:
        return bit(orUnknown(lessThan(left, right, isSigned), unknown));
      case BinaryOperator::GreaterThan:
        return bit(orUnknown(lessThan(right, left, isSigned), unknown));
      case BinaryOperator::LessThanEqual:
        return bit(orUnknown(notExpr(lessThan(right, left, isSigned)), unknown));
      case BinaryOperator::GreaterThanEqual:
        return bit(orUnknown(notExpr(lessThan(left, right, isSigned)), unknown));
      case BinaryOperator::Multiply:
      case BinaryOperator::Divide:
      case BinaryOperator::Mod: {
        size_t cells = kMaxArithmeticCells;
        if (expr.op == BinaryOperator::Multiply) {
          return unknownWhere(resize(multiplyBits(left, right, cells), width, isSigned),
                              unknown);
        }
        // A division or a modulo by zero gives a value that is unknown on
        // every bit (IEEE 1800-2017, 11.4.3).
        unknown = orExpr(unknown, notExpr(orReduce(right)));
        return unknownWhere(
            resize(divideBits(std::move(left), std::move(right), isSigned,
                              expr.op == BinaryOperator::Mod, cells),
                   width, isSigned),
            unknown);
      }
      default:
        throw Unsupported{"a binary operator that is not supported yet"};  // LCOV_EXCL_LINE
    }
  }

  // base ** exponent at the width of the base, which is the width of the
  // result, by the binary method: one squaring for each bit of the exponent
  // and one product for each bit that is set, from the lowest bit up (N.
  // Aydin, M. K. Azarian, O. Khormali and G. Mtimet, "On the History of the
  // Square-and-Multiply Algorithm", arXiv 2606.00958, sections 2 and 3). The
  // low bits are the same for a signed and for an unsigned base. A negative
  // exponent follows the table of the power operator (IEEE 1800-2017,
  // 11.4.3): 1 for the base 1, 1 or -1 for the base -1, an unknown value for
  // the base 0, and 0 for every other base.
  Bits power(const slang::ast::BinaryExpression& expr, size_t width) {
    const bool baseSigned = expr.type->isSigned();
    const Bits givenBase = resize(compile(expr.left()), width, baseSigned);
    const Bits givenExponent = compile(expr.right());
    // An arithmetic operator: an unknown bit of an operand gives x on every
    // bit (IEEE 1800-2017, 11.4.3).
    BoolExpr* unknown = orExpr(anyUnknown(givenBase), anyUnknown(givenExponent));
    const Bits base = valuesOf(givenBase);
    // The exponent has its own width and sign. The sign bit of an exponent
    // that is not negative is 0.
    const Bits whole = valuesOf(givenExponent);
    const bool exponentSigned = expr.right().type->isSigned();
    BoolExpr* negative = exponentSigned ? whole.back().value : constFalse();
    Bits exponent(whole.begin(), whole.end() - (exponentSigned ? 1 : 0));
    while (!exponent.empty() && exponent.back() == constFalse()) {
      exponent.pop_back();
    }
    size_t cells = kMaxArithmeticCells;
    Bits result(width, constFalse());
    result.front() = constTrue();
    Bits square = base;
    for (size_t i = 0; i < exponent.size() && negative != constTrue(); ++i) {
      if (exponent[i] != constFalse()) {
        const Bits product = multiplyBits(result, square, cells);
        for (size_t bit = 0; bit < width; ++bit) {
          result[bit] = muxBit(exponent[i], product[bit], result[bit]);
        }
      }
      if (i + 1 != exponent.size()) {
        square = multiplyBits(square, square, cells);
      }
    }
    if (negative == constFalse()) {
      return unknownWhere(std::move(result), unknown);
    }
    Bits one(width, constFalse());
    one.front() = constTrue();
    BoolExpr* baseIsOne = equalBits(base, one);
    BoolExpr* isMinusOne = baseSigned ? andReduce(base) : constFalse();
    for (size_t bit = 0; bit < width; ++bit) {
      BoolExpr* value = bit == 0 ? orExpr(baseIsOne, isMinusOne)
                                 : andExpr(isMinusOne, whole.front());
      result[bit] = muxBit(negative, value, result[bit]);
    }
    // The base 0 with a negative exponent.
    unknown = orExpr(unknown, andExpr(negative, notExpr(orReduce(base))));
    return unknownWhere(std::move(result), unknown);
  }

  // value ==? pattern: an unknown bit of the constant matches anything. Both
  // have the one width slang gave the comparison.
  static BoolExpr* matchesPattern(const Bits& value, const slang::SVInt& pattern) {
    if (pattern.getBitWidth() != value.size()) {
      throw Unsupported{"a wildcard comparison of unresolved width"};  // LCOV_EXCL_LINE
    }
    BoolExpr* result = constTrue();
    for (size_t i = 0; i < value.size(); ++i) {
      const slang::logic_t bit = pattern[static_cast<int32_t>(i)];
      if (!bit.isUnknown()) {
        BoolExpr* known = value[i];
        result = andExpr(result, bit.value == 1 ? known : notExpr(known));
      }
    }
    return result;
  }

  Bits shift(const slang::ast::BinaryExpression& expr, bool left, const Bit& fill) {
    Bits value = compile(expr.left());
    if (const auto amount = constantInt(expr.right())) {
      if (*amount < 0) {
        throw Unsupported{"a negative shift amount"};  // LCOV_EXCL_LINE
      }
      const auto distance = static_cast<uint64_t>(*amount);
      return distance >= value.size()
                 ? Bits(value.size(), fill)
                 : shiftBy(value, static_cast<size_t>(distance), left, fill);
    }
    // One stage per bit of the amount: stage k shifts by 2^k when that bit is
    // set, or shifts everything out once 2^k reaches the width. An amount
    // with an unknown bit gives an unknown result (IEEE 1800-2017, 11.4.10).
    const Bits given = compile(expr.right());
    const Bits amount = valuesOf(given);
    for (size_t stage = 0; stage < amount.size(); ++stage) {
      const bool beyond = stage >= 63 || (uint64_t{1} << stage) >= value.size();
      const Bits shifted =
          beyond ? Bits(value.size(), fill)
                 : shiftBy(value, size_t{1} << stage, left, fill);
      for (size_t i = 0; i < value.size(); ++i) {
        value[i] = muxOf(amount[stage], shifted[i], value[i]);
      }
    }
    return unknownWhere(std::move(value), anyUnknown(given));
  }

  // Whether the expression is signed as it is written, before the frontend
  // gives it the type of the operator around it.
  static bool signedByItself(const Expression& expr) {
    switch (expr.kind) {
      case ExpressionKind::Conversion: {
        const auto& conversion = expr.as<slang::ast::ConversionExpression>();
        return conversion.conversionKind == slang::ast::ConversionKind::Propagated
                   ? conversion.operand().type->isSigned()
                   : expr.type->isSigned();
      }
      case ExpressionKind::UnaryOp:
        return signedByItself(expr.as<slang::ast::UnaryExpression>().operand());
      case ExpressionKind::BinaryOp: {
        const auto& binary = expr.as<slang::ast::BinaryExpression>();
        const bool leftOnly =
            binary.op == BinaryOperator::LogicalShiftLeft ||
            binary.op == BinaryOperator::LogicalShiftRight ||
            binary.op == BinaryOperator::ArithmeticShiftLeft ||
            binary.op == BinaryOperator::ArithmeticShiftRight ||
            binary.op == BinaryOperator::Power;
        return signedByItself(binary.left()) &&
               (leftOnly || signedByItself(binary.right()));
      }
      case ExpressionKind::ConditionalOp: {
        const auto& conditional = expr.as<slang::ast::ConditionalExpression>();
        return signedByItself(conditional.left()) &&
               signedByItself(conditional.right());
      }
      case ExpressionKind::MinTypMax:
        return signedByItself(
            expr.as<slang::ast::MinTypMaxExpression>().selected());
      default:
        return expr.type->isSigned();
    }
  }

  // The width of an expression as it is written, before the frontend gives
  // it the type of the operator around it (IEEE 1800-2017, 11.6.1). A
  // literal such as '1 has one bit by itself (5.7.1); an unsized literal
  // with unknown bits is given the type around it in place, so that its own
  // width is not known here: the largest number stands for it.
  static size_t widthByItself(const Expression& expr) {
    if (expr.kind == ExpressionKind::MinTypMax) {
      return widthByItself(expr.as<slang::ast::MinTypMaxExpression>().selected());
    }
    if (expr.kind == ExpressionKind::UnbasedUnsizedIntegerLiteral) {
      return 1;
    }
    if (expr.kind == ExpressionKind::IntegerLiteral) {
      const auto& literal = expr.as<slang::ast::IntegerLiteral>();
      return literal.isDeclaredUnsized && literal.getValue().hasUnknown()
                 ? std::numeric_limits<size_t>::max()
                 : expr.type->getBitWidth();
    }
    if (expr.kind == ExpressionKind::Conversion) {
      const auto& conversion = expr.as<slang::ast::ConversionExpression>();
      return conversion.conversionKind == slang::ast::ConversionKind::Propagated
                 ? widthByItself(conversion.operand())
                 : expr.type->getBitWidth();
    }
    std::vector<const Expression*> operands;
    if (!takesContext(expr, &operands)) {
      return expr.type->getBitWidth();
    }
    size_t width = 0;
    for (const Expression* operand : operands) {
      width = std::max(width, widthByItself(*operand));
    }
    return width;
  }

  // `value inside {items}` (IEEE 1800-2017, 11.4.13): the value is compared
  // with each item apart, as `==?` compares two operands, or as `>=` and
  // `<=` do for a range. The frontend gives the value and all the items one
  // type. The two readings give one result when no operator takes its size
  // from the set, and when no pair is signed in a set that is not: the other
  // forms are refused. An operator that takes its size from its context
  // (11.6.1) has one result when the context of its own pair, the larger
  // width of the two and signed when both are (11.8.1), is the one of the
  // set. Without a match the result is ambiguous when one of the
  // comparisons is. An unpacked array in the set stands for the values in
  // it.
  Truth isInside(const Expression& value,
                 std::span<const Expression* const> items) {
    const std::function<bool(const Expression&)> sizedBySet =
        [&](const Expression& expr) {
          return expr.kind == ExpressionKind::MinTypMax
                     ? sizedBySet(
                           expr.as<slang::ast::MinTypMaxExpression>().selected())
                     : expr.kind != ExpressionKind::Conversion && takesContext(expr);
        };
    const bool onePair =
        items.size() == 1 && items[0]->kind != ExpressionKind::ValueRange;
    const bool mixed = !value.type->isSigned() && signedByItself(value);
    // `$` as a bound, also under the cast that the frontend puts around it.
    const auto unbounded = [](const Expression& expr) {
      const Expression* inner = &expr;
      while (inner->kind == ExpressionKind::Conversion) {
        inner = &inner->as<slang::ast::ConversionExpression>().operand();
      }
      return inner->kind == ExpressionKind::UnboundedLiteral;
    };
    // Whether the context of the pair of the value and this item is the one
    // of the set.
    const auto contextOfSet = [&](const Expression& item) {
      return !item.type->isUnpackedArray() &&
             std::max(widthByItself(value), widthByItself(item)) ==
                 value.type->getBitWidth() &&
             (signedByItself(value) && signedByItself(item)) ==
                 value.type->isSigned();
    };
    const auto sameResult = [&](const Expression& item) {
      if (unbounded(item)) {
        return;
      }
      if (!onePair && (sizedBySet(value) || sizedBySet(item)) &&
          !contextOfSet(item)) {
        throw Unsupported{"`inside` with an operator whose size depends on "
                          "the other values of the set"};
      }
      const auto* element = &item.type->getCanonicalType();
      while (element->isUnpackedArray()) {
        element = &element->getArrayElementType()->getCanonicalType();
      }
      if (mixed && (item.type->isUnpackedArray() ? element->isSigned()
                                                 : signedByItself(item))) {
        throw Unsupported{"`inside` with a signed value and both signed and "
                          "unsigned values in its set"};
      }
    };
    for (const auto* item : items) {
      if (item->kind != ExpressionKind::ValueRange) {
        sameResult(*item);
      } else {
        const auto& range = item->as<slang::ast::ValueRangeExpression>();
        sameResult(range.left());
        sameResult(range.right());
      }
    }
    const bool leftSigned = value.type->isSigned();
    const Bits left = compile(value);
    // The values that an item stands for: an unpacked array for the single
    // values in it.
    struct Item {
      Bits bits;
      bool isSigned;
    };
    const auto valuesIn = [&](const Expression& item) {
      std::vector<Item> values;
      if (const auto& type = item.type->getCanonicalType();
          type.isQueue() || type.kind == SymbolKind::DynamicArrayType) {
        // A queue or a dynamic array that is a constant, as a parameter:
        // its elements (IEEE 1800-2017, 11.4.13).
        const auto& element = *type.getArrayElementType();
        const auto whole = evaluated(item);
        const auto add = [&](const slang::ConstantValue& one) {
          if (!one.isInteger() || !element.isIntegral()) {
            throw Unsupported{"`inside` with a queue or a dynamic array whose "
                              "elements are not integral values"};
          }
          values.push_back({fromConstant(one.integer(), widthOfType(element)),
                            element.isSigned()});
        };
        if (whole.isQueue()) {
          for (const auto& one : *whole.queue()) {
            add(one);
          }
        } else if (whole.isUnpacked()) {
          for (const auto& one : whole.elements()) {
            add(one);
          }
        } else {
          throw Unsupported{"a dynamic array, a queue or an associative array"};
        }
        return values;
      }
      const Bits bits = compile(item);
      forEachPart(*item.type, 0, [&](const slang::ast::Type& part, size_t low) {
        values.push_back({Bits(bits.begin() + low, bits.begin() + low + widthOfType(part)),
                          part.isSigned()});
      });
      return values;
    };
    // Each comparison is made at the common width of its two operands, signed
    // only when both are.
    struct Pair {
      Bits value;
      Bits other;
      bool isSigned;
    };
    const auto widen = [&](const Item& other) {
      const size_t common = std::max(left.size(), other.bits.size());
      const bool isSigned = leftSigned && other.isSigned;
      return Pair{resize(left, common, isSigned), resize(other.bits, common, isSigned),
                  isSigned};
    };
    // a >= b for the two values of a pair: ambiguous with an unknown bit.
    const auto atLeast = [](const Bits& a, const Bits& b, bool isSigned) {
      BoolExpr* holds = notExpr(lessThan(valuesOf(a), valuesOf(b), isSigned));
      BoolExpr* unknown = orExpr(anyUnknown(a), anyUnknown(b));
      return unknown == constFalse()
                 ? exactly(holds)
                 : Truth{andExpr(holds, notExpr(unknown)),
                         andExpr(notExpr(holds), notExpr(unknown)), false};
    };
    // The comparison with one bound of a range. `$` is the lowest or the
    // highest value of the type of the value (11.4.13): it holds, and is
    // ambiguous with an unknown bit as the others are.
    const auto withinBound = [&](const Expression& bound, bool low) {
      if (unbounded(bound)) {
        BoolExpr* unknown = anyUnknown(left);
        return unknown == constFalse()
                   ? exactly(constTrue())
                   : Truth{notExpr(unknown), constFalse(), false};
      }
      const Pair pair = widen(valuesIn(bound).front());
      return low ? atLeast(pair.value, pair.other, pair.isSigned)
                 : atLeast(pair.other, pair.value, pair.isSigned);
    };
    Truth result = exactly(constFalse());
    for (const auto* item : items) {
      if (item->kind != ExpressionKind::ValueRange) {
        // A set value is compared as by ==?.
        if (const auto pattern = constant(*item);
            pattern && pattern->hasUnknown() && !canBeUnknown(left)) {
          result = orOf(result, exactly(matchesPattern(left, *pattern)));
          continue;
        }
        for (const Item& single : valuesIn(*item)) {
          const Pair pair = widen(single);
          result = orOf(result, wildcardEqualOf(pair.value, pair.other));
        }
        continue;
      }
      const auto& range = item->as<slang::ast::ValueRangeExpression>();
      if (range.rangeKind != slang::ast::ValueRangeKind::Simple) {
        throw Unsupported{"a tolerance range"};
      }
      result = orOf(result, andOf(withinBound(range.left(), true),
                                  withinBound(range.right(), false)));
    }
    return result;
  }

  // a == b as a case statement compares them: bit by bit, a bit that is x
  // or z being equal to the same bit (IEEE 1800-2017, 12.5). In `casez` a bit
  // that is z in either value is left out, and in `casex` one that is x or z
  // (12.5.1).
  static BoolExpr* sameUnder(const Bits& a, const Bits& b,
                             slang::ast::CaseStatementCondition condition) {
    using slang::ast::CaseStatementCondition;
    if (condition != CaseStatementCondition::WildcardJustZ &&
        condition != CaseStatementCondition::WildcardXOrZ) {
      return sameBits(a, b);
    }
    const auto leftOut = [&](const Bit& bit) {
      return condition == CaseStatementCondition::WildcardXOrZ
                 ? isUnknown(bit)
                 : andExpr(isUnknown(bit), notExpr(bit.value));
    };
    BoolExpr* result = constTrue();
    for (size_t i = 0; i < a.size(); ++i) {
      result = andExpr(result, orExpr(orExpr(leftOut(a[i]), leftOut(b[i])),
                                      sameBits({a[i]}, {b[i]})));
    }
    return result;
  }

  // `value matches pattern` (IEEE 1800-2017, 12.6): a constant, the wildcard
  // `.*`, a name, which is given the value, a member of a packed tagged
  // union, or a pattern for each member of a structure.
  // The result is never ambiguous: a constant is compared as a case compares
  // it, in the kind of case that `condition` is (12.6.1).
  BoolExpr* matches(const slang::ast::Pattern& pattern, const Bits& value,
                    slang::ast::CaseStatementCondition condition =
                        slang::ast::CaseStatementCondition::Normal) {
    // The member of this type that starts at `offset`, read as such.
    const auto part = [&](size_t offset, const slang::ast::Type& type) {
      const size_t width = widthOfType(type);
      if (offset + width > value.size()) {
        throw Unsupported{"a pattern of unresolved width"};  // LCOV_EXCL_LINE
      }
      return heldBy(type,
                    Bits(value.begin() + offset, value.begin() + offset + width));
    };
    switch (pattern.kind) {
      case slang::ast::PatternKind::Wildcard:
        return constTrue();
      case slang::ast::PatternKind::Variable:
        patternValues_[&pattern.as<slang::ast::VariablePattern>().variable] = value;
        return constTrue();
      case slang::ast::PatternKind::Constant: {
        const Bits bits = compile(pattern.as<slang::ast::ConstantPattern>().expr);
        if (bits.size() != value.size()) {
          throw Unsupported{"a pattern of unresolved width"};  // LCOV_EXCL_LINE
        }
        return sameUnder(value, bits, condition);
      }
      case slang::ast::PatternKind::Tagged: {
        // A packed tagged union has its tag in the highest bits, and the
        // bits of each member in the lowest ones (IEEE 1800-2017, 7.3.2).
        const auto& tagged = pattern.as<slang::ast::TaggedPattern>();
        const size_t tagBits = tagWidth(tagged.member, value.size());
        BoolExpr* all = sameUnder(Bits(value.end() - tagBits, value.end()),
                                  number(tagged.member.fieldIndex, tagBits),
                                  condition);
        if (tagged.valuePattern != nullptr) {
          all = andExpr(all, matches(*tagged.valuePattern,
                                     part(0, tagged.member.getType()),
                                     condition));
        }
        return all;
      }
      case slang::ast::PatternKind::Structure: {
        BoolExpr* all = constTrue();
        for (const auto& member :
             pattern.as<slang::ast::StructurePattern>().patterns) {
          all = andExpr(all, matches(*member.pattern,
                                     part(memberOffset(*member.field, holderOf(*member.field)),
                                          member.field->getType()),
                                     condition));
        }
        return all;
      }
      default:
        throw Unsupported{"a pattern that is not supported yet"};  // LCOV_EXCL_LINE
    }
  }

  // The structure that a member is declared in.
  static const slang::ast::Type& holderOf(const slang::ast::FieldSymbol& member) {
    return member.getParentScope()->asSymbol().as<slang::ast::Type>();
  }

  // The width of the tag of the packed tagged union that `member` belongs
  // to, as a value of `width` bits.
  static size_t tagWidth(const slang::ast::Symbol& member, size_t width) {
    const auto* scope = member.getParentScope();
    const auto* type = scope != nullptr ? &scope->asSymbol() : nullptr;
    if (type == nullptr || type->kind != SymbolKind::PackedUnionType) {
      throw Unsupported{"a tagged union that is not packed"};  // LCOV_EXCL_LINE
    }
    const size_t tagBits = type->as<slang::ast::PackedUnionType>().tagBits;
    if (tagBits == 0 || tagBits > width) {
      throw Unsupported{"a tagged union of unresolved width"};  // LCOV_EXCL_LINE
    }
    return tagBits;
  }

 public:
  // The condition of an `if` or of a conditional operator: each of its parts,
  // joined by `&&&`, holds. A part is a Boolean or `value matches pattern`.
  template <typename Conditions>
  Truth predicateOf(const Conditions& conditions) {
    Truth all = exactly(constTrue());
    for (const auto& condition : conditions) {
      // A clause is evaluated only when none before it fails (IEEE
      // 1800-2017, 12.6.2). A match is never ambiguous; a Boolean can be.
      Reach narrowed(*this, andExpr(reach_, all.notFalse()));
      Operand only(*this, all.notFalse());
      all = andOf(all, condition.pattern == nullptr
                           ? truthOf(compile(*condition.expr))
                           : exactly(matches(*condition.pattern,
                                             compile(*condition.expr))));
    }
    return all;
  }

  // The same for a statement, which takes its first branch only when the
  // condition is known and not zero (IEEE 1800-2017, 12.4 and 12.6.2).
  template <typename Conditions>
  BoolExpr* predicate(const Conditions& conditions) {
    return predicateOf(conditions).yes;
  }

  // Whether `item` selects the case expression of `choice` (IEEE 1800-2017,
  // 12.5): by equality, in `casez` and `casex` without the bits of a constant
  // item that are z, or x or z, and in `case inside` as `inside` does. The
  // case expression is `selector`; an equality compares at `width` bits.
  BoolExpr* caseItem(const slang::ast::CaseStatement& choice, const Bits& selector,
                     const Expression& item, size_t width, bool selectorSigned,
                     bool itemSigned) {
    using slang::ast::CaseStatementCondition;
    if (choice.condition == CaseStatementCondition::Inside) {
      // An item is selected when the membership holds, not when it is
      // ambiguous.
      const Expression* const items[] = {&item};
      return isInside(choice.expr, items).yes;
    }
    const auto pattern = constant(item);
    if (canBeUnknown(selector) || !pattern || !pattern->hasUnknown()) {
      return sameUnder(resize(selector, width, selectorSigned),
                       resize(compile(item), width, itemSigned), choice.condition);
    }
    // A case expression without an unknown bit is equal to no bit written x
    // or z that is compared.
    if (pattern->getBitWidth() != selector.size()) {
      throw Unsupported{"a case item of unresolved width"};  // LCOV_EXCL_LINE
    }
    BoolExpr* result = constTrue();
    for (size_t i = 0; i < selector.size(); ++i) {
      const slang::logic_t bit = (*pattern)[static_cast<int32_t>(i)];
      if (!bit.isUnknown()) {
        result = andExpr(result, bit.value == 1 ? selector[i].value
                                                : notExpr(selector[i].value));
      } else if (choice.condition == CaseStatementCondition::Normal ||
                 (choice.condition == CaseStatementCondition::WildcardJustZ &&
                  bit.value != slang::logic_t::z.value)) {
        return constFalse();
      }
    }
    return result;
  }

 private:
  // Offset of element `index` of a value, in elements from its least
  // significant end.
  static std::optional<size_t> elementOffset(const slang::ConstantRange& range,
                                             int64_t index) {
    if (index < range.lower() || index > range.upper()) {
      return std::nullopt;
    }
    return static_cast<size_t>(range.translateIndex(static_cast<int32_t>(index)));
  }

  Bits elementSelect(const slang::ast::ElementSelectExpression& expr,
                     size_t width) {
    const auto& valueType = *expr.value().type;
    if (!isFixedArray(valueType)) {
      throw Unsupported{"an element select on a value that is no array of a "
                        "fixed size"};
    }
    const Bits value = compile(expr.value());
    const auto range = valueType.getFixedRange();
    const Bits none = outside(width, valueType);
    const auto element = [&](int64_t index) {
      const auto offset = elementOffset(range, index);
      if (!offset || (*offset + 1) * width > value.size()) {
        return none;
      }
      return Bits(value.begin() + *offset * width,
                  value.begin() + (*offset + 1) * width);
    };
    if (const auto index = fixedInt(expr.selector())) {
      return element(*index);
    }
    // An index with an unknown bit reads like one outside the vector or the
    // array (IEEE 1800-2017, 7.4.6 and 11.5.1).
    const Bits givenIndex = compile(expr.selector());
    const Bits selector = valuesOf(givenIndex);
    const bool selectorSigned = expr.selector().type->isSigned();
    Bits result(width, constFalse());
    Bits inside(width, constFalse());
    for (int64_t index = range.lower(); index <= range.upper(); ++index) {
      BoolExpr* selected = equalsConstant(selector, index, selectorSigned);
      if (selected == constFalse()) {
        continue;
      }
      const Bits bits = element(index);
      for (size_t i = 0; i < width; ++i) {
        result[i] = orWhen(result[i], selected, bits[i]);
        inside[i] = orExpr(inside[i], selected);
      }
    }
    if (canLeave(selector.size(), selectorSigned, range)) {
      result = unknownOutside(std::move(result), inside, none);
    }
    return outsideWhere(std::move(result), anyUnknown(givenIndex), none);
  }

  // Whether an index of that many bits has values outside the range.
  static bool canLeave(size_t bits, bool isSigned, const slang::ConstantRange& range) {
    return bits > 30 || (isSigned ? -(int64_t{1} << (bits - 1)) : 0) < range.lower() ||
           (int64_t{1} << (isSigned ? bits - 1 : bits)) - 1 > range.upper();
  }

  // `bits` is an element or a member of an unpacked value as the frontend
  // selects it. In the steps where a signal in one of its selects is no index
  // of its array, the select reads an element that does not exist (IEEE
  // 1800-2017, 7.4.6), and what is written around it is read from that.
  Bits whereItExists(const Expression& expr, Bits bits) {
    struct Select {
      const slang::ast::ElementSelectExpression* expr;
      BoolExpr* outside;
    };
    std::vector<Select> selects;
    std::unordered_map<const Expression*, Bits> given;
    for (const Expression* part = &expr;;) {
      if (part->kind == ExpressionKind::MemberAccess) {
        part = &part->as<slang::ast::MemberAccessExpression>().value();
        continue;
      }
      if (part->kind != ExpressionKind::ElementSelect) {
        break;
      }
      const auto& select = part->as<slang::ast::ElementSelectExpression>();
      part = &select.value();
      if (constantInt(select.selector())) {
        continue;
      }
      const auto range = part->type->getFixedRange();
      const Bits index = compile(select.selector());
      given.emplace(&select.selector(), index);
      const bool isSigned = select.selector().type->isSigned();
      BoolExpr* outside = anyUnknown(index);
      if (canLeave(index.size(), isSigned, range)) {
        const size_t width = std::max<size_t>(index.size(), 32) + 1;
        const Bits value = resize(valuesOf(index), width, isSigned);
        const auto bound = [&](int32_t at) {
          return fromConstant(slang::SVInt(static_cast<slang::bitwidth_t>(width),
                                           static_cast<uint64_t>(int64_t{at}), true),
                              width);
        };
        outside = orExpr(outside, orExpr(lessThan(value, bound(range.lower()), true),
                                         lessThan(bound(range.upper()), value, true)));
      }
      if (outside != constFalse()) {
        selects.push_back({&select, outside});
      }
    }
    // The select nearest to the signal decides: it comes last.
    for (const Select& select : selects) {
      const auto& read = *select.expr;
      Bits none = outside(widthOfType(*read.type), *read.value().type);
      if (&read != &expr) {
        given[&read] = std::move(none);
        std::swap(standIns_, given);
        try {
          none = compileParts(expr, bits.size());
        } catch (...) {
          std::swap(standIns_, given);
          throw;
        }
        std::swap(standIns_, given);
        given.erase(&read);
      }
      for (size_t i = 0; i < bits.size(); ++i) {
        bits[i] = muxOf(select.outside, none[i], bits[i]);
      }
    }
    return bits;
  }

  // One more value of a read that a signal selects: the bits of `bit` in
  // the steps where it is the one selected.
  static Bit orWhen(const Bit& sum, BoolExpr* selected, const Bit& bit) {
    return Bit(orExpr(sum.value, andExpr(selected, bit.value)),
               orExpr(isUnknown(sum), andExpr(selected, isUnknown(bit))));
  }

  // A bit read outside its vector or its array has no value of the design: it
  // is the one of `none`, the element read there. `bits` has 0 for it.
  // `inside` tells for each bit the steps where it is read inside.
  static Bits unknownOutside(Bits bits, const Bits& inside, const Bits& none) {
    for (size_t i = 0; i < bits.size(); ++i) {
      bits[i] = orWhen(bits[i], notExpr(inside[i]), none[i % none.size()]);
    }
    return bits;
  }

  // The same for a read that is outside as a whole in the steps `outside`.
  static Bits outsideWhere(Bits bits, BoolExpr* outside, const Bits& none) {
    for (size_t i = 0; outside != constFalse() && i < bits.size(); ++i) {
      const Bit inside(andExpr(bits[i].value, notExpr(outside)),
                       andExpr(isUnknown(bits[i]), notExpr(outside)));
      bits[i] = orWhen(inside, outside, none[i % none.size()]);
    }
    return bits;
  }

  // An element of `width` bits read outside its vector or its array: x, or 0
  // for two-state bits (IEEE 1800-2017, 11.5.1), and in an unpacked array what
  // Table 7-1 gives for the type of the element.
  Bits outside(size_t width, const slang::ast::Type& vector) const {
    return vector.isUnpackedArray() ? startOf(*vector.getArrayElementType())
           : vector.isFourState()   ? allUnknown(width)
                                    : Bits(width, constFalse());
  }

  static BoolExpr* equalsConstant(const Bits& bits, int64_t value, bool isSigned) {
    const size_t width = bits.size();
    if (width < 63) {
      const int64_t low = isSigned ? -(int64_t{1} << (width - 1)) : 0;
      const int64_t high = isSigned ? (int64_t{1} << (width - 1)) - 1
                                    : (int64_t{1} << width) - 1;
      if (value < low || value > high) {
        return constFalse();
      }
    } else if (!isSigned && value < 0) {
      return constFalse();  // LCOV_EXCL_LINE
    }
    BoolExpr* result = constTrue();
    for (size_t i = 0; i < width; ++i) {
      const bool one = i < 63 ? ((value >> i) & 1) != 0 : value < 0;
      BoolExpr* known = bits[i];
      result = andExpr(result, one ? known : notExpr(known));
    }
    return result;
  }

  // The offset of the lowest element of a part select whose first bound is
  // `start`, in elements from the least significant end of the vector. It
  // lies outside the vector when the select leaves it.
  static int64_t partOffset(const slang::ConstantRange& range,
                            slang::ast::RangeSelectionKind kind, int64_t start,
                            int64_t second) {
    int64_t last = second;
    if (kind == slang::ast::RangeSelectionKind::IndexedUp) {
      last = start + second - 1;
    } else if (kind == slang::ast::RangeSelectionKind::IndexedDown) {
      last = start - second + 1;
    }
    return range.isDescending() ? std::min(start, last) - range.lower()
                                : range.upper() - std::max(start, last);
  }

  Bits rangeSelect(const slang::ast::RangeSelectExpression& expr, size_t width) {
    const auto& valueType = *expr.value().type;
    if (!isFixedArray(valueType)) {
      throw Unsupported{"a part select on a value that is no array of a fixed "
                        "size"};
    }
    const auto kind = expr.getSelectionKind();
    const auto first = fixedInt(expr.left());
    const auto second = fixedInt(expr.right());
    // Only the base of an indexed select may vary.
    if (!second || (!first && kind == slang::ast::RangeSelectionKind::Simple)) {
      throw Unsupported{"a part select with a variable bound"};  // LCOV_EXCL_LINE
    }
    const Bits value = compile(expr.value());
    const auto range = valueType.getFixedRange();
    const size_t elementWidth = value.size() / range.width();
    const Bits none = outside(elementWidth, valueType);
    // Where the bits selected when the first bound is `start` begin: outside
    // the vector when the select leaves it.
    const auto lowest = [&](int64_t start) {
      return partOffset(range, kind, start, *second) *
             static_cast<int64_t>(elementWidth);
    };
    const auto holds = [&](int64_t start) {
      return lowest(start) >= 0 && lowest(start) + width <= value.size();
    };
    if (first) {
      if (holds(*first)) {
        const auto begin = value.begin() + lowest(*first);
        return Bits(begin, begin + width);
      }
      // The bits inside the vector are read, the others are outside.
      Bits result(width);
      for (size_t i = 0; i < width; ++i) {
        const int64_t position = lowest(*first) + static_cast<int64_t>(i);
        result[i] = position >= 0 && position < static_cast<int64_t>(value.size())
                        ? value[position]
                        : none[i % elementWidth];
      }
      return result;
    }
    const Bits givenBase = compile(expr.left());
    const Bits base = valuesOf(givenBase);
    const bool baseSigned = expr.left().type->isSigned();
    const auto reached = reach(base, baseSigned);
    const bool leaves =
        !reached || !holds(reached->first) || !holds(reached->second);
    // The bounds that keep a part of the select inside the vector.
    const int64_t span = static_cast<int64_t>(width / elementWidth);
    Bits result(width, constFalse());
    Bits inside(width, constFalse());
    for (int64_t start = range.lower() - span + 1;
         start <= range.upper() + span - 1; ++start) {
      BoolExpr* selected = equalsConstant(base, start, baseSigned);
      if (selected == constFalse()) {
        continue;
      }
      for (size_t i = 0; i < width; ++i) {
        const int64_t position = lowest(start) + static_cast<int64_t>(i);
        if (position >= 0 && position < static_cast<int64_t>(value.size())) {
          result[i] = orWhen(result[i], selected, value[position]);
          inside[i] = orExpr(inside[i], selected);
        }
      }
    }
    if (leaves) {
      result = unknownOutside(std::move(result), inside, none);
    }
    return outsideWhere(std::move(result), anyUnknown(givenBase), none);
  }

  // The least and the greatest value an index can take, read from its
  // constant bits. Nothing when it may be negative or reaches no vector.
  static std::optional<std::pair<int64_t, int64_t>> reach(const Bits& bits,
                                                          bool isSigned) {
    int64_t low = 0;
    int64_t high = 0;
    for (size_t i = 0; i < bits.size(); ++i) {
      if (bits[i] == constFalse()) {
        continue;
      }
      if (i >= 30 || (isSigned && i + 1 == bits.size())) {
        return std::nullopt;
      }
      high += int64_t{1} << i;
      if (bits[i] == constTrue()) {
        low += int64_t{1} << i;
      }
    }
    return std::make_pair(low, high);
  }

  // The value `bit` had at the last earlier tick of the property clock where
  // `enable` held.
  BoolExpr* previous(BoolExpr* bit, BoolExpr* enable = constTrue()) {
    countsOwnTicks_ = countsOwnTicks_ || conditioning_ || disabling_;
    return previousAt(bit, andExpr(enable, gate_));
  }

  // The value `bit` had in the last earlier step where `ticks` held.
  BoolExpr* previousAt(BoolExpr* bit, BoolExpr* ticks) {
    const auto key = std::make_pair(bit, ticks);
    const auto found = previousByBit_.find(key);
    if (found != previousByBit_.end()) {
      return found->second;
    }
    return previousByBit_.emplace(key, previous_(bit, ticks)).first->second;
  }

 public:
  // The global clocking declaration seen from the property: the nearest one
  // in the enclosing scopes (IEEE 1800-2017, 14.14).
  const slang::ast::ClockingBlockSymbol* globalClocking() const {
    for (const slang::ast::Scope* scope = astContext_.scope; scope != nullptr;
         scope = scope->asSymbol().getHierarchicalParent()) {
      for (const auto& block :
           scope->membersOfType<slang::ast::ClockingBlockSymbol>()) {
        if (block.isGlobal) {
          return &block;
        }
      }
    }
    return nullptr;
  }

  // A clocking block name or `$global_clock` used as a clocking event stands
  // for the event of that clocking block (IEEE 1800-2017, 14.13 and 14.14).
  const slang::ast::TimingControl& resolved(
      const slang::ast::TimingControl& clocking) const {
    if (clocking.kind != slang::ast::TimingControlKind::SignalEvent) {
      return clocking;
    }
    const auto& event = clocking.as<slang::ast::SignalEventControl>();
    if (event.edge != slang::ast::EdgeKind::None ||
        event.iffCondition != nullptr) {
      return clocking;
    }
    const slang::ast::Symbol* block = event.expr.getSymbolReference();
    if (event.expr.kind == ExpressionKind::Call &&
        event.expr.as<slang::ast::CallExpression>().getSubroutineName() ==
            "$global_clock") {
      block = globalClocking();
    }
    if (event.expr.kind == ExpressionKind::Call &&
        event.expr.as<slang::ast::CallExpression>().getSubroutineName() ==
            "$inferred_clock") {
      const auto found = inferred_.find(&event.expr);
      const slang::ast::TimingControl* inferred =
          found != inferred_.end()
              ? found->second
              : ofInstance(event.expr.as<slang::ast::CallExpression>());
      if (inferred == nullptr) {
        throw Unsupported{"`$inferred_clock` where no clocking event is in "
                          "force"};
      }
      return resolved(*inferred);
    }
    if (block == nullptr || block->kind != SymbolKind::ClockingBlock) {
      return clocking;
    }
    return resolved(block->as<slang::ast::ClockingBlockSymbol>().getEvent());
  }

  // The scope that instantiates the checker of which `call`, an inferred
  // value function, is the default value of an argument: the function is
  // read in the context of the instance (IEEE 1800-2017, 17.4). Null for a
  // call of a property or of a sequence. `procedural` tells a checker that
  // is instantiated in procedural code, which takes the clock of the
  // procedure that holds it.
  const slang::ast::Scope* instantiating(const slang::ast::CallExpression& call,
                                         bool* procedural = nullptr) const {
    const auto* declared = &std::get<1>(call.subroutine).scope->asSymbol();
    // A checker inside another checker is reached through its instance
    // (IEEE 1800-2017, 17.3).
    for (const slang::ast::Scope* scope = astContext_.scope; scope != nullptr;
         scope = scope->asSymbol().getHierarchicalParent()) {
      const auto& symbol = scope->asSymbol();
      if (symbol.kind != SymbolKind::CheckerInstanceBody) {
        continue;
      }
      const auto& body = symbol.as<slang::ast::CheckerInstanceBodySymbol>();
      if (&symbol == declared || &body.checker == declared) {
        if (procedural != nullptr) {
          *procedural = body.isProcedural;
        }
        return body.parentInstance == nullptr
                   ? nullptr
                   : body.parentInstance->getParentScope();
      }
    }
    return nullptr;
  }

  // The clocking event that `$inferred_clock` stands for as the default
  // value of an argument of a checker: the clock of the procedure that holds
  // the instance, or else the default clocking where the instance stands
  // (IEEE 1800-2017, 17.4). Null when there is none, or for a call of a
  // property or of a sequence.
  const slang::ast::TimingControl* ofInstance(
      const slang::ast::CallExpression& call) const {
    bool procedural = false;
    const auto* scope = instantiating(call, &procedural);
    if (scope == nullptr) {
      return nullptr;
    }
    if (procedural) {
      return holderClock_;
    }
    const auto* inherited = scope->getCompilation().getDefaultClocking(*scope);
    return inherited != nullptr && inherited->kind == SymbolKind::ClockingBlock
               ? &inherited->as<slang::ast::ClockingBlockSymbol>().getEvent()
               : nullptr;
  }

  // `$inferred_clock` is the default value of an argument of a property or
  // of a sequence. It stands for the clocking event in force where that
  // property or sequence is instantiated: the one at the assertion statement
  // for an instance that is the whole property of the statement, and the one
  // that the clock flow gives at the instance elsewhere (IEEE 1800-2017,
  // 16.14.7). `statement` is the event at the statement: the clock inferred
  // from its block, or else the default clocking. `holder` is the clock of
  // the procedure that holds the checker instance of the assertion, for an
  // assertion that is tried where that instance stands.
  void inferClocks(const AssertionExpr& property,
                   const slang::ast::TimingControl* statement,
                   const slang::ast::TimingControl* holder) {
    holderClock_ = holder;
    const slang::ast::TimingControl* flowing = statement;
    // The instances around, innermost last, each with the event in force
    // where it is written.
    std::vector<std::pair<const slang::ast::Symbol*,
                          const slang::ast::TimingControl*>> entered;
    auto visitor = slang::ast::makeVisitor(
        [&](auto& self, const slang::ast::AssertionInstanceExpression& instance) {
          entered.emplace_back(&instance.symbol, flowing);
          self.visitDefault(instance);
          entered.pop_back();
        },
        [&](auto& self, const slang::ast::ClockingAssertionExpr& clocked) {
          clocked.clocking.visit(self);
          const auto* outer = flowing;
          flowing = &clocked.clocking;
          clocked.expr.visit(self);
          flowing = outer;
        },
        [&](auto& self, const slang::ast::CallExpression& call) {
          if (call.isSystemCall() &&
              call.getSubroutineName() == "$inferred_clock") {
            // The call is bound in the declaration that has it as a default
            // value: the innermost instance of that declaration gives the
            // event.
            const auto* declared =
                &std::get<1>(call.subroutine).scope->asSymbol();
            const slang::ast::TimingControl* event = nullptr;
            for (auto at = entered.rbegin(); at != entered.rend(); ++at) {
              if (at->first == declared) {
                event = at->second;
                break;
              }
            }
            // As the default value of an argument of a checker, it is read
            // where the checker is instantiated: in a procedure, the clock
            // of that procedure (IEEE 1800-2017, 17.4).
            if (instantiating(call) != nullptr) {
              event = ofInstance(call);
            }
            inferred_[&call] = event;
          }
          self.visitDefault(call);
        });
    property.visit(visitor);
  }

  // 1 in the steps where the clocking event happens, in a model of several
  // clocks; `endless` tells whether it keeps happening in every trace. In a
  // model of one clock, throws NeedsSeveralClocks.
  BoolExpr* ticksOf(const slang::ast::TimingControl& given, bool& endless) {
    const auto& clocking = resolved(given);
    if (clocking.kind == slang::ast::TimingControlKind::EventList) {
      // Any of the events of the list.
      BoolExpr* any = constFalse();
      endless = false;
      for (const auto* event :
           clocking.as<slang::ast::EventListControl>().events) {
        bool each = false;
        any = orExpr(any, ticksOf(*event, each));
        endless = endless || each;
      }
      return met(any);
    }
    if (clocking.kind != slang::ast::TimingControlKind::SignalEvent) {
      throw Unsupported{"a clocking event that is not one posedge or negedge"};
    }
    const auto& event = clocking.as<slang::ast::SignalEventControl>();
    return edgeTicks(event, event.edge, endless);
  }

  // The steps that end with the edge `edge` of the signal of `event`, where
  // the `iff` condition of the event holds.
  BoolExpr* edgeTicks(const slang::ast::SignalEventControl& event,
                      slang::ast::EdgeKind edge, bool& endless) {
    if (!tick_) {
      throw NeedsSeveralClocks{};
    }
    // An edge of a vector is the edge of its least significant bit (IEEE
    // 1800-2017, 9.4.2); any change of a vector is a change of any bit.
    const Bits level = clockSignal(event.expr);
    std::string problem;
    const auto rising = [&](BoolExpr* value, bool& keeps) {
      BoolExpr* ticks = tick_(value, keeps, problem);
      if (ticks == nullptr) {
        throw Unsupported{problem};
      }
      return ticks;
    };
    BoolExpr* ticks = nullptr;
    if (edge == slang::ast::EdgeKind::PosEdge) {
      ticks = rising(level.front(), endless);
    } else if (edge == slang::ast::EdgeKind::NegEdge) {
      ticks = rising(notExpr(level.front()), endless);
    } else if (edge == slang::ast::EdgeKind::BothEdges) {
      bool up = false;
      bool down = false;
      ticks = orExpr(rising(level.front(), up),
                     rising(notExpr(level.front()), down));
      endless = up || down;
    } else {
      // Any change of the value.
      ticks = constFalse();
      endless = false;
      for (BoolExpr* bit : level) {
        bool up = false;
        bool down = false;
        ticks = orExpr(ticks, orExpr(rising(bit, up), rising(notExpr(bit), down)));
        endless = endless || up || down;
      }
    }
    if (event.iffCondition != nullptr) {
      ticks = andExpr(ticks,
                      clockCondition(*event.iffCondition, nullptr, level));
      endless = false;
    }
    return met(ticks);
  }

  // Compiles what `body` writes under the clocking event: the values it
  // samples by default are those of the ticks of that event. Returns what
  // `body` returns for the ticks and whether they never stop.
  template <typename Body>
  auto underClock(const slang::ast::TimingControl& given, const Body& body) {
    const auto& clocking = resolved(given);
    bool endless = false;
    BoolExpr* ticks = ticksOf(clocking, endless);
    const auto* outerEvent = event_;
    BoolExpr* outerGate = gate_;
    event_ = clocking.kind == slang::ast::TimingControlKind::SignalEvent
                 ? &clocking.as<slang::ast::SignalEventControl>()
                 : nullptr;
    gate_ = ticks;
    auto result = body(ticks, endless);
    event_ = outerEvent;
    gate_ = outerGate;
    return result;
  }

  // The ticks of the clocking event that is in force.
  BoolExpr* ticksInForce() const { return gate_; }

  // The ticks of a clocking event given to a sampled value function, or null
  // when it is the clock of the property.
  BoolExpr* argumentTicks(const Expression& argument) {
    if (argument.kind != ExpressionKind::ClockingEvent) {
      throw Unsupported{"a clock argument that is not a clocking event"};  // LCOV_EXCL_LINE
    }
    const auto& clocking =
        argument.as<slang::ast::ClockingEventExpression>().timingControl;
    if (isPropertyClock(clocking)) {
      return nullptr;
    }
    // A condition of the clock, or a disable condition, that names the clock
    // of a model where each step is one of its ticks. With several clocks the
    // past value is one register that every step shows, loaded at the ticks
    // of the clock named (IEEE 1800-2017, 16.9.3 and Annex F.6.2; J. Long,
    // A. Seawright, "Synthesizing SVA Local Variables for Formal
    // Verification", DAC 2007).
    if (!tick_ && (conditioning_ || disabling_) &&
        onEdgeOf(clocking, disableClock_)) {
      return constTrue();
    }
    bool endless = false;
    return ticksOf(clocking, endless);
  }

  // 1 at a tick of the property clock when `events` was 1 in a step before
  // it, from its tick before on.
  BoolExpr* sinceLastTick(BoolExpr* events) {
    if (!align_) {
      return events;  // LCOV_EXCL_LINE
    }
    return align_(events, gate_);
  }

 private:

  Bits call(const slang::ast::CallExpression& expr, size_t width) {
    const std::string name(expr.getSubroutineName());
    if (!expr.isSystemCall()) {
      return callFunction(expr, width);
    }
    return immediate_ && readsSamples(name) ? sampledInBlock(expr, name, width)
                                            : systemCall(expr, name, width);
  }

  Bits systemCall(const slang::ast::CallExpression& expr, const std::string& name,
                  size_t width) {
    const auto arguments = expr.arguments();
    const auto present = [&](size_t index) {
      return index < arguments.size() && arguments[index] != nullptr &&
             arguments[index]->kind != ExpressionKind::EmptyArgument;
    };
    const auto bit = [&](BoolExpr* value) { return resize({value}, width, false); };
    // A bit that changed to 1, or to 0, from one sample to the next (IEEE
    // 1800-2017, 16.9.3): it has that value now and did not have it before,
    // when it could be x or z as well.
    const auto changedTo = [](bool one, const Bit& before, const Bit& now) {
      return one ? andExpr(isOne(now), notExpr(isOne(before)))
                 : andExpr(isZero(now), notExpr(isZero(before)));
    };
    if (name == "$inferred_disable") {
      // The condition of the default disable declaration in force where the
      // property is instantiated, or 0 without one (IEEE 1800-2017, 16.14.7).
      const slang::ast::Scope* scope = instantiating(expr);
      if (scope == nullptr) {
        scope = astContext_.scope;
      }
      const Expression* condition =
          scope->getCompilation().getDefaultDisable(*scope);
      return bit(condition != nullptr ? truth(*condition) : constFalse());
    }
    if (!present(0)) {
      throw Unsupported{"`" + name + "` without an argument"};
    }
    const Expression& argument = *arguments[0];
    if (argument.type->isUnpackedArray() &&
        (name == "sum" || name == "product" || name == "and" || name == "or" ||
         name == "xor")) {
      return reduction(expr, name);
    }
    if (name == "index" && argument.kind == ExpressionKind::NamedValue) {
      // The index of the element that the iterator names (IEEE 1800-2017,
      // 7.12.4).
      const auto at = iteratorIndex_.find(
          &argument.as<slang::ast::NamedValueExpression>().symbol);
      if (at == iteratorIndex_.end() ||
          (present(1) && constantInt(*arguments[1]) != 1)) {
        throw Unsupported{"`index` of another dimension than the one that the "
                          "array method goes over"};
      }
      return fromConstant(slang::SVInt(static_cast<slang::bitwidth_t>(width),
                                       static_cast<uint64_t>(at->second), true),
                          width);
    }
    if (name == "name" && argument.type->isEnum()) {
      // The name of the member that has the value, and the empty string when
      // none has it (IEEE 1800-2017, 6.19.5.6).
      const auto& type = argument.type->getCanonicalType().as<slang::ast::EnumType>();
      const Bits value = compile(argument);
      Bits result(width, constFalse());
      for (const auto& member : type.values()) {
        BoolExpr* is =
            sameBits(value, fromConstant(member.getValue().integer(), value.size()));
        const Bits text = fromConstant(std::string(member.name), *expr.type);
        for (size_t i = 0; i < width; ++i) {
          result[i] = orWhen(result[i], is, text[i]);
        }
      }
      return result;
    }
    if (name == "len" && argument.type->isString()) {
      // The number of characters (IEEE 1800-2017, 6.16.1): the place of the
      // last one.
      const Bits text = compile(argument);
      Bits result(width, constFalse());
      for (size_t i = 1; i <= kMaxStringLength; ++i) {
        const auto character = text.end() - 8 * i;
        BoolExpr* there = truthOf(Bits(character, character + 8)).yes;
        const Bits length = number(i, width);
        for (size_t at = 0; at < width; ++at) {
          result[at] = muxOf(there, length[at], result[at]);
        }
      }
      return result;
    }
    if (name == "$countbits" && hasString(*argument.type)) {
      throw Unsupported{"`$countbits` of a string"};
    }
    if (name == "$future_gclk" || name == "$rising_gclk" ||
        name == "$falling_gclk" || name == "$steady_gclk" ||
        name == "$changing_gclk") {
      // The value at the next tick of the global clock (IEEE 1800-2017,
      // 16.9.4; Annex F.6.3). The standard has these functions in a
      // sequence or a property expression only.
      if (disabling_) {
        throw Unsupported{"`" + name + "` in a disable condition, where the "
                          "standard does not allow it (IEEE 1800-2017, "
                          "16.9.4)"};
      }
      if (matchItems_) {
        throw Unsupported{"`" + name + "` in an assertion that has an item on "
                          "the match of a sequence, which the standard does "
                          "not allow (IEEE 1800-2017, 16.9.4)"};
      }
      const auto* block = globalClocking();
      if (block == nullptr || !future_) {
        throw Unsupported{"`" + name + "` without a global clocking"};  // LCOV_EXCL_LINE
      }
      // The steps that end with a tick of the global clock. In a model of
      // one clock every step ends with an edge of that clock.
      BoolExpr* global = constTrue();
      bool endless = false;
      bool within = true;
      if (tick_) {
        global = ticksOf(block->getEvent(), endless);
      } else {
        const auto& clocking = resolved(block->getEvent());
        const auto* edge =
            clocking.kind == slang::ast::TimingControlKind::SignalEvent
                ? &clocking.as<slang::ast::SignalEventControl>()
                : nullptr;
        if (edge == nullptr || event_ == nullptr ||
            (edge->edge != slang::ast::EdgeKind::PosEdge &&
             edge->edge != slang::ast::EdgeKind::NegEdge) ||
            notSampled([&] {
              return compile(edge->expr) != compile(event_->expr);
            })) {
          throw NeedsSeveralClocks{};
        }
        within = edge->edge == event_->edge;
        if (edge->iffCondition != nullptr) {
          global = clockCondition(*edge->iffCondition, nullptr,
                                  clockSignal(edge->expr));
        }
      }
      // The formal semantics has every clocking event at a tick of the
      // global clock (IEEE 1800-2017, Annex F.3.1): the next tick after one
      // of the property is then known before its next one. This holds for
      // each clock of the property, those met later too.
      globalTicks_ = global;
      outsideGlobal_ = "`" + name + "` in a property with a clock that can "
                       "tick where the global clock does not (IEEE 1800-2017, "
                       "Annex F.3.1)";
      if (!within ||
          !std::all_of(ticksMet_.begin(), ticksMet_.end(), [&](BoolExpr* ticks) {
            return ticksWithin(ticks, global);
          })) {
        throw Unsupported{outsideGlobal_};
      }
      const Bits now = compile(argument);
      Bits next = now;
      for (auto& value : next) {
        value = both(value, [&](BoolExpr* part) {
          std::string problem;
          BoolExpr* later = future_(part, global, endless, problem);
          if (later == nullptr) {
            throw Unsupported{problem};
          }
          return later;
        });
      }
      if (name == "$future_gclk") {
        return resize(std::move(next), width, argument.type->isSigned());
      }
      // $rising_gclk and $falling_gclk look at the least significant bit.
      const bool known = !canBeUnknown(now) && !canBeUnknown(next);
      if (name == "$rising_gclk") {
        return bit(known ? andExpr(notExpr(now.front()), next.front())
                         : changedTo(true, now.front(), next.front()));
      }
      if (name == "$falling_gclk") {
        return bit(known ? andExpr(now.front(), notExpr(next.front()))
                         : changedTo(false, now.front(), next.front()));
      }
      BoolExpr* steady = sameBits(now, next);
      return bit(name == "$steady_gclk" ? steady : notExpr(steady));
    }
    // The past values of the global clock are those of its clocking event
    // (IEEE 1800-2017, 16.9.4).
    const bool global = name == "$past_gclk" || name == "$rose_gclk" ||
                        name == "$fell_gclk" || name == "$stable_gclk" ||
                        name == "$changed_gclk";
    BoolExpr* globalTicks = nullptr;
    if (global) {
      const auto* block = globalClocking();
      if (block == nullptr) {
        throw Unsupported{"`" + name + "` without a global clocking"};  // LCOV_EXCL_LINE
      }
      if (!isPropertyClock(block->getEvent())) {
        bool endless = false;
        globalTicks = ticksOf(block->getEvent(), endless);
      }
    }
    // Whether the function has ticks outside the edges of the property clock.
    const auto elsewhere = [&](size_t index) {
      const slang::ast::TimingControl* clocking =
          global ? &globalClocking()->getEvent()
          : present(index) && arguments[index]->kind == ExpressionKind::ClockingEvent
              ? &arguments[index]
                     ->as<slang::ast::ClockingEventExpression>()
                     .timingControl
              : nullptr;
      return clocking != nullptr && !onEdgeOf(*clocking, event_, true);
    };

    if (name == "$past" || name == "$past_gclk") {
      // With its own clock the ticks are those of that clock.
      BoolExpr* own = global ? globalTicks
                      : present(3) ? argumentTicks(*arguments[3])
                                   : nullptr;
      int64_t ticks = 1;
      if (present(1)) {
        const auto count = constantInt(*arguments[1]);
        if (!count || *count < 1 || *count > kMaxPastTicks) {
          throw Unsupported{"$past with an unsupported number of ticks"};
        }
        ticks = *count;
      }
      // With a gating expression only the ticks where it holds count. It is
      // read at each of those ticks, not in the past of a function around
      // this one.
      const auto around = std::exchange(past_, nullptr);
      BoolExpr* enable = present(2) ? truth(*arguments[2]) : constTrue();
      past_ = around;
      return resize(pastOf(argument,
                           [&](BoolExpr* part) {
                             for (int64_t tick = 0; tick < ticks; ++tick) {
                               part = own != nullptr
                                          ? previousAt(part, andExpr(enable, own))
                                          : previous(part, enable);
                             }
                             return part;
                           },
                           elsewhere(3)),
                    width, argument.type->isSigned());
    }
    if (name == "$rose" || name == "$fell" || name == "$stable" ||
        name == "$changed" || global) {
      BoolExpr* own = global       ? globalTicks
                      : present(1) ? argumentTicks(*arguments[1])
                                   : nullptr;
      const Bits now = compile(argument);
      // $rose and $fell look at the least significant bit only.
      const Bits earlier = pastOf(
          argument,
          [&](BoolExpr* part) {
            return own != nullptr ? previousAt(part, own) : previous(part);
          },
          elsewhere(1), name.starts_with("$rose") || name.starts_with("$fell"));
      if (name == "$rose" || name == "$rose_gclk") {
        return bit(canBeUnknown(now)
                       ? changedTo(true, earlier.front(), now.front())
                       : andExpr(now.front(), notExpr(earlier.front())));
      }
      if (name == "$fell" || name == "$fell_gclk") {
        return bit(canBeUnknown(now)
                       ? changedTo(false, earlier.front(), now.front())
                       : andExpr(notExpr(now.front()), earlier.front()));
      }
      // A value that did not change: x and z are values of their own here.
      BoolExpr* stable = sameBits(now, earlier);
      return bit(name == "$stable" || name == "$stable_gclk" ? stable
                                                             : notExpr(stable));
    }
    if (name == "$onehot" || name == "$onehot0") {
      // The bits that are 1 are counted (IEEE 1800-2017, 20.9).
      BoolExpr* one = constFalse();
      BoolExpr* several = constFalse();
      for (const Bit& part : compile(argument)) {
        BoolExpr* value = isOne(part);
        several = orExpr(several, andExpr(one, value));
        one = orExpr(one, value);
      }
      return bit(name == "$onehot" ? andExpr(one, notExpr(several))
                                   : notExpr(several));
    }
    if (name == "$countones") {
      Bits count(width, constFalse());
      for (const Bit& part : compile(argument)) {
        Bits addend(width, constFalse());
        addend.front() = isOne(part);
        count = addBits(count, addend, constFalse());
      }
      return count;
    }
    if (name == "$countbits") {
      // The bits that are equal to the low bit of one of the control
      // arguments, which can be x or z (IEEE 1800-2017, 20.9).
      Bits controls;
      for (size_t i = 1; i < arguments.size(); ++i) {
        controls.push_back(compile(*arguments[i]).front());
      }
      const Bits counted = compile(argument);
      Bits count(width, constFalse());
      for (const Bit& value : counted) {
        Bits addend(width, constFalse());
        for (const Bit& control : controls) {
          addend.front() =
              orExpr(addend.front().value, sameBits({value}, {control}));
        }
        count = addBits(count, addend, constFalse());
      }
      return count;
    }
    if (name == "$isunknown") {
      // A bit of the value is x or z (IEEE 1800-2017, 20.9).
      return bit(anyUnknown(compile(argument)));
    }
    // In a concurrent assertion every value is already the sampled one.
    if (name == "$signed" || name == "$unsigned" || name == "$sampled") {
      return resize(compile(argument), width, argument.type->isSigned());
    }
    if ((name == "next" || name == "prev") &&
        argument.type->getCanonicalType().kind == SymbolKind::EnumType) {
      return enumStep(argument, present(1) ? arguments[1] : nullptr, name == "next",
                      width);
    }
    if (name == "$clog2") {
      // The ceiling of the base 2 logarithm of the argument, read as an
      // unsigned value, and 0 for 0 (IEEE 1800-2017, 20.8.1): the place of
      // its highest 1, and one more when a bit below is 1 too. The clause
      // does not say what an unknown argument gives.
      const Bits value = compile(argument);
      if (canBeUnknown(value)) {
        throw Unsupported{"`$clog2` of a value that can be unknown"};
      }
      Bits result(width, constFalse());
      BoolExpr* below = constFalse();
      for (size_t i = 0; i < value.size(); ++i) {
        const Bits exact = number(i, width);
        const Bits above = number(i + 1, width);
        for (size_t at = 0; at < width; ++at) {
          result[at] = muxBit(value[i], muxBit(below, above[at], exact[at]),
                              result[at]);
        }
        below = orExpr(below, value[i]);
      }
      return result;
    }
    if (name == "$bits" || name == "$left" || name == "$right" ||
        name == "$low" || name == "$high" || name == "$increment" ||
        name == "$size" || name == "$dimensions" ||
        name == "$unpacked_dimensions") {
      // What the type of the argument says, which no value changes for a
      // type of fixed size (IEEE 1800-2017, 20.6.2 and 20.7). The dimensions
      // are counted from the one that varies slowest: the unpacked ones,
      // then the packed ones, then the bits of an element that is a vector
      // by itself, as an `int` or a packed structure.
      const slang::ast::Type* type = &argument.type->getCanonicalType();
      std::vector<slang::ConstantRange> dimensions;
      size_t unpacked = 0;
      while (type->kind == SymbolKind::FixedSizeUnpackedArrayType) {
        const auto& array = type->as<slang::ast::FixedSizeUnpackedArrayType>();
        dimensions.push_back(array.range);
        ++unpacked;
        type = &array.elementType.getCanonicalType();
      }
      if (type->isUnpackedArray() || !type->isFixedSize()) {
        throw Unsupported{"`" + name + "` of a type whose size is not fixed"};
      }
      while (type->kind == SymbolKind::PackedArrayType) {
        const auto& array = type->as<slang::ast::PackedArrayType>();
        dimensions.push_back(array.range);
        type = &array.elementType.getCanonicalType();
      }
      if (type->isIntegral() && !type->isScalar()) {
        dimensions.push_back(
            {static_cast<int32_t>(type->getBitWidth()) - 1, 0});
      }
      const auto given = [&](int64_t value) {
        return fromConstant(slang::SVInt(32, static_cast<uint64_t>(value), true),
                            width);
      };
      if (name == "$bits") {
        return given(static_cast<int64_t>(argument.type->getBitstreamWidth()));
      }
      if (name == "$dimensions") {
        return given(static_cast<int64_t>(dimensions.size()));
      }
      if (name == "$unpacked_dimensions") {
        return given(static_cast<int64_t>(unpacked));
      }
      const auto of = [&](const slang::ConstantRange& range) -> int64_t {
        const bool down = range.left >= range.right;
        return name == "$left"        ? range.left
               : name == "$right"     ? range.right
               : name == "$increment" ? (down ? 1 : -1)
               : name == "$low"       ? (down ? range.right : range.left)
               : name == "$high"      ? (down ? range.left : range.right)
                                      : static_cast<int64_t>(range.width());
      };
      if (!present(1)) {
        if (dimensions.empty()) {
          return allUnknown(width);
        }
        return given(of(dimensions.front()));
      }
      // The second argument: a dimension that the type does not have gives
      // x (20.7).
      if (const auto fixed = constant(*arguments[1])) {
        const auto at = fixed->as<int64_t>();
        if (!at || *at < 1 || static_cast<size_t>(*at) > dimensions.size()) {
          return allUnknown(width);
        }
        return given(of(dimensions[static_cast<size_t>(*at) - 1]));
      }
      const Bits chosen = compile(*arguments[1]);
      if (canBeUnknown(chosen)) {
        throw Unsupported{"`" + name + "` of a dimension that can be unknown"};
      }
      Bits result = allUnknown(width);
      for (size_t at = 0; at < dimensions.size(); ++at) {
        BoolExpr* const here = equalBits(chosen, number(at + 1, chosen.size()));
        const Bits value = given(of(dimensions[at]));
        for (size_t i = 0; i < width; ++i) {
          result[i] = Bit(muxBit(here, value[i].value, result[i].value),
                          andExpr(notExpr(here), result[i].unknown));
        }
      }
      return result;
    }
    if (name == "triggered") {
      return bit(endpoint(argument));
    }
    if (name == "matched") {
      // A match that ended before this tick of the property clock and not
      // before the last one, on the clock of the sequence (IEEE 1800-2017,
      // 16.13.5 and Annex F.6.1).
      return bit(sinceLastTick(endpoint(argument, true)));
    }
    if (name == "$cast") {
      return bit(dynamicCast(expr));
    }
    if (name == "$typename") {
      // The name of the type of its argument (IEEE 1800-2017, 20.6.1), which
      // no value changes: a path into an instance gives the text that the
      // name of a signal of that type gives.
      slang::ast::TypePrinter printer;
      printer.append(*argument.type);
      return resize(fromConstant(slang::ConstantValue(printer.toString()), *expr.type),
                    width, false);
    }
    throw Unsupported{"the system function `" + name + "`"};
  }

  // The sum, the product or a bitwise operator over the elements of an
  // unpacked array, or over what a `with` clause gives for each of them, in
  // the type of an element or of the clause (IEEE 1800-2017, 7.12.3).
  Bits reduction(const slang::ast::CallExpression& expr, const std::string& name) {
    const Expression& array = *expr.arguments()[0];
    const auto [each, iterator] =
        std::get<1>(expr.subroutine).getIteratorInfo();
    const Bits elements = compile(array);
    const auto range = array.type->getFixedRange();
    const size_t width = widthOfType(*array.type->getArrayElementType());
    const auto names = patternValues_;
    const auto indices = iteratorIndex_;
    size_t cells = kMaxArithmeticCells;
    Bits result;
    for (int64_t index = range.lower(); index <= range.upper(); ++index) {
      const auto low = elements.begin() + *elementOffset(range, index) * width;
      Bits value(low, low + width);
      if (each != nullptr) {
        patternValues_[iterator] = std::move(value);
        iteratorIndex_[iterator] = index;
        value = compile(*each);
      }
      if (result.empty()) {
        result = std::move(value);
        continue;
      }
      if (name == "sum" || name == "product") {
        // Unknown on every bit with an unknown bit (11.4.3).
        BoolExpr* unknown = orExpr(anyUnknown(result), anyUnknown(value));
        result = valuesOf(std::move(result));
        value = valuesOf(std::move(value));
        result = unknownWhere(name == "sum"
                                  ? addBits(result, value, constFalse())
                                  : multiplyBits(result, value, cells),
                              unknown);
        continue;
      }
      for (size_t i = 0; i < result.size(); ++i) {
        result[i] = name == "and"  ? andOf(result[i], value[i])
                    : name == "or" ? orOf(result[i], value[i])
                                   : xorOf(result[i], value[i]);
      }
    }
    patternValues_ = names;
    iteratorIndex_ = indices;
    return result;
  }

  BoolExpr* endpoint(const Expression& sequence, bool crossing = false);

  // Whether `clocking` is the clocking event of the property, written again.
  // A value that is the same at every step: a constant, or inside a function
  // what its statements compute from constants, such as a loop index.
  std::optional<int64_t> fixedInt(const Expression& expr) {
    if (const auto value = constantInt(expr)) {
      return value;
    }
    if ((calls_.empty() && fixed_.empty()) || !expr.type->isIntegral()) {
      return std::nullopt;
    }
    const Bits bits = compile(expr);
    if (canBeUnknown(bits)) {
      return std::nullopt;
    }
    int64_t value = 0;
    for (size_t i = 0; i < bits.size(); ++i) {
      if (bits[i] == constFalse()) {
        continue;
      }
      if (bits[i] != constTrue() || i >= 62) {
        return std::nullopt;
      }
      value |= int64_t{1} << i;
    }
    if (expr.type->isSigned() && !bits.empty() && bits.back() == constTrue()) {
      value -= int64_t{1} << bits.size();
    }
    return value;
  }

  struct Left;

  // While the assertion of a function is looked for, `reach_` is the
  // condition for the expression being compiled to be evaluated, from the
  // calling statement of the block on, up to what the call being run adds:
  // its returns and the paths that left a loop.
  struct Reach {
    Reach(ExpressionCompiler& compiler, BoolExpr* inner)
        : compiler_(compiler), outer_(compiler.reach_) {
      if (compiler.sought_ != nullptr) {
        compiler.reach_ = inner;
      }
    }
    ~Reach() { compiler_.reach_ = outer_; }
    ExpressionCompiler& compiler_;
    BoolExpr* outer_;
  };

  // The condition for the operand being compiled to be evaluated at all in
  // the expression around it: the right side of `&&`, `||` and `->`, a side
  // of `?:` and a later clause of `&&&` are evaluated for some values of
  // what stands before them only, and what they write is written only then
  // (IEEE 1800-2017, 11.3.5).
  struct Operand {
    Operand(ExpressionCompiler& compiler, BoolExpr* when)
        : compiler_(compiler), outer_(compiler.evaluated_) {
      compiler.evaluated_ = andExpr(outer_, when);
    }
    ~Operand() { compiler_.evaluated_ = outer_; }
    ExpressionCompiler& compiler_;
    BoolExpr* outer_;
  };

  // The condition for the statement being run to be reached.
  BoolExpr* here() const {
    if (sought_ == nullptr || calls_.empty()) {
      return reach_;
    }
    const Call& call = *calls_.back();
    if (call.left) {
      return constFalse();
    }
    BoolExpr* reached = andExpr(reach_, notExpr(call.returned));
    for (const auto& left : call.away) {
      reached = andExpr(reached, notExpr(left.when));
    }
    return reached;
  }

  // The values of one function call while its statements run.
  struct Call {
    // Arguments and variables. A bit that no statement has set yet is null.
    std::unordered_map<const slang::ast::Symbol*, Bits> values;
    // What the return statements gave, and the paths that have returned.
    Bits result;
    BoolExpr* returned = constFalse();
    // The paths that left the turn of the loop being run, by a `break`, the
    // end of the loop or a `continue`, in the order they left. The values
    // above are those of the paths that stay.
    std::vector<Left> away;
    // No path stays.
    bool left = false;
    // The call is a statement of the block that is followed, or of a call
    // that is one: what it writes outside its own variables, it writes in the
    // block, as if its statements stood there (E. Clarke, D. Kroening, F.
    // Lerda, "A Tool for Checking ANSI-C Programs", TACAS 2004).
    bool ofBlock = false;
    // The output and inout arguments, in order. What they hold where a path
    // returns is kept in `result`, after the value of the function, which
    // has `valueWidth` bits there.
    std::vector<const slang::ast::ValueSymbol*> handedBack;
    size_t valueWidth = 0;

    // The values alone.
    Call alone() const {
      Call copy;
      copy.values = values;
      copy.result = result;
      copy.returned = returned;
      copy.ofBlock = ofBlock;
      copy.handedBack = handedBack;
      copy.valueWidth = valueWidth;
      return copy;
    }
    bool done() const { return left || returned == constTrue(); }
  };

  // Paths that left a turn: the condition to be one of them, for a path that
  // had not left before, whether a `continue` took them, which brings them
  // back for the next turn, and the values they left with.
  struct Left {
    BoolExpr* when;
    bool again;
    Call with;
    // The named block that a `disable` ended, where the paths come back.
    const slang::ast::Symbol* block = nullptr;
  };

  static void leave(Call& call, BoolExpr* when, bool again, Call with,
                    const slang::ast::Symbol* block = nullptr) {
    if (when != constFalse()) {
      call.away.push_back({when, again, std::move(with), block});
    }
  }

  static size_t variableWidth(const slang::ast::ValueSymbol& variable) {
    return widthOfType(variable.getType());
  }

  // What a variable of a function holds before a statement sets it. An
  // automatic one that is not packed is given the start value of its type at
  // once (IEEE 1800-2017, 6.8 and 6.21); the bits of the others have no value
  // yet, see `unset`.
  Bits unsetOf(const slang::ast::ValueSymbol& variable) const {
    const auto& type = variable.getType();
    return !type.isIntegral() && slang::ast::VariableSymbol::isKind(variable.kind) &&
                   variable.as<slang::ast::VariableSymbol>().lifetime ==
                       slang::ast::VariableLifetime::Automatic
               ? startOf(type)
               : Bits(variableWidth(variable), nullptr);
  }

  // What a bit of a variable of a function holds before a statement of the
  // call sets it. An automatic variable starts each call from the default of
  // its type (IEEE 1800-2017, 6.8 and 6.21): 0, or x for a four-state type.
  // A static one holds what an earlier call left, which is no value of the
  // step: a bit without a value.
  Bit unset(const slang::ast::Symbol& symbol) const {
    if (!slang::ast::VariableSymbol::isKind(symbol.kind)) {
      return Bit();  // LCOV_EXCL_LINE
    }
    const auto& variable = symbol.as<slang::ast::VariableSymbol>();
    if (variable.lifetime != slang::ast::VariableLifetime::Automatic ||
        !variable.getType().isIntegral()) {
      return Bit();
    }
    return variable.getType().isFourState() ? Bit(constTrue(), constTrue())
                                            : Bit(constFalse());
  }

  // `whenTrue` or `whenFalse` of a variable, where a bit without a value is
  // one that no statement has set.
  Bit choice(BoolExpr* select, Bit whenTrue, Bit whenFalse,
             const slang::ast::Symbol& symbol) const {
    if (select == constTrue() || (whenTrue.value == whenFalse.value &&
                                  whenTrue.unknown == whenFalse.unknown)) {
      return whenTrue;
    }
    if (select == constFalse()) {
      return whenFalse;
    }
    if (whenTrue.value == nullptr) {
      whenTrue = unset(symbol);
    }
    if (whenFalse.value == nullptr) {
      whenFalse = unset(symbol);
    }
    // A side that is never taken where the statement stands sets nothing: the
    // value is the one of the other side. So a function whose `case` or `if`
    // covers every value of its selector has no path that ends without a
    // value, and keeps nothing from an earlier call (IEEE 1800-2017, 13.4.1).
    const auto neverTaken = [&](BoolExpr* side) {
      BoolExpr* taken = andExpr(path_, side);
      if (!calls_.empty()) {
        taken = andExpr(taken, notExpr(calls_.back()->returned));
      }
      const auto [known, isNew] = neverTaken_.try_emplace(taken, false);
      if (isNew) {
        known->second = neverHolds(taken);
      }
      return known->second;
    };
    if (whenFalse.value == nullptr && whenTrue.value != nullptr &&
        neverTaken(notExpr(select))) {
      return whenTrue;
    }
    if (whenTrue.value == nullptr && whenFalse.value != nullptr &&
        neverTaken(select)) {
      return whenFalse;
    }
    return whenTrue.value != nullptr && whenFalse.value != nullptr
               ? muxOf(select, whenTrue, whenFalse)
               : Bit();
  }

  // What a variable of this type holds once it is given the value: the
  // unknown bits are 0 in a type of two-state bits (IEEE 1800-2017, 6.11.2).
  static Bits heldBy(const slang::ast::Type& type, Bits bits) {
    if (!type.isFourState()) {
      return asTwoState(std::move(bits));
    }
    if (!type.isIntegral() && canBeUnknown(bits)) {
      forEachPart(type, 0, [&](const slang::ast::Type& part, size_t low) {
        if (!part.isFourState()) {
          const auto begin = bits.begin() + low;
          const Bits held = asTwoState(Bits(begin, begin + widthOfType(part)));
          std::copy(held.begin(), held.end(), begin);
        }
      });
    }
    return bits;
  }

  // Runs a function for these arguments. Its statements run in order on
  // values that are logic over the signals: a branch on a signal runs both
  // sides, each on its own copy of the values, and keeps bit by bit the side
  // that is taken. A branch or a loop that only depends on constants runs as
  // written. Returns the value of the function at `width` bits, or nothing
  // for a call that is a statement.
  Bits callFunction(const slang::ast::CallExpression& expr,
                    std::optional<size_t> width) {
    const std::string name(expr.getSubroutineName());
    const auto* function =
        expr.subroutine.index() == 0 ? std::get<0>(expr.subroutine) : nullptr;
    // Only a call that is a statement may give no value.
    if (function == nullptr ||
        (width &&
         (function->subroutineKind != slang::ast::SubroutineKind::Function ||
          function->returnValVar == nullptr)) ||
        calls_.size() >= kMaxCallDepth) {
      throw Unsupported{"a call to `" + name + "`"};
    }
    Call call;
    call.ofBlock = !width && followed_ &&
                   (calls_.size() == *followed_ + 1 || calls_.back()->ofBlock);
    const auto formals = function->getArguments();
    const auto actuals = expr.arguments();
    // The variables that the call writes when it returns.
    std::vector<const Expression*> targets(formals.size(), nullptr);
    std::unordered_set<const slang::ast::Symbol*> written;
    for (size_t i = 0; i < formals.size(); ++i) {
      // A `const ref` argument is read like an input: nothing changes the
      // value it names while the function runs (IEEE 1800-2017, 13.5.2).
      const bool input =
          formals[i]->direction == slang::ast::ArgumentDirection::In ||
          (formals[i]->direction == slang::ast::ArgumentDirection::Ref &&
           formals[i]->flags.has(slang::ast::VariableFlags::Const));
      // An `output` or `inout` argument is a variable of the function whose
      // value goes to the variable of the call when the function returns; an
      // `inout` one begins with the value of that variable (IEEE 1800-2017,
      // 13.5). Such a call is legal in a procedural statement only (13.4).
      // The frontend writes the argument as an assignment to the variable.
      const bool back =
          (formals[i]->direction == slang::ast::ArgumentDirection::Out ||
           formals[i]->direction == slang::ast::ArgumentDirection::InOut) &&
          !calls_.empty() && i < actuals.size() &&
          actuals[i]->kind == ExpressionKind::Assignment;
      if (i >= actuals.size() || (!input && !back)) {
        throw Unsupported{"function `" + name +
                          "` with an argument that is not an input"};
      }
      if (back) {
        targets[i] = &actuals[i]->as<slang::ast::AssignmentExpression>().left();
        const auto* variable = variableOf(*targets[i]);
        // When the selects of the variable are evaluated, and in which order
        // two arguments are handed back, is left open.
        if (variable == nullptr || namesOrCalls(*targets[i], nullptr) != 1 ||
            !written.insert(variable).second) {
          throw Unsupported{"function `" + name +
                            "` with an output argument that is not one "
                            "variable or a constant part of it, or with the "
                            "same variable for two of them"};
        }
        // The order among the other operations of the expression is left
        // open, as for an assignment that is read as a value (11.4.2).
        if ((whole_ != nullptr
                 ? namesOrCalls(*whole_, variable) - namesOrCalls(expr, variable)
                 : 0) +
                (target_ != nullptr ? namesOrCalls(*target_, variable) : 0) !=
            0) {
          throw Unsupported{"a write of `" + std::string(variable->name) +
                            "` inside an expression that also names it or "
                            "calls a function: the standard leaves the order "
                            "open (IEEE 1800-2017, 11.4.2)"};
        }
        call.handedBack.push_back(formals[i]);
        if (formals[i]->direction == slang::ast::ArgumentDirection::Out) {
          call.values[formals[i]] = unsetOf(*formals[i]);
          continue;
        }
      }
      // The arguments are values of the caller.
      const Expression& given = back ? *targets[i] : *actuals[i];
      call.values[formals[i]] = heldBy(
          formals[i]->getType(),
          resize(compile(given), variableWidth(*formals[i]),
                 given.type->isSigned()));
    }
    if (function->returnValVar != nullptr) {
      call.values[function->returnValVar] = unsetOf(*function->returnValVar);
      call.valueWidth = variableWidth(*function->returnValVar);
    }
    if (sought_ != nullptr && !ranItsFunction_) {
      function->getBody().visit(slang::ast::makeVisitor(
          [&](auto&, const slang::ast::ImmediateAssertionStatement& inner) {
            ranItsFunction_ = ranItsFunction_ || &inner == sought_;
          }));
    }
    Reach entered(*this, here());
    // The names of the patterns of the caller are its own.
    auto names = patternValues_;
    calls_.push_back(&call);
    // The statements of the body evaluate expressions of their own.
    const Expression* const around = std::exchange(whole_, nullptr);
    const size_t depth = std::exchange(depth_, 0);
    const Expression* const assigned = std::exchange(target_, nullptr);
    BoolExpr* const evaluated = std::exchange(evaluated_, constTrue());
    try {
      run(function->getBody());
    } catch (...) {
      calls_.pop_back();
      whole_ = around;
      depth_ = depth;
      target_ = assigned;
      evaluated_ = evaluated;
      throw;
    }
    calls_.pop_back();
    whole_ = around;
    depth_ = depth;
    target_ = assigned;
    evaluated_ = evaluated;
    patternValues_ = std::move(names);
    // The return passes the values of the output and inout arguments to the
    // variables of the call (IEEE 1800-2017, 13.5): those of the path that
    // returned, or else what they hold at the end.
    size_t at = call.valueWidth;
    for (size_t i = 0; i < formals.size(); ++i) {
      if (targets[i] == nullptr) {
        continue;
      }
      Bits held = call.values[formals[i]];
      for (auto& bit : held) {
        const Bit given = at < call.result.size() ? call.result[at] : Bit();
        ++at;
        bit = choice(call.returned, given, bit, *formals[i]);
        if (bit.value == nullptr) {
          bit = unset(*formals[i]);
        }
        if (bit.value == nullptr) {
          throw Unsupported{"function `" + name +
                            "` can end without a value for its argument `" +
                            std::string(formals[i]->name) + "`"};
        }
      }
      store(*targets[i],
            resize(heldBy(formals[i]->getType(), std::move(held)),
                   widthOfType(*targets[i]->type),
                   formals[i]->getType().isSigned()));
    }
    if (!width) {
      return {};
    }
    // A path that did not return gives what was assigned to the function name.
    Bits result = call.values[function->returnValVar];
    for (size_t i = 0; i < result.size(); ++i) {
      const Bit given = i < call.result.size() ? call.result[i] : Bit();
      result[i] = choice(call.returned, given, result[i], *function->returnValVar);
      if (result[i].value == nullptr) {
        result[i] = unset(*function->returnValVar);
      }
      if (result[i].value == nullptr) {
        throw Unsupported{"function `" + name + "` can end without a value"};
      }
    }
    return resize(heldBy(function->getReturnType(), std::move(result)), *width,
                  function->getReturnType().isSigned());
  }

  // The values after a branch on `condition`, for the variables of `before`:
  // bit by bit those of the side that is taken. A variable set on one side
  // only holds on the other side what it held before, unless that side has
  // returned or left the turn of its loop and so never reads it again.
  Call join(BoolExpr* condition, Call& yes, Call& no, const Call& before) const {
    Call joined;
    for (const auto& [symbol, bits] : before.values) {
      // A variable declared on a path that left is out of scope where that
      // path comes back: the other side does not have it.
      if (!yes.values.contains(symbol) || !no.values.contains(symbol)) {
        continue;
      }
      const Bits& a = yes.values[symbol];
      const Bits& b = no.values[symbol];
      Bits& merged = joined.values[symbol];
      merged.resize(bits.size());
      for (size_t i = 0; i < bits.size(); ++i) {
        const Bit x = yes.done() ? b[i] : a[i];
        const Bit y = no.done() ? a[i] : b[i];
        merged[i] = choice(condition, x, y, *symbol);
      }
    }
    joined.result.resize(std::max(yes.result.size(), no.result.size()), nullptr);
    for (size_t i = 0; i < joined.result.size(); ++i) {
      const Bit x = i < yes.result.size() ? yes.result[i] : Bit();
      const Bit y = i < no.result.size() ? no.result[i] : Bit();
      joined.result[i] = x.value != nullptr && y.value != nullptr
                             ? muxOf(condition, x, y)
                             : x.value != nullptr ? x : y;
    }
    joined.returned = muxBit(condition, yes.returned, no.returned);
    // No path stays in the turn when one side left it and the other left it
    // or returned.
    joined.left = (yes.left || no.left) && yes.done() && no.done();
    return joined;
  }

  // The paths that left are back with those that stay: the ones that a
  // `continue` took, or all of them when the loop is over. Each bit is that
  // of the first path that left, or else of the ones that stay. A path that
  // stays away did not leave earlier with one that is back.
  // The paths that a `disable` took come back at the end of its block only.
  void rejoin(Call& call, bool all, const slang::ast::Symbol* block = nullptr) const {
    const auto isBack = [&](const Left& left) {
      return left.block == block && (all || left.again);
    };
    if (std::none_of(call.away.begin(), call.away.end(), isBack)) {
      return;
    }
    std::vector<Left> away = std::move(call.away);
    call.away.clear();
    std::vector<Left> back;
    BoolExpr* notBack = constTrue();
    for (auto& left : away) {
      if (isBack(left)) {
        notBack = andExpr(notBack, notExpr(left.when));
        back.push_back(std::move(left));
      } else {
        leave(call, andExpr(notBack, left.when), left.again, std::move(left.with),
              left.block);
      }
    }
    for (auto it = back.rbegin(); it != back.rend(); ++it) {
      Call joined = join(it->when, it->with, call, it->with);
      call.values = std::move(joined.values);
      call.result = std::move(joined.result);
      call.returned = joined.returned;
      call.left = false;
    }
  }

  // Runs `whenTrue` or `whenFalse` when the condition is the same at every
  // step; otherwise both, each on its own copy of the values, and joins them.
  void choose(BoolExpr* condition,
              const std::function<void()>& whenTrue,
              const std::function<void()>& whenFalse) {
    if (condition == constTrue()) {
      return whenTrue();
    }
    if (condition == constFalse()) {
      return whenFalse();
    }
    Call* outer = calls_.back();
    Call yes = outer->alone();
    Call no = outer->alone();
    const auto side = [&](Call& values, const std::function<void()>& statements,
                          BoolExpr* taken) {
      Reach narrowed(*this, andExpr(here(), taken));
      BoolExpr* const outerPath = path_;
      path_ = andExpr(path_, taken);
      calls_.back() = &values;
      try {
        statements();
      } catch (...) {
        calls_.back() = outer;
        path_ = outerPath;
        throw;
      }
      calls_.back() = outer;
      path_ = outerPath;
    };
    side(yes, whenTrue, condition);
    side(no, whenFalse, notExpr(condition));
    Call joined = join(condition, yes, no, *outer);
    outer->values = std::move(joined.values);
    outer->result = std::move(joined.result);
    outer->returned = joined.returned;
    outer->left = joined.left;
    // The paths that left on a side left under the condition of that side.
    for (auto& left : yes.away) {
      leave(*outer, andExpr(condition, left.when), left.again, std::move(left.with),
            left.block);
    }
    for (auto& left : no.away) {
      leave(*outer, andExpr(notExpr(condition), left.when), left.again,
            std::move(left.with), left.block);
    }
  }

  // The items of a case statement from `index` on: the first that matches.
  void caseFrom(const slang::ast::CaseStatement& choice, const Bits& selector,
                size_t index) {
    if (index == choice.items.size()) {
      if (choice.defaultCase != nullptr) {
        run(*choice.defaultCase);
      }
      return;
    }
    const auto& item = choice.items[index];
    BoolExpr* match = constFalse();
    for (const auto* expression : item.expressions) {
      match = orExpr(
          match,
          caseItem(choice, selector, *expression,
                   std::max(selector.size(), widthOfItem(*expression)),
                   choice.expr.type->isSigned(), expression->type->isSigned()));
    }
    choose(match, [&] { run(*item.stmt); },
           [&] { caseFrom(choice, selector, index + 1); });
  }

  // The items of a `case ... matches` from `index` on: the first whose
  // pattern matches and whose filter, when it has one, holds (IEEE
  // 1800-2017, 12.6.1).
  void patternCaseFrom(const slang::ast::PatternCaseStatement& choice,
                       const Bits& value, size_t index) {
    if (index == choice.items.size()) {
      if (choice.defaultCase != nullptr) {
        run(*choice.defaultCase);
      }
      return;
    }
    const auto& item = choice.items[index];
    BoolExpr* match = matches(*item.pattern, value, choice.condition);
    if (item.filter != nullptr) {
      Reach narrowed(*this, andExpr(reach_, match));
      match = andExpr(match, truth(*item.filter));
    }
    choose(match, [&] { run(*item.stmt); },
           [&] { patternCaseFrom(choice, value, index + 1); });
  }

  // Whether no values of what `condition` reads make it 1: tried out, for up
  // to 12 bits. False when it reads more.
  static bool neverHolds(BoolExpr* condition) {
    const auto read = condition->getSupportVars();
    if (read.size() > 12) {
      return false;
    }
    // 64 assignments at a time: the first six bits run inside a word.
    static constexpr uint64_t kInWord[] = {
        0xaaaaaaaaaaaaaaaa, 0xcccccccccccccccc, 0xf0f0f0f0f0f0f0f0,
        0xff00ff00ff00ff00, 0xffff0000ffff0000, 0xffffffff00000000};
    const std::vector<size_t> vars(read.begin(), read.end());
    for (uint64_t word = 0; word < (uint64_t{1} << (vars.size() > 6 ? vars.size() - 6 : 0));
         ++word) {
      std::unordered_map<const BoolExpr*, uint64_t> known;
      for (size_t i = 0; i < vars.size(); ++i) {
        known[BoolExpr::Var(vars[i])] =
            i < 6 ? kInWord[i] : ((word >> (i - 6)) & 1) != 0 ? ~uint64_t{0} : 0;
      }
      known[constTrue()] = ~uint64_t{0};
      known[constFalse()] = 0;
      std::vector<const BoolExpr*> open{condition};
      while (!open.empty()) {
        const BoolExpr* node = open.back();
        if (known.count(node) != 0) {
          open.pop_back();
          continue;
        }
        const BoolExpr* one = node->getLeft();
        const BoolExpr* other = node->getOp() == Op::NOT ? one : node->getRight();
        const auto a = known.find(one);
        const auto b = known.find(other);
        if (a == known.end() || b == known.end()) {
          if (a == known.end()) {
            open.push_back(one);
          }
          if (b == known.end()) {
            open.push_back(other);
          }
          continue;
        }
        const uint64_t x = a->second;
        const uint64_t y = b->second;
        known[node] = node->getOp() == Op::NOT   ? ~x
                      : node->getOp() == Op::AND ? x & y
                      : node->getOp() == Op::OR  ? x | y
                                                 : x ^ y;
        open.pop_back();
      }
      if (known[condition] != 0) {
        return false;
      }
    }
    return true;
  }

  // Runs a loop turn by turn. `more` tells, before each turn, whether the
  // loop goes on; `turn` runs the body. While `more` depends on a signal, the
  // paths that leave keep their values and the loop goes on for the others:
  // the loop is unrolled until `more` is 0 for all of them (E. Clarke, D.
  // Kroening, F. Lerda, "A Tool for Checking ANSI-C Programs", TACAS 2004).
  void loop(const std::function<BoolExpr*(size_t)>& more,
            const std::function<void(size_t)>& turn) {
    Call* outer = calls_.back();
    Call values = outer->alone();
    Reach entered(*this, here());
    calls_.back() = &values;
    try {
      for (size_t turns = 0; !values.done(); ++turns) {
        BoolExpr* stays = more(turns);
        if (stays == constFalse()) {
          break;
        }
        // The bound of the loop is enough when no path can go on (the
        // unwinding assertion of that paper). It is looked at after 8, 16, 32
        // turns and so on.
        if (turns >= 8 && (turns & (turns - 1)) == 0) {
          BoolExpr* goesOn = andExpr(stays, notExpr(values.returned));
          for (const auto& left : values.away) {
            goesOn = andExpr(goesOn, notExpr(left.when));
          }
          if (neverHolds(goesOn)) {
            break;
          }
        }
        if (turns >= kMaxLoopTurns) {
          throw Unsupported{"a loop that is not known to end after " +
                            std::to_string(kMaxLoopTurns) + " turns"};
        }
        if (stays != constTrue()) {
          leave(values, notExpr(stays), false, values.alone());
        }
        turn(turns);
        rejoin(values, false);
      }
    } catch (...) {
      calls_.back() = outer;
      throw;
    }
    calls_.back() = outer;
    rejoin(values, true);
    outer->values = std::move(values.values);
    outer->result = std::move(values.result);
    outer->returned = values.returned;
    // The paths that a `disable` took to a block around the loop stay away.
    outer->left = values.left;
    for (auto& left : values.away) {
      leave(*outer, left.when, left.again, std::move(left.with), left.block);
    }
  }

  void run(const slang::ast::Statement& statement) {
    using slang::ast::StatementKind;
    Call& call = *calls_.back();
    if (call.done()) {
      return;
    }
    if (following_ && &statement == sought_) {
      // Reached here, with the values that the block has by now.
      arrivals_.push_back({here(), call.values});
    }
    switch (statement.kind) {
      case StatementKind::Empty:
        return;
      case StatementKind::List:
        for (const auto* item : statement.as<slang::ast::StatementList>().list) {
          run(*item);
        }
        return;
      case StatementKind::Block: {
        const auto& block = statement.as<slang::ast::BlockStatement>();
        if (block.blockKind != slang::ast::StatementBlockKind::Sequential) {
          throw Unsupported{"a fork"};  // LCOV_EXCL_LINE
        }
        if (block.blockSymbol == nullptr || block.blockSymbol->name.empty()) {
          return run(block.body);
        }
        // A `disable` of the block ends it: what follows the block runs next
        // (IEEE 1800-2017, 9.6.2).
        blocks_.push_back({calls_.size(), block.blockSymbol});
        try {
          run(block.body);
        } catch (...) {
          blocks_.pop_back();
          throw;
        }
        blocks_.pop_back();
        return rejoin(*calls_.back(), true, block.blockSymbol);
      }
      case StatementKind::Disable: {
        const auto* target =
            statement.as<slang::ast::DisableStatement>().target.getSymbolReference();
        const auto open =
            std::find_if(blocks_.begin(), blocks_.end(), [&](const auto& entry) {
              return entry.first == calls_.size() && entry.second == target;
            });
        // A `disable` of an assertion of the block takes the instances of it
        // that this run has put on the queue of the block off it, and so
        // the reports of a deferred one; those of the other assertions stay.
        // A `disable` of the outermost block of the procedure takes all of
        // them off (IEEE 1800-2017, 16.14.6.4 and 16.4.4).
        const auto cancel = [&] {
          BoolExpr* const stays = notExpr(here());
          for (auto& arrival : arrivals_) {
            arrival.when = andExpr(arrival.when, stays);
          }
        };
        const bool ofBlock =
            following_ && followed_ && calls_.size() == *followed_ + 1;
        if (target != nullptr && open == blocks_.end() && ofBlock &&
            target->kind == SymbolKind::StatementBlock &&
            target->getSyntax() != nullptr &&
            (slang::syntax::ConcurrentAssertionStatementSyntax::isKind(
                 target->getSyntax()->kind) ||
             slang::syntax::ImmediateAssertionStatementSyntax::isKind(
                 target->getSyntax()->kind))) {
          if (queued_ && sought_ != nullptr && sought_->syntax == target->getSyntax()) {
            cancel();
          }
          return;
        }
        if (target == nullptr || open == blocks_.end()) {
          throw Unsupported{"a `disable` of anything but a named block of the "
                            "function that the statement is in"};
        }
        if (ofBlock && queued_ && target == outermost_) {
          cancel();
        }
        leave(call, constTrue(), false, call.alone(), target);
        call.left = true;
        return;
      }
      case StatementKind::PatternCase: {
        const auto& choice = statement.as<slang::ast::PatternCaseStatement>();
        return patternCaseFrom(choice, compile(choice.expr), 0);
      }
      case StatementKind::ConcurrentAssertion:
      case StatementKind::ProceduralChecker:
        // It computes nothing: so does the statement of a checker instance,
        // in the block that holds it.
        return;
      case StatementKind::VariableDeclaration:
        return declare(statement.as<slang::ast::VariableDeclStatement>().symbol);
      case StatementKind::ExpressionStatement:
        return effect(statement.as<slang::ast::ExpressionStatement>().expr);
      case StatementKind::Conditional: {
        const auto& conditional = statement.as<slang::ast::ConditionalStatement>();
        return choose(predicate(conditional.conditions),
                      [&] { run(conditional.ifTrue); },
                      [&] {
                        if (conditional.ifFalse != nullptr) {
                          run(*conditional.ifFalse);
                        }
                      });
      }
      case StatementKind::Case: {
        const auto& choice = statement.as<slang::ast::CaseStatement>();
        return caseFrom(choice, compile(choice.expr), 0);
      }
      case StatementKind::ImmediateAssertion: {
        // An assertion inside a function is a branch on its condition: it
        // only chooses the action that runs. Without an action it computes
        // nothing.
        const auto& assertion =
            statement.as<slang::ast::ImmediateAssertionStatement>();
        // A condition that writes a variable is evaluated once.
        BoolExpr* held = nullptr;
        if (&assertion == sought_ && !following_) {
          BoolExpr* const reached = here();
          held = truth(assertion.cond);
          hits_.emplace_back(reached, held);
        }
        const auto none = [](const slang::ast::Statement* action) {
          return action == nullptr || action->kind == StatementKind::Empty;
        };
        if (none(assertion.ifTrue) && none(assertion.ifFalse) &&
            (held != nullptr || !writes(assertion.cond))) {
          return;
        }
        return choose(held != nullptr ? held : truth(assertion.cond),
                      [&] {
                        if (assertion.ifTrue != nullptr) {
                          run(*assertion.ifTrue);
                        }
                      },
                      [&] {
                        if (assertion.ifFalse != nullptr) {
                          run(*assertion.ifFalse);
                        }
                      });
      }
      case StatementKind::ForLoop: {
        const auto& loop = statement.as<slang::ast::ForLoopStatement>();
        for (const auto* variable : loop.loopVars) {
          declare(*variable);
        }
        for (const auto* initializer : loop.initializers) {
          effect(*initializer);
        }
        return this->loop(
            [&](size_t) {
              return loop.stopExpr != nullptr ? truth(*loop.stopExpr) : constTrue();
            },
            [&](size_t) {
              run(loop.body);
              // A `continue` goes to the steps; a `break` passes them.
              rejoin(*calls_.back(), false);
              for (const auto* step : loop.steps) {
                if (!calls_.back()->done()) {
                  effect(*step);
                }
              }
            });
      }
      case StatementKind::WhileLoop: {
        const auto& loop = statement.as<slang::ast::WhileLoopStatement>();
        return this->loop([&](size_t) { return truth(loop.cond); },
                          [&](size_t) { run(loop.body); });
      }
      case StatementKind::DoWhileLoop: {
        // The condition is read after each turn.
        const auto& loop = statement.as<slang::ast::DoWhileLoopStatement>();
        return this->loop(
            [&](size_t turns) {
              return turns == 0 ? constTrue() : truth(loop.cond);
            },
            [&](size_t) { run(loop.body); });
      }
      case StatementKind::ForeverLoop:
        return this->loop(
            [](size_t) { return constTrue(); },
            [&](size_t) {
              run(statement.as<slang::ast::ForeverLoopStatement>().body);
            });
      case StatementKind::RepeatLoop: {
        // The count is read once. A count that is not positive runs nothing
        // (IEEE 1800-2017, 12.7.2).
        const auto& loop = statement.as<slang::ast::RepeatLoopStatement>();
        // A count with an unknown bit is taken as zero.
        const Bits given = compile(loop.count);
        const Bits count = valuesOf(given);
        BoolExpr* known = notExpr(anyUnknown(given));
        const bool isSigned = loop.count.type->isSigned();
        return this->loop(
            [&](size_t turns) {
              // turns < count.
              Bits done(count.size(), constFalse());
              for (size_t i = 0; i < count.size() && i < 63; ++i) {
                done[i] = ((turns >> i) & 1) != 0 ? constTrue() : constFalse();
              }
              const size_t bits = count.size() - (isSigned ? 1 : 0);
              return bits < 63 && (turns >> bits) != 0
                         ? constFalse()
                         : andExpr(known, lessThan(done, count, isSigned));
            },
            [&](size_t) { run(loop.body); });
      }
      case StatementKind::ForeachLoop: {
        // One turn for each element, each dimension from its left bound to
        // its right one and the last dimension fastest (IEEE 1800-2017,
        // 12.7.3).
        const auto& loop = statement.as<slang::ast::ForeachLoopStatement>();
        size_t total = 1;
        for (const auto& dimension : loop.loopDims) {
          if (dimension.loopVar == nullptr) {
            continue;
          }
          if (!dimension.range) {
            throw Unsupported{"a function statement that is not supported yet"};  // LCOV_EXCL_LINE
          }
          total = std::min(total * dimension.range->width(), kMaxLoopTurns + 1);
        }
        return this->loop(
            [&](size_t turns) { return turns < total ? constTrue() : constFalse(); },
            [&](size_t turns) {
              for (auto it = loop.loopDims.rbegin(); it != loop.loopDims.rend(); ++it) {
                if (it->loopVar == nullptr) {
                  continue;
                }
                const auto offset = static_cast<int32_t>(turns % it->range->width());
                turns /= it->range->width();
                const int32_t index = it->range->left <= it->range->right
                                          ? it->range->left + offset
                                          : it->range->left - offset;
                const size_t width = variableWidth(*it->loopVar);
                calls_.back()->values[it->loopVar] = fromConstant(
                    slang::SVInt(static_cast<slang::bitwidth_t>(width),
                                 static_cast<uint64_t>(static_cast<int64_t>(index)),
                                 true),
                    width);
              }
              run(loop.body);
            });
      }
      case StatementKind::Break:
      case StatementKind::Continue:
        leave(call, constTrue(), statement.kind == StatementKind::Continue,
              call.alone());
        call.left = true;
        return;
      case StatementKind::Return: {
        const auto* value = statement.as<slang::ast::ReturnStatement>().expr;
        if (value == nullptr && call.handedBack.empty()) {
          // The end of a function without a value.
          call.returned = constTrue();
          return;
        }
        // The paths that returned earlier keep what they returned.
        Bits bits = value != nullptr ? compile(*value) : Bits();
        if (!call.handedBack.empty()) {
          // With what the output arguments hold where this path returns.
          bits = resize(std::move(bits), call.valueWidth,
                        value != nullptr && value->type->isSigned());
          for (const auto* argument : call.handedBack) {
            for (Bit bit : call.values[argument]) {
              bits.push_back(bit.value != nullptr ? bit : unset(*argument));
              if (bits.back().value == nullptr) {
                throw Unsupported{"a return before the argument `" +
                                  std::string(argument->name) + "` has a value"};
              }
            }
          }
        }
        for (size_t i = 0; i < bits.size() && i < call.result.size(); ++i) {
          bits[i] = muxOf(call.returned, call.result[i], bits[i]);
        }
        call.result = std::move(bits);
        call.returned = constTrue();
        return;
      }
      default:
        throw Unsupported{"a function statement that is not supported yet"};
    }
  }

  // Whether evaluating the expression changes a variable, as `i++` does, or a
  // call of a function that writes a variable outside it.
  static bool writes(const Expression& expr) {
    bool found = false;
    std::unordered_set<const slang::ast::Symbol*> called;
    const auto written = [&](const Expression& target) {
      const auto* symbol = target.getSymbolReference();
      const auto* scope = symbol != nullptr ? symbol->getParentScope() : nullptr;
      while (scope != nullptr && scope->asSymbol().kind != SymbolKind::Subroutine) {
        scope = scope->asSymbol().getParentScope();
      }
      found = found || called.empty() || scope == nullptr;
    };
    expr.visit(slang::ast::makeVisitor(
        [&](auto& self, const slang::ast::AssignmentExpression& assignment) {
          written(assignment.left());
          self.visitDefault(assignment);
        },
        [&](auto& self, const slang::ast::UnaryExpression& unary) {
          if (slang::ast::OpInfo::isLValue(unary.op)) {
            written(unary.operand());
          }
          self.visitDefault(unary);
        },
        [&](auto& self, const slang::ast::CallExpression& call) {
          self.visitDefault(call);
          if (!call.isSystemCall() &&
              called.insert(std::get<0>(call.subroutine)).second) {
            std::get<0>(call.subroutine)->getBody().visit(self);
          } else if (call.isSystemCall() && call.getSubroutineName() == "$cast" &&
                     !call.arguments().empty() &&
                     call.arguments()[0]->kind != ExpressionKind::Assignment) {
            written(*call.arguments()[0]);  // LCOV_EXCL_LINE
          }
        }));
    return found;
  }

  // `$cast(e, x)` on a variable of an enumerated type, in a function or in a
  // block that is run statement by statement: the cast is legal when the
  // value is the one of a name of the type. The variable is written then,
  // and left as it is otherwise, also when the call is a statement (IEEE
  // 1800-2017, 6.24.2). Returns whether the cast is legal.
  BoolExpr* dynamicCast(const slang::ast::CallExpression& call) {
    const auto arguments = call.arguments();
    const auto* type = arguments.size() == 2
                           ? &arguments[0]->type->getCanonicalType()
                           : nullptr;
    if (calls_.empty() || type == nullptr || type->kind != SymbolKind::EnumType ||
        !arguments[1]->type->isIntegral()) {
      throw Unsupported{"`$cast` on something else than a variable of an "
                        "enumerated type and an integral value, in a function "
                        "or a block that is run statement by statement"};
    }
    const Bits given = compile(*arguments[1]);
    const size_t own = widthOfType(*type);
    const size_t wide = std::max(own, given.size());
    const Bits value = resize(given, wide, arguments[1]->type->isSigned());
    BoolExpr* legal = constFalse();
    for (const auto& member : type->as<slang::ast::EnumType>().values()) {
      legal = orExpr(legal,
                     sameBits(value, resize(fromConstant(member.getValue().integer(), own),
                                            wide, type->isSigned())));
    }
    // The frontend writes an argument that is written to as an assignment
    // to it.
    const Expression* target = arguments[0];
    if (target->kind == ExpressionKind::Assignment) {
      target = &target->as<slang::ast::AssignmentExpression>().left();
    }
    std::vector<Write> writes;
    writesTo(*target, resize(value, own, false), writes);
    for (auto& write : writes) {
      for (auto& place : write.places) {
        place.when = andExpr(place.when, legal);
      }
    }
    store(writes);
    return legal;
  }

  void declare(const slang::ast::ValueSymbol& variable) {
    if (following_ && calls_.size() == *followed_ + 1 && !isAutomatic(variable)) {
      // A static variable of a block is one of the design: it keeps its value
      // from one run of the block to the next, and is given its start value
      // before any of them (IEEE 1800-2017, 6.21).
      return;
    }
    const size_t width = variableWidth(variable);
    const auto* initializer = variable.getInitializer();
    // A static variable takes its start value once, not at each call.
    if (initializer != nullptr && variable.kind == SymbolKind::Variable &&
        variable.as<slang::ast::VariableSymbol>().lifetime ==
            slang::ast::VariableLifetime::Static) {
      throw Unsupported{"a static function variable with a start value"};
    }
    calls_.back()->values[&variable] =
        initializer != nullptr
            ? heldBy(variable.getType(), resize(compile(*initializer), width,
                                                initializer->type->isSigned()))
            : unsetOf(variable);
  }

  // An expression used as a statement: an assignment, a step of a variable,
  // a call of a function, or a system task, which prints or stops a
  // simulation and computes nothing.
  void effect(const Expression& expr) {
    if (expr.kind == ExpressionKind::Conversion) {
      return effect(expr.as<slang::ast::ConversionExpression>().operand());
    }
    if (expr.kind == ExpressionKind::Call) {
      // A function can write its own variables only, or those of the block
      // that calls it, so a call for its effect leaves another caller as it is.
      const auto& call = expr.as<slang::ast::CallExpression>();
      if (!call.isSystemCall()) {
        callFunction(call, std::nullopt);
      } else if (call.getSubroutineName() == "$cast") {
        dynamicCast(call);
      } else if (call.hasOutputArgs() || !call.type->isVoid()) {
        // $sscanf or std::randomize write a variable of the caller.
        throw Unsupported{"a system call that can write its arguments"};
      } else if (call.getSubroutineName() == "reverse") {
        // The elements of the array in the other order (IEEE 1800-2017,
        // 7.12.2).
        const Expression& array = *call.arguments()[0];
        const size_t width = widthOfType(*array.type->getArrayElementType());
        store(array, inBlocks(compile(array), width, width));
      } else if (!call.getSubroutineName().starts_with('$')) {
        // A method that writes the value it is called on.
        throw Unsupported{"the method `" + std::string(call.getSubroutineName()) + "`"};
      }
      return;
    }
    if (expr.kind == ExpressionKind::Assignment) {
      const auto& assignment = expr.as<slang::ast::AssignmentExpression>();
      if (following_ && assignment.isNonBlocking() &&
          (assignment.timingControl == nullptr ||
           assignment.timingControl->kind == slang::ast::TimingControlKind::Delay)) {
        // It takes effect after the block has run (IEEE 1800-2017, 10.4.2):
        // nothing that the block reads changes. So it is with a delay in it:
        // its right side is read before the delay, and the block goes on
        // (9.4.5).
        if (writes(assignment.right()) || writes(assignment.left())) {
          throw Unsupported{"a nonblocking assignment that also writes another "
                            "variable, by a call or an increment in it"};
        }
        return;
      }
      if (assignment.isNonBlocking() || assignment.timingControl != nullptr) {
        throw Unsupported{"a function statement that is not supported yet"};
      }
      if (assignment.left().kind == ExpressionKind::Streaming) {
        return unpack(assignment.left().as<slang::ast::StreamingConcatenationExpression>(),
                      assignment.right());
      }
      const Expression* outer = target_;
      target_ = &assignment.left();
      Bits value;
      try {
        value = compile(assignment.right());
      } catch (...) {
        target_ = outer;
        throw;
      }
      target_ = outer;
      return store(assignment.left(),
                   resize(std::move(value), widthOfType(*assignment.left().type),
                          assignment.right().type->isSigned()));
    }
    if (expr.kind == ExpressionKind::UnaryOp) {
      const auto& step = expr.as<slang::ast::UnaryExpression>();
      const bool up = step.op == UnaryOperator::Preincrement ||
                      step.op == UnaryOperator::Postincrement;
      if (up || step.op == UnaryOperator::Predecrement ||
          step.op == UnaryOperator::Postdecrement) {
        const Bits given = compile(step.operand());
        const Bits old = valuesOf(given);
        Bits one(old.size(), constFalse());
        one[0] = constTrue();
        return store(step.operand(),
                     unknownWhere(up ? addBits(old, one, constFalse())
                                     : addBits(old, invert(one), constTrue()),
                                  anyUnknown(given)));
      }
    }
    throw Unsupported{"a function statement that is not supported yet"};
  }

  // One place where a write may land: the condition to land there, the
  // offset of its lowest bit in the variable, and the bits of the variable
  // that the selects around it leave to it.
  struct Place {
    BoolExpr* when;
    int64_t offset;
    int64_t low;
    int64_t high;
  };

  // The call that has the variable `symbol`: the one being run, or the block
  // that runs it as a statement.
  Call& holderOf(const slang::ast::Symbol& symbol) {
    Call& call = *calls_.back();
    return call.ofBlock && call.values.count(&symbol) == 0 ? *calls_[*followed_] : call;
  }

  // The variable of the function that `target` writes, and where in it. A
  // select by a signal gives one place for each value that the signal can
  // take. A place outside the vector or the array is left out, so that the
  // write has no effect there (IEEE 1800-2017, 7.4.6 and 11.5.1). A place is
  // written when the signal equals its number, the address comparison of M.
  // Ganai, A. Gupta and P. Ashar, "Verification of Embedded Memory Systems
  // using Efficient Memory Modeling" (DATE 2005, section 2.3).
  const slang::ast::Symbol& places(const Expression& target,
                                   std::vector<Place>& result) {
    const auto width = static_cast<int64_t>(widthOfType(*target.type));
    std::vector<Place> around;
    const auto add = [&](const Place& place, BoolExpr* when, int64_t offset) {
      offset += place.offset;
      const int64_t low = std::max(place.low, offset);
      const int64_t high = std::min(place.high, offset + width);
      if (when != constFalse() && low < high) {
        result.push_back({andExpr(place.when, when), offset, low, high});
      }
    };
    if (slang::ast::ValueExpressionBase::isKind(target.kind)) {
      const auto& symbol = target.as<slang::ast::ValueExpressionBase>().symbol;
      const auto& values = holderOf(symbol).values;
      if (const auto variable = values.find(&symbol);
          variable != values.end() &&
          variable->second.size() == static_cast<size_t>(width)) {
        // Only the variables of a call have a copy for each branch in it.
        result.push_back({&values == &calls_.back()->values ? constTrue() : here(),
                          0, 0, width});
        return symbol;
      }
    } else if (target.kind == ExpressionKind::ElementSelect) {
      const auto& select = target.as<slang::ast::ElementSelectExpression>();
      const auto& type = *select.value().type;
      if (isFixedArray(type)) {
        const auto& symbol = places(select.value(), around);
        const auto range = type.getFixedRange();
        const auto index = fixedInt(select.selector());
        const Bits given = index ? Bits() : compile(select.selector());
        // An index with an unknown bit writes nothing.
        const Bits selector = valuesOf(given);
        BoolExpr* known = notExpr(anyUnknown(given));
        const bool isSigned = select.selector().type->isSigned();
        for (const auto& place : around) {
          for (int64_t value = range.lower(); value <= range.upper(); ++value) {
            if (index ? value == *index : true) {
              add(place,
                  index ? constTrue()
                        : andExpr(known, equalsConstant(selector, value, isSigned)),
                  static_cast<int64_t>(*elementOffset(range, value)) * width);
            }
          }
        }
        return symbol;
      }
    } else if (target.kind == ExpressionKind::RangeSelect) {
      const auto& select = target.as<slang::ast::RangeSelectExpression>();
      const auto& type = *select.value().type;
      const auto kind = select.getSelectionKind();
      const auto first = fixedInt(select.left());
      const auto second = fixedInt(select.right());
      // Only the base of an indexed select may vary.
      if (isFixedArray(type) && second &&
          (first || kind != slang::ast::RangeSelectionKind::Simple)) {
        const auto& symbol = places(select.value(), around);
        const auto range = type.getFixedRange();
        const auto elementWidth =
            static_cast<int64_t>(widthOfType(type) / range.width());
        const int64_t span = width / elementWidth;
        const Bits given = first ? Bits() : compile(select.left());
        const Bits base = valuesOf(given);
        BoolExpr* known = notExpr(anyUnknown(given));
        const bool isSigned = select.left().type->isSigned();
        for (const auto& place : around) {
          for (int64_t start = first ? *first : range.lower() - span + 1;
               start <= (first ? *first : range.upper() + span - 1); ++start) {
            add(place,
                first ? constTrue()
                      : andExpr(known, equalsConstant(base, start, isSigned)),
                partOffset(range, kind, start, *second) * elementWidth);
          }
        }
        return symbol;
      }
    } else if (target.kind == ExpressionKind::MemberAccess) {
      const auto& access = target.as<slang::ast::MemberAccessExpression>();
      if (access.member.kind == SymbolKind::Field) {
        const auto& symbol = places(access.value(), around);
        const auto offset = static_cast<int64_t>(
            memberOffset(access.member.as<slang::ast::FieldSymbol>(), *access.value().type));
        for (const auto& place : around) {
          add(place, constTrue(), offset);
        }
        return symbol;
      }
    }
    throw Unsupported{"a function that writes outside its own variables"};
  }

  // A value and the places of a variable where it is written.
  struct Write {
    const slang::ast::Symbol* symbol;
    std::vector<Place> places;
    Bits value;
  };

  // The writes that give `given` to `target`: to each operand of a
  // concatenation and each element of an assignment pattern the bits that it
  // has there (IEEE 1800-2017, 10.9 and 11.4.12).
  void writesTo(const Expression& target, const Bits& given, std::vector<Write>& writes) {
    std::span<const Expression* const> parts;
    if (target.kind == ExpressionKind::Concatenation) {
      parts = target.as<slang::ast::ConcatenationExpression>().operands();
    } else if (target.kind == ExpressionKind::SimpleAssignmentPattern) {
      parts = target.as<slang::ast::SimpleAssignmentPatternExpression>().elements();
    } else {
      Write write{nullptr, {}, heldBy(*target.type, given)};
      write.symbol = &places(target, write.places);
      writes.push_back(std::move(write));
      return;
    }
    size_t high = given.size();
    for (const auto* part : parts) {
      // The frontend writes an element of a pattern as an assignment from a
      // value of the type of that element, which has no operand of its own.
      const Expression* source = part;
      if (part->kind == ExpressionKind::Assignment) {
        const auto& element = part->as<slang::ast::AssignmentExpression>();
        part = &element.left();
        source = &element.right();
        while (source->kind == ExpressionKind::Conversion) {
          source = &source->as<slang::ast::ConversionExpression>().operand();
        }
      }
      const size_t width = widthOfType(*source->type);
      if (width > high) {
        throw Unsupported{"an assignment of unresolved width"};  // LCOV_EXCL_LINE
      }
      high -= width;
      writesTo(*part,
               resize(Bits(given.begin() + high, given.begin() + high + width),
                      widthOfType(*part->type), source->type->isSigned()),
               writes);
    }
  }

  // Writes variables of the function: all of them, or parts.
  void store(const Expression& target, const Bits& given) {
    std::vector<Write> writes;
    writesTo(target, given, writes);
    store(writes);
  }

  void store(const std::vector<Write>& writes) {
    for (const auto& write : writes) {
      Bits& bits = holderOf(*write.symbol).values[write.symbol];
      for (const auto& place : write.places) {
        // An operand that is not evaluated writes nothing.
        BoolExpr* const when = andExpr(place.when, evaluated_);
        for (int64_t position = place.low; position < place.high; ++position) {
          bits[position] = choice(when, write.value[position - place.offset],
                                  bits[position], *write.symbol);
        }
      }
    }
  }

  // An assignment to a streaming concatenation (IEEE 1800-2017, 11.4.14.3),
  // the reverse of making a stream: the blocks are put back in their order,
  // the one that can be shorter being on the right here, and the bits go from
  // the left to the operands in their order.
  void unpack(const slang::ast::StreamingConcatenationExpression& target,
              const Expression& source) {
    const Bits bits = source.kind == ExpressionKind::Streaming
                          ? streamOf(source.as<slang::ast::StreamingConcatenationExpression>())
                          : compile(source);
    if (source.kind != ExpressionKind::Streaming && hasString(*source.type)) {
      throw Unsupported{"an assignment of a string to a stream"};
    }
    std::vector<Write> writes;
    unpack(target, bits, writes);
    store(writes);
  }

  void unpack(const slang::ast::StreamingConcatenationExpression& target, Bits bits,
              std::vector<Write>& writes) {
    const size_t width = target.getBitstreamWidth();
    if (bits.size() < width) {
      throw Unsupported{"an assignment to a stream of another size"};  // LCOV_EXCL_LINE
    }
    const size_t slice = target.getSliceSize();
    const size_t rest = slice != 0 ? width % slice : 0;
    bits = inBlocks(Bits(bits.end() - width, bits.end()), slice, rest != 0 ? rest : slice);
    for (const auto& item : target.streams()) {
      const Expression& operand =
          item.withExpr != nullptr ? *item.withExpr : *item.operand;
      const auto* inner = operand.kind == ExpressionKind::Streaming
                              ? &operand.as<slang::ast::StreamingConcatenationExpression>()
                              : nullptr;
      const size_t part =
          inner != nullptr ? inner->getBitstreamWidth() : widthOfType(*operand.type);
      if (part > bits.size()) {
        throw Unsupported{"an assignment to a stream of another size"};  // LCOV_EXCL_LINE
      }
      Bits given(bits.end() - part, bits.end());
      if (inner != nullptr) {
        unpack(*inner, std::move(given), writes);
      } else {
        writesTo(operand, given, writes);
      }
      bits.resize(bits.size() - part);
    }
  }

 public:
  // Follows a block from its first statement, as a function call is run,
  // and gives the times that it reaches `statement`: one for each turn of a
  // loop around it. An immediate assertion, and the conditions of a
  // procedural concurrent one, read the values that the block has as it runs,
  // not the sampled ones (IEEE 1800-2017, 16.3 and 16.14.6.1). The paths
  // through the block are its statements in order, with each loop unrolled
  // (E. Clarke, D. Kroening, F. Lerda, "A Tool for Checking ANSI-C Programs",
  // TACAS 2004). A variable in `assigned`, which the block assigns with a
  // blocking assignment, begins with the value that the tick samples and then
  // has what the block gave it. A block without a clock, not `clocked`, runs
  // at a time that no step shows: such a variable then begins without a
  // value.
  std::vector<Arrival> arrivals(
      const slang::ast::Statement& body, const slang::ast::Statement& statement,
      const std::unordered_set<const slang::ast::Symbol*>& assigned,
      const std::vector<std::pair<const slang::ast::Symbol*, int64_t>>& turn,
      const std::string& what, bool clocked) {
    Call block;
    for (const auto* variable : assigned) {
      if (!clocked) {
        if (slang::ast::ValueSymbol::isKind(variable->kind)) {
          block.values[variable] =
              Bits(variableWidth(variable->as<slang::ast::ValueSymbol>()), nullptr);
        }
        continue;
      }
      std::string name = variable->getHierarchicalPath();
      if (name.starts_with(bodyPrefix_)) {
        name.erase(0, bodyPrefix_.size());
      }
      // A variable without a net is one that the block declares as it runs.
      if (const auto found = signals_.find(name); found != signals_.end()) {
        block.values[variable] = found->second;
      }
    }
    sought_ = &statement;
    following_ = true;
    followed_ = calls_.size();
    arrivals_.clear();
    calls_.push_back(&block);
    // What the block puts on a queue when it gets to the statement: an
    // instance of a concurrent assertion, the report of a deferred one.
    queued_ = statement.kind == slang::ast::StatementKind::ConcurrentAssertion ||
              (statement.kind == slang::ast::StatementKind::ImmediateAssertion &&
               statement.as<slang::ast::ImmediateAssertionStatement>().isDeferred);
    const slang::ast::Statement& whole =
        body.kind == slang::ast::StatementKind::Timed
            ? body.as<slang::ast::TimedStatement>().stmt
            : body;
    outermost_ = whole.kind == slang::ast::StatementKind::Block
                     ? whole.as<slang::ast::BlockStatement>().blockSymbol
                     : nullptr;
    const auto leave = [&] {
      calls_.pop_back();
      sought_ = nullptr;
      following_ = false;
      followed_.reset();
    };
    try {
      // The event control that the block begins with is its clock.
      run(body.kind == slang::ast::StatementKind::Timed
              ? body.as<slang::ast::TimedStatement>().stmt
              : body);
    } catch (const Unsupported& unsupported) {
      leave();
      throw Unsupported{what + " in a block that cannot be followed to it: " +
                        unsupported.reason};
    }
    leave();
    // Of the turns of the loops around the statement, the one that the
    // frontend names by the values of its loop variables.
    std::vector<Arrival> reached;
    for (auto& arrival : arrivals_) {
      for (const auto& [variable, value] : turn) {
        const auto found = arrival.values.find(variable);
        arrival.when =
            found == arrival.values.end()
                ? constFalse()  // LCOV_EXCL_LINE
                : andExpr(arrival.when, equalsConstant(found->second, value, true));
      }
      if (arrival.when != constFalse()) {
        reached.push_back(std::move(arrival));
      }
    }
    arrivals_.clear();
    return reached;
  }

  // Compiles what `run` compiles with `values` of the block where it
  // reaches the statement.
  template <typename Run>
  void at(const std::unordered_map<const slang::ast::Symbol*, Bits>& values,
          const Run& run) {
    if (values.empty()) {
      return run();
    }
    Call block;
    block.values = values;
    const auto outer = followed_;
    followed_ = calls_.size();
    calls_.push_back(&block);
    try {
      run();
    } catch (...) {
      calls_.pop_back();
      followed_ = outer;
      throw;
    }
    calls_.pop_back();
    followed_ = outer;
  }

  // The local variables of a sequence or property (IEEE 1800-2017, 16.10)
  // are read and written as the variables of a function call are: `run`
  // compiles with `values` as the ones in reach, and what it wrote is left
  // in `values`.
  using Values = std::unordered_map<const slang::ast::Symbol*, Bits>;
  template <typename Run>
  void withLocals(Values& values, const Run& run) {
    Call locals;
    locals.values = std::move(values);
    calls_.push_back(&locals);
    try {
      run();
    } catch (...) {
      calls_.pop_back();
      throw;
    }
    calls_.pop_back();
    values = std::move(locals.values);
  }

  // An assignment or a step of a variable that comes with a match of a
  // sequence.
  void matchItem(const Expression& item) { effect(item); }

  // The end points of a named sequence, on its clock. `ways` gets the
  // instance, its body without that clock, and what gives the detector of
  // a sequence written with `transcriber`. `crossing` is for `matched`,
  // which reads the end point from another clock.
  using Detect = std::function<BoolExpr*(const std::string&)>;
  using Ways = std::function<void(const slang::ast::AssertionInstanceExpression&,
                                  const AssertionExpr&, const Detect&)>;
  void endpoints(const Expression& sequence, Transcriber& transcriber, const Ways& ways,
                 bool crossing = false);

  // What a variable holds once it is given `value`.
  Bits valueFor(const slang::ast::ValueSymbol& variable, const Expression& value) {
    return heldBy(variable.getType(),
                  resize(compile(value), variableWidth(variable),
                         value.type->isSigned()));
  }

  // The value that `bits` had `ticks` ticks of the property clock earlier,
  // on the registers of `$past`. A constant needs none.
  Bits earlier(Bits bits, size_t ticks) {
    const auto back = [&](BoolExpr* part) {
      for (size_t tick = 0;
           tick < ticks && part != constTrue() && part != constFalse(); ++tick) {
        part = previous(part);
      }
      return part;
    };
    for (auto& bit : bits) {
      bit = bit.unknown != nullptr ? Bit(back(bit.value), back(bit.unknown))
                                   : Bit(back(bit.value));
    }
    return bits;
  }

  // Notes the ticks of a clocking event of the property. Once a value of the
  // next tick of the global clock is read, each of them is to be a tick of
  // the global clock.
  BoolExpr* met(BoolExpr* ticks) {
    ticksMet_.push_back(ticks);
    if (globalTicks_ != nullptr && !ticksWithin(ticks, globalTicks_)) {
      throw Unsupported{outsideGlobal_};
    }
    return ticks;
  }

  // Whether every step where `ticks` is 1 is one where `global` is 1, as far
  // as the forms of the two show.
  static bool ticksWithin(BoolExpr* ticks, BoolExpr* global) {
    if (ticks == global || global == constTrue() || ticks == constFalse()) {
      return true;
    }
    if (ticks->getOp() == Op::OR) {
      return ticksWithin(ticks->getLeft(), global) &&
             ticksWithin(ticks->getRight(), global);
    }
    if (global->getOp() == Op::AND) {
      return ticksWithin(ticks, global->getLeft()) &&
             ticksWithin(ticks, global->getRight());
    }
    return (global->getOp() == Op::OR &&
            (ticksWithin(ticks, global->getLeft()) ||
             ticksWithin(ticks, global->getRight()))) ||
           (ticks->getOp() == Op::AND &&
            (ticksWithin(ticks->getLeft(), global) ||
             ticksWithin(ticks->getRight(), global)));
  }

  // Whether two clocking events are the same edge of the same signal, with no
  // condition.
  bool sameEvent(const slang::ast::TimingControl& one,
                 const slang::ast::TimingControl& other) {
    const auto& a = resolved(one);
    const auto& b = resolved(other);
    if (a.kind != slang::ast::TimingControlKind::SignalEvent ||
        b.kind != slang::ast::TimingControlKind::SignalEvent) {
      return false;
    }
    const auto& first = a.as<slang::ast::SignalEventControl>();
    const auto& second = b.as<slang::ast::SignalEventControl>();
    return first.edge == second.edge && first.iffCondition == nullptr &&
           second.iffCondition == nullptr &&
           notSampled([&] {
             return compile(first.expr) == compile(second.expr);
           });
  }

  // The value that `bit` has in the next step of the model.
  BoolExpr* nextStep(BoolExpr* bit) {
    if (bit == constTrue() || bit == constFalse()) {
      return bit;
    }
    std::string problem;
    BoolExpr* later =
        future_ ? future_(bit, constTrue(), true, problem) : nullptr;
    if (later == nullptr) {
      throw Unsupported{problem.empty() ? "a value of the next step, which "
                                          "this model does not give"
                                        : problem};
    }
    return later;
  }

  // The bits of the value of `expr` that are not what they were in the step
  // before: 1 when any of them is not.
  BoolExpr* changed(const Expression& expr) {
    BoolExpr* any = constFalse();
    for (const auto& bit : compile(expr)) {
      if (bit.unknown != nullptr) {
        throw Unsupported{"a signal list with a value that can be unknown"};
      }
      BoolExpr* before = previousAt(bit.value, constTrue());
      any = orExpr(any, orExpr(andExpr(bit.value, notExpr(before)),
                               andExpr(notExpr(bit.value), before)));
    }
    return any;
  }

  // `edgeOnly` is for a sequence that is followed on a clock of its own:
  // every step of a model of one clock is a tick of that edge, whatever
  // condition the clock of the property has.
  bool isPropertyClock(const slang::ast::TimingControl& given, bool edgeOnly = false) {
    return event_ != nullptr &&
           (edgeOnly || event_->iffCondition == nullptr) &&
           onEdgeOf(given, event_);
  }
  // Whether the clocking event is the one in force, with its condition: the
  // same edge of the same signal under the same `iff`. The two events are
  // identical, so what they clock is a singly clocked sequence (IEEE
  // 1800-2017, 16.13.1; the example of 16.16.1 tells identical events from
  // events of the same value).
  bool isClockInForce(const slang::ast::TimingControl& given) {
    const auto& clocking = resolved(given);
    if (event_ == nullptr || event_->iffCondition == nullptr ||
        clocking.kind != slang::ast::TimingControlKind::SignalEvent) {
      return false;
    }
    const auto& event = clocking.as<slang::ast::SignalEventControl>();
    return event.edge == event_->edge && event.iffCondition != nullptr &&
           notSampled([&] {
             return compile(event.expr) == compile(event_->expr) &&
                    compile(*event.iffCondition) ==
                        compile(*event_->iffCondition);
           });
  }
  // Whether the clocking event is each edge of the signal that `clock` is on,
  // or with `some` the ones of them that its condition lets through.
  bool onEdgeOf(const slang::ast::TimingControl& given,
                const slang::ast::SignalEventControl* clock, bool some = false) {
    const auto& clocking = resolved(given);
    if (clock == nullptr ||
        clocking.kind != slang::ast::TimingControlKind::SignalEvent) {
      return false;
    }
    const auto& event = clocking.as<slang::ast::SignalEventControl>();
    return event.edge == clock->edge && (some || event.iffCondition == nullptr) &&
           notSampled([&] {
             return compile(event.expr) == compile(clock->expr);
           });
  }
 private:


  slang::ast::ASTContext astContext_;
  std::string bodyPrefix_;
  std::unordered_map<std::string, Bits> signals_;
  const naja::NL::SNLSVLiveASTLink& link_;
  // The function calls being run, innermost last, and the left side of the
  // compound assignment being run.
  std::vector<Call*> calls_;
  const Expression* target_ = nullptr;
  // The expression that the statement being run evaluates, and how deep in
  // it the one being compiled is.
  const Expression* whole_ = nullptr;
  size_t depth_ = 0;
  // The assertion of a function that is looked for, where the calls reach
  // it, and the condition to be where the compiler is.
  const slang::ast::Statement* sought_ = nullptr;
  // Whether getting to it puts something on a queue of the block, and the
  // outermost block of the procedure being followed.
  bool queued_ = false;
  const slang::ast::Symbol* outermost_ = nullptr;
  // A call has run the function that holds the assertion looked for. The
  // calls of it that a constant has left out, and whether these are all the
  // calls of the statement.
  bool ranItsFunction_ = false;
  std::set<const slang::ast::CallExpression*> leftOut_;
  bool leftOutItsFunction_ = false;
  std::vector<std::pair<BoolExpr*, BoolExpr*>> hits_;
  // While a block is followed to one of its statements: where its values
  // are among the calls being run, and the times it has reached the
  // statement.
  std::optional<size_t> followed_;
  bool following_ = false;
  std::vector<Arrival> arrivals_;
  BoolExpr* reach_ = constTrue();
  BoolExpr* evaluated_ = constTrue();
  // The branches taken to the statement being run, in every call, and the
  // conditions that were tried for a side that is never taken.
  BoolExpr* path_ = constTrue();
  mutable std::unordered_map<BoolExpr*, bool> neverTaken_;
  std::unordered_map<const slang::ast::Symbol*, Bits> fixed_;
  const std::function<BoolExpr*(BoolExpr*, BoolExpr*)>& previous_;
  // The value that each name of a pattern was given by the last match.
  std::unordered_map<const slang::ast::Symbol*, Bits> patternValues_;
  // The place in its array of the element that an iterator names.
  std::unordered_map<const slang::ast::Symbol*, int64_t> iteratorIndex_;
  // Expressions that are read with another value than their own.
  std::unordered_map<const Expression*, Bits> standIns_;
  // The named blocks being run, each with the depth of its function call.
  std::vector<std::pair<size_t, const slang::ast::Symbol*>> blocks_;
  bool procedural_ = false;
  bool static_ = false;
  // Set for an immediate assertion, with the reason why its block gives no
  // clock to a sampled value function, if it gives none.
  bool immediate_ = false;
  std::string noSamples_;
  // Set while the argument of such a function is compiled, with what gives
  // the past value of a bit of a signal in it.
  bool sampling_ = false;
  std::function<BoolExpr*(BoolExpr*)> past_;
  // Set while such an argument is read at the ticks of another clock than that
  // of the property, and while the value that a `const'` cast keeps is
  // compiled.
  bool elsewhere_ = false;
  bool keeping_ = false;
  // The signal of the event that woke the block, and its value after it.
  const slang::ast::Symbol* afterEdge_ = nullptr;
  BoolExpr* afterEdgeValue_ = nullptr;
  // The variable that stands for each `const'` cast of a concurrent
  // assertion of a block.
  std::deque<slang::ast::LocalAssertionVarSymbol> keptVariables_;
  std::unordered_map<const Expression*, const slang::ast::Symbol*> kept_;
  std::unordered_set<const slang::ast::Symbol*> keptAutomatic_;
  // The clocking event that each `$inferred_clock` stands for.
  std::unordered_map<const Expression*, const slang::ast::TimingControl*>
      inferred_;
  // The clock of the procedure that holds the checker instance of the
  // assertion, or null.
  const slang::ast::TimingControl* holderClock_ = nullptr;
  const std::function<BoolExpr*(const std::string&, const std::vector<BoolExpr*>&,
                                std::string&)>& endpoint_;
  const std::function<BoolExpr*(BoolExpr*, bool&, std::string&)>& tick_;
  const std::function<BoolExpr*(BoolExpr*, BoolExpr*)>& align_;
  const std::function<BoolExpr*(BoolExpr*, BoolExpr*, bool, std::string&)>&
      future_;
  const std::function<bool(size_t, BoolExpr*)>& clockIsSignal_;
  const std::function<bool(BoolExpr*)>& followsClockLevel_;
  const std::unordered_set<size_t>& sequenceVars_;
  // In a model of one clock: that clock, by variable, and the value that it
  // has just before the edge of the property. Set while the clocking event
  // itself or a condition seen between its ticks is compiled.
  std::unordered_map<size_t, BoolExpr*> clockBefore_;
  bool betweenTicks_ = false;
  bool clockAsItIs_ = false;
  std::map<std::pair<BoolExpr*, BoolExpr*>, BoolExpr*> previousByBit_;
  // The clocking event of the property and its gate, once its body is being
  // compiled.
  const slang::ast::SignalEventControl* event_ = nullptr;
  BoolExpr* gate_ = constTrue();
  // Set while the disable condition is compiled, with the clocking event of
  // the property, and while a sequence that it reads is followed on a clock
  // of its own.
  bool disabling_ = false;
  const slang::ast::SignalEventControl* disableClock_ = nullptr;
  bool ownClock_ = false;
  // Set while the `iff` condition of a clocking event is compiled.
  bool conditioning_ = false;
  bool countsOwnTicks_ = false;
  // The variables of the signals whose value such a condition reads itself,
  // not through the end point of a sequence.
  std::unordered_set<size_t>* conditionReads_ = nullptr;
  // Set once the body of the property is being compiled, and what to say of
  // `triggered` before that.
  bool inBody_ = false;
  std::string outside_;
  bool blockEndPoints_ = false;
  bool matchItems_ = false;
  // The ticks of the clocking events met, and those of the global clock
  // with the reason to refuse a clock outside them, once a value of its
  // next tick is read.
  std::vector<BoolExpr*> ticksMet_;
  BoolExpr* globalTicks_ = nullptr;
  std::string outsideGlobal_;
};

std::string formatRange(const slang::ast::SequenceRange& range) {
  return std::to_string(range.min) + " " +
         (range.max ? std::to_string(*range.max) : std::string("$"));
}

std::string wrapRepetition(
    const std::optional<slang::ast::SequenceRepetition>& repetition,
    const std::string& operand) {
  if (!repetition) {
    return operand;
  }
  const char* kind = "consecutive";
  if (repetition->kind == slang::ast::SequenceRepetition::Nonconsecutive) {
    kind = "nonconsecutive";
  } else if (repetition->kind == slang::ast::SequenceRepetition::GoTo) {
    kind = "goto";
  }
  return std::string("(repeat ") + kind + " " + formatRange(repetition->range) +
         " " + operand + ")";
}

// How many copies of a property its local variables may take. A variable
// that is read at a distance from its assignment that is not one number
// takes one copy for each of its values: the states of D. Bustan and
// J. Havlicek, "Some Complexity Results for SystemVerilog Assertions" (CAV
// 2006, section 3), are the places of the sequence with a value of each
// variable. The copies are bounded as the places of one sequence are.
constexpr size_t kMaxCopies = 4096;
// How many instances of a recursive property are written inside one another
// before the values of its local variables come back.
constexpr size_t kMaxNested = 128;

const slang::ast::Expression& wholeOf(const slang::ast::Expression& left);

// Writes the temporal structure of a property as the prefix expression
// PropertyCompiler reads, compiling each Boolean operand into one leaf.
//
// A local variable (IEEE 1800-2017, 16.10, and Annex F.5.4 to F.5.6) is
// followed here, in one of two ways that is chosen for each read:
//  - read a fixed number of ticks after its assignment, it is the assigned
//    expression that many ticks earlier, on the registers of `$past`: the
//    pipeline of J. Long and A. Seawright, "Synthesizing SVA Local Variables
//    for Formal Verification" (DAC 2007, section 4.1.1), which the attempts
//    share. A window or a repetition with bounds on the way is written once
//    for each of its lengths first (16.9.2);
//  - read at another distance, the property is written once for each value
//    of the variable: the assignment is the test that the expression has
//    that value, and the read is that value (Bustan and Havlicek, section
//    3). A value passes `nexttime`, `until` and what is made of them
//    unchanged: the semantics of R. Armoni, D. Fisman and N. Jin, "SVA and
//    PSL Local Variables - A Practical Approach" (CAV 2013, definition 4).
// No property is refused for its form: only the number of copies is bounded.
class Transcriber {
 public:
  explicit Transcriber(ExpressionCompiler& compiler) : compiler_(compiler) {}

  std::vector<BoolExpr*> leaves;

  // A local variable where the writing is.
  struct LocalValue {
    // The value it was given, which is empty while the reads are looked for,
    // and how many ticks of the property clock ago.
    Bits bits;
    size_t age = 0;
    // The same in every tick: nothing has to be remembered.
    bool constant = false;
    // The assignments that can have given it, and the one of this writing
    // that did.
    std::vector<const void*> sites;
    size_t write = 0;
    // Its age is not one number here. `lengths` are the windows and
    // repetitions that tell it once they are written for each of their
    // lengths, and `sides` the `or` that tell it once each side is written
    // apart; `open` is set when it passed something without a bound.
    bool lost = false;
    std::vector<const void*> lengths;
    std::vector<const void*> sides;
    bool open = false;
  };

  // The local variables in reach, in the order they were first assigned.
  struct Locals {
    std::vector<std::pair<const slang::ast::Symbol*, LocalValue>> values;

    const LocalValue* find(const slang::ast::Symbol& variable) const {
      for (const auto& [symbol, value] : values) {
        if (symbol == &variable) {
          return &value;
        }
      }
      return nullptr;
    }
    void set(const slang::ast::Symbol& variable, LocalValue given) {
      for (auto& [symbol, value] : values) {
        if (symbol == &variable) {
          value = std::move(given);
          return;
        }
      }
      values.emplace_back(&variable, std::move(given));
    }
    void erase(const slang::ast::Symbol& variable) {
      std::erase_if(values,
                    [&](const auto& entry) { return entry.first == &variable; });
    }
  };

  std::string leaf(BoolExpr* value) {
    if (looking_) {
      return "(leaf 0)";
    }
    const auto found = std::find(leaves.begin(), leaves.end(), value);
    const auto index = static_cast<size_t>(found - leaves.begin());
    if (found == leaves.end()) {
      leaves.push_back(value);
    }
    return "(leaf " + std::to_string(index) + ")";
  }

  // A sequence or a property with no local variable in reach.
  std::string transcribe(const AssertionExpr& expr) {
    return property(expr, Locals{});
  }

  bool looking() const { return looking_; }

  // A named sequence whose end is read, from `body` on: the `or` of the
  // ways it can match, whatever its local variables end with (IEEE
  // 1800-2017, Annex F.6.1).
  std::string ended(const slang::ast::AssertionInstanceExpression& instance,
                    const AssertionExpr& body) {
    return planned(!instance.localVars.empty() || hasLocals(body), [&] {
      std::vector<std::string> terms;
      for (auto& match : instanceOf(instance, Locals{}, &body)) {
        terms.push_back(std::move(match.term));
      }
      return fold("or", std::move(terms));
    });
  }

  // What a concurrent assertion of a block keeps from the tick where an
  // attempt begins: the variable that stands for it, where it is written,
  // and its value at that tick.
  struct Kept {
    const slang::ast::Symbol* variable;
    const void* site;
    Bits bits;
  };
  // The `const'` casts of a concurrent assertion of a block, each with the
  // value of its operand at the tick where the attempt begins.
  using Casts = std::vector<Kept>;
  Casts casts(const AssertionExpr& property) {
    std::vector<const slang::ast::ConversionExpression*> found;
    size_t sampled = 0;
    auto visitor = slang::ast::makeVisitor(
        [&](auto&, const slang::ast::NamedValueExpression& value) {
          if (sampled != 0 && compiler_.keeps(value.symbol)) {
            throw Unsupported{"an automatic variable of a block inside a "
                              "sampled value function"};
          }
        },
        [&](auto& self, const slang::ast::ConversionExpression& cast) {
          if (compiler_.kept(cast) == nullptr) {
            self.visitDefault(cast);
            return;
          }
          if (sampled != 0) {
            // Such a function gives the value of the cast itself (IEEE
            // 1800-2017, 16.5.1), not the one of a tick before.
            throw Unsupported{"a `const'` cast inside a sampled value "
                              "function"};
          }
          found.push_back(&cast);
        },
        [&](auto& self, const slang::ast::CallExpression& call) {
          const std::string_view name = call.getSubroutineName();
          const bool history =
              call.isSystemCall() &&
              (name == "$past" || name == "$rose" || name == "$fell" ||
               name == "$stable" || name == "$changed" ||
               name.ends_with("_gclk"));
          sampled += history ? 1 : 0;
          self.visitDefault(call);
          sampled -= history ? 1 : 0;
        });
    property.visit(visitor);
    Casts kept;
    for (const auto* cast : found) {
      kept.push_back({compiler_.kept(*cast), cast, compiler_.keptValue(*cast)});
    }
    return kept;
  }

  // What `write` writes for an attempt that begins with the values of
  // `casts`: one copy for each value of a cast that is read at a distance
  // from the start that is not fixed, as for a local variable that is
  // declared with a start value.
  template <typename Write>
  std::string keeping(const Casts& casts, const Write& write) {
    Match start;
    start.letter = true;
    start.value = constTrue();
    Matches starts{std::move(start)};
    for (const auto& [variable, site, bits] : casts) {
      Named named;
      named.others = std::any_of(bits.begin(), bits.end(), [](const Bit& bit) {
        return bit != constTrue() && bit != constFalse();
      });
      Matches next;
      for (auto& one : starts) {
        give(*variable, bits.size(), site, named, std::move(one), next,
             [&](ExpressionCompiler::Values&) { return bits; });
      }
      starts = std::move(next);
    }
    std::vector<std::string> bodies;
    for (auto& begun : starts) {
      std::string body = write(begun.locals);
      bodies.push_back(begun.guarded ? "(if " + leaf(begun.value) + " " + body + ")"
                                     : std::move(body));
    }
    return fold("and", std::move(bodies));
  }

  // The property that holds when each of `attempts` does.
  static std::string every(std::vector<std::string> attempts) {
    return fold("and", std::move(attempts));
  }

  // A cover that any of the attempts hits.
  static std::string any(std::vector<std::string> attempts) {
    if (attempts.size() == 1) {
      return std::move(attempts.front());
    }
    std::string text = "(any";
    for (const auto& attempt : attempts) {
      text += " " + attempt;
    }
    return text + ")";
  }

  // What `write` writes. With local variables it is first run without
  // compiling anything, to find what each read needs: the windows to write
  // once for each length and the assignments to write once for each value.
  template <typename Write>
  std::string planned(bool locals, const Write& write) {
    looking_ = locals;
    while (looking_) {
      changed_ = apart_ = false;
      copies_ = writes_ = recursions_ = 0;
      (void)write();
      looking_ = changed_;
    }
    copies_ = writes_ = recursions_ = 0;
    return write();
  }

  // Whether an assertion expression has a local variable or an item that
  // comes with a match of a sequence: such an item only, with `itemsOnly`.
  static bool hasLocals(const AssertionExpr& expr, bool itemsOnly = false) {
    bool found = false;
    auto visitor = slang::ast::makeVisitor(
        [&](auto& visitor, const slang::ast::AssertionInstanceExpression& instance) {
          found = found || (!itemsOnly && !instance.localVars.empty());
          visitor.visitDefault(instance);
        },
        [&](auto& visitor, const slang::ast::SequenceWithMatchExpr& matched) {
          found = found || !matched.matchItems.empty();
          visitor.visitDefault(matched);
        },
        [&](auto& visitor, const slang::ast::FirstMatchAssertionExpr& first) {
          found = found || !first.matchItems.empty();
          visitor.visitDefault(first);
        });
    expr.visit(visitor);
    return found;
  }

  // Whether the expression is an `and` or an `or` with a part on another
  // clock. Such sides are two properties, or two sequences of one clock
  // (IEEE 1800-2017, 16.13.1 and 16.13.2): each is written by itself, and
  // the builder tells which of the two they are.
  bool joinsAcrossClocks(const AssertionExpr& expr) {
    if (expr.kind != AssertionExprKind::Binary) {
      return false;
    }
    const auto op = expr.as<slang::ast::BinaryAssertionExpr>().op;
    if (op != slang::ast::BinaryAssertionOperator::And &&
        op != slang::ast::BinaryAssertionOperator::Or) {
      return false;
    }
    bool found = false;
    auto visitor = slang::ast::makeVisitor(
        [&](auto& visitor, const slang::ast::ClockingAssertionExpr& clocked) {
          found = found || !compiler_.isPropertyClock(clocked.clocking);
          visitor.visitDefault(clocked);
        });
    expr.visit(visitor);
    return found;
  }

  // A property, with the local variables in reach where it begins. They
  // pass every property operator unchanged (IEEE 1800-2017, Annex F.5.6):
  // an operator that moves on by a fixed number of ticks makes them that
  // much older, and one that moves on by any number leaves only the
  // constants readable.
  std::string property(const AssertionExpr& expr, const Locals& locals) {
    if (isSequence(expr) && !joinsAcrossClocks(expr)) {
      // A sequence is the `or` of the ways it can match. Under clocks it
      // stands for a sequence without clocks (IEEE 1800-2017, Annex
      // F.5.1.1), and the `or` of its ways is one there (Annex F.5.2 and
      // F.5.5), whatever the clocks: it is written `ways`, apart from an
      // `or` of the source, which joins sequences of one clock only
      // (16.13.1).
      const size_t clocks = otherClocks_;
      std::vector<std::string> terms;
      for (auto& match : sequence(expr, locals)) {
        terms.push_back(std::move(match.term));
      }
      // Chosen before the call: a compiler may move `terms` into the second
      // argument before it evaluates the first one.
      const char* const op =
          terms.size() > 1 && otherClocks_ != clocks ? "ways" : "or";
      return fold(op, std::move(terms));
    }
    switch (expr.kind) {
      case AssertionExprKind::Clocking: {
        // Another clocking event inside the property: what it clocks starts
        // at its nearest tick at or after the point where it is reached
        // (IEEE 1800-2017, 16.13).
        const auto& clocked = expr.as<slang::ast::ClockingAssertionExpr>();
        if (compiler_.isPropertyClock(clocked.clocking) ||
            compiler_.isClockInForce(clocked.clocking)) {
          return property(clocked.expr, locals);
        }
        // A local variable is assigned where it is written, whatever the
        // clock there (Annex F.5.1): under another clock its age is no
        // number of ticks, so it is read by its value.
        Locals other = locals;
        lose(other, Loss{nullptr, true});
        std::string inner;
        const std::string gate = underClock(clocked.clocking, [&] {
          inner = property(clocked.expr, other);
        });
        return gate + inner + ")";
      }
      case AssertionExprKind::DisableIff:
        throw Unsupported{"a nested disable iff"};
      case AssertionExprKind::Simple: {
        // A named property: slang already substituted the actual arguments,
        // so its body is transcribed in place.
        const auto& simple = expr.as<slang::ast::SimpleAssertionExpr>();
        const auto& instance =
            simple.expr.as<slang::ast::AssertionInstanceExpression>();
        if (instance.symbol.kind == SymbolKind::Property) {
          return wrapRepetition(
              simple.repetition, named(instance, locals, [&](const Locals& inside) {
                return property(instance.body, inside);
              }));
        }
        // The actual argument of a formal one is written where the instance
        // is, not in the body around it.
        const bool actual = instance.symbol.kind == SymbolKind::AssertionPort;
        actuals_ += actual ? 1 : 0;
        std::string body = property(instance.body, locals);
        actuals_ -= actual ? 1 : 0;
        return wrapRepetition(simple.repetition, std::move(body));
      }
      case AssertionExprKind::Unary: {
        const auto& unary = expr.as<slang::ast::UnaryAssertionExpr>();
        using Operator = slang::ast::UnaryAssertionOperator;
        const char* name = "not";
        switch (unary.op) {
          case Operator::Not: name = "not"; break;
          case Operator::NextTime: name = "nexttime"; break;
          case Operator::SNextTime: name = "s_nexttime"; break;
          case Operator::Always: name = "always"; break;
          case Operator::SAlways: name = "s_always"; break;
          case Operator::Eventually: name = "eventually"; break;
          case Operator::SEventually: name = "s_eventually"; break;
        }
        Locals inside = locals;
        if (unary.op == Operator::NextTime || unary.op == Operator::SNextTime) {
          age(inside, unary.range ? unary.range->min : 1);
        } else if (unary.op != Operator::Not) {
          const bool bounded = unary.range && unary.range->max;
          if (bounded && split_.count(&expr) != 0) {
            // With bounds it is the operand at each tick of the range
            // (IEEE 1800-2017, 16.12.11 and 16.12.13).
            const bool strong =
                unary.op == Operator::SAlways || unary.op == Operator::SEventually;
            const bool all =
                unary.op == Operator::Always || unary.op == Operator::SAlways;
            std::vector<std::string> terms;
            for (uint32_t tick = unary.range->min; tick <= *unary.range->max;
                 ++tick) {
              Locals then = locals;
              age(then, tick);
              terms.push_back(std::string(strong ? "(s_nexttime " : "(nexttime ") +
                              std::to_string(tick) + " " + std::to_string(tick) +
                              " " + property(unary.expr, then) + ")");
            }
            grown(terms.size() - 1);
            return fold(all ? "and" : "or", std::move(terms));
          }
          lose(inside, bounded ? Loss{&expr} : Loss{nullptr, true});
        }
        std::string result = std::string("(") + name;
        if (unary.range) {
          result += " " + formatRange(*unary.range);
        }
        return result + " " + property(unary.expr, inside) + ")";
      }
      case AssertionExprKind::Binary: {
        const auto& binary = expr.as<slang::ast::BinaryAssertionExpr>();
        using Operator = slang::ast::BinaryAssertionOperator;
        const char* name = "and";
        switch (binary.op) {
          case Operator::And: name = "and"; break;
          case Operator::Or: name = "or"; break;
          case Operator::Iff: name = "iff"; break;
          case Operator::Until: name = "until"; break;
          case Operator::SUntil: name = "s_until"; break;
          case Operator::UntilWith: name = "until_with"; break;
          case Operator::SUntilWith: name = "s_until_with"; break;
          case Operator::Implies: name = "property_implies"; break;
          case Operator::OverlappedImplication: name = "implies"; break;
          case Operator::NonOverlappedImplication: name = "implies_next"; break;
          case Operator::OverlappedFollowedBy: name = "followed_by"; break;
          case Operator::NonOverlappedFollowedBy: name = "followed_by_next"; break;
          default: break;  // LCOV_EXCL_LINE
        }
        const bool implication = binary.op == Operator::OverlappedImplication ||
                                 binary.op == Operator::NonOverlappedImplication;
        const bool next = binary.op == Operator::NonOverlappedImplication ||
                          binary.op == Operator::NonOverlappedFollowedBy;
        if (implication || next || binary.op == Operator::OverlappedFollowedBy) {
          // The right side begins where a match of the left side ends, with
          // the local variables of that match (Annex F.5.6): for every match
          // with an implication, for one of them with a followed-by.
          std::vector<std::string> terms;
          for (auto& match : sequence(binary.left, locals)) {
            // A left side that the values of local variables make false
            // has no match, so nothing is asked of the right side (IEEE
            // 1800-2017, 16.12.7): a recursive property that counts ends
            // there.
            if (implication && match.fixed && !match.guarded &&
                match.value == constFalse()) {
              continue;
            }
            // After an empty match of the left side the right side of the
            // forms with `=` begins in the same tick.
            if (next && !match.empty) {
              age(match.locals, 1);
            }
            terms.push_back(std::string("(") + name + " " + match.term + " " +
                            property(binary.right, match.locals) + ")");
          }
          if (terms.empty()) {
            return leaf(looking_ ? nullptr : constTrue());
          }
          return fold(implication ? "and" : "or", std::move(terms));
        }
        Locals inside = locals;
        if (binary.op != Operator::And && binary.op != Operator::Or &&
            binary.op != Operator::Iff && binary.op != Operator::Implies) {
          lose(inside, Loss{nullptr, true});
        }
        // Leaves are numbered in source order: left before right.
        const std::string left = property(binary.left, inside);
        const std::string right = property(binary.right, inside);
        return std::string("(") + name + " " + left + " " + right + ")";
      }
      case AssertionExprKind::StrongWeak: {
        const auto& strongWeak = expr.as<slang::ast::StrongWeakAssertionExpr>();
        return std::string(strongWeak.strength ==
                                   slang::ast::StrongWeakAssertionExpr::Strong
                               ? "(strong "
                               : "(weak ") +
               property(strongWeak.expr, locals) + ")";
      }
      case AssertionExprKind::Abort: {
        const auto& abort = expr.as<slang::ast::AbortAssertionExpr>();
        std::string name = abort.isSync ? "sync_" : "";
        name += abort.action == slang::ast::AbortAssertionExpr::Accept
                    ? "accept_on"
                    : "reject_on";
        // IEEE 1800-2017, 16.12.14: an abort condition does not read the
        // end point of a sequence.
        if (ExpressionCompiler::readsEndPoint(abort.condition)) {
          throw Unsupported{"`triggered` in the condition of `" + name +
                            "`, which the standard does not allow (IEEE "
                            "1800-2017, 16.12.14)"};
        }
        // The condition is read in every tick of what it is around.
        Locals all = locals;
        lose(all, Loss{nullptr, true});
        const std::string condition =
            abort.isSync ? letter(abort.condition, all)
                         : compiler_.betweenTicks(
                               [&] { return letter(abort.condition, all); });
        return "(" + name + " " + condition + " " + property(abort.expr, locals) + ")";
      }
      case AssertionExprKind::Conditional: {
        const auto& conditional = expr.as<slang::ast::ConditionalAssertionExpr>();
        if (fixedBy(locals, conditional.condition)) {
          // A condition that the values of local variables decide leaves
          // one of the two properties (IEEE 1800-2017, 16.12.6).
          BoolExpr* const chosen = reading(locals, {&conditional.condition}, [&] {
            return compiler_.truth(conditional.condition);
          });
          if (chosen == constTrue()) {
            return property(conditional.ifExpr, locals);
          }
          if (chosen == constFalse()) {
            return conditional.elseExpr ? property(*conditional.elseExpr, locals)
                                        : leaf(looking_ ? nullptr : constTrue());
          }
        }
        std::string result = "(if " + letter(conditional.condition, locals);
        result += " " + property(conditional.ifExpr, locals);
        if (conditional.elseExpr) {
          result += " " + property(*conditional.elseExpr, locals);
        }
        return result + ")";
      }
      case AssertionExprKind::Case: {
        // The first item that equals the case expression selects its
        // property: a chain of if and else. As in a case statement, every
        // expression is compared at the width of the widest one, signed only
        // when all are.
        const auto& selection = expr.as<slang::ast::CaseAssertionExpr>();
        std::vector<const Expression*> compared{&selection.expr};
        for (const auto& group : selection.items) {
          compared.insert(compared.end(), group.expressions.begin(),
                          group.expressions.end());
        }
        size_t width = 0;
        bool isSigned = true;
        for (const auto* operand : compared) {
          width = std::max(width, widthOfItem(*operand));
          isSigned = isSigned && operand->type->isSigned();
        }
        // The expressions come from slang with that one type already: each
        // was evaluated at that width, and its operands extended by that sign
        // (IEEE 1800-2017, 12.5.1 and 11.8.2).
        std::string result;
        for (const auto& group : selection.items) {
          BoolExpr* selected = constFalse();
          for (const auto* item : group.expressions) {
            selected = orExpr(selected, reading(locals, {&selection.expr, item}, [&] {
              return compiler_.equalAt(selection.expr, *item, width, isSigned);
            }));
          }
          result += "(if " + leaf(selected) + " " + property(*group.body, locals) + " ";
        }
        if (selection.defaultCase != nullptr) {
          result += property(*selection.defaultCase, locals);
        }
        return result + std::string(selection.items.size(), ')');
      }
      default:
        break;
    }
    throw Unsupported{"an invalid property expression"};  // LCOV_EXCL_LINE
  }

  // A named property, whose body `write` gives for the local variables in
  // reach inside it. A property that instantiates itself, at once or through
  // others, comes from slang with two copies of its body and then a call
  // that has none (IEEE 1800-2017, 16.12.17). An instance with the arguments
  // of one whose body is being written is that one again: it is written
  // `(call n)`, and that one `(recursive n body)`. No copy is made for a
  // call, so the instances are as many as the tuples of arguments that are
  // met. The body of an instance is written in its place (IEEE 1800-2017,
  // F.4.1), so it is read by the clock in force there: an instance under
  // another clock than the one being written is an instance of its own.
  //
  // The local variables that an instance can read tell it apart as well: the
  // values that its local variable formal arguments begin with, and those of
  // the variables that its other arguments name. So there is one instance for
  // each tuple of values (IEEE 1800-2017, Annex F.7; D. Bustan and J.
  // Havlicek, "Some Complexity Results for SystemVerilog Assertions", CAV
  // 2006, section 3, where a local variable is taken away by one copy for
  // each of its values).
  template <typename Write>
  std::string named(const slang::ast::AssertionInstanceExpression& instance,
                    const Locals& locals, const Write& write,
                    const std::vector<
                        slang::ast::AssertionInstanceExpression::ActualArg>* given = nullptr,
                    const std::vector<ExpressionCompiler::Exchanged>* exchanged = nullptr) {
    if (instance.isRecursiveProperty) {
      return called(instance, locals);
    }
    if (const auto* own = clockOfDeclaringBlock(instance);
        own != nullptr && !compiler_.isPropertyClock(*own) &&
        !compiler_.isClockInForce(*own)) {
      throw Unsupported{"an instance of a property or a sequence that a "
                        "clocking block declares, under another clock than "
                        "the one of the block (IEEE 1800-2017, 16.16)"};
    }
    std::vector<Actual> actuals;
    for (const auto& [formal, actual] : instance.arguments) {
      if (given == nullptr && !formal->isLocalVar()) {
        actuals.push_back(actual);
      }
    }
    if (given != nullptr) {
      actuals = *given;
    }
    // A body is read as it was bound, unless it is written for other
    // arguments. A local variable formal argument begins with the value of
    // its actual argument (IEEE 1800-2017, 16.8.2), which the property
    // around the instance has as that one was bound.
    const auto* const outer = std::exchange(compiler_.exchanged, nullptr);
    struct Restore {
      ExpressionCompiler& compiler;
      const std::vector<ExpressionCompiler::Exchanged>* outer;
      ~Restore() { compiler.exchanged = outer; }
    } restore{compiler_, outer};
    if (given == nullptr && !open_.empty() && open_.back().depth == actuals_) {
      around_.emplace(&instance, open_.back().instance);
    }
    std::vector<std::string> terms;
    Matches starts = started(instance, locals, true);
    compiler_.exchanged = exchanged;
    for (auto& start : starts) {
      Seen seen = seenBy(instance, actuals, start.locals);
      const auto guard = [&](std::string term) {
        return start.guarded ? "(if " + leaf(start.value) + " " + term + ")" : term;
      };
      const auto again =
          std::find_if(open_.rbegin(), open_.rend(), [&](const Open& open) {
            return &open.instance->symbol == &instance.symbol &&
                   open.clock == compiler_.ticksInForce() &&
                   std::equal(actuals.begin(), actuals.end(), open.actuals.begin(),
                              open.actuals.end(), sameActual) &&
                   sameSeen(seen, open.seen);
          });
      if (again != open_.rend()) {
        if (!again->number) {
          again->number = recursions_++;
        }
        terms.push_back(guard("(call " + std::to_string(*again->number) + ")"));
        continue;
      }
      if (!seen.empty() && looking_ && apart_) {
        // The writing begins again with that value as a constant: what
        // reads local variables is written then, not with the values of
        // now, of which each instance inside would take its own copies.
        return "(leaf 0)";
      }
      if (!seen.empty() && open_.size() >= kMaxNested) {
        // Values that are no constants never come back: they are told
        // apart by one copy for each value, and the writing begins again.
        bool marked = false;
        if (looking_) {
          open_.push_back({&instance, actuals, actuals_, std::nullopt, nullptr, seen, {}});
          for (const auto& open : open_) {
            for (const auto& told : open.seen) {
              for (const void* site : told.constant ? std::vector<const void*>{} : told.sites) {
                marked = perValue_.insert(site).second || marked;
              }
            }
          }
          open_.pop_back();
        }
        if (!marked) {
          throw Unsupported{"a recursive property whose local variables do not "
                            "come back to values they had within " +
                            std::to_string(kMaxNested) + " instances"};
        }
        changed_ = apart_ = true;
        return "(leaf 0)";
      }
      grown(seen.empty() ? 0 : 1);
      open_.push_back({&instance, actuals, actuals_, std::nullopt,
                       compiler_.ticksInForce(), std::move(seen),
                       given != nullptr ? *given : std::vector<Actual>()});
      // A variable that is declared with a start value has it when the
      // property begins: one copy of the body for each start that is told
      // apart.
      std::vector<std::string> bodies;
      for (auto& begun : started(instance, start.locals, false)) {
        std::string body = write(begun.locals);
        bodies.push_back(begun.guarded ? "(if " + leaf(begun.value) + " " + body + ")"
                                       : std::move(body));
      }
      std::string body = fold("and", std::move(bodies));
      const auto number = open_.back().number;
      open_.pop_back();
      terms.push_back(guard(number ? "(recursive " + std::to_string(*number) + " " +
                                         body + ")"
                                   : std::move(body)));
    }
    return fold("and", std::move(terms));
  }

 private:
  // One way a sequence can match: how it is written, the local variables as
  // of its last tick, or as of the tick where it begins when it matches no
  // tick at all, and how many ticks its last tick is after its first when
  // that is one number.
  struct Match {
    std::string term;
    Locals locals;
    bool empty = false;
    std::optional<size_t> span;
    // A single Boolean, which a test can join, and whether one did.
    bool letter = false;
    BoolExpr* value = nullptr;
    bool guarded = false;
    // It reads nothing but local variables whose values are constants.
    bool fixed = false;
  };
  using Matches = std::vector<Match>;

  // How the local variables in reach lose their age: after `lengths`, a
  // window or a repetition that tells it once it is written for each of its
  // lengths, or after something that has no bound.
  struct Loss {
    const void* lengths = nullptr;
    bool open = false;
  };

  // The local variables that an expression names, and whether it names
  // anything else that can change from one tick to the next.
  struct Named {
    std::vector<const slang::ast::Symbol*> locals;
    bool others = false;
  };

  static constexpr const char* kRecursiveLocals =
      "local variables in a recursive property whose other arguments are not "
      "the same in every instance";

  template <typename Node>
  void namedBy(const Node& node, Named& named) {
    auto visitor = slang::ast::makeVisitor(
        [&](auto&, const slang::ast::NamedValueExpression& value) {
          if (value.symbol.kind != SymbolKind::LocalAssertionVar &&
              !compiler_.keeps(value.symbol)) {
            named.others = true;
          } else if (std::find(named.locals.begin(), named.locals.end(),
                               &value.symbol) == named.locals.end()) {
            named.locals.push_back(&value.symbol);
          }
        },
        [&](auto& visitor, const slang::ast::ConversionExpression& cast) {
          // A cast that is kept names its variable, not what its operand
          // reads.
          const auto* variable = compiler_.kept(cast);
          if (variable == nullptr) {
            visitor.visitDefault(cast);
          } else if (std::find(named.locals.begin(), named.locals.end(),
                               variable) == named.locals.end()) {
            named.locals.push_back(variable);
          }
        },
        [&](auto&, const slang::ast::HierarchicalValueExpression&) {
          named.others = true;
        },
        [&](auto&, const slang::ast::AssertionInstanceExpression&) {
          // A sequence whose end is read: its local variables are its own,
          // and one that it is given is not read inside before it is
          // assigned there (IEEE 1800-2017, 16.10).
          named.others = true;
        },
        [&](auto& visitor, const slang::ast::CallExpression& call) {
          named.others = true;
          visitor.visitDefault(call);
        });
    node.visit(visitor);
  }

  static std::string fold(const char* op, std::vector<std::string> terms) {
    // In pairs, so that the depth grows with the logarithm of the count.
    while (terms.size() > 1) {
      std::vector<std::string> pairs;
      for (size_t i = 0; i + 1 < terms.size(); i += 2) {
        pairs.push_back(std::string("(") + op + " " + terms[i] + " " +
                        terms[i + 1] + ")");
      }
      if (terms.size() % 2 != 0) {
        pairs.push_back(std::move(terms.back()));
      }
      terms = std::move(pairs);
    }
    return std::move(terms.front());
  }

  static bool isSequence(const AssertionExpr& expr) {
    switch (expr.kind) {
      case AssertionExprKind::Simple: {
        const auto& simple = expr.as<slang::ast::SimpleAssertionExpr>();
        if (simple.expr.kind != ExpressionKind::AssertionInstance) {
          return true;
        }
        const auto& instance =
            simple.expr.as<slang::ast::AssertionInstanceExpression>();
        return instance.symbol.kind != SymbolKind::Property &&
               (instance.symbol.kind == SymbolKind::Sequence ||
                isSequence(instance.body));
      }
      case AssertionExprKind::SequenceConcat:
      case AssertionExprKind::SequenceWithMatch:
      case AssertionExprKind::FirstMatch:
        return true;
      case AssertionExprKind::Clocking:
        return isSequence(expr.as<slang::ast::ClockingAssertionExpr>().expr);
      case AssertionExprKind::Binary: {
        const auto& binary = expr.as<slang::ast::BinaryAssertionExpr>();
        switch (binary.op) {
          case slang::ast::BinaryAssertionOperator::Intersect:
          case slang::ast::BinaryAssertionOperator::Throughout:
          case slang::ast::BinaryAssertionOperator::Within:
            return true;
          case slang::ast::BinaryAssertionOperator::And:
          case slang::ast::BinaryAssertionOperator::Or:
            return isSequence(binary.left) && isSequence(binary.right);
          default:
            return false;
        }
      }
      default:
        return false;
    }
  }

  void grown(size_t copies) {
    copies_ += copies;
    if (copies_ > kMaxCopies) {
      throw Unsupported{"local variables that take more than " +
                        std::to_string(kMaxCopies) + " copies of the property"};
    }
  }

  static void age(Locals& locals, size_t ticks) {
    for (auto& [symbol, value] : locals.values) {
      value.age += ticks;
    }
  }

  void lose(Locals& locals, const Loss& loss) const {
    for (auto& [symbol, value] : locals.values) {
      if (!value.constant) {
        value.lost = true;
        if (loss.open) {
          value.open = true;
        } else {
          value.lengths.push_back(loss.lengths);
        }
      }
    }
  }

  // A local variable that is read. While the reads are looked for, one whose
  // age is not known tells what makes it known.
  const LocalValue& known(const Locals& locals, const slang::ast::Symbol& variable) {
    const LocalValue* value = locals.find(variable);
    if (value == nullptr) {
      throw Unsupported{"local variable `" + std::string(variable.name) +
                        "` read where no assignment reaches it"};
    }
    for (auto& round : rounds_) {
      for (const auto& [symbol, before] : round.begun->values) {
        if (before.write == value->write) {
          round.read.insert(symbol);
        }
      }
    }
    if (!value->lost) {
      if (value->age > static_cast<size_t>(kMaxPastTicks) && !value->constant) {
        throw Unsupported{"a local variable read more than " +
                          std::to_string(kMaxPastTicks) +
                          " ticks after its assignment"};
      }
      return *value;
    }
    if (!looking_) {
      throw Unsupported{"a local variable whose value is not followed"};  // LCOV_EXCL_LINE
    }
    for (const void* node : value->sides) {
      changed_ = split_.insert(node).second || changed_;
    }
    if (value->open) {
      for (const void* site : value->sites) {
        if (perValue_.insert(site).second) {
          changed_ = apart_ = true;
        }
      }
    } else {
      for (const void* node : value->lengths) {
        changed_ = split_.insert(node).second || changed_;
      }
    }
    return *value;
  }

  // What `compile` gives with the local variables that `exprs` name in
  // reach.
  template <typename Compile>
  auto reading(const Locals& locals, std::initializer_list<const Expression*> exprs,
               const Compile& compile) -> decltype(compile()) {
    if (locals.values.empty() && !looking_) {
      return compile();
    }
    Named named;
    for (const auto* expr : exprs) {
      namedBy(*expr, named);
    }
    ExpressionCompiler::Values values;
    // What reads only constants is known while the reads are looked for too.
    bool fixed = !named.others && !named.locals.empty();
    for (const auto* variable : named.locals) {
      const LocalValue& value = known(locals, *variable);
      fixed = fixed && value.constant;
      if (!looking_ || value.constant) {
        values[variable] = compiler_.earlier(value.bits, value.constant ? 0 : value.age);
      }
    }
    decltype(compile()) result{};
    if (looking_ && !fixed) {
      return result;
    }
    if (values.empty()) {
      return compile();
    }
    compiler_.withLocals(values, [&] { result = compile(); });
    return result;
  }

  std::string letter(const Expression& expr, const Locals& locals) {
    return leaf(reading(locals, {&expr}, [&] { return compiler_.truth(expr); }));
  }

  // What `inner` writes is under another clocking event: the text that
  // opens it.
  template <typename Inner>
  std::string underClock(const slang::ast::TimingControl& clocking,
                         const Inner& inner) {
    // Also while the reads are looked for: which clock is in force tells
    // what a local variable is read by.
    ++otherClocks_;
    return compiler_.underClock(clocking, [&](BoolExpr* ticks, bool endless) {
      std::string gate =
          std::string(endless ? "(clock " : "(clock_gated ") + leaf(ticks) + " ";
      inner();
      return gate;
    });
  }

  // The ways a sequence can match, with the local variables in reach at its
  // first tick. There is one, unless a local variable has to be told apart:
  // by the length of a window, by the side of an `or`, or by its value.
  Matches sequence(const AssertionExpr& expr, Locals locals) {
    switch (expr.kind) {
      case AssertionExprKind::Clocking: {
        const auto& clocked = expr.as<slang::ast::ClockingAssertionExpr>();
        if (compiler_.isPropertyClock(clocked.clocking) ||
            compiler_.isClockInForce(clocked.clocking)) {
          return sequence(clocked.expr, std::move(locals));
        }
        lose(locals, Loss{nullptr, true});
        Matches matches;
        const std::string gate = underClock(clocked.clocking, [&] {
          matches = sequence(clocked.expr, std::move(locals));
        });
        for (auto& match : matches) {
          match.term = gate + match.term + ")";
          match.letter = false;
          match.span.reset();
          lose(match.locals, Loss{nullptr, true});
        }
        return matches;
      }
      case AssertionExprKind::Simple: {
        const auto& simple = expr.as<slang::ast::SimpleAssertionExpr>();
        if (simple.expr.kind != ExpressionKind::AssertionInstance) {
          return repeated(simple.repetition, &expr, std::move(locals),
                          [&](Locals inside) {
                            if (const auto* end = endOfGiven(simple.expr)) {
                              return endOf(*end, std::move(inside));
                            }
                            Match match;
                            match.letter = true;
                            match.fixed = fixedBy(inside, simple.expr);
                            match.value = reading(inside, {&simple.expr}, [&] {
                              return compiler_.truth(simple.expr);
                            });
                            match.term = leaf(match.value);
                            match.locals = std::move(inside);
                            match.span = 0;
                            return Matches{std::move(match)};
                          });
        }
        // A named sequence: slang already substituted the actual arguments,
        // so its body is transcribed in place.
        const auto& instance =
            simple.expr.as<slang::ast::AssertionInstanceExpression>();
        return repeated(simple.repetition, &expr, std::move(locals),
                        [&](Locals inside) {
                          return instanceOf(instance, std::move(inside));
                        });
      }
      case AssertionExprKind::SequenceConcat: {
        std::vector<Written> written(1);
        written.front().locals = std::move(locals);
        bool first = true;
        for (const auto& element :
             expr.as<slang::ast::SequenceConcatExpr>().elements) {
          written = then(std::move(written), element.delay, &element, first,
                         [&](Locals inside) {
                           return sequence(*element.sequence, std::move(inside));
                         });
          first = false;
        }
        return concatenated(std::move(written));
      }
      case AssertionExprKind::SequenceWithMatch: {
        const auto& withMatch = expr.as<slang::ast::SequenceWithMatchExpr>();
        return repeated(withMatch.repetition, &expr, std::move(locals),
                        [&](Locals inside) {
                          return attached(sequence(withMatch.expr, std::move(inside)),
                                          withMatch.matchItems);
                        });
      }
      case AssertionExprKind::FirstMatch: {
        // The first match is chosen among all the ways to match. A way
        // that a local variable tells apart is a first match when no shorter
        // match is there in any way (IEEE 1800-2017, Annex F.5.5): the way
        // itself, as long as the first match of them all.
        const auto& firstMatch = expr.as<slang::ast::FirstMatchAssertionExpr>();
        Matches matches = sequence(firstMatch.seq, std::move(locals));
        if (matches.size() == 1) {
          matches.front().term = "(first_match " + matches.front().term + ")";
        } else {
          grown(matches.size() * matches.size());
          std::vector<std::string> ways;
          for (const auto& match : matches) {
            ways.push_back(match.term);
          }
          const std::string first = " (first_match " + fold("or", std::move(ways)) + "))";
          for (auto& match : matches) {
            match.term = "(intersect " + match.term + first;
          }
        }
        for (auto& match : matches) {
          match.letter = false;
        }
        return attached(std::move(matches), firstMatch.matchItems);
      }
      case AssertionExprKind::Binary: {
        const auto& binary = expr.as<slang::ast::BinaryAssertionExpr>();
        using Operator = slang::ast::BinaryAssertionOperator;
        if (binary.op == Operator::Or) {
          // Each side goes on with its own local variables (16.10).
          const size_t clocks = otherClocks_;
          Matches left = sequence(binary.left, locals);
          Matches right = sequence(binary.right, std::move(locals));
          if (left.size() == 1 && right.size() == 1 && split_.count(&expr) == 0) {
            return {either(expr, left.front(), right.front())};
          }
          if (otherClocks_ != clocks) {
            // Told apart, the sides are no longer under one `or`, where the
            // builder checks that they are on one clock (16.13.1).
            throw Unsupported{"`or` of sequences with a part on another "
                              "clock, with a local variable that tells its "
                              "matches apart"};
          }
          grown(1);
          left.insert(left.end(), std::make_move_iterator(right.begin()),
                      std::make_move_iterator(right.end()));
          return left;
        }
        if (binary.op == Operator::Throughout) {
          // The Boolean is read in every tick of the sequence.
          Locals all = locals;
          lose(all, Loss{nullptr, true});
          const std::string held = sequence(binary.left, std::move(all)).front().term;
          Matches matches = sequence(binary.right, std::move(locals));
          for (auto& match : matches) {
            match.term = "(throughout " + held + " " + match.term + ")";
            match.letter = false;
          }
          return matches;
        }
        // Both sides begin together, each with the local variables in reach.
        Locals inner = locals;
        if (binary.op == Operator::Within) {
          // The left side begins at any tick of the right one.
          lose(inner, Loss{nullptr, true});
        }
        const Matches left = sequence(binary.left, std::move(inner));
        const Matches right = sequence(binary.right, locals);
        grown((left.size() - 1) * (right.size() - 1));
        Matches matches;
        for (const auto& one : left) {
          for (const auto& other : right) {
            matches.push_back(both(binary.op, locals, one, other));
          }
        }
        return matches;
      }
      default:
        break;
    }
    throw Unsupported{"an invalid property expression"};  // LCOV_EXCL_LINE
  }

  // `left or right` written as one sequence: a local variable is in reach
  // after it when both sides leave it the same.
  Match either(const AssertionExpr& expr, const Match& left, const Match& right) {
    Match match;
    match.term = "(or " + left.term + " " + right.term + ")";
    match.empty = left.empty && right.empty;
    const bool together = left.empty == right.empty;
    if (together && left.span == right.span) {
      match.span = left.span;
    }
    match.locals = left.locals;
    for (const auto& [symbol, value] : right.locals.values) {
      if (left.locals.find(*symbol) == nullptr) {
        match.locals.set(*symbol, value);
      }
    }
    for (auto& [symbol, value] : match.locals.values) {
      const LocalValue* one = left.locals.find(*symbol);
      const LocalValue* other = right.locals.find(*symbol);
      if (one != nullptr && other != nullptr && !one->lost && !other->lost &&
          one->write == other->write &&
          (one->constant || (together && one->age == other->age))) {
        continue;
      }
      // Told apart once each side is written with what follows it.
      if (one != nullptr && other != nullptr) {
        value.sites.insert(value.sites.end(), other->sites.begin(),
                           other->sites.end());
        value.lengths.insert(value.lengths.end(), other->lengths.begin(),
                             other->lengths.end());
        value.sides.insert(value.sides.end(), other->sides.begin(),
                           other->sides.end());
        value.open = value.open || other->open;
      }
      value.constant = false;
      value.lost = true;
      value.sides.push_back(&expr);
    }
    return match;
  }

  // `left and right`, `left intersect right` or `left within right`. A local
  // variable that one side assigns is in reach after it, and one that both
  // assign is not (16.10).
  Match both(slang::ast::BinaryAssertionOperator op, const Locals& before,
             const Match& left, const Match& right) {
    using Operator = slang::ast::BinaryAssertionOperator;
    Match match;
    match.term = std::string(op == Operator::And         ? "(and "
                             : op == Operator::Intersect ? "(intersect "
                                                         : "(within ") +
                 left.term + " " + right.term + ")";
    match.empty = (op == Operator::Within || left.empty) && right.empty;
    // The last tick of the whole: the later one of the two with `and`, the
    // one of both with `intersect`, the one of the right side with `within`.
    const bool ends = !left.empty && !right.empty && left.span && right.span;
    if (op == Operator::Within) {
      match.span = right.span;
    } else if (op == Operator::Intersect) {
      match.span = left.span ? left.span : right.span;
    } else if (ends) {
      match.span = std::max(*left.span, *right.span);
    }
    const auto assigned = [&](const Match& side, const slang::ast::Symbol& symbol) {
      const LocalValue* now = side.locals.find(symbol);
      const LocalValue* was = before.find(symbol);
      return now != nullptr && (was == nullptr || was->write != now->write);
    };
    // The value that a side leaves, as of the last tick of the whole where
    // that side tells it.
    const auto take = [&](const Match& side, const slang::ast::Symbol& symbol) {
      Locals one;
      one.set(symbol, LocalValue(*side.locals.find(symbol)));
      if (op == Operator::And && ends) {
        age(one, *match.span - *side.span);
      } else if (op == Operator::And || (op == Operator::Within && &side == &left)) {
        lose(one, Loss{nullptr, true});
      }
      match.locals.set(symbol, std::move(one.values.front().second));
    };
    for (const Match* side : {&left, &right}) {
      for (const auto& [symbol, value] : side->locals.values) {
        if (match.locals.find(*symbol) != nullptr) {
          continue;
        }
        const bool inLeft = assigned(left, *symbol);
        const bool inRight = assigned(right, *symbol);
        if (inLeft != inRight) {
          take(inLeft ? left : right, *symbol);
        } else if (!inLeft) {
          // Assigned before: as old as the whole is long.
          const LocalValue* one = left.locals.find(*symbol);
          const LocalValue* other = right.locals.find(*symbol);
          bool fromLeft = op != Operator::Within;
          if (op == Operator::Intersect) {
            fromLeft = one != nullptr && !one->lost;
          } else if (op == Operator::And && ends) {
            fromLeft = *left.span >= *right.span;
          }
          take((fromLeft && one != nullptr) || other == nullptr ? left : right,
               *symbol);
        }
      }
    }
    return match;
  }

  // A concatenation as far as it is written: its elements, the local
  // variables as of its last tick, whether it has one, and how many ticks
  // after the tick where it begins the local variables are valued.
  struct Written {
    std::string elements;
    Locals locals;
    bool consumed = false;
    std::optional<size_t> at = 0;
  };

  Matches concatenated(std::vector<Written> written) {
    Matches matches;
    for (auto& one : written) {
      Match match;
      match.term = "(concat" + one.elements + ")";
      match.locals = std::move(one.locals);
      match.empty = !one.consumed;
      if (one.consumed) {
        match.span = one.at;
      }
      matches.push_back(std::move(match));
    }
    return matches;
  }

  // The next element of a concatenation, `delay` after what is written.
  // `R1 ##n R2` is `R1 ##1 1[*n-1] ##1 R2`, and a delay before the first
  // element is that many ticks before it (IEEE 1800-2017, 16.7 and Annex
  // F.4.1): the first tick of the element is `n` ticks after the last one
  // written, and `n - 1` ticks after the tick where the concatenation
  // begins when nothing is written yet. An element that matches no tick
  // leaves one tick less than the delay.
  template <typename Operand>
  std::vector<Written> then(std::vector<Written> so,
                            const slang::ast::SequenceRange& delay,
                            const void* node, bool first, const Operand& operand) {
    const bool window = !delay.max || *delay.max != delay.min;
    // A window with bounds is written once for each of its delays where a
    // local variable is read after it (16.9.2).
    const bool each = window && delay.max && split_.count(node) != 0;
    const bool known = !window || each;
    const Loss loss = delay.max ? Loss{node} : Loss{nullptr, true};
    if (each) {
      grown(so.size() * size_t{*delay.max - delay.min});
    }
    std::vector<Written> result;
    for (auto& written : so) {
      for (uint32_t ticks = delay.min; ticks <= (each ? *delay.max : delay.min);
           ++ticks) {
        const int64_t reach = int64_t{ticks} + (first ? 1 : 0) -
                              (written.consumed ? 0 : 1);
        const auto shift = static_cast<size_t>(std::max<int64_t>(reach, 0));
        Locals entered = written.locals;
        if (known) {
          age(entered, shift);
        } else {
          lose(entered, loss);
        }
        const std::string head =
            written.elements + " (" +
            (each ? std::to_string(ticks) + " " + std::to_string(ticks)
                  : formatRange(delay)) +
            " ";
        for (auto& match : operand(std::move(entered))) {
          Written next;
          next.elements = head + match.term + ")";
          if (!match.empty) {
            next.locals = std::move(match.locals);
            next.consumed = true;
            if (known && written.at && match.span) {
              next.at = *written.at + shift + *match.span;
            } else {
              next.at.reset();
            }
          } else {
            next.locals = written.locals;
            next.consumed = written.consumed;
            next.at = written.at;
            if (!known) {
              lose(next.locals, loss);
              next.consumed = true;
              next.at.reset();
            } else if (reach >= 1) {
              age(next.locals, static_cast<size_t>(reach - 1));
              next.consumed = true;
              if (next.at) {
                next.at = *next.at + static_cast<size_t>(reach - 1);
              }
            }
          }
          result.push_back(std::move(next));
        }
      }
    }
    return result;
  }

  // A sequence with its repetition. Where its operand assigns a local
  // variable, or reads one that is not a constant, a consecutive repetition
  // with bounds is written once for each number of turns, each turn after
  // the one before.
  template <typename Operand>
  Matches repeated(const std::optional<slang::ast::SequenceRepetition>& repetition,
                   const void* node, Locals locals, const Operand& operand) {
    if (!repetition) {
      return operand(std::move(locals));
    }
    const auto& range = repetition->range;
    const bool bounded =
        repetition->kind == slang::ast::SequenceRepetition::Consecutive &&
        range.max.has_value();
    const bool fixed = bounded && *range.max == range.min;
    const Loss loss = bounded ? Loss{node} : Loss{nullptr, true};
    if (!bounded || split_.count(node) == 0) {
      Locals inside = locals;
      if (!fixed || range.min != 1) {
        lose(inside, loss);
      }
      const size_t before = writes_;
      Matches turn = operand(std::move(inside));
      if (turn.size() == 1 && writes_ == before) {
        Match match;
        match.term = wrapRepetition(repetition, turn.front().term);
        match.locals = std::move(locals);
        if (fixed && (range.min == 0 || turn.front().empty)) {
          match.empty = true;
        } else if (fixed && turn.front().span) {
          match.span = range.min * (*turn.front().span + 1) - 1;
          age(match.locals, *match.span);
        } else {
          lose(match.locals, loss);
        }
        return {std::move(match)};
      }
      if (!bounded) {
        return unbounded(range.min, locals, operand);
      }
      if (!looking_) {
        throw Unsupported{"a local variable whose value is not followed"};  // LCOV_EXCL_LINE
      }
      split_.insert(node);
      changed_ = true;
    }
    Matches matches;
    for (uint32_t turns = range.min; turns <= *range.max; ++turns) {
      if (turns == 0) {
        Match none;
        none.term = "(repeat consecutive 0 0 " + leaf(looking_ ? nullptr : constTrue()) + ")";
        none.locals = locals;
        none.empty = true;
        matches.push_back(std::move(none));
        continue;
      }
      std::vector<Written> written(1);
      written.front().locals = locals;
      for (uint32_t turn = 0; turn < turns; ++turn) {
        slang::ast::SequenceRange gap;
        gap.min = turn == 0 ? 0 : 1;
        gap.max = gap.min;
        written = then(std::move(written), gap, nullptr, turn == 0, operand);
      }
      for (auto& match : concatenated(std::move(written))) {
        matches.push_back(std::move(match));
      }
    }
    if (range.min != *range.max) {
      grown(*range.max - range.min);
    }
    return matches;
  }

  // What tells the starts of two rounds apart: the constants in reach.
  using Start = std::map<const slang::ast::Symbol*, std::pair<bool, Bits>>;
  static Start startOf(const Locals& locals) {
    Start start;
    for (const auto& [symbol, value] : locals.values) {
      start[symbol] = {value.constant, value.constant ? value.bits : Bits{}};
    }
    return start;
  }

  static std::string joined(const std::vector<std::string>& rounds, size_t from,
                            size_t count, size_t tail, const std::string& last = {}) {
    // The rounds one after the other, from the round `from` on: past the
    // last one they go on at the round `tail`.
    std::string elements;
    for (size_t i = 0; i < count; ++i) {
      size_t round = from + i;
      if (round >= rounds.size()) {
        round = tail + (round - rounds.size()) % (rounds.size() - tail);
      }
      elements += std::string(elements.empty() ? " (0 0 " : " (1 1 ") + rounds[round] + ")";
    }
    if (!last.empty()) {
      elements += std::string(elements.empty() ? " (0 0 " : " (1 1 ") + last + ")";
    }
    return "(concat" + elements + ")";
  }

  // `operand[*least:$]` where the operand assigns a local variable. A match
  // is a chain of rounds, each begun with the values that the round before
  // left (IEEE 1800-2017, Annex F.5.5): between two rounds a place of the
  // sequence comes with a value of each variable (Bustan and Havlicek,
  // section 3). Two chains are written:
  //  - no round reads what a round before assigned, and every round assigns
  //    the same variables: any rounds, and then the last one, which leaves
  //    its values;
  //  - a round begun with given values ends with one tuple of values: the
  //    rounds follow each other until the values come back, and a match ends
  //    after the rounds that lead to a tuple, any number of times around.
  // A round that can end with several tuples for the values it began with,
  // where it reads them, is neither.
  template <typename Operand>
  Matches unbounded(uint32_t least, const Locals& locals, const Operand& operand) {
    Matches matches;
    if (least == 0) {
      Match none;
      none.term = "(repeat consecutive 0 0 " + leaf(looking_ ? nullptr : constTrue()) + ")";
      none.locals = locals;
      none.empty = true;
      matches.push_back(std::move(none));
    }
    const auto later = [&](const Locals& after) {
      Locals next = after;
      lose(next, Loss{nullptr, true});
      return next;
    };
    const Locals begun = later(locals);
    rounds_.push_back({&begun, {}});
    Matches ways;
    try {
      ways = operand(begun);
    } catch (...) {
      rounds_.pop_back();
      throw;
    }
    const std::set<const slang::ast::Symbol*> read = std::move(rounds_.back().read);
    rounds_.pop_back();
    const auto assigns = [&](const Match& way, const slang::ast::Symbol& symbol) {
      const LocalValue* now = way.locals.find(symbol);
      const LocalValue* was = begun.find(symbol);
      return now != nullptr && (was == nullptr || was->write != now->write);
    };
    std::set<const slang::ast::Symbol*> assigned;
    bool empties = false;
    for (const auto& way : ways) {
      empties = empties || way.empty;
      for (const auto& [symbol, value] : way.locals.values) {
        if (assigns(way, *symbol)) {
          assigned.insert(symbol);
        }
      }
    }
    bool fresh = !empties;
    for (const auto* symbol : assigned) {
      fresh = fresh && read.count(symbol) == 0;
      for (const auto& way : ways) {
        fresh = fresh && assigns(way, *symbol);
      }
    }
    const std::string count = std::to_string(least > 1 ? least - 1 : 0);
    if (fresh) {
      std::vector<std::string> terms;
      for (const auto& way : ways) {
        terms.push_back(way.term);
      }
      grown(ways.size() * ways.size());
      const std::string any =
          "(repeat consecutive " + count + " $ " + fold("or", std::move(terms)) + ")";
      for (auto& way : ways) {
        way.term = "(concat (0 0 " + any + ") (1 1 " + way.term + "))";
        way.letter = false;
        way.span.reset();
        matches.push_back(std::move(way));
      }
      return matches;
    }
    // One round for each tuple of values, until a tuple comes back.
    std::vector<Locals> starts{begun};
    std::map<Start, size_t> index{{startOf(begun), 0}};
    std::vector<std::string> rounds;
    size_t tail = 0;
    for (bool back = false; !back;) {
      if (ways.size() != 1 || empties) {
        if (looking_) {
          // Not settled while the reads are still looked for.
          for (auto& way : ways) {
            way.locals = later(way.locals);
            way.letter = false;
            way.span.reset();
            matches.push_back(std::move(way));
          }
          return matches;
        }
        throw Unsupported{"a local variable assigned inside a repetition that "
                          "has no upper bound, in a round that can end with "
                          "several values for the values it began with"};
      }
      grown(1);
      rounds.push_back(ways.front().term);
      Locals next = later(ways.front().locals);
      const auto [entry, added] = index.try_emplace(startOf(next), starts.size());
      if (added) {
        starts.push_back(std::move(next));
        ways = operand(starts.back());
        empties = ways.size() == 1 && ways.front().empty;
      } else {
        tail = entry->second;
        back = true;
      }
    }
    const size_t around = starts.size() - tail;
    for (size_t at = 0; at < starts.size(); ++at) {
      // The rounds that lead here, and from the tail on any number of times
      // around.
      Match match;
      match.locals = starts[at];
      if (at < tail) {
        if (at < std::max<size_t>(least, 1)) {
          continue;
        }
        grown(at);
        match.term = joined(rounds, 0, at, tail);
      } else {
        const size_t missing = least > at ? least - at : 0;
        size_t times = (missing + around - 1) / around;
        if (at == 0) {
          times = std::max<size_t>(times, 1);
        }
        grown(at + around);
        match.term = joined(rounds, 0, at, tail,
                            "(repeat consecutive " + std::to_string(times) + " $ " +
                                joined(rounds, at, around, tail) + ")");
      }
      matches.push_back(std::move(match));
    }
    return matches;
  }

  // The items that come with a match of a sequence (IEEE 1800-2017, 16.10
  // and 16.11), which a match of no tick does not have. An assignment to a
  // local variable is followed; a subroutine call is not run.
  Matches attached(Matches matches, std::span<const Expression* const> items) {
    for (const auto* item : items) {
      Matches next;
      for (auto& match : matches) {
        if (match.empty) {
          next.push_back(std::move(match));
        } else {
          assign(*item, std::move(match), next);
        }
      }
      matches = std::move(next);
    }
    return matches;
  }

  void assign(const Expression& item, Match match, Matches& out) {
    const Expression* written = &item;
    while (written->kind == ExpressionKind::Conversion) {
      written = &written->as<slang::ast::ConversionExpression>().operand();
    }
    if (written->kind == ExpressionKind::Call) {
      // A call that comes with a match is run after it, as an action block
      // is, and gives nothing back to the property (IEEE 1800-2017, 16.11):
      // a system task that only writes a message is not run, and the run
      // says so.
      const auto& call = written->as<slang::ast::CallExpression>();
      if (!writesAMessage(call, true) && !onlyWritesMessages(call)) {
        throw Unsupported{"a subroutine call on a match of a sequence, other "
                          "than a system task that only writes a message"};
      }
      if (!looking_) {
        compiler_.callsNotRun.insert(std::string(call.getSubroutineName()));
      }
      out.push_back(std::move(match));
      return;
    }
    const Expression* target = nullptr;
    Named named;
    // A compound assignment and a step read the variable they write.
    bool reads = true;
    if (written->kind == ExpressionKind::Assignment) {
      const auto& assignment = written->as<slang::ast::AssignmentExpression>();
      target = &assignment.left();
      reads = assignment.isCompound();
      namedBy(assignment.right(), named);
    } else if (written->kind == ExpressionKind::UnaryOp) {
      target = &written->as<slang::ast::UnaryExpression>().operand();
    }
    const Expression* whole = target != nullptr ? &wholeOf(*target) : nullptr;
    const slang::ast::Symbol* variable =
        whole != nullptr ? whole->getSymbolReference() : nullptr;
    if (variable == nullptr || variable->kind != SymbolKind::LocalAssertionVar) {
      throw Unsupported{"a match item that assigns no local variable"};  // LCOV_EXCL_LINE
    }
    const size_t width = widthOf(variable->as<slang::ast::ValueSymbol>());
    if (target != whole) {
      // A part of it: the rest is kept.
      namedBy(*target, named);
    } else if (reads && std::find(named.locals.begin(), named.locals.end(),
                                  variable) == named.locals.end()) {
      named.locals.push_back(variable);
    }
    give(*variable, width, &item, named, std::move(match), out,
         [&](ExpressionCompiler::Values& values) {
           if (values.find(variable) == values.end()) {
             values[variable] = Bits(width, nullptr);
           }
           compiler_.withLocals(values, [&] { compiler_.matchItem(*written); });
           return values[variable];
         });
  }

  // A function of the design that only computes a value: its arguments are
  // inputs, it assigns its own variables only, it does not wait, and it
  // calls nothing but such functions and the system tasks that write a
  // message.
  static bool onlyComputes(const slang::ast::CallExpression& call,
                           std::set<const slang::ast::SubroutineSymbol*>& seen) {
    const auto* const* named =
        std::get_if<const slang::ast::SubroutineSymbol*>(&call.subroutine);
    if (named == nullptr || call.thisClass() != nullptr) {
      return false;
    }
    const auto& function = **named;
    if (function.subroutineKind != slang::ast::SubroutineKind::Function ||
        function.getReturnType().isVoid() ||
        function.flags.has(slang::ast::MethodFlags::DPIImport)) {
      return false;
    }
    for (const auto* argument : function.getArguments()) {
      if (argument->direction != slang::ast::ArgumentDirection::In) {
        return false;
      }
    }
    if (!seen.insert(&function).second) {
      return true;
    }
    bool only = true;
    const auto own = [&](const Expression& target) {
      const auto* symbol = target.getSymbolReference();
      const auto* scope = symbol != nullptr ? symbol->getParentScope() : nullptr;
      while (scope != nullptr && scope->asSymbol().kind != SymbolKind::Subroutine) {
        scope = scope->asSymbol().getParentScope();
      }
      only = only && scope != nullptr;
    };
    function.getBody().visit(slang::ast::makeVisitor(
        [&](auto& visitor, const slang::ast::AssignmentExpression& assignment) {
          only = only && !assignment.isNonBlocking();
          own(assignment.left());
          visitor.visitDefault(assignment);
        },
        [&](auto& visitor, const slang::ast::UnaryExpression& unary) {
          if (slang::ast::OpInfo::isLValue(unary.op)) {
            own(unary.operand());
          }
          visitor.visitDefault(unary);
        },
        [&](auto& visitor, const slang::ast::CallExpression& inner) {
          only = only && (inner.isSystemCall() ? writesAMessage(inner)
                                               : onlyComputes(inner, seen));
          visitor.visitDefault(inner);
        },
        [&](auto&, const slang::ast::TimedStatement&) { only = false; },
        [&](auto&, const slang::ast::WaitStatement&) { only = false; },
        [&](auto&, const slang::ast::EventTriggerStatement&) { only = false; },
        [&](auto&, const slang::ast::ProceduralAssignStatement&) { only = false; },
        [&](auto&, const slang::ast::DisableStatement&) { only = false; }));
    return only;
  }

  // A system task that writes a message and nothing else, with arguments
  // that only read: to the log (IEEE 1800-2017, 21.2.1 and 20.10) or to a
  // file (21.3.2 and 21.3.6). So is one that sets up or steers what a
  // simulation prints as values change (21.2.3) or writes to its waveform
  // file (21.7.1): no value of the design depends on it.
  static bool writesAMessage(const slang::ast::CallExpression& call,
                             bool orEndsTheRun = false) {
    // A task that ends or halts a simulation (IEEE 1800-2017, 20.2 and
    // 20.10). A proof has no end of run: with a match of a sequence the task
    // is not run, as a message is not, and the checks go on after it.
    static const std::set<std::string_view> ending{"$finish", "$stop", "$fatal"};
    static const std::set<std::string_view> tasks{
        "$display",   "$displayb",  "$displayo",  "$displayh",  "$write",
        "$writeb",    "$writeo",    "$writeh",    "$strobe",    "$strobeb",
        "$strobeo",   "$strobeh",   "$info",      "$warning",   "$error",
        "$fdisplay",  "$fdisplayb", "$fdisplayo", "$fdisplayh", "$fwrite",
        "$fwriteb",   "$fwriteo",   "$fwriteh",   "$fstrobe",   "$fstrobeb",
        "$fstrobeo",  "$fstrobeh",  "$fflush",    "$monitor",   "$monitorb",  "$monitoro",
        "$monitorh",  "$monitoron", "$monitoroff", "$fmonitor", "$fmonitorb",
        "$fmonitoro", "$fmonitorh", "$dumpfile",  "$dumpvars",  "$dumpoff",
        "$dumpon",    "$dumpall",   "$dumplimit", "$dumpflush"};
    // A method of a covergroup that gives no value back tells a simulation
    // what to count (IEEE 1800-2017, 19.8 and 19.8.1).
    static const std::set<std::string_view> counting{"sample", "start", "stop",
                                                     "set_inst_name"};
    const slang::ast::Expression* counter = call.thisClass();
    if (counter == nullptr && call.isSystemCall() && !call.arguments().empty()) {
      counter = call.arguments().front();
    }
    const bool counts = counter != nullptr && counter->type->isCovergroup() &&
                        counting.count(call.getSubroutineName()) != 0;
    if (!counts &&
        (!call.isSystemCall() ||
         (tasks.count(call.getSubroutineName()) == 0 &&
          !(orEndsTheRun && ending.count(call.getSubroutineName()) != 0)))) {
      return false;
    }
    bool reads = true;
    for (const auto* argument : call.arguments()) {
      argument->visit(slang::ast::makeVisitor(
          [&](auto& visitor, const slang::ast::AssignmentExpression& assignment) {
            reads = false;
            visitor.visitDefault(assignment);
          },
          [&](auto& visitor, const slang::ast::UnaryExpression& unary) {
            reads = reads && !slang::ast::OpInfo::isLValue(unary.op);
            visitor.visitDefault(unary);
          },
          [&](auto& visitor, const slang::ast::CallExpression& inner) {
            std::set<const slang::ast::SubroutineSymbol*> seen;
            reads = reads && (inner.isSystemCall() || onlyComputes(inner, seen));
            visitor.visitDefault(inner);
          }));
    }
    return reads;
  }

  // A function or a task of the design that does nothing but write
  // messages: its arguments are inputs and only read, and its body has no
  // assignment, no wait and no other call than such a system task.
  static bool onlyWritesMessages(const slang::ast::CallExpression& call) {
    if (call.isSystemCall()) {
      return false;
    }
    const auto& subroutine = *std::get<0>(call.subroutine);
    for (const auto* argument : subroutine.getArguments()) {
      if (argument->direction != slang::ast::ArgumentDirection::In) {
        return false;
      }
    }
    if (subroutine.flags.has(slang::ast::MethodFlags::DPIImport)) {
      return false;
    }
    bool only =
        subroutine.subroutineKind != slang::ast::SubroutineKind::Function ||
        subroutine.getReturnType().isVoid();
    auto reads = slang::ast::makeVisitor(
        [&](auto& visitor, const slang::ast::AssignmentExpression& assignment) {
          only = false;
          visitor.visitDefault(assignment);
        },
        [&](auto& visitor, const slang::ast::UnaryExpression& unary) {
          only = only && !slang::ast::OpInfo::isLValue(unary.op);
          visitor.visitDefault(unary);
        },
        [&](auto&, const slang::ast::CallExpression& inner) {
          only = only && writesAMessage(inner, true);
        },
        [&](auto&, const slang::ast::TimedStatement&) { only = false; },
        [&](auto&, const slang::ast::WaitStatement&) { only = false; },
        [&](auto&, const slang::ast::EventTriggerStatement&) { only = false; },
        [&](auto&, const slang::ast::ProceduralAssignStatement&) { only = false; },
        [&](auto&, const slang::ast::DisableStatement&) { only = false; });
    for (const auto* argument : call.arguments()) {
      argument->visit(reads);
    }
    subroutine.getBody().visit(reads);
    return only;
  }

  static size_t widthOf(const slang::ast::ValueSymbol& variable) {
    return widthOfType(variable.getType());
  }

  // Gives `variable` the value that `compile` returns, at the last tick of
  // `match`. Where a read needs its value at a distance that is not fixed,
  // the match is written once for each value, with the test that the value
  // given is that one.
  template <typename Compile>
  void give(const slang::ast::Symbol& variable, size_t width, const void* site,
            const Named& named, Match match, Matches& out, const Compile& compile) {
    ExpressionCompiler::Values values;
    // What names only constants is one.
    bool constant = !named.others;
    for (const auto* read : named.locals) {
      const LocalValue& value = known(match.locals, *read);
      constant = constant && value.constant;
      if (!looking_ || value.constant) {
        values[read] = compiler_.earlier(value.bits, value.constant ? 0 : value.age);
      }
    }
    // A constant is known while the reads are looked for too: it tells the
    // rounds of a repetition apart.
    Bits bits;
    if (!looking_ || constant) {
      bits = compile(values);
    }
    LocalValue given;
    given.sites = {site};
    if (constant || perValue_.count(site) == 0) {
      given.bits = std::move(bits);
      given.constant = constant;
      given.write = ++writes_;
      match.locals.set(variable, std::move(given));
      out.push_back(std::move(match));
      return;
    }
    if (width >= 8 * sizeof(size_t) - 1 || (size_t{1} << width) > kMaxCopies) {
      throw Unsupported{"local variable `" + std::string(variable.name) + "` of " +
                        std::to_string(width) +
                        " bits read at a distance from its assignment that is "
                        "not fixed: one copy of the property for each of its "
                        "values is more than " + std::to_string(kMaxCopies) +
                        " copies"};
    }
    // A copy stands for a value of 0 and 1 bits.
    if (canBeUnknown(bits)) {
      throw Unsupported{"local variable `" + std::string(variable.name) +
                        "` with a value that can be unknown, read at a distance "
                        "from its assignment that is not fixed"};
    }
    const size_t count = size_t{1} << width;
    grown(count - 1);
    given.constant = true;
    for (size_t number = 0; number < count; ++number) {
      Match copy = match;
      // Two values are equal when each of their bits is (IEEE 1800-2017,
      // 11.4.5): the test is written over the bits, so that what follows
      // the copies decides on as many conditions as the value has bits, not
      // on one for each value.
      BoolExpr* test = looking_ ? nullptr : constTrue();
      std::vector<std::string> tests;
      given.bits.clear();
      for (size_t i = 0; i < width; ++i) {
        const bool one = ((number >> i) & 1) != 0;
        given.bits.push_back(one ? constTrue() : constFalse());
        if (!looking_) {
          BoolExpr* known = bits[i];
          test = andExpr(test, one ? known : notExpr(known));
        }
        const std::string bit = leaf(looking_ ? nullptr : bits[i]);
        tests.push_back(one ? bit : "(not " + bit + ")");
      }
      const std::string written = fold("and", std::move(tests));
      given.write = ++writes_;
      copy.fixed = false;
      if (copy.letter) {
        copy.value = looking_ ? nullptr : andExpr(copy.value, test);
        copy.term = "(and " + copy.term + " " + written + ")";
      } else {
        copy.term = "(concat (0 0 " + copy.term + ") (0 0 " + written + "))";
      }
      copy.guarded = true;
      copy.locals.set(variable, given);
      out.push_back(std::move(copy));
    }
  }

  // Where a named sequence or property begins: its local variables that
  // start with a value have it, the formal arguments first and then the
  // declarations in their order (IEEE 1800-2017, 16.10). One start for each
  // way they are told apart, with the test that tells it.
  Matches started(const slang::ast::AssertionInstanceExpression& instance,
                  const Locals& locals, std::optional<bool> only = std::nullopt) {
    Match start;
    start.letter = true;
    start.value = constTrue();
    start.term = leaf(start.value);
    start.locals = locals;
    Matches starts{std::move(start)};
    for (const bool formals : {true, false}) {
      if (only && *only != formals) {
        continue;
      }
      for (const auto* variable : instance.localVars) {
        if ((variable->formalPort != nullptr) != formals) {
          continue;
        }
        const Expression* given = variable->getInitializer();
        if (formals) {
          const Expression* actual = actualOf(instance, *variable->formalPort);
          const auto direction = variable->formalPort->direction;
          given = direction == slang::ast::ArgumentDirection::In ? actual : nullptr;
          if (direction == slang::ast::ArgumentDirection::InOut) {
            // It begins as the variable it is bound to.
            const slang::ast::Symbol& bound = boundTo(actual);
            for (auto& one : starts) {
              if (const LocalValue* value = one.locals.find(bound)) {
                one.locals.set(*variable, LocalValue(*value));
              }
            }
          }
        }
        if (given == nullptr) {
          continue;
        }
        const size_t width = widthOf(*variable);
        Named named;
        namedBy(*given, named);
        Matches next;
        for (auto& one : starts) {
          give(*variable, width, variable, named, std::move(one), next,
               [&](ExpressionCompiler::Values& values) {
                 Bits bits;
                 const auto compile = [&] {
                   bits = compiler_.valueFor(*variable, *given);
                 };
                 if (values.empty()) {
                   compile();
                 } else {
                   compiler_.withLocals(values, compile);
                 }
                 return bits;
               });
        }
        starts = std::move(next);
      }
    }
    return starts;
  }

  static const Expression* actualOf(
      const slang::ast::AssertionInstanceExpression& instance,
      const slang::ast::AssertionPortSymbol& port) {
    for (const auto& [formal, actual] : instance.arguments) {
      if (formal == &port) {
        const auto* expr = std::get_if<const Expression*>(&actual);
        return expr != nullptr ? *expr : nullptr;
      }
    }
    return nullptr;  // LCOV_EXCL_LINE
  }

  static const slang::ast::Symbol& boundTo(const Expression* actual) {
    const slang::ast::Symbol* symbol =
        actual != nullptr ? actual->getSymbolReference() : nullptr;
    if (symbol == nullptr || symbol->kind != SymbolKind::LocalAssertionVar) {
      throw Unsupported{"a local variable argument bound to no variable"};  // LCOV_EXCL_LINE
    }
    return *symbol;
  }

  // A named sequence, written in place: slang already substituted the
  // actual arguments. Its local variables end with it, but for what an
  // output argument hands to the variable it is bound to.
  Matches instanceOf(const slang::ast::AssertionInstanceExpression& instance,
                     Locals locals, const AssertionExpr* body = nullptr) {
    // The actual argument of a formal one is written where the instance
    // is, not in the body around it.
    const bool actual = instance.symbol.kind == SymbolKind::AssertionPort;
    actuals_ += actual ? 1 : 0;
    Matches matches;
    for (auto& start : started(instance, locals)) {
      for (auto& match : sequence(body != nullptr ? *body : instance.body, start.locals)) {
        if (start.guarded && match.letter) {
          match.value = looking_ ? nullptr : andExpr(start.value, match.value);
          match.term = "(and " + start.term + " " + match.term + ")";
        } else if (start.guarded) {
          match.term = "(concat (0 0 " + start.term + ") (0 0 " + match.term + "))";
        }
        for (const auto* variable : instance.localVars) {
          if (variable->formalPort != nullptr &&
              (variable->formalPort->direction == slang::ast::ArgumentDirection::Out ||
               variable->formalPort->direction ==
                   slang::ast::ArgumentDirection::InOut)) {
            const slang::ast::Symbol& bound =
                boundTo(actualOf(instance, *variable->formalPort));
            if (const LocalValue* value = match.locals.find(*variable)) {
              match.locals.set(bound, LocalValue(*value));
            } else {
              match.locals.erase(bound);
            }
          }
        }
        for (const auto* variable : instance.localVars) {
          match.locals.erase(*variable);
        }
        matches.push_back(std::move(match));
      }
    }
    actuals_ -= actual ? 1 : 0;
    return matches;
  }

  // `triggered` or `matched`, as a whole Boolean, on a named sequence that
  // is given a local variable: null for anything else.
  static const slang::ast::CallExpression* endOfGiven(const Expression& expr) {
    const Expression* whole = &expr;
    while (whole->kind == ExpressionKind::Conversion) {
      whole = &whole->as<slang::ast::ConversionExpression>().operand();
    }
    if (whole->kind != ExpressionKind::Call) {
      return nullptr;
    }
    const auto& call = whole->as<slang::ast::CallExpression>();
    const auto name = call.getSubroutineName();
    if (!call.isSystemCall() || (name != "triggered" && name != "matched") ||
        call.arguments().empty() ||
        call.arguments()[0]->kind != ExpressionKind::AssertionInstance) {
      return nullptr;
    }
    const auto& instance =
        call.arguments()[0]->as<slang::ast::AssertionInstanceExpression>();
    for (const auto& [formal, actual] : instance.arguments) {
      (void)formal;
      const auto* given = std::get_if<const Expression*>(&actual);
      const slang::ast::Symbol* symbol =
          given != nullptr && *given != nullptr ? (*given)->getSymbolReference() : nullptr;
      if (symbol != nullptr && symbol->kind == SymbolKind::LocalAssertionVar) {
        return &call;
      }
    }
    return nullptr;
  }

  // The end point of a named sequence that is given local variables, read
  // as a whole Boolean: they leave it with the values of the match that
  // ends (IEEE 1800-2017, 16.10 and Annex F.6.1). Each way the sequence can
  // match has a detector of its own, and matches that end together with
  // different values go on apart, as the sides of an `or` do. The values
  // that were in reach before are not seen inside.
  Matches endOf(const slang::ast::CallExpression& call, Locals locals) {
    const bool matched = call.getSubroutineName() == "matched";
    Matches matches;
    std::vector<BoolExpr*> around = std::move(leaves);
    leaves.clear();
    try {
      BoolExpr* const clock = compiler_.ticksInForce();
      compiler_.endpoints(
          *call.arguments()[0], *this,
          [&](const slang::ast::AssertionInstanceExpression& instance,
              const AssertionExpr& body, const ExpressionCompiler::Detect& detect) {
            // Another clock, or the wait for the next tick of this one,
            // leaves no number of ticks since an assignment.
            const bool apart = matched || compiler_.ticksInForce() != clock;
            for (auto& way : instanceOf(instance, Locals{}, &body)) {
              if (way.empty) {
                continue;
              }
              Match match;
              match.letter = true;
              match.value = detect(way.term);
              if (matched && !looking_) {
                match.value = compiler_.sinceLastTick(match.value);
              }
              match.locals = locals;
              if (apart) {
                lose(way.locals, Loss{nullptr, true});
              }
              for (auto& [symbol, value] : way.locals.values) {
                match.locals.set(*symbol, std::move(value));
              }
              match.span = 0;
              matches.push_back(std::move(match));
            }
          },
          matched);
    } catch (...) {
      leaves = std::move(around);
      throw;
    }
    leaves = std::move(around);
    if (matches.empty()) {
      Match none;
      none.letter = true;
      none.value = looking_ ? nullptr : constFalse();
      none.locals = std::move(locals);
      none.span = 0;
      matches.push_back(std::move(none));
    }
    grown(matches.size() - 1);
    for (auto& match : matches) {
      match.term = leaf(match.value);
    }
    return matches;
  }

  using Actual = slang::ast::AssertionInstanceExpression::ActualArg;

  // What a local variable tells of an instance: the constant it is, or the
  // assignments that can have given it.
  struct Told {
    const slang::ast::Symbol* symbol = nullptr;
    bool constant = false;
    Bits bits;
    std::vector<const void*> sites;
  };
  using Seen = std::vector<Told>;

  // A named property whose body is being written.
  struct Open {
    const slang::ast::AssertionInstanceExpression* instance = nullptr;
    std::vector<Actual> actuals;
    // How many actual arguments were being written around it.
    size_t depth = 0;
    // Its number as a recursive instance, once it is called.
    std::optional<size_t> number;
    // The ticks of the clock in force where it is written.
    BoolExpr* clock = nullptr;
    // The local variables that it can read where it begins.
    Seen seen;
    // The actual argument of each formal one, when the body is written for
    // other arguments than the ones it was bound with.
    std::vector<Actual> given;
  };

  // The actual argument that a formal argument of an open instance stands
  // for. The ones that a body is written for are those of the formal
  // arguments that are no local variables, in their order.
  static const Actual& argumentOf(const Open& open, size_t index) {
    const auto& bound = open.instance->arguments;
    if (open.given.empty() || std::get<0>(bound[index])->isLocalVar()) {
      return std::get<1>(bound[index]);
    }
    const auto before = std::count_if(
        bound.begin(), bound.begin() + static_cast<std::ptrdiff_t>(index),
        [](const auto& entry) { return !std::get<0>(entry)->isLocalVar(); });
    return open.given[static_cast<size_t>(before)];
  }

  // Whether an expression reads local variables whose values are constants,
  // and nothing else.
  bool fixedBy(const Locals& locals, const Expression& expr) {
    Named named;
    namedBy(expr, named);
    return !named.others && !named.locals.empty() &&
           std::all_of(named.locals.begin(), named.locals.end(),
                       [&](const slang::ast::Symbol* variable) {
                         const LocalValue* value = locals.find(*variable);
                         return value != nullptr && value->constant;
                       });
  }

  // What an instance of a named property can read of the local variables
  // where it begins: those that its arguments name, and its local variable
  // formal arguments, which `locals` has with their start values.
  Seen seenBy(const slang::ast::AssertionInstanceExpression& instance,
              const std::vector<Actual>& actuals, const Locals& locals) {
    Named named;
    for (const Actual& actual : actuals) {
      std::visit(
          [&](const auto* given) {
            using Given = std::remove_cv_t<std::remove_pointer_t<decltype(given)>>;
            if constexpr (!std::is_same_v<Given, slang::ast::TimingControl>) {
              if (given != nullptr) {
                namedBy(*given, named);
              }
            }
          },
          actual);
    }
    Seen seen;
    const auto tell = [&](const slang::ast::Symbol& as, const slang::ast::Symbol& variable) {
      const LocalValue* value = locals.find(variable);
      if (value == nullptr) {
        return;
      }
      if (value->lost) {
        value = &known(locals, variable);
      }
      seen.push_back({&as, value->constant, value->constant ? value->bits : Bits{},
                      value->sites});
    };
    for (const auto* variable : named.locals) {
      tell(*variable, *variable);
    }
    for (const auto* variable : instance.localVars) {
      if (variable->formalPort != nullptr) {
        tell(*variable->formalPort, *variable);
      }
    }
    return seen;
  }

  static bool sameSeen(const Seen& a, const Seen& b) {
    return std::equal(a.begin(), a.end(), b.begin(), b.end(),
                      [](const Told& left, const Told& right) {
                        return left.symbol == right.symbol && left.constant &&
                               right.constant && left.bits == right.bits;
                      });
  }

  // The innermost instance of a recursive property, which comes without a
  // body. Where no local variable tells the instances apart it is the
  // instance with its arguments that is being written. Otherwise it is the
  // instance that this same call made, one level out, begun again: there
  // the arguments are written over the local variables of the property
  // around it, which now have the values that the local variables of this
  // one have at the call. Where that instance has other arguments than the
  // call, its body is written for the ones of the call.
  std::string called(const slang::ast::AssertionInstanceExpression& call,
                     const Locals& locals) {
    std::vector<const slang::syntax::SyntaxNode*> values;
    const std::vector<Actual> actuals = actualsOfCall(call, &values);
    const auto& ports = call.symbol.as<slang::ast::PropertySymbol>().ports;
    bool told = std::any_of(ports.begin(), ports.end(),
                            [](const auto* port) { return port->isLocalVar(); });
    const auto same = [&](const Open& open) {
      return &open.instance->symbol == &call.symbol &&
             std::equal(actuals.begin(), actuals.end(), open.actuals.begin(),
                        open.actuals.end(), sameActual);
    };
    for (auto open = open_.rbegin(); open != open_.rend() && !told; ++open) {
      if (!same(*open) || open->clock != compiler_.ticksInForce()) {
        continue;
      }
      if (!open->seen.empty()) {
        told = true;
        break;
      }
      if (!open->number) {
        open->number = recursions_++;
      }
      return "(call " + std::to_string(*open->number) + ")";
    }
    if (!told) {
      told = std::any_of(open_.begin(), open_.end(), [&](const Open& open) {
        return &open.instance->symbol == &call.symbol && !open.seen.empty();
      });
    }
    const auto made = std::find_if(open_.rbegin(), open_.rend(), [&](const Open& open) {
      return open.instance->syntax == call.syntax && same(open);
    });
    if (!told) {
      return writtenFor(call, actuals, locals);
    }
    const auto& within = *open_.back().instance;
    const auto* const body =
        made != open_.rend() ? made->instance : madeBy(call, within);
    if (body == nullptr) {
      throw Unsupported{kRecursiveLocals};
    }
    const auto& instance = *body;
    // Where it was bound with other arguments than the ones of the call, its
    // body is written for those.
    const std::vector<ExpressionCompiler::Exchanged> places =
        exchangedIn(instance, actuals);
    const auto outer = around_.find(&instance);
    if (outer == around_.end() || outer->second == &within ||
        &outer->second->symbol != &within.symbol ||
        outer->second->localVars.size() != within.localVars.size() ||
        outer->second->arguments.size() != within.arguments.size()) {
      throw Unsupported{kRecursiveLocals};  // LCOV_EXCL_LINE
    }
    // A local variable formal argument begins with the value that its actual
    // argument has where the call stands (IEEE 1800-2017, 16.8.2). The
    // instance that begins again has that argument as the property around
    // it bound it, so a formal argument that it names has to stand for the
    // same there as here.
    std::set<std::string_view> moved;
    for (size_t i = 0; i < within.arguments.size(); ++i) {
      const auto* formal = std::get<0>(within.arguments[i]);
      if (!formal->isLocalVar() &&
          !sameActual(argumentOf(open_.back(), i),
                      std::get<1>(outer->second->arguments[i]))) {
        moved.insert(formal->name);
      }
    }
    if (std::any_of(values.begin(), values.end(),
                    [&](const auto* value) { return names(*value, moved); })) {
      throw Unsupported{kMovedValue};
    }
    Locals given = locals;
    for (size_t i = 0; i < within.localVars.size(); ++i) {
      const auto& as = *outer->second->localVars[i];
      if (const LocalValue* value = locals.find(*within.localVars[i])) {
        given.set(as, LocalValue(*value));
      } else {
        given.erase(as);
      }
    }
    for (const auto* own : within.localVars) {
      given.erase(*own);
    }
    for (const auto* own : instance.localVars) {
      given.erase(*own);
    }
    return named(
        instance, given,
        [&](const Locals& inside) { return property(instance.body, inside); },
        places.empty() ? nullptr : &actuals, places.empty() ? nullptr : &places);
  }

  // The instance that a call made, when the property around the call was
  // made by another call of the same declaration: a property with several
  // instances of itself, as the standard prints one (IEEE 1800-2017,
  // 16.12.17). It stands in the body of the property around that one, which
  // is the same declaration, bound once for each of its calls.
  const slang::ast::AssertionInstanceExpression* madeBy(
      const slang::ast::AssertionInstanceExpression& call,
      const slang::ast::AssertionInstanceExpression& within) {
    const auto around = around_.find(&within);
    if (around == around_.end()) {
      return nullptr;
    }
    const slang::ast::AssertionInstanceExpression* found = nullptr;
    auto calls = slang::ast::makeVisitor([&](auto& self, const auto& item) {
      using Item = std::decay_t<decltype(item)>;
      if constexpr (std::is_same_v<Item, slang::ast::AssertionInstanceExpression>) {
        // What another instance holds is no call of this body.
        if (found == nullptr && item.syntax == call.syntax &&
            &item.symbol == &call.symbol && !item.isRecursiveProperty) {
          found = &item;
        }
      } else {
        self.visitDefault(item);
      }
    });
    around->second->body.visit(calls);
    if (found != nullptr) {
      around_.emplace(found, around->second);
    }
    return found;
  }

  // An instance of a recursive property that comes without a body, with
  // arguments that no instance around it has. An instance stands for the
  // declaration with each reference to a formal argument replaced by its
  // actual argument (IEEE 1800-2017, Annex F.4.1.1, flatten_property), at
  // every depth of a recursion too (Annex F.7, the k-fold approximations).
  // The body of the instance around the call is that declaration, bound for
  // other actual arguments: it is written again, with each reference to a
  // formal argument read as the argument given now. An argument of a
  // recursive instance is a formal argument of the property around it or
  // names none of them (Annex F.7, restriction 4), so the instances are
  // finitely many, and one with the arguments of an instance around it
  // comes back.
  //
  // The rewriting casts an actual argument to its own type, or to the type
  // of a typed formal argument. The body holds the second cast around each
  // reference, and the first one changes nothing as long as an argument is
  // read as another one of its type. A constant is not exchanged: a delay
  // or a count that reads it was fixed when the body was bound. Neither is
  // an argument that is used in a clock or given on to another named
  // sequence or property or to a `let`, which read it apart from the body.
  std::string writtenFor(const slang::ast::AssertionInstanceExpression& call,
                         const std::vector<Actual>& actuals, const Locals& locals) {
    const auto& instance = *open_.back().instance;
    const auto& ports = call.symbol.as<slang::ast::PropertySymbol>().ports;
    if (&instance.symbol != &call.symbol || actuals.size() != ports.size() ||
        instance.arguments.size() != ports.size()) {
      throw Unsupported{kOtherArguments};
    }
    if (open_.size() >= kMaxNested) {
      throw Unsupported{"a recursive property with more than " +
                        std::to_string(kMaxNested) +
                        " instances inside one another"};
    }
    const std::vector<ExpressionCompiler::Exchanged> places =
        exchangedIn(instance, actuals);
    if (places.empty()) {
      throw Unsupported{kOtherArguments};  // LCOV_EXCL_LINE
    }
    // A variable that the body declares is a new one in each instance
    // (IEEE 1800-2017, 16.10).
    Locals fresh = locals;
    for (const auto* own : instance.localVars) {
      fresh.erase(*own);
    }
    return named(
        instance, fresh,
        [&](const Locals& inside) { return property(instance.body, inside); },
        &actuals, &places);
  }

  // The places in the body of an instance where a formal argument is written
  // that now stands for another actual argument than the one the body was
  // bound with. `actuals` has the arguments of now for the formal arguments
  // that are no local variables, in their order.
  std::vector<ExpressionCompiler::Exchanged> exchangedIn(
      const slang::ast::AssertionInstanceExpression& instance,
      const std::vector<Actual>& actuals) {
    const auto& ports = instance.symbol.as<slang::ast::PropertySymbol>().ports;
    if (instance.arguments.size() != ports.size()) {
      throw Unsupported{kOtherArguments};  // LCOV_EXCL_LINE
    }
    const auto plain = [](const Actual& actual) -> const Expression* {
      const auto* const* expr = std::get_if<const Expression*>(&actual);
      return expr != nullptr ? *expr : nullptr;
    };
    std::vector<ExpressionCompiler::Exchanged> table;
    std::vector<std::string_view> names;
    size_t next = 0;
    for (size_t i = 0; i < ports.size(); ++i) {
      if (ports[i]->isLocalVar()) {
        continue;
      }
      const Actual& bound = std::get<1>(instance.arguments[i]);
      if (std::get<0>(instance.arguments[i]) != ports[i] || next == actuals.size()) {
        throw Unsupported{kOtherArguments};  // LCOV_EXCL_LINE
      }
      const Actual& actual = actuals[next++];
      if (sameActual(bound, actual)) {
        continue;
      }
      const Expression* was = plain(bound);
      const Expression* now = plain(actual);
      if (was == nullptr || now == nullptr || !was->type->isMatching(*now->type) ||
          compiler_.isConstant(*was) || compiler_.isConstant(*now)) {
        throw Unsupported{kExchangedArguments};
      }
      // The cast to a wider type of the formal argument evaluates the
      // argument in that type, which the body does for the argument it was
      // bound with only.
      const auto& type = ports[i]->declaredType.getType();
      if (type.isIntegral() && type.getBitWidth() > now->type->getBitWidth() &&
          ExpressionCompiler::takesContext(*now)) {
        throw Unsupported{kExchangedArguments};
      }
      table.push_back({slang::SourceRange(), was, now});
      names.push_back(ports[i]->name);
    }
    if (table.empty()) {
      return {};
    }
    const auto* declaration = instance.symbol.getSyntax();
    if (declaration == nullptr) {
      throw Unsupported{kOtherArguments};  // LCOV_EXCL_LINE
    }
    // One entry for each place where the name of such a formal argument is
    // written in the body of the declaration.
    std::vector<ExpressionCompiler::Exchanged> places;
    const auto collect = [&](const auto& self,
                             const slang::syntax::SyntaxNode& node) -> void {
      for (size_t i = 0; i < node.getChildCount(); ++i) {
        if (const auto* child = node.childNode(i)) {
          if (child->kind != slang::syntax::SyntaxKind::AssertionItemPortList) {
            self(self, *child);
          }
          continue;
        }
        const auto token = node.childToken(i);
        if (token.kind != slang::parsing::TokenKind::Identifier) {
          continue;
        }
        for (size_t entry = 0; entry < table.size(); ++entry) {
          if (token.valueText() == names[entry]) {
            places.push_back({token.range(), table[entry].bound, table[entry].given});
          }
        }
      }
    };
    collect(collect, *declaration);
    const auto at = [&](slang::SourceRange range) {
      return std::any_of(places.begin(), places.end(),
                         [&](const auto& place) { return place.at == range; });
    };
    // A reference that is given on to another named sequence or property is
    // bound again there, where its place is no longer the one of the name,
    // and a clock is read where it comes into force. One that is given to a
    // `let` leaves no expression at the place of the name.
    bool apart = false;
    size_t outside = 0;
    std::vector<slang::SourceRange> read;
    std::vector<slang::SourceRange> given;
    auto reads = slang::ast::makeVisitor([&](auto& self, const auto& item) {
      using Item = std::decay_t<decltype(item)>;
      if constexpr (std::is_base_of_v<Expression, Item>) {
        apart = apart || (outside != 0 && at(item.sourceRange));
        read.push_back(item.sourceRange);
      }
      if constexpr (std::is_same_v<Item, slang::ast::AssertionInstanceExpression>) {
        if (item.syntax != nullptr) {
          given.push_back(item.syntax->sourceRange());
        }
        ++outside;
        for (const auto& [formal, actual] : item.arguments) {
          (void)formal;
          std::visit(
              [&](const auto* argument) {
                if (argument != nullptr) {
                  argument->visit(self);
                }
              },
              actual);
        }
        --outside;
      }
      if constexpr (std::is_base_of_v<slang::ast::TimingControl, Item>) {
        ++outside;
        self.visitDefault(item);
        --outside;
      } else {
        self.visitDefault(item);
      }
    });
    instance.body.visit(reads);
    for (const auto* variable : instance.localVars) {
      // The start value of a variable that the body declares.
      if (const Expression* start = variable->getInitializer();
          start != nullptr && variable->formalPort == nullptr) {
        start->visit(reads);
      }
    }
    for (const auto& place : places) {
      apart = apart ||
              (std::find(read.begin(), read.end(), place.at) == read.end() &&
               std::none_of(given.begin(), given.end(), [&](const auto& range) {
                 return range.contains(place.at.start());
               }));
    }
    if (apart) {
      throw Unsupported{kExchangedArguments};
    }
    return places;
  }

  static constexpr const char* kExchangedArguments =
      "a recursive property whose instances exchange arguments that are not "
      "values of one type: a constant, a sequence, a property, an event, "
      "values of different types, an operator given to a wider formal "
      "argument, or an argument that is used in a clock or given on to "
      "another named sequence or property or to a `let`";

  static constexpr const char* kMovedValue =
      "a local variable argument of a recursive property whose value names a "
      "formal argument that does not stand for the same in every instance";

  static constexpr const char* kOtherArguments =
      "a recursive property whose innermost instance has arguments that no "
      "instance around it has, or that are not given in order, or is under a "
      "clock that no instance around it is under";

  static bool sameActual(const Actual& a, const Actual& b) {
    return std::visit(
        [](const auto* left, const auto* right) {
          if constexpr (std::is_same_v<decltype(left), decltype(right)>) {
            return left != nullptr && right != nullptr &&
                   left->isEquivalentTo(*right);
          } else {
            return false;
          }
        },
        a, b);
  }

  static bool names(const slang::syntax::SyntaxNode& node,
                    const std::set<std::string_view>& formals) {
    for (size_t i = 0; i < node.getChildCount(); ++i) {
      if (const auto* child = node.childNode(i)) {
        if (names(*child, formals)) {
          return true;
        }
      } else if (const auto token = node.childToken(i);
                 token.kind == slang::parsing::TokenKind::Identifier &&
                 formals.count(token.valueText()) != 0) {
        return true;
      }
    }
    return false;
  }

  // The actual arguments of the innermost instance of a recursive property,
  // which slang leaves as they are written. In a recursive instance an
  // argument is a formal argument of the property it is written in, or it
  // names none of them (IEEE 1800-2017, 16.12.17, restriction 4). The first
  // is the actual argument of the property around the instance. The second
  // is the same expression in every copy: where the property around was
  // made by this same instance, it is the argument that one has.
  std::vector<Actual> actualsOfCall(
      const slang::ast::AssertionInstanceExpression& call,
      std::vector<const slang::syntax::SyntaxNode*>* values = nullptr) const {
    using namespace slang::syntax;
    const auto& ports = call.symbol.as<slang::ast::PropertySymbol>().ports;
    std::vector<Actual> result;
    if (ports.empty()) {
      return result;
    }
    // The call may stand in parentheses.
    const SyntaxNode* invocation = call.syntax;
    while (invocation != nullptr &&
           invocation->kind == SyntaxKind::ParenthesizedExpression) {
      invocation = invocation->as<ParenthesizedExpressionSyntax>().expression;
    }
    const ArgumentListSyntax* list =
        invocation != nullptr && invocation->kind == SyntaxKind::InvocationExpression
            ? invocation->as<InvocationExpressionSyntax>().arguments
            : nullptr;
    if (open_.empty() || open_.back().depth != actuals_ || list == nullptr ||
        list->parameters.size() != ports.size()) {
      throw Unsupported{kOtherArguments};
    }
    const auto& around = *open_.back().instance;
    std::set<std::string_view> formals;
    for (const auto& [formal, actual] : around.arguments) {
      (void)actual;
      formals.insert(formal->name);
    }
    // An actual argument is bound to its formal argument by position or by
    // name (IEEE 1800-2017, 16.8 and 16.12).
    std::vector<const SyntaxNode*> bound(ports.size(), nullptr);
    for (size_t i = 0; i < ports.size(); ++i) {
      const ArgumentSyntax* argument = list->parameters[i];
      size_t port = i;
      const SyntaxNode* expr = nullptr;
      if (argument->kind == SyntaxKind::OrderedArgument) {
        expr = argument->as<OrderedArgumentSyntax>().expr;
      } else if (argument->kind == SyntaxKind::NamedArgument) {
        const auto& named = argument->as<NamedArgumentSyntax>();
        port = static_cast<size_t>(
            std::find_if(ports.begin(), ports.end(),
                         [&](const auto* formal) {
                           return formal->name == named.name.valueText();
                         }) -
            ports.begin());
        expr = named.expr;
      }
      if (expr == nullptr || port == ports.size() || bound[port] != nullptr) {
        throw Unsupported{kOtherArguments};
      }
      bound[port] = expr;
    }
    for (size_t i = 0; i < ports.size(); ++i) {
      if (ports[i]->isLocalVar()) {
        // It begins with a value of its own in each instance: any
        // expression may give it (IEEE 1800-2017, 16.12.17, restriction 4).
        if (values != nullptr) {
          values->push_back(bound[i]);
        }
        continue;
      }
      const SyntaxNode* written = bound[i];
      // What slang takes for an argument that is a formal one.
      const ExpressionSyntax* plain = nullptr;
      if (written->kind == SyntaxKind::SimplePropertyExpr) {
        const SequenceExprSyntax* sequence =
            written->as<SimplePropertyExprSyntax>().expr;
        if (sequence->kind == SyntaxKind::SimpleSequenceExpr &&
            sequence->as<SimpleSequenceExprSyntax>().repetition == nullptr) {
          plain = sequence->as<SimpleSequenceExprSyntax>().expr;
        }
      }
      while (plain != nullptr && plain->kind == SyntaxKind::ParenthesizedExpression) {
        plain = plain->as<ParenthesizedExpressionSyntax>().expression;
      }
      const std::string_view name =
          plain != nullptr && plain->kind == SyntaxKind::IdentifierName
              ? plain->as<IdentifierNameSyntax>().identifier.valueText()
              : std::string_view();
      const auto passed =
          std::find_if(around.arguments.begin(), around.arguments.end(),
                       [&](const auto& entry) {
                         return std::get<0>(entry)->name == name;
                       });
      // A local variable formal argument that is given on is the variable
      // itself: in the instance that this call made, it is the one of the
      // property around, which has the value of now when that instance
      // begins again.
      const bool variable = !name.empty() && passed != around.arguments.end() &&
                            std::get<0>(*passed)->isLocalVar();
      if (!name.empty() && passed != around.arguments.end() && !variable) {
        result.push_back(argumentOf(
            open_.back(), static_cast<size_t>(passed - around.arguments.begin())));
      } else if ((variable || !names(*written, formals)) &&
                 call.syntax == around.syntax && i < around.arguments.size() &&
                 std::get<0>(around.arguments[i]) == ports[i]) {
        result.push_back(argumentOf(open_.back(), i));
      } else {
        throw Unsupported{kOtherArguments};
      }
    }
    return result;
  }

  ExpressionCompiler& compiler_;
  std::vector<Open> open_;
  // For an instance of a named property, the instance whose body it is
  // written in.
  std::map<const slang::ast::AssertionInstanceExpression*,
           const slang::ast::AssertionInstanceExpression*> around_;
  size_t recursions_ = 0;
  // How many actual arguments are being written.
  size_t actuals_ = 0;
  // Set while the reads of the local variables are looked for, and whether
  // that found something new to write apart.
  bool looking_ = false;
  bool changed_ = false;
  // Set while the reads are looked for, once a value was newly told apart
  // by one copy for each value.
  bool apart_ = false;
  // The windows, repetitions and `or` to write once for each length or
  // side, and the assignments to write once for each value.
  std::set<const void*> split_;
  std::set<const void*> perValue_;
  // The copies and the assignments of this writing so far.
  size_t copies_ = 0;
  size_t writes_ = 0;
  // The rounds of repetitions being written: the values in reach where each
  // begins, and the variables whose value from before it is read.
  struct Round {
    const Locals* begun = nullptr;
    std::set<const slang::ast::Symbol*> read;
  };
  std::vector<Round> rounds_;
  // How many parts under another clock were written.
  size_t otherClocks_ = 0;
};

// seq.triggered: 1 in a step where a match of the sequence ends, whenever it
// began (IEEE 1800-2017, Annex F, F.6.1). The sequence is followed from
// every tick of the property clock on, as a sequence in the conditional mode
// of M. Boule and Z. Zilic, ASP-DAC 2007 (definition 2).
BoolExpr* ExpressionCompiler::endpoint(const Expression& sequence, bool crossing) {
  Transcriber transcriber(*this);
  BoolExpr* value = nullptr;
  endpoints(sequence, transcriber,
            [&](const slang::ast::AssertionInstanceExpression& instance,
                const AssertionExpr& body, const Detect& detect) {
              value = detect(transcriber.ended(instance, body));
            },
            crossing);
  return value;
}

void ExpressionCompiler::endpoints(const Expression& sequence, Transcriber& transcriber,
                                   const Ways& ways, bool crossing) {
  if (disabling_ || conditioning_) {
    // Neither a disable condition nor the condition of a clocking event
    // takes the clock of the property: the standard asks for a sequence
    // with a clocking event of its own there (IEEE 1800-2017, 16.13.6 with
    // 16.9.3). It is followed on that event, in every step as in the body.
    // Where a step of the model is a tick of the clock of the property, the
    // clock of the sequence can be that one.
    if (sequence.kind != ExpressionKind::AssertionInstance ||
        (sequence.as<slang::ast::AssertionInstanceExpression>().body.kind !=
             AssertionExprKind::Clocking &&
         clockOfDeclaringBlock(
             sequence.as<slang::ast::AssertionInstanceExpression>()) == nullptr)) {
      throw Unsupported{"`triggered` outside the body of the property, on a "
                        "sequence without a clocking event of its own, which "
                        "the standard asks for there (IEEE 1800-2017, 16.9.3)"};
    }
    const bool disabling = std::exchange(disabling_, false);
    const bool conditioning = std::exchange(conditioning_, false);
    const auto* const event = std::exchange(event_, tick_ ? nullptr : disableClock_);
    ownClock_ = true;
    endpoints(sequence, transcriber, ways, crossing);
    ownClock_ = false;
    event_ = event;
    disabling_ = disabling;
    conditioning_ = conditioning;
    return;
  }
  // Read by a statement of a block of a checker: the sequence is followed
  // as in the body of a property, on sampled values.
  const bool ofBlock = !inBody_ && !ownClock_;
  if (ofBlock && !blockEndPoints_) {
    throw Unsupported{"`triggered` outside the body of the property" + outside_};
  }
  if (sequence.kind != ExpressionKind::AssertionInstance) {
    throw Unsupported{"`triggered` on something else than a named sequence"};  // LCOV_EXCL_LINE
  }
  const auto& instance = sequence.as<slang::ast::AssertionInstanceExpression>();
  // The detector of what is written, under the ticks it is followed on.
  const auto detect = [&](const std::string& gate, const std::string& written) {
    if (transcriber.looking()) {
      return static_cast<BoolExpr*>(nullptr);
    }
    std::string problem = "no detector is available";
    BoolExpr* value = endpoint_ ? endpoint_(gate.empty() ? written : gate + written + ")",
                                            transcriber.leaves, problem)
                                : nullptr;
    if (value == nullptr) {
      throw Unsupported{"`triggered` on a sequence that cannot be followed: " +
                        problem};
    }
    return value;
  };
  // What the sequence reads is read in its body and on its clock: the clock
  // of its own is for this instance only.
  const bool own = std::exchange(ownClock_, false);
  const bool inBody = std::exchange(inBody_, true);
  const bool immediate = std::exchange(immediate_, immediate_ && !ofBlock);
  const auto* const afterEdge =
      std::exchange(afterEdge_, ofBlock ? nullptr : afterEdge_);
  const auto* const event = event_;
  const auto leave = [&] {
    ownClock_ = own;
    inBody_ = inBody;
    immediate_ = immediate;
    afterEdge_ = afterEdge;
    event_ = event;
  };
  const AssertionExpr* body = &instance.body;
  // The clocking event of the sequence: the one written in front of it, or
  // the one of the clocking block that declares it, which is read as though
  // it were written there (IEEE 1800-2017, 16.16, rule b).
  const slang::ast::TimingControl* const written =
      body->kind == AssertionExprKind::Clocking
          ? &body->as<slang::ast::ClockingAssertionExpr>().clocking
          : clockOfDeclaringBlock(instance);
  if (written != nullptr) {
    const AssertionExpr& inner =
        body->kind == AssertionExprKind::Clocking
            ? body->as<slang::ast::ClockingAssertionExpr>().expr
            : *body;
    if (!isPropertyClock(*written, own)) {
      // The sequence is followed on its own clock. In the body of a
      // property that clock is the one in force where `triggered` is read
      // (IEEE 1800-2017, 16.9.11 and 16.13.5): `matched` is what reads an
      // end point from another clock.
      const bool same = !crossing && !own;
      BoolExpr* const inForce = gate_;
      underClock(*written, [&](BoolExpr* ticks, bool endless) {
        if (same && ticks != inForce) {
          throw Unsupported{"`triggered` on a sequence whose clocking event is "
                            "not the one in force where it is read, which the "
                            "standard does not allow (IEEE 1800-2017, 16.13.5); "
                            "`matched` reads an end point from another clock"};
        }
        ways(instance, inner, [&](const std::string& text) {
          return detect(std::string(endless ? "(clock_edge " : "(clock_iff ") +
                            transcriber.leaf(ticks) + " ",
                        text);
        });
        return 0;
      });
      leave();
      return;
    }
    body = &inner;
    if (own) {
      event_ = &resolved(*written).as<slang::ast::SignalEventControl>();
    }
  }
  ways(instance, *body, [&](const std::string& written) {
    return detect(gate_ != constTrue()
                      ? std::string(tick_ ? "(clock_edge " : "(clock_iff ") +
                            transcriber.leaf(gate_) + " "
                      : std::string(),
                  written);
  });
  leave();
}

// Finds a statement of a procedural block, with the statements around it
// from the body of the block inwards.
struct SiteVisitor {
  const slang::ast::Statement* sought = nullptr;
  bool found = false;
  std::vector<const slang::ast::Statement*> around;
  std::vector<const slang::ast::Statement*> open;

  template <typename T>
  void visit(const T& statement) {
    if constexpr (std::is_same_v<T, slang::ast::Statement>) {
      statement.visit(*this);
    } else {
      if (static_cast<const slang::ast::Statement*>(&statement) == sought) {
        found = true;
        around = open;
      }
      if constexpr (requires { statement.visitStmts(*this); }) {
        open.push_back(&statement);
        statement.visitStmts(*this);
        open.pop_back();
      }
    }
  }
};

using Names = std::unordered_set<const slang::ast::Symbol*>;

// The variables and nets that `node` names, with or without those that only
// its assertion statements name.
template <typename Node>
void collectNamed(const Node& node, Names& names, bool assertions = true) {
  node.visit(slang::ast::makeVisitor(
      [&](auto& visitor, const slang::ast::ConcurrentAssertionStatement& inner) {
        if (assertions) {
          visitor.visitDefault(inner);
        }
      },
      [&](auto& visitor, const slang::ast::ImmediateAssertionStatement& inner) {
        if (assertions) {
          visitor.visitDefault(inner);
        }
      },
      [&](auto&, const slang::ast::NamedValueExpression& value) {
        names.insert(&value.symbol);
      },
      [&](auto&, const slang::ast::HierarchicalValueExpression& value) {
        names.insert(&value.symbol);
      },
      [&](auto& visitor, const slang::ast::CallExpression& call) {
        // What a called function reads, it reads for its caller.
        if (!call.isSystemCall() && call.subroutine.index() == 0 &&
            names.insert(std::get<0>(call.subroutine)).second) {
          collectNamed(std::get<0>(call.subroutine)->getBody(), names);
        }
        visitor.visitDefault(call);
      }));
}

// The variable of a left side, without the index or the member that selects
// a part of it.
const slang::ast::Expression& wholeOf(const slang::ast::Expression& left) {
  const auto* root = &left;
  for (;;) {
    if (root->kind == slang::ast::ExpressionKind::ElementSelect) {
      root = &root->as<slang::ast::ElementSelectExpression>().value();
    } else if (root->kind == slang::ast::ExpressionKind::RangeSelect) {
      root = &root->as<slang::ast::RangeSelectExpression>().value();
    } else if (root->kind == slang::ast::ExpressionKind::MemberAccess) {
      root = &root->as<slang::ast::MemberAccessExpression>().value();
    } else {
      return *root;
    }
  }
}

// The variables that the action block of an assertion writes, itself or in
// a function or task that it calls, apart from those declared there. The
// block is what a simulation does with the result and is not run here, so
// these keep the values that the rest of the design gives them: the run
// says so for each.
template <typename Assertion>
std::vector<std::string> actionWrites(const Assertion& assertion) {
  Names written;
  Names own;
  Names called;
  const auto collect = [&](const auto& self, const slang::ast::Statement& action) -> void {
    action.visit(slang::ast::makeVisitor(
        [&](auto& visitor, const slang::ast::VariableDeclStatement& declared) {
          own.insert(&declared.symbol);
          visitor.visitDefault(declared);
        },
        [&](auto& visitor, const slang::ast::AssignmentExpression& assignment) {
          collectNamed(wholeOf(assignment.left()), written);
          visitor.visitDefault(assignment);
        },
        [&](auto& visitor, const slang::ast::UnaryExpression& unary) {
          if (slang::ast::OpInfo::isLValue(unary.op)) {
            collectNamed(wholeOf(unary.operand()), written);
          }
          visitor.visitDefault(unary);
        },
        [&](auto& visitor, const slang::ast::CallExpression& call) {
          if (!call.isSystemCall() && call.subroutine.index() == 0 &&
              called.insert(std::get<0>(call.subroutine)).second) {
            self(self, std::get<0>(call.subroutine)->getBody());
          }
          visitor.visitDefault(call);
        }));
  };
  for (const auto* action : {assertion.ifTrue, assertion.ifFalse}) {
    if (action != nullptr) {
      collect(collect, *action);
    }
  }
  std::vector<std::string> names;
  for (const auto* symbol : written) {
    const auto* scope = symbol->getParentScope();
    if (own.count(symbol) == 0 &&
        symbol->kind != slang::ast::SymbolKind::Subroutine &&
        (scope == nullptr ||
         scope->asSymbol().kind != slang::ast::SymbolKind::Subroutine)) {
      names.emplace_back(symbol->name);
    }
  }
  std::sort(names.begin(), names.end());
  return names;
}

// The variables that `statement` assigns: `blocking` gets those of a blocking
// assignment, an increment, a decrement or an argument that a call may write,
// and `nonblocking` those of a nonblocking assignment. A name inside an index
// on the left counts too, which only refuses more. So do the variables that a
// function or task called by the statement assigns; `called` has the ones
// already seen.
void collectAssigned(const slang::ast::Statement& statement,
                     Names& blocking,
                     Names& nonblocking,
                     Names* called = nullptr) {
  Names seen;
  called = called != nullptr ? called : &seen;
  statement.visit(slang::ast::makeVisitor(
      [&](auto& visitor, const slang::ast::AssignmentExpression& assignment) {
        collectNamed(assignment.left(),
                     assignment.isNonBlocking() ? nonblocking : blocking);
        visitor.visitDefault(assignment);
      },
      [&](auto& visitor, const slang::ast::UnaryExpression& unary) {
        if (slang::ast::OpInfo::isLValue(unary.op)) {
          collectNamed(unary.operand(), blocking);
        }
        visitor.visitDefault(unary);
      },
      [&](auto& visitor, const slang::ast::CallExpression& call) {
        if (!call.isSystemCall()) {
          const auto* subroutine = call.subroutine.index() == 0
                                       ? std::get<0>(call.subroutine)
                                       : nullptr;
          if (subroutine != nullptr && called->insert(subroutine).second) {
            collectAssigned(subroutine->getBody(), blocking, nonblocking, called);
          }
          const auto formals =
              subroutine != nullptr
                  ? subroutine->getArguments()
                  : std::span<const slang::ast::FormalArgumentSymbol* const>();
          const auto arguments = call.arguments();
          for (size_t i = 0; i < arguments.size(); ++i) {
            if (i >= formals.size() ||
                formals[i]->direction != slang::ast::ArgumentDirection::In) {
              // The frontend refuses such a call in a block today.
              collectNamed(*arguments[i], blocking);  // LCOV_EXCL_LINE
            }
          }
        }
        visitor.visitDefault(call);
      }));
}

// An immediate assertion, `assert (c)`, `assume (c)` or `cover (c)` in a
// procedural block, also in its deferred forms. It claims that c holds each
// time the block reaches it. A block is run by its clock edge, or by any
// change of what it reads, and it reaches the assertion when the conditions
// of the `if` and `case` statements around it select it. So the claim is
// "reached implies c": at every tick of the clock of the block, or in every
// step for a block without a clock.
//
// The operands are read from the registers and wires of the design, which
// hold what a variable has when the block is done and what a register had
// before the clock edge. That is the value at the assertion unless the block
// itself assigns the variable in between: the block is then followed to the
// assertion, statement by statement (ExpressionCompiler::arrivals).
//
// A concurrent assertion in a block is tried each time the block reaches it,
// on the clock of the block (IEEE 1800-2017, 16.14.6): the conditions around
// it are then the left side of an implication on top of its property.

// One event that wakes a block: the edge, and the signal of the edge when it
// is a variable of one bit, which the block then reads as it is after the
// edge.
struct Wake {
  const slang::ast::SignalEventControl* event = nullptr;
  slang::ast::EdgeKind edge = slang::ast::EdgeKind::None;
  const slang::ast::Symbol* signal = nullptr;
};

// What runs a block.
struct BlockRun {
  // The clock of the block, which an assertion in it takes: the one edge of
  // its event control that it does not read. A clock on both edges of a signal
  // is one event too. Null when the block has none.
  const slang::ast::SignalEventControl* clockEvent = nullptr;
  // The edges at which the assertions of the block are checked: the one of
  // that clock, or each edge of the event control when it gives no one clock.
  std::vector<Wake> wakes;
  // The other edges that wake the block.
  std::vector<const slang::ast::SignalEventControl*> otherEdges;
  // The signals of a list without an edge: the block runs when one changes.
  std::vector<const slang::ast::SignalEventControl*> listed;
  // The block is on the implicit list `@*`.
  bool implicit = false;
  // The block waits for the name of a clocking block, and so reads the values
  // after the clocking event (IEEE 1800-2017, 14.13).
  bool afterEvent = false;

  bool clocked() const { return !wakes.empty(); }
};

// A block without a clock that runs when a signal changes: `always_comb`,
// `always_latch`, `always @*` and `always @(a or b)`.
bool runsOnAChange(const slang::ast::ProceduralBlockSymbol& block,
                   const BlockRun& run) {
  using Kind = slang::ast::ProceduralBlockKind;
  return !run.clocked() &&
         (block.procedureKind == Kind::AlwaysComb ||
          block.procedureKind == Kind::AlwaysLatch || run.implicit ||
          !run.listed.empty());
}

// Whether the module, interface or checker that holds the block has an event
// control on an edge of `signal`: the signal is then one of its clocks.
bool isClock(const slang::ast::Symbol& signal,
             const slang::ast::ProceduralBlockSymbol& block) {
  bool clock = false;
  auto visitor = slang::ast::makeVisitor(
      // The events of a module below are its own.
      [](auto&, const slang::ast::InstanceSymbol&) {},
      [&](auto&, const slang::ast::SignalEventControl& event) {
        clock = clock ||
                (event.edge != slang::ast::EdgeKind::None &&
                 slang::ast::ValueExpressionBase::isKind(event.expr.kind) &&
                 &event.expr.as<slang::ast::ValueExpressionBase>().symbol == &signal);
      });
  const auto* scope = block.getParentScope();
  while (scope != nullptr && scope->asSymbol().kind != SymbolKind::InstanceBody &&
         scope->asSymbol().kind != SymbolKind::CheckerInstanceBody) {
    scope = scope->asSymbol().getParentScope();
  }
  if (scope != nullptr) {
    scope->asSymbol().visit(visitor);
  }
  return clock;
}

// The bodies that `bodyOf` made, for the property that is being read.
thread_local std::unordered_map<const slang::ast::ProceduralBlockSymbol*,
                                const slang::ast::Statement*> madeBodies;

// The body of a procedural block as the property reader follows it. In
// `always begin @(e) s1; s2; end` the statements run at each event `e`, as
// they do in `always @(e) begin s1; s2; end` (IEEE 1800-2017, 9.2.2.1 and
// 9.4.2): the body is read in that form. A body with another wait in it is
// left as it is.
const slang::ast::Statement& bodyOf(
    const slang::ast::ProceduralBlockSymbol& block) {
  using slang::ast::StatementKind;
  const auto& body = block.getBody();
  if (block.procedureKind != slang::ast::ProceduralBlockKind::Always ||
      body.kind != StatementKind::Block) {
    return body;
  }
  const auto& around = body.as<slang::ast::BlockStatement>();
  if (around.blockSymbol != nullptr ||
      around.blockKind != slang::ast::StatementBlockKind::Sequential) {
    return body;
  }
  std::span<const slang::ast::Statement* const> list;
  const slang::ast::Statement* only = &around.body;
  if (around.body.kind == StatementKind::List) {
    list = around.body.as<slang::ast::StatementList>().list;
  } else {
    list = {&only, 1};
  }
  if (list.empty() || list.front()->kind != StatementKind::Timed) {
    return body;
  }
  const auto& first = list.front()->as<slang::ast::TimedStatement>();
  std::vector<const slang::ast::Statement*> rest{&first.stmt};
  rest.insert(rest.end(), list.begin() + 1, list.end());
  bool waits = false;
  auto visitor = slang::ast::makeVisitor(
      [&](auto&, const slang::ast::TimedStatement&) { waits = true; },
      [&](auto&, const slang::ast::WaitStatement&) { waits = true; },
      [&](auto&, const slang::ast::WaitForkStatement&) { waits = true; },
      [&](auto&, const slang::ast::WaitOrderStatement&) { waits = true; });
  for (const auto* statement : rest) {
    statement->visit(visitor);
  }
  if (waits) {
    return body;
  }
  if (rest.size() == 1) {
    return first;
  }
  const slang::ast::Statement*& made = madeBodies[&block];
  if (made == nullptr) {
    auto& compilation = block.getParentScope()->getCompilation();
    const auto kept = compilation.copyFrom(
        std::span<const slang::ast::Statement* const>(rest));
    made = compilation.emplace<slang::ast::TimedStatement>(
        first.timing,
        *compilation.emplace<slang::ast::StatementList>(kept, body.sourceRange),
        body.sourceRange);
  }
  return *made;
}

BlockRun runOf(const slang::ast::ProceduralBlockSymbol& block, bool concurrent);

// The clocking event that `$inferred_clock` stands for in the event control
// of a block of a checker, as the default value of an argument: the clock of
// the procedure that holds the instance of the checker, or else the default
// clocking where the instance stands (IEEE 1800-2017, 17.4). `from` is the
// scope of the block. Null for another event, or without such a clock.
const slang::ast::SignalEventControl* inferredEvent(
    const slang::ast::SignalEventControl& event, const slang::ast::Scope* from) {
  if (event.edge != slang::ast::EdgeKind::None || event.iffCondition != nullptr ||
      event.expr.kind != ExpressionKind::Call) {
    return nullptr;
  }
  const auto& call = event.expr.as<slang::ast::CallExpression>();
  if (!call.isSystemCall() || call.getSubroutineName() != "$inferred_clock") {
    return nullptr;
  }
  const auto* declared = &std::get<1>(call.subroutine).scope->asSymbol();
  const slang::ast::CheckerInstanceBodySymbol* checker = nullptr;
  for (const auto* scope = from; scope != nullptr && checker == nullptr;
       scope = scope->asSymbol().getHierarchicalParent()) {
    if (scope->asSymbol().kind != SymbolKind::CheckerInstanceBody) {
      continue;
    }
    const auto& body = scope->asSymbol().as<slang::ast::CheckerInstanceBodySymbol>();
    if (&scope->asSymbol() == declared || &body.checker == declared) {
      checker = &body;
    }
  }
  if (checker == nullptr || checker->parentInstance == nullptr) {
    return nullptr;
  }
  const auto* outside = checker->parentInstance->getParentScope();
  const slang::ast::SignalEventControl* found = nullptr;
  if (checker->isProcedural) {
    for (const auto* around = outside; around != nullptr;
         around = around->asSymbol().getHierarchicalParent()) {
      for (const auto& holder :
           around->membersOfType<slang::ast::ProceduralBlockSymbol>()) {
        bool holds = false;
        bodyOf(holder).visit(slang::ast::makeVisitor(
            [&](auto& self, const slang::ast::ProceduralCheckerStatement& statement) {
              for (const auto* held : statement.instances) {
                holds = holds || held == checker->parentInstance;
              }
              self.visitDefault(statement);
            }));
        if (holds) {
          const BlockRun held = runOf(holder, true);
          if (runsOnAChange(holder, held)) {
            throw Unsupported{"a concurrent assertion in a block without a "
                              "clock"};
          }
          return held.clockEvent;
        }
      }
    }
    return nullptr;  // LCOV_EXCL_LINE
  }
  if (const auto* inherited =
          outside->getCompilation().getDefaultClocking(*outside);
      inherited != nullptr && inherited->kind == SymbolKind::ClockingBlock) {
    const auto& clocking =
        inherited->as<slang::ast::ClockingBlockSymbol>().getEvent();
    if (clocking.kind == slang::ast::TimingControlKind::SignalEvent) {
      found = &clocking.as<slang::ast::SignalEventControl>();
    }
  }
  if (found == nullptr) {
    return nullptr;
  }
  // The default clocking found can be the inferred one of a checker around.
  if (found->expr.kind == ExpressionKind::Call &&
      found->expr.as<slang::ast::CallExpression>().getSubroutineName() ==
          "$inferred_clock") {
    return inferredEvent(*found, outside);
  }
  return found;
}

BlockRun runOf(const slang::ast::ProceduralBlockSymbol& block, bool concurrent) {
  using slang::ast::EdgeKind;
  using slang::ast::StatementKind;
  using slang::ast::TimingControlKind;
  const auto& body = bodyOf(block);
  const std::string what =
      concurrent ? "a concurrent assertion" : "an immediate assertion";
  // The clock of the block: the one edge of its event control. With more
  // edges, as in `@(posedge clk or negedge rst_n)`, the clock is the one that
  // the block does not read. Without an edge the block has no clock. For a
  // concurrent assertion the edge is one that no statement of the block
  // reads, assertions aside (IEEE 1800-2017, 16.14.6).
  BlockRun run;
  if (body.kind == StatementKind::Timed) {
    const auto& timed = body.as<slang::ast::TimedStatement>();
    // An event without an edge on a clock, as `@(clk)`, is each edge of it
    // (IEEE 1800-2017, 9.4.2).
    std::vector<const slang::ast::SignalEventControl*> edges;
    const auto addEvent = [&](const slang::ast::TimingControl& control) {
      if (control.kind != TimingControlKind::SignalEvent) {
        throw Unsupported{what + " in a block whose event "
                          "control is not a list of signals"};
      }
      const auto* given = &control.as<slang::ast::SignalEventControl>();
      if (const auto* inferred = inferredEvent(*given, block.getParentScope())) {
        given = inferred;
      }
      if (given->edge == EdgeKind::None && given->iffCondition == nullptr &&
          given->expr.kind == ExpressionKind::Call &&
          given->expr.as<slang::ast::CallExpression>().getSubroutineName() ==
              "$global_clock") {
        // The event of the global clocking declaration in force, the
        // nearest one in the scopes around (IEEE 1800-2017, 14.14).
        const slang::ast::TimingControl* global = nullptr;
        for (const slang::ast::Scope* scope = block.getParentScope();
             scope != nullptr && global == nullptr;
             scope = scope->asSymbol().getHierarchicalParent()) {
          for (const auto& declared :
               scope->membersOfType<slang::ast::ClockingBlockSymbol>()) {
            if (declared.isGlobal) {
              global = &declared.getEvent();
              break;
            }
          }
        }
        if (global == nullptr || global->kind != TimingControlKind::SignalEvent) {
          throw Unsupported{what + " in a block on `$global_clock`, where the "
                            "global clocking is not one event of a signal"};
        }
        given = &global->as<slang::ast::SignalEventControl>();
      }
      const auto& event = *given;
      if (const auto* waited = event.expr.getSymbolReference();
          waited != nullptr && waited->kind == SymbolKind::ClockingBlock) {
        // The name stands for its clocking event (IEEE 1800-2017, 14.10),
        // which is the clock of a concurrent assertion in the block (16.14.6).
        // An immediate one is checked when the statement runs (16.3), after
        // that event and between two steps: it is left out.
        const auto& named =
            waited->as<slang::ast::ClockingBlockSymbol>().getEvent();
        if (!concurrent || event.iffCondition != nullptr ||
            named.kind != TimingControlKind::SignalEvent ||
            named.as<slang::ast::SignalEventControl>().edge == EdgeKind::None) {
          throw Unsupported{what + " in a block that waits for a clocking "
                            "block" +
                            (concurrent ? " with `iff`, or for one that is not "
                                          "on an edge of a signal"
                                        : ": it is checked after the clocking "
                                          "event (IEEE 1800-2017, 14.13)")};
        }
        run.afterEvent = true;
        edges.push_back(&named.as<slang::ast::SignalEventControl>());
        return;
      }
      if (event.expr.kind == ExpressionKind::AssertionInstance ||
          event.expr.type->isEvent()) {
        // IEEE 1800-2017, 9.4.2.4: the block waits for the end of a match
        // and goes on after the Observed region, which no step of a proof
        // stands for.
        throw Unsupported{what + " in a block that waits for a sequence or "
                          "for a named event, which controls a process of a "
                          "simulation (IEEE 1800-2017, 9.4.2.4)"};
      }
      const bool listed =
          event.edge == EdgeKind::None &&
          !(event.expr.type->getBitWidth() == 1 &&
            slang::ast::ValueExpressionBase::isKind(event.expr.kind) &&
            isClock(event.expr.as<slang::ast::ValueExpressionBase>().symbol, block));
      (listed ? run.listed : edges).push_back(&event);
    };
    if (timed.timing.kind == TimingControlKind::EventList) {
      for (const auto* event :
           timed.timing.as<slang::ast::EventListControl>().events) {
        addEvent(*event);
      }
    } else if (timed.timing.kind != TimingControlKind::ImplicitEvent) {
      addEvent(timed.timing);
    }
    run.implicit = timed.timing.kind == TimingControlKind::ImplicitEvent;
    if (!run.listed.empty() && !edges.empty() && !concurrent) {
      throw Unsupported{what + " in a block that runs on a "
                        "list of signals without an edge and on an edge"};
    }
    Names read;
    collectNamed(timed.stmt, read, !concurrent);
    const auto isRead = [&](const slang::ast::SignalEventControl* edge) {
      // The name of a clocking block is the clock whatever else the block
      // reads (IEEE 1800-2017, 16.14.6).
      if (run.afterEvent) {
        return false;
      }
      Names named;
      collectNamed(edge->expr, named);
      return std::any_of(named.begin(), named.end(), [&](const auto* name) {
        return read.find(name) != read.end();
      });
    };
    // The edges of a clock are those that the block does not read. A lone
    // edge is the clock of an immediate assertion in any case.
    std::vector<const slang::ast::SignalEventControl*> clocks;
    for (const auto* edge : edges) {
      (isRead(edge) && (concurrent || edges.size() > 1) ? run.otherEdges : clocks)
          .push_back(edge);
    }
    if (clocks.size() == 1) {
      // An assertion takes its clock from an event that names an edge (IEEE
      // 1800-2017, 16.14.6).
      run.clockEvent =
          clocks.front()->edge != EdgeKind::None ? clocks.front() : nullptr;
    } else if (clocks.empty()) {
      // The block reads the signal of each edge. When it is one signal, its
      // edge tells the value that the block reads. Of two signals only the one
      // of the edge is known then: the other can change in the same time step.
      clocks.swap(run.otherEdges);
    }
    const auto signalOf = [](const slang::ast::SignalEventControl& edge) {
      return edge.expr.type->getBitWidth() == 1 &&
                     slang::ast::ValueExpressionBase::isKind(edge.expr.kind)
                 ? &edge.expr.as<slang::ast::ValueExpressionBase>().symbol
                 : nullptr;
    };
    const auto bothEdges = [](const slang::ast::SignalEventControl& edge) {
      return edge.edge == EdgeKind::BothEdges || edge.edge == EdgeKind::None;
    };
    const bool alone =
        !concurrent && edges.size() == 1 && !bothEdges(*edges.front());
    for (const auto* edge : clocks) {
      const auto* signal = signalOf(*edge);
      const bool readsEdge = isRead(edge);
      if (readsEdge && signal == nullptr && !alone) {
        throw Unsupported{what + " in a block that reads the signal of its edge, "
                          "which is not a variable of one bit"};
      }
      if (readsEdge && std::any_of(clocks.begin(), clocks.end(), [&](const auto* other) {
            return signalOf(*other) != signal;
          })) {
        throw Unsupported{what + " in a block on the edges of two signals that it "
                          "reads both"};
      }
      if (bothEdges(*edge) && readsEdge) {
        run.wakes.push_back({edge, EdgeKind::PosEdge, signal});
        run.wakes.push_back({edge, EdgeKind::NegEdge, signal});
      } else {
        run.wakes.push_back(
            {edge, edge->edge == EdgeKind::None ? EdgeKind::BothEdges : edge->edge,
             readsEdge ? signal : nullptr});
      }
    }
  } else if (block.procedureKind == slang::ast::ProceduralBlockKind::Always &&
             !block.isFromAssertion) {
    throw Unsupported{what + " in an always block without an "
                      "event control"};
  }
  if (concurrent && !run.clocked() && !runsOnAChange(block, run) &&
      block.procedureKind != slang::ast::ProceduralBlockKind::Initial) {
    throw Unsupported{"a concurrent assertion in a block without a clock"};
  }
  return run;
}

// How a block reaches one of its statements: the condition that the
// statements around it select it, and what the block still runs after it.
struct BlockReach {
  BoolExpr* reached = constTrue();
  std::vector<const slang::ast::Statement*> later;
};

bool isLoop(const slang::ast::Statement& statement) {
  using slang::ast::StatementKind;
  switch (statement.kind) {
    case StatementKind::ForLoop:
    case StatementKind::ForeachLoop:
    case StatementKind::RepeatLoop:
    case StatementKind::WhileLoop:
    case StatementKind::DoWhileLoop:
    case StatementKind::ForeverLoop:
      return true;
    default:
      return false;
  }
}

// What the block reads to reach a statement: the conditions of the statements
// around it.
std::vector<const Expression*> conditionsOf(
    const std::vector<const slang::ast::Statement*>& around) {
  std::vector<const Expression*> conditions;
  for (const auto* outer : around) {
    if (outer->kind == slang::ast::StatementKind::Conditional) {
      for (const auto& condition :
           outer->as<slang::ast::ConditionalStatement>().conditions) {
        conditions.push_back(condition.expr);
      }
    } else if (outer->kind == slang::ast::StatementKind::Case) {
      const auto& selection = outer->as<slang::ast::CaseStatement>();
      conditions.push_back(&selection.expr);
      for (const auto& group : selection.items) {
        conditions.insert(conditions.end(), group.expressions.begin(),
                          group.expressions.end());
      }
    } else if (outer->kind == slang::ast::StatementKind::ImmediateAssertion) {
      conditions.push_back(
          &outer->as<slang::ast::ImmediateAssertionStatement>().cond);
    }
  }
  return conditions;
}

// Whether the turns of the loops around a statement, or a jump of the block,
// ask to follow the block to it: a loop whose header alone does not give its
// turns, or a statement that leaves a loop or a named block.
bool jumps(const slang::ast::Statement& body,
           const std::vector<const slang::ast::Statement*>& around,
           bool constantTurns) {
  bool leaves = false;
  body.visit(slang::ast::makeVisitor(
      [&](auto&, const slang::ast::DisableStatement&) { leaves = true; }));
  for (const auto* outer : around) {
    if (!isLoop(*outer)) {
      continue;
    }
    leaves = leaves || !constantTurns;
    outer->visit(slang::ast::makeVisitor(
        [&](auto&, const slang::ast::BreakStatement&) { leaves = true; },
        [&](auto&, const slang::ast::ContinueStatement&) { leaves = true; }));
  }
  return leaves;
}

// The automatic variables that a block declares as it runs: no signal of the
// design holds them.
Names declaredIn(const slang::ast::Statement& body) {
  Names declared;
  body.visit(slang::ast::makeVisitor(
      [&](auto&, const slang::ast::VariableDeclStatement& variable) {
        if (ExpressionCompiler::isAutomatic(variable.symbol)) {
          declared.insert(&variable.symbol);
        }
      }));
  return declared;
}

// Whether the block is a procedure of a checker.
bool isOfChecker(const slang::ast::ProceduralBlockSymbol& block) {
  for (const auto* scope = block.getParentScope();
       scope != nullptr && scope->asSymbol().kind != SymbolKind::InstanceBody;
       scope = scope->asSymbol().getParentScope()) {
    if (scope->asSymbol().kind == SymbolKind::CheckerInstanceBody) {
      return true;
    }
  }
  return false;
}

// With `followed` the block is run statement by statement to find when it
// reaches the assertion (ExpressionCompiler::arrivals): the conditions
// around the assertion are not read here.
BlockReach reachOf(const slang::ast::ProceduralBlockSymbol& block,
                   const std::vector<const slang::ast::Statement*>& around,
                   const slang::ast::Statement& statement,
                   ExpressionCompiler& compiler,
                   bool concurrent,
                   bool followed = false) {
  using slang::ast::StatementKind;
  const auto& body = bodyOf(block);
  const std::string what =
      concurrent ? "a concurrent assertion" : "an immediate assertion";
  // The end points of a time step are set in its Observed region, after the
  // blocks of the design have run in it (IEEE 1800-2017, 4.4.2 and 16.13.6):
  // what a statement of a block reads depends on the order of the events
  // inside the time step, which a step of the model does not show.
  // A procedure of a checker runs after them (17.7.3): an immediate
  // assertion of one that waits for one edge of a clock reads them.
  compiler.outside(isOfChecker(block)
                       ? ": a procedure of a checker reads it in an immediate "
                         "assertion, when it waits for one edge of one clock "
                         "alone"
                       : ": a block reads it as it runs, and the end points of "
                         "a time step are set after its blocks have run (IEEE "
                         "1800-2017, 16.13.6)");
  BlockReach reach;

  // reached: the conditions around the assertion select it.
  BoolExpr*& reached = reach.reached;
  // What the block still runs after the assertion.
  auto& later = reach.later;
  for (size_t i = 0; i < around.size(); ++i) {
    const auto* outer = around[i];
    const slang::ast::Statement* inner =
        i + 1 < around.size() ? around[i + 1] : &statement;
    switch (outer->kind) {
      case StatementKind::Block:
        if (outer->as<slang::ast::BlockStatement>().blockKind !=
            slang::ast::StatementBlockKind::Sequential) {
          throw Unsupported{what + " inside a fork"};
        }
        break;
      case StatementKind::List: {
        const auto& list = outer->as<slang::ast::StatementList>().list;
        const auto position = std::find(list.begin(), list.end(), inner);
        if (position != list.end()) {
          later.insert(later.end(), position + 1, list.end());
        }
        break;
      }
      case StatementKind::Conditional: {
        if (followed) {
          break;
        }
        const auto& conditional = outer->as<slang::ast::ConditionalStatement>();
        BoolExpr* taken = compiler.predicate(conditional.conditions);
        reached = andExpr(reached,
                          inner == &conditional.ifTrue ? taken : notExpr(taken));
        break;
      }
      case StatementKind::Case: {
        if (followed) {
          break;
        }
        // The first item that equals the case expression is selected. As in
        // a case property, every expression is compared at the width of the
        // widest one, signed only when all are.
        const auto& selection = outer->as<slang::ast::CaseStatement>();
        std::vector<const Expression*> compared{&selection.expr};
        for (const auto& group : selection.items) {
          compared.insert(compared.end(), group.expressions.begin(),
                          group.expressions.end());
        }
        size_t width = 0;
        bool isSigned = true;
        for (const auto* operand : compared) {
          width = std::max(width, widthOfItem(*operand));
          isSigned = isSigned && operand->type->isSigned();
        }
        // The expressions of a case statement come from slang with one
        // type, each evaluated at that width (IEEE 1800-2017, 12.5.1). Those
        // of `case inside` are each compared as `inside` compares them.
        BoolExpr* earlier = constFalse();
        BoolExpr* selected = nullptr;
        const Bits selector = compiler.compile(selection.expr);
        for (const auto& group : selection.items) {
          BoolExpr* equal = constFalse();
          for (const auto* item : group.expressions) {
            equal = orExpr(equal, compiler.caseItem(selection, selector, *item,
                                                    width, isSigned, isSigned));
          }
          if (group.stmt.get() == inner) {
            selected = andExpr(equal, notExpr(earlier));
            break;
          }
          earlier = orExpr(earlier, equal);
        }
        // Not in an item: in the default.
        reached =
            andExpr(reached, selected != nullptr ? selected : notExpr(earlier));
        break;
      }
      case StatementKind::ImmediateAssertion: {
        // The action block of an immediate assertion is a branch on its
        // condition (IEEE 1800-2017, 16.3): the block goes on in the pass
        // statement or in the one after `else`. That of a deferred one runs
        // later in the time step (16.4), on values of its own.
        const auto& checked =
            outer->as<slang::ast::ImmediateAssertionStatement>();
        if (concurrent || checked.isDeferred) {
          throw Unsupported{what + " inside the action block of " +
                            (concurrent ? "another assertion"
                                        : "a deferred assertion")};
        }
        if (!followed) {
          BoolExpr* holds = compiler.truth(checked.cond);
          reached = andExpr(reached,
                            inner == checked.ifTrue ? holds : notExpr(holds));
        }
        break;
      }
      case StatementKind::ConcurrentAssertion:
        throw Unsupported{what + " inside the action block of "
                          "another assertion"};
      case StatementKind::ForLoop:
      case StatementKind::ForeachLoop:
      case StatementKind::RepeatLoop:
      case StatementKind::WhileLoop:
      case StatementKind::DoWhileLoop:
      case StatementKind::ForeverLoop:
        // One assertion for each turn (IEEE 1800-2017, 16.14.6.1). It has the
        // values of the loop variables in its turn when the header of the loop
        // alone gives them; the block is followed through any other loop.
        break;
      default:
        // The event control of the block. The frontend refuses a block with
        // any other statement that holds statements.
        if (outer != &body) {
          // LCOV_EXCL_START
          throw Unsupported{what + " inside a statement that is "
                            "not `if`, `case` or a sequential block"};
          // LCOV_EXCL_STOP
        }
        break;
    }
  }
  return reach;
}

// The step in which a statement of an initial procedure runs: the first one
// of the trace, where the design is in its start state (IEEE 1800-2017,
// 9.2.1), also when a reset window begins there.
BoolExpr* startStep(const PropertyTranslationRequest& request,
                    std::string& problem) {
  if (request.startStep) {
    return request.startStep(problem);
  }
  return request.firstStep ? request.firstStep(problem) : nullptr;
}

// The steps in which a block on a list of signals runs, as `always @(a or b)`:
// the first one, and each in which a listed signal is not what it was in the
// step before. A process waits for a change of its signals and runs then,
// after the change of time 0 for the first time (A. Lööw, "The Simulation
// Semantics of Synthesisable Verilog", 2025, arXiv 2502.19348, section 3; IEEE
// 1800-2017, 9.4.2). It then reads the values that the signals settle to. A
// signal that the block reads and that the list leaves out can change without
// a run, or in the same time step before it or after it, which no step shows:
// such a block is refused.
BoolExpr* whenListedChange(const BlockRun& run, const slang::ast::Statement& body,
                           Names read, const Names& blocking,
                           ExpressionCompiler& compiler,
                           const PropertyTranslationRequest& request) {
  Names listed;
  for (const auto* event : run.listed) {
    if (event->iffCondition != nullptr) {
      throw Unsupported{"an immediate assertion in a block that runs on a list "
                        "of signals with an `iff` condition"};
    }
    if (slang::ast::ValueExpressionBase::isKind(event->expr.kind)) {
      listed.insert(&event->expr.as<slang::ast::ValueExpressionBase>().symbol);
    }
  }
  collectNamed(body, read, false);
  for (const auto* name : read) {
    if ((name->kind != SymbolKind::Variable && name->kind != SymbolKind::Net &&
         name->kind != SymbolKind::ModportPort) ||
        listed.count(name) != 0 || blocking.count(name) != 0 ||
        ExpressionCompiler::isAutomatic(*name)) {
      continue;
    }
    bool ofFunction = false;
    for (const auto* scope = name->getParentScope(); scope != nullptr;
         scope = scope->asSymbol().getHierarchicalParent()) {
      ofFunction = ofFunction || scope->asSymbol().kind == SymbolKind::Subroutine;
    }
    if (!ofFunction) {
      throw Unsupported{"an immediate assertion in a block whose list of signals "
                        "leaves out `" + std::string(name->name) +
                        "`, which the block reads"};
    }
  }
  std::string problem;
  // No property is checked in the first step when it is not shown.
  BoolExpr* first = request.firstStep ? request.firstStep(problem) : nullptr;
  BoolExpr* runs = first != nullptr ? first : constFalse();
  for (const auto* event : run.listed) {
    runs = orExpr(runs, compiler.changed(event->expr));
  }
  return runs;
}

// A concurrent assertion in a loop reads a variable of the header of the loop
// as the constant of its turn, and any other variable as sampled at the tick
// (IEEE 1800-2017, 16.14.6.1). A variable that counts the turns and is
// declared outside the header has then one sampled value for all of them,
// which is not what such an assertion is written for: it is refused, unless
// the variable is automatic or read through a const cast, which keep the
// value of the turn.
void loopVariableOutside(const std::vector<const slang::ast::Statement*>& around,
                         const slang::ast::AssertionExpr& property) {
  using slang::ast::StatementKind;
  Names counted;
  for (const auto* outer : around) {
    if (!isLoop(*outer)) {
      continue;
    }
    Names assigned;
    Names nonblocking;
    collectAssigned(*outer, assigned, nonblocking);
    Names header;
    if (outer->kind == StatementKind::ForLoop) {
      const auto& loop = outer->as<slang::ast::ForLoopStatement>();
      for (const auto* step : loop.steps) {
        collectNamed(*step, header);
      }
      if (loop.stopExpr != nullptr) {
        collectNamed(*loop.stopExpr, header);
      }
    } else if (outer->kind == StatementKind::WhileLoop) {
      collectNamed(outer->as<slang::ast::WhileLoopStatement>().cond, header);
    } else if (outer->kind == StatementKind::DoWhileLoop) {
      collectNamed(outer->as<slang::ast::DoWhileLoopStatement>().cond, header);
    } else if (outer->kind != StatementKind::ForeachLoop) {
      header = assigned;
    }
    for (const auto* name : header) {
      if (assigned.count(name) != 0 && !ExpressionCompiler::isAutomatic(*name)) {
        counted.insert(name);
      }
    }
  }
  const auto check = [&](const slang::ast::ValueExpressionBase& value) {
    if (counted.count(&value.symbol) != 0) {
      throw Unsupported{"a concurrent assertion inside a loop that reads `" +
                        std::string(value.symbol.name) +
                        "`, which counts the turns and is not declared in the "
                        "header of the loop"};
    }
  };
  auto reads = slang::ast::makeVisitor(
      [&](auto& visitor, const slang::ast::ConversionExpression& cast) {
        if (!cast.isConstCast) {
          visitor.visitDefault(cast);
        }
      },
      [&](auto&, const slang::ast::NamedValueExpression& value) { check(value); },
      [&](auto&, const slang::ast::HierarchicalValueExpression& value) {
        check(value);
      });
  property.visit(reads);
}

// Whether a block cannot reach a statement when `edge` wakes it: `unreached`
// tells it for the value that the signal of the edge has then.
bool isRuledOut(const slang::ast::SignalEventControl& edge,
                ExpressionCompiler& compiler,
                const std::function<bool()>& unreached) {
  const slang::ast::Symbol* signal = edge.expr.getSymbolReference();
  if (signal == nullptr || edge.expr.type->getBitWidth() != 1 ||
      edge.iffCondition != nullptr || compiler.isFixed(*signal)) {
    return false;
  }
  // An event on both edges leaves either value (IEEE 1800-2017, 9.4.2).
  const auto unreachedAt = [&](int64_t value) {
    compiler.fix(*signal, value);
    const bool ruledOut = unreached();
    compiler.unfix(*signal);
    return ruledOut;
  };
  return (edge.edge == slang::ast::EdgeKind::NegEdge || unreachedAt(1)) &&
         (edge.edge == slang::ast::EdgeKind::PosEdge || unreachedAt(0));
}

// `caller` is the statement of the block that calls the function the
// assertion stands in, when it is not a statement of the block itself. The
// assertion is then checked each time a call of that statement reaches it,
// with the values of that call.
// `instance` is the statement of the checker instance that holds the
// assertion, when a block holds that instance: the assertion is as if it
// stood there.
void translateImmediate(
    const slang::ast::ProceduralBlockSymbol& block,
    const slang::ast::ImmediateAssertionStatement& assertion,
    const slang::ast::Statement* caller,
    const slang::ast::Statement* instance,
    const std::vector<const slang::ast::Statement*>& around,
    const std::vector<std::pair<const slang::ast::Symbol*, int64_t>>& turn,
    ExpressionCompiler& compiler,
    const PropertyTranslationRequest& request,
    TranslatedProperty& result) {
  using slang::ast::EdgeKind;
  const auto& body = bodyOf(block);
  const std::string what = "an immediate assertion";
  const slang::ast::Statement& place = instance != nullptr ? *instance
                                       : caller != nullptr ? *caller
                                                           : assertion;
  const bool initial =
      block.procedureKind == slang::ast::ProceduralBlockKind::Initial;
  const BlockRun run = runOf(block, false);
  result.immediate = true;
  result.disable = constFalse();

  // What the assertion reads, and what the block reads to reach it.
  Names read;
  for (const auto* expression :
       caller != nullptr
           ? ExpressionCompiler::evaluatedBy(*caller)
           : std::vector<const Expression*>{&assertion.cond}) {
    collectNamed(*expression, read);
  }
  for (const auto* condition : conditionsOf(around)) {
    collectNamed(*condition, read);
  }
  // A variable the block assigns has, where the assertion reads it, a value
  // of its own: neither the one the wire settles to nor the one the register
  // held. With a clock that is any blocking assignment. Without one it is an
  // assignment that runs after the assertion. The block is then followed to
  // the assertion.
  Names blocking;
  Names nonblocking;
  collectAssigned(body, blocking, nonblocking);
  Names after;
  if (!run.clocked()) {
    Names none;
    for (const auto* statement :
         reachOf(block, around, place, compiler, false, true).later) {
      collectAssigned(*statement, after, none);
    }
    const auto loop = std::find_if(around.begin(), around.end(),
                                   [](const auto* outer) { return isLoop(*outer); });
    if (loop != around.end()) {
      collectAssigned(**loop, after, none);
    }
  }
  const Names& changed = run.clocked() ? blocking : after;
  const Names declared = declaredIn(body);
  bool followed = jumps(body, around, !turn.empty());
  for (const auto* name : read) {
    if (std::any_of(turn.begin(), turn.end(),
                    [&](const auto& one) { return one.first == name; })) {
      continue;
    }
    followed = followed || changed.find(name) != changed.end() ||
               declared.find(name) != declared.end();
  }
  for (const auto* name : read) {
    // A variable of the header of a loop is the constant of the turn: the
    // statement runs before the step of the loop changes it (IEEE 1800-2017,
    // 12.7.1).
    if (std::any_of(turn.begin(), turn.end(),
                    [&](const auto& one) { return one.first == name; })) {
      continue;
    }
    const char* how = nullptr;
    if (initial && after.find(name) != after.end()) {
      how = "after it";
    } else if (!run.clocked() && nonblocking.find(name) != nonblocking.end()) {
      how = "with a nonblocking assignment";
    }
    if (how != nullptr) {
      throw Unsupported{"an immediate assertion that reads `" +
                        std::string(name->name) + "`, which its block assigns " +
                        how};
    }
  }
  if (initial && followed) {
    throw Unsupported{"an immediate assertion in an initial block that has to be "
                      "followed to it, statement by statement"};
  }
  if (!followed) {
    for (const auto& [variable, value] : turn) {
      compiler.fix(*variable, value);
    }
  }

  // The steps in which the block runs, for a block without a clock.
  BoolExpr* runs = constTrue();
  if (initial) {
    // An initial block runs once, on the start state of the design.
    std::string problem = "the model does not show the start state";
    BoolExpr* first = startStep(request, problem);
    if (first == nullptr) {
      throw Unsupported{"an immediate assertion in an initial block: " +
                        problem};
    }
    runs = first;
  } else if (!run.listed.empty()) {
    runs = whenListedChange(run, body, read, blocking, compiler, request);
  }

  // The clock of the block, and the steps that end with one of its ticks.
  BoolExpr* gate = constTrue();
  std::vector<BoolExpr*> ticks;
  const bool oneEdge = run.wakes.size() == 1 && run.clockEvent != nullptr &&
                       run.clockEvent->edge != EdgeKind::BothEdges;
  bool endless = false;
  if (oneEdge) {
    const auto& event = *run.clockEvent;
    const Bits clock = compiler.compile(event.expr);
    // The edge of a vector is the edge of its least significant bit (IEEE
    // 1800-2017, 9.4.2).
    BoolExpr* level = clock.front();
    result.clock = event.edge == EdgeKind::PosEdge ? level : notExpr(level);
    if (event.iffCondition != nullptr) {
      gate = compiler.truth(*event.iffCondition);
    }
    ticks.push_back(constTrue());
    if (request.tick) {
      // With several clocks the assertion is checked at the edges of the
      // clock of its block only.
      std::string problem;
      BoolExpr* tick = request.tick(result.clock, endless, problem);
      if (tick == nullptr) {
        throw Unsupported{problem};
      }
      endless = endless && gate == constTrue();
      gate = andExpr(tick, gate);
    }
  } else if (run.clocked()) {
    // Each edge is a step of its own in the model of several clocks (M.
    // Ganai, A. Gupta, "Efficient BMC for Multi-Clock Systems with Clocked
    // Specifications", ASP-DAC 2007, section III.A).
    gate = constFalse();
    for (const Wake& wake : run.wakes) {
      bool each = false;
      ticks.push_back(compiler.edgeTicks(*wake.event, wake.edge, each));
      gate = orExpr(gate, ticks.back());
    }
  }
  if (run.clocked() && compiler.readsHistory()) {
    throw Unsupported{"a sampled value function in the condition of the event "
                      "control of a block"};
  }
  compiler.enterBlock(
      run.clockEvent, gate,
      run.clockEvent != nullptr
          ? ""
          : run.clocked()
                // What $past counts are the ticks of one clock (IEEE
                // 1800-2017, 16.9.3 and 16.14.6).
                ? "a sampled value function in an immediate assertion of a block "
                  "whose clock cannot be told from its event control"
                // $sampled gives the value from the start of the time step
                // (IEEE 1800-2017, 16.5.1 and 16.9.3). A step of the model
                // holds the values that the signals settle to.
                : "a sampled value function in an immediate assertion of a block "
                  "without a clock");
  if (oneEdge && !request.tick && run.clockEvent->iffCondition == nullptr &&
      isOfChecker(block)) {
    compiler.endPointsInBlock();
  }

  // The times that the block reaches the assertion, each with its condition.
  // An assertion of a function is reached by each call that gets to it.
  std::vector<std::pair<BoolExpr*, BoolExpr*>> hits;
  const auto evaluate = [&](BoolExpr* when) {
    if (caller == nullptr) {
      hits.emplace_back(when, compiler.truth(assertion.cond));
      return;
    }
    for (const auto& [reaches, holds] : compiler.reaches(*caller, assertion)) {
      hits.emplace_back(andExpr(when, reaches), holds);
    }
  };
  const auto reachedBy = [&] {
    return compiler.arrivals(body, place, blocking, turn, what, run.clocked());
  };
  const auto reachedUnder = [&] {
    return reachOf(block, around, place, compiler, false).reached;
  };
  // The runs of the block at its clock stand for the one at the edge of an
  // asynchronous control. They do not when one of the two events has a
  // condition: it does not hold back the other (IEEE 1800-2017, 9.4.2.3).
  const auto conditional = [](const slang::ast::SignalEventControl* edge) {
    return edge != nullptr && edge->iffCondition != nullptr;
  };
  if (conditional(run.clockEvent) ||
      std::any_of(run.otherEdges.begin(), run.otherEdges.end(), conditional)) {
    for (const auto* edge : run.otherEdges) {
      if (!isRuledOut(*edge, compiler, [&] {
            return followed ? reachedBy().empty() : reachedUnder() == constFalse();
          })) {
        throw Unsupported{"an immediate assertion that its block also reaches "
                          "at another edge than the one of its clock, with an "
                          "`iff` condition at one of the two"};
      }
    }
  }
  bool reachedAtAll = false;
  for (size_t i = 0; i < std::max<size_t>(run.wakes.size(), 1); ++i) {
    BoolExpr* tick = ticks.size() > 1 || !oneEdge
                         ? (ticks.empty() ? runs : ticks[i])
                         : constTrue();
    if (run.clocked()) {
      compiler.afterEdge(run.wakes[i].signal, run.wakes[i].edge);
    }
    if (followed) {
      for (const auto& arrival : reachedBy()) {
        reachedAtAll = true;
        compiler.at(arrival.values, [&] { evaluate(andExpr(tick, arrival.when)); });
      }
    } else {
      reachedAtAll = true;
      evaluate(andExpr(tick, reachedUnder()));
    }
  }
  compiler.afterEdge(nullptr);
  // A call that runs the function and never gets to the statement, as under
  // a condition that is the constant 0 or after a `return`, checks nothing:
  // the statement is then never run (IEEE 1800-2017, 16.3). So does an
  // assignment, a call statement or the condition of an `if` all of whose
  // calls of the function a constant leaves out. Where no call of the
  // function was run and not all were left out, nothing is known.
  if (caller != nullptr && hits.empty() && reachedAtAll &&
      !compiler.ranItsFunction() && !compiler.leftOutItsFunction()) {
    throw Unsupported{"an immediate assertion of a function that no call "
                      "of the statement around it reaches"};
  }

  // Reached at any of these times. An assertion or an assumption asks its
  // condition each time, a cover is hit by any of them (IEEE 1800-2017, 16.3
  // and 16.14.3). Each time keeps a condition of its own.
  const bool cover =
      assertion.assertionKind == slang::ast::AssertionKind::CoverProperty;
  BoolExpr* reached = constFalse();
  BoolExpr* holds = cover ? constFalse() : constTrue();
  if (hits.size() == 1 && caller == nullptr) {
    std::tie(reached, holds) = hits.front();
  } else {
    for (const auto& [when, value] : hits) {
      reached = orExpr(reached, when);
      holds = cover ? orExpr(holds, andExpr(when, value))
                    : andExpr(holds, orExpr(notExpr(when), value));
    }
  }
  if (oneEdge && !request.tick) {
    reached = andExpr(gate, reached);
  }
  if (reached == constTrue()) {
    result.expression = "(leaf 0)";
    result.leaves = {holds};
  } else {
    result.expression = "(implies (leaf 0) (leaf 1))";
    result.leaves = {reached, holds};
  }
  if (request.tick && run.clocked()) {
    result.expression = std::string(endless ? "(clock_edge (leaf " : "(clock_iff (leaf ") +
                        std::to_string(result.leaves.size()) + ") " +
                        result.expression + ")";
    result.leaves.push_back(gate);
  }
}

// The path of the module that holds a property, with which the names of its
// signals begin.
std::string pathOfBody(const slang::ast::Scope* scope) {
  for (const auto* outer = scope; outer != nullptr;
       outer = outer->asSymbol().getHierarchicalParent()) {
    if (outer->asSymbol().kind == SymbolKind::InstanceBody) {
      return outer->asSymbol().getHierarchicalPath() + ".";
    }
  }
  return {};  // LCOV_EXCL_LINE
}

// The signals that the frontend bound to the data of a property, by name.
std::unordered_map<std::string, Bits> boundSignals(
    const naja::NL::SNLInstance* instance,
    const PropertyTranslationRequest& request) {
  std::unordered_map<std::string, Bits> signals;
  for (const auto& binding :
       naja::NL::NLDB0::getFormalProperty(instance).bindings) {
    if (binding.offset + binding.width > request.data.size()) {
      throw Unsupported{"a signal binding outside the captured data"};  // LCOV_EXCL_LINE
    }
    signals.emplace(binding.name,
                    Bits(request.data.begin() + binding.offset,
                         request.data.begin() + binding.offset + binding.width));
  }
  return signals;
}

// The end point of a sequence that a procedure of a checker reads, as in
// `always_ff @clk a <= s.triggered;`. The procedure runs after the sequences
// of the time step were evaluated, so its register takes the end point of
// the tick that it waits for (IEEE 1800-2017, 17.7.3), and what an
// expression reads of `triggered` is its current value (16.5.1). The
// sequence is followed like one that a property reads, on the clock of the
// procedure where it has none of its own (16.13.6 with 16.9.3). The result
// is no property: `defines` is the value of the signal that the frontend
// left for the read.
void translateEndPoint(const slang::ast::ProceduralBlockSymbol& block,
                       const Expression& read,
                       ExpressionCompiler& compiler,
                       const PropertyTranslationRequest& request,
                       TranslatedProperty& result) {
  using slang::ast::EdgeKind;
  const std::string what =
      "the end point of a sequence that a procedure of a checker reads";
  if (request.tick) {
    throw Unsupported{what + ", in a model of several clocks"};
  }
  const BlockRun run = runOf(block, false);
  if (run.wakes.size() != 1 || run.clockEvent == nullptr ||
      run.clockEvent->iffCondition != nullptr ||
      (run.clockEvent->edge != EdgeKind::PosEdge &&
       run.clockEvent->edge != EdgeKind::NegEdge)) {
    throw Unsupported{what + ", in a procedure that does not wait for one edge "
                             "of a clock alone"};  // LCOV_EXCL_LINE
  }
  const auto& event = *run.clockEvent;
  BoolExpr* level = compiler.clockSignal(event.expr).front();
  const bool rising = event.edge == EdgeKind::PosEdge;
  result.clock = rising ? level : notExpr(level);
  result.disable = constFalse();
  compiler.clockIs(level, rising);
  compiler.enterBody(&event, constTrue());
  result.defines = compiler.compile(read).front();
}

// What the declaration of a free variable of a checker says about its value,
// which the frontend keeps as an assumption on the bits of the variable: the
// data of the request. A constant one has any value, the same in every time
// step (IEEE 1800-2017, 17.7): in each step the value of the step before.
// The initial value of one that nothing assigns holds in the first time step,
// and in every later step the variable has any value (17.7 and Annex
// F.3.4.6).
void translateFreeVariable(const slang::ast::VariableSymbol& variable,
                           const PropertyTranslationRequest& request,
                           TranslatedProperty& result) {
  result.immediate = true;
  result.disable = constFalse();
  if (variable.flags.has(slang::ast::VariableFlags::Const)) {
    if (!request.previous) {
      throw Unsupported{"a constant free variable: the model keeps no past "
                        "value"};  // LCOV_EXCL_LINE
    }
    BoolExpr* same = constTrue();
    for (BoolExpr* bit : request.data) {
      BoolExpr* before = request.previous(bit, constTrue());
      same = andExpr(same, orExpr(andExpr(bit, before),
                                  andExpr(notExpr(bit), notExpr(before))));
    }
    result.expression = "(leaf 0)";
    result.leaves = {same};
    return;
  }
  if (!request.firstStep && !request.startStep) {
    throw Unsupported{"the initial value of a free variable: the model does "
                      "not show the start state"};  // LCOV_EXCL_LINE
  }
  slang::ast::EvalContext context(variable);
  const auto value = variable.getInitializer() != nullptr
                         ? variable.getInitializer()->eval(context)
                         : slang::ConstantValue();
  if (!value.isInteger() || value.integer().hasUnknown() ||
      value.integer().getBitWidth() != request.data.size()) {
    throw Unsupported{"a free variable whose initial value is not a constant "
                      "of bits 0 and 1"};
  }
  std::string problem;
  BoolExpr* first = startStep(request, problem);
  if (first == nullptr) {
    // Without the first step the variable is free there as well: that is
    // said, not left out in silence.
    throw Unsupported{"the initial value of a free variable: " + problem};
  }
  BoolExpr* holds = constTrue();
  for (size_t i = 0; i < request.data.size(); ++i) {
    const bool one = value.integer()[static_cast<int32_t>(i)].value == 1;
    holds = andExpr(holds, one ? request.data[i] : notExpr(request.data[i]));
  }
  result.expression = "(implies (leaf 0) (leaf 1))";
  result.leaves = {first, holds};
}

// The semantic leading clocks of a sequence or of a property (IEEE 1800-2017,
// 16.16.1). `inherited` is set when a part begins on the clock around it.
// Without `named`, an instance gives no clock: the clock of a declaration
// leads a statement only where the whole property is an instance of it
// (16.16, rule f, and the last example there).
void leadingClocks(const AssertionExpr& expr,
                   std::vector<const slang::ast::TimingControl*>& clocks,
                   bool& inherited, bool named = true) {
  switch (expr.kind) {
    case AssertionExprKind::Clocking: {
      const auto& clocked = expr.as<slang::ast::ClockingAssertionExpr>();
      bool open = false;
      leadingClocks(clocked.expr, clocks, open, named);
      if (open) {
        clocks.push_back(&clocked.clocking);
      }
      return;
    }
    case AssertionExprKind::Simple: {
      const auto& simple = expr.as<slang::ast::SimpleAssertionExpr>();
      if (simple.expr.kind == ExpressionKind::AssertionInstance) {
        const auto& instance =
            simple.expr.as<slang::ast::AssertionInstanceExpression>();
        if (!named) {
          inherited = true;
          return;
        }
        if (const auto* own = clockOfDeclaringBlock(instance)) {
          clocks.push_back(own);
          return;
        }
        leadingClocks(instance.body, clocks, inherited, named);
        return;
      }
      break;
    }
    case AssertionExprKind::SequenceConcat:
      // The first part: `##0` and `##1` keep the leading clock.
      leadingClocks(
          *expr.as<slang::ast::SequenceConcatExpr>().elements.front().sequence,
          clocks, inherited, named);
      return;
    case AssertionExprKind::StrongWeak:
      leadingClocks(expr.as<slang::ast::StrongWeakAssertionExpr>().expr, clocks,
                    inherited, named);
      return;
    case AssertionExprKind::Unary: {
      const auto& unary = expr.as<slang::ast::UnaryAssertionExpr>();
      if (unary.op == slang::ast::UnaryAssertionOperator::Not) {
        leadingClocks(unary.expr, clocks, inherited, named);
        return;
      }
      break;
    }
    case AssertionExprKind::Binary: {
      const auto& binary = expr.as<slang::ast::BinaryAssertionExpr>();
      switch (binary.op) {
        case slang::ast::BinaryAssertionOperator::And:
        case slang::ast::BinaryAssertionOperator::Or:
          leadingClocks(binary.left, clocks, inherited, named);
          leadingClocks(binary.right, clocks, inherited, named);
          return;
        case slang::ast::BinaryAssertionOperator::OverlappedImplication:
        case slang::ast::BinaryAssertionOperator::NonOverlappedImplication:
          leadingClocks(binary.left, clocks, inherited, named);
          return;
        default:
          break;
      }
      break;
    }
    case AssertionExprKind::Abort: {
      const auto& abort = expr.as<slang::ast::AbortAssertionExpr>();
      if (!abort.isSync) {
        leadingClocks(abort.expr, clocks, inherited, named);
        return;
      }
      break;
    }
    default:
      break;
  }
  inherited = true;
}

TranslatedProperty translate(const PropertyTranslationRequest& request) {
  madeBodies.clear();
  TranslatedProperty result;
  try {
    const auto* instance = request.instance;
    const auto* link = naja::NL::SNLSVLiveASTLinkRegistry::get(
        instance->getDesign()->getDB());
    const auto* symbol = link != nullptr ? link->getSymbol(instance) : nullptr;
    if (symbol != nullptr && symbol->kind == SymbolKind::Variable) {
      translateFreeVariable(symbol->as<slang::ast::VariableSymbol>(), request,
                            result);
      return result;
    }
    if (symbol == nullptr || symbol->kind != SymbolKind::ProceduralBlock) {
      throw Unsupported{"the parsed assertion is not available: the design "
                        "must be loaded with keepASTLink"};
    }
    const auto& own = symbol->as<slang::ast::ProceduralBlockSymbol>();
    const auto* bound = link->getAssertion(instance);
    const auto* scope = own.getParentScope();
    if (const auto* read = link->getDefinition(instance);
        read != nullptr && scope != nullptr) {
      ExpressionCompiler compiler(*scope, pathOfBody(scope),
                                  boundSignals(instance, request), *link, request);
      translateEndPoint(own, *read, compiler, request, result);
      return result;
    }
    if (bound == nullptr || scope == nullptr) {
      throw Unsupported{"no assertion was found for the instance"};  // LCOV_EXCL_LINE
    }
    // An assertion that a checker holds outside its own procedures is, for
    // an instance of the checker inside a procedure, as if it stood where
    // the instance stands: it is tried when that procedure reaches the
    // instance (IEEE 1800-2017, 17.3). `block` is then that procedure, and
    // the statement of the instance the place of the assertion in it.
    const slang::ast::Statement* held =
        bound->caller != nullptr &&
                bound->caller->kind == slang::ast::StatementKind::ProceduralChecker
            ? bound->caller
            : nullptr;
    const slang::ast::ProceduralBlockSymbol* holder = held == nullptr ? &own : nullptr;
    for (const auto* outer = scope; holder == nullptr && outer != nullptr;
         outer = outer->asSymbol().getHierarchicalParent()) {
      for (const auto& candidate :
           outer->membersOfType<slang::ast::ProceduralBlockSymbol>()) {
        SiteVisitor inside{held};
        inside.visit(bodyOf(candidate));
        if (inside.found) {
          holder = &candidate;
          break;
        }
      }
    }
    if (holder == nullptr) {
      throw Unsupported{"no procedure was found for the checker instance"};  // LCOV_EXCL_LINE
    }
    const auto& block = *holder;
    // The statement of the block: the assertion, or the one that calls the
    // function the assertion stands in.
    SiteVisitor site{bound->caller != nullptr ? bound->caller : bound->statement};
    site.visit(bodyOf(block));
    if (!site.found) {
      throw Unsupported{"no assertion was found for the instance"};  // LCOV_EXCL_LINE
    }
    if (block.procedureKind == slang::ast::ProceduralBlockKind::Final) {
      throw Unsupported{"an assertion in a final block: it is checked when a "
                        "simulation ends, which no step of a proof is"};
    }

    // Signal names are paths below the module that holds the assertion.
    ExpressionCompiler compiler(*scope, pathOfBody(scope),
                                boundSignals(instance, request), *link, request);
    compiler.noteArguments(*bound->statement);

    if (bound->statement->kind == slang::ast::StatementKind::ImmediateAssertion) {
      translateImmediate(
          block,
          bound->statement->as<slang::ast::ImmediateAssertionStatement>(),
          held == nullptr ? bound->caller : nullptr, held, site.around,
          bound->loopValues, compiler, request, result);
      result.actionWrites = actionWrites(
          bound->statement->as<slang::ast::ImmediateAssertionStatement>());
      return result;
    }

    const auto* assertion =
        &bound->statement->as<slang::ast::ConcurrentAssertionStatement>();
    // The statement of the block where the assertion is tried.
    const slang::ast::Statement& place = held != nullptr ? *held : *bound->statement;
    // In procedural code the assertion is tried when its block reaches it:
    // at the ticks of the clock of the block where the conditions around it
    // select it, once for each turn of a loop around it (IEEE 1800-2017,
    // 16.14.6).
    const slang::ast::SignalEventControl* blockClock = nullptr;
    BoolExpr* enable = constTrue();
    // The edges that wake the block, and what it reaches at each.
    BlockRun run;
    std::vector<BoolExpr*> enables;
    // An initial block runs once: its assertion is tried once.
    bool once = false;
    // The times that the block reaches the assertion at a tick, when the
    // block is followed to it.
    bool followed = false;
    std::vector<std::pair<size_t, ExpressionCompiler::Arrival>> arrivals;
    // The automatic variables that the property names.
    Names automatic;
    // An edge that is not the clock of the block also brings the block to
    // the assertion, which the block reaches at every tick of its clock.
    bool atEveryTick = false;
    // The other edges that bring the block to the assertion: what the block
    // reaches at each, the times that it reaches the assertion there when it
    // is followed, and whether the next tick of its clock brings it there in
    // any case.
    struct OtherWake {
      Wake wake;
      BoolExpr* reached;
      bool again;
    };
    std::vector<OtherWake> otherWakes;
    std::vector<std::pair<size_t, ExpressionCompiler::Arrival>> otherArrivals;
    bool castInside = false;
    // The block has no clock and runs when a signal changes: the attempt
    // that it puts on its queue at time 0, and the one of a later run.
    bool whenChanged = false;
    bool castsOfNextStep = false;
    BoolExpr* atStart = constFalse();
    BoolExpr* atChange = constFalse();
    // `always assert property (...)` is the assertion written as a module
    // item (IEEE 1800-2017, 16.14.5).
    if (!block.isFromAssertion &&
        !(block.procedureKind == slang::ast::ProceduralBlockKind::Always &&
          (site.around.empty() ||
           (site.around.size() == 1 &&
            site.around.front()->kind == slang::ast::StatementKind::Block)))) {
      if (block.procedureKind == slang::ast::ProceduralBlockKind::Initial) {
        once = true;
        // The block reaches the assertion at time 0: a wait in it would move
        // the one attempt. The frontend refuses an initial block that waits
        // today.
        // LCOV_EXCL_START
        bool waits = false;
        bodyOf(block).visit(slang::ast::makeVisitor(
            [&](auto&, const slang::ast::TimedStatement&) { waits = true; },
            [&](auto&, const slang::ast::WaitStatement&) { waits = true; },
            [&](auto&, const slang::ast::WaitForkStatement&) { waits = true; },
            [&](auto&, const slang::ast::WaitOrderStatement&) { waits = true; }));
        if (waits) {
          throw Unsupported{"a concurrent assertion in an initial block that "
                            "waits"};
        }
        // LCOV_EXCL_STOP
      }
      // The block reads the conditions around the assertion as it runs,
      // and so it reads a const cast in the assertion: the values of the
      // tick, unless the block itself has changed one by then with a
      // blocking assignment (IEEE 1800-2017, 16.14.6.1). The block is then
      // followed to the assertion, statement by statement. So it is through
      // a loop whose header alone does not give the turns. An initial block
      // runs before the first step, where the model has no values.
      Names blocking;
      Names nonblocking;
      collectAssigned(bodyOf(block), blocking, nonblocking);
      Names read;
      for (const auto* condition : conditionsOf(site.around)) {
        collectNamed(*condition, read);
      }
      followed = jumps(bodyOf(block), site.around, !bound->loopValues.empty());
      {
        auto casts = slang::ast::makeVisitor(
            [&](auto& visitor, const slang::ast::ConversionExpression& cast) {
              if (cast.isConstCast) {
                castInside = true;
                collectNamed(cast.operand(), read);
              } else {
                visitor.visitDefault(cast);
              }
            });
        assertion->propertySpec.visit(casts);
      }
      const auto ofTheTurn = [&](const slang::ast::Symbol* name) {
        return std::any_of(bound->loopValues.begin(), bound->loopValues.end(),
                           [&](const auto& turn) { return turn.first == name; });
      };
      const Names declared = declaredIn(bodyOf(block));
      for (const auto* name : read) {
        followed = followed ||
                   ((blocking.find(name) != blocking.end() ||
                     declared.find(name) != declared.end()) &&
                    !ofTheTurn(name));
      }
      // A variable that lives for one run of the block is kept with the
      // attempt as the block has left it.
      {
        auto kept = slang::ast::makeVisitor(
            [&](auto&, const slang::ast::NamedValueExpression& value) {
              const auto* name = &value.symbol;
              if (name->kind == SymbolKind::Variable &&
                  name->as<slang::ast::VariableSymbol>().lifetime ==
                      slang::ast::VariableLifetime::Automatic) {
                automatic.insert(name);
                followed = followed || !ofTheTurn(name);
              }
            });
        assertion->propertySpec.visit(kept);
      }
      if (followed && once &&
          std::any_of(site.around.begin(), site.around.end(),
                      [](const auto* outer) { return isLoop(*outer); })) {
        throw Unsupported{"a concurrent assertion of an initial block inside a "
                          "loop whose turns are not given by constants in its "
                          "header"};
      }
      followed = followed && !once;
      if (followed) {
        loopVariableOutside(site.around, assertion->propertySpec);
      } else {
        for (const auto& [variable, value] : bound->loopValues) {
          compiler.fix(*variable, value);
        }
      }
      run = runOf(block, true);
      // The conditions around the assertion and its kept values are those of
      // the moment at which the block runs (IEEE 1800-2017, 16.14.6.1).
      if (run.afterEvent && (followed || !read.empty())) {
        throw Unsupported{"a concurrent assertion in a block that waits for a "
                          "clocking block, with a condition or a value that the "
                          "block reads after the clocking event (IEEE "
                          "1800-2017, 14.13)"};
      }
      const auto reachedBy = [&] {
        return compiler.arrivals(bodyOf(block), place, blocking,
                                 bound->loopValues, "a concurrent assertion", true);
      };
      // Statements that cannot hold an assertion are refused here, also when
      // the block is followed.
      const auto reached = [&] {
        return reachOf(block, site.around, place, compiler, true, followed).reached;
      };
      for (size_t i = 0; i < std::max<size_t>(run.wakes.size(), 1); ++i) {
        if (run.clocked()) {
          compiler.afterEdge(run.wakes[i].signal, run.wakes[i].edge);
        }
        enables.push_back(reached());
        if (followed) {
          for (auto& arrival : reachedBy()) {
            arrivals.emplace_back(i, std::move(arrival));
          }
        }
      }
      compiler.afterEdge(nullptr);
      // The block puts the assertion on its queue each time it reaches it,
      // also when another edge than its clock woke it (IEEE 1800-2017,
      // 16.14.6). Attempts begin at the ticks of the clock only here, so the
      // conditions around the assertion must rule that edge out, as the
      // `else` of a reset test does. An attempt that the other edge puts on
      // the queue begins at the next tick of the clock (16.14.6): where the
      // block reaches the assertion at every tick of that clock and keeps no
      // value of its run for it, an attempt begins at that tick in any case
      // and samples the same values, so the other one adds nothing.
      atEveryTick = !followed && read.empty() && automatic.empty() &&
                    run.clockEvent != nullptr && run.wakes.size() == 1 &&
                    enables.front() == constTrue() &&
                    !(run.otherEdges.empty() && run.listed.empty());
      if (run.clocked() && !run.listed.empty() && !atEveryTick) {
        // A change of a signal of the list brings the block to the assertion
        // too, at a moment that no edge gives.
        throw Unsupported{"a concurrent assertion in a block that runs on a "
                          "list of signals without an edge and on an edge"};
      }
      for (const auto* edge : run.otherEdges) {
        if (atEveryTick || isRuledOut(*edge, compiler, [&] {
              return followed ? reachedBy().empty() : reached() == constFalse();
            })) {
          continue;
        }
        // The edge brings the block to the assertion, which reads the signal
        // of the edge as the edge has left it (IEEE 1800-2017, 9.4.2).
        const slang::ast::Symbol* signal =
            edge->expr.type->getBitWidth() == 1 ? edge->expr.getSymbolReference()
                                                : nullptr;
        if (signal == nullptr || compiler.isFixed(*signal)) {
          throw Unsupported{"a concurrent assertion that its block also "
                            "reaches when another edge than its clock wakes "
                            "it, where the signal of that edge is not a "
                            "variable of one bit"};
        }
        for (const auto direction :
             {slang::ast::EdgeKind::PosEdge, slang::ast::EdgeKind::NegEdge}) {
          if (edge->edge == (direction == slang::ast::EdgeKind::PosEdge
                                 ? slang::ast::EdgeKind::NegEdge
                                 : slang::ast::EdgeKind::PosEdge)) {
            continue;
          }
          compiler.afterEdge(signal, direction);
          BoolExpr* const there = followed ? constTrue() : reached();
          auto come = followed ? reachedBy() : decltype(reachedBy()){};
          compiler.afterEdge(nullptr);
          if (followed ? come.empty() : there == constFalse()) {
            continue;
          }
          for (auto& arrival : come) {
            otherArrivals.emplace_back(otherWakes.size(), std::move(arrival));
          }
          otherWakes.push_back(
              {{edge, direction, signal}, there,
               !followed && there == constTrue() &&
                   edge->iffCondition == nullptr && automatic.empty() &&
                   !castInside});
        }
      }
      // An initial block is not followed. The frontend refuses one that
      // assigns a variable and holds a concurrent assertion today.
      // LCOV_EXCL_START
      for (const auto* name : read) {
        if (!followed && blocking.find(name) != blocking.end() &&
            !compiler.isFixed(*name)) {
          throw Unsupported{"a concurrent assertion under a condition that "
                            "reads `" + std::string(name->name) +
                            "`, which its block assigns with a blocking "
                            "assignment"};
        }
      }
      // LCOV_EXCL_STOP
      blockClock = run.clockEvent;
      if (run.wakes.size() <= 1) {
        enable = enables.front();
      }
      if (runsOnAChange(block, run)) {
        // The block runs when a signal that it is sensitive to changes, and
        // once at the start: `always_comb` and `always_latch` by their rule,
        // a block on a list after the change of time 0 (IEEE 1800-2017,
        // 9.2.2.2 and 9.4.2; CIRCT documentation, "Moore Dialect",
        // `moore.detect_event`; A. Lööw, "The Simulation Semantics of
        // Synthesisable Verilog", 2025, arXiv 2502.19348, section 3), as
        // for an immediate assertion of such a block. Each run that reaches
        // the assertion puts an attempt on the queue of the block, which
        // begins in the same time step when the clock of the assertion ticks
        // in it, and at the next tick otherwise; a later run in the time
        // step takes the earlier attempt off the queue (16.14.6 and
        // 16.14.6.2).
        // A step of the model ends with the edges of its time step: the
        // block then runs on the values of the next step when one of its
        // signals has another value there, and the attempt of that run
        // begins at the tick of this step.
        using Kind = slang::ast::ProceduralBlockKind;
        whenChanged = true;
        if ((bound->caller != nullptr && held == nullptr) || followed ||
            !automatic.empty()) {
          throw Unsupported{"a concurrent assertion in a block without a "
                            "clock, in a function, or with a condition or a "
                            "value that the block computes as it runs"};
        }
        const bool startRun = block.procedureKind == Kind::AlwaysComb ||
                              block.procedureKind == Kind::AlwaysLatch;
        // What the statements of the block read, what its assertions only
        // sample, and what else the block names.
        using Named = std::map<const slang::ast::Symbol*, const Expression*>;
        Named readByBlock;
        Named sampledOnly;
        Named namedElsewhere;
        // What an assertion of a checker instance of the block names.
        Named insideChecker;
        bool inChecker = false;
        Named* into = &readByBlock;
        const auto note = [&](const slang::ast::Symbol& symbol,
                              const Expression& expr) {
          if ((symbol.kind != SymbolKind::Variable &&
               symbol.kind != SymbolKind::Net) ||
              ExpressionCompiler::isAutomatic(symbol)) {
            return;
          }
          for (const auto* around = symbol.getParentScope(); around != nullptr;
               around = around->asSymbol().getHierarchicalParent()) {
            if (around->asSymbol().kind == SymbolKind::Subroutine) {
              return;
            }
          }
          into->emplace(&symbol, &expr);
        };
        const auto under = [&](Named& target, const auto& visit) {
          Named* const outer =
              std::exchange(into, inChecker ? &insideChecker : &target);
          visit();
          into = outer;
        };
        // The assertions that a checker holds outside its procedures, also
        // those of the checkers that it holds itself.
        const auto heldBy = [&](const auto& again, auto& self,
                                const slang::ast::Scope& scope) -> void {
          for (const auto& member : scope.members()) {
            if (member.kind == SymbolKind::ProceduralBlock) {
              const auto& inner = member.as<slang::ast::ProceduralBlockSymbol>();
              if (inner.isFromAssertion) {
                bodyOf(inner).visit(self);
              }
            } else if (member.kind == SymbolKind::CheckerInstance) {
              again(again, self,
                    member.as<slang::ast::CheckerInstanceSymbol>().body);
            } else if (member.kind == SymbolKind::GenerateBlock) {
              if (!member.as<slang::ast::GenerateBlockSymbol>().isUninstantiated) {
                again(again, self, member.as<slang::ast::GenerateBlockSymbol>());
              }
            } else if (member.kind == SymbolKind::GenerateBlockArray) {
              again(again, self,
                    member.as<slang::ast::GenerateBlockArraySymbol>());
            }
          }
        };
        Names followedFunctions;
        auto visitor = slang::ast::makeVisitor(
            [&](auto& self, const slang::ast::ProceduralCheckerStatement& holds) {
              // An assertion that a checker holds outside its procedures is
              // as if it stood where the instance stands (IEEE 1800-2017,
              // 17.3). The statement names the arguments of the instance,
              // which the assertion samples; an event among them is not a
              // value that is read (9.4.2.2), and an output is written.
              for (const auto* symbol : holds.instances) {
                if (symbol->kind != SymbolKind::CheckerInstance) {
                  continue;  // LCOV_EXCL_LINE
                }
                const auto& instance =
                    symbol->as<slang::ast::CheckerInstanceSymbol>();
                under(sampledOnly, [&] {
                  for (const auto& connection : instance.getPortConnections()) {
                    if (connection.formal.kind == SymbolKind::FormalArgument) {
                      continue;
                    }
                    if (const auto* const* value =
                            std::get_if<const Expression*>(&connection.actual);
                        value != nullptr && *value != nullptr) {
                      (*value)->visit(self);
                    } else if (const auto* const* part =
                                   std::get_if<const AssertionExpr*>(
                                       &connection.actual);
                               part != nullptr && *part != nullptr) {
                      (*part)->visit(self);
                    }
                  }
                });
                const bool outer = std::exchange(inChecker, true);
                under(insideChecker,
                      [&] { heldBy(heldBy, self, instance.body); });
                inChecker = outer;
              }
            },
            [&](auto& self, const slang::ast::ConcurrentAssertionStatement& inner) {
              under(sampledOnly, [&] { inner.propertySpec.visit(self); });
              under(namedElsewhere, [&] {
                if (inner.ifTrue != nullptr) {
                  inner.ifTrue->visit(self);
                }
                if (inner.ifFalse != nullptr) {
                  inner.ifFalse->visit(self);
                }
              });
            },
            [&](auto& self, const slang::ast::ImmediateAssertionStatement& inner) {
              // Its condition is read as the condition of an `if` is, its
              // action blocks are not (9.2.2.2.1).
              inner.cond.visit(self);
              under(namedElsewhere, [&] {
                if (inner.ifTrue != nullptr) {
                  inner.ifTrue->visit(self);
                }
                if (inner.ifFalse != nullptr) {
                  inner.ifFalse->visit(self);
                }
              });
            },
            [&](auto& self, const slang::ast::ClockingAssertionExpr& clocked) {
              // An event expression is not a value that is read (9.4.2.2).
              clocked.expr.visit(self);
            },
            [&](auto&, const slang::ast::ClockingEventExpression&) {},
            [&](auto& self, const slang::ast::ConversionExpression& cast) {
              // The block reads the operand of a const cast when it reaches
              // the assertion (16.14.6.1).
              if (cast.isConstCast && into == &sampledOnly) {
                under(readByBlock, [&] { cast.operand().visit(self); });
              } else {
                self.visitDefault(cast);
              }
            },
            [&](auto& self, const slang::ast::AssignmentExpression& assignment) {
              under(namedElsewhere, [&] { assignment.left().visit(self); });
              assignment.right().visit(self);
            },
            [&](auto& self, const slang::ast::CallExpression& call) {
              // `always_comb` and `always_latch` are sensitive to what a
              // called function reads, `@*` to its arguments alone
              // (9.2.2.2.2).
              if (startRun && !call.isSystemCall() && call.subroutine.index() == 0 &&
                  followedFunctions.insert(std::get<0>(call.subroutine)).second) {
                std::get<0>(call.subroutine)->getBody().visit(self);
              }
              self.visitDefault(call);
            },
            [&](auto&, const slang::ast::NamedValueExpression& value) {
              note(value.symbol, value);
            },
            [&](auto&, const slang::ast::HierarchicalValueExpression& value) {
              note(value.symbol, value);
            });
        const auto& whole = bodyOf(block);
        (whole.kind == slang::ast::StatementKind::Timed
             ? whole.as<slang::ast::TimedStatement>().stmt
             : whole)
            .visit(visitor);
        const auto written = [&](const slang::ast::Symbol* name) {
          return blocking.find(name) != blocking.end() ||
                 nonblocking.find(name) != nonblocking.end();
        };
        std::vector<const Expression*> sensitive;
        if (!run.listed.empty()) {
          Names listed;
          for (const auto* event : run.listed) {
            if (event->iffCondition != nullptr) {
              throw Unsupported{"a concurrent assertion in a block that runs "
                                "on a list of signals with an `iff` condition"};
            }
            if (slang::ast::ValueExpressionBase::isKind(event->expr.kind)) {
              listed.insert(
                  &event->expr.as<slang::ast::ValueExpressionBase>().symbol);
            }
            sensitive.push_back(&event->expr);
          }
          for (const auto& [name, expr] : readByBlock) {
            if (!written(name) && listed.count(name) == 0) {
              throw Unsupported{"a concurrent assertion in a block whose list "
                                "of signals leaves out `" + std::string(name->name) +
                                "`, which the block reads"};
            }
          }
        } else {
          // A name that only an assertion of a checker instance holds, not
          // through an argument, is not written in the block: whether the
          // block runs when it changes is not said either. The first such
          // name of the source is reported.
          const Expression* inside = nullptr;
          for (const auto& [name, expr] : insideChecker) {
            if (readByBlock.count(name) == 0 && sampledOnly.count(name) == 0 &&
                (inside == nullptr ||
                 expr->sourceRange.start() < inside->sourceRange.start())) {
              inside = expr;
            }
          }
          if (inside != nullptr) {
            throw Unsupported{"a concurrent assertion in a block without a "
                              "clock, in a checker instance whose assertions "
                              "name `" +
                              std::string(inside->getSymbolReference()->name) +
                              "` otherwise than through an argument: the "
                              "standard does not say whether a change of it "
                              "runs the block (IEEE 1800-2017, 9.2.2.2.1 and "
                              "17.3)"};
          }
          Named all = readByBlock;
          if (run.implicit) {
            // Every name of the statement, apart from those that only stand
            // on a left side or in an event expression (9.4.2.2).
            all.insert(sampledOnly.begin(), sampledOnly.end());
            for (const auto& [name, expr] : namedElsewhere) {
              if (!written(name)) {
                all.emplace(name, expr);
              }
            }
          } else {
            // 9.2.2.2.1 lists what the block reads, and 16.14.6.1 has the
            // block read constant and automatic expressions only: whether a
            // name that an assertion only samples is one of them is not
            // said. The first such name of the source is reported.
            const Expression* undecided = nullptr;
            for (const auto& [name, expr] : sampledOnly) {
              if (all.count(name) == 0 &&
                  (undecided == nullptr ||
                   expr->sourceRange.start() < undecided->sourceRange.start())) {
                undecided = expr;
              }
            }
            if (undecided != nullptr) {
              throw Unsupported{"a concurrent assertion in an always_comb or "
                                "always_latch block that names `" +
                                std::string(undecided->getSymbolReference()->name) +
                                "` only as a sampled value: the standard "
                                "does not say whether a change of it runs "
                                "the block (IEEE 1800-2017, 9.2.2.2.1)"};
            }
          }
          for (const auto& [name, expr] : all) {
            if (!written(name)) {
              sensitive.push_back(expr);
            }
          }
          // In the order of the source, whatever the addresses are.
          std::sort(sensitive.begin(), sensitive.end(),
                    [](const Expression* a, const Expression* b) {
                      return a->sourceRange.start() < b->sourceRange.start();
                    });
        }
        BoolExpr* changes = constFalse();
        for (const auto* signal : sensitive) {
          const Bits now =
              compiler.notSampled([&] { return compiler.compile(*signal); });
          for (const Bit& bit : now) {
            BoolExpr* const value = bit;
            changes = orExpr(changes, xorExpr(value, compiler.nextStep(value)));
          }
        }
        atChange = andExpr(changes, compiler.nextStep(enable));
        std::string problem;
        // No property is checked in the first step when it is not shown.
        BoolExpr* const first =
            request.firstStep ? request.firstStep(problem) : nullptr;
        atStart = first != nullptr ? andExpr(first, enable) : constFalse();
        enable = orExpr(atStart, atChange);
      }
      compiler.enterProcedural();
    } else {
      compiler.enterStatic();
    }

    // Peel what only selects the clock and the disable condition, through
    // named properties.
    const AssertionExpr* body = &assertion->propertySpec;
    const slang::ast::TimingControl* clocking = nullptr;
    const Expression* disable = nullptr;
    std::vector<const slang::ast::AssertionInstanceExpression*> peeled;
    for (;;) {
      if (body->kind == AssertionExprKind::Clocking && clocking == nullptr) {
        const auto& clocked = body->as<slang::ast::ClockingAssertionExpr>();
        clocking = &clocked.clocking;
        body = &clocked.expr;
      } else if (body->kind == AssertionExprKind::DisableIff &&
                 disable == nullptr) {
        const auto& disabled = body->as<slang::ast::DisableIffAssertionExpr>();
        disable = &disabled.condition;
        body = &disabled.expr;
      } else if (body->kind == AssertionExprKind::Simple &&
                 !body->as<slang::ast::SimpleAssertionExpr>().repetition &&
                 body->as<slang::ast::SimpleAssertionExpr>().expr.kind ==
                     ExpressionKind::AssertionInstance) {
        const auto& named = body->as<slang::ast::SimpleAssertionExpr>()
                                .expr.as<slang::ast::AssertionInstanceExpression>();
        if (named.isRecursiveProperty) {
          break;
        }
        if (clocking == nullptr) {
          clocking = clockOfDeclaringBlock(named);
        }
        peeled.push_back(&named);
        body = &named.body;
      } else {
        break;
      }
    }

    auto& compilation = scope->getCompilation();
    // Without a clock of its own, an assertion in procedural code takes the
    // clock of its block, before the default clocking (IEEE 1800-2017,
    // 16.14.6).
    const bool ownClock = clocking != nullptr;
    const slang::ast::TimingControl* atStatement = blockClock;
    if (atStatement == nullptr) {
      if (const auto* inherited = compilation.getDefaultClocking(*scope);
          inherited != nullptr && inherited->kind == SymbolKind::ClockingBlock) {
        atStatement =
            &inherited->as<slang::ast::ClockingBlockSymbol>().getEvent();
      }
    }
    compiler.inferClocks(assertion->propertySpec, atStatement,
                         held != nullptr ? blockClock : nullptr);
    compiler.withMatchItems(
        Transcriber::hasLocals(assertion->propertySpec, true));
    if (clocking == nullptr) {
      clocking = atStatement;
    }
    if (clocking == nullptr) {
      // Without a clock in front, at the statement or by default, the clock
      // is the one semantic leading clock of the property: the one of an
      // instance whose declaration gives it (IEEE 1800-2017, 16.16, rule f),
      // or the one that every part that begins the property is written
      // with in the statement itself (16.16, rule e, and 16.16.1).
      std::vector<const slang::ast::TimingControl*> leading;
      bool inherited = false;
      leadingClocks(*body, leading, inherited, !peeled.empty());
      if (!inherited && !leading.empty() &&
          std::all_of(leading.begin() + 1, leading.end(),
                      [&](const slang::ast::TimingControl* other) {
                        return other == leading.front() ||
                               compiler.sameEvent(*leading.front(), *other);
                      })) {
        clocking = leading.front();
      }
    }
    if (clocking == nullptr) {
      // IEEE 1800-2017, 16.16: a concurrent assertion needs a clock.
      throw Unsupported{"the property has no clocking event: none is written, "
                        "and there is no default clocking"};
    }
    clocking = &compiler.resolved(*clocking);
    if (clocking->kind == slang::ast::TimingControlKind::SignalEvent &&
        clocking->as<slang::ast::SignalEventControl>().edge ==
            slang::ast::EdgeKind::None &&
        !clocking->as<slang::ast::SignalEventControl>().expr.type->isIntegral()) {
      throw Unsupported{"a clocking event that is a sequence or a named "
                        "event, not the edge of a signal"};
    }
    // One rising or falling edge: the clock of a model whose steps are the
    // cycles of one clock. Other clocking events need a model of several
    // clocks.
    const slang::ast::SignalEventControl* event = nullptr;
    if (clocking->kind == slang::ast::TimingControlKind::SignalEvent) {
      event = &clocking->as<slang::ast::SignalEventControl>();
      if (event->edge != slang::ast::EdgeKind::PosEdge &&
          event->edge != slang::ast::EdgeKind::NegEdge) {
        event = nullptr;
      }
    }
    if (event == nullptr && !request.tick) {
      throw NeedsSeveralClocks{};
    }
    BoolExpr* gate = constTrue();
    if (event != nullptr) {
      // The edge of a vector is the edge of its least significant bit
      // (IEEE 1800-2017, 9.4.2).
      const Bits clock = compiler.clockSignal(event->expr);
      // The property advances on the rising edge of this signal.
      BoolExpr* level = clock.front();
      result.clock = event->edge == slang::ast::EdgeKind::PosEdge
                         ? level
                         : notExpr(level);
      if (!request.tick) {
        compiler.clockIs(level, event->edge == slang::ast::EdgeKind::PosEdge);
      }
      // With `iff` the clock ticks only in the steps where the condition
      // holds.
      if (event->iffCondition != nullptr) {
        gate = compiler.clockCondition(*event->iffCondition, event, clock);
      }
    }

    if (disable == nullptr) {
      disable = compilation.getDefaultDisable(*scope);
    }
    result.disable = disable != nullptr
                         ? compiler.disableCondition(*disable, event)
                         : constFalse();
    // Without a clock of its own a past value is the one of the last tick,
    // which neither the condition of the clock nor a disable condition under
    // it can count.
    if ((gate != constTrue() || request.tick) && compiler.countsOwnTicks()) {
      throw Unsupported{"a past value without a clocking event of its own in "
                        "the iff condition of a clocking event, or in a "
                        "disable condition under one"};
    }
    // With several clocks a step is not a tick: the clock gives its ticks,
    // and a clock that keeps running asks nothing of strong operators.
    bool endless = false;
    if (request.tick && event == nullptr) {
      gate = compiler.ticksOf(*clocking, endless);
    } else if (request.tick) {
      std::string problem;
      BoolExpr* tick = request.tick(result.clock, endless, problem);
      if (tick == nullptr) {
        throw Unsupported{problem};
      }
      endless = endless && gate == constTrue();
      gate = andExpr(tick, gate);
    }

    if (once) {
      // A verification statement of an initial block has one attempt, where
      // one outside has an attempt at each tick (IEEE 1800-2017, 16.12.11).
      // The block puts it on its queue as it runs, at time 0, and the
      // attempt begins at the next tick of the clock (16.14.6): the first
      // one. The conditions around the statement are read as the block
      // runs: on the start state.
      std::string problem = "the model does not show the start state";
      BoolExpr* first = startStep(request, problem);
      if (first == nullptr) {
        throw Unsupported{"a concurrent assertion in an initial block: " +
                          problem};
      }
      enable = andExpr(first, enable);
    }
    compiler.enterBody(event, gate);
    // Reached at the ticks of one clock and tried on those of another. The
    // block puts the assertion on its queue each time it reaches it, and the
    // attempt begins at the next tick of the clock of the assertion (IEEE
    // 1800-2017, 16.14.6), in the same time step when that clock ticks there.
    // One register keeps that the block has been there since the last such
    // tick: an event of one clock is taken by another one at its next tick
    // (E. Clarke, D. Kroening, K. Yorav, "Specifying and Verifying Systems with
    // Multiple Clocks", ICCD 2003, section 2.2; IEEE 1800-2017, Annex F.6.1).
    // The disable condition does not clear it: only an attempt that has begun
    // is disabled. Attempts that begin at one tick are the same attempt, as
    // they sample the same values.
    const bool otherClock =
        run.clocked() &&
        !(blockClock != nullptr &&
          (!ownClock || compiler.isPropertyClock(*blockClock) ||
           compiler.sameEvent(*blockClock, *clocking)));
    // An edge that is not the clock of the block brings the block to the
    // assertion too: that attempt waits on the queue and begins at the next
    // tick of the clock of the assertion (IEEE 1800-2017, 16.14.6). The edge
    // is one more event of the block, kept to that tick by the same register.
    // In a model of one clock a step is one cycle of that clock and a signal
    // has one value in it, as the reset of a register has there (FIRRTL
    // specification, "Registers with Reset"; Gisselquist, "Formally Verifying
    // an Asynchronous Reset", zipcpu.com, 2018), so the edge leaves its signal
    // as the tick that ends the step finds it. Where the block then reaches
    // the assertion whatever else it reads, the attempt of that tick samples
    // the same values and the one of the edge adds nothing. Any other one is
    // told by the steps between two ticks, which a model of several clocks
    // has.
    bool alsoWoken = false;
    for (size_t i = 0; i < otherWakes.size(); ++i) {
      if (otherWakes[i].again && !request.tick && gate == constTrue() &&
          !otherClock) {
        continue;
      }
      for (auto& [wake, arrival] : otherArrivals) {
        if (wake == i) {
          arrivals.emplace_back(run.wakes.size(), std::move(arrival));
        }
      }
      run.wakes.push_back(otherWakes[i].wake);
      enables.push_back(otherWakes[i].reached);
      alsoWoken = true;
    }
    const bool carried = otherClock || alsoWoken;
    if (carried && atEveryTick) {
      // The attempts begin at the ticks of another clock than the one of
      // the block: the one that the other edge puts on the queue is not one
      // of them.
      throw Unsupported{run.listed.empty()
                            ? "a concurrent assertion that its block also "
                              "reaches when another edge than its clock wakes "
                              "it"
                            : "a concurrent assertion in a block that runs on "
                              "a list of signals without an edge and on an "
                              "edge"};
    }
    std::vector<BoolExpr*> wakeTicks;
    if (carried) {
      for (const Wake& wake : run.wakes) {
        bool each = false;
        wakeTicks.push_back(compiler.edgeTicks(*wake.event, wake.edge, each));
      }
    }
    // 1 at the tick where an attempt that was put on the queue begins: in the
    // step of `reached`, or kept from it to the first tick after it.
    const auto queued = [&](BoolExpr* reached, BoolExpr* ticks) {
      return (!carried && !once && !whenChanged) || ticks == constTrue() ||
                     !request.align
                 ? reached
                 : orExpr(andExpr(reached, ticks),
                          request.align(andExpr(reached, notExpr(ticks)), ticks));
    };
    if (carried && !followed) {
      BoolExpr* reached = constFalse();
      for (size_t i = 0; i < wakeTicks.size(); ++i) {
        reached = orExpr(reached, andExpr(wakeTicks[i], enables[i]));
      }
      enable = reached;
    }
    Transcriber transcriber(compiler);
    // The named properties peeled above are around the body: one of them
    // can be the instance that a recursive property calls.
    using Locals = Transcriber::Locals;
    std::function<std::string(size_t, const Locals&)> written =
        [&](size_t at, const Locals& locals) {
          return at == peeled.size()
                     ? transcriber.property(*body, locals)
                     : transcriber.named(*peeled[at], locals,
                                         [&](const Locals& inside) {
                                           return written(at + 1, inside);
                                         });
        };
    // The clock that goes in front of the whole property, and whether it
    // never stops.
    struct Front {
      BoolExpr* ticks;
      bool endless;
    };
    Front front{gate, endless};
    // One attempt: the property under the condition for it to begin. With
    // `values`, those of the block where it reaches the statement: a const
    // cast reads them all, and the property reads the automatic variables
    // among them, which are kept with the attempt. It reads any other
    // variable as sampled at the tick (IEEE 1800-2017, 16.14.6.1).
    const auto attempt = [&](BoolExpr* reached,
                             const ExpressionCompiler::Values& values) {
      // A constant is the same at every tick. Any other value is kept from
      // the tick where the attempt begins, as the value of a cast is.
      ExpressionCompiler::Values constants;
      Transcriber::Casts held;
      for (const auto* variable : automatic) {
        const auto value = values.find(variable);
        if (value == values.end()) {
          continue;
        }
        const Bits& bits = value->second;
        if (std::all_of(bits.begin(), bits.end(), [](const Bit& bit) {
              return bit == nullptr || bit == constTrue() || bit == constFalse();
            })) {
          constants.emplace(variable, bits);
        } else {
          held.push_back({variable, variable, bits});
        }
      }
      // In the order they are declared in.
      std::sort(held.begin(), held.end(), [](const auto& a, const auto& b) {
        return a.variable->location < b.variable->location;
      });
      std::unordered_set<const slang::ast::Symbol*> kept;
      for (const auto& one : held) {
        kept.insert(one.variable);
      }
      compiler.keep(std::move(kept));
      Transcriber::Casts casts;
      if (run.clocked() && !carried) {
        // A cast has the value from when the block runs (IEEE 1800-2017,
        // 16.14.6.1), after the edge that wakes it.
        const Wake& wake = run.wakes.front();
        compiler.afterEdge(wake.event->expr.type->getBitWidth() == 1
                               ? wake.event->expr.getSymbolReference()
                               : nullptr,
                           wake.edge);
      }
      compiler.at(values, [&] {
        casts = compiler.notSampled(
            [&] { return transcriber.casts(assertion->propertySpec); });
      });
      compiler.afterEdge(nullptr);
      if (carried && !(casts.empty() && held.empty())) {
        // The value is the one from when the block ran.
        throw Unsupported{alsoWoken
                              ? "a `const'` cast or an automatic variable in a "
                                "concurrent assertion that its block also "
                                "reaches when another edge than its clock "
                                "wakes it"
                              : "a `const'` cast or an automatic variable in a "
                                "concurrent assertion whose clock is not the "
                                "clock of its block"};
      }
      if (once && gate != constTrue() && !casts.empty()) {
        // The block runs at time 0, which the first tick need not be.
        throw Unsupported{"a `const'` cast in an initial block, on a clock "
                          "that does not tick in every step"};
      }
      if (whenChanged && gate != constTrue() && !casts.empty()) {
        // The value would be carried from the run of the block to the tick.
        throw Unsupported{"a `const'` cast in a block without a clock, on a "
                          "clock that does not tick in every step"};
      }
      if (castsOfNextStep) {
        // The block ran on the values of the next step.
        for (auto& cast : casts) {
          for (Bit& bit : cast.bits) {
            bit = Bit(compiler.nextStep(bit.value),
                      bit.unknown != nullptr ? compiler.nextStep(bit.unknown)
                                             : constFalse());
          }
        }
      }
      casts.insert(casts.end(), held.begin(), held.end());
      std::string text;
      compiler.at(constants, [&] {
        text = transcriber.planned(
            !casts.empty() || Transcriber::hasLocals(assertion->propertySpec),
            [&] {
              return transcriber.keeping(casts, [&](const Locals& locals) {
                return written(0, locals);
              });
            });
      });
      // The attempts begin at the ticks of the semantic leading clock (IEEE
      // 1800-2017, 16.16.1), which need not be the clock that is written in
      // front: `@(c) not (@(d) p)` begins at the ticks of `d`. That clock goes
      // in front then, and what is under it is still under the one written.
      const PropertyTerm term = parsePropertyTerm(text);
      const PropertyTerm* const leads = leadingClock(term);
      BoolExpr* const first =
          leads != nullptr
              ? transcriber.leaves.at(std::stoul(leads->items[1].items[1].atom))
              : gate;
      // A block hands the attempt over at its own tick, where the values that
      // it is given are read: it then waits for the clock that it begins on.
      const bool handedOver = run.clocked() && !carried;
      if (first != gate && !handedOver) {
        text = (endless ? "(clock " : "(clock_gated ") + transcriber.leaf(gate) +
               " " + text + ")";
        front = {first, leads->op() == "clock"};
      }
      BoolExpr* const begins = queued(reached, front.ticks);
      return begins != constTrue() || first != gate
                 ? "(implies " + transcriber.leaf(begins) + " " + text + ")"
                 : text;
    };
    bool constCast = false;
    if (whenChanged) {
      auto finder = slang::ast::makeVisitor(
          [&](auto& self, const slang::ast::ConversionExpression& cast) {
            constCast = constCast || cast.isConstCast;
            self.visitDefault(cast);
          });
      assertion->propertySpec.visit(finder);
    }
    if (whenChanged && constCast) {
      // The attempt of time 0 keeps the values of the first step, the one of
      // a later run those of the step after its tick: at the first tick both
      // can begin (IEEE 1800-2017, 16.14.6.1).
      const bool cover =
          assertion->assertionKind == slang::ast::AssertionKind::CoverProperty ||
          assertion->assertionKind == slang::ast::AssertionKind::CoverSequence;
      std::vector<std::string> attempts;
      if (atStart != constFalse()) {
        attempts.push_back(attempt(atStart, {}));
      }
      castsOfNextStep = true;
      attempts.push_back(attempt(atChange, {}));
      castsOfNextStep = false;
      result.expression = attempts.size() == 1 ? attempts.front()
                          : cover ? Transcriber::any(std::move(attempts))
                                  : Transcriber::every(std::move(attempts));
    } else if (!followed) {
      result.expression = attempt(enable, {});
    } else {
      // One attempt for each time that the block reaches the statement at
      // the tick: for each turn of a loop around it (IEEE 1800-2017,
      // 16.14.6.1). The one result of the statement asks all of them to
      // hold. Each attempt is an expression of its own.
      const bool cover =
          assertion->assertionKind == slang::ast::AssertionKind::CoverProperty ||
          assertion->assertionKind == slang::ast::AssertionKind::CoverSequence;
      std::vector<std::string> attempts;
      for (const auto& [wake, arrival] : arrivals) {
        attempts.push_back(attempt(
            carried ? andExpr(wakeTicks[wake], arrival.when) : arrival.when,
            arrival.values));
      }
      // A statement that the block never reaches asks nothing. A cover is hit
      // by any of its attempts (IEEE 1800-2017, 16.14.3).
      result.expression =
          attempts.empty() ? transcriber.leaf(cover ? constFalse() : constTrue())
          : cover          ? Transcriber::any(std::move(attempts))
                           : Transcriber::every(std::move(attempts));
    }
    if (front.ticks != constTrue()) {
      result.expression =
          std::string(front.endless ? "(clock_edge " : "(clock_iff ") +
          transcriber.leaf(front.ticks) + " " + result.expression + ")";
    }
    result.leaves = std::move(transcriber.leaves);
    // Not those that the frontend has built as registers.
    if (!link->hasActions(*bound->statement)) {
      result.actionWrites = actionWrites(*assertion);
    }
    result.callsNotRun.assign(compiler.callsNotRun.begin(), compiler.callsNotRun.end());
  } catch (const Unsupported& unsupported) {
    result = TranslatedProperty{};
    result.unsupportedReason = unsupported.reason;
  } catch (const NeedsSeveralClocks& needs) {
    result = TranslatedProperty{};
    result.unsupportedReason = needs.reason;
    result.severalClocks = true;
  }
  return result;
}

// A typed formal argument of a `let` in the code of the design, outside the
// assertions. A reference to it stands for the actual argument cast to the
// type of the formal argument (IEEE 1800-2017, 11.12), and a cast gives the
// value that a variable of its type has after the expression is assigned to
// it (6.24.1). The frontend reads the reference in another way (see
// ExpressionCompiler::noteArguments): an operator around it gives its type to
// the operators of the argument, and a wider type of the formal argument does
// not reach them. In an assertion the translator reads the reference as the
// cast. In the code of the design the frontend has built the logic from its
// own reading, so a design with such an argument is refused. Returns the
// reason, with the place of the first such argument, or an empty string.
std::string letArgumentOfTheDesign(slang::ast::Compilation& compilation) {
  // The places where the name of a typed formal argument is written in the
  // declaration of a `let`: a copy of the argument is read at each of them.
  struct Place {
    slang::SourceRange at;
    const slang::ast::Type* type;
  };
  std::vector<Place> places;
  // What can be such a copy: the expression, whether the frontend has put a
  // cast to a wider type around it, and where the argument is written.
  struct Found {
    const Expression* read;
    bool cast;
    slang::SourceLocation at;
  };
  std::vector<Found> found;
  std::unordered_set<const Expression*> inside;
  // The frontend gives another type to the copy of an operator or of an
  // unsized single-bit literal only.
  const auto retyped = [](const Expression& expr) {
    return ExpressionCompiler::takesContext(expr) ||
           expr.kind == ExpressionKind::UnbasedUnsizedIntegerLiteral;
  };
  // The first operand of the argument is read where the argument is written.
  const auto writtenAt = [](const Expression& expr) {
    std::vector<const Expression*> operands;
    ExpressionCompiler::takesContext(expr, &operands);
    return (operands.empty() ? expr : *operands.front()).sourceRange.start();
  };
  auto visitor = slang::ast::makeVisitor(
      [&](auto&, const slang::ast::LetDeclSymbol& let) {
        const auto collect = [&](const auto& self,
                                 const slang::syntax::SyntaxNode& node) -> void {
          for (size_t i = 0; i < node.getChildCount(); ++i) {
            if (const auto* child = node.childNode(i)) {
              self(self, *child);
              continue;
            }
            const auto token = node.childToken(i);
            if (token.kind != slang::parsing::TokenKind::Identifier) {
              continue;
            }
            for (const auto* port : let.ports) {
              // An untyped formal argument is put in as it is written.
              const auto& type = port->declaredType.getType();
              if (token.valueText() == port->name && type.isIntegral()) {
                places.push_back(Place{token.range(), &type});
              }
            }
          }
        };
        if (const auto* declaration = let.getSyntax()) {
          collect(collect, *declaration);
        }
      },
      // An assertion is read by the translator.
      [](auto&, const slang::ast::ConcurrentAssertionStatement&) {},
      [](auto&, const slang::ast::ImmediateAssertionStatement&) {},
      [&](auto& self, const std::derived_from<Expression> auto& expr) {
        const Expression& read = expr;
        if (!read.type->isIntegral()) {
          // Nothing of it has a width.
        } else if (read.kind == ExpressionKind::Conversion) {
          const auto& conversion = read.as<slang::ast::ConversionExpression>();
          const Expression& operand = conversion.operand();
          if (conversion.conversionKind == slang::ast::ConversionKind::Explicit &&
              operand.sourceRange == read.sourceRange && operand.type->isIntegral()) {
            // The cast that the frontend puts around a copy of another type:
            // nothing around it reaches the copy.
            inside.insert(&operand);
            if (read.type->getBitWidth() > operand.type->getBitWidth() && retyped(operand)) {
              found.push_back(Found{&read, true, writtenAt(operand)});
            }
          }
        } else if (inside.count(&read) == 0 && retyped(read) && read.syntax != nullptr &&
                   (read.syntax->kind == slang::syntax::SyntaxKind::IdentifierName ||
                    !read.syntax->sourceRange().contains(read.sourceRange.start()))) {
          // A copy is told by a place that its syntax does not give.
          found.push_back(Found{&read, false, writtenAt(read)});
        }
        self.visitDefault(expr);
      });
  compilation.getRoot().visit(visitor);
  for (const auto* package : compilation.getPackages()) {
    package->visit(visitor);
  }
  for (const auto* unit : compilation.getCompilationUnits()) {
    unit->visit(visitor);
  }
  for (const Found& copy : found) {
    for (const Place& place : places) {
      // A copy that still has the type of the formal argument was left as it
      // was bound.
      if (place.at != copy.read->sourceRange ||
          (!copy.cast && copy.read->type->isMatching(*place.type))) {
        continue;
      }
      std::string where;
      if (const auto* sources = compilation.getSourceManager()) {
        const auto at = sources->getFullyOriginalLoc(copy.at);
        where = " (" +
                std::filesystem::path(std::string(sources->getFileName(at))).filename().string() +
                ":" + std::to_string(sources->getLineNumber(at)) + ")";
      }
      return "an expression given to a typed argument of a `let` in the code of the design" +
             where +
             ": the frontend builds its logic with another width than IEEE 1800-2017, "
             "11.12 gives it";
    }
  }
  return {};
}

// What the declaration of a net, of a port or of a module says of a signal
// that nothing drives. A variable of four-state bits that nothing sets holds
// x (IEEE 1800-2017, Table 6-7) and a net without a driver holds z (6.6):
// an unknown value, which a property check takes as any value in every step
// (Yosys documentation, "Symbolic model checking", `setundef -undriven
// -anyseq`; NuSMV 2.1 User Manual, tutorial: a variable without an
// assignment is unconstrained). So are a free variable of a checker (17.7)
// and each output of a module without a body (Yosys, `cutpoint -blackbox`).
// A constant variable keeps the value of its declaration (6.20, 6.20.6), a supply
// net its level (6.6.6). Any other declaration is left as it is.
TranslatedProperty declaredValue(const naja::NL::NLObject& object) {
  using Undriven = TranslatedProperty::Undriven;
  TranslatedProperty result;
  const auto* module = dynamic_cast<const naja::NL::SNLDesign*>(&object);
  const auto* part = dynamic_cast<const naja::NL::SNLDesignObject*>(&object);
  const auto* owner = module != nullptr ? module
                      : part != nullptr ? part->getDesign()
                                        : nullptr;
  const auto* link = owner != nullptr
                         ? naja::NL::SNLSVLiveASTLinkRegistry::get(owner->getDB())
                         : nullptr;
  const auto* symbol = link != nullptr ? link->getSymbol(&object) : nullptr;
  if (symbol == nullptr) {
    return result;
  }
  if (module != nullptr) {
    // A module without a body declares its ports and parameters only.
    if (symbol->kind != SymbolKind::InstanceBody) {
      return result;  // LCOV_EXCL_LINE
    }
    const auto& body = symbol->as<slang::ast::InstanceBodySymbol>();
    std::unordered_set<const slang::ast::Symbol*> ofPorts;
    for (const auto* port : body.getPortList()) {
      if (port->kind != SymbolKind::Port) {
        return result;
      }
      ofPorts.insert(port->as<slang::ast::PortSymbol>().internalSymbol);
    }
    for (const auto& member : body.members()) {
      if (member.kind != SymbolKind::Port && member.kind != SymbolKind::Parameter &&
          member.kind != SymbolKind::TypeParameter &&
          ofPorts.find(&member) == ofPorts.end()) {
        return result;
      }
    }
    result.undriven = Undriven::Free;
    return result;
  }
  if (symbol->kind == SymbolKind::Port) {
    const auto& port = symbol->as<slang::ast::PortSymbol>();
    symbol = port.getInitializer() == nullptr ? port.internalSymbol : nullptr;
    if (symbol == nullptr) {
      return result;
    }
  }
  if (symbol->kind == SymbolKind::Net) {
    const auto& net = symbol->as<slang::ast::NetSymbol>();
    if (net.getInitializer() != nullptr || !net.getType().isIntegral()) {
      return result;  // LCOV_EXCL_LINE
    }
    switch (net.netType.netKind) {
      case slang::ast::NetType::Supply0:
      case slang::ast::NetType::Supply1:
        result.undriven = Undriven::Constant;
        result.constant.assign(net.getType().getBitWidth(),
                               net.netType.netKind == slang::ast::NetType::Supply1);
        break;
      case slang::ast::NetType::Wire:
      case slang::ast::NetType::Tri:
      case slang::ast::NetType::UWire:
      case slang::ast::NetType::WAnd:
      case slang::ast::NetType::WOr:
      case slang::ast::NetType::TriAnd:
      case slang::ast::NetType::TriOr:
        result.undriven = Undriven::Free;
        break;
      default:
        break;
    }
    return result;
  }
  if (symbol->kind != SymbolKind::Variable) {
    return result;
  }
  const auto& variable = symbol->as<slang::ast::VariableSymbol>();
  const auto& type = variable.getType();
  const bool isConst = variable.flags.has(slang::ast::VariableFlags::Const);
  if (variable.lifetime != slang::ast::VariableLifetime::Static ||
      !type.isIntegral()) {
    return result;
  }
  if (variable.flags.has(slang::ast::VariableFlags::CheckerFreeVariable)) {
    // The frontend keeps what the declaration of a constant or initialized
    // one says as an assumption, which names the variable itself.
    if (!isConst && variable.getInitializer() == nullptr) {
      result.undriven = Undriven::Free;
    }
    return result;
  }
  if (variable.getInitializer() != nullptr) {
    slang::ast::EvalContext context(variable);
    const auto value = variable.getInitializer()->eval(context);
    if (isConst && value.isInteger() && !value.integer().hasUnknown() &&
        value.integer().getBitWidth() == type.getBitWidth()) {
      result.undriven = Undriven::Constant;
      for (uint32_t i = 0; i < type.getBitWidth(); ++i) {
        result.constant.push_back(value.integer()[static_cast<int32_t>(i)].value == 1);
      }
    }
    return result;
  }
  if (!isConst && type.isFourState()) {
    result.undriven = Undriven::Free;
  }
  return result;
}

}  // namespace

PropertyTranslator makeSvaPropertyTranslator() {
  // A translator looks once at the code of the design that it is given.
  struct Looked {
    const slang::ast::Compilation* design = nullptr;
    std::string refused;
  };
  return [looked = std::make_shared<Looked>()](const PropertyTranslationRequest& request) {
    if (request.declaration != nullptr) {
      return declaredValue(*request.declaration);
    }
    const auto* link =
        naja::NL::SNLSVLiveASTLinkRegistry::get(request.instance->getDesign()->getDB());
    auto* design = link != nullptr ? link->getCompilation() : nullptr;
    if (design != nullptr && design != looked->design) {
      looked->design = design;
      looked->refused = letArgumentOfTheDesign(*design);
    }
    if (design != nullptr && !looked->refused.empty()) {
      TranslatedProperty result;
      result.unsupportedReason = looked->refused;
      return result;
    }
    return translate(request);
  };
}

}  // namespace KEPLER_FORMAL::SEC
